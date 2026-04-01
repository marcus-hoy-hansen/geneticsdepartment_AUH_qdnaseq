#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat <<EOF
Usage: sbatch qdna_pipeline_nosort.sh <input.cram> [sample_id]

Pipeline:
  1) convert CRAM to BAM with samtools view -T
  2) run QDNAseq CNV calling, plot, and VCF export

Defaults:
  reference: /faststorage/project/MomaDiagnosticSamples-KGA/BACKUP/reference/igv_genome_hg38/resources/GCA_000001405.15_GRCh38_no_alt_analysis_set.GRC_exclusions_masked.fasta
  threads:   2
  memory:    12G
  binsize:   500

Environment overrides:
  REFERENCE_FASTA   Reference FASTA for CRAM decoding
  THREADS           Samtools view threads
  SAMTOOLS_MEM      Samtools memory limit (default: 12G)
  BINSIZE           QDNAseq bin size in kb
  QDNA_RSCRIPT      R script to run (default: qdna_stable7_cli.R)
  CONTINUE_ABORTED  Default 1; set to 0 for a clean QDNAseq rerun
  FORCE_BAM         Set to 1 to rebuild BAM even if present

EOF
}

mkdir -p logs

#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --account=reanalyses_auh
#SBATCH --output=logs/qdna_nosort.%j.out

if [[ ${1:-} == "-h" || ${1:-} == "--help" ]]; then
  usage
  exit 0
fi

if [[ $# -lt 1 ]]; then
  usage >&2
  exit 1
fi

source "/home/$USER/miniforge3/etc/profile.d/conda.sh"

if ! conda env list | awk '{print $1}' | grep -qx qdnaseq; then
  echo "[INFO] Creating conda env 'qdnaseq'"
  conda create -y -n qdnaseq -c conda-forge -c bioconda python=3.11 samtools r-base r-optparse r-ggplot2 r-data-table
fi

conda activate qdnaseq

missing_tools=()
command -v samtools >/dev/null 2>&1 || missing_tools+=(samtools)
command -v Rscript >/dev/null 2>&1 || missing_tools+=(r-base)

if (( ${#missing_tools[@]} > 0 )); then
  echo "[INFO] Installing missing packages into 'qdnaseq': ${missing_tools[*]}"
  conda install -y -n qdnaseq -c conda-forge -c bioconda "${missing_tools[@]}"
fi

input_cram=$1
sample_id=${2:-$(basename "$input_cram" .cram)}

reference_fasta=${REFERENCE_FASTA:-/faststorage/project/MomaDiagnosticSamples-KGA/BACKUP/reference/igv_genome_hg38/resources/GCA_000001405.15_GRCh38_no_alt_analysis_set.GRC_exclusions_masked.fasta}
threads=${THREADS:-${SLURM_CPUS_PER_TASK:-2}}
samtools_mem=${SAMTOOLS_MEM:-12G}
binsize=${BINSIZE:-100}
qdna_rscript=${QDNA_RSCRIPT:-$(dirname "$0")/qdna_stable7_cli.R}
plot_script=${PLOT_CHR_SCRIPT:-$(dirname "$0")/plot_chr_boxwhisker_utest.py}
report_script=${REPORT_SCRIPT:-$(dirname "$0")/generate_sample_report.py}
control_sample=${CONTROL_SAMPLE:-99nretepf}
control_bed=${CONTROL_BED:-${control_sample}_log2.bed}

continue_aborted=${CONTINUE_ABORTED:-1}
force_bam=${FORCE_BAM:-0}
data_dir="data"
mkdir -p "$data_dir"

bam="${data_dir}/${sample_id}.bam"
readcounts_rds="${data_dir}/${sample_id}_readCounts.rds"
copynumber_rds="${data_dir}/${sample_id}_copyNumbers.rds"
genome_plot="${sample_id}_QDNAseq_genome_plot.png"
bed_file="${data_dir}/${sample_id}_log2.bed"
plot_file="${sample_id}_chr_boxwhisker.png"
report_md="${sample_id}_report.md"
report_pdf="${sample_id}_report.pdf"

if [[ ! -f "$input_cram" ]]; then
  echo "Input CRAM not found: $input_cram" >&2
  exit 1
fi

if [[ ! -f "$reference_fasta" ]]; then
  echo "Reference FASTA not found: $reference_fasta" >&2
  exit 1
fi

if [[ ! -f "$qdna_rscript" ]]; then
  echo "QDNAseq R script not found: $qdna_rscript" >&2
  exit 1
fi

if [[ ! -f "$plot_script" ]]; then
  echo "Plot script not found: $plot_script" >&2
  exit 1
fi

if [[ ! -f "$report_script" ]]; then
  echo "Report script not found: $report_script" >&2
  exit 1
fi

if [[ "$force_bam" != "1" && ( -f "$readcounts_rds" || -f "$copynumber_rds" || -f "$genome_plot" || -f "$bed_file" ) ]]; then
  echo "[1/4] Skipping BAM creation because downstream QDNAseq files already exist"
elif [[ -f "$bam" && "$force_bam" != "1" ]]; then
  echo "[1/4] Reusing existing BAM: $bam"
else
  echo "[1/4] Converting CRAM to BAM..."
  samtools view -@ "${threads}" -m "$samtools_mem" -T "$reference_fasta" -b -o "$bam" "$input_cram"
fi

if [[ ! -f "$bam" ]]; then
  echo "[2/4] Skipping BAM indexing because BAM is not needed"
elif [[ -f "${bam}.bai" && "$force_bam" != "1" ]]; then
  echo "[2/4] Reusing existing BAM index: ${bam}.bai"
else
  echo "[2/4] Indexing BAM..."
  samtools index -@ "${threads}" "$bam"
fi

echo "[3/4] Running QDNAseq..."
r_args=("$qdna_rscript" "$bam" "$sample_id" "$binsize")
if [[ "$continue_aborted" == "1" ]]; then
  r_args+=("--continue-aborted")
fi
Rscript "${r_args[@]}"

echo "[4/4] Generating chromosome comparison plot and report..."
python3 "$plot_script" "$bed_file" "$control_bed" --plot-style dots
python3 "$report_script" "$sample_id" --input-dir . --output-dir .

if [[ -f "$genome_plot" && -f "$bed_file" && -f "$plot_file" && ( -f "$report_md" || -f "$report_pdf" ) ]]; then
  echo "Cleaning up BAM and BAM index after successful downstream outputs..."
  rm -f "$bam" "${bam}.bai"
fi

echo "Done. Main outputs:"
echo "  - ${data_dir}/${sample_id}.bam"
echo "  - ${sample_id}_QDNAseq_genome_plot.png"
echo "  - ${data_dir}/${sample_id}_segments_log2.seg"
echo "  - ${data_dir}/${sample_id}_segments_with_CN_class.seg"
echo "  - ${data_dir}/${sample_id}_log2.bed"
echo "  - ${data_dir}/${sample_id}_log2.igv"
echo "  - ${data_dir}/${sample_id}_log2_filtered.igv"
echo "  - ${data_dir}/${sample_id}_log2.vcf"
echo "  - ${sample_id}_chr_boxwhisker.png"
echo "  - ${data_dir}/${sample_id}_mannwhitneyu.tsv"
echo "  - ${data_dir}/${sample_id}_chromosome_summary.tsv"
echo "  - ${sample_id}_report.md"
echo "  - ${sample_id}_report.html"
echo "  - ${sample_id}_report.pdf"
