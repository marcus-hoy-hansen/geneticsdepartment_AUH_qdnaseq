configfile: "config.yaml"

from pathlib import Path


PED_FILE = config.get("ped_file", "../samples/KGA/pedigree.ped")
FILE_EXT = config.get("ext", ".cram")
CONTROL_BED = config.get("control_bed", "99nretepf_log2.bed")
REFERENCE_FASTA = config.get("reference_fasta", "")
SAMPLE_LIMIT = config.get("sample_limit")
OUTPUT_DIR = config.get("output_dir", "qdnaseq_output")

OUTPUT_DIR_PATH = Path(OUTPUT_DIR)
PIPELINE_SCRIPT = Path("qdnaseq") / "qdna_pipeline_nosort.sh"
RESOLVER_SCRIPT = Path("sample_id_to_path.py")


def sample_ids():
    ids = []
    with open(PED_FILE) as handle:
        for line in handle:
            fields = line.rstrip("\n").split()
            if len(fields) < 2:
                continue
            sample_id = fields[1].split("-", 1)[0]
            if sample_id:
                ids.append(sample_id)
            if SAMPLE_LIMIT and len(ids) >= int(SAMPLE_LIMIT):
                break
    return ids


SAMPLES = sample_ids()


def out(path_pattern: str) -> str:
    return str(OUTPUT_DIR_PATH / path_pattern)


rule all:
    input:
        expand(out("{sample}_QDNAseq_genome_plot.png"), sample=SAMPLES),
        expand(out("{sample}_chr_boxwhisker.png"), sample=SAMPLES),
        expand(out("{sample}_report.pdf"), sample=SAMPLES),
        expand(out("data/{sample}_segments_log2.seg"), sample=SAMPLES),
        expand(out("data/{sample}_chromosome_summary.tsv"), sample=SAMPLES),


rule run_qdnaseq_pipeline:
    output:
        genome_plot=out("{sample}_QDNAseq_genome_plot.png"),
        chr_plot=out("{sample}_chr_boxwhisker.png"),
        report_pdf=out("{sample}_report.pdf"),
        report_md=out("{sample}_report.md"),
        report_html=out("{sample}_report.html"),
        seg=out("data/{sample}_segments_log2.seg"),
        seg_class=out("data/{sample}_segments_with_CN_class.seg"),
        bed=out("data/{sample}_log2.bed"),
        igv=out("data/{sample}_log2.igv"),
        igv_filtered=out("data/{sample}_log2_filtered.igv"),
        vcf=out("data/{sample}_log2.vcf"),
        summary=out("data/{sample}_chromosome_summary.tsv"),
        stats=out("data/{sample}_mannwhitneyu.tsv"),
    params:
        output_dir=OUTPUT_DIR,
        control_bed=CONTROL_BED,
        reference_fasta=REFERENCE_FASTA,
        pipeline_script=str(PIPELINE_SCRIPT.resolve()),
        resolver_script=str(RESOLVER_SCRIPT.resolve()),
    shell:
        "mkdir -p '{params.output_dir}' && "
        "cd '{params.output_dir}' && "
        "REFERENCE_FASTA='{params.reference_fasta}' "
        "CONTROL_BED='{params.control_bed}' "
        "bash '{params.pipeline_script}' \"$(python '{params.resolver_script}' {wildcards.sample} --ext '{FILE_EXT}')\" {wildcards.sample}"
