# QDNA Workflow

Minimal CNV workflow wrapper around the existing QDNAseq scripts.

## Contents

- `Snakefile`: Snakemake entry point
- `config.yaml`: workflow configuration
- `sample_id_to_path.py`: resolves sample IDs to CRAM paths
- `control_log2.bed`: default control BED used for chromosome comparison
- `qdnaseq/qdna_pipeline_nosort.sh`: main pipeline driver
- `qdnaseq/qdna_stable_cli.R`: QDNAseq R workflow
- `qdnaseq/plot_chr_boxwhisker_utest.py`: chromosome-level comparison plot
- `qdnaseq/generate_sample_report.py`: markdown/html/pdf report generation
- `qdnaseq/submit_qdna_from_ped.sh`: direct Slurm submission helper

## Expected input

The workflow reads sample IDs from column 2 of the PED file and keeps the base
ID before the first `-`.

Default PED path:

- `../samples/KGA/pedigree.ped`

## Output layout

Default output directory:

- `qdnaseq_output/`

Top-level outputs:

- `*_QDNAseq_genome_plot.png`
- `*_chr_boxwhisker.png`
- `*_report.md`
- `*_report.html`
- `*_report.pdf`

Data outputs:

- `qdnaseq_output/data/*.seg`
- `qdnaseq_output/data/*.bed`
- `qdnaseq_output/data/*.igv`
- `qdnaseq_output/data/*.vcf`
- `qdnaseq_output/data/*_chromosome_summary.tsv`
- `qdnaseq_output/data/*_mannwhitneyu.tsv`
- intermediate `*.rds`

The pipeline deletes BAM/BAI after successful downstream output generation, but
keeps RDS, BED, SEG, IGV, VCF, and report files.

## Run with Snakemake

Dry-run:

```bash
snakemake -n
```

Run all missing samples locally:

```bash
snakemake -j 4
```

Limit to the first few PED entries:

```bash
snakemake -n --config sample_limit=10
snakemake -j 2 --config sample_limit=10
```

Override output directory:

```bash
snakemake -j 4 --config output_dir=my_qdna_output
```

## Configuration

Main settings are in `config.yaml`:

- `ped_file`
- `ext`
- `control_bed`
- `reference_fasta`
- `output_dir`
- `sample_limit`

## Notes

- The pipeline expects Conda at `/home/$USER/miniforge3/etc/profile.d/conda.sh`
- The default Conda environment name is `qdnaseq`
- The pipeline resolves CRAM paths dynamically from sample IDs
- Existing outputs inside `output_dir` are reused by Snakemake
