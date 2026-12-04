# Haplotype-Resolved DNA Methylation Analysis Pipeline

This repository contains the Snakemake workflow and custom Python scripts used for haplotype-resolved DNA methylation analysis in **Son et al.** (*submitted*).

The pipeline takes basecalled BAM files (with modification tags such as 5mC), performs haplotagging using a phased VCF, computes read-level methylation rates per genomic bin/region across haplotypes (HP1 vs. HP2), fits Gaussian Mixture Models (GMM), and filters differentially methylated regions based on customizable criteria.

---

## Repository Structure

```text
.
├── LICENSE
├── README.md
└── workflow/
    ├── Snakefile                  # Main Snakemake workflow
    ├── whatshap_analysis.dag.pdf  # Workflow DAG visualization
    ├── config/
    │   └── configfile.yaml        # Example configuration file (rename/edit as needed)
    ├── workflow-profile/
    │   └── config.yaml            # Rule-specific resource settings (e.g., for Slurm)
    ├── envs/                      # Conda environment definitions
    │   ├── bedtools.yaml
    │   ├── modbampy.yaml
    │   └── whatshap.yaml
    ├── filter_criteria_yaml/      # YAML files defining filtering thresholds
    │   ├── HP1_hyper_HP2_hypo_v1.yaml
    │   └── HP2_hyper_HP1_hypo_v1.yaml
    └── script/                    # Custom Python analysis & plotting scripts
        ├── analyzeHaplotaggedBamReads_v2.py
        ├── chromosomeBedFromFai.py
        ├── coveragePlotFromBed.py
        ├── filter_tsv_with_yaml_v2.py
        ├── generate_chunk_interval_bed.py
        ├── generate_histograms.py
        └── merge_result_tsv.py
```

---

## Prerequisites

- **Snakemake** (v8.0 or later recommended, supporting `--software-deployment-method conda` and `--workflow-profile`)
- **Conda / Mamba** (for automatic per-rule environment creation)
- **samtools** (must be available in the base environment where `snakemake` is invoked, as it is used to pre-filter BAM files by minimum read count)

---

## Input Data Preparation

Before running the pipeline, prepare the following input files and update their paths in `workflow/config/configfile.yaml`:

1. **Basecalled BAM files (`basecalled_bam_dir`)**: Directory containing modified-base BAM files (e.g., from Dorado/Guppy with `MM`/`ML` tags). 
2. **Phased VCF (`vcf_file_path`)**: Phased SNP/INDEL VCF file (`*.vcf.gz`) used by WhatsHap for haplotagging.
3. **Reference Genome (`REF_fasta_path`)**: Reference genome FASTA file (e.g., `GRCm38.primary_assembly.genome.fa`).
4. **Target & Coverage BED files (`bed_dir`)**: Genomic region BED files specified in `target_bed` and `coverage_bed`.

---

## Configuration

### 1. Pipeline Configuration (`workflow/config/configfile.yaml`)
Edit `workflow/config/configfile.yaml` to specify your input/output directories and analysis parameters:

```yaml
output_dir: "/path/to/output/dir"
basecalled_bam_dir: "/path/to/bam/dir"
vcf_file_path: "/path/to/phased.vcf.gz"
REF_fasta_path: "/path/to/genome.fa"
bed_dir: "/path/to/bed/dir"
filter_yaml_dir: "/path/to/filter_criteria_yaml"
```

### 2. Cluster / Slurm Profile (`workflow/workflow-profile/config.yaml`)
If running on a Slurm cluster, update `<your_slurm_partition>` and `<your_slurm_account>` in `workflow/workflow-profile/config.yaml` (and your global Slurm executor profile if applicable):

```yaml
jobs: 4
default-resources:
  slurm_partition: "<your_slurm_partition>"
  slurm_account: "<your_slurm_account>"
  mem: 8GB
  cpus_per_task: 1
set-resources:
  whatshap:
    mem: 12GB
    cpus_per_task: 1
```

---

## Usage

Navigate to the `workflow/` directory before executing Snakemake:

```bash
cd workflow
```

### Option A: Running on a Slurm Cluster (Recommended)

```bash
snakemake \
  --software-deployment-method conda \
  --profile /path/to/your/global-slurm-profile \
  --workflow-profile workflow-profile \
  --configfile config/configfile.yaml \
  -j 36 \
  -k
```

### Option B: Running Locally (Single Machine)

To run on a local workstation without a cluster scheduler, omit `--profile`:

```bash
snakemake \
  --software-deployment-method conda \
  --workflow-profile workflow-profile \
  --configfile config/configfile.yaml \
  --cores 8 \
  -k
```

*(Note: Add `-n` / `--dry-run` to preview the execution plan before running.)*

---

## Main Outputs

All outputs are generated under the `output_dir` specified in `configfile.yaml`:

- `result/coverage_filtered/`: Read coverage BED files and per-chromosome distribution plots (`*.coverage.png`).
- `result/methylation_analysis/merged/`: Aggregated haplotype-resolved methylation statistics (`Mean_HP1`, `Mean_HP2`, `Log2FC_HP2_vs_HP1`, GMM parameters, and statistical test p-values).
- `result/methylation_analysis/merged_filtered/`: Candidate regions filtered according to the criteria in `filter_yaml`.
- `result/methylation_analysis/histogram/`: Distribution histograms for all computed metrics.

---

## Citation

If you use this code in your research, please cite:

> TBA
