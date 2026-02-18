# Bioinformatician Technical Test — CHU Sainte-Justine

## gVCF Heterozygous Site Counter Pipeline

A **Nextflow DSL2** pipeline that processes gVCF files per cohort, filters for QC-passing heterozygous sites, and produces structured `.parquet` outputs with PDF reports.

---

## Quick Start

```bash
# Clone the repository
git clone https://github.com/<YOUR_USERNAME>/bioinformatics-technical-test.git
cd bioinformatics-technical-test

# Run the pipeline
nextflow run main.nf --input_dir data/
```

## Requirements

- **Nextflow** ≥ 23.04
- **bcftools** ≥ 1.15
- **Python 3.9+** with: `pandas`, `pyarrow`, `matplotlib`, `seaborn`, `reportlab`

```bash
pip install pandas pyarrow matplotlib seaborn reportlab
```

## Input Structure

Cohorts are **automatically discovered** — any sub-directory of `--input_dir` containing a `metadata.tsv` is treated as a separate cohort.

```
data/
├── Cohort_A/
│   ├── 6iegzyVR.gvcf
│   ├── flwxQ4S6.gvcf.gz
│   ├── l1m7WayG.gvcf.gz
│   └── metadata.tsv           # SampleID   Age   Ancestry   IQ
├── Cohort_B/
│   ├── TXBZa1Rf.gvcf.gz
│   ├── p0vXFG9j.gvcf.gz
│   ├── y9NrF4aH.gvcf.gz
│   └── metadata.tsv
```

## Parameters

| Parameter      | Default    | Description                              |
|----------------|------------|------------------------------------------|
| `--input_dir`  | `data/`    | Root directory containing cohort folders  |
| `--outdir`     | `results/` | Output directory                         |
| `--min_dp`     | `20`       | Minimum read depth (DP > value)          |
| `--min_gq`     | `30`       | Minimum genotype quality (GQ ≥ value)    |
| `--report`     | `true`     | Generate PDF report per cohort           |

## Pipeline Architecture

```
gVCF files ──► COUNT_HET_SITES (per sample) ──┐
               bcftools query | awk             ├──► MERGE_AND_REPORT (per cohort)
metadata.tsv ─────────────────────────────────┘         │
                                                        ▼
                                              .parquet + .pdf report
```

### Filtering Criteria

A variant is counted if **all** conditions are met:
- Genotype is heterozygous: `0/1`, `1/0`, `0|1`, or `1|0`
- Read depth: **DP > 20**
- Genotype quality: **GQ ≥ 30**

## Results

### Cohort A

| SampleID | Age | Ancestry | IQ  | Het_Count |
|----------|-----|----------|-----|-----------|
| 6iegzyVR | 25  | EUR      | 95  | 1,017     |
| flwxQ4S6 | 68  | AFR      | 121 | 4,075     |
| l1m7WayG | 54  | EUR      | 114 | 1,446     |

### Cohort B

| SampleID | Age | Ancestry | IQ  | Het_Count |
|----------|-----|----------|-----|-----------|
| y9NrF4aH | 67  | AMR      | 105 | 2,658     |
| TXBZa1Rf | 82  | AMR      | 101 | 1,629     |
| p0vXFG9j | 39  | EUR      | 91  | 4,397     |

## Output Structure

```
results/
├── Cohort_A/
│   ├── Cohort_A_het_counts.parquet
│   └── Cohort_A_report.pdf
├── Cohort_B/
│   ├── Cohort_B_het_counts.parquet
│   └── Cohort_B_report.pdf
└── pipeline_info/
    ├── timeline.html
    ├── report.html
    └── trace.txt
```

## Execution Profiles

```bash
# Local (default)
nextflow run main.nf --input_dir data/

# SLURM cluster
nextflow run main.nf --input_dir data/ -profile slurm

# Docker
nextflow run main.nf --input_dir data/ -profile docker

# Resume after failure
nextflow run main.nf --input_dir data/ -resume
```

## Project Structure

```
.
├── main.nf                  # Nextflow pipeline (DSL2)
├── nextflow.config          # Resource config + execution profiles
├── bin/
│   └── merge_and_report.py  # Python: merge counts + generate PDF report
├── data/
│   ├── Cohort_A/
│   └── Cohort_B/
├── results/                 # Generated outputs
└── README.md
```

## Question 2: Scaling to Thousands of Samples

**Optimization.** The per-sample het counting with `bcftools query | awk` is already lightweight and I/O-bound. For gzipped gVCFs, ensuring tabix indexing allows region-based parallelism. Replacing the awk step with `bcftools view -g het` pre-filtering before the DP/GQ check would reduce the data piped to awk. For very large cohorts, the merge step stays cheap since it operates on a single-row-per-sample summary.

**Benchmarking.** Nextflow's built-in `trace` and `timeline` reports capture wall-time, CPU, and peak RSS per task. I would run the pipeline on a representative subset (e.g., 50 samples), profile resource usage, and set `cpus`/`memory`/`time` directives accordingly to avoid over-requesting on HPC schedulers. Comparing wall-time scaling (50 → 200 → 1000 samples) confirms linear behavior.

**Scaling.** Nextflow natively parallelizes `COUNT_HET_SITES` across all samples. On an HPC cluster (SLURM/LSF), each sample becomes an independent job — 5,000 samples run as 5,000 parallel tasks with no code changes. For cloud execution, Nextflow's AWS Batch or Google Life Sciences executors provide elastic scaling. Adding `-resume` enables caching so re-runs only process new or failed samples.

---

*Technical test completed for the Bioinformatician position — Dr. Jacquemont's Lab, CHU Sainte-Justine Research Center*
