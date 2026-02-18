#!/usr/bin/env nextflow

/*
 * ============================================================
 *  gVCF Heterozygous Site Counter Pipeline
 * ============================================================
 *  Filters gVCF files for heterozygous sites passing QC
 *  (DP > 20 and GQ >= 30), counts them per individual,
 *  merges with metadata, and outputs .parquet + .pdf report.
 *
 *  Usage:
 *    nextflow run main.nf --input_dir data/
 *
 *  Expected input structure:
 *    data/
 *      Cohort_A/
 *        *.gvcf(.gz)
 *        metadata.tsv
 *      Cohort_B/
 *        *.gvcf(.gz)
 *        metadata.tsv
 * ============================================================
 */

nextflow.enable.dsl=2

// ── Parameters ──────────────────────────────────────────────
params.input_dir  = "${projectDir}/data"
params.outdir     = "${projectDir}/results"
params.min_dp     = 20
params.min_gq     = 30
params.report     = true

log.info """
=========================================
  gVCF Het-Count Pipeline
=========================================
  input_dir : ${params.input_dir}
  outdir    : ${params.outdir}
  min_dp    : ${params.min_dp}
  min_gq    : ${params.min_gq}
  report    : ${params.report}
=========================================
"""

// ── Processes ───────────────────────────────────────────────

/*
 * Count heterozygous sites (0/1, 1/0, 0|1, 1|0) in a single
 * gVCF file, applying DP > min_dp and GQ >= min_gq filters.
 */
process COUNT_HET_SITES {
    tag "${cohort}/${sample_id}"

    input:
    tuple val(cohort), val(sample_id), path(gvcf)

    output:
    tuple val(cohort), val(sample_id), env(HET_COUNT)

    script:
    """
    # Count heterozygous sites passing QC filters.
    # bcftools query works on both plain and bgzipped VCFs.
    export HET_COUNT=\$(bcftools query -f '[%GT]\\t[%DP]\\t[%GQ]\\n' ${gvcf} \
        | awk -F'\\t' '
            BEGIN { count = 0 }
            {
                gt = \$1; dp = \$2 + 0; gq = \$3 + 0
                if ((gt == "0/1" || gt == "1/0" || gt == "0|1" || gt == "1|0") \
                    && dp > ${params.min_dp} && gq >= ${params.min_gq}) {
                    count++
                }
            }
            END { print count }
        ')
    """
}

/*
 * Merge per-sample het counts with the cohort metadata table
 * and write a .parquet file.  Optionally generate a PDF report.
 */
process MERGE_AND_REPORT {
    tag "${cohort}"
    publishDir "${params.outdir}/${cohort}", mode: 'copy'

    input:
    tuple val(cohort), path(metadata), val(samples), val(counts)

    output:
    path "${cohort}_het_counts.parquet", emit: parquet
    path "${cohort}_report.pdf",         emit: report, optional: true

    script:
    def sample_list = samples.join(',')
    def count_list  = counts.join(',')
    def report_flag = params.report ? '--report' : ''
    """
    merge_and_report.py \
        --metadata ${metadata} \
        --samples "${sample_list}" \
        --counts  "${count_list}" \
        --cohort  "${cohort}" \
        --output  "${cohort}_het_counts.parquet" \
        ${report_flag} \
        --report_output "${cohort}_report.pdf"
    """
}

// ── Workflow ────────────────────────────────────────────────

workflow {

    // ── 1. Discover cohorts automatically ───────────────────
    // Each sub-directory under input_dir that contains a
    // metadata.tsv is treated as a separate cohort.
    cohort_ch = Channel
        .fromPath("${params.input_dir}/*/metadata.tsv")
        .map { meta ->
            def cohort = meta.parent.name          // directory name = cohort
            tuple(cohort, meta)
        }

    // ── 2. Discover gVCF files per cohort ───────────────────
    // Collect all gvcf and gvcf.gz, deduplicate per sample,
    // preferring uncompressed over gzipped.
    gvcf_ch = Channel
        .fromPath(["${params.input_dir}/*/*.gvcf", "${params.input_dir}/*/*.gvcf.gz"])
        .map { gvcf ->
            def cohort    = gvcf.parent.name
            def sample_id = gvcf.name
                                .replaceAll(/\.gvcf(\.gz)?$/, '')
                                .replaceAll(/_gvcf$/, '')
            // priority: 0 = uncompressed (preferred), 1 = gzipped
            def priority  = gvcf.name.endsWith('.gz') ? 1 : 0
            tuple("${cohort}/${sample_id}", cohort, sample_id, gvcf, priority)
        }
        .groupTuple(by: 0)
        .map { key, cohorts, samples, files, priorities ->
            // pick the file with lowest priority (= uncompressed if available)
            def idx = priorities.indexOf(priorities.min())
            tuple(cohorts[idx], samples[idx], files[idx])
        }

    // ── 3. Count het sites per sample ───────────────────────
    het_counts = COUNT_HET_SITES(gvcf_ch)
    // het_counts: [cohort, sample_id, count_string]

    // ── 4. Group counts by cohort ───────────────────────────
    grouped = het_counts
        .groupTuple(by: 0)
    // grouped: [cohort, [sample_ids], [counts]]

    // ── 5. Join metadata with grouped counts ────────────────
    merge_input = cohort_ch
        .join(grouped, by: 0)
    // merge_input: [cohort, metadata_path, [sample_ids], [counts]]

    // ── 6. Merge + report ───────────────────────────────────
    MERGE_AND_REPORT(merge_input)
}
