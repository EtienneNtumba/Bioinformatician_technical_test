#!/usr/bin/env python3
"""
merge_and_report.py
───────────────────
Merge per-sample heterozygous site counts with metadata,
produce a .parquet output table and an optional .pdf report
with summary visualizations.

Called by the MERGE_AND_REPORT Nextflow process.
"""

import argparse
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns
from matplotlib.backends.backend_pdf import PdfPages

# ── Argument parsing ─────────────────────────────────────────
def parse_args():
    p = argparse.ArgumentParser(description="Merge het counts with metadata")
    p.add_argument("--metadata",       required=True,  help="Path to metadata.tsv")
    p.add_argument("--samples",        required=True,  help="Comma-separated sample IDs")
    p.add_argument("--counts",         required=True,  help="Comma-separated het counts")
    p.add_argument("--cohort",         required=True,  help="Cohort name")
    p.add_argument("--output",         required=True,  help="Output .parquet path")
    p.add_argument("--report",         action="store_true", help="Generate PDF report")
    p.add_argument("--report_output",  default="report.pdf", help="Output .pdf path")
    return p.parse_args()


# ── Build merged table ───────────────────────────────────────
def build_table(metadata_path, samples, counts, cohort):
    meta = pd.read_csv(metadata_path, sep="\t")

    het_df = pd.DataFrame({
        "SampleID":  [s.strip() for s in samples.split(",")],
        "Het_Count": [int(c.strip()) for c in counts.split(",")]
    })

    merged = meta.merge(het_df, on="SampleID", how="inner")
    merged["Cohort"] = cohort

    # Enforce column order
    merged = merged[["SampleID", "Age", "Ancestry", "IQ", "Cohort", "Het_Count"]]
    return merged


# ── PDF report ───────────────────────────────────────────────
def generate_report(df, cohort, pdf_path):
    sns.set_theme(style="whitegrid", font_scale=1.1)

    with PdfPages(pdf_path) as pdf:
        # ── Page 1: summary table + descriptive stats ────────
        fig = plt.figure(figsize=(11, 8.5))
        fig.suptitle(f"Cohort Report — {cohort}", fontsize=18, fontweight="bold", y=0.97)

        gs = gridspec.GridSpec(2, 1, height_ratios=[1, 1.2], hspace=0.4)

        # Summary table
        ax_table = fig.add_subplot(gs[0])
        ax_table.axis("off")
        ax_table.set_title("Sample Data", fontsize=14, fontweight="bold", pad=10)
        table = ax_table.table(
            cellText=df.values,
            colLabels=df.columns,
            cellLoc="center",
            loc="center",
        )
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        table.scale(1.0, 1.5)
        # Header styling
        for j in range(len(df.columns)):
            table[0, j].set_facecolor("#4472C4")
            table[0, j].set_text_props(color="white", fontweight="bold")

        # Descriptive statistics
        ax_desc = fig.add_subplot(gs[1])
        ax_desc.axis("off")
        ax_desc.set_title("Descriptive Statistics", fontsize=14, fontweight="bold", pad=10)
        desc = df[["Age", "IQ", "Het_Count"]].describe().round(1)
        desc_table = ax_desc.table(
            cellText=desc.values,
            rowLabels=desc.index,
            colLabels=desc.columns,
            cellLoc="center",
            loc="center",
        )
        desc_table.auto_set_font_size(False)
        desc_table.set_fontsize(10)
        desc_table.scale(1.0, 1.5)
        for j in range(len(desc.columns)):
            desc_table[0, j].set_facecolor("#4472C4")
            desc_table[0, j].set_text_props(color="white", fontweight="bold")

        pdf.savefig(fig)
        plt.close(fig)

        # ── Page 2: boxplots and bar chart ───────────────────
        fig, axes = plt.subplots(1, 3, figsize=(14, 5))
        fig.suptitle(f"Visualizations — {cohort}", fontsize=16, fontweight="bold")

        # Boxplot: Age
        sns.boxplot(y=df["Age"], ax=axes[0], color="#4472C4", width=0.4)
        sns.stripplot(y=df["Age"], ax=axes[0], color="black", size=7, alpha=0.7)
        axes[0].set_title("Age Distribution")
        axes[0].set_ylabel("Age (years)")

        # Boxplot: Het_Count
        sns.boxplot(y=df["Het_Count"], ax=axes[1], color="#ED7D31", width=0.4)
        sns.stripplot(y=df["Het_Count"], ax=axes[1], color="black", size=7, alpha=0.7)
        axes[1].set_title("Het Count Distribution")
        axes[1].set_ylabel("Heterozygous Sites")

        # Bar chart: Het_Count per sample coloured by Ancestry
        palette = {"EUR": "#4472C4", "AFR": "#ED7D31", "AMR": "#70AD47", "EAS": "#FFC000", "SAS": "#A5A5A5"}
        colors = [palette.get(a, "#999999") for a in df["Ancestry"]]
        axes[2].bar(df["SampleID"], df["Het_Count"], color=colors, edgecolor="black")
        axes[2].set_title("Het Count per Sample")
        axes[2].set_ylabel("Heterozygous Sites")
        axes[2].tick_params(axis="x", rotation=45)
        # Legend
        from matplotlib.patches import Patch
        handles = [Patch(facecolor=palette[a], label=a) for a in df["Ancestry"].unique() if a in palette]
        axes[2].legend(handles=handles, title="Ancestry", fontsize=9)

        plt.tight_layout(rect=[0, 0, 1, 0.93])
        pdf.savefig(fig)
        plt.close(fig)

    print(f"[INFO] PDF report saved: {pdf_path}")


# ── Main ─────────────────────────────────────────────────────
def main():
    args = parse_args()
    df = build_table(args.metadata, args.samples, args.counts, args.cohort)

    # Write parquet
    df.to_parquet(args.output, index=False)
    print(f"[INFO] Parquet saved: {args.output}")
    print(df.to_string(index=False))

    # Optional report
    if args.report:
        generate_report(df, args.cohort, args.report_output)

if __name__ == "__main__":
    main()
