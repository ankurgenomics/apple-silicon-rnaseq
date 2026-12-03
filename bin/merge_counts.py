#!/usr/bin/env python3
"""
Merge Salmon, MetalKallisto/Kallisto, and/or Subread featureCounts outputs
into clean gene-level count and TPM matrices for downstream DE & GPU analytics.
"""

import argparse
import json
import os
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


def parse_tx2gene_from_gtf(gtf_path: Path) -> Dict[str, str]:
    """Extract transcript_id -> gene_id mapping from a GTF annotation file."""
    tx2gene: Dict[str, str] = {}
    tx_re = re.compile(r'transcript_id\s+"([^"]+)"')
    gene_re = re.compile(r'gene_id\s+"([^"]+)"')
    with open(gtf_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            m_tx = tx_re.search(line)
            if not m_tx:
                continue
            m_gene = gene_re.search(line)
            if m_gene:
                tx_id = m_tx.group(1)
                gene_id = m_gene.group(1)
                tx2gene[tx_id] = gene_id
                tx2gene[tx_id.split(".")[0]] = gene_id
    return tx2gene


def load_tx2gene(tx2gene_path: Optional[Path], gtf_path: Optional[Path]) -> Dict[str, str]:
    if tx2gene_path and tx2gene_path.exists():
        sep = "\t" if tx2gene_path.suffix.lower() in {".tsv", ".txt"} else ","
        df = pd.read_csv(tx2gene_path, sep=sep)
        if len(df.columns) >= 2:
            mapping = dict(zip(df.iloc[:, 0].astype(str), df.iloc[:, 1].astype(str)))
            for k, v in list(mapping.items()):
                mapping.setdefault(k.split(".")[0], v)
            return mapping
    if gtf_path and gtf_path.exists():
        return parse_tx2gene_from_gtf(gtf_path)
    return {}


def _order_columns(df: pd.DataFrame, sample_order: List[str]) -> pd.DataFrame:
    ordered = [s for s in sample_order if s in df.columns]
    remaining = [c for c in df.columns if c not in ordered]
    return df[ordered + remaining]


def merge_salmon(
    salmon_dirs: List[Path], tx2gene: Dict[str, str], sample_order: List[str]
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    count_series = {}
    tpm_series = {}

    for sdir in salmon_dirs:
        quant_file = sdir / "quant.sf"
        if not quant_file.exists():
            continue
        sample_id = sdir.name
        df = pd.read_csv(quant_file, sep="\t")
        if tx2gene:
            genes = df["Name"].astype(str).map(
                lambda x: tx2gene.get(x, tx2gene.get(x.split(".")[0], x))
            )
            df["gene_id"] = genes
            agg = df.groupby("gene_id", sort=False)[["NumReads", "TPM"]].sum()
        else:
            agg = df.set_index("Name")[["NumReads", "TPM"]]
            agg.index.name = "gene_id"

        count_series[sample_id] = agg["NumReads"].round().astype(int)
        tpm_series[sample_id] = agg["TPM"]

    counts_df = _order_columns(pd.DataFrame(count_series).fillna(0).astype(int), sample_order)
    tpm_df = _order_columns(pd.DataFrame(tpm_series).fillna(0.0), sample_order)
    counts_df.index.name = "gene_id"
    tpm_df.index.name = "gene_id"
    return counts_df, tpm_df


def merge_kallisto(
    kallisto_dirs: List[Path], tx2gene: Dict[str, str], sample_order: List[str]
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Merge MetalKallisto / Kallisto abundance.tsv outputs into gene-level counts & TPM."""
    count_series = {}
    tpm_series = {}

    for kdir in kallisto_dirs:
        abund_file = kdir / "abundance.tsv"
        if not abund_file.exists():
            continue
        sample_id = kdir.name
        df = pd.read_csv(abund_file, sep="\t")
        if tx2gene:
            genes = df["target_id"].astype(str).map(
                lambda x: tx2gene.get(x, tx2gene.get(x.split(".")[0], x))
            )
            df["gene_id"] = genes
            agg = df.groupby("gene_id", sort=False)[["est_counts", "tpm"]].sum()
        else:
            agg = df.set_index("target_id")[["est_counts", "tpm"]]
            agg.index.name = "gene_id"

        count_series[sample_id] = agg["est_counts"].round().astype(int)
        tpm_series[sample_id] = agg["tpm"]

    counts_df = _order_columns(pd.DataFrame(count_series).fillna(0).astype(int), sample_order)
    tpm_df = _order_columns(pd.DataFrame(tpm_series).fillna(0.0), sample_order)
    counts_df.index.name = "gene_id"
    tpm_df.index.name = "gene_id"
    return counts_df, tpm_df


def merge_featurecounts(
    fc_path: Path, sample_order: List[str]
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(fc_path, sep="\t", comment="#")
    gene_ids = df["Geneid"].astype(str)
    lengths_kb = df["Length"].astype(float).clip(lower=1.0) / 1000.0

    raw_counts = df.iloc[:, 6:].copy()
    cleaned_cols = []
    for col in raw_counts.columns:
        base = os.path.basename(str(col))
        sample = re.sub(r"\.Aligned\.sortedByCoord\.out\.bam$", "", base)
        sample = re.sub(r"\.bam$", "", sample)
        cleaned_cols.append(sample)
    raw_counts.columns = cleaned_cols
    raw_counts.index = gene_ids
    raw_counts.index.name = "gene_id"
    raw_counts = raw_counts.fillna(0).astype(int)

    rpk = raw_counts.div(lengths_kb.values, axis=0)
    per_million = rpk.sum(axis=0).replace(0, np.nan) / 1e6
    tpm_df = rpk.div(per_million, axis=1).fillna(0.0)
    tpm_df.index.name = "gene_id"

    return _order_columns(raw_counts, sample_order), _order_columns(tpm_df, sample_order)


def main():
    parser = argparse.ArgumentParser(description="Merge Salmon, MetalKallisto, and/or featureCounts matrices.")
    parser.add_argument("--samplesheet", required=True, type=Path)
    parser.add_argument("--gtf", type=Path, default=None)
    parser.add_argument("--tx2gene", type=Path, default=None)
    parser.add_argument("--salmon-dirs", nargs="*", type=Path, default=[])
    parser.add_argument("--kallisto-dirs", nargs="*", type=Path, default=[])
    parser.add_argument("--featurecounts", type=Path, default=None)
    parser.add_argument("--primary-source", choices=["auto", "salmon", "metalkallisto", "star"], default="auto")
    parser.add_argument("--outdir", type=Path, default=Path("."))
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(args.samplesheet)
    sample_order = meta["sample"].astype(str).tolist()
    tx2gene = load_tx2gene(args.tx2gene, args.gtf)

    summary = {"sources": [], "primary_source": None, "n_samples": len(sample_order)}
    salmon_counts = salmon_tpm = None
    kallisto_counts = kallisto_tpm = None
    star_counts = star_tpm = None

    valid_salmon_dirs = [p for p in args.salmon_dirs if p.exists() and (p / "quant.sf").exists()]
    if valid_salmon_dirs:
        salmon_counts, salmon_tpm = merge_salmon(valid_salmon_dirs, tx2gene, sample_order)
        salmon_counts.to_csv(args.outdir / "salmon_gene_counts.csv")
        salmon_tpm.to_csv(args.outdir / "salmon_gene_tpm.csv")
        summary["sources"].append("salmon")
        summary["salmon_genes"] = int(salmon_counts.shape[0])

    valid_kallisto_dirs = [p for p in args.kallisto_dirs if p.exists() and (p / "abundance.tsv").exists()]
    if valid_kallisto_dirs:
        kallisto_counts, kallisto_tpm = merge_kallisto(valid_kallisto_dirs, tx2gene, sample_order)
        kallisto_counts.to_csv(args.outdir / "metalkallisto_gene_counts.csv")
        kallisto_tpm.to_csv(args.outdir / "metalkallisto_gene_tpm.csv")
        summary["sources"].append("metalkallisto")
        summary["metalkallisto_genes"] = int(kallisto_counts.shape[0])

    if args.featurecounts and args.featurecounts.exists():
        star_counts, star_tpm = merge_featurecounts(args.featurecounts, sample_order)
        star_counts.to_csv(args.outdir / "star_fc_gene_counts.csv")
        star_tpm.to_csv(args.outdir / "star_fc_gene_tpm.csv")
        summary["sources"].append("star_featurecounts")
        summary["star_fc_genes"] = int(star_counts.shape[0])

    # Choose primary matrix for downstream DE + GPU analytics
    if args.primary_source == "salmon" and salmon_counts is not None:
        primary_counts, primary_tpm, chosen = salmon_counts, salmon_tpm, "salmon"
    elif args.primary_source == "metalkallisto" and kallisto_counts is not None:
        primary_counts, primary_tpm, chosen = kallisto_counts, kallisto_tpm, "metalkallisto"
    elif args.primary_source == "star" and star_counts is not None:
        primary_counts, primary_tpm, chosen = star_counts, star_tpm, "star_featurecounts"
    elif star_counts is not None:
        primary_counts, primary_tpm, chosen = star_counts, star_tpm, "star_featurecounts"
    elif kallisto_counts is not None:
        primary_counts, primary_tpm, chosen = kallisto_counts, kallisto_tpm, "metalkallisto"
    elif salmon_counts is not None:
        primary_counts, primary_tpm, chosen = salmon_counts, salmon_tpm, "salmon"
    else:
        raise RuntimeError("No valid Salmon, MetalKallisto, or featureCounts inputs were found to merge.")

    primary_counts.to_csv(args.outdir / "primary_gene_counts.csv")
    primary_tpm.to_csv(args.outdir / "primary_gene_tpm.csv")
    summary["primary_source"] = chosen

    with open(args.outdir / "count_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"[merge_counts] Done. Primary source: {chosen} ({primary_counts.shape[0]} genes x {primary_counts.shape[1]} samples)")


if __name__ == "__main__":
    main()
