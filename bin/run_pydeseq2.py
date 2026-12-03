#!/usr/bin/env python3
"""
Multi-threaded bulk RNA-seq Differential Expression Analysis using PyDESeq2.
Generates per-contrast DE tables, normalized counts, volcano plots, and summary JSON.
"""

import argparse
import itertools
import json
from pathlib import Path
from typing import List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def build_contrasts(
    metadata: pd.DataFrame, contrasts_path: Path | None, design_cols: List[str]
) -> List[Tuple[str, str, str, str]]:
    if contrasts_path and contrasts_path.exists():
        cdf = pd.read_csv(contrasts_path)
        return [
            (
                str(r["contrast_name"]),
                str(r["variable"]),
                str(r["treatment"]),
                str(r["control"]),
            )
            for _, r in cdf.iterrows()
        ]

    # Auto-generate pairwise contrasts for the primary condition variable
    primary_var = design_cols[-1]
    levels = list(dict.fromkeys(metadata[primary_var].astype(str).tolist()))
    if len(levels) < 2:
        return []
    contrasts = []
    for ctrl, treat in itertools.combinations(levels, 2):
        contrasts.append((f"{treat}_vs_{ctrl}", primary_var, treat, ctrl))
    return contrasts


def plot_volcano(res_df: pd.DataFrame, title: str, padj_cut: float, lfc_cut: float, out_png: Path):
    df = res_df.dropna(subset=["log2FoldChange", "padj"]).copy()
    if df.empty:
        return
    df["neg_log10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

    up = (df["padj"] < padj_cut) & (df["log2FoldChange"] >= lfc_cut)
    down = (df["padj"] < padj_cut) & (df["log2FoldChange"] <= -lfc_cut)
    ns = ~(up | down)

    fig, ax = plt.subplots(figsize=(8, 6), dpi=150)
    ax.scatter(df.loc[ns, "log2FoldChange"], df.loc[ns, "neg_log10_padj"], s=8, alpha=0.45, color="#94a3b8", label=f"NS ({ns.sum()})")
    ax.scatter(df.loc[up, "log2FoldChange"], df.loc[up, "neg_log10_padj"], s=12, alpha=0.8, color="#ef4444", label=f"Up ({up.sum()})")
    ax.scatter(df.loc[down, "log2FoldChange"], df.loc[down, "neg_log10_padj"], s=12, alpha=0.8, color="#3b82f6", label=f"Down ({down.sum()})")

    ax.axvline(lfc_cut, color="#64748b", linestyle="--", linewidth=0.9)
    ax.axvline(-lfc_cut, color="#64748b", linestyle="--", linewidth=0.9)
    ax.axhline(-np.log10(padj_cut), color="#64748b", linestyle="--", linewidth=0.9)

    ax.set_title(f"Volcano Plot: {title}", fontsize=13, fontweight="bold")
    ax.set_xlabel("log2 Fold Change")
    ax.set_ylabel("-log10(adjusted p-value)")
    ax.legend(frameon=True)
    plt.tight_layout()
    fig.savefig(out_png)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Run PyDESeq2 differential expression.")
    parser.add_argument("--counts", required=True, type=Path)
    parser.add_argument("--samplesheet", required=True, type=Path)
    parser.add_argument("--contrasts", type=Path, default=None)
    parser.add_argument("--design", default="condition")
    parser.add_argument("--padj-cutoff", type=float, default=0.05)
    parser.add_argument("--lfc-cutoff", type=float, default=1.0)
    parser.add_argument("--cpus", type=int, default=4)
    parser.add_argument("--outdir", type=Path, default=Path("de_results"))
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(args.counts, index_col=0)
    meta = pd.read_csv(args.samplesheet).set_index("sample")

    common_samples = [s for s in meta.index if s in counts.columns]
    counts = counts[common_samples]
    meta = meta.loc[common_samples].copy()

    design_cols = [c.strip() for c in args.design.replace("~", "").split("+") if c.strip()]
    for col in design_cols:
        if col not in meta.columns:
            raise ValueError(f"Design column '{col}' not found in samplesheet columns: {list(meta.columns)}")
        meta[col] = meta[col].astype(str)

    # Filter lowly expressed genes
    keep_genes = (counts >= 10).sum(axis=1) >= 2
    counts_filt = counts.loc[keep_genes].round().astype(int)

    contrasts = build_contrasts(meta, args.contrasts, design_cols)
    summary = {
        "n_samples": len(common_samples),
        "n_genes_input": int(counts.shape[0]),
        "n_genes_filtered": int(counts_filt.shape[0]),
        "design": design_cols,
        "contrasts": [],
        "status": "ok",
    }

    if len(common_samples) < 4 or not contrasts:
        summary["status"] = "skipped_insufficient_replicates_or_contrasts"
        with open(args.outdir / "de_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2)
        print("[pydeseq2] Skipped DE: need at least 2 conditions with replicates.")
        return

    import inspect
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    # PyDESeq2 expects samples x genes; support both >=0.5 (design="~a + b") and 0.4.x (design_factors=[...])
    counts_t = counts_filt.T
    dds_sig = inspect.signature(DeseqDataSet.__init__).parameters
    dds_kwargs = {
        "counts": counts_t,
        "metadata": meta,
        "refit_cooks": True,
        "n_cpus": args.cpus,
    }
    if "design" in dds_sig:
        dds_kwargs["design"] = "~" + " + ".join(design_cols)
    else:
        dds_kwargs["design_factors"] = design_cols

    dds = DeseqDataSet(**dds_kwargs)
    dds.deseq2()

    # Save DESeq2 normalized counts (genes x samples)
    norm_counts = pd.DataFrame(
        dds.layers["normed_counts"].T,
        index=counts_filt.index,
        columns=counts_filt.columns,
    )
    norm_counts.index.name = "gene_id"
    norm_counts.to_csv(args.outdir / "deseq2_normalized_counts.csv")

    for name, var, treat, ctrl in contrasts:
        stat_res = DeseqStats(dds, contrast=[var, treat, ctrl], n_cpus=args.cpus)
        stat_res.summary()
        res_df = stat_res.results_df.sort_values("padj", na_position="last")
        res_df.index.name = "gene_id"
        res_df.to_csv(args.outdir / f"DE_{name}.csv")

        sig = res_df.dropna(subset=["padj", "log2FoldChange"])
        n_up = int(((sig["padj"] < args.padj_cutoff) & (sig["log2FoldChange"] >= args.lfc_cutoff)).sum())
        n_down = int(((sig["padj"] < args.padj_cutoff) & (sig["log2FoldChange"] <= -args.lfc_cutoff)).sum())

        plot_volcano(
            res_df,
            title=f"{treat} vs {ctrl}",
            padj_cut=args.padj_cutoff,
            lfc_cut=args.lfc_cutoff,
            out_png=args.outdir / f"volcano_{name}.png",
        )
        summary["contrasts"].append(
            {"name": name, "variable": var, "treatment": treat, "control": ctrl, "up": n_up, "down": n_down}
        )

    with open(args.outdir / "de_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print(f"[pydeseq2] Completed {len(contrasts)} contrast(s).")


if __name__ == "__main__":
    main()
