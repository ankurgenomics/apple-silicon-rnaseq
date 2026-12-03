#!/usr/bin/env python3
"""
Multi-threaded bulk RNA-seq Differential Expression Analysis using PyDESeq2.
Generates per-contrast DE tables, normalized counts, publication-ready 300-DPI
(PNG + vector PDF) labeled Volcano plots, MA plots, and summary JSON.
"""

import argparse
import inspect
import itertools
import json
from pathlib import Path
from typing import List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Publication-ready matplotlib styling
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 1.0,
        "axes.labelsize": 11,
        "axes.titlesize": 13,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "legend.fontsize": 9.5,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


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

    primary_var = design_cols[-1]
    levels = list(dict.fromkeys(metadata[primary_var].astype(str).tolist()))
    if len(levels) < 2:
        return []
    contrasts = []
    for ctrl, treat in itertools.combinations(levels, 2):
        contrasts.append((f"{treat}_vs_{ctrl}", primary_var, treat, ctrl))
    return contrasts


def plot_volcano(res_df: pd.DataFrame, title: str, padj_cut: float, lfc_cut: float, out_base: Path):
    """Publication-ready Volcano Plot (300 DPI PNG + vector PDF) with top gene labels."""
    df = res_df.dropna(subset=["log2FoldChange", "padj"]).copy()
    if df.empty:
        return
    df["neg_log10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

    up = (df["padj"] < padj_cut) & (df["log2FoldChange"] >= lfc_cut)
    down = (df["padj"] < padj_cut) & (df["log2FoldChange"] <= -lfc_cut)
    ns = ~(up | down)

    # Colorblind-safe Okabe-Ito inspired palette
    c_up = "#d55e00"    # Vermilion
    c_down = "#0072b2"  # Blue
    c_ns = "#cbd5e1"    # Slate gray

    fig, ax = plt.subplots(figsize=(7.8, 6.0), dpi=300)
    ax.scatter(
        df.loc[ns, "log2FoldChange"], df.loc[ns, "neg_log10_padj"],
        s=10, alpha=0.45, color=c_ns, edgecolors="none", rasterized=True,
        label=f"Not Significant ({ns.sum():,})",
    )
    ax.scatter(
        df.loc[up, "log2FoldChange"], df.loc[up, "neg_log10_padj"],
        s=18, alpha=0.82, color=c_up, edgecolors="white", linewidths=0.25,
        label=f"Up-regulated ({up.sum():,})",
    )
    ax.scatter(
        df.loc[down, "log2FoldChange"], df.loc[down, "neg_log10_padj"],
        s=18, alpha=0.82, color=c_down, edgecolors="white", linewidths=0.25,
        label=f"Down-regulated ({down.sum():,})",
    )

    ax.axvline(lfc_cut, color="#475569", linestyle="--", linewidth=0.9, alpha=0.8)
    ax.axvline(-lfc_cut, color="#475569", linestyle="--", linewidth=0.9, alpha=0.8)
    ax.axhline(-np.log10(padj_cut), color="#475569", linestyle="--", linewidth=0.9, alpha=0.8)

    # Annotate top 6 up- and top 6 down-regulated genes with clean staggered offsets
    top_up = df.loc[up].sort_values("padj").head(6)
    top_dn = df.loc[down].sort_values("padj").head(6)
    for rank, (gene_id, row) in enumerate(top_up.iterrows()):
        dx = 6 if rank % 2 == 0 else -42
        dy = 6 + (rank % 3) * 6
        ax.annotate(
            str(gene_id),
            xy=(row["log2FoldChange"], row["neg_log10_padj"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.5,
            fontweight="bold",
            color="#7c2d12",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.6),
        )
    for rank, (gene_id, row) in enumerate(top_dn.iterrows()):
        dx = -44 if rank % 2 == 0 else 6
        dy = 6 + (rank % 3) * 6
        ax.annotate(
            str(gene_id),
            xy=(row["log2FoldChange"], row["neg_log10_padj"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.5,
            fontweight="bold",
            color="#1e3a8a",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.6),
        )

    ax.set_title(f"Differential Expression Volcano Plot: {title}", fontweight="bold", pad=28)
    ax.set_xlabel(r"$\log_2$ Fold Change")
    ax.set_ylabel(r"$-\log_{10}(\mathrm{adjusted}\ p\mathrm{-value})$")
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.margins(x=0.10, y=0.10)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.08), ncol=3)
    plt.tight_layout()
    fig.savefig(out_base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(out_base.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_ma(res_df: pd.DataFrame, title: str, padj_cut: float, lfc_cut: float, out_base: Path):
    """Publication-ready MA Plot (log2FoldChange vs log10 baseMean)."""
    df = res_df.dropna(subset=["baseMean", "log2FoldChange", "padj"]).copy()
    df = df[df["baseMean"] > 0]
    if df.empty:
        return
    df["log10_mean"] = np.log10(df["baseMean"] + 1.0)
    up = (df["padj"] < padj_cut) & (df["log2FoldChange"] >= lfc_cut)
    down = (df["padj"] < padj_cut) & (df["log2FoldChange"] <= -lfc_cut)
    ns = ~(up | down)

    fig, ax = plt.subplots(figsize=(7.8, 5.4), dpi=300)
    ax.scatter(
        df.loc[ns, "log10_mean"], df.loc[ns, "log2FoldChange"],
        s=9, alpha=0.35, color="#cbd5e1", edgecolors="none", rasterized=True,
        label=f"Not Significant ({ns.sum():,})",
    )
    ax.scatter(
        df.loc[up, "log10_mean"], df.loc[up, "log2FoldChange"],
        s=15, alpha=0.80, color="#d55e00", edgecolors="none",
        label=f"Up-regulated ({up.sum():,})",
    )
    ax.scatter(
        df.loc[down, "log10_mean"], df.loc[down, "log2FoldChange"],
        s=15, alpha=0.80, color="#0072b2", edgecolors="none",
        label=f"Down-regulated ({down.sum():,})",
    )
    ax.axhline(0, color="#334155", linewidth=1.0)
    ax.axhline(lfc_cut, color="#64748b", linestyle="--", linewidth=0.8, alpha=0.8)
    ax.axhline(-lfc_cut, color="#64748b", linestyle="--", linewidth=0.8, alpha=0.8)

    ax.set_title(f"MA Plot (Expression Level vs. Fold Change): {title}", fontweight="bold", pad=12)
    ax.set_xlabel(r"$\log_{10}(\mathrm{Mean\ Normalized\ Counts} + 1)$")
    ax.set_ylabel(r"$\log_2$ Fold Change")
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", loc="upper right")
    plt.tight_layout()
    fig.savefig(out_base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(out_base.with_suffix(".pdf"), bbox_inches="tight")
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

    # Filter lowly expressed genes (>= 10 counts in at least 2 samples)
    keep_genes = (counts >= 10).sum(axis=1) >= 2
    counts_filt = counts.loc[keep_genes].round().astype(int)

    contrasts = build_contrasts(meta, args.contrasts, design_cols)
    summary = {
        "n_samples": len(common_samples),
        "n_genes_input": int(counts.shape[0]),
        "n_genes_filtered": int(counts_filt.shape[0]),
        "design": design_cols,
        "padj_cutoff": args.padj_cutoff,
        "lfc_cutoff": args.lfc_cutoff,
        "contrasts": [],
        "status": "ok",
    }

    if len(common_samples) < 4 or not contrasts:
        summary["status"] = "skipped_insufficient_replicates_or_contrasts"
        with open(args.outdir / "de_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2)
        print("[pydeseq2] Skipped DE: need at least 2 conditions with replicates.")
        return

    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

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
        up_df = sig[(sig["padj"] < args.padj_cutoff) & (sig["log2FoldChange"] >= args.lfc_cutoff)]
        down_df = sig[(sig["padj"] < args.padj_cutoff) & (sig["log2FoldChange"] <= -args.lfc_cutoff)]

        plot_volcano(
            res_df,
            title=f"{treat} vs {ctrl}",
            padj_cut=args.padj_cutoff,
            lfc_cut=args.lfc_cutoff,
            out_base=args.outdir / f"volcano_{name}",
        )
        plot_ma(
            res_df,
            title=f"{treat} vs {ctrl}",
            padj_cut=args.padj_cutoff,
            lfc_cut=args.lfc_cutoff,
            out_base=args.outdir / f"ma_plot_{name}",
        )
        summary["contrasts"].append(
            {
                "name": name,
                "variable": var,
                "treatment": treat,
                "control": ctrl,
                "up": int(len(up_df)),
                "down": int(len(down_df)),
                "top_up_genes": up_df.sort_values("padj").head(5).index.tolist(),
                "top_down_genes": down_df.sort_values("padj").head(5).index.tolist(),
            }
        )

    with open(args.outdir / "de_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print(f"[pydeseq2] Completed {len(contrasts)} contrast(s) with 300-DPI PNG + vector PDF plots.")


if __name__ == "__main__":
    main()
