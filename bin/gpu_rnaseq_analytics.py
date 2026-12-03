#!/usr/bin/env python3
"""
Apple Silicon GPU-Accelerated Downstream RNA-seq Analytics (MLX + PyTorch MPS)
==============================================================================
Produces publication-ready 300-DPI PNG + vector PDF figures:
  1. Library Size & Expression Distribution QC Panel (library_qc_panel.png/.pdf)
  2. PCA Scatter Plot with condition centroids & variance explained (pca_plot.png/.pdf)
  3. PCA Scree & Cumulative Variance Plot (pca_scree.png/.pdf)
  4. Sample-to-Sample Pearson Correlation Clustermap with condition color bar (sample_correlation_heatmap.png/.pdf)
  5. Top 50 Most Variable Genes Hierarchically Clustered Z-Score Heatmap (top_variable_genes_heatmap.png/.pdf)
  6. JSON hardware/memory telemetry report (gpu_telemetry.json)
"""

import argparse
import json
import platform
import time
from pathlib import Path
from typing import Dict, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

# Colorblind-safe Okabe-Ito palette
OKABE_ITO = ["#0072b2", "#d55e00", "#009e73", "#cc79a7", "#e69f00", "#56b4e9", "#f0e442", "#000000"]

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


# =====================================================================================
# Backend Initialization & Unified GPU Memory Limit Enforcement
# =====================================================================================
def init_compute_backend(
    gpu_enabled: bool,
    requested_backend: str,
    memory_fraction: float,
    memory_limit_gb: Optional[float],
) -> Dict:
    info = {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "requested_backend": requested_backend,
        "active_backend": "cpu",
        "gpu_enabled": gpu_enabled,
        "memory_fraction": memory_fraction,
        "memory_limit_gb": memory_limit_gb,
        "device_info": {},
    }

    if not gpu_enabled or requested_backend == "cpu":
        return info

    # 1. Apple MLX (Native Apple Silicon Metal + Unified Memory)
    if requested_backend in ("auto", "mlx"):
        try:
            import mlx.core as mx

            if mx.metal.is_available():
                dev_info = mx.metal.device_info() if hasattr(mx.metal, "device_info") else {}
                rec_max_bytes = int(dev_info.get("max_recommended_working_set_size", 0))
                if rec_max_bytes > 0:
                    target_bytes = int(rec_max_bytes * memory_fraction)
                    if memory_limit_gb is not None:
                        target_bytes = min(target_bytes, int(memory_limit_gb * (1024 ** 3)))
                    if hasattr(mx, "set_memory_limit"):
                        mx.set_memory_limit(target_bytes)
                    elif hasattr(mx.metal, "set_memory_limit"):
                        mx.metal.set_memory_limit(target_bytes)
                    info["configured_gpu_limit_gb"] = round(target_bytes / (1024 ** 3), 2)
                elif memory_limit_gb is not None:
                    target_bytes = int(memory_limit_gb * (1024 ** 3))
                    if hasattr(mx, "set_memory_limit"):
                        mx.set_memory_limit(target_bytes)
                    info["configured_gpu_limit_gb"] = round(memory_limit_gb, 2)

                info["active_backend"] = "mlx"
                info["device_info"] = {k: str(v) for k, v in dev_info.items()}
                return info
        except Exception as exc:
            info["mlx_fallback_reason"] = str(exc)

    # 2. PyTorch MPS (Apple Metal Performance Shaders)
    if requested_backend in ("auto", "mps"):
        try:
            import torch

            if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
                if hasattr(torch.mps, "set_per_process_memory_fraction"):
                    torch.mps.set_per_process_memory_fraction(float(memory_fraction))
                info["active_backend"] = "mps"
                info["device_info"] = {"pytorch_version": torch.__version__, "mps_available": True}
                return info
        except Exception as exc:
            info["mps_fallback_reason"] = str(exc)

    return info


# =====================================================================================
# GPU-Accelerated Matrix Computations (MLX / MPS / CPU)
# =====================================================================================
def compute_analytics_mlx(
    expr_np: np.ndarray, n_pcs: int, top_var_genes: int
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    import mlx.core as mx

    x = mx.array(expr_np.astype(np.float32))
    log_x = mx.log2(x + 1.0)

    mean_g = mx.mean(log_x, axis=1, keepdims=True)
    centered_g = log_x - mean_g
    var_g = mx.mean(centered_g * centered_g, axis=1)
    mx.eval(var_g)
    var_np = np.array(var_g)

    k_genes = min(top_var_genes, expr_np.shape[0])
    top_idx = np.argsort(var_np)[::-1][:k_genes]
    top_log = log_x[mx.array(top_idx), :]

    s_mean = mx.mean(top_log, axis=0, keepdims=True)
    s_cent = top_log - s_mean
    s_norm = mx.sqrt(mx.sum(s_cent * s_cent, axis=0, keepdims=True)) + 1e-8
    s_unit = s_cent / s_norm
    corr_mat = mx.matmul(mx.transpose(s_unit), s_unit)

    samples_x_genes = mx.transpose(top_log)
    g_mean = mx.mean(samples_x_genes, axis=0, keepdims=True)
    X_c = samples_x_genes - g_mean
    gram = mx.matmul(X_c, mx.transpose(X_c))
    mx.eval(corr_mat, gram, top_log, log_x)

    gram_np = np.array(gram, dtype=np.float64)
    eigvals, eigvecs = np.linalg.eigh(gram_np)
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0.0)
    eigvecs = eigvecs[:, order]

    n_comp = min(n_pcs, eigvecs.shape[1])
    pcs = eigvecs[:, :n_comp] * np.sqrt(eigvals[:n_comp])[np.newaxis, :]
    evr = eigvals[:n_comp] / (eigvals.sum() + 1e-12)

    corr_np = np.array(corr_mat)
    top_log_np = np.array(top_log)
    log_all_np = np.array(log_x)

    if hasattr(mx, "clear_cache"):
        mx.clear_cache()
    elif hasattr(mx.metal, "clear_cache"):
        mx.metal.clear_cache()

    return top_idx, top_log_np, log_all_np, pcs, evr, corr_np


def compute_analytics_mps(
    expr_np: np.ndarray, n_pcs: int, top_var_genes: int
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    import torch

    device = torch.device("mps")
    x = torch.tensor(expr_np, dtype=torch.float32, device=device)
    log_x = torch.log2(x + 1.0)

    var_g = torch.var(log_x, dim=1, unbiased=False)
    k_genes = min(top_var_genes, expr_np.shape[0])
    top_idx_t = torch.topk(var_g, k=k_genes).indices
    top_log = log_x[top_idx_t, :]

    s_cent = top_log - top_log.mean(dim=0, keepdim=True)
    s_unit = s_cent / (torch.norm(s_cent, dim=0, keepdim=True) + 1e-8)
    corr_mat = torch.matmul(s_unit.T, s_unit)

    X_c = top_log.T - top_log.T.mean(dim=0, keepdim=True)
    gram = torch.matmul(X_c, X_c.T).cpu().numpy().astype(np.float64)

    eigvals, eigvecs = np.linalg.eigh(gram)
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0.0)
    eigvecs = eigvecs[:, order]

    n_comp = min(n_pcs, eigvecs.shape[1])
    pcs = eigvecs[:, :n_comp] * np.sqrt(eigvals[:n_comp])[np.newaxis, :]
    evr = eigvals[:n_comp] / (eigvals.sum() + 1e-12)

    top_idx = top_idx_t.cpu().numpy()
    top_log_np = top_log.cpu().numpy()
    log_all_np = log_x.cpu().numpy()
    corr_np = corr_mat.cpu().numpy()

    if hasattr(torch.mps, "empty_cache"):
        torch.mps.empty_cache()

    return top_idx, top_log_np, log_all_np, pcs, evr, corr_np


def compute_analytics_cpu(
    expr_np: np.ndarray, n_pcs: int, top_var_genes: int
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    log_x = np.log2(expr_np.astype(np.float32) + 1.0)
    var_g = np.var(log_x, axis=1)
    k_genes = min(top_var_genes, expr_np.shape[0])
    top_idx = np.argsort(var_g)[::-1][:k_genes]
    top_log = log_x[top_idx, :]

    s_cent = top_log - top_log.mean(axis=0, keepdims=True)
    s_unit = s_cent / (np.linalg.norm(s_cent, axis=0, keepdims=True) + 1e-8)
    corr_np = s_unit.T @ s_unit

    X_c = top_log.T - top_log.T.mean(axis=0, keepdims=True)
    gram = (X_c @ X_c.T).astype(np.float64)
    eigvals, eigvecs = np.linalg.eigh(gram)
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0.0)
    eigvecs = eigvecs[:, order]

    n_comp = min(n_pcs, eigvecs.shape[1])
    pcs = eigvecs[:, :n_comp] * np.sqrt(eigvals[:n_comp])[np.newaxis, :]
    evr = eigvals[:n_comp] / (eigvals.sum() + 1e-12)
    return top_idx, top_log, log_x, pcs, evr, corr_np


# =====================================================================================
# Publication-Ready Visualizations (300 DPI PNG + Vector PDF)
# =====================================================================================
def make_plots(
    counts_df: pd.DataFrame,
    log_all_np: np.ndarray,
    pcs: np.ndarray,
    evr: np.ndarray,
    corr_np: np.ndarray,
    top_log_np: np.ndarray,
    top_gene_names: list,
    sample_names: list,
    meta: pd.DataFrame,
    backend_name: str,
    outdir: Path,
):
    cond_series = (
        meta.loc[sample_names, "condition"].astype(str)
        if "condition" in meta.columns
        else pd.Series(["all_samples"] * len(sample_names), index=sample_names)
    )
    unique_conds = list(dict.fromkeys(cond_series.tolist()))
    cond_palette = {c: OKABE_ITO[i % len(OKABE_ITO)] for i, c in enumerate(unique_conds)}
    sample_colors = pd.Series([cond_palette[c] for c in cond_series], index=sample_names, name="Condition")

    # 1. Library Size & Log2(TPM+1) Distribution QC Panel
    lib_millions = counts_df[sample_names].sum(axis=0) / 1e6
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8), dpi=300)
    bar_cols = [cond_palette[cond_series[s]] for s in sample_names]
    ax1.bar(range(len(sample_names)), lib_millions.values, color=bar_cols, edgecolor="#1e293b", linewidth=0.6)
    ax1.set_xticks(range(len(sample_names)))
    ax1.set_xticklabels(sample_names, rotation=45, ha="right")
    ax1.set_ylabel("Total Assigned Reads (Millions)")
    ax1.set_title("A. Sequencing Library Size per Sample", fontweight="bold", pad=10)
    ax1.grid(axis="y", linestyle=":", alpha=0.4)

    box_data = [log_all_np[:, i] for i in range(len(sample_names))]
    bp = ax2.boxplot(box_data, patch_artist=True, showfliers=False, medianprops=dict(color="#0f172a", linewidth=1.4))
    for patch, c in zip(bp["boxes"], bar_cols):
        patch.set_facecolor(c)
        patch.set_alpha(0.75)
    ax2.set_xticks(range(1, len(sample_names) + 1))
    ax2.set_xticklabels(sample_names, rotation=45, ha="right")
    ax2.set_ylabel(r"$\log_2(\mathrm{TPM} + 1)$")
    ax2.set_title("B. Normalized Expression Distribution", fontweight="bold", pad=10)
    ax2.grid(axis="y", linestyle=":", alpha=0.4)

    legend_handles = [mpatches.Patch(color=cond_palette[c], label=c) for c in unique_conds]
    fig.legend(handles=legend_handles, title="Condition", loc="upper center", ncol=min(6, len(unique_conds)), frameon=False, bbox_to_anchor=(0.5, 1.07))
    plt.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(outdir / "library_qc_panel.png", dpi=300, bbox_inches="tight")
    fig.savefig(outdir / "library_qc_panel.pdf", bbox_inches="tight")
    plt.close(fig)

    # 2. PCA Scatter Plot with Condition Centroids
    if pcs.shape[1] >= 2:
        pca_df = pd.DataFrame({"PC1": pcs[:, 0], "PC2": pcs[:, 1], "sample": sample_names, "condition": cond_series.values})
        fig, ax = plt.subplots(figsize=(7.6, 5.8), dpi=300)
        for cond in unique_conds:
            sub = pca_df[pca_df["condition"] == cond]
            ax.scatter(
                sub["PC1"], sub["PC2"], s=115, color=cond_palette[cond],
                edgecolors="white", linewidths=1.0, alpha=0.92, label=cond, zorder=3,
            )
            # Mark group centroid
            ax.scatter(
                sub["PC1"].mean(), sub["PC2"].mean(), s=190, marker="X",
                color=cond_palette[cond], edgecolors="#0f172a", linewidths=0.9, zorder=4,
            )
        for _, row in pca_df.iterrows():
            ax.annotate(
                str(row["sample"]),
                xy=(row["PC1"], row["PC2"]),
                xytext=(6, 5),
                textcoords="offset points",
                fontsize=8.2,
                color="#1e293b",
            )
        ax.axhline(0, color="#cbd5e1", linestyle="--", linewidth=0.8, zorder=1)
        ax.axvline(0, color="#cbd5e1", linestyle="--", linewidth=0.8, zorder=1)
        ax.set_xlabel(f"PC1 ({evr[0] * 100:.1f}% variance explained)")
        ax.set_ylabel(f"PC2 ({evr[1] * 100:.1f}% variance explained)")
        ax.set_title(f"Principal Component Analysis (Backend: {backend_name.upper()})", fontweight="bold", pad=12)
        ax.margins(x=0.14, y=0.12)
        ax.grid(True, linestyle=":", alpha=0.35)
        ax.legend(title="Condition (✕ = centroid)", frameon=True, facecolor="white", edgecolor="#e2e8f0")
        plt.tight_layout()
        fig.savefig(outdir / "pca_plot.png", dpi=300, bbox_inches="tight")
        fig.savefig(outdir / "pca_plot.pdf", bbox_inches="tight")
        plt.close(fig)

    # 3. PCA Scree + Cumulative Variance Plot
    n_show = min(len(evr), 10)
    x_idx = np.arange(1, n_show + 1)
    cum_var = np.cumsum(evr[:n_show]) * 100.0
    fig, ax1 = plt.subplots(figsize=(7.4, 4.6), dpi=300)
    bars = ax1.bar(x_idx, evr[:n_show] * 100.0, color="#0072b2", alpha=0.85, width=0.58, label="Individual PC %")
    for b, v in zip(bars, evr[:n_show] * 100.0):
        ax1.text(b.get_x() + b.get_width() / 2, v + 1.2, f"{v:.1f}%", ha="center", va="bottom", fontsize=8, color="#1e293b")
    ax1.set_xticks(x_idx)
    ax1.set_xticklabels([f"PC{i}" for i in x_idx])
    ax1.set_ylabel("Individual Variance Explained (%)", color="#0072b2")
    ax1.set_ylim(0, max(105, float((evr[:n_show] * 100).max()) + 15))
    ax1.grid(axis="y", linestyle=":", alpha=0.35)

    ax2 = ax1.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(x_idx, cum_var, color="#d55e00", marker="o", linewidth=2.0, label="Cumulative %")
    ax2.set_ylabel("Cumulative Variance Explained (%)", color="#d55e00")
    ax2.set_ylim(0, 108)
    ax1.set_title("PCA Scree & Cumulative Variance Explained", fontweight="bold", pad=12)
    plt.tight_layout()
    fig.savefig(outdir / "pca_scree.png", dpi=300, bbox_inches="tight")
    fig.savefig(outdir / "pca_scree.pdf", bbox_inches="tight")
    plt.close(fig)

    # 4. Sample-to-Sample Pearson Correlation Clustermap with Condition Color Bar
    corr_df = pd.DataFrame(corr_np, index=sample_names, columns=sample_names)
    corr_df.to_csv(outdir / "sample_correlation_matrix.csv")
    vmin = max(0.0, round(float(corr_np.min()) - 0.03, 2))
    g_corr = sns.clustermap(
        corr_df,
        cmap="RdYlBu_r",
        vmin=vmin,
        vmax=1.0,
        row_colors=sample_colors,
        col_colors=sample_colors,
        annot=(len(sample_names) <= 14),
        fmt=".2f",
        annot_kws={"size": 7.5},
        linewidths=0.4,
        figsize=(max(6.8, len(sample_names) * 0.62), max(6.2, len(sample_names) * 0.58)),
        cbar_kws={"label": "Pearson r"},
    )
    g_corr.fig.suptitle(f"Sample-to-Sample Correlation Clustermap ({backend_name.upper()})", y=1.02, fontweight="bold", fontsize=13)
    g_corr.fig.savefig(outdir / "sample_correlation_heatmap.png", dpi=300, bbox_inches="tight")
    g_corr.fig.savefig(outdir / "sample_correlation_heatmap.pdf", bbox_inches="tight")
    plt.close(g_corr.fig)

    # 5. Top 50 Most Variable Genes Hierarchically Clustered Z-Score Heatmap
    n_heat = min(50, top_log_np.shape[0])
    heat_mat = top_log_np[:n_heat, :]
    row_std = heat_mat.std(axis=1, keepdims=True) + 1e-8
    z_mat = np.clip((heat_mat - heat_mat.mean(axis=1, keepdims=True)) / row_std, -2.5, 2.5)
    z_df = pd.DataFrame(z_mat, index=top_gene_names[:n_heat], columns=sample_names)

    g_heat = sns.clustermap(
        z_df,
        cmap="RdBu_r",
        center=0.0,
        col_colors=sample_colors,
        yticklabels=True,
        xticklabels=True,
        linewidths=0.15,
        figsize=(max(7.6, len(sample_names) * 0.62), 11.2),
        cbar_kws={"label": "Row Z-score (log2 TPM)"},
    )
    g_heat.ax_heatmap.tick_params(axis="y", labelsize=7.5)
    g_heat.ax_heatmap.tick_params(axis="x", labelsize=9.0, rotation=45)
    g_heat.fig.suptitle(f"Top {n_heat} Most Variable Genes (Hierarchically Clustered)", y=1.01, fontweight="bold", fontsize=13)
    g_heat.fig.savefig(outdir / "top_variable_genes_heatmap.png", dpi=300, bbox_inches="tight")
    g_heat.fig.savefig(outdir / "top_variable_genes_heatmap.pdf", bbox_inches="tight")
    plt.close(g_heat.fig)


def main():
    parser = argparse.ArgumentParser(description="Apple Silicon GPU-accelerated RNA-seq analytics.")
    parser.add_argument("--counts", required=True, type=Path)
    parser.add_argument("--tpm", required=True, type=Path)
    parser.add_argument("--samplesheet", required=True, type=Path)
    parser.add_argument("--de-dir", type=Path, default=None)
    parser.add_argument("--gpu-enabled", dest="gpu_enabled", action="store_true", default=True)
    parser.add_argument("--no-gpu", dest="gpu_enabled", action="store_false")
    parser.add_argument("--gpu-backend", choices=["auto", "mlx", "mps", "cpu"], default="auto")
    parser.add_argument("--gpu-memory-fraction", type=float, default=0.65)
    parser.add_argument("--gpu-memory-limit-gb", type=float, default=None)
    parser.add_argument("--n-pcs", type=int, default=20)
    parser.add_argument("--top-var-genes", type=int, default=5000)
    parser.add_argument("--outdir", type=Path, default=Path("gpu_report"))
    args = parser.parse_args()

    t0 = time.perf_counter()
    args.outdir.mkdir(parents=True, exist_ok=True)

    backend_info = init_compute_backend(
        gpu_enabled=args.gpu_enabled,
        requested_backend=args.gpu_backend,
        memory_fraction=args.gpu_memory_fraction,
        memory_limit_gb=args.gpu_memory_limit_gb,
    )
    active = backend_info["active_backend"]
    print(f"[gpu_analytics] Active backend: {active.upper()} | Config: {json.dumps(backend_info)}")

    counts_df = pd.read_csv(args.counts, index_col=0)
    tpm_df = pd.read_csv(args.tpm, index_col=0)
    meta = pd.read_csv(args.samplesheet).set_index("sample")
    sample_names = [s for s in meta.index if s in tpm_df.columns]
    tpm_df = tpm_df[sample_names]
    counts_df = counts_df[sample_names]

    expr_np = tpm_df.to_numpy(dtype=np.float32)

    t_compute_start = time.perf_counter()
    if active == "mlx":
        top_idx, top_log_np, log_all_np, pcs, evr, corr_np = compute_analytics_mlx(expr_np, args.n_pcs, args.top_var_genes)
    elif active == "mps":
        top_idx, top_log_np, log_all_np, pcs, evr, corr_np = compute_analytics_mps(expr_np, args.n_pcs, args.top_var_genes)
    else:
        top_idx, top_log_np, log_all_np, pcs, evr, corr_np = compute_analytics_cpu(expr_np, args.n_pcs, args.top_var_genes)
    compute_sec = time.perf_counter() - t_compute_start

    top_gene_names = tpm_df.index[top_idx].tolist()
    pca_cols = [f"PC{i + 1}" for i in range(pcs.shape[1])]
    pca_out = pd.DataFrame(pcs, index=sample_names, columns=pca_cols)
    pca_out.index.name = "sample"
    pca_out.to_csv(args.outdir / "pca_coordinates.csv")

    pd.DataFrame(
        {"PC": pca_cols, "explained_variance_ratio": evr}
    ).to_csv(args.outdir / "pca_variance_explained.csv", index=False)

    make_plots(
        counts_df=counts_df,
        log_all_np=log_all_np,
        pcs=pcs,
        evr=evr,
        corr_np=corr_np,
        top_log_np=top_log_np,
        top_gene_names=top_gene_names,
        sample_names=sample_names,
        meta=meta,
        backend_name=active,
        outdir=args.outdir,
    )

    telemetry = {
        **backend_info,
        "n_genes_total": int(tpm_df.shape[0]),
        "n_top_variable_genes": int(len(top_gene_names)),
        "n_samples": int(len(sample_names)),
        "pc1_var_pct": round(float(evr[0] * 100.0), 2) if len(evr) > 0 else 0.0,
        "pc2_var_pct": round(float(evr[1] * 100.0), 2) if len(evr) > 1 else 0.0,
        "min_sample_corr": round(float(corr_np.min()), 4),
        "compute_seconds": round(compute_sec, 4),
        "total_seconds": round(time.perf_counter() - t0, 4),
    }
    with open(args.outdir / "gpu_telemetry.json", "w", encoding="utf-8") as fh:
        json.dump(telemetry, fh, indent=2)

    print(f"[gpu_analytics] Finished in {telemetry['total_seconds']}s (compute: {telemetry['compute_seconds']}s on {active.upper()})")


if __name__ == "__main__":
    main()
