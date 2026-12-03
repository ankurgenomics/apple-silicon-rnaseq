#!/usr/bin/env python3
"""
Quick Smoke Test for Apple Silicon GPU Analytics (MLX / MPS / CPU)
Generates a synthetic 20,000-gene x 12-sample RNA-seq dataset and runs
`bin/gpu_rnaseq_analytics.py` to verify your Mac GPU and memory cap settings.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def main():
    rng = np.random.default_rng(42)
    n_genes = 20000
    samples = [f"CTRL_{i}" for i in range(1, 7)] + [f"TREAT_{i}" for i in range(1, 7)]
    conditions = ["control"] * 6 + ["treated"] * 6
    genes = [f"GENE_{i:05d}" for i in range(1, n_genes + 1)]

    # Simulate realistic RNA-seq expression with clear condition shift on first 500 genes
    base_tpm = rng.lognormal(mean=2.0, sigma=1.8, size=(n_genes, len(samples)))
    base_tpm[:250, 6:] *= 4.0
    base_tpm[250:500, 6:] *= 0.25

    counts = np.round(base_tpm * 10).astype(int)

    out_root = PROJECT_ROOT / "test_gpu_smoke"
    out_root.mkdir(exist_ok=True)

    counts_csv = out_root / "synthetic_counts.csv"
    tpm_csv = out_root / "synthetic_tpm.csv"
    meta_csv = out_root / "synthetic_samplesheet.csv"

    pd.DataFrame(counts, index=genes, columns=samples).rename_axis("gene_id").to_csv(counts_csv)
    pd.DataFrame(base_tpm, index=genes, columns=samples).rename_axis("gene_id").to_csv(tpm_csv)
    pd.DataFrame({"sample": samples, "condition": conditions, "batch": ["b1"] * 12}).to_csv(meta_csv, index=False)

    cmd = [
        sys.executable,
        str(PROJECT_ROOT / "bin" / "gpu_rnaseq_analytics.py"),
        "--counts", str(counts_csv),
        "--tpm", str(tpm_csv),
        "--samplesheet", str(meta_csv),
        "--gpu-enabled",
        "--gpu-backend", "auto",
        "--gpu-memory-fraction", "0.60",
        "--outdir", str(out_root / "gpu_report"),
    ]
    print("Running GPU smoke test:", " ".join(cmd))
    subprocess.run(cmd, check=True)
    print(f"\nSmoke test passed! Inspect outputs in: {out_root / 'gpu_report'}")


if __name__ == "__main__":
    main()
