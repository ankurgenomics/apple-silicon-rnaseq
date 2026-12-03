#!/usr/bin/env python3
"""
Apple Silicon GPU-Focused Bulk RNA-seq Pipeline — Point-and-Click GUI Launcher
Run with: streamlit run app/gui_launcher.py (or double-click Launch_RNAseq_GUI.command on Mac)
"""

import datetime
import json
import os
import platform
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd
import streamlit as st

PROJECT_ROOT = Path(__file__).resolve().parent.parent
HISTORY_FILE = PROJECT_ROOT / ".run_history.json"


def load_run_history() -> list:
    if HISTORY_FILE.exists():
        try:
            return json.loads(HISTORY_FILE.read_text(encoding="utf-8"))
        except Exception:
            return []
    return []


def append_run_history(entry: dict):
    hist = load_run_history()
    hist.insert(0, entry)
    HISTORY_FILE.write_text(json.dumps(hist[:30], indent=2), encoding="utf-8")


def detect_hardware() -> dict:
    info = {
        "os": platform.system(),
        "arch": platform.machine(),
        "cpu_count": os.cpu_count() or 8,
        "perf_cores": None,
        "eff_cores": None,
        "total_ram_gb": 32,
        "wired_limit_mb": "N/A",
        "mlx_available": False,
        "mps_available": False,
        "metalkallisto_ready": shutil.which("metalkallisto") is not None,
        "gpu_name": "Not detected",
    }

    # Detect total RAM
    try:
        import psutil
        info["total_ram_gb"] = max(8, int(round(psutil.virtual_memory().total / (1024 ** 3))))
    except Exception:
        if info["os"] == "Darwin":
            try:
                out = subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip()
                info["total_ram_gb"] = max(8, int(round(int(out) / (1024 ** 3))))
            except Exception:
                pass

    # Detect macOS Apple Silicon P-cores / E-cores and Metal wired limit
    if info["os"] == "Darwin":
        try:
            info["perf_cores"] = int(subprocess.check_output(["sysctl", "-n", "hw.perflevel0.logicalcpu"], text=True).strip())
        except Exception:
            pass
        try:
            info["eff_cores"] = int(subprocess.check_output(["sysctl", "-n", "hw.perflevel1.logicalcpu"], text=True).strip())
        except Exception:
            pass
        try:
            out = subprocess.check_output(["sysctl", "-n", "iogpu.wired_limit_mb"], text=True).strip()
            info["wired_limit_mb"] = f"{out} MB (0 = macOS default ~75%)"
        except Exception:
            pass

    # Detect Apple MLX
    try:
        import mlx.core as mx
        if mx.metal.is_available():
            info["mlx_available"] = True
            dinfo = mx.metal.device_info() if hasattr(mx.metal, "device_info") else {}
            info["gpu_name"] = dinfo.get("architecture", "Apple Silicon Metal GPU")
    except Exception:
        pass

    # Detect PyTorch MPS
    try:
        import torch
        if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
            info["mps_available"] = True
            if info["gpu_name"] == "Not detected":
                info["gpu_name"] = "Apple Silicon MPS GPU"
    except Exception:
        pass

    return info


def hardware_recommendations(hw: dict) -> dict:
    """Compute tailored option recommendations for this specific laptop/Mac."""
    ram = hw["total_ram_gb"]
    p_cores = hw["perf_cores"] or max(2, hw["cpu_count"] - 2)
    mk_ready = hw.get("metalkallisto_ready", False)

    if ram <= 24:
        rec_preset = "mac_16gb"
        rec_aligner = "metalkallisto" if mk_ready else "salmon"
        aligner_advice = (
            f"Your laptop has {ram} GB RAM: **Recommended: `salmon`** (fastest stable, ~4-8 GB RAM) or "
            f"**`metalkallisto`** (experimental Apple Metal GPU pseudoalignment) or **`hisat2`** (~8 GB RAM if BAMs are required). "
            f"**Not recommended:** `star` / `both` for human genomes (~32 GB RAM needed; will swap heavily)."
        )
        rec_gpu_frac = 0.50
        rec_ram_cap = max(8, ram - 4)
        star_ok = False
    elif ram <= 40:
        rec_preset = "mac_32gb"
        rec_aligner = "salmon_hisat2"
        aligner_advice = (
            f"Your laptop has {ram} GB RAM: **Recommended: `salmon`** / **`metalkallisto`** (fastest) or **`salmon_hisat2` / `hisat2`** "
            f"(safe low-RAM BAMs). `star` can work with `--star_max_forks 1`, but close other heavy apps first."
        )
        rec_gpu_frac = 0.60
        rec_ram_cap = max(16, ram - 6)
        star_ok = True
    elif ram <= 56:
        rec_preset = "mac_48gb"
        rec_aligner = "both"
        aligner_advice = (
            f"Your laptop has {ram} GB RAM: **Recommended: `both` (Salmon + STAR)**, **`metalkallisto_star`**, or **`salmon`**. "
            f"Plenty of Unified Memory for human STAR (`--star_max_forks 1`) + featureCounts."
        )
        rec_gpu_frac = 0.65
        rec_ram_cap = ram - 8
        star_ok = True
    elif ram <= 96:
        rec_preset = "mac_64gb"
        rec_aligner = "both"
        aligner_advice = (
            f"Your laptop has {ram} GB RAM: **Recommended: `both` (Salmon + STAR)** or **`metalkallisto_star`**. "
            f"Human STAR index stays warm in Unified RAM page cache with fast performance."
        )
        rec_gpu_frac = 0.70
        rec_ram_cap = ram - 10
        star_ok = True
    elif ram <= 160:
        rec_preset = "mac_128gb"
        rec_aligner = "both"
        aligner_advice = (
            f"Your laptop has {ram} GB RAM: **All aligners run effortlessly!** Recommended: `both` (Salmon + STAR) "
            f"or `metalkallisto_star` with `--star_max_forks 1` (or `2` for huge batches)."
        )
        rec_gpu_frac = 0.75
        rec_ram_cap = ram - 16
        star_ok = True
    else:
        rec_preset = "mac_studio_ultra"
        rec_aligner = "both"
        aligner_advice = (
            f"High-memory Mac ({ram} GB RAM): **All aligners run at peak speed!** Recommended: `both` or `metalkallisto_star`."
        )
        rec_gpu_frac = 0.80
        rec_ram_cap = ram - 16
        star_ok = True

    if hw["mlx_available"]:
        rec_gpu_backend = "mlx"
        gpu_advice = "**Recommended: `auto` or `mlx`** — Apple MLX Metal GPU is active on this Mac (fastest zero-copy Unified Memory)."
    elif hw["mps_available"]:
        rec_gpu_backend = "mps"
        gpu_advice = "**Recommended: `auto` or `mps`** — PyTorch Metal (MPS) is active on this Mac."
    else:
        rec_gpu_backend = "cpu"
        gpu_advice = "No Apple Metal GPU detected on this machine — **Recommended: `auto` or `cpu`** (safe fallback)."

    return {
        "preset": rec_preset,
        "aligner": rec_aligner,
        "aligner_advice": aligner_advice,
        "gpu_backend": rec_gpu_backend,
        "gpu_advice": gpu_advice,
        "gpu_frac": rec_gpu_frac,
        "ram_cap": rec_ram_cap,
        "p_cores": p_cores,
        "star_ok": star_ok,
    }


def main():
    st.set_page_config(
        page_title="Apple Silicon RNA-seq Pipeline",
        page_icon="🧬",
        layout="wide",
    )

    st.title("🧬 Apple Silicon GPU-Focused Bulk RNA-seq Pipeline")
    st.caption(
        "No-code GUI for End-to-End Bulk RNA-seq: FastQC → fastp → MetalKallisto (Apple GPU) / Salmon / STAR / HISAT2 + featureCounts → PyDESeq2 → MLX GPU Analytics. "
        "Hover over any `?` icon to see what an option does and whether it is recommended for this laptop."
    )

    hw = detect_hardware()
    rec = hardware_recommendations(hw)

    # =========================================================================
    # Galaxy-Style Left Sidebar: Run History & (i) Job Provenance Inspector
    # =========================================================================
    with st.sidebar:
        st.header("📜 Run History (Galaxy-Style)")
        st.caption("Tracks every pipeline run, exact parameters, status, and output location for full reproducibility.")
        history = load_run_history()
        if not history:
            st.info("No runs recorded yet. Launch a run to populate your reproducible job history.")
        else:
            for idx, item in enumerate(history[:12]):
                icon = "✅" if item.get("status") == "SUCCESS" else "❌"
                label = f"{icon} #{len(history) - idx} | {item.get('aligner', '?')} | {item.get('timestamp', '')}"
                with st.expander(label, expanded=(idx == 0)):
                    st.write(f"**Status:** `{item.get('status')}` ({item.get('duration_sec', '?')} s)")
                    st.write(f"**Output Dir:** `{item.get('outdir', '')}`")
                    st.write(f"**Reference:** `{item.get('reference', '')}`")
                    st.code(item.get("command", ""), language="bash")

    # =========================================================================
    # Top Hardware Status Strip & Tailored Laptop Recommendation
    # =========================================================================
    c1, c2, c3, c4, c5, c6 = st.columns(6)
    c1.metric("Architecture", f"{hw['os']} ({hw['arch']})")
    core_label = f"{hw['cpu_count']} ({hw['perf_cores']}P/{hw['eff_cores']}E)" if hw["perf_cores"] else str(hw["cpu_count"])
    c2.metric("CPU Cores", core_label)
    c3.metric("Unified RAM", f"{hw['total_ram_gb']} GB")
    c4.metric("MLX Metal GPU", "✅ Ready" if hw["mlx_available"] else "⚠️ Inactive")
    c5.metric("PyTorch MPS", "✅ Ready" if hw["mps_available"] else "⚠️ Inactive")
    c6.metric("MetalKallisto", "✅ Installed" if hw["metalkallisto_ready"] else "Optional (Build)")

    st.success(
        f"**Tailored for this laptop ({hw['total_ram_gb']} GB RAM, {rec['p_cores']} P-cores):** "
        f"{rec['aligner_advice']} | Recommended preset: **`{rec['preset']}`**, RAM cap: **`{rec['ram_cap']} GB`**, "
        f"GPU fraction: **`{rec['gpu_frac']:.2f}`**."
    )

    if hw["os"] == "Darwin":
        st.info(
            f"**Apple GPU:** `{hw['gpu_name']}` | **macOS Metal Wired Limit:** `{hw['wired_limit_mb']}`"
        )

    tab_run, tab_results, tab_setup, tab_tools = st.tabs(
        [
            "🚀 Configure & Run",
            "📊 Results, DE Explorer & Report",
            "🛠️ Mac GPU Setup, MetalKallisto & Test",
            "📖 Tool Help & Citations (Galaxy-Style)",
        ]
    )

    # =========================================================================
    # TAB 1: Configure & Run
    # =========================================================================
    with tab_run:
        col_left, col_right = st.columns([1.15, 1.0], gap="large")

        with col_left:
            st.subheader("1. Aligner Choice & Inputs")

            aligner_options = ["both", "salmon", "metalkallisto", "metalkallisto_star", "star", "hisat2", "salmon_hisat2"]
            default_aligner_idx = aligner_options.index(rec["aligner"]) if rec["aligner"] in aligner_options else 0

            def _aligner_label(x: str) -> str:
                tag = " ⭐ Recommended for this laptop" if x == rec["aligner"] else ""
                warn = " ⚠️ High RAM (~32 GB)" if (not rec["star_ok"] and x in ("star", "both", "metalkallisto_star")) else ""
                mk_note = " (Built & Ready!)" if (hw["metalkallisto_ready"] and "metalkallisto" in x) else (
                    " (Build in Setup tab, else CPU kallisto fallback)" if "metalkallisto" in x else ""
                )
                base = {
                    "both": "Both: Salmon (fast quant) + STAR & featureCounts (full BAMs)",
                    "salmon": "Salmon only (5-15x faster CPU/UMA, ~4-8 GB RAM, best without BAMs)",
                    "metalkallisto": "⚡ MetalKallisto (Experimental Apple Metal GPU pseudoalignment)",
                    "metalkallisto_star": "⚡ MetalKallisto (Apple Metal GPU) + STAR & featureCounts (BAMs)",
                    "star": "STAR + featureCounts only (splice-aware BAMs, ~32 GB RAM for human)",
                    "hisat2": "HISAT2 + featureCounts only (low-RAM BAMs ~8 GB — ideal for 16-32 GB Macs)",
                    "salmon_hisat2": "Salmon + HISAT2 & featureCounts (fast quant + low-RAM BAMs)",
                }[x]
                return f"{base}{mk_note}{tag}{warn}"

            aligner = st.selectbox(
                "Aligner / Quantification Strategy (--aligner)",
                options=aligner_options,
                index=default_aligner_idx,
                format_func=_aligner_label,
                help=(
                    "Choose how FASTQ reads are mapped/quantified:\n"
                    "- **salmon**: Fastest stable option (5-15x faster than STAR), ~4-8 GB RAM, great for DE/TPM when BAMs aren't needed.\n"
                    "- **metalkallisto (Experimental Apple Metal GPU)**: Uses Pachter Lab's native Apple Metal GPU shaders (`pachterlab/kallisto` metal branch) for GPU pseudoalignment (falls back to CPU kallisto if not built yet).\n"
                    "- **star**: Gold-standard splice-aware genome BAM aligner + featureCounts (~32 GB RAM for human).\n"
                    "- **hisat2**: Low-RAM genome BAM aligner (~8 GB RAM) + featureCounts for 16-32 GB Macs.\n"
                    "- **both / metalkallisto_star / salmon_hisat2**: Runs both fast pseudoalignment AND BAM alignment + featureCounts.\n\n"
                    f"Laptop check: {rec['aligner_advice']}"
                ),
            )

            if not rec["star_ok"] and aligner in ("star", "both", "metalkallisto_star"):
                st.warning(
                    f"⚠️ **Low-RAM Warning ({hw['total_ram_gb']} GB detected):** Human STAR requires ~32 GB Unified Memory "
                    "and may heavily swap to SSD on this laptop. Consider **`salmon`**, **`metalkallisto`**, or **`hisat2`** unless aligning a small genome."
                )

            strandedness = st.selectbox(
                "Library Strandedness (--strandedness)",
                options=["auto", "unstranded", "forward", "reverse"],
                index=0,
                help=(
                    "Specifies RNA-seq library strand orientation:\n"
                    "- **auto (Recommended if unsure)**: Salmon auto-detects (`-l A`); featureCounts runs unstranded (`-s 0`).\n"
                    "- **reverse**: Standard Illumina TruSeq Stranded / dUTP kits (`-s 2`, `ISR`, `--rf-stranded`).\n"
                    "- **forward**: Forward-stranded kits (`-s 1`, `ISF`, `--fr-stranded`).\n"
                    "- **unstranded**: Unstranded mRNA libraries (`-s 0`, `IU`)."
                ),
            )

            st.markdown("**Samplesheet CSV (Auto-Scan FASTQ Folder, Drag & Drop, OR Paste Path)**")
            with st.expander("📂 Auto-Generate Samplesheet from a Folder of .fastq.gz Files", expanded=False):
                fq_folder = st.text_input(
                    "Path to Folder Containing .fastq.gz Files",
                    value="",
                    placeholder="/Users/yourname/data/fastq",
                    help="Paste the folder path containing your raw Illumina .fastq.gz files. Paired-end (_R1/_R2 or _1/_2) and single-end files are detected automatically.",
                )
                if st.button("⚡ Scan Folder & Generate Samplesheet"):
                    if fq_folder.strip():
                        auto_ss_out = PROJECT_ROOT / "assets" / "auto_samplesheet.csv"
                        res_scan = subprocess.run(
                            [sys.executable, str(PROJECT_ROOT / "scripts" / "auto_samplesheet.py"), "--fastq-dir", fq_folder.strip(), "--output", str(auto_ss_out)],
                            capture_output=True,
                            text=True,
                        )
                        if res_scan.returncode == 0:
                            st.session_state["auto_ss_path"] = str(auto_ss_out)
                            st.success(f"Generated samplesheet: `{auto_ss_out}`")
                            st.code(res_scan.stdout)
                        else:
                            st.error(res_scan.stderr or res_scan.stdout)
                    else:
                        st.warning("Enter a folder path containing .fastq.gz files first.")

            uploaded_ss = st.file_uploader(
                "Upload samplesheet.csv (optional — saves into workspace automatically)",
                type=["csv"],
                help="Upload a CSV with columns: `sample,fastq_1,fastq_2,condition,batch`.",
            )
            default_ss = st.session_state.get("auto_ss_path", str(PROJECT_ROOT / "assets" / "samplesheet.example.csv"))
            if uploaded_ss is not None:
                saved_ss = PROJECT_ROOT / "assets" / "uploaded_samplesheet.csv"
                saved_ss.write_bytes(uploaded_ss.getvalue())
                default_ss = str(saved_ss)
                st.caption(f"Saved uploaded samplesheet to `{saved_ss}`")

            samplesheet_path = st.text_input(
                "Samplesheet CSV Path",
                value=default_ss,
                help="Required CSV listing samples and FASTQ paths. Columns: `sample,fastq_1,fastq_2,condition,batch` (leave `fastq_2` blank for single-end).",
            )
            if samplesheet_path and Path(samplesheet_path).exists():
                with st.expander("Preview / Edit Samplesheet Table", expanded=False):
                    ss_df = pd.read_csv(samplesheet_path)
                    edited_df = st.data_editor(ss_df, num_rows="dynamic", use_container_width=True)
                    if st.button("💾 Save Samplesheet Edits"):
                        edited_df.to_csv(samplesheet_path, index=False)
                        st.success(f"Saved edits to `{samplesheet_path}`")

            contrasts_path = st.text_input(
                "Contrasts CSV Path (Optional — auto-generated if blank)",
                value="",
                placeholder="assets/contrasts.example.csv",
                help="Optional CSV defining differential expression comparisons (`contrast_name,variable,treatment,control`). Leave blank to auto-compare all condition pairs.",
            )

            outdir = st.text_input(
                "Output Directory",
                value=str(PROJECT_ROOT / "results"),
                help="Folder where QC reports, BAMs, count matrices, PyDESeq2 tables, and GPU plots will be saved.",
            )

            st.subheader("2. Reference Genome & Transcriptome")
            gtf_path = st.text_input(
                "Gene Annotation GTF (required for STAR/HISAT2+featureCounts & gene rollup)",
                value="",
                help="Path to GENCODE or Ensembl `.gtf` annotation file. Required for STAR, featureCounts, and rolling Salmon/MetalKallisto transcripts up to gene IDs.",
            )

            ref_c1, ref_c2 = st.columns(2)
            with ref_c1:
                salmon_index = st.text_input(
                    "Pre-built Salmon Index Dir (optional)",
                    value="",
                    help="Recommended if you already built a Salmon index (skips index building).",
                )
                kallisto_index = st.text_input(
                    "Pre-built Kallisto/MetalKallisto .idx File (optional)",
                    value="",
                    help="Used when `--aligner` is `metalkallisto` or `metalkallisto_star`. If blank, built automatically from Transcriptome FASTA.",
                )
                transcriptome_fa = st.text_input(
                    "Transcriptome FASTA (if building Salmon/Kallisto index)",
                    value="",
                    help="Used only if no pre-built Salmon or Kallisto index is provided.",
                )
            with ref_c2:
                star_index = st.text_input(
                    "Pre-built STAR Index Dir (optional)",
                    value="",
                    help="Recommended for human/mouse genomes (building a human STAR index takes ~30-45 min and ~32 GB RAM).",
                )
                hisat2_index = st.text_input(
                    "Pre-built HISAT2 Index Dir (optional)",
                    value="",
                    help="Directory containing `*.ht2` index files. Used when `--aligner` is `hisat2` or `salmon_hisat2`.",
                )
                genome_fa = st.text_input(
                    "Genome FASTA (if building STAR/HISAT2 index)",
                    value="",
                    help="Reference genome `.fa` file. Used only when building a STAR or HISAT2 index from scratch.",
                )

            with st.expander("📚 Reference Database Provenance (Recorded in Final Reproducibility Report)", expanded=False):
                db1, db2 = st.columns(2)
                with db1:
                    ref_species = st.text_input("Species (--reference_species)", value="Homo sapiens", help="Organism name recorded in the reproducibility report.")
                    ref_source = st.text_input("Database Source (--reference_source)", value="GENCODE", help="Database provider, e.g., GENCODE, Ensembl, or NCBI RefSeq.")
                with db2:
                    ref_build = st.text_input("Genome Build (--reference_build)", value="GRCh38.p14", help="Exact genome assembly build (e.g., GRCh38.p14 or GRCm39).")
                    ref_release = st.text_input("Annotation Release (--reference_release)", value="Release 46", help="Exact GTF/FASTA release version (e.g., Release 46 or Ensembl 112).")
                ref_url = st.text_input(
                    "Official Download URL (--reference_download_url)",
                    value="https://www.gencodegenes.org/human/release_46.html",
                    help="Exact web URL where the reference genome/GTF was downloaded, saved in the final report for full publication reproducibility.",
                )

            with st.expander("⚡ Apple Silicon True-STAR Turbo Speedups & Advanced Parameters", expanded=True):
                sp1, sp2 = st.columns(2)
                with sp1:
                    qc_tool = st.selectbox(
                        "FASTQ QC Engine (--qc_tool)",
                        options=["auto", "falco", "fastqc"],
                        index=0,
                        format_func=lambda q: {
                            "auto": "auto ⭐ Recommended (C++ falco 5-10x faster -> FastQC fallback)",
                            "falco": "falco (C++ drop-in FastQC replacement, 5-10x faster)",
                            "fastqc": "fastqc (Classic Java FastQC)",
                        }[q],
                        help="**Recommended: `auto` or `falco`**. `falco` produces 100% MultiQC-compatible reports at 5-10x the speed of Java FastQC.",
                    )
                    star_decomp = st.selectbox(
                        "FASTQ.gz Decompressor (--star_decompressor)",
                        options=["auto", "rapidgzip", "pigz", "gunzip"],
                        index=0,
                        format_func=lambda d: {
                            "auto": "auto ⭐ Recommended (rapidgzip parallel -> pigz -> gunzip)",
                            "rapidgzip": "rapidgzip (True multi-core gzip decompression, 2-4x faster)",
                            "pigz": "pigz -dc",
                            "gunzip": "gunzip -c (Single-threaded, slowest)",
                        }[d],
                        help="**Recommended: `auto` or `rapidgzip`**. Standard `gunzip`/`pigz -dc` decompress single-threaded; `rapidgzip` parallelizes `.fastq.gz` decompression across cores (2-4x faster STAR I/O).",
                    )
                    bam_comp = st.selectbox(
                        "BAM Compression Level (--star_bam_compression)",
                        options=[1, 0, 6, 9],
                        index=0,
                        format_func=lambda v: {
                            1: "1 — Fast ⭐ Recommended for Apple SSD (20-40% faster)",
                            0: "0 — Uncompressed (Fastest, largest BAM files)",
                            6: "6 — Standard zlib default",
                            9: "9 — Maximum compression (Slowest, not recommended)",
                        }[v],
                        help=(
                            "Controls BAM zlib compression during STAR/samtools sorting.\n"
                            "- **1 (Recommended for this Mac)**: 20-40% faster on Apple Silicon NVMe SSDs.\n"
                            "- **0**: Fastest if you have abundant SSD space.\n"
                            "- **9 (Not recommended)**: Heavy CPU bottleneck."
                        ),
                    )
                with sp2:
                    star_stream_sort = st.checkbox(
                        "Stream STAR | samtools sort --write-index (Turbo BAM+BAI)",
                        value=True,
                        help="**Recommended (Enabled):** Pipes unsorted STAR BAM directly into `libdeflate`-accelerated `samtools sort --write-index`, cutting BAM sort+index time by 25-50% in a single disk pass.",
                    )
                    skip_fc = st.checkbox(
                        "Use zero-cost STAR GeneCounts only (skip redundant featureCounts pass)",
                        value=False,
                        help="STAR always counts genes during alignment (`--quantMode GeneCounts`) at ~0% extra time. Check this in STAR mode to skip re-reading every BAM with `featureCounts` for maximum speed.",
                    )
                    star_max_forks = st.slider(
                        "Parallel STAR Jobs (--star_max_forks)",
                        min_value=1,
                        max_value=4,
                        value=1,
                        help=(
                            f"- **1 (Recommended for your {hw['total_ram_gb']} GB laptop)**: Keeps ~30 GB human STAR index warm in Unified RAM without swap.\n"
                            "- **2-4**: Only recommended on **128 GB+ Mac Studio** machines."
                        ),
                    )
                    save_bam = st.checkbox(
                        "Save aligned BAM files (--save_bam)",
                        value=True,
                        help="Copies sorted BAM+BAI files to `results/align/`. Uncheck to save disk space if you only need count matrices.",
                    )

                star_extra = st.text_input(
                    "STAR Extra Args (--star_extra_args)",
                    value="--outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1",
                    help="Additional CLI flags passed directly to `STAR`. Defaults follow ENCODE bulk RNA-seq guidelines.",
                )
                salmon_extra = st.text_input(
                    "Salmon Extra Args (--salmon_extra_args)",
                    value="--gcBias --seqBias --validateMappings",
                    help="Additional CLI flags passed to `salmon quant`.",
                )
                hisat2_extra = st.text_input(
                    "HISAT2 Extra Args (--hisat2_extra_args)",
                    value="",
                    help="Optional extra CLI flags passed to `hisat2` (e.g., `--dta`).",
                )
                fc_extra = st.text_input(
                    "featureCounts Extra Args (--featurecounts_extra_args)",
                    value="-t exon -g gene_id",
                    help="Extra flags passed to Subread `featureCounts`.",
                )

        with col_right:
            st.subheader("3. Unified Memory, CPU & Apple GPU Controls")

            preset_options = ["custom", "mac_16gb", "mac_32gb", "mac_48gb", "mac_64gb", "mac_128gb", "mac_studio_ultra"]
            preset = st.selectbox(
                "Mac Hardware Preset (or Custom)",
                options=preset_options,
                index=0,
                format_func=lambda p: f"{p} ⭐ Recommended for this laptop" if p == rec["preset"] else p,
                help=(
                    "Applies tested CPU, Unified RAM, and GPU budget caps from `conf/mac_profiles.config`.\n"
                    f"- **Recommended for this {hw['total_ram_gb']} GB laptop:** `{rec['preset']}` (or `custom` using the auto-filled sliders below)."
                ),
            )

            pin_p_cores = st.checkbox(
                "Pin CPU threads to Apple Silicon Performance (P) cores only",
                value=True,
                help=(
                    f"**Recommended (Enabled):** Detected `{rec['p_cores']}` Performance cores. "
                    "Mixing slower Efficiency (E) cores with P-cores causes thread-barrier stalls in STAR and Salmon (15-30% slower)."
                ),
            )

            if pin_p_cores and hw["perf_cores"]:
                max_cpus_default = hw["perf_cores"]
            else:
                max_cpus_default = max(2, min(hw["cpu_count"] - 2, hw["cpu_count"])) if hw["cpu_count"] > 4 else hw["cpu_count"]

            max_cpus = st.slider(
                "Max CPU Threads (--max_cpus)",
                min_value=1,
                max_value=max(64, hw["cpu_count"]),
                value=int(max_cpus_default),
                help=f"Maximum CPU threads Nextflow can allocate. **Recommended for this laptop: `{rec['p_cores']}`**.",
            )

            max_mem_gb = st.slider(
                "Max Unified Memory for Nextflow (GB) (--max_memory)",
                min_value=4,
                max_value=max(192, hw["total_ram_gb"]),
                value=int(rec["ram_cap"]),
                help=(
                    f"Maximum shared Unified Memory Nextflow can schedule. **Recommended for this {hw['total_ram_gb']} GB laptop: `{rec['ram_cap']} GB`**. "
                    "Always leave 4-12 GB free for macOS."
                ),
            )

            st.markdown("---")
            gpu_enabled = st.toggle(
                "Enable Apple Metal GPU Acceleration (MLX / PyTorch MPS)",
                value=True,
                help=(
                    "Accelerates downstream normalization, variance filtering, SVD/PCA, and sample correlation on Apple Metal GPU.\n"
                    f"Laptop check: {rec['gpu_advice']}"
                ),
            )
            gpu_backend = st.selectbox(
                "GPU Compute Backend (--gpu_backend)",
                options=["auto", "mlx", "mps", "cpu"],
                index=0,
                disabled=not gpu_enabled,
                format_func=lambda b: f"{b} ⭐ Recommended" if b in ("auto", rec["gpu_backend"]) else b,
                help=(
                    "Selects the compute engine for `bin/gpu_rnaseq_analytics.py`:\n"
                    "- **auto (Recommended)**: Apple MLX -> PyTorch MPS -> CPU fallback.\n"
                    "- **mlx**: Native Apple Silicon Metal engine.\n"
                    "- **mps**: PyTorch Metal Performance Shaders.\n"
                    "- **cpu**: NumPy CPU only.\n\n"
                    f"Laptop check: {rec['gpu_advice']}"
                ),
            )
            gpu_mem_frac = st.slider(
                "GPU Memory Fraction (--gpu_memory_fraction)",
                min_value=0.10,
                max_value=0.90,
                value=float(rec["gpu_frac"]),
                step=0.05,
                disabled=not gpu_enabled,
                help=(
                    f"Fraction of Metal working-set memory allowed for MLX/MPS. "
                    f"**Recommended for this {hw['total_ram_gb']} GB laptop: `{rec['gpu_frac']:.2f}`**."
                ),
            )
            gpu_limit_gb = st.number_input(
                "Optional Hard GPU Memory Cap in GB (0 = auto)",
                min_value=0,
                max_value=512,
                value=0,
                disabled=not gpu_enabled,
                help="Leave at `0` (Recommended) to use the GPU Memory Fraction slider.",
            )

            st.markdown("---")
            st.subheader("4. Execution Options")
            exec_profile = st.selectbox(
                "Environment Profile",
                options=["local_env", "mac_native"],
                index=0,
                help="**local_env (Recommended):** Uses your active `apple-rnaseq` environment directly (fastest startup).",
            )

            opt_c1, opt_c2 = st.columns(2)
            with opt_c1:
                de_design = st.text_input(
                    "DE Design Formula",
                    value="condition",
                    help="Column(s) from samplesheet used in PyDESeq2 (e.g., `condition` or `batch+condition`).",
                )
                resume_run = st.checkbox(
                    "Resume previous run (-resume)",
                    value=True,
                    help="**Recommended (Enabled):** Reuses cached steps so you don't re-run alignment when tweaking DE/GPU plots.",
                )
                skip_trimming = st.checkbox(
                    "Skip fastp trimming",
                    value=False,
                    help="Not recommended unless FASTQs are already adapter-trimmed.",
                )
            with opt_c2:
                de_source = st.selectbox(
                    "Primary DE Count Matrix",
                    options=["auto", "star", "star_genecounts", "salmon", "metalkallisto"],
                    index=0,
                    help="Chooses which gene count matrix feeds PyDESeq2 & GPU analytics when multiple aligners run.",
                )
                skip_de = st.checkbox(
                    "Skip PyDESeq2 DE",
                    value=False,
                    help="Check if you don't have biological replicates and only want QC + counts + PCA.",
                )
                skip_gpu = st.checkbox(
                    "Skip GPU Analytics",
                    value=False,
                    help="Skip downstream MLX/MPS PCA, correlation, and variable-gene heatmap step.",
                )

        # Build Nextflow Command
        profiles_list = [exec_profile]
        if preset != "custom":
            profiles_list.append(preset)

        cmd = [
            "nextflow",
            "run",
            str(PROJECT_ROOT / "main.nf"),
            "-profile",
            ",".join(profiles_list),
            "--input",
            samplesheet_path,
            "--outdir",
            outdir,
            "--aligner",
            aligner,
            "--strandedness",
            strandedness,
            "--qc_tool",
            qc_tool,
            "--star_decompressor",
            star_decomp,
            "--star_stream_samtools_sort",
            str(star_stream_sort).lower(),
            "--star_bam_compression",
            str(bam_comp),
            "--skip_featurecounts",
            str(skip_fc).lower(),
            "--star_max_forks",
            str(star_max_forks),
            "--save_bam",
            str(save_bam).lower(),
            "--star_extra_args",
            star_extra,
            "--salmon_extra_args",
            salmon_extra,
            "--hisat2_extra_args",
            hisat2_extra,
            "--featurecounts_extra_args",
            fc_extra,
            "--max_cpus",
            str(max_cpus),
            "--max_memory",
            f"{max_mem_gb}.GB",
            "--gpu_enabled",
            str(gpu_enabled).lower(),
            "--gpu_backend",
            gpu_backend if gpu_enabled else "cpu",
            "--gpu_memory_fraction",
            f"{gpu_mem_frac:.2f}",
            "--de_design",
            de_design,
            "--de_count_source",
            de_source,
            "--reference_species",
            ref_species,
            "--reference_build",
            ref_build,
            "--reference_source",
            ref_source,
            "--reference_release",
            ref_release,
            "--reference_download_url",
            ref_url,
            "--gpu_python_bin",
            sys.executable,
        ]
        if gpu_limit_gb > 0:
            cmd += ["--gpu_memory_limit_gb", str(gpu_limit_gb)]
        if contrasts_path.strip():
            cmd += ["--contrasts", contrasts_path.strip()]
        if gtf_path.strip():
            cmd += ["--gtf", gtf_path.strip()]
        if salmon_index.strip():
            cmd += ["--salmon_index", salmon_index.strip()]
        if kallisto_index.strip():
            cmd += ["--kallisto_index", kallisto_index.strip()]
        if transcriptome_fa.strip():
            cmd += ["--transcriptome_fasta", transcriptome_fa.strip()]
        if star_index.strip():
            cmd += ["--star_index", star_index.strip()]
        if hisat2_index.strip():
            cmd += ["--hisat2_index", hisat2_index.strip()]
        if genome_fa.strip():
            cmd += ["--genome_fasta", genome_fa.strip()]
        if skip_trimming:
            cmd += ["--skip_trimming", "true"]
        if skip_de:
            cmd += ["--skip_de", "true"]
        if skip_gpu:
            cmd += ["--skip_gpu_analytics", "true"]
        if resume_run:
            cmd += ["-resume"]

        with st.expander("View Generated Nextflow Command (Optional — for Terminal users)", expanded=False):
            st.code(" \\\n  ".join(shlex.quote(c) for c in cmd), language="bash")

        if st.button("▶️ Run RNA-seq Pipeline", type="primary", use_container_width=True):
            st.write("### Live Pipeline Execution Log")
            log_box = st.empty()
            lines = []
            t_start = time.perf_counter()
            try:
                proc = subprocess.Popen(
                    cmd,
                    cwd=str(PROJECT_ROOT),
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    bufsize=1,
                )
                assert proc.stdout is not None
                for line in proc.stdout:
                    lines.append(line.rstrip())
                    log_box.code("\n".join(lines[-45:]), language="text")
                rc = proc.wait()
                dur = round(time.perf_counter() - t_start, 1)
                append_run_history(
                    {
                        "timestamp": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                        "aligner": aligner,
                        "outdir": outdir,
                        "reference": f"{ref_species} {ref_build} ({ref_source} {ref_release})",
                        "status": "SUCCESS" if rc == 0 else f"FAILED ({rc})",
                        "duration_sec": dur,
                        "command": " ".join(shlex.quote(c) for c in cmd),
                    }
                )
                if rc == 0:
                    st.success("Pipeline completed successfully! Switch to the 'Results, DE Explorer & Report' tab.")
                else:
                    st.error(f"Pipeline exited with code {rc}. Check the log above for details.")
            except FileNotFoundError:
                st.error(
                    "`nextflow` was not found in PATH. Double-click `Install_On_Mac.command` (or run `bash scripts/setup_mac.sh`) first."
                )

    # =========================================================================
    # TAB 2: Results & Plots Viewer
    # =========================================================================
    with tab_results:
        res_dir = Path(st.text_input("Results Directory to Inspect", value=str(PROJECT_ROOT / "results")))
        if not res_dir.exists():
            st.warning(f"Directory `{res_dir}` does not exist yet. Run the pipeline first.")
        else:
            rep_root = res_dir / "report"
            html_report = rep_root / "RNAseq_Analysis_Report.html"
            methods_md = rep_root / "Methods_Draft.md"
            bib_file = rep_root / "citations.bib"
            manifest_file = rep_root / "reproducibility_manifest.json"

            if html_report.exists():
                st.success(f"Full Reproducible Scientific Report Ready: `{html_report}`")
                dl1, dl2, dl3, dl4 = st.columns(4)
                with dl1:
                    st.download_button(
                        "📥 Full HTML Report",
                        data=html_report.read_bytes(),
                        file_name="RNAseq_Analysis_Report.html",
                        mime="text/html",
                        use_container_width=True,
                    )
                with dl2:
                    if methods_md.exists():
                        st.download_button(
                            "📝 Methods_Draft.md",
                            data=methods_md.read_bytes(),
                            file_name="Methods_Draft.md",
                            mime="text/markdown",
                            use_container_width=True,
                        )
                with dl3:
                    if bib_file.exists():
                        st.download_button(
                            "📚 citations.bib",
                            data=bib_file.read_bytes(),
                            file_name="citations.bib",
                            mime="text/plain",
                            use_container_width=True,
                        )
                with dl4:
                    if manifest_file.exists():
                        st.download_button(
                            "🔎 Provenance JSON",
                            data=manifest_file.read_bytes(),
                            file_name="reproducibility_manifest.json",
                            mime="application/json",
                            use_container_width=True,
                        )

            telemetry_file = res_dir / "gpu_analytics" / "gpu_report" / "gpu_telemetry.json"
            if telemetry_file.exists():
                with st.expander("Apple GPU Analytics Telemetry (i)", expanded=False):
                    st.json(json.loads(telemetry_file.read_text(encoding="utf-8")))

            plot_paths = sorted(res_dir.rglob("*.png"))
            if plot_paths:
                st.subheader("Publication-Ready Visualizations (300 DPI)")
                cols = st.columns(2)
                for idx, p in enumerate(plot_paths):
                    with cols[idx % 2]:
                        st.image(str(p), caption=p.relative_to(res_dir).as_posix(), use_container_width=True)
            else:
                st.info("No PNG plots found yet in this results directory.")

            de_csvs = sorted((res_dir / "differential_expression").rglob("DE_*.csv")) if (res_dir / "differential_expression").exists() else []
            if de_csvs:
                st.subheader("Interactive Differential Expression Explorer")
                chosen_de = st.selectbox("Select DE Contrast Table", options=de_csvs, format_func=lambda p: p.name)
                de_df = pd.read_csv(chosen_de)
                f1, f2, f3 = st.columns(3)
                with f1:
                    max_padj = st.slider("Max adjusted p-value (padj)", 0.0001, 0.25, 0.05, 0.005)
                with f2:
                    min_lfc = st.slider("Min |log2FoldChange|", 0.0, 5.0, 1.0, 0.25)
                with f3:
                    gene_q = st.text_input("Search Gene ID / Symbol", value="")

                filt = de_df.dropna(subset=["padj", "log2FoldChange"])
                filt = filt[(filt["padj"] < max_padj) & (filt["log2FoldChange"].abs() >= min_lfc)]
                if gene_q.strip():
                    filt = filt[filt.iloc[:, 0].astype(str).str.contains(gene_q.strip(), case=False, na=False)]
                n_up = int((filt["log2FoldChange"] >= min_lfc).sum())
                n_dn = int((filt["log2FoldChange"] <= -min_lfc).sum())
                st.caption(f"Showing **{len(filt):,}** matching significant genes (**{n_up:,} Up**, **{n_dn:,} Down**)")
                st.dataframe(filt.head(300), use_container_width=True)
                st.download_button(
                    "📥 Download Filtered Significant Genes CSV",
                    data=filt.to_csv(index=False).encode("utf-8"),
                    file_name=f"filtered_{chosen_de.name}",
                    mime="text/csv",
                )

    # =========================================================================
    # TAB 3: Mac GPU Setup, MetalKallisto Builder & One-Click Smoke Test
    # =========================================================================
    with tab_setup:
        st.markdown("---")
        st.subheader("0. Automated Reference Genome Downloader (GENCODE)")
        st.write("Downloads and decompresses matched Genome FASTA, Transcriptome FASTA, and Primary GTF directly into `references/`.")
        r_c1, r_c2 = st.columns(2)
        with r_c1:
            if st.button("Download Human GRCh38.p14 (GENCODE v46)", use_container_width=True, disabled=(hw["os"] != "Darwin")):
                res_dl = subprocess.run(["bash", str(PROJECT_ROOT / "scripts" / "download_reference.sh"), "human"], capture_output=True, text=True)
                if res_dl.returncode == 0:
                    st.success("Human GRCh38.p14 (GENCODE v46) ready in `references/GRCh38_gencode_v46/`!")
                    st.code(res_dl.stdout[-1500:])
                else:
                    st.error(res_dl.stderr or res_dl.stdout)
        with r_c2:
            if st.button("Download Mouse GRCm39 (GENCODE vM35)", use_container_width=True, disabled=(hw["os"] != "Darwin")):
                res_dl = subprocess.run(["bash", str(PROJECT_ROOT / "scripts" / "download_reference.sh"), "mouse"], capture_output=True, text=True)
                if res_dl.returncode == 0:
                    st.success("Mouse GRCm39 (GENCODE vM35) ready in `references/GRCm39_gencode_vM35/`!")
                    st.code(res_dl.stdout[-1500:])
                else:
                    st.error(res_dl.stderr or res_dl.stdout)

        st.markdown("---")
        st.subheader("1. Quick Self-Test (Verify Your Mac GPU in 5 Seconds)")
        st.write("Generates a synthetic 20,000-gene × 12-sample RNA-seq dataset and runs Apple MLX/MPS GPU PCA & heatmaps.")
        if st.button("🧪 Run Quick 20,000-Gene GPU Smoke Test", use_container_width=True):
            with st.spinner("Running GPU smoke test..."):
                res = subprocess.run(
                    [sys.executable, str(PROJECT_ROOT / "scripts" / "test_downstream_local.py")],
                    cwd=str(PROJECT_ROOT),
                    capture_output=True,
                    text=True,
                )
            if res.returncode == 0:
                st.success("Smoke test passed!")
                st.code(res.stdout)
                smoke_tel = PROJECT_ROOT / "test_gpu_smoke" / "gpu_report" / "gpu_telemetry.json"
                if smoke_tel.exists():
                    st.json(json.loads(smoke_tel.read_text(encoding="utf-8")))
            else:
                st.error("Smoke test failed:")
                st.code(res.stdout + "\n" + res.stderr)

        st.markdown("---")
        st.subheader("2. Build Experimental Apple Metal GPU Pseudoaligner (`metalkallisto`)")
        st.write(
            "Compiles **`metalkallisto`** directly from Pachter Lab's `pachterlab/kallisto` (`metal` branch) using Xcode's Apple Metal compiler. "
            "Requires macOS Apple Silicon + Xcode installed from the Mac App Store."
        )
        if hw["metalkallisto_ready"]:
            st.success(f"`metalkallisto` is already installed at `{shutil.which('metalkallisto')}`!")
        if st.button("🔨 Build & Install metalkallisto (Apple Metal GPU)", disabled=(hw["os"] != "Darwin")):
            log_box_mk = st.empty()
            mk_lines = []
            proc = subprocess.Popen(
                ["bash", str(PROJECT_ROOT / "scripts" / "build_metalkallisto_mac.sh")],
                cwd=str(PROJECT_ROOT),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
            assert proc.stdout is not None
            for line in proc.stdout:
                mk_lines.append(line.rstrip())
                log_box_mk.code("\n".join(mk_lines[-35:]), language="text")
            if proc.wait() == 0:
                st.success("`metalkallisto` compiled and installed! Refresh this page to see it marked Ready.")
            else:
                st.error("Build failed. Make sure full Xcode is installed from the Mac App Store (`sudo xcode-select -s /Applications/Xcode.app/Contents/Developer`).")

        st.markdown("---")
        st.subheader("3. Build Chip-Tuned Native STAR (`-O3 -mcpu=native`) for Your M-Series Mac")
        st.write(
            "Compiles `alexdobin/STAR` from source with Clang `-O3 -mcpu=native` tuned specifically for your exact M1/M2/M3/M4/M5 chip (10–20% faster core STAR mapping than generic Bioconda builds)."
        )
        if st.button("⚡ Build & Install Chip-Tuned Native STAR (-O3 -mcpu=native)", disabled=(hw["os"] != "Darwin")):
            log_box_st = st.empty()
            st_lines = []
            proc = subprocess.Popen(
                ["bash", str(PROJECT_ROOT / "scripts" / "build_star_native_mac.sh")],
                cwd=str(PROJECT_ROOT),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
            assert proc.stdout is not None
            for line in proc.stdout:
                st_lines.append(line.rstrip())
                log_box_st.code("\n".join(st_lines[-35:]), language="text")
            if proc.wait() == 0:
                st.success("Chip-tuned native STAR installed into your active environment!")
            else:
                st.error("Native STAR build failed. Make sure Xcode Command Line Tools (`xcode-select --install`) are installed.")

        st.markdown("---")
        st.subheader("4. Unified Memory & Apple GPU Ceiling Guide")
        st.markdown(
            """
            On Apple Silicon, CPU and GPU share the same Unified Memory pool. By default, macOS caps Metal GPU wired memory at **~65–75%** of total RAM.
            - **Inspect hardware & ceiling:** `bash bin/mac_gpu_config.sh --info`
            - **Temporarily adjust ceiling (e.g., 52 GB on a 64 GB Mac):** `sudo bash bin/mac_gpu_config.sh --set-gb 52`
            - **Reset to default:** `sudo bash bin/mac_gpu_config.sh --reset`
            - Complete collaborator Standard Operating Procedure (installation through *Nature Methods* publication): see **`docs/SOP_BULK_RNASEQ_APPLE_SILICON.md`**.
            """
        )

    # =========================================================================
    # TAB 4: Galaxy-Style Tool Documentation & Citations Reference
    # =========================================================================
    with tab_tools:
        st.subheader("📖 Pipeline Tools, Parameters & Scientific Citations")
        st.write(
            "Inspired by **Galaxy (`usegalaxy.org`)**, every tool in this workflow is documented below with its biological purpose, "
            "Mac performance role, and peer-reviewed citation. Every run also exports a tailored `Methods_Draft.md` and `citations.bib`."
        )
        tool_docs = [
            ("falco / FastQC", "Read Quality Control", "C++ drop-in FastQC replacement (5–10× faster); checks Phred quality, GC bias, adapters, duplication.", "de Sena Brandine & Smith, F1000Research 2021 (DOI: 10.12688/f1000research.21142.2)"),
            ("fastp", "Adapter & Quality Trimming", "All-in-one multi-threaded C++ FASTQ trimmer and poly-G/adapter cleaner.", "Chen et al., Bioinformatics 2018 (DOI: 10.1093/bioinformatics/bty560)"),
            ("STAR (Turbo)", "Splice-Aware Genome Aligner", "Gold-standard true genome aligner; accelerated with rapidgzip, streamed samtools sort --write-index, --quantMode GeneCounts, and optional -O3 -mcpu=native build.", "Dobin et al., Bioinformatics 2013 (DOI: 10.1093/bioinformatics/bts635)"),
            ("HISAT2", "Low-RAM Splice-Aware Aligner", "Graph FM-index genome aligner (~8 GB RAM for human) — ideal for 16–32 GB Macs needing BAMs.", "Kim et al., Nature Biotechnology 2019 (DOI: 10.1038/s41587-019-0201-4)"),
            ("Salmon", "Transcript Quantification", "Ultra-fast bias-aware quasi-mapping (~4–8 GB RAM, 5–15× faster than STAR).", "Patro et al., Nature Methods 2017 (DOI: 10.1038/nmeth.4197)"),
            ("MetalKallisto", "Apple Metal GPU Pseudoaligner", "Experimental native Apple Metal GPU shader port of kallisto (`pachterlab/kallisto` metal branch).", "Bray et al., Nat Biotechnol 2016; Melsted et al., bioRxiv 2026"),
            ("featureCounts (Subread)", "Exon/Gene Read Counting", "Fast multi-threaded assignment of BAM alignments to GTF exons/genes.", "Liao, Smyth & Shi, Bioinformatics 2014 (DOI: 10.1093/bioinformatics/btt656)"),
            ("Samtools (libdeflate)", "BAM Sorting & Indexing", "Single-pass coordinate sorting + .bai indexing + alignment flagstat/idxstats.", "Danecek et al., GigaScience 2021 (DOI: 10.1093/gigascience/giab008)"),
            ("PyDESeq2", "Differential Expression", "Python DESeq2 implementation: median-of-ratios normalization, negative binomial dispersion, Wald tests & Benjamini–Hochberg FDR.", "Muzellec et al., Bioinformatics 2023 (DOI: 10.1093/bioinformatics/btad547)"),
            ("Apple MLX / PyTorch MPS", "Apple Metal GPU Analytics", "Zero-copy Unified Memory GPU acceleration for PCA/SVD, correlation clustering & heatmaps with explicit GPU memory caps.", "Apple MLX (ml-explore/mlx); PyTorch MPS"),
            ("MultiQC + Nextflow", "Workflow & QC Aggregation", "Reproducible DSL2 execution engine + combined interactive QC reporting.", "Di Tommaso et al., Nat Biotechnol 2017; Ewels et al., Bioinformatics 2016"),
        ]
        st.dataframe(
            pd.DataFrame(tool_docs, columns=["Tool", "Stage", "What It Does on Apple Silicon", "Citation"]),
            use_container_width=True,
            hide_index=True,
        )


if __name__ == "__main__":
    main()
