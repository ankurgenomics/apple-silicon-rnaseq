#!/usr/bin/env python3
"""
Apple Silicon GPU-Focused Bulk RNA-seq Pipeline — Point-and-Click GUI Launcher
Run with: streamlit run app/gui_launcher.py
"""

import json
import os
import platform
import shlex
import subprocess
import sys
from pathlib import Path

import pandas as pd
import streamlit as st

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def detect_hardware() -> dict:
    info = {
        "os": platform.system(),
        "arch": platform.machine(),
        "cpu_count": os.cpu_count() or 8,
        "total_ram_gb": 32,
        "wired_limit_mb": "N/A",
        "mlx_available": False,
        "mps_available": False,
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

    # Detect macOS Metal wired memory limit
    if info["os"] == "Darwin":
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


def main():
    st.set_page_config(
        page_title="Apple Silicon RNA-seq Pipeline",
        page_icon="🧬",
        layout="wide",
    )

    st.title("🧬 Apple Silicon GPU-Focused Bulk RNA-seq Pipeline")
    st.caption(
        "End-to-end Nextflow pipeline: FastQC → fastp → Salmon & STAR + featureCounts → PyDESeq2 → Apple Metal/MLX GPU Analytics"
    )

    hw = detect_hardware()

    # =========================================================================
    # Top Hardware Status Strip
    # =========================================================================
    c1, c2, c3, c4, c5 = st.columns(5)
    c1.metric("Architecture", f"{hw['os']} ({hw['arch']})")
    c2.metric("CPU Cores", hw["cpu_count"])
    c3.metric("Unified Memory", f"{hw['total_ram_gb']} GB")
    c4.metric("MLX Metal GPU", "✅ Ready" if hw["mlx_available"] else "⚠️ Not Active")
    c5.metric("PyTorch MPS", "✅ Ready" if hw["mps_available"] else "⚠️ Not Active")

    if hw["os"] == "Darwin":
        st.info(
            f"**Apple GPU:** `{hw['gpu_name']}` | **macOS Metal Wired Limit:** `{hw['wired_limit_mb']}` "
            "— Tip: Run `bash bin/mac_gpu_config.sh --info` in Terminal to inspect or safely adjust GPU memory ceiling."
        )

    tab_run, tab_results, tab_help = st.tabs(
        ["🚀 Configure & Run", "📊 Results & Plots Viewer", "⚙️ Mac GPU & Memory Guide"]
    )

    # =========================================================================
    # TAB 1: Configure & Run
    # =========================================================================
    with tab_run:
        col_left, col_right = st.columns([1.15, 1.0], gap="large")

        with col_left:
            st.subheader("1. Inputs & Quantification Mode")

            aligner = st.selectbox(
                "Aligner / Quantification Strategy",
                options=["both", "salmon", "star"],
                index=0,
                format_func=lambda x: {
                    "both": "Both: Salmon (fast quasi-mapping) + STAR & featureCounts (full BAM)",
                    "salmon": "Salmon only (fastest, lowest Unified RAM)",
                    "star": "STAR + featureCounts only (splice-aware BAMs + gene counts)",
                }[x],
            )

            strandedness = st.selectbox(
                "Library Strandedness",
                options=["auto", "unstranded", "forward", "reverse"],
                index=0,
            )

            samplesheet_path = st.text_input(
                "Samplesheet CSV Path",
                value=str(PROJECT_ROOT / "assets" / "samplesheet.example.csv"),
                help="CSV with columns: sample,fastq_1,fastq_2,condition,batch",
            )
            if samplesheet_path and Path(samplesheet_path).exists():
                with st.expander("Preview Samplesheet", expanded=False):
                    st.dataframe(pd.read_csv(samplesheet_path), use_container_width=True)

            contrasts_path = st.text_input(
                "Contrasts CSV Path (Optional — auto-generated if blank)",
                value="",
                placeholder="assets/contrasts.example.csv",
            )

            outdir = st.text_input(
                "Output Directory",
                value=str(PROJECT_ROOT / "results"),
            )

            st.subheader("2. Reference Genome & Transcriptome")
            gtf_path = st.text_input("Gene Annotation GTF (required for STAR/featureCounts & Salmon gene rollup)", value="")

            ref_c1, ref_c2 = st.columns(2)
            with ref_c1:
                salmon_index = st.text_input("Pre-built Salmon Index Dir (optional)", value="")
                transcriptome_fa = st.text_input("Transcriptome FASTA (if building Salmon index)", value="")
            with ref_c2:
                star_index = st.text_input("Pre-built STAR Index Dir (optional)", value="")
                genome_fa = st.text_input("Genome FASTA (if building STAR index)", value="")

        with col_right:
            st.subheader("3. Unified Memory, CPU & Apple GPU Controls")

            preset = st.selectbox(
                "Mac Hardware Preset (or Custom)",
                options=["custom", "mac_16gb", "mac_32gb", "mac_48gb", "mac_64gb", "mac_128gb", "mac_studio_ultra"],
                index=0,
            )

            max_cpus_default = max(2, min(hw["cpu_count"] - 2, hw["cpu_count"])) if hw["cpu_count"] > 4 else hw["cpu_count"]
            max_mem_default = max(8, int(hw["total_ram_gb"] * 0.75))

            max_cpus = st.slider(
                "Max CPU Threads (--max_cpus)",
                min_value=1,
                max_value=max(64, hw["cpu_count"]),
                value=int(max_cpus_default),
                help="Recommend matching your Apple Silicon Performance (P) core count.",
            )

            max_mem_gb = st.slider(
                "Max Unified Memory for Nextflow (GB) (--max_memory)",
                min_value=4,
                max_value=max(192, hw["total_ram_gb"]),
                value=int(max_mem_default),
                help="Leave 4–12 GB free for macOS to prevent swap thrashing.",
            )

            st.markdown("---")
            gpu_enabled = st.toggle("Enable Apple Metal GPU Acceleration (MLX / PyTorch MPS)", value=True)
            gpu_backend = st.selectbox(
                "GPU Compute Backend (--gpu_backend)",
                options=["auto", "mlx", "mps", "cpu"],
                index=0,
                disabled=not gpu_enabled,
            )
            gpu_mem_frac = st.slider(
                "GPU Memory Fraction (--gpu_memory_fraction)",
                min_value=0.10,
                max_value=0.90,
                value=0.65,
                step=0.05,
                disabled=not gpu_enabled,
                help="Fraction of Metal recommended working-set RAM allowed for MLX/MPS processes.",
            )
            gpu_limit_gb = st.number_input(
                "Optional Hard GPU Memory Cap in GB (0 = auto)",
                min_value=0,
                max_value=512,
                value=0,
                disabled=not gpu_enabled,
            )

            st.markdown("---")
            st.subheader("4. Execution Options")
            exec_profile = st.selectbox(
                "Environment Profile",
                options=["local_env", "mac_native"],
                index=0,
                help="'local_env' uses your active Conda/Mamba + uv env (fastest). 'mac_native' lets Nextflow manage Conda.",
            )

            opt_c1, opt_c2 = st.columns(2)
            with opt_c1:
                de_design = st.text_input("DE Design Formula", value="condition")
                resume_run = st.checkbox("Resume previous run (-resume)", value=True)
                skip_trimming = st.checkbox("Skip fastp trimming", value=False)
            with opt_c2:
                de_source = st.selectbox("Primary DE Count Matrix", options=["auto", "star", "salmon"], index=0)
                skip_de = st.checkbox("Skip PyDESeq2 DE", value=False)
                skip_gpu = st.checkbox("Skip GPU Analytics", value=False)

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
        if transcriptome_fa.strip():
            cmd += ["--transcriptome_fasta", transcriptome_fa.strip()]
        if star_index.strip():
            cmd += ["--star_index", star_index.strip()]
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

        st.subheader("Generated Nextflow Command")
        st.code(" \\\n  ".join(shlex.quote(c) for c in cmd), language="bash")

        if st.button("▶️ Run RNA-seq Pipeline", type="primary", use_container_width=True):
            st.write("### Live Pipeline Execution Log")
            log_box = st.empty()
            lines = []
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
                if rc == 0:
                    st.success("Pipeline completed successfully! Switch to the 'Results & Plots Viewer' tab.")
                else:
                    st.error(f"Pipeline exited with code {rc}. Check the log above for details.")
            except FileNotFoundError:
                st.error(
                    "`nextflow` was not found in PATH. Run `bash scripts/setup_mac.sh` and activate your conda environment first."
                )

    # =========================================================================
    # TAB 2: Results & Plots Viewer
    # =========================================================================
    with tab_results:
        res_dir = Path(st.text_input("Results Directory to Inspect", value=str(PROJECT_ROOT / "results")))
        if not res_dir.exists():
            st.warning(f"Directory `{res_dir}` does not exist yet. Run the pipeline first.")
        else:
            telemetry_file = res_dir / "gpu_analytics" / "gpu_report" / "gpu_telemetry.json"
            if telemetry_file.exists():
                st.subheader("Apple GPU Analytics Telemetry")
                st.json(json.loads(telemetry_file.read_text(encoding="utf-8")))

            plot_paths = sorted(res_dir.rglob("*.png"))
            if plot_paths:
                st.subheader("Generated Visualizations")
                cols = st.columns(2)
                for idx, p in enumerate(plot_paths):
                    with cols[idx % 2]:
                        st.image(str(p), caption=p.relative_to(res_dir).as_posix(), use_container_width=True)
            else:
                st.info("No PNG plots found yet in this results directory.")

            de_csvs = sorted((res_dir / "differential_expression").rglob("DE_*.csv")) if (res_dir / "differential_expression").exists() else []
            if de_csvs:
                st.subheader("Differential Expression Tables")
                chosen_de = st.selectbox("Select DE Contrast Table", options=de_csvs, format_func=lambda p: p.name)
                st.dataframe(pd.read_csv(chosen_de).head(200), use_container_width=True)

    # =========================================================================
    # TAB 3: Mac GPU & Memory Guide
    # =========================================================================
    with tab_help:
        st.markdown(
            """
            ### Managing Unified Memory & Apple GPU Ceiling on macOS
            On Apple Silicon, CPU and GPU share the same physical Unified Memory pool. By default, macOS caps
            Metal GPU wired memory at **~65–75%** of total RAM.

            - **Inspect current Mac hardware & GPU ceiling:**
              ```bash
              bash bin/mac_gpu_config.sh --info
              ```
            - **Temporarily adjust Metal GPU ceiling (e.g., 52 GB on a 64 GB Mac):**
              ```bash
              sudo bash bin/mac_gpu_config.sh --set-gb 52
              ```
            - **Reset to macOS default:**
              ```bash
              sudo bash bin/mac_gpu_config.sh --reset
              ```
            > **Note:** Always leave at least **6–8 GB** of Unified Memory for macOS and background apps.
            """
        )


if __name__ == "__main__":
    main()
