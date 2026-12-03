#!/usr/bin/env python3
"""
Automated End-to-End Test Suite for Apple Silicon GPU-Focused Bulk RNA-seq Pipeline.
Tests:
  1. merge_counts.py (Salmon + GTF tx2gene, featureCounts + TPM math, 'both' mode)
  2. run_pydeseq2.py (end-to-end differential expression, normalized counts, volcano plot)
  3. gpu_rnaseq_analytics.py (PCA, scree, correlation heatmap, top-gene heatmap, telemetry)
  4. gui_launcher.py (hardware detection and module integrity)
  5. Repository hygiene (LF line endings for macOS scripts, valid Nextflow & YAML files)
"""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

PROJECT_ROOT = Path(__file__).resolve().parent.parent


class TestPipelineEndToEnd(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.tmpdir.name)
        self.samples = [f"CTRL_{i}" for i in range(1, 5)] + [f"TREAT_{i}" for i in range(1, 5)]
        self.conditions = ["control"] * 4 + ["treated"] * 4

        # Samplesheet
        self.samplesheet = self.tmp / "samplesheet.csv"
        pd.DataFrame(
            {
                "sample": self.samples,
                "fastq_1": [f"/tmp/{s}_R1.fastq.gz" for s in self.samples],
                "fastq_2": [f"/tmp/{s}_R2.fastq.gz" for s in self.samples],
                "condition": self.conditions,
                "batch": ["b1", "b1", "b2", "b2"] * 2,
            }
        ).to_csv(self.samplesheet, index=False)

        # Contrasts
        self.contrasts = self.tmp / "contrasts.csv"
        pd.DataFrame(
            [
                {
                    "contrast_name": "treated_vs_control",
                    "variable": "condition",
                    "treatment": "treated",
                    "control": "control",
                }
            ]
        ).to_csv(self.contrasts, index=False)

        # Synthetic GTF with 60 genes (2 transcripts each)
        self.gtf = self.tmp / "genes.gtf"
        gtf_lines = []
        for g in range(1, 61):
            for t in (1, 2):
                gtf_lines.append(
                    f'chr1\ttest\texon\t{g*1000}\t{g*1000+500}\t.\t+\t.\tgene_id "GENE_{g:03d}"; transcript_id "TX_{g:03d}.{t}";'
                )
        self.gtf.write_text("\n".join(gtf_lines) + "\n", encoding="utf-8")

        # Synthetic Salmon quant.sf directories
        rng = np.random.default_rng(123)
        self.salmon_dirs = []
        for idx, s in enumerate(self.samples):
            sdir = self.tmp / "salmon" / s
            sdir.mkdir(parents=True, exist_ok=True)
            rows = []
            for g in range(1, 61):
                base = 100.0 if g > 20 else (300.0 if (g <= 10 and idx >= 4) else (25.0 if (11 <= g <= 20 and idx >= 4) else 100.0))
                for t in (1, 2):
                    num_reads = float(rng.poisson(base))
                    tpm = num_reads * 2.0
                    rows.append(
                        {
                            "Name": f"TX_{g:03d}.{t}",
                            "Length": 1000,
                            "EffectiveLength": 850.0,
                            "TPM": tpm,
                            "NumReads": num_reads,
                        }
                    )
            pd.DataFrame(rows).to_csv(sdir / "quant.sf", sep="\t", index=False)
            self.salmon_dirs.append(sdir)

        # Synthetic MetalKallisto / Kallisto abundance.tsv directories
        self.kallisto_dirs = []
        for idx, s in enumerate(self.samples):
            kdir = self.tmp / "metalkallisto" / s
            kdir.mkdir(parents=True, exist_ok=True)
            krows = []
            for g in range(1, 61):
                base = 100.0 if g > 20 else (300.0 if (g <= 10 and idx >= 4) else (25.0 if (11 <= g <= 20 and idx >= 4) else 100.0))
                for t in (1, 2):
                    est = float(rng.poisson(base))
                    krows.append(
                        {
                            "target_id": f"TX_{g:03d}.{t}",
                            "length": 1000,
                            "eff_length": 850.0,
                            "est_counts": est,
                            "tpm": est * 2.0,
                        }
                    )
            pd.DataFrame(krows).to_csv(kdir / "abundance.tsv", sep="\t", index=False)
            self.kallisto_dirs.append(kdir)

        # Synthetic STAR --quantMode GeneCounts (*.ReadsPerGene.out.tab)
        self.star_gc_files = []
        for idx, s in enumerate(self.samples):
            gc_fp = self.tmp / f"{s}.ReadsPerGene.out.tab"
            lines = [
                "N_unmapped\t10\t10\t10",
                "N_multimapping\t5\t5\t5",
                "N_noFeature\t20\t20\t20",
                "N_ambiguous\t2\t2\t2",
            ]
            for g in range(1, 61):
                c_val = int(rng.poisson(120 if g > 20 else (400 if (g <= 10 and idx >= 4) else (30 if (11 <= g <= 20 and idx >= 4) else 120))))
                lines.append(f"GENE_{g:03d}\t{c_val}\t{c_val}\t{c_val}")
            gc_fp.write_text("\n".join(lines) + "\n", encoding="utf-8")
            self.star_gc_files.append(gc_fp)

        # Synthetic Subread featureCounts table
        self.fc_file = self.tmp / "featurecounts_gene_counts.txt"
        fc_rows = []
        for g in range(1, 61):
            row = {
                "Geneid": f"GENE_{g:03d}",
                "Chr": "chr1",
                "Start": g * 1000,
                "End": g * 1000 + 1000,
                "Strand": "+",
                "Length": 1000,
            }
            for idx, s in enumerate(self.samples):
                base = 120.0
                if g <= 10 and idx >= 4:
                    base = 480.0
                elif 11 <= g <= 20 and idx >= 4:
                    base = 30.0
                row[f"/work/{s}.Aligned.sortedByCoord.out.bam"] = int(rng.poisson(base))
            fc_rows.append(row)
        with open(self.fc_file, "w", encoding="utf-8") as fh:
            fh.write("# Program:featureCounts v2.0.6\n")
            pd.DataFrame(fc_rows).to_csv(fh, sep="\t", index=False)

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_1_merge_counts_both_modes(self):
        out_dir = self.tmp / "merged"
        cmd = [
            sys.executable,
            str(PROJECT_ROOT / "bin" / "merge_counts.py"),
            "--samplesheet", str(self.samplesheet),
            "--gtf", str(self.gtf),
            "--salmon-dirs", *[str(d) for d in self.salmon_dirs],
            "--kallisto-dirs", *[str(d) for d in self.kallisto_dirs],
            "--star-genecounts", *[str(f) for f in self.star_gc_files],
            "--featurecounts", str(self.fc_file),
            "--primary-source", "auto",
            "--outdir", str(out_dir),
        ]
        subprocess.run(cmd, check=True)

        for fname in [
            "primary_gene_counts.csv",
            "primary_gene_tpm.csv",
            "salmon_gene_counts.csv",
            "salmon_gene_tpm.csv",
            "metalkallisto_gene_counts.csv",
            "metalkallisto_gene_tpm.csv",
            "star_genecounts_gene_counts.csv",
            "star_genecounts_gene_tpm.csv",
            "star_fc_gene_counts.csv",
            "star_fc_gene_tpm.csv",
            "count_summary.json",
        ]:
            self.assertTrue((out_dir / fname).exists(), f"Missing {fname}")

        summary = json.loads((out_dir / "count_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["primary_source"], "star_featurecounts")
        self.assertEqual(summary["salmon_genes"], 60)
        self.assertEqual(summary["metalkallisto_genes"], 60)
        self.assertEqual(summary["star_genecounts_genes"], 60)
        self.assertEqual(summary["star_fc_genes"], 60)

        # Verify TPM columns sum to ~1,000,000
        star_tpm = pd.read_csv(out_dir / "star_fc_gene_tpm.csv", index_col=0)
        for col in star_tpm.columns:
            self.assertAlmostEqual(star_tpm[col].sum(), 1e6, delta=1.0)

    def test_2_gpu_analytics_and_de_end_to_end(self):
        merged_dir = self.tmp / "merged_e2e"
        subprocess.run(
            [
                sys.executable,
                str(PROJECT_ROOT / "bin" / "merge_counts.py"),
                "--samplesheet", str(self.samplesheet),
                "--featurecounts", str(self.fc_file),
                "--outdir", str(merged_dir),
            ],
            check=True,
        )

        # Run PyDESeq2 DE
        de_dir = self.tmp / "de_results"
        subprocess.run(
            [
                sys.executable,
                str(PROJECT_ROOT / "bin" / "run_pydeseq2.py"),
                "--counts", str(merged_dir / "primary_gene_counts.csv"),
                "--samplesheet", str(self.samplesheet),
                "--contrasts", str(self.contrasts),
                "--design", "condition",
                "--cpus", "2",
                "--outdir", str(de_dir),
            ],
            check=True,
        )
        self.assertTrue((de_dir / "de_summary.json").exists())
        self.assertTrue((de_dir / "DE_treated_vs_control.csv").exists())
        self.assertTrue((de_dir / "volcano_treated_vs_control.png").exists())
        de_summary = json.loads((de_dir / "de_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(de_summary["status"], "ok")
        self.assertGreater(de_summary["contrasts"][0]["up"], 0)
        self.assertGreater(de_summary["contrasts"][0]["down"], 0)

        # Run GPU Analytics (falls back cleanly to CPU on non-Mac CI, uses MLX/MPS on Apple Silicon)
        gpu_dir = self.tmp / "gpu_report"
        subprocess.run(
            [
                sys.executable,
                str(PROJECT_ROOT / "bin" / "gpu_rnaseq_analytics.py"),
                "--counts", str(merged_dir / "primary_gene_counts.csv"),
                "--tpm", str(merged_dir / "primary_gene_tpm.csv"),
                "--samplesheet", str(self.samplesheet),
                "--de-dir", str(de_dir),
                "--gpu-enabled",
                "--gpu-backend", "auto",
                "--gpu-memory-fraction", "0.60",
                "--n-pcs", "5",
                "--top-var-genes", "50",
                "--outdir", str(gpu_dir),
            ],
            check=True,
        )
        for fname in [
            "library_qc_panel.png",
            "library_qc_panel.pdf",
            "pca_coordinates.csv",
            "pca_variance_explained.csv",
            "sample_correlation_matrix.csv",
            "pca_plot.png",
            "pca_plot.pdf",
            "pca_scree.png",
            "sample_correlation_heatmap.png",
            "top_variable_genes_heatmap.png",
            "gpu_telemetry.json",
        ]:
            self.assertTrue((gpu_dir / fname).exists(), f"Missing GPU analytics output: {fname}")

        # Run Automated Scientific & Reproducibility Report Generator
        params_json = self.tmp / "params.json"
        params_json.write_text(
            json.dumps(
                {
                    "_profile": "local_env,mac_64gb",
                    "aligner": "both",
                    "qc_tool": "auto",
                    "star_decompressor": "auto",
                    "star_stream_samtools_sort": True,
                    "reference_species": "Homo sapiens",
                    "reference_build": "GRCh38.p14",
                    "reference_source": "GENCODE",
                    "reference_release": "Release 46",
                    "reference_download_url": "https://www.gencodegenes.org/human/release_46.html",
                    "gtf": str(self.gtf),
                }
            ),
            encoding="utf-8",
        )
        rep_dir = self.tmp / "report"
        subprocess.run(
            [
                sys.executable,
                str(PROJECT_ROOT / "bin" / "generate_report.py"),
                "--samplesheet", str(self.samplesheet),
                "--count-summary", str(merged_dir / "count_summary.json"),
                "--de-dir", str(de_dir),
                "--gpu-dir", str(gpu_dir),
                "--params-json", str(params_json),
                "--outdir", str(rep_dir),
            ],
            check=True,
        )
        for rfile in [
            "RNAseq_Analysis_Report.html",
            "RNAseq_Analysis_Report.md",
            "Methods_Draft.md",
            "citations.bib",
            "reproducibility_manifest.json",
        ]:
            self.assertTrue((rep_dir / rfile).exists(), f"Missing report file: {rfile}")
        html_txt = (rep_dir / "RNAseq_Analysis_Report.html").read_text(encoding="utf-8")
        bib_txt = (rep_dir / "citations.bib").read_text(encoding="utf-8")
        methods_txt = (rep_dir / "Methods_Draft.md").read_text(encoding="utf-8")
        self.assertIn("data:image/png;base64,", html_txt)
        self.assertIn("--star_stream_samtools_sort true", html_txt)
        self.assertIn("GRCh38.p14", html_txt)
        self.assertIn("https://www.gencodegenes.org/human/release_46.html", html_txt)
        self.assertIn("@article{dobin2013star", bib_txt)
        self.assertIn("@article{muzellec2023pydeseq2", bib_txt)
        self.assertIn("Draft Materials & Methods", methods_txt)

    def test_3_repo_configs_and_line_endings(self):
        # Validate conda YAML parses cleanly
        env_yml = PROJECT_ROOT / "env" / "environment-osx-arm64.yml"
        data = yaml.safe_load(env_yml.read_text(encoding="utf-8"))
        self.assertIn("dependencies", data)
        deps_str = " ".join(str(d) for d in data["dependencies"])
        for tool in ["falco", "salmon", "kallisto", "star", "hisat2", "subread", "fastp", "fastqc", "samtools", "pigz", "cmake", "multiqc", "nextflow"]:
            self.assertIn(tool, deps_str)

        # Ensure all shell & macOS .command scripts have LF line endings (no CRLF that breaks macOS bash)
        for pattern in ("*.sh", "*.command"):
            for sh_file in PROJECT_ROOT.rglob(pattern):
                raw = sh_file.read_bytes()
                self.assertNotIn(b"\r\n", raw, f"CRLF line endings found in {sh_file}")

    def test_4_nextflow_modules_and_configs(self):
        import re

        main_nf = (PROJECT_ROOT / "main.nf").read_text(encoding="utf-8")
        includes = re.findall(
            r"include\s*\{\s*(\w+)(?:\s+as\s+\w+)?\s*\}\s*from\s*['\"]([^'\"]+)['\"]",
            main_nf,
        )
        self.assertGreaterEqual(len(includes), 12)
        for proc, mod in includes:
            mod_path = PROJECT_ROOT / (mod + ".nf")
            self.assertTrue(mod_path.exists(), f"Missing Nextflow module: {mod_path}")
            txt = mod_path.read_text(encoding="utf-8")
            self.assertRegex(txt, rf"process\s+{proc}\s*\{{", f"Process {proc} missing in {mod_path}")
            self.assertEqual(txt.count("{"), txt.count("}"), f"Unbalanced braces in {mod_path}")

        for cfg_rel in ["nextflow.config", "conf/base.config", "conf/mac_profiles.config"]:
            cfg_path = PROJECT_ROOT / cfg_rel
            self.assertTrue(cfg_path.exists(), f"Missing config: {cfg_path}")
            txt = cfg_path.read_text(encoding="utf-8")
            self.assertEqual(txt.count("{"), txt.count("}"), f"Unbalanced braces in {cfg_path}")

    def test_5_gui_hardware_recommendations(self):
        import types

        sys.modules.setdefault("streamlit", types.ModuleType("streamlit"))
        sys.path.insert(0, str(PROJECT_ROOT / "app"))
        import gui_launcher as gui

        r16 = gui.hardware_recommendations(
            {"total_ram_gb": 16, "cpu_count": 8, "perf_cores": 4, "mlx_available": True, "mps_available": True}
        )
        self.assertEqual(r16["preset"], "mac_16gb")
        self.assertEqual(r16["aligner"], "salmon")
        self.assertFalse(r16["star_ok"])

        r32 = gui.hardware_recommendations(
            {"total_ram_gb": 32, "cpu_count": 12, "perf_cores": 8, "mlx_available": True, "mps_available": True}
        )
        self.assertEqual(r32["preset"], "mac_32gb")
        self.assertEqual(r32["aligner"], "salmon_hisat2")
        self.assertTrue(r32["star_ok"])

        r64 = gui.hardware_recommendations(
            {"total_ram_gb": 64, "cpu_count": 16, "perf_cores": 12, "mlx_available": True, "mps_available": True}
        )
        self.assertEqual(r64["preset"], "mac_64gb")
        self.assertEqual(r64["aligner"], "both")
        self.assertEqual(r64["gpu_backend"], "mlx")

    def test_6_auto_samplesheet_discovery(self):
        fq_dir = self.tmp / "raw_fastqs"
        fq_dir.mkdir()
        for fname in [
            "CTRL_1_S1_L001_R1_001.fastq.gz",
            "CTRL_1_S1_L001_R2_001.fastq.gz",
            "TREAT_1_1.fq.gz",
            "TREAT_1_2.fq.gz",
            "SINGLE_2.fastq.gz",
        ]:
            (fq_dir / fname).write_bytes(b"")

        out_csv = self.tmp / "discovered_samplesheet.csv"
        subprocess.run(
            [
                sys.executable,
                str(PROJECT_ROOT / "scripts" / "auto_samplesheet.py"),
                "--fastq-dir", str(fq_dir),
                "--output", str(out_csv),
            ],
            check=True,
        )
        df = pd.read_csv(out_csv).set_index("sample")
        self.assertEqual(len(df), 3)
        self.assertEqual(df.loc["CTRL_1", "condition"], "CTRL")
        self.assertTrue(str(df.loc["CTRL_1", "fastq_2"]).endswith("R2_001.fastq.gz"))
        self.assertEqual(df.loc["TREAT_1", "condition"], "TREAT")
        self.assertTrue(str(df.loc["TREAT_1", "fastq_2"]).endswith("_2.fq.gz"))
        self.assertEqual(df.loc["SINGLE_2", "condition"], "SINGLE")
        self.assertTrue(pd.isna(df.loc["SINGLE_2", "fastq_2"]) or str(df.loc["SINGLE_2", "fastq_2"]) == "")


if __name__ == "__main__":
    unittest.main(verbosity=2)
