#!/usr/bin/env python3
"""
Automated End-to-End Scientific & Reproducibility Report Generator
==================================================================
Produces:
  1. RNAseq_Analysis_Report.html  (Self-contained HTML with base64-embedded 300-DPI figures)
  2. RNAseq_Analysis_Report.md    (Publication/GitHub-ready Markdown report)
  3. reproducibility_manifest.json (Machine-readable full parameters, software versions, DB provenance)

Includes:
  - Executive summary & key cohort facts
  - All publication-ready figures (QC panel, PCA, Scree, Correlation Clustermap,
    Top-50 Variable Genes Heatmap, Volcano & MA plots, and per-step timing chart)
  - Plain-English biological & statistical interpretation tailored to the actual run results
  - Exact reproducible CLI command with EVERY parameter explicitly listed (including all defaults)
  - Captured software & Python package versions
  - Reference genome/transcriptome/GTF database versions, download URLs, sizes, and SHA-256 hashes
"""

import argparse
import base64
import datetime
import hashlib
import html
import json
import platform
import shlex
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd


def sha256_quick(path_str: Optional[str]) -> Tuple[str, str]:
    """Return (size_human, sha256_or_note) for a file or directory without stalling on huge files."""
    if not path_str:
        return ("—", "Not provided")
    p = Path(path_str)
    if not p.exists():
        return ("—", f"Path recorded (not local to report container): {p.name}")
    if p.is_dir():
        files = sorted(f for f in p.rglob("*") if f.is_file())
        total_mb = sum(f.stat().st_size for f in files) / (1024 * 1024)
        return (f"{total_mb:.1f} MB ({len(files)} files)", f"Directory index ({p.name})")
    size_bytes = p.stat().st_size
    size_mb = size_bytes / (1024 * 1024)
    # Hash full file up to 250 MB; for multi-GB FASTAs hash first+last 16 MB + size for fast provenance
    h = hashlib.sha256()
    if size_bytes <= 250 * 1024 * 1024:
        with open(p, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        return (f"{size_mb:.2f} MB", h.hexdigest()[:16] + "… (SHA-256)")
    else:
        with open(p, "rb") as fh:
            h.update(fh.read(16 * 1024 * 1024))
            fh.seek(max(0, size_bytes - 16 * 1024 * 1024))
            h.update(fh.read(16 * 1024 * 1024))
            h.update(str(size_bytes).encode())
        return (f"{size_mb:.1f} MB", h.hexdigest()[:16] + "… (fast SHA-256)")


def probe_tool_version(cmd: List[str]) -> str:
    exe = cmd[0]
    if shutil.which(exe) is None:
        return "Not installed in current environment"
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=5)
        out = (res.stdout + "\n" + res.stderr).strip()
        for line in out.splitlines():
            line = line.strip()
            if line:
                return line[:120]
        return "Installed (version string empty)"
    except Exception as exc:
        return f"Installed (probe error: {exc})"


def capture_software_versions() -> Dict[str, str]:
    versions = {
        "OS / Platform": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "Python": platform.python_version(),
    }
    if platform.system() == "Darwin":
        try:
            chip = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
            ram_gb = int(subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip()) // (1024 ** 3)
            versions["Apple Silicon Hardware"] = f"{chip} ({ram_gb} GB Unified Memory)"
        except Exception:
            pass

    # Python packages
    for pkg in ["mlx", "torch", "pydeseq2", "pandas", "numpy", "scipy", "matplotlib", "seaborn", "streamlit", "rapidgzip"]:
        try:
            mod = __import__(pkg)
            versions[f"python:{pkg}"] = getattr(mod, "__version__", "installed")
        except Exception:
            versions[f"python:{pkg}"] = "Not installed"

    # CLI bioinformatics tools
    cli_probes = {
        "nextflow": ["nextflow", "-version"],
        "falco": ["falco", "--version"],
        "fastqc": ["fastqc", "--version"],
        "fastp": ["fastp", "--version"],
        "salmon": ["salmon", "--version"],
        "kallisto": ["kallisto", "version"],
        "metalkallisto": ["metalkallisto"],
        "STAR": ["STAR", "--version"],
        "hisat2": ["hisat2", "--version"],
        "featureCounts": ["featureCounts", "-v"],
        "samtools": ["samtools", "--version"],
        "rapidgzip": ["rapidgzip", "--version"],
        "pigz": ["pigz", "--version"],
        "multiqc": ["multiqc", "--version"],
    }
    for name, cmd in cli_probes.items():
        versions[name] = probe_tool_version(cmd)
    return versions


def build_exact_cli_command(params: Dict) -> str:
    """Reconstruct a complete, explicit Nextflow CLI command including EVERY default parameter."""
    lines = ["nextflow run main.nf \\"]
    profile = params.get("_profile", "local_env")
    lines.append(f"  -profile {shlex.quote(str(profile))} \\")
    # Sort all parameters deterministically so every default is transparently visible
    for k in sorted(params.keys()):
        if k.startswith("_"):
            continue
        v = params[k]
        if v is None:
            val_str = "null"
        elif isinstance(v, bool):
            val_str = "true" if v else "false"
        else:
            val_str = shlex.quote(str(v))
        lines.append(f"  --{k} {val_str} \\")
    lines.append("  -resume")
    return "\n".join(lines)


TOOL_CITATIONS = {
    "nextflow": (
        "Di Tommaso P et al. Nextflow enables reproducible computational workflows. Nature Biotechnology 35, 316-319 (2017).",
        "@article{ditommaso2017nextflow,\n  title={Nextflow enables reproducible computational workflows},\n  author={Di Tommaso, Paolo and Chatzou, Maria and Floden, Evan W and Barja, Pablo Prieto and Palumbo, Emilio and Notredame, Cedric},\n  journal={Nature Biotechnology},\n  volume={35},\n  number={4},\n  pages={316--319},\n  year={2017},\n  doi={10.1038/nbt.3820}\n}",
    ),
    "falco": (
        "de Sena Brandine G & Smith AD. Falco: high-speed FastQC emulation for quality control of sequencing data. F1000Research 8:1874 (2021).",
        "@article{desenabrandine2021falco,\n  title={Falco: high-speed FastQC emulation for quality control of sequencing data},\n  author={de Sena Brandine, Guilherme and Smith, Andrew D},\n  journal={F1000Research},\n  volume={8},\n  pages={1874},\n  year={2021},\n  doi={10.12688/f1000research.21142.2}\n}",
    ),
    "fastp": (
        "Chen S et al. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics 34(17), i884-i890 (2018).",
        "@article{chen2018fastp,\n  title={fastp: an ultra-fast all-in-one FASTQ preprocessor},\n  author={Chen, Shifu and Zhou, Yanqing and Chen, Yaru and Gu, Jia},\n  journal={Bioinformatics},\n  volume={34},\n  number={17},\n  pages={i884--i890},\n  year={2018},\n  doi={10.1093/bioinformatics/bty560}\n}",
    ),
    "STAR": (
        "Dobin A et al. STAR: ultrafast universal RNA-seq aligner. Bioinformatics 29(1), 15-21 (2013).",
        "@article{dobin2013star,\n  title={STAR: ultrafast universal RNA-seq aligner},\n  author={Dobin, Alexander and Davis, Carrie A and Schlesinger, Felix and Drenkow, Jorg and Zaleski, Chris and Jha, Sonali and Batut, Philippe and Chaisson, Mark and Gingeras, Thomas R},\n  journal={Bioinformatics},\n  volume={29},\n  number={1},\n  pages={15--21},\n  year={2013},\n  doi={10.1093/bioinformatics/bts635}\n}",
    ),
    "hisat2": (
        "Kim D et al. Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. Nature Biotechnology 37, 907-915 (2019).",
        "@article{kim2019hisat2,\n  title={Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype},\n  author={Kim, Daehwan and Paggi, Joseph M and Park, Chanhee and Bennett, Christopher and Salzberg, Steven L},\n  journal={Nature Biotechnology},\n  volume={37},\n  number={8},\n  pages={907--915},\n  year={2019},\n  doi={10.1038/s41587-019-0201-4}\n}",
    ),
    "salmon": (
        "Patro R et al. Salmon provides fast and bias-aware quantification of transcript expression. Nature Methods 14, 417-419 (2017).",
        "@article{patro2017salmon,\n  title={Salmon provides fast and bias-aware quantification of transcript expression},\n  author={Patro, Rob and Duggal, Geet and Love, Michael I and Irizarry, Rafael A and Kingsford, Carl},\n  journal={Nature Methods},\n  volume={14},\n  number={4},\n  pages={417--419},\n  year={2017},\n  doi={10.1038/nmeth.4197}\n}",
    ),
    "metalkallisto": (
        "Bray NL et al. Near-optimal probabilistic RNA-seq quantification (kallisto). Nature Biotechnology 34, 525-527 (2016); Melsted P et al. RNA-seq analysis in seconds using GPUs (bioRxiv 2026).",
        "@article{bray2016kallisto,\n  title={Near-optimal probabilistic RNA-seq quantification},\n  author={Bray, Nicolas L and Pimentel, Harold and Melsted, P{\\'a}ll and Pachter, Lior},\n  journal={Nature Biotechnology},\n  volume={34},\n  number={5},\n  pages={525--527},\n  year={2016},\n  doi={10.1038/nbt.3519}\n}",
    ),
    "featureCounts": (
        "Liao Y, Smyth GK & Shi W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. Bioinformatics 30(7), 923-930 (2014).",
        "@article{liao2014featurecounts,\n  title={featureCounts: an efficient general purpose program for assigning sequence reads to genomic features},\n  author={Liao, Yang and Smyth, Gordon K and Shi, Wei},\n  journal={Bioinformatics},\n  volume={30},\n  number={7},\n  pages={923--930},\n  year={2014},\n  doi={10.1093/bioinformatics/btt656}\n}",
    ),
    "samtools": (
        "Danecek P et al. Twelve years of SAMtools and BCFtools. GigaScience 10(2), giab008 (2021).",
        "@article{danecek2021samtools,\n  title={Twelve years of SAMtools and BCFtools},\n  author={Danecek, Petr and Bonfield, James K and Liddle, Jennifer and Marshall, John and Ohan, Valeriu and Pollard, Martin O and Whitwham, Andrew and Keane, Thomas and McCarthy, Shane A and Davies, Robert M and Li, Heng},\n  journal={GigaScience},\n  volume={10},\n  number={2},\n  pages={giab008},\n  year={2021},\n  doi={10.1093/gigascience/giab008}\n}",
    ),
    "pydeseq2": (
        "Muzellec B et al. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. Bioinformatics 39(9), btad547 (2023).",
        "@article{muzellec2023pydeseq2,\n  title={PyDESeq2: a python package for bulk RNA-seq differential expression analysis},\n  author={Muzellec, Boris and Tele{\\'n}czuk, Maria and Cabeli, Vincent and Andreux, Mathieu},\n  journal={Bioinformatics},\n  volume={39},\n  number={9},\n  pages={btad547},\n  year={2023},\n  doi={10.1093/bioinformatics/btad547}\n}",
    ),
    "multiqc": (
        "Ewels P et al. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics 32(19), 3047-3048 (2016).",
        "@article{ewels2016multiqc,\n  title={MultiQC: summarize analysis results for multiple tools and samples in a single report},\n  author={Ewels, Philip and Magnusson, M{\\aa}ns and Lundin, Sverker and K{\\\"a}ller, Max},\n  journal={Bioinformatics},\n  volume={32},\n  number={19},\n  pages={3047--3048},\n  year={2016},\n  doi={10.1093/bioinformatics/btw354}\n}",
    ),
}


def generate_methods_and_bibtex(
    params: Dict, versions: Dict, count_summary: Dict, de_summary: Dict, gpu_tel: Dict
) -> Tuple[str, str]:
    """Generate a publication-ready Materials & Methods paragraph and BibTeX file."""
    aligner = str(params.get("aligner", "both"))
    species = params.get("reference_species", "Homo sapiens")
    build = params.get("reference_build", "GRCh38.p14")
    source = params.get("reference_source", "GENCODE")
    release = params.get("reference_release", "Release 46")
    url = params.get("reference_download_url", "https://www.gencodegenes.org/")
    qc_tool = params.get("qc_tool", "auto")
    design = " + ".join(de_summary.get("design", ["condition"]))
    padj_cut = de_summary.get("padj_cutoff", 0.05)
    lfc_cut = de_summary.get("lfc_cutoff", 1.0)
    primary = count_summary.get("primary_source", "star_featurecounts")
    backend = gpu_tel.get("active_backend", "cpu").upper()

    methods = f"""# Draft Materials & Methods (Publication-Ready)

Bulk RNA-seq data processing and analysis were performed using the reproducible Nextflow DSL2 workflow `apple-silicon-rnaseq` (Nextflow: `{versions.get('nextflow', 'N/A')}`) executed on `{versions.get('OS / Platform', 'macOS Apple Silicon')}`.

Raw FASTQ sequencing reads were assessed for base quality and adapter content using `{qc_tool}` (`falco`: `{versions.get('falco', 'N/A')}`; `FastQC`: `{versions.get('fastqc', 'N/A')}`) and quality- and adapter-trimmed with `fastp` (`{versions.get('fastp', 'N/A')}`). Reference genome and gene annotations for *{species}* (assembly `{build}`, {source} `{release}`, downloaded from {url}) were used for alignment and quantification under pipeline mode `--aligner {aligner}` (strandedness: `{params.get('strandedness', 'auto')}`).

Where splice-aware genome alignment was enabled, reads were aligned with `STAR` (`{versions.get('STAR', 'N/A')}`) using parallel FASTQ decompression (`--star_decompressor {params.get('star_decompressor', 'auto')}`), `--quantMode GeneCounts`, and single-pass `samtools` (`{versions.get('samtools', 'N/A')}`) coordinate sorting and indexing (`--star_bam_compression {params.get('star_bam_compression', 1)}`), or with `HISAT2` (`{versions.get('hisat2', 'N/A')}`), followed by exon-level gene counting with Subread `featureCounts` (`{versions.get('featureCounts', 'N/A')}`, `{params.get('featurecounts_extra_args', '-t exon -g gene_id')}`). Transcript-level pseudoalignment/quantification was additionally performed where configured using `Salmon` (`{versions.get('salmon', 'N/A')}`, `{params.get('salmon_extra_args', '--gcBias --seqBias --validateMappings')}`) or Apple Metal GPU `metalkallisto` (`pachterlab/kallisto`, `metal` branch).

Differential gene expression analysis was conducted on the `{primary}` gene count matrix ({de_summary.get('n_genes_filtered', 'N/A')} genes retained with ≥10 reads in ≥2 samples) using `PyDESeq2` (`{versions.get('python:pydeseq2', 'N/A')}`) with design formula `~ {design}` and Wald hypothesis testing; genes with Benjamini–Hochberg adjusted p-value < {padj_cut} and |log2 fold change| ≥ {lfc_cut} were declared significantly differentially expressed. Principal component analysis (PCA), sample-to-sample Pearson correlation clustering, and top variable gene Z-score heatmaps were computed using `{backend}` acceleration (Python `{versions.get('Python', 'N/A')}`, `mlx`: `{versions.get('python:mlx', 'N/A')}`, `torch`: `{versions.get('python:torch', 'N/A')}`). Quality control metrics across all stages were aggregated with `MultiQC` (`{versions.get('multiqc', 'N/A')}`).

## Key References
"""
    cite_keys = ["nextflow", "falco", "fastp", "samtools", "pydeseq2", "multiqc"]
    if aligner in ("both", "star", "metalkallisto_star"):
        cite_keys += ["STAR", "featureCounts"]
    if aligner in ("hisat2", "salmon_hisat2"):
        cite_keys += ["hisat2", "featureCounts"]
    if aligner in ("both", "salmon", "salmon_hisat2"):
        cite_keys.append("salmon")
    if aligner in ("metalkallisto", "metalkallisto_star"):
        cite_keys.append("metalkallisto")

    seen = []
    bib_entries = []
    for k in cite_keys:
        if k not in seen and k in TOOL_CITATIONS:
            seen.append(k)
            ref_txt, bib_txt = TOOL_CITATIONS[k]
            methods += f"- {ref_txt}\n"
            bib_entries.append(bib_txt)

    return methods, "\n\n".join(bib_entries) + "\n"


def encode_img_b64(img_path: Path) -> str:
    raw = img_path.read_bytes()
    return f"data:image/png;base64,{base64.b64encode(raw).decode('ascii')}"


def build_interpretation_bullets(
    count_summary: Dict, de_summary: Dict, gpu_tel: Dict
) -> List[Tuple[str, str]]:
    bullets = []
    n_samples = count_summary.get("n_samples", gpu_tel.get("n_samples", "N/A"))
    primary = count_summary.get("primary_source", "unknown")
    bullets.append(
        (
            "Quantification & Data Quality",
            f"The primary expression matrix was built from **{primary}** across **{n_samples} samples** "
            f"({gpu_tel.get('n_genes_total', 'N/A'):,} total genes). Check Panel A & B of the Library QC plot: "
            "healthy bulk RNA-seq libraries typically show comparable sequencing depth across replicates and aligned median log2(TPM+1) distributions."
            if isinstance(gpu_tel.get("n_genes_total"), int)
            else f"Primary expression matrix source: **{primary}** across **{n_samples} samples**.",
        )
    )

    pc1 = gpu_tel.get("pc1_var_pct")
    pc2 = gpu_tel.get("pc2_var_pct")
    if pc1 is not None and pc2 is not None:
        sep_note = (
            "PC1 captures a dominant biological or experimental axis (>40% variance). Verify that samples separate cleanly by your biological condition rather than batch."
            if pc1 >= 40
            else "Variance is spread across multiple principal components; inspect PC1 vs PC2 and the Scree plot for subtle treatment effects or batch covariates."
        )
        bullets.append(
            (
                "PCA & Clustering Interpretation",
                f"**PC1 explains {pc1:.1f}%** and **PC2 explains {pc2:.1f}%** of variance among the top "
                f"{gpu_tel.get('n_top_variable_genes', 5000):,} most variable genes (computed via **{gpu_tel.get('active_backend', 'cpu').upper()}**). {sep_note}",
            )
        )

    min_corr = gpu_tel.get("min_sample_corr")
    if min_corr is not None:
        corr_verdict = (
            "All sample pairs show strong global transcriptional concordance (r ≥ 0.85), indicating no gross sample swaps or degraded outliers."
            if min_corr >= 0.85
            else f"Minimum inter-sample Pearson correlation is **r = {min_corr:.3f}** (< 0.85). Inspect the Sample Correlation Clustermap to check whether this reflects strong biological divergence between groups or a potential outlier sample."
        )
        bullets.append(("Sample Correlation & Outlier Check", corr_verdict))

    contrasts = de_summary.get("contrasts", [])
    if contrasts:
        padj_c = de_summary.get("padj_cutoff", 0.05)
        lfc_c = de_summary.get("lfc_cutoff", 1.0)
        parts = []
        for c in contrasts:
            top_u = ", ".join(c.get("top_up_genes", [])[:3]) or "none"
            top_d = ", ".join(c.get("top_down_genes", [])[:3]) or "none"
            parts.append(
                f"**{c['name']}**: **{c['up']:,} up-regulated** and **{c['down']:,} down-regulated** genes "
                f"(padj < {padj_c}, |log2FC| ≥ {lfc_c}; top up: `{top_u}`; top down: `{top_d}`)."
            )
        bullets.append(
            (
                "Differential Expression Findings (PyDESeq2)",
                " ".join(parts)
                + " On the **Volcano Plot**, genes in the upper-right (vermilion) are strongly up-regulated and upper-left (blue) are strongly down-regulated. "
                "On the **MA Plot**, verify that non-significant genes are centered symmetrically around log2FC = 0 across all expression levels.",
            )
        )
    else:
        bullets.append(
            (
                "Differential Expression Status",
                f"PyDESeq2 status: `{de_summary.get('status', 'not run')}`. Ensure at least 2 biological replicates per condition to run statistical hypothesis testing.",
            )
        )

    bullets.append(
        (
            "Recommended Biological Next Steps",
            "Take the significant gene lists from `DE_<contrast>.csv` (filtered by `padj < 0.05`) and run pathway & functional enrichment "
            "(GO Biological Process, Reactome, KEGG, or ranked GSEA using the `stat` or `log2FoldChange` column) to identify perturbed biological pathways.",
        )
    )
    return bullets


def main():
    parser = argparse.ArgumentParser(description="Generate self-contained reproducible RNA-seq HTML & Markdown report.")
    parser.add_argument("--samplesheet", required=True, type=Path)
    parser.add_argument("--count-summary", required=True, type=Path)
    parser.add_argument("--de-dir", type=Path, default=None)
    parser.add_argument("--gpu-dir", required=True, type=Path)
    parser.add_argument("--params-json", type=Path, default=None)
    parser.add_argument("--timing-chart", type=Path, default=None)
    parser.add_argument("--timings-json", type=Path, default=None)
    parser.add_argument("--outdir", type=Path, default=Path("report"))
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    generated_at = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    meta_df = pd.read_csv(args.samplesheet)
    count_summary = json.loads(args.count_summary.read_text(encoding="utf-8"))
    gpu_tel = json.loads((args.gpu_dir / "gpu_telemetry.json").read_text(encoding="utf-8"))

    de_summary = {"status": "skipped", "contrasts": []}
    if args.de_dir and (args.de_dir / "de_summary.json").exists():
        de_summary = json.loads((args.de_dir / "de_summary.json").read_text(encoding="utf-8"))

    params: Dict = {}
    if args.params_json and args.params_json.exists():
        params = json.loads(args.params_json.read_text(encoding="utf-8"))

    timings: Dict = {}
    if args.timings_json and args.timings_json.exists():
        timings = json.loads(args.timings_json.read_text(encoding="utf-8"))

    versions = capture_software_versions()
    exact_cli = build_exact_cli_command(params) if params else "nextflow run main.nf -profile local_env ..."
    interp_bullets = build_interpretation_bullets(count_summary, de_summary, gpu_tel)
    methods_md, bibtex_str = generate_methods_and_bibtex(params, versions, count_summary, de_summary, gpu_tel)
    (args.outdir / "Methods_Draft.md").write_text(methods_md, encoding="utf-8")
    (args.outdir / "citations.bib").write_text(bibtex_str, encoding="utf-8")

    # Collect all figures in clean scientific presentation order
    figures: List[Tuple[str, str, Path]] = []
    fig_candidates = [
        ("Figure 1: Sequencing Library Size & Expression Distribution QC", "Checks read depth consistency across samples (Panel A) and normalized log2(TPM+1) distributions (Panel B).", args.gpu_dir / "library_qc_panel.png"),
        ("Figure 2: Principal Component Analysis (PCA)", "Visualizes global transcriptional similarity between samples. Biological replicates should cluster tightly around their group centroid (✕).", args.gpu_dir / "pca_plot.png"),
        ("Figure 3: PCA Scree & Cumulative Variance Explained", "Shows how much total transcriptional variance each principal component captures.", args.gpu_dir / "pca_scree.png"),
        ("Figure 4: Sample-to-Sample Pearson Correlation Clustermap", "Hierarchically clusters samples by pairwise transcriptome correlation with condition color annotations.", args.gpu_dir / "sample_correlation_heatmap.png"),
        ("Figure 5: Top 50 Most Variable Genes Heatmap", "Row-wise Z-scored log2(TPM+1) expression of the 50 most variable genes showing co-regulated gene modules.", args.gpu_dir / "top_variable_genes_heatmap.png"),
    ]
    for title, desc, path in fig_candidates:
        if path.exists():
            figures.append((title, desc, path))

    if args.de_dir and args.de_dir.exists():
        for v_png in sorted(args.de_dir.glob("volcano_*.png")):
            cname = v_png.stem.replace("volcano_", "")
            figures.append((f"Figure (DE): Volcano Plot — {cname}", "Statistical significance (-log10 adjusted p-value) vs. effect size (log2 Fold Change) with top significant genes labeled.", v_png))
        for m_png in sorted(args.de_dir.glob("ma_plot_*.png")):
            cname = m_png.stem.replace("ma_plot_", "")
            figures.append((f"Figure (DE): MA Plot — {cname}", "Evaluates log2 Fold Change against mean normalized expression level to verify unbiased normalization.", m_png))

    if args.timing_chart and args.timing_chart.exists():
        figures.append(("Figure (Performance): Per-Step Wall-Clock Execution Timings", "Measured execution time per stage of the pipeline.", args.timing_chart))

    # Reference Database Provenance Table
    db_rows = [
        ("Reference Species", str(params.get("reference_species", "Not specified (set --reference_species)"))),
        ("Genome Assembly / Build", str(params.get("reference_build", "Not specified (set --reference_build, e.g. GRCh38.p14)"))),
        ("Annotation Database & Release", f"{params.get('reference_source', 'GENCODE / Ensembl')} — {params.get('reference_release', 'Not specified (set --reference_release)')}"),
        ("Official Download URL", str(params.get("reference_download_url", "https://www.gencodegenes.org/"))),
    ]
    for label, key in [
        ("Genome FASTA", "genome_fasta"),
        ("Transcriptome FASTA", "transcriptome_fasta"),
        ("Gene Annotation GTF", "gtf"),
        ("STAR Index", "star_index"),
        ("HISAT2 Index", "hisat2_index"),
        ("Salmon Index", "salmon_index"),
        ("Kallisto/MetalKallisto Index", "kallisto_index"),
    ]:
        val = params.get(key)
        if val:
            sz, hsh = sha256_quick(str(val))
            db_rows.append((label, f"`{val}` | Size: {sz} | Checksum: {hsh}"))

    # Save machine-readable reproducibility manifest
    manifest = {
        "generated_at": generated_at,
        "count_summary": count_summary,
        "de_summary": de_summary,
        "gpu_telemetry": gpu_tel,
        "timings_seconds": timings,
        "all_explicit_parameters": params,
        "exact_cli_command": exact_cli,
        "software_versions": versions,
        "reference_database_provenance": dict(db_rows),
    }
    (args.outdir / "reproducibility_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    # =================================================================================
    # Write Markdown Report
    # =================================================================================
    md_lines = [
        "# End-to-End Bulk RNA-seq Analysis & Reproducibility Report",
        "",
        f"**Generated:** {generated_at} | **Pipeline:** `apple-silicon-rnaseq` | **Aligner Mode:** `{params.get('aligner', 'N/A')}` | **Compute Backend:** `{gpu_tel.get('active_backend', 'cpu').upper()}`",
        "",
        "---",
        "",
        "## 1. Executive Summary & Dataset Facts",
        "",
        f"- **Samples Analyzed:** {len(meta_df)} (`{', '.join(meta_df['sample'].astype(str).tolist())}`)",
        f"- **Primary Count Source:** `{count_summary.get('primary_source', 'N/A')}` (All sources generated: `{', '.join(count_summary.get('sources', []))}`)",
        f"- **Genes Quantified:** {gpu_tel.get('n_genes_total', 'N/A')} total | {de_summary.get('n_genes_filtered', 'N/A')} passed expression filter (≥10 counts in ≥2 samples)",
        f"- **Differential Expression Design:** `~ {' + '.join(de_summary.get('design', ['condition']))}` (padj < {de_summary.get('padj_cutoff', 0.05)}, |log2FC| ≥ {de_summary.get('lfc_cutoff', 1.0)})",
        f"- **Apple GPU / Analytics Telemetry:** Backend `{gpu_tel.get('active_backend', 'cpu').upper()}`, GPU memory fraction `{gpu_tel.get('memory_fraction', 'N/A')}`, matrix compute `{gpu_tel.get('compute_seconds', 'N/A')} s`",
        "",
        "## 2. Plain-English Interpretation of Your Results",
        "",
    ]
    for heading, body in interp_bullets:
        md_lines.append(f"- **{heading}:** {body}")

    md_lines += ["", "## 3. Publication-Ready Figures (300 DPI PNG & Vector PDF)", ""]
    for title, desc, fpath in figures:
        md_lines += [f"### {title}", desc, "", f"![{title}]({fpath.as_posix()})", ""]

    md_lines += [
        "## 4. Exact Reproducible Command Line (All Explicit & Default Parameters)",
        "",
        "Run the exact command below from the pipeline root to reproduce this analysis:",
        "",
        "```bash",
        exact_cli,
        "```",
        "",
        "### Complete Parameter Table (Explicit + Defaults)",
        "",
        "| Parameter | Value Used |",
        "| :--- | :--- |",
    ]
    for k in sorted(params.keys()):
        if not k.startswith("_"):
            md_lines.append(f"| `--{k}` | `{params[k]}` |")

    md_lines += [
        "",
        "## 5. Reference Genome & Annotation Database Provenance",
        "",
        "| Database Attribute | Value / Source / Checksum |",
        "| :--- | :--- |",
    ]
    for k, v in db_rows:
        md_lines.append(f"| **{k}** | {v} |")

    md_lines += [
        "",
        "## 6. Software & Environment Versions",
        "",
        "| Tool / Package | Exact Version Captured |",
        "| :--- | :--- |",
    ]
    for k, v in versions.items():
        md_lines.append(f"| `{k}` | `{v}` |")

    (args.outdir / "RNAseq_Analysis_Report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # =================================================================================
    # Write Self-Contained Publication HTML Report (Base64 Embedded Images)
    # =================================================================================
    fig_html_blocks = []
    for title, desc, fpath in figures:
        b64 = encode_img_b64(fpath)
        fig_html_blocks.append(
            f"""
            <div class="fig-card">
              <h3>{html.escape(title)}</h3>
              <p class="fig-desc">{html.escape(desc)}</p>
              <img src="{b64}" alt="{html.escape(title)}" />
              <div class="fig-meta">Source file: <code>{html.escape(fpath.name)}</code> (300 DPI PNG; matching vector <code>.pdf</code> saved alongside)</div>
            </div>
            """
        )

    interp_html = "\n".join(
        f"<li><strong>{html.escape(h)}:</strong> {html.escape(b).replace('**', '')}</li>"
        for h, b in interp_bullets
    )
    param_rows_html = "\n".join(
        f"<tr><td><code>--{html.escape(k)}</code></td><td><code>{html.escape(str(params[k]))}</code></td></tr>"
        for k in sorted(params.keys())
        if not k.startswith("_")
    )
    db_rows_html = "\n".join(
        f"<tr><td><strong>{html.escape(k)}</strong></td><td>{html.escape(v)}</td></tr>"
        for k, v in db_rows
    )
    ver_rows_html = "\n".join(
        f"<tr><td><code>{html.escape(k)}</code></td><td><code>{html.escape(v)}</code></td></tr>"
        for k, v in versions.items()
    )
    de_rows_html = "\n".join(
        f"<tr><td><strong>{html.escape(c['name'])}</strong></td><td>{c['up']:,}</td><td>{c['down']:,}</td>"
        f"<td><code>{html.escape(', '.join(c.get('top_up_genes', [])[:5]))}</code></td>"
        f"<td><code>{html.escape(', '.join(c.get('top_down_genes', [])[:5]))}</code></td></tr>"
        for c in de_summary.get("contrasts", [])
    ) or "<tr><td colspan='5'>No differential expression contrasts run.</td></tr>"

    timing_rows_html = ""
    if timings:
        timing_rows_html = (
            "<h2>Step Execution Timings</h2><table><thead><tr><th>Pipeline Step</th><th>Wall-Clock Time (seconds)</th></tr></thead><tbody>"
            + "\n".join(f"<tr><td>{html.escape(k)}</td><td><strong>{v} s</strong></td></tr>" for k, v in timings.items())
            + "</tbody></table>"
        )

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <title>RNA-seq Analysis & Reproducibility Report</title>
  <style>
    body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; color: #0f172a; background: #f8fafc; margin: 0; padding: 32px; line-height: 1.6; }}
    .container {{ max-width: 1120px; margin: 0 auto; background: #ffffff; padding: 40px 48px; border-radius: 14px; box-shadow: 0 8px 30px rgba(15,23,42,0.08); }}
    h1 {{ color: #0f172a; margin-top: 0; font-size: 28px; border-bottom: 3px solid #0072b2; padding-bottom: 12px; }}
    h2 {{ color: #0072b2; margin-top: 34px; font-size: 20px; border-bottom: 1px solid #e2e8f0; padding-bottom: 6px; }}
    h3 {{ color: #1e293b; margin-top: 10px; font-size: 16px; }}
    .kpi-grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 14px; margin: 20px 0; }}
    .kpi {{ background: #f1f5f9; border-left: 4px solid #0072b2; padding: 14px 16px; border-radius: 8px; }}
    .kpi .label {{ font-size: 12px; color: #475569; text-transform: uppercase; letter-spacing: 0.04em; }}
    .kpi .val {{ font-size: 22px; font-weight: 700; color: #0f172a; margin-top: 4px; }}
    .fig-card {{ background: #ffffff; border: 1px solid #e2e8f0; border-radius: 10px; padding: 20px; margin: 22px 0; }}
    .fig-card img {{ max-width: 100%; height: auto; display: block; margin: 12px auto; border-radius: 6px; }}
    .fig-desc {{ color: #475569; font-size: 14px; margin-bottom: 8px; }}
    .fig-meta {{ font-size: 12px; color: #64748b; text-align: right; }}
    pre {{ background: #0f172a; color: #e2e8f0; padding: 18px; border-radius: 8px; overflow-x: auto; font-size: 12.5px; line-height: 1.5; }}
    table {{ width: 100%; border-collapse: collapse; margin: 14px 0; font-size: 13.5px; }}
    th, td {{ border: 1px solid #e2e8f0; padding: 8px 12px; text-align: left; vertical-align: top; }}
    th {{ background: #f1f5f9; color: #1e293b; font-weight: 600; }}
    code {{ background: #f1f5f9; padding: 2px 5px; border-radius: 4px; font-size: 12.5px; }}
    pre code {{ background: transparent; padding: 0; color: inherit; }}
    .interp-box {{ background: #eff6ff; border: 1px solid #bfdbfe; border-radius: 10px; padding: 18px 24px; }}
    .interp-box li {{ margin-bottom: 10px; }}
  </style>
</head>
<body>
  <div class="container">
    <h1>🧬 End-to-End Bulk RNA-seq Analysis & Reproducibility Report</h1>
    <p style="color:#475569;">Generated on <strong>{html.escape(generated_at)}</strong> &bull; Pipeline: <code>apple-silicon-rnaseq</code> &bull; Aligner: <code>{html.escape(str(params.get('aligner', 'N/A')))}</code> &bull; Analytics Backend: <code>{html.escape(gpu_tel.get('active_backend', 'cpu').upper())}</code></p>

    <div class="kpi-grid">
      <div class="kpi"><div class="label">Samples</div><div class="val">{len(meta_df)}</div></div>
      <div class="kpi"><div class="label">Genes Quantified</div><div class="val">{gpu_tel.get('n_genes_total', 'N/A'):,}</div></div>
      <div class="kpi"><div class="label">PC1 / PC2 Variance</div><div class="val">{gpu_tel.get('pc1_var_pct', 0):.1f}% / {gpu_tel.get('pc2_var_pct', 0):.1f}%</div></div>
      <div class="kpi"><div class="label">Primary Count Source</div><div class="val" style="font-size:16px;">{html.escape(str(count_summary.get('primary_source', 'N/A')))}</div></div>
    </div>

    <h2>1. Plain-English Biological & Statistical Interpretation</h2>
    <div class="interp-box"><ul>{interp_html}</ul></div>

    <h2>2. Differential Expression Summary (PyDESeq2)</h2>
    <table>
      <thead><tr><th>Contrast</th><th>Up-regulated</th><th>Down-regulated</th><th>Top 5 Up Genes</th><th>Top 5 Down Genes</th></tr></thead>
      <tbody>{de_rows_html}</tbody>
    </table>

    {timing_rows_html}

    <h2>3. Publication-Ready Figures (300 DPI)</h2>
    {"".join(fig_html_blocks)}

    <h2>4. Exact Reproducible CLI Command (Every Parameter & Default Included)</h2>
    <p>Copy and run this exact command from the repository root to reproduce this run:</p>
    <pre><code>{html.escape(exact_cli)}</code></pre>

    <h3>Complete Explicit Parameter Audit</h3>
    <table><thead><tr><th>CLI Flag</th><th>Exact Value Used</th></tr></thead><tbody>{param_rows_html}</tbody></table>

    <h2>5. Reference Genome & Annotation Database Provenance</h2>
    <table><thead><tr><th>Database Attribute</th><th>Version / URL / Local Checksum</th></tr></thead><tbody>{db_rows_html}</tbody></table>

    <h2>6. Captured Software & Library Versions</h2>
    <table><thead><tr><th>Software / Package</th><th>Exact Version</th></tr></thead><tbody>{ver_rows_html}</tbody></table>

    <h2>7. Publication-Ready Materials & Methods Draft & Citations</h2>
    <p>Ready-to-paste manuscript Methods text (also saved as <code>Methods_Draft.md</code> and <code>citations.bib</code>):</p>
    <pre style="white-space:pre-wrap;background:#f8fafc;color:#0f172a;border:1px solid #cbd5e1;"><code>{html.escape(methods_md)}</code></pre>
  </div>
</body>
</html>
"""
    (args.outdir / "RNAseq_Analysis_Report.html").write_text(html_doc, encoding="utf-8")
    print(f"[generate_report] Created {args.outdir / 'RNAseq_Analysis_Report.html'} and RNAseq_Analysis_Report.md ({len(figures)} embedded figures).")


if __name__ == "__main__":
    main()
