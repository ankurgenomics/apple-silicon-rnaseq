#!/usr/bin/env python3
"""
Automatically scan a directory of .fastq.gz / .fq.gz files and generate a
validated Nextflow samplesheet CSV (sample,fastq_1,fastq_2,condition,batch).

Supports standard Illumina naming patterns:
  - SAMPLE_S1_L001_R1_001.fastq.gz / SAMPLE_S1_L001_R2_001.fastq.gz
  - SAMPLE_R1.fastq.gz / SAMPLE_R2.fastq.gz
  - SAMPLE_1.fastq.gz / SAMPLE_2.fastq.gz
  - Single-end SAMPLE.fastq.gz

Automatically infers initial `condition` labels from sample prefixes (e.g., CTRL_1 -> CTRL)
which can be reviewed or edited in the GUI or Excel before execution.
"""

import argparse
import re
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd

PAIR_PATTERNS = [
    re.compile(r"^(?P<sample>.+?)(?:_S\d+)?(?:_L\d+)?_R(?P<mate>[12])(?:_001)?\.(?:fastq|fq)\.gz$", re.IGNORECASE),
    re.compile(r"^(?P<sample>.+?)_(?P<mate>[12])\.(?:fastq|fq)\.gz$", re.IGNORECASE),
]


def infer_condition(sample_name: str) -> str:
    """Infer condition label by stripping trailing replicate numbers (e.g. CTRL_1 -> CTRL, Treat-rep2 -> Treat)."""
    cleaned = re.sub(r"[_-]?(?:rep|r)?\d+$", "", sample_name, flags=re.IGNORECASE)
    return cleaned if cleaned else "group1"


def scan_fastq_dir(fastq_dir: Path, recursive: bool = False) -> pd.DataFrame:
    if not fastq_dir.exists() or not fastq_dir.is_dir():
        raise FileNotFoundError(f"FASTQ directory not found: {fastq_dir}")

    glob_fn = fastq_dir.rglob if recursive else fastq_dir.glob
    fq_files = sorted(
        p.resolve()
        for p in list(glob_fn("*.fastq.gz")) + list(glob_fn("*.fq.gz"))
        if p.is_file()
    )
    if not fq_files:
        raise RuntimeError(f"No .fastq.gz or .fq.gz files found in {fastq_dir}")

    paired: Dict[str, Dict[str, Tuple[str, str]]] = {}
    singles: List[Tuple[str, str]] = []

    for fp in fq_files:
        matched = False
        for pat_idx, pat in enumerate(PAIR_PATTERNS):
            m = pat.match(fp.name)
            if m:
                sample = m.group("sample")
                mate = m.group("mate")
                # Store (pat_idx, full_path) so _1/_2 without its partner stays single-end with full name
                paired.setdefault(sample, {})[mate] = (str(pat_idx), fp.as_posix())
                matched = True
                break
        if not matched:
            sample = re.sub(r"\.(?:fastq|fq)\.gz$", "", fp.name, flags=re.IGNORECASE)
            singles.append((sample, fp.as_posix()))

    rows = []
    for sample in sorted(paired.keys()):
        mates = paired[sample]
        if "1" in mates and "2" in mates:
            rows.append(
                {
                    "sample": sample,
                    "fastq_1": mates["1"][1],
                    "fastq_2": mates["2"][1],
                    "condition": infer_condition(sample),
                    "batch": "batch1",
                }
            )
        else:
            only_mate, (pat_idx, fq_path) = next(iter(mates.items()))
            # If matched only the ambiguous `_1`/`_2` pattern with no partner, preserve full filename stem
            final_sample = (
                re.sub(r"\.(?:fastq|fq)\.gz$", "", Path(fq_path).name, flags=re.IGNORECASE)
                if pat_idx == "1"
                else sample
            )
            rows.append(
                {
                    "sample": final_sample,
                    "fastq_1": fq_path,
                    "fastq_2": "",
                    "condition": infer_condition(final_sample),
                    "batch": "batch1",
                }
            )
    for sample, fq1 in sorted(singles):
        rows.append(
            {
                "sample": sample,
                "fastq_1": fq1,
                "fastq_2": "",
                "condition": infer_condition(sample),
                "batch": "batch1",
            }
        )

    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description="Auto-generate Nextflow samplesheet CSV from a FASTQ directory.")
    parser.add_argument("--fastq-dir", required=True, type=Path, help="Folder containing .fastq.gz / .fq.gz files")
    parser.add_argument("--output", required=True, type=Path, help="Output samplesheet CSV path")
    parser.add_argument("--recursive", action="store_true", help="Scan subdirectories recursively")
    args = parser.parse_args()

    df = scan_fastq_dir(args.fastq_dir, recursive=args.recursive)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)
    print(f"[auto_samplesheet] Discovered {len(df)} sample(s) -> {args.output}")
    print(df[["sample", "condition", "batch"]].to_string(index=False))


if __name__ == "__main__":
    main()
