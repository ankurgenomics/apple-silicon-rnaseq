# Contributing to `apple-silicon-rnaseq`

Contributions, bug reports, and Apple Silicon benchmarks are welcome.

## Reporting Issues
Please open a GitHub Issue including:
1. Mac model, chip (e.g., M3 Max / M4 Pro), macOS version, and Unified Memory tier.
2. Output of `bash bin/mac_gpu_config.sh --info`.
3. The exact command from `results/report/reproducibility_manifest.json` (or `.nextflow.log`).

## Development & Testing
1. Fork the repository and create a feature branch (`git checkout -b feat/your-feature`).
2. Keep all shell/Nextflow/Python scripts in LF line endings (`.gitattributes` enforces this automatically).
3. Run the automated test suite before submitting a Pull Request:
   ```bash
   python -m unittest discover -s tests -v
   ```
4. Ensure all macOS shell scripts pass `bash -n`.
