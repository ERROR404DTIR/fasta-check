# fasta-check

<p align="center"><img src="assets/banner.svg" alt="fasta-check animated banner" width="100%"></p>

[![Python](https://img.shields.io/badge/Python-3.9%2B-3776AB?logo=python&logoColor=white)](https://python.org)
[![Dependencies](https://img.shields.io/badge/dependencies-none-success)](#)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A compact offline validator for nucleic-acid FASTA files. It checks record boundaries and identifiers, then summarizes sequence lengths, GC percentage and ambiguous bases.

## Features
- Supports DNA, RNA or mixed IUPAC nucleotide alphabets.
- Detects sequence text before the first header, empty records and duplicate IDs.
- Reports invalid symbols, per-record lengths and GC percentage.
- Exports machine-readable JSON for reproducible pipelines.

## Run
Requires Python 3.9+. No dependencies.

```bash
python3 main.py sample.fasta
python3 main.py sample.fasta --alphabet mixed --json
python3 main.py --self-test
```

## Scope
This is a format and alphabet preflight for nucleotide FASTA, not a biological interpretation tool. It does not align sequences or infer function.

More tools and notes: [error404dt.ir](https://error404dt.ir).
