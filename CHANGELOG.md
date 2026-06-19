# Changelog

All notable changes to `fusilli-multiqc` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.1.0] - 2026-06-19

### Added
- **Preprocessing — Filtering Removal**: new section and general-stats columns
  showing the fraction of reads removed by the contaminant, adapter-trim, and
  quality filters (`contam_metrics.csv`, `trim_metrics.csv`, `quality_metrics.csv`).
  These inputs were previously parsed but never visualized.
- **Detection — Unmerged Read QC**: new section visualizing detection counts
  recovered from pre-merge (unmerged R1/R2) reads, sourced from a new
  `unmerged_qc_metrics.csv` input with per-read-direction sample names
  (e.g. `Baf3_R1.R1`).
- Example data files for the new inputs under `examples/`.
- `[project.urls]` metadata (homepage, repository, issues, changelog).

### Changed
- Unmerged search patterns (`unmerged_qc_metrics`, `unmerged_counts`) are now
  owned by the detection module rather than the partners module.
- Project version is now single-sourced from `fusilli_multiqc.__version__` via
  setuptools dynamic metadata, so it no longer needs to be kept in sync in two
  places.
- README now states the real minimum MultiQC requirement (`>= 1.25`) and lists
  the new input files and sections.

### Fixed
- All-zero filter-removal and unmerged-QC runs now render an explanatory note
  instead of disappearing. MultiQC silently drops bar charts whose values are
  all zero, which previously meant a clean run produced no section at all.

## [1.0.0]

- Initial release: detection, diversity, preprocessing, and partner modules.
