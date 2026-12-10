# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-12-04
### Added
- [GC-11761](https://jira.oicr.on.ca/browse/GC-11761): classify somatic SNVs and indels from
  FFPE tumours as real or FFPE artifact with FFPErase (papaemmelab/nf-ffperase), with each
  Nextflow process rewritten as a WDL task around the upstream scripts.
- Resources come from the modules `ffperase/1.0.0`, `ffperase-models/20250423`,
  `ffperase-report/1.0.0`, `hg38-ffperase/1.0.0` and `hg38/p12`.
