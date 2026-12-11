# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-12-04
### Added
- [GC-11761](https://jira.oicr.on.ca/browse/GC-11761): classify somatic SNVs and indels from
  FFPE tumours as real or FFPE artifact with FFPErase (papaemmelab/nf-ffperase), with each
  Nextflow process rewritten as a WDL task around the upstream scripts.
- BAM or CRAM input, checked against the chosen reference (`hg38`, or `grch38-wisp` for the
  wisp module's genome) before any work.
- Median depth and insert size measured from the alignments unless given.
- `annotatedVcf`: the classified VCF with FFPE_PROB and FFPE_ARTIFACT in INFO and
  FFPE_ARTIFACT added to FILTER for predicted artifacts.
- `wispPrimaryTarball` input: classifies the PURPLE somatic variants of a wisp primary-stage
  tarball and writes a copy whose somatic VCFs carry the FFPE_ARTIFACT filter.
- `outputDirectory` input, for engines without `final_workflow_outputs_dir`.
- Variants far deeper than the rest of their pileup chunk (`maxDepthRatio`, default 20x the
  chunk's median) are skipped and left unscored; collapsed repeats otherwise stall the pileup.
- Resources come from the modules `ffperase/1.0.0`, `ffperase-models/20250423`,
  `ffperase-report/1.0.0`, `hg38-ffperase/1.0.0`, `hg38/p12`, `wisp/3.0.0`, `bcftools/1.9`
  and `tabix/1.9`.
