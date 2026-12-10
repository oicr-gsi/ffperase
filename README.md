# ffperase

## Overview

![ffperase workflow flowchart](./docs/ffperase.flow.svg)

Classifies somatic SNVs and indels called on an FFPE tumour as real or FFPE artifact with [FFPErase](https://github.com/papaemmelab/nf-ffperase). For each variant, a pileup of the tumour BAM gives the allele fraction, base and mapping qualities, strand bias, insert size and read position of the supporting reads. Picard CollectSequencingArtifactMetrics, run per chromosome and merged, gives the genome-wide pre-adapter and bait-bias error rates for each base change and trinucleotide context. A random-forest model trained by the FFPErase authors (one for SNVs, one for indels) then scores every variant; ARTIFACT_predicts is True for a predicted artifact and ARTIFACT_raw_predicts is the artifact probability.

The Nextflow pipeline is not used: each of its processes is a WDL task here, running the upstream scripts unchanged. Variants are classified by REF and first ALT allele: SNVs where both are one base, indels where their lengths differ; other records are skipped.

FFPErase is free for academic research and noncommercial use only; see its license.

## Resources

* `ffperase/1.0.0` sets `FFPERASE_ROOT`: the upstream scripts and binaries in `bin/`, Picard 2.25.6 in `share/`, with Python 3.9 and scikit-learn 0.24.1, which the models need.
* `ffperase-models/20250423` sets `FFPERASE_MODELS_ROOT`: `model.snvs.joblib` and `model.indels.joblib`.
* `ffperase-report/1.0.0`: pyCirclize in a Python environment of its own, which cannot be loaded together with `ffperase`; the plot template comes from `ffperase`.
* `hg38-ffperase/1.0.0` sets `HG38_FFPERASE_ROOT`: `hg38.primary.bed` (chr1-22, X, Y) and the UCSC `cytoBand.txt`.
* `hg38/p12` sets `HG38_ROOT`: the reference FASTA with its `.fai` and `.dict`.

## Dependencies

* [ffperase 1.0.0](https://github.com/papaemmelab/nf-ffperase)
* [ffperase-models 20250423](https://huggingface.co/papaemmelab/ffperase)
* [ffperase-report 1.0.0](https://github.com/moshi4/pyCirclize)
* [samtools 1.16.1](https://github.com/samtools/samtools)


## Usage

### Cromwell
```
java -jar cromwell.jar run ffperase.wdl --inputs inputs.json
```

### Inputs

#### Required workflow parameters:
Parameter|Value|Description
---|---|---
`bam`|File|Tumour BAM the variants were called from
`bamIndex`|File|Index of the tumour BAM
`vcf`|File|Somatic variant calls for the tumour, plain or gzipped VCF (e.g. Mutect2 filtered calls)
`coverage`|Int|Median coverage of the tumour BAM, used to normalise read depth
`medianInsert`|Int|Median insert size of the tumour BAM, used to normalise insert sizes
`outputFileNamePrefix`|String|Prefix for output file names


#### Optional workflow parameters:
Parameter|Value|Default|Description
---|---|---|---
`mutationTypes`|String|"both"|Variants to classify: snvs, indels or both. Each type has its own model
`passOnly`|Boolean|true|Classify only variants whose FILTER is PASS or '.'
`doPlots`|Boolean|true|Draw the classification summary and circos plots
`chromosomes`|Array[String]|[]|Restrict the artifact metrics and the variants to these chromosomes, for a test on part of the genome. Empty means chr1-22, X and Y
`reference`|String|"hg38"|Reference genome build; only hg38 is configured


#### Optional task parameters:
Parameter|Value|Default|Description
---|---|---|---
`prepareInputs.chunkSize`|Int|5000|Variants per pileup job
`prepareInputs.modules`|String|"ffperase/1.0.0"|Environment modules to load besides genomeModule
`prepareInputs.jobMemory`|Int|4|Memory allocated for this job (GB)
`prepareInputs.cores`|Int|1|Number of cores allocated for this job
`prepareInputs.timeout`|Int|2|Hours before the job is killed
`collectArtifactMetrics.minMapq`|Int|0|Minimum mapping quality of reads counted
`collectArtifactMetrics.minBaseq`|Int|0|Minimum base quality of bases counted
`collectArtifactMetrics.modules`|String|"samtools/1.16.1 ffperase/1.0.0"|Environment modules to load besides genomeModule
`collectArtifactMetrics.jobMemory`|Int|8|Memory allocated for this job (GB); Java gets 2 GB less
`collectArtifactMetrics.cores`|Int|1|Number of cores allocated for this job
`collectArtifactMetrics.timeout`|Int|12|Hours before the job is killed
`mergeArtifactMetrics.modules`|String|"ffperase/1.0.0"|Environment modules to load
`mergeArtifactMetrics.jobMemory`|Int|4|Memory allocated for this job (GB)
`mergeArtifactMetrics.cores`|Int|1|Number of cores allocated for this job
`mergeArtifactMetrics.timeout`|Int|2|Hours before the job is killed
`pileupSnvs.minMapq`|Int|0|Minimum mapping quality of reads in the pileup
`pileupSnvs.minBaseq`|Int|0|Minimum base quality of bases in the pileup
`pileupSnvs.minDepth`|Int|0|Minimum depth to assess a variant
`pileupSnvs.modules`|String|"ffperase/1.0.0"|Environment modules to load besides genomeModule
`pileupSnvs.jobMemory`|Int|8|Memory allocated for this job (GB)
`pileupSnvs.cores`|Int|1|Number of cores allocated for this job
`pileupSnvs.timeout`|Int|12|Hours before the job is killed
`annotateSnvs.modules`|String|"ffperase/1.0.0"|Environment modules to load besides genomeModule
`annotateSnvs.jobMemory`|Int|16|Memory allocated for this job (GB)
`annotateSnvs.cores`|Int|1|Number of cores allocated for this job
`annotateSnvs.timeout`|Int|4|Hours before the job is killed
`classifySnvs.modules`|String|"ffperase/1.0.0 ffperase-models/20250423"|Environment modules to load
`classifySnvs.jobMemory`|Int|16|Memory allocated for this job (GB)
`classifySnvs.cores`|Int|1|Number of cores allocated for this job
`classifySnvs.timeout`|Int|4|Hours before the job is killed
`plotSnvs.modules`|String|"ffperase-report/1.0.0"|Environment modules to load besides genomeModule
`plotSnvs.jobMemory`|Int|8|Memory allocated for this job (GB)
`plotSnvs.cores`|Int|1|Number of cores allocated for this job
`plotSnvs.timeout`|Int|2|Hours before the job is killed
`pileupIndels.minMapq`|Int|0|Minimum mapping quality of reads in the pileup
`pileupIndels.minBaseq`|Int|0|Minimum base quality of bases in the pileup
`pileupIndels.minDepth`|Int|0|Minimum depth to assess a variant
`pileupIndels.modules`|String|"ffperase/1.0.0"|Environment modules to load besides genomeModule
`pileupIndels.jobMemory`|Int|8|Memory allocated for this job (GB)
`pileupIndels.cores`|Int|1|Number of cores allocated for this job
`pileupIndels.timeout`|Int|12|Hours before the job is killed
`annotateIndels.modules`|String|"ffperase/1.0.0"|Environment modules to load besides genomeModule
`annotateIndels.jobMemory`|Int|16|Memory allocated for this job (GB)
`annotateIndels.cores`|Int|1|Number of cores allocated for this job
`annotateIndels.timeout`|Int|4|Hours before the job is killed
`classifyIndels.modules`|String|"ffperase/1.0.0 ffperase-models/20250423"|Environment modules to load
`classifyIndels.jobMemory`|Int|16|Memory allocated for this job (GB)
`classifyIndels.cores`|Int|1|Number of cores allocated for this job
`classifyIndels.timeout`|Int|4|Hours before the job is killed
`plotIndels.modules`|String|"ffperase-report/1.0.0"|Environment modules to load besides genomeModule
`plotIndels.jobMemory`|Int|8|Memory allocated for this job (GB)
`plotIndels.cores`|Int|1|Number of cores allocated for this job
`plotIndels.timeout`|Int|2|Hours before the job is killed


### Outputs

Output | Type | Description | Labels
---|---|---|---
`preAdapterMetrics`|File|Pre-adapter error rates by base change and trinucleotide context, summed over all chromosomes|vidarr_label: preAdapterMetrics
`baitBiasMetrics`|File|Bait-bias error rates by base change and trinucleotide context, summed over all chromosomes|vidarr_label: baitBiasMetrics
`snvClassified`|File?|SNVs with their features and the artifact call (ARTIFACT_predicts) and probability (ARTIFACT_raw_predicts)|vidarr_label: snvClassified
`indelClassified`|File?|Indels with their features and the artifact call (ARTIFACT_predicts) and probability (ARTIFACT_raw_predicts)|vidarr_label: indelClassified
`snvDistributionPlot`|File?|Counts and artifact-probability distribution of the SNVs, overall and by chromosome|vidarr_label: snvDistributionPlot
`snvCircosPlot`|File?|Circos plot of SNV allele fractions, real and artifact|vidarr_label: snvCircosPlot
`indelDistributionPlot`|File?|Counts and artifact-probability distribution of the indels, overall and by chromosome|vidarr_label: indelDistributionPlot
`indelCircosPlot`|File?|Circos plot of indel allele fractions, real and artifact|vidarr_label: indelCircosPlot


## Commands
This section lists command(s) run by ffperase workflow

* Running ffperase

```
    set -euo pipefail

    case "~{mutationTypes}" in
      snvs|indels|both) ;;
      *) echo "mutationTypes must be snvs, indels or both, not: ~{mutationTypes}" >&2; exit 1 ;;
    esac

    # Requested chromosomes, kept in the bed's order; an unknown name is an error
    cut -f1 "~{chromBed}" > all_chromosomes.txt
    printf '%s\n' ~{sep=" " chromosomes} | sed '/^$/d' > requested.txt
    if [ -s requested.txt ]; then
      unknown=$(grep -vxF -f all_chromosomes.txt requested.txt || true)
      if [ -n "${unknown}" ]; then
        echo "Not in ~{chromBed}: ${unknown}" >&2
        exit 1
      fi
      grep -xF -f requested.txt all_chromosomes.txt > chromosomes.txt
    else
      cp all_chromosomes.txt chromosomes.txt
    fi

    # Classify by REF and the first ALT, the allele the pileup looks at
    python3 - "~{vcf}" "~{mutationTypes}" "~{chunkSize}" "~{passOnly}" requested.txt <<'PYEOF'
    import gzip
    import sys

    vcf_path, types, chunk_size, pass_only = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4] == "true"
    with open(sys.argv[5]) as requested:
        keep_chromosomes = {line.strip() for line in requested if line.strip()}
    wanted = {"snvs", "indels"} if types == "both" else {types}
    opener = gzip.open if vcf_path.endswith(".gz") else open
    header = []
    kept = {"snvs": [], "indels": []}
    skipped = {"filtered": 0, "other": 0, "chromosome": 0}
    with opener(vcf_path, "rt") as vcf:
        for line in vcf:
            if line.startswith("#"):
                header.append(line)
                continue
            fields = line.split("\t", 8)
            ref, alt, filt = fields[3], fields[4].split(",")[0], fields[6]
            if keep_chromosomes and fields[0] not in keep_chromosomes:
                skipped["chromosome"] += 1
            elif pass_only and filt not in ("PASS", "."):
                skipped["filtered"] += 1
            elif alt.startswith("<") or alt in ("*", "."):
                skipped["other"] += 1
            elif len(ref) == 1 and len(alt) == 1:
                kept["snvs"].append(line)
            elif len(ref) != len(alt):
                kept["indels"].append(line)
            else:
                skipped["other"] += 1

    for kind, records in kept.items():
        if kind not in wanted:
            records = []
        for start in range(0, len(records), chunk_size):
            with open(f"{kind}_{start // chunk_size:05d}.vcf", "w") as chunk:
                chunk.write("".join(header))
                chunk.write("".join(records[start:start + chunk_size]))
        with open(f"{kind}.count", "w") as count:
            count.write(f"{len(records)}\n")
        print(f"{kind}: {len(records)}", file=sys.stderr)
    print(f"skipped by chromosome: {skipped['chromosome']}, by FILTER: {skipped['filtered']}, other records: {skipped['other']}", file=sys.stderr)
    PYEOF
```
```
    set -euo pipefail

    # Index beside the BAM, whatever the inputs were localized as
    ln -s "~{bam}" input.bam
    ln -s "~{bamIndex}" input.bam.bai

    # CollectSequencingArtifactMetrics reads its input once, so a stream works
    samtools view -h input.bam "~{chromosome}" \
      | java -Xmx~{javaMemory}G -jar "$FFPERASE_ROOT/share/picard.jar" CollectSequencingArtifactMetrics \
          I=/dev/stdin \
          O="artifacts_~{chromosome}" \
          R="~{refFasta}" \
          MINIMUM_MAPPING_QUALITY=~{minMapq} \
          MINIMUM_QUALITY_SCORE=~{minBaseq} \
          VALIDATION_STRINGENCY=LENIENT
```
```
    set -euo pipefail

    # collect_picard.py sums tmpPicard/ and then deletes it, so give it copies
    mkdir tmpPicard
    xargs -a "~{write_lines(preAdapterParts)}" -d '\n' cp -t tmpPicard
    xargs -a "~{write_lines(baitBiasParts)}" -d '\n' cp -t tmpPicard
    collect_picard.py --dir .

    mv pre_adapter_metrics.tsv "~{outputFileNamePrefix}_pre_adapter_metrics.tsv"
    mv bait_bias_metrics.tsv "~{outputFileNamePrefix}_bait_bias_metrics.tsv"
```
```
    set -euo pipefail

    ln -s "~{bam}" input.bam
    ln -s "~{bamIndex}" input.bam.bai

    annotate_w_pileup input.bam "~{refFasta}" "~{variants}" "pileup_~{chunkName}.txt" \
      --mapq ~{minMapq} \
      --baseq ~{minBaseq} \
      --depth ~{minDepth} \
      --snvs ~{snvMode}
```
```
    set -euo pipefail

    # Depth and insert size are normalised with a logarithm in this base
    if [ ~{coverage} -le 1 ] || [ ~{medianInsert} -le 1 ]; then
      echo "coverage and medianInsert must be greater than 1" >&2
      exit 1
    fi

    # Concatenate the chunks in chunk order, keeping one header
    awk -F/ '{ print $NF "\t" $0 }' "~{write_lines(pileups)}" | sort | cut -f2 > pileups.txt
    head -n 1 "$(head -n 1 pileups.txt)" > pileup.txt
    while read -r table; do
      tail -n +2 "${table}" >> pileup.txt
    done < pileups.txt

    annotate_variants.py \
      --pileup pileup.txt \
      --picard_preadapter "~{preAdapterMetrics}" \
      --picard_baitbias "~{baitBiasMetrics}" \
      --reference "~{refFasta}" \
      --coverage ~{coverage} \
      --median_insert ~{medianInsert} \
      --mutation_type ~{mutationType} \
      --outdir "${PWD}"

    mv features.tsv "~{outputFileNamePrefix}_~{mutationType}_features.tsv"
```
```
    set -euo pipefail

    classify_w_random_forest.py \
      --features "~{features}" \
      --model "${FFPERASE_MODELS_ROOT}/model.~{mutationType}.joblib" \
      --model-name ARTIFACT \
      --mutation-type ~{mutationType} \
      --outdir "${PWD}"

    mv "classify/classified_df_~{mutationType}.tsv" "~{outputFileNamePrefix}_~{mutationType}_classified.tsv"

    # plotReport cannot load this module alongside ffperase-report, so pass the template on
    cp "${FFPERASE_ROOT}/share/plot_report.py" plot_report_template.py
```
```
    set -euo pipefail

    # The template indexes its summaries by both classes, so it needs at least one of each
    classes=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "ARTIFACT_predicts") col = i; next } { print $col }' \
      "~{classified}" | sort -u | wc -l)
    if [ "${classes}" -lt 2 ]; then
      echo "Fewer than two classes among the ~{mutationType}; no plots drawn" >&2
      exit 0
    fi

    # The template names chromosomes without the chr prefix
    awk -F'\t' -v OFS='\t' 'NR == 1 { print; next } { sub(/^chr/, "", $1); print }' "~{classified}" > calls.tsv

    sed -e 's#${classifiedTsv}#calls.tsv#' \
        -e 's#${mutationType}#~{mutationType}#' \
        -e "s#\${chromBed}#~{chromBed}#" \
        -e "s#\${cytoBand}#~{cytoBand}#" \
        "~{plotTemplate}" > plot_report.py
    MPLBACKEND=Agg python3 plot_report.py

    mv distributions.png "~{outputFileNamePrefix}_~{mutationType}_distributions.png"
    mv circos.png "~{outputFileNamePrefix}_~{mutationType}_circos.png"
```

## Support

For support, please file an issue on the [Github project](https://github.com/oicr-gsi) or send an email to gsi@oicr.on.ca .

_Generated with generate-markdown-readme (https://github.com/oicr-gsi/gsi-wdl-tools/)_
