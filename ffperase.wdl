version 1.0

# Classifies somatic SNVs and indels from an FFPE tumour as real or FFPE artifact with
# FFPErase (papaemmelab/nf-ffperase), rewritten as WDL tasks around the upstream scripts.
# Paths are rooted at environment variables set by the modules each task loads:
# HG38_ROOT (hg38) for the reference, HG38_FFPERASE_ROOT (hg38-ffperase) for the
# chromosome bed and cytobands, FFPERASE_ROOT (ffperase) for the scripts and picard.jar,
# FFPERASE_MODELS_ROOT (ffperase-models) for the trained models.

struct GenomeResources {
  String genomeModule
  String refFasta
  String chromBed
  String cytoBand
}

workflow ffperase {
  input {
    File bam
    File bamIndex
    File vcf
    String outputFileNamePrefix
    Int? coverage
    Int? medianInsert
    String mutationTypes = "both"
    Boolean passOnly = true
    Boolean doPlots = true
    Array[String] chromosomes = []
    String reference = "hg38"
  }

  parameter_meta {
    bam: "Tumour BAM the variants were called from"
    bamIndex: "Index of the tumour BAM"
    vcf: "Somatic variant calls for the tumour, plain or gzipped VCF (e.g. Mutect2 filtered calls)"
    coverage: "Median depth of the tumour BAM, used to normalise read depth. Default: measured from the BAM over the chromosomes analysed"
    medianInsert: "Median insert size of the tumour BAM, used to normalise insert sizes. Default: measured from the BAM over the chromosomes analysed"
    outputFileNamePrefix: "Prefix for output file names"
    mutationTypes: "Variants to classify: snvs, indels or both. Each type has its own model"
    passOnly: "Classify only variants whose FILTER is PASS or '.'"
    doPlots: "Draw the classification summary and circos plots"
    chromosomes: "Restrict the artifact metrics and the variants to these chromosomes, for a test on part of the genome. Empty means chr1-22, X and Y"
    reference: "Reference genome build; only hg38 is configured"
  }

  Map[String, GenomeResources] genomeResources = {
    "hg38": {
      "genomeModule": "hg38/p12 hg38-ffperase/1.0.0",
      "refFasta": "$HG38_ROOT/hg38_random.fa",
      "chromBed": "$HG38_FFPERASE_ROOT/hg38.primary.bed",
      "cytoBand": "$HG38_FFPERASE_ROOT/cytoBand.txt"
    }
  }
  GenomeResources genome = genomeResources[reference]

  Boolean runSnvs = mutationTypes == "snvs" || mutationTypes == "both"
  Boolean runIndels = mutationTypes == "indels" || mutationTypes == "both"

  call prepareInputs {
    input:
      vcf = vcf,
      mutationTypes = mutationTypes,
      passOnly = passOnly,
      chromosomes = chromosomes,
      chromBed = genome.chromBed,
      refFasta = genome.refFasta,
      genomeModule = genome.genomeModule
  }

  scatter (chromosome in prepareInputs.metricChromosomes) {
    call collectArtifactMetrics {
      input:
        bam = bam,
        bamIndex = bamIndex,
        chromosome = chromosome,
        refFasta = genome.refFasta,
        genomeModule = genome.genomeModule
    }
  }

  call mergeArtifactMetrics {
    input:
      preAdapterParts = collectArtifactMetrics.preAdapter,
      baitBiasParts = collectArtifactMetrics.baitBias,
      depthParts = collectArtifactMetrics.depthHistogram,
      insertParts = collectArtifactMetrics.insertHistogram,
      outputFileNamePrefix = outputFileNamePrefix
  }

  Int coverageUsed = select_first([coverage, mergeArtifactMetrics.medianDepth])
  Int medianInsertUsed = select_first([medianInsert, mergeArtifactMetrics.medianInsertSize])

  if (runSnvs && prepareInputs.snvCount > 0) {
    scatter (chunk in prepareInputs.snvChunks) {
      call pileup as pileupSnvs {
        input:
          bam = bam,
          bamIndex = bamIndex,
          variants = chunk,
          mutationType = "snvs",
          reference = prepareInputs.referenceUpper,
          referenceIndex = prepareInputs.referenceUpperIndex
      }
    }

    call annotateVariants as annotateSnvs {
      input:
        pileups = pileupSnvs.pileupTable,
        preAdapterMetrics = mergeArtifactMetrics.preAdapterMetrics,
        baitBiasMetrics = mergeArtifactMetrics.baitBiasMetrics,
        coverage = coverageUsed,
        medianInsert = medianInsertUsed,
        mutationType = "snvs",
        outputFileNamePrefix = outputFileNamePrefix,
        reference = prepareInputs.referenceUpper,
        referenceIndex = prepareInputs.referenceUpperIndex
    }

    call classifyVariants as classifySnvs {
      input:
        features = annotateSnvs.features,
        mutationType = "snvs",
        outputFileNamePrefix = outputFileNamePrefix
    }

    if (doPlots) {
      call plotReport as plotSnvs {
        input:
          classified = classifySnvs.classified,
          plotTemplate = classifySnvs.plotTemplate,
          mutationType = "snvs",
          outputFileNamePrefix = outputFileNamePrefix,
          chromBed = genome.chromBed,
          cytoBand = genome.cytoBand,
          genomeModule = genome.genomeModule
      }
    }
  }

  if (runIndels && prepareInputs.indelCount > 0) {
    scatter (chunk in prepareInputs.indelChunks) {
      call pileup as pileupIndels {
        input:
          bam = bam,
          bamIndex = bamIndex,
          variants = chunk,
          mutationType = "indels",
          reference = prepareInputs.referenceUpper,
          referenceIndex = prepareInputs.referenceUpperIndex
      }
    }

    call annotateVariants as annotateIndels {
      input:
        pileups = pileupIndels.pileupTable,
        preAdapterMetrics = mergeArtifactMetrics.preAdapterMetrics,
        baitBiasMetrics = mergeArtifactMetrics.baitBiasMetrics,
        coverage = coverageUsed,
        medianInsert = medianInsertUsed,
        mutationType = "indels",
        outputFileNamePrefix = outputFileNamePrefix,
        reference = prepareInputs.referenceUpper,
        referenceIndex = prepareInputs.referenceUpperIndex
    }

    call classifyVariants as classifyIndels {
      input:
        features = annotateIndels.features,
        mutationType = "indels",
        outputFileNamePrefix = outputFileNamePrefix
    }

    if (doPlots) {
      call plotReport as plotIndels {
        input:
          classified = classifyIndels.classified,
          plotTemplate = classifyIndels.plotTemplate,
          mutationType = "indels",
          outputFileNamePrefix = outputFileNamePrefix,
          chromBed = genome.chromBed,
          cytoBand = genome.cytoBand,
          genomeModule = genome.genomeModule
      }
    }
  }

  output {
    File preAdapterMetrics = mergeArtifactMetrics.preAdapterMetrics
    File baitBiasMetrics = mergeArtifactMetrics.baitBiasMetrics
    File bamStats = mergeArtifactMetrics.bamStats
    File? snvClassified = classifySnvs.classified
    File? indelClassified = classifyIndels.classified
    File? snvDistributionPlot = plotSnvs.distributionPlot
    File? snvCircosPlot = plotSnvs.circosPlot
    File? indelDistributionPlot = plotIndels.distributionPlot
    File? indelCircosPlot = plotIndels.circosPlot
  }

  meta {
    author: "Gavin Peng"
    email: "gpeng@oicr.on.ca"
    description: "Classifies somatic SNVs and indels called on an FFPE tumour as real or FFPE artifact with [FFPErase](https://github.com/papaemmelab/nf-ffperase). For each variant, a pileup of the tumour BAM gives the allele fraction, base and mapping qualities, strand bias, insert size and read position of the supporting reads. Picard CollectSequencingArtifactMetrics, run per chromosome and merged, gives the genome-wide pre-adapter and bait-bias error rates for each base change and trinucleotide context. Median depth and insert size, which normalise the per-variant values, are measured from the same per-chromosome read stream unless given as inputs. A random-forest model trained by the FFPErase authors (one for SNVs, one for indels) then scores every variant; ARTIFACT_predicts is True for a predicted artifact and ARTIFACT_raw_predicts is the artifact probability.\n\nThe Nextflow pipeline is not used: each of its processes is a WDL task here, running the upstream scripts unchanged. The reference is soft-masked, so the pileup and the features read an upper-case copy of the contigs carrying variants. Variants are classified by REF and first ALT allele: SNVs where both are one base, indels where their lengths differ; other records are skipped.\n\nFFPErase is free for academic research and noncommercial use only; see its license.\n\n## Resources\n\n* `ffperase/1.0.0` sets `FFPERASE_ROOT`: the upstream scripts and binaries in `bin/`, Picard 2.25.6 in `share/`, with Python 3.9 and scikit-learn 0.24.1, which the models need.\n* `ffperase-models/20250423` sets `FFPERASE_MODELS_ROOT`: `model.snvs.joblib` and `model.indels.joblib`.\n* `ffperase-report/1.0.0`: pyCirclize in a Python environment of its own, which cannot be loaded together with `ffperase`; the plot template comes from `ffperase`.\n* `hg38-ffperase/1.0.0` sets `HG38_FFPERASE_ROOT`: `hg38.primary.bed` (chr1-22, X, Y) and the UCSC `cytoBand.txt`.\n* `hg38/p12` sets `HG38_ROOT`: the reference FASTA with its `.fai` and `.dict`."
    dependencies: [
      {
        name: "ffperase/1.0.0",
        url: "https://github.com/papaemmelab/nf-ffperase"
      },
      {
        name: "ffperase-models/20250423",
        url: "https://huggingface.co/papaemmelab/ffperase"
      },
      {
        name: "ffperase-report/1.0.0",
        url: "https://github.com/moshi4/pyCirclize"
      },
      {
        name: "samtools/1.16.1",
        url: "https://github.com/samtools/samtools"
      }
    ]
    output_meta: {
      preAdapterMetrics: {
        description: "Pre-adapter error rates by base change and trinucleotide context, summed over all chromosomes",
        vidarr_label: "preAdapterMetrics"
      },
      baitBiasMetrics: {
        description: "Bait-bias error rates by base change and trinucleotide context, summed over all chromosomes",
        vidarr_label: "baitBiasMetrics"
      },
      bamStats: {
        description: "Median depth and median insert size measured from the BAM over the chromosomes analysed; used unless coverage or medianInsert is given",
        vidarr_label: "bamStats"
      },
      snvClassified: {
        description: "SNVs with their features and the artifact call (ARTIFACT_predicts) and probability (ARTIFACT_raw_predicts)",
        vidarr_label: "snvClassified"
      },
      indelClassified: {
        description: "Indels with their features and the artifact call (ARTIFACT_predicts) and probability (ARTIFACT_raw_predicts)",
        vidarr_label: "indelClassified"
      },
      snvDistributionPlot: {
        description: "Counts and artifact-probability distribution of the SNVs, overall and by chromosome",
        vidarr_label: "snvDistributionPlot"
      },
      snvCircosPlot: {
        description: "Circos plot of SNV allele fractions, real and artifact",
        vidarr_label: "snvCircosPlot"
      },
      indelDistributionPlot: {
        description: "Counts and artifact-probability distribution of the indels, overall and by chromosome",
        vidarr_label: "indelDistributionPlot"
      },
      indelCircosPlot: {
        description: "Circos plot of indel allele fractions, real and artifact",
        vidarr_label: "indelCircosPlot"
      }
    }
  }
}

task prepareInputs {
  input {
    File vcf
    String mutationTypes
    Boolean passOnly
    Array[String] chromosomes
    Int chunkSize = 5000
    String chromBed
    String refFasta
    String genomeModule
    String modules = "samtools/1.16.1 ffperase/1.0.0"
    Int jobMemory = 4
    Int cores = 1
    Int timeout = 4
  }

  parameter_meta {
    vcf: "Somatic variant calls, plain or gzipped VCF"
    mutationTypes: "Variants to keep: snvs, indels or both"
    passOnly: "Keep only variants whose FILTER is PASS or '.'"
    chromosomes: "Chromosomes to keep; empty for all those in chromBed"
    chunkSize: "Variants per pileup job"
    chromBed: "Chromosomes to collect artifact metrics on, one per line"
    refFasta: "Reference FASTA, with its .fai; an upper-case copy of the contigs carrying variants is made from it"
    genomeModule: "Modules providing the reference genome and its resource files"
    modules: "Environment modules to load besides genomeModule"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  command <<<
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
    python3 - "~{vcf}" "~{mutationTypes}" "~{chunkSize}" "~{passOnly}" requested.txt "~{refFasta}.fai" <<'PYEOF'
    import gzip
    import sys

    vcf_path, types, chunk_size, pass_only = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4] == "true"
    with open(sys.argv[5]) as requested:
        keep_chromosomes = {line.strip() for line in requested if line.strip()}
    with open(sys.argv[6]) as fai:
        reference_contigs = [line.split("\t", 1)[0] for line in fai]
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

    # Contigs carrying the variants kept, in reference order
    used = {line.split("\t", 1)[0] for kind, records in kept.items() if kind in wanted for line in records}
    unknown = used.difference(reference_contigs)
    if unknown:
        sys.exit(f"variants on contigs not in the reference: {' '.join(sorted(unknown))}")
    with open("variant_contigs.txt", "w") as contigs:
        contigs.writelines(f"{name}\n" for name in reference_contigs if name in used)
    print(f"skipped by chromosome: {skipped['chromosome']}, by FILTER: {skipped['filtered']}, other records: {skipped['other']}", file=sys.stderr)
    PYEOF

    # The reference may be soft-masked, but the feature scripts compare its bases with
    # upper-case alleles and Picard's upper-case contexts, so they get an upper-case copy
    if [ -s variant_contigs.txt ]; then
      xargs -a variant_contigs.txt -d '\n' samtools faidx "~{refFasta}" \
        | awk '/^>/ { print; next } { print toupper($0) }' > reference_upper.fa
      samtools faidx reference_upper.fa
    else
      touch reference_upper.fa reference_upper.fa.fai
    fi
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules} ~{genomeModule}"
  }

  output {
    Array[String] metricChromosomes = read_lines("chromosomes.txt")
    Array[File] snvChunks = glob("snvs_*.vcf")
    Array[File] indelChunks = glob("indels_*.vcf")
    Int snvCount = read_int("snvs.count")
    Int indelCount = read_int("indels.count")
    File referenceUpper = "reference_upper.fa"
    File referenceUpperIndex = "reference_upper.fa.fai"
  }
}

task collectArtifactMetrics {
  input {
    File bam
    File bamIndex
    String chromosome
    String refFasta
    String genomeModule
    Int minMapq = 0
    Int minBaseq = 0
    String modules = "samtools/1.16.1 ffperase/1.0.0"
    Int jobMemory = 8
    Int cores = 3
    Int timeout = 12
  }

  parameter_meta {
    bam: "Tumour BAM"
    bamIndex: "Index of the tumour BAM"
    chromosome: "Chromosome to collect metrics on"
    refFasta: "Reference FASTA the BAM was aligned to, with its .fai and .dict"
    genomeModule: "Modules providing the reference genome and its resource files"
    minMapq: "Minimum mapping quality of reads counted"
    minBaseq: "Minimum base quality of bases counted"
    modules: "Environment modules to load besides genomeModule"
    jobMemory: "Memory allocated for this job (GB); Java gets 2 GB less"
    cores: "Number of cores allocated for this job; the read stream feeds Picard, samtools depth and samtools stats at once"
    timeout: "Hours before the job is killed"
  }

  Int javaMemory = jobMemory - 2

  command <<<
    set -euo pipefail

    # Index beside the BAM, whatever the inputs were localized as
    ln -s "~{bam}" input.bam
    ln -s "~{bamIndex}" input.bam.bai

    # One read of the chromosome feeds three consumers. samtools depth skips unmapped,
    # secondary, QC-fail and duplicate reads, as the variant pileup does, so the median
    # depth normalises the variant depths on the same terms.
    mkfifo to_depth to_stats
    samtools depth - < to_depth \
      | awk -v OFS='\t' '{ count[$3]++ } END { for (d in count) print d, count[d] }' \
      > "depth_~{chromosome}.hist" &
    depth_job=$!
    samtools stats - < to_stats | awk -v OFS='\t' '$1 == "IS" { print $2, $3 }' > "insert_~{chromosome}.hist" &
    stats_job=$!

    # CollectSequencingArtifactMetrics reads its input once, so a stream works
    samtools view -h input.bam "~{chromosome}" \
      | tee to_depth to_stats \
      | java -Xmx~{javaMemory}G -jar "$FFPERASE_ROOT/share/picard.jar" CollectSequencingArtifactMetrics \
          I=/dev/stdin \
          O="artifacts_~{chromosome}" \
          R="~{refFasta}" \
          MINIMUM_MAPPING_QUALITY=~{minMapq} \
          MINIMUM_QUALITY_SCORE=~{minBaseq} \
          VALIDATION_STRINGENCY=LENIENT
    wait "${depth_job}"
    wait "${stats_job}"
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules} ~{genomeModule}"
  }

  output {
    File preAdapter = "artifacts_~{chromosome}.pre_adapter_detail_metrics"
    File baitBias = "artifacts_~{chromosome}.bait_bias_detail_metrics"
    File depthHistogram = "depth_~{chromosome}.hist"
    File insertHistogram = "insert_~{chromosome}.hist"
  }
}

task mergeArtifactMetrics {
  input {
    Array[File] preAdapterParts
    Array[File] baitBiasParts
    Array[File] depthParts
    Array[File] insertParts
    String outputFileNamePrefix
    String modules = "ffperase/1.0.0"
    Int jobMemory = 4
    Int cores = 1
    Int timeout = 2
  }

  parameter_meta {
    preAdapterParts: "Per-chromosome pre-adapter detail metrics"
    baitBiasParts: "Per-chromosome bait-bias detail metrics"
    depthParts: "Per-chromosome histograms of depth over covered positions"
    insertParts: "Per-chromosome histograms of insert size (samtools stats IS)"
    outputFileNamePrefix: "Prefix for output file names"
    modules: "Environment modules to load"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  command <<<
    set -euo pipefail

    # collect_picard.py sums tmpPicard/ and then deletes it, so give it copies
    mkdir tmpPicard
    xargs -a "~{write_lines(preAdapterParts)}" -d '\n' cp -t tmpPicard
    xargs -a "~{write_lines(baitBiasParts)}" -d '\n' cp -t tmpPicard
    collect_picard.py --dir .

    mv pre_adapter_metrics.tsv "~{outputFileNamePrefix}_pre_adapter_metrics.tsv"
    mv bait_bias_metrics.tsv "~{outputFileNamePrefix}_bait_bias_metrics.tsv"

    # Medians of the summed histograms; the depth is over covered positions only
    python3 - "~{write_lines(depthParts)}" "~{write_lines(insertParts)}" <<'PYEOF'
    import sys
    from collections import Counter


    def median(list_file):
        counts = Counter()
        with open(list_file) as parts:
            for path in parts:
                with open(path.strip()) as histogram:
                    for line in histogram:
                        value, n = line.split()
                        counts[int(value)] += int(n)
        half = sum(counts.values()) / 2
        seen = 0
        for value in sorted(counts):
            seen += counts[value]
            if seen >= half:
                return value
        sys.exit(f"no data in the histograms listed in {list_file}")


    depth, insert = median(sys.argv[1]), median(sys.argv[2])
    for name, value in (("depth", depth), ("insert", insert)):
        with open(f"median_{name}.txt", "w") as out:
            out.write(f"{value}\n")
    print(f"median depth: {depth}, median insert size: {insert}", file=sys.stderr)
    PYEOF
    printf 'median_depth\tmedian_insert_size\n%s\t%s\n' "$(cat median_depth.txt)" "$(cat median_insert.txt)" \
      > "~{outputFileNamePrefix}_bam_stats.tsv"
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules}"
  }

  output {
    File preAdapterMetrics = "~{outputFileNamePrefix}_pre_adapter_metrics.tsv"
    File baitBiasMetrics = "~{outputFileNamePrefix}_bait_bias_metrics.tsv"
    File bamStats = "~{outputFileNamePrefix}_bam_stats.tsv"
    Int medianDepth = read_int("median_depth.txt")
    Int medianInsertSize = read_int("median_insert.txt")
  }
}

task pileup {
  input {
    File bam
    File bamIndex
    File variants
    String mutationType
    File reference
    File referenceIndex
    Int minMapq = 0
    Int minBaseq = 0
    Int minDepth = 0
    String modules = "ffperase/1.0.0"
    Int jobMemory = 8
    Int cores = 1
    Int timeout = 12
  }

  parameter_meta {
    bam: "Tumour BAM"
    bamIndex: "Index of the tumour BAM"
    variants: "VCF chunk of one mutation type"
    mutationType: "snvs or indels"
    reference: "Upper-case reference FASTA of the contigs carrying variants"
    referenceIndex: "Index of the upper-case reference"
    minMapq: "Minimum mapping quality of reads in the pileup"
    minBaseq: "Minimum base quality of bases in the pileup"
    minDepth: "Minimum depth to assess a variant"
    modules: "Environment modules to load besides genomeModule"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  String chunkName = basename(variants, ".vcf")
  String snvMode = if mutationType == "snvs" then "true" else "false"

  command <<<
    set -euo pipefail

    ln -s "~{bam}" input.bam
    ln -s "~{bamIndex}" input.bam.bai
    ln -s "~{reference}" reference.fa
    ln -s "~{referenceIndex}" reference.fa.fai

    annotate_w_pileup input.bam reference.fa "~{variants}" "pileup_~{chunkName}.txt" \
      --mapq ~{minMapq} \
      --baseq ~{minBaseq} \
      --depth ~{minDepth} \
      --snvs ~{snvMode}
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules}"
  }

  output {
    File pileupTable = "pileup_~{chunkName}.txt"
  }
}

task annotateVariants {
  input {
    Array[File] pileups
    File preAdapterMetrics
    File baitBiasMetrics
    Int coverage
    Int medianInsert
    String mutationType
    String outputFileNamePrefix
    File reference
    File referenceIndex
    String modules = "ffperase/1.0.0"
    Int jobMemory = 16
    Int cores = 1
    Int timeout = 4
  }

  parameter_meta {
    pileups: "Pileup tables of the VCF chunks"
    preAdapterMetrics: "Merged pre-adapter error rates"
    baitBiasMetrics: "Merged bait-bias error rates"
    coverage: "Median coverage of the tumour BAM"
    medianInsert: "Median insert size of the tumour BAM"
    mutationType: "snvs or indels"
    outputFileNamePrefix: "Prefix for output file names"
    reference: "Upper-case reference FASTA of the contigs carrying variants"
    referenceIndex: "Index of the upper-case reference"
    modules: "Environment modules to load"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  command <<<
    set -euo pipefail

    ln -s "~{reference}" reference.fa
    ln -s "~{referenceIndex}" reference.fa.fai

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
      --reference reference.fa \
      --coverage ~{coverage} \
      --median_insert ~{medianInsert} \
      --mutation_type ~{mutationType} \
      --outdir "${PWD}"

    mv features.tsv "~{outputFileNamePrefix}_~{mutationType}_features.tsv"
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules}"
  }

  output {
    File features = "~{outputFileNamePrefix}_~{mutationType}_features.tsv"
  }
}

task classifyVariants {
  input {
    File features
    String mutationType
    String outputFileNamePrefix
    String modules = "ffperase/1.0.0 ffperase-models/20250423"
    Int jobMemory = 16
    Int cores = 1
    Int timeout = 4
  }

  parameter_meta {
    features: "Variant features from annotateVariants"
    mutationType: "snvs or indels; selects the model"
    outputFileNamePrefix: "Prefix for output file names"
    modules: "Environment modules to load"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  command <<<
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
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules}"
  }

  output {
    File classified = "~{outputFileNamePrefix}_~{mutationType}_classified.tsv"
    File plotTemplate = "plot_report_template.py"
  }
}

task plotReport {
  input {
    File classified
    File plotTemplate
    String mutationType
    String outputFileNamePrefix
    String chromBed
    String cytoBand
    String genomeModule
    String modules = "ffperase-report/1.0.0"
    Int jobMemory = 8
    Int cores = 1
    Int timeout = 2
  }

  parameter_meta {
    classified: "Classified variants from classifyVariants"
    plotTemplate: "FFPErase plot_report.py template, from the ffperase module"
    mutationType: "snvs or indels"
    outputFileNamePrefix: "Prefix for output file names"
    chromBed: "Chromosomes to draw, with their lengths"
    cytoBand: "Cytobands of the reference"
    genomeModule: "Modules providing the reference genome and its resource files"
    modules: "Environment modules to load besides genomeModule"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  command <<<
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
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules} ~{genomeModule}"
  }

  output {
    File? distributionPlot = "~{outputFileNamePrefix}_~{mutationType}_distributions.png"
    File? circosPlot = "~{outputFileNamePrefix}_~{mutationType}_circos.png"
  }
}
