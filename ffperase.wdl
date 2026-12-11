version 1.0

# Classifies somatic SNVs and indels from an FFPE tumour as real or FFPE artifact with
# FFPErase (papaemmelab/nf-ffperase), rewritten as WDL tasks around the upstream scripts.
# Paths are rooted at environment variables set by the modules each task loads:
# HG38_ROOT (hg38) or WISP_GENOME_FASTA (wisp) for the reference, HG38_FFPERASE_ROOT
# (hg38-ffperase) for the chromosome bed and cytobands, FFPERASE_ROOT (ffperase) for the
# scripts and picard.jar, FFPERASE_MODELS_ROOT (ffperase-models) for the trained models.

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
    File? vcf
    File? wispPrimaryTarball
    String outputFileNamePrefix
    Int? coverage
    Int? medianInsert
    Float? artifactThreshold
    String mutationTypes = "both"
    Boolean passOnly = true
    Boolean doPlots = true
    Array[String] chromosomes = []
    String reference = "hg38"
    String? outputDirectory
  }

  parameter_meta {
    bam: "Tumour alignments the variants were called from, BAM or CRAM"
    bamIndex: "Index of the tumour alignments (.bai or .crai)"
    vcf: "Somatic variant calls for the tumour, plain or gzipped VCF (e.g. Mutect2 filtered calls). Give this or wispPrimaryTarball"
    wispPrimaryTarball: "Primary-stage output of the wisp workflow. Its PURPLE somatic VCF is classified, and a copy of the tarball is written with FFPE_ARTIFACT added to the FILTER column of its somatic VCFs. Give this or vcf"
    artifactThreshold: "Artifact probability from which a variant is flagged FFPE_ARTIFACT in the VCF outputs. Default: the model's own call (ARTIFACT_predicts)"
    coverage: "Median depth of the tumour BAM, used to normalise read depth. Default: measured from the BAM over the chromosomes analysed"
    medianInsert: "Median insert size of the tumour BAM, used to normalise insert sizes. Default: measured from the BAM over the chromosomes analysed"
    outputFileNamePrefix: "Prefix for output file names"
    mutationTypes: "Variants to classify: snvs, indels or both. Each type has its own model"
    passOnly: "Classify only variants whose FILTER is PASS or '.'"
    doPlots: "Draw the classification summary and circos plots"
    chromosomes: "Restrict the artifact metrics and the variants to these chromosomes, for a test on part of the genome. Empty means chr1-22, X and Y"
    reference: "Reference the alignments were made against: hg38 (hg38_random.fa) or grch38-wisp (the genome of the wisp module). Checked against the alignment header before any work"
    outputDirectory: "Directory to copy the workflow outputs into, for engines without final_workflow_outputs_dir. Nothing is copied when unset"
  }

  Map[String, GenomeResources] genomeResources = {
    "hg38": {
      "genomeModule": "hg38/p12 hg38-ffperase/1.0.0",
      "refFasta": "$HG38_ROOT/hg38_random.fa",
      "chromBed": "$HG38_FFPERASE_ROOT/hg38.primary.bed",
      "cytoBand": "$HG38_FFPERASE_ROOT/cytoBand.txt"
    },
    "grch38-wisp": {
      "genomeModule": "wisp/3.0.0 hg38-ffperase/1.0.0",
      "refFasta": "$WISP_GENOME_FASTA",
      "chromBed": "$HG38_FFPERASE_ROOT/hg38.primary.bed",
      "cytoBand": "$HG38_FFPERASE_ROOT/cytoBand.txt"
    }
  }
  GenomeResources genome = genomeResources[reference]

  Boolean runSnvs = mutationTypes == "snvs" || mutationTypes == "both"
  Boolean runIndels = mutationTypes == "indels" || mutationTypes == "both"

  call prepareInputs {
    input:
      bam = bam,
      vcf = vcf,
      wispPrimaryTarball = wispPrimaryTarball,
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
          refFasta = genome.refFasta,
          genomeModule = genome.genomeModule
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
          refFasta = genome.refFasta,
          genomeModule = genome.genomeModule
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

  call annotateVcf {
    input:
      sourceVcf = prepareInputs.sourceVcf,
      snvClassified = classifySnvs.classified,
      indelClassified = classifyIndels.classified,
      artifactThreshold = artifactThreshold,
      outputFileNamePrefix = outputFileNamePrefix
  }

  if (defined(wispPrimaryTarball)) {
    call repackWispPrimary {
      input:
        tarball = select_first([wispPrimaryTarball]),
        annotations = annotateVcf.annotations,
        annotationsIndex = annotateVcf.annotationsIndex,
        annotationsHeader = annotateVcf.annotationsHeader,
        outputFileNamePrefix = outputFileNamePrefix
    }
  }

  if (defined(outputDirectory)) {
    call copyOutputs {
      input:
        files = select_all([
          mergeArtifactMetrics.preAdapterMetrics,
          mergeArtifactMetrics.baitBiasMetrics,
          mergeArtifactMetrics.bamStats,
          annotateVcf.annotatedVcf,
          annotateVcf.annotatedVcfIndex,
          classifySnvs.classified,
          classifyIndels.classified,
          plotSnvs.distributionPlot,
          plotSnvs.circosPlot,
          plotIndels.distributionPlot,
          plotIndels.circosPlot,
          repackWispPrimary.repackedTarball,
          repackWispPrimary.siteReport
        ]),
        outputDirectory = select_first([outputDirectory])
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
    File annotatedVcf = annotateVcf.annotatedVcf
    File annotatedVcfIndex = annotateVcf.annotatedVcfIndex
    File? wispPrimaryFlagged = repackWispPrimary.repackedTarball
    File? wispSiteReport = repackWispPrimary.siteReport
  }

  meta {
    author: "Gavin Peng"
    email: "gpeng@oicr.on.ca"
    description: "Classifies somatic SNVs and indels called on an FFPE tumour as real or FFPE artifact with [FFPErase](https://github.com/papaemmelab/nf-ffperase). For each variant, a pileup of the tumour BAM gives the allele fraction, base and mapping qualities, strand bias, insert size and read position of the supporting reads. Picard CollectSequencingArtifactMetrics, run per chromosome and merged, gives the genome-wide pre-adapter and bait-bias error rates for each base change and trinucleotide context. Median depth and insert size, which normalise the per-variant values, are measured from the same per-chromosome read stream unless given as inputs. A random-forest model trained by the FFPErase authors (one for SNVs, one for indels) then scores every variant; ARTIFACT_predicts is True for a predicted artifact and ARTIFACT_raw_predicts is the artifact probability.\n\nThe Nextflow pipeline is not used: each of its processes is a WDL task here, running the upstream scripts unchanged. The alignments may be BAM or CRAM, and are checked against the chosen reference before any work. The reference may be soft-masked, so the features read an upper-case copy of the contigs carrying variants. One departure from upstream: before the pileup, variants with more than maxDepthRatio (default 20) times their chunk's median read depth are skipped and left unscored. Collapsed repeats can carry tens of thousands of reads, and the pileup looks up every supporting read's mate, which there runs for hours; upstream has no such check. Set maxDepthRatio to 0 for upstream behaviour. Variants are classified by REF and first ALT allele: SNVs where both are one base, indels where their lengths differ; other records are skipped.\n\nThe calls are also written into a copy of the classified VCF: FFPE_PROB and FFPE_ARTIFACT in INFO, and FFPE_ARTIFACT added to FILTER for predicted artifacts, with no record removed. Given a wisp primary-stage tarball instead of a VCF, the workflow classifies its PURPLE somatic variants and writes a copy of the tarball whose somatic VCFs carry the same FILTER flag. A wisp PE run on that copy measures only the sites still PASS, so FFPE artifacts are left out without any change to wisp.\n\nFFPErase is free for academic research and noncommercial use only; see its license.\n\n## Resources\n\n* `ffperase/1.0.0` sets `FFPERASE_ROOT`: the upstream scripts and binaries in `bin/`, Picard 2.25.6 in `share/`, with Python 3.9 and scikit-learn 0.24.1, which the models need.\n* `ffperase-models/20250423` sets `FFPERASE_MODELS_ROOT`: `model.snvs.joblib` and `model.indels.joblib`.\n* `ffperase-report/1.0.0`: pyCirclize in a Python environment of its own, which cannot be loaded together with `ffperase`; the plot template comes from `ffperase`.\n* `hg38-ffperase/1.0.0` sets `HG38_FFPERASE_ROOT`: `hg38.primary.bed` (chr1-22, X, Y) and the UCSC `cytoBand.txt`.\n* `hg38/p12` sets `HG38_ROOT`: the reference FASTA with its `.fai` and `.dict`.\n* `wisp/3.0.0` sets `WISP_GENOME_FASTA`, the genome used with `reference` grch38-wisp.\n* `bcftools/1.9` and `tabix/1.9` write the annotated VCFs."
    dependencies: [
      {
        name: "bcftools/1.9",
        url: "https://github.com/samtools/bcftools"
      },
      {
        name: "tabix/1.9",
        url: "https://github.com/samtools/htslib"
      },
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
      },
      annotatedVcf: {
        description: "The classified VCF with FFPE_PROB and FFPE_ARTIFACT in INFO for every scored variant, and FFPE_ARTIFACT added to FILTER for predicted artifacts. No record is removed",
        vidarr_label: "annotatedVcf"
      },
      annotatedVcfIndex: {
        description: "Tabix index of annotatedVcf",
        vidarr_label: "annotatedVcfIndex"
      },
      wispPrimaryFlagged: {
        description: "Copy of the wisp primary-stage tarball whose PURPLE somatic VCFs carry FFPE_ARTIFACT in FILTER, for a wisp PE run that leaves predicted artifacts out",
        vidarr_label: "wispPrimaryFlagged"
      },
      wispSiteReport: {
        description: "Per somatic VCF in the wisp tarball: records, PASS records before and after flagging, and records newly flagged FFPE_ARTIFACT",
        vidarr_label: "wispSiteReport"
      }
    }
  }
}

task prepareInputs {
  input {
    File bam
    File? vcf
    File? wispPrimaryTarball
    String mutationTypes
    Boolean passOnly
    Array[String] chromosomes
    Int chunkSize = 5000
    String chromBed
    String refFasta
    String genomeModule
    String modules = "samtools/1.16.1 tabix/1.9 ffperase/1.0.0"
    Int jobMemory = 4
    Int cores = 1
    Int timeout = 4
  }

  parameter_meta {
    bam: "Tumour alignments, BAM or CRAM; only the header is read, to check the reference"
    vcf: "Somatic variant calls, plain or gzipped VCF"
    wispPrimaryTarball: "wisp primary-stage tarball, whose PURPLE somatic VCF is used when vcf is not given"
    mutationTypes: "Variants to keep: snvs, indels or both"
    passOnly: "Keep only variants whose FILTER is PASS or '.'"
    chromosomes: "Chromosomes to keep; empty for all those in chromBed"
    chunkSize: "Variants per pileup job"
    chromBed: "Chromosomes to collect artifact metrics on, one per line"
    refFasta: "Reference FASTA the alignments were made against, with its .fai and, for the full check, its .dict; an upper-case copy of the contigs carrying variants is made from it"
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

    # The variants come from vcf, or from the PURPLE somatic VCF in a wisp tarball
    vcf="~{vcf}"
    tarball="~{wispPrimaryTarball}"
    if [ -n "${vcf}" ] && [ -n "${tarball}" ]; then
      echo "Give vcf or wispPrimaryTarball, not both" >&2
      exit 1
    elif [ -n "${tarball}" ]; then
      mkdir wisp
      tar --no-same-owner --no-same-permissions -m -xzf "${tarball}" -C wisp \
        --wildcards '*/purple/*.purple.somatic.vcf.gz'
      mapfile -t found < <(find wisp -name '*.purple.somatic.vcf.gz' | sort)
      if [ "${#found[@]}" -ne 1 ]; then
        echo "Expected one *.purple.somatic.vcf.gz in ${tarball}, found ${#found[@]}" >&2
        exit 1
      fi
      vcf="${found[0]}"
    elif [ -z "${vcf}" ]; then
      echo "Give vcf or wispPrimaryTarball" >&2
      exit 1
    fi
    # bgzipped copy, for the classification and for the annotated output
    if gzip -t "${vcf}" 2> /dev/null; then
      zcat "${vcf}" | bgzip -c > source.vcf.gz
    else
      bgzip -c "${vcf}" > source.vcf.gz
    fi

    # The alignments must have been made against this reference: same lengths for the
    # chromosomes analysed, and the same sequence checksums where both sides carry them.
    # A CRAM decoded against another reference fails or, worse, reads wrong bases.
    samtools view -H "~{bam}" | grep '^@SQ' > alignment_contigs.txt
    reference_dict="~{refFasta}"
    reference_dict="${reference_dict%.*}.dict"
    [ -f "${reference_dict}" ] || reference_dict="~{refFasta}.dict"
    [ -f "${reference_dict}" ] || reference_dict=/dev/null
    python3 - alignment_contigs.txt "~{refFasta}.fai" "${reference_dict}" chromosomes.txt <<'PYEOF'
    import sys


    def tags(line):
        return dict(field.split(":", 1) for field in line.rstrip("\n").split("\t")[1:] if ":" in field)


    alignment = {}
    with open(sys.argv[1]) as sq:
        for line in sq:
            t = tags(line)
            alignment[t["SN"]] = t
    with open(sys.argv[2]) as fai:
        lengths = {line.split("\t")[0]: line.split("\t")[1] for line in fai}
    checksums = {}
    with open(sys.argv[3]) as dictionary:
        for line in dictionary:
            if line.startswith("@SQ"):
                t = tags(line)
                if "M5" in t:
                    checksums[t["SN"]] = t["M5"]
    problems = []
    with open(sys.argv[4]) as chromosomes:
        for name in (line.strip() for line in chromosomes if line.strip()):
            if name not in alignment:
                problems.append(f"{name} is not in the alignment header")
            elif name not in lengths:
                problems.append(f"{name} is not in the reference")
            elif alignment[name].get("LN") != lengths[name]:
                problems.append(f"{name} is {alignment[name].get('LN')} bp in the alignments but {lengths[name]} bp in the reference")
            elif "M5" in alignment[name] and name in checksums and alignment[name]["M5"] != checksums[name]:
                problems.append(f"{name} has a different sequence checksum in the alignments and the reference")
    if problems:
        sys.exit("The alignments do not match the reference:\n  " + "\n  ".join(problems))
    print(f"alignments match the reference ({'lengths and checksums' if checksums else 'lengths'})", file=sys.stderr)
    PYEOF

    # Classify by REF and the first ALT, the allele the pileup looks at
    python3 - source.vcf.gz "~{mutationTypes}" "~{chunkSize}" "~{passOnly}" requested.txt "~{refFasta}.fai" <<'PYEOF'
    import gzip
    import sys

    vcf_path, types, chunk_size, pass_only = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4] == "true"
    with open(sys.argv[5]) as requested:
        keep_chromosomes = {line.strip() for line in requested if line.strip()}
    with open(sys.argv[6]) as fai:
        reference_contigs = [line.split("\t", 1)[0] for line in fai]
    wanted = {"snvs", "indels"} if types == "both" else {types}
    opener = gzip.open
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
    File sourceVcf = "source.vcf.gz"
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
    bam: "Tumour alignments, BAM or CRAM"
    bamIndex: "Index of the tumour alignments"
    chromosome: "Chromosome to collect metrics on"
    refFasta: "Reference FASTA the alignments were made against, with its .fai and .dict"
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

    # Index beside the alignments, named as the tools look for it
    case "~{bam}" in
      *.cram) ln -s "~{bam}" input.cram; ln -s "~{bamIndex}" input.cram.crai; alignments=input.cram ;;
      *) ln -s "~{bam}" input.bam; ln -s "~{bamIndex}" input.bam.bai; alignments=input.bam ;;
    esac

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
    samtools view -h -T "~{refFasta}" "${alignments}" "~{chromosome}" \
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
    String refFasta
    String genomeModule
    Int minMapq = 0
    Int minBaseq = 0
    Int minDepth = 0
    Float maxDepthRatio = 20
    String modules = "ffperase/1.0.0"
    Int jobMemory = 8
    Int cores = 1
    Int timeout = 12
  }

  parameter_meta {
    bam: "Tumour alignments, BAM or CRAM"
    bamIndex: "Index of the tumour alignments"
    variants: "VCF chunk of one mutation type"
    mutationType: "snvs or indels"
    refFasta: "Reference FASTA the alignments were made against; decodes a CRAM, including mates on other contigs"
    genomeModule: "Modules providing the reference genome"
    minMapq: "Minimum mapping quality of reads in the pileup"
    minBaseq: "Minimum base quality of bases in the pileup"
    minDepth: "Minimum depth to assess a variant"
    maxDepthRatio: "Skip variants with more reads than this many times the chunk's median variant depth: collapsed repeats can carry tens of thousands of reads, and the pileup looks up every supporting read's mate, which there takes hours. Skipped variants are left unscored. 0 skips none; otherwise at least 1"
    modules: "Environment modules to load besides genomeModule"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  String chunkName = basename(variants, ".vcf")
  String snvMode = if mutationType == "snvs" then "true" else "false"

  command <<<
    set -euo pipefail

    # Index beside the alignments, named as the tools look for it
    case "~{bam}" in
      *.cram) ln -s "~{bam}" input.cram; ln -s "~{bamIndex}" input.cram.crai; alignments=input.cram ;;
      *) ln -s "~{bam}" input.bam; ln -s "~{bamIndex}" input.bam.bai; alignments=input.bam ;;
    esac

    # Leave out variants in collapsed repeats; the chunk's median depth stands in for the
    # sample's, which is not known yet when the pileups start
    python3 - "${alignments}" "~{refFasta}" "~{variants}" "~{maxDepthRatio}" <<'PYEOF'
    import statistics
    import sys

    import pysam

    alignments, reference, variants, ratio = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    if 0 < ratio < 1:
        sys.exit("maxDepthRatio must be 0 or at least 1")
    header, records = [], []
    with open(variants) as vcf:
        for line in vcf:
            (header if line.startswith("#") else records).append(line)
    with pysam.AlignmentFile(alignments, reference_filename=reference) as reads:
        depths = [reads.count(f[0], int(f[1]) - 1, int(f[1])) for f in (r.split("\t", 2) for r in records)]
    median = statistics.median(depths) if depths else 0
    cap = ratio * median if ratio > 0 and median > 0 else float("inf")
    kept = [r for r, d in zip(records, depths) if d <= cap]
    with open("variants.vcf", "w") as out:
        out.writelines(header + kept)
    for record, depth in zip(records, depths):
        if depth > cap:
            print("skipped, too deep:", "\t".join(record.split("\t", 5)[:5]), f"reads={depth}", file=sys.stderr)
    print(f"median variant depth {median}, cap {cap}, kept {len(kept)} of {len(records)}", file=sys.stderr)
    PYEOF

    annotate_w_pileup "${alignments}" "~{refFasta}" variants.vcf "pileup_~{chunkName}.txt" \
      --mapq ~{minMapq} \
      --baseq ~{minBaseq} \
      --depth ~{minDepth} \
      --snvs ~{snvMode}
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules} ~{genomeModule}"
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

task annotateVcf {
  input {
    File sourceVcf
    File? snvClassified
    File? indelClassified
    Float? artifactThreshold
    String outputFileNamePrefix
    String modules = "bcftools/1.9 tabix/1.9"
    Int jobMemory = 4
    Int cores = 1
    Int timeout = 2
  }

  parameter_meta {
    sourceVcf: "The VCF that was classified, bgzipped"
    snvClassified: "Classified SNVs, when SNVs were classified"
    indelClassified: "Classified indels, when indels were classified"
    artifactThreshold: "Artifact probability from which a variant is flagged; default: the model's call"
    outputFileNamePrefix: "Prefix for output file names"
    modules: "Environment modules to load"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  command <<<
    set -euo pipefail

    # One row per scored variant: CHROM POS REF ALT probability call(1 artifact, 0 real)
    : > annotations.tsv
    for table in ~{snvClassified} ~{indelClassified}; do
      awk -F'\t' -v OFS='\t' -v threshold="~{artifactThreshold}" '
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        {
          probability = $col["ARTIFACT_raw_predicts"]
          if (threshold != "") call = (probability + 0 >= threshold + 0) ? 1 : 0
          else call = ($col["ARTIFACT_predicts"] == "True") ? 1 : 0
          print $col["CHR"], $col["START"], $col["REF"], $col["ALT"], probability, call
        }' "${table}" >> annotations.tsv
    done
    sort -k1,1 -k2,2n -k3,3 -k4,4 -u annotations.tsv | bgzip -c > annotations.tsv.gz
    tabix -f -s 1 -b 2 -e 2 annotations.tsv.gz

    cat > annotations.hdr <<'HDREOF'
    ##INFO=<ID=FFPE_PROB,Number=1,Type=Float,Description="FFPErase probability that the variant is an FFPE artifact">
    ##INFO=<ID=FFPE_ARTIFACT,Number=1,Type=Integer,Description="FFPErase call: 1 for an FFPE artifact, 0 for real">
    HDREOF

    # Flag, never drop: FFPE_ARTIFACT joins whatever FILTER a record already has
    out="~{outputFileNamePrefix}_ffperase.vcf.gz"
    bcftools annotate -a annotations.tsv.gz -h annotations.hdr \
        -c CHROM,POS,REF,ALT,INFO/FFPE_PROB,INFO/FFPE_ARTIFACT -Ou "~{sourceVcf}" \
      | bcftools filter -m + -s FFPE_ARTIFACT -e 'INFO/FFPE_ARTIFACT=1' -Oz -o "${out}"
    tabix -f -p vcf "${out}"

    scored=$(bcftools view -H -i 'INFO/FFPE_ARTIFACT>=0' "${out}" | wc -l)
    flagged=$(bcftools view -H -i 'INFO/FFPE_ARTIFACT=1' "${out}" | wc -l)
    echo "rows in the classified tables: $(zcat annotations.tsv.gz | wc -l), VCF records scored: ${scored}, flagged: ${flagged}" >&2
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules}"
  }

  output {
    File annotatedVcf = "~{outputFileNamePrefix}_ffperase.vcf.gz"
    File annotatedVcfIndex = "~{outputFileNamePrefix}_ffperase.vcf.gz.tbi"
    File annotations = "annotations.tsv.gz"
    File annotationsIndex = "annotations.tsv.gz.tbi"
    File annotationsHeader = "annotations.hdr"
  }
}

task repackWispPrimary {
  input {
    File tarball
    File annotations
    File annotationsIndex
    File annotationsHeader
    String outputFileNamePrefix
    String modules = "bcftools/1.9 tabix/1.9"
    Int jobMemory = 4
    Int cores = 1
    Int timeout = 4
  }

  parameter_meta {
    tarball: "wisp primary-stage tarball"
    annotations: "FFPErase calls from annotateVcf, bgzipped and indexed"
    annotationsIndex: "Tabix index of annotations"
    annotationsHeader: "VCF header lines describing the annotation fields"
    outputFileNamePrefix: "Prefix for output file names"
    modules: "Environment modules to load"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  String repacked = basename(basename(tarball, ".tar.gz"), ".tgz") + ".ffperase.tar.gz"

  command <<<
    set -euo pipefail

    ln -s "~{annotations}" annotations.tsv.gz
    ln -s "~{annotationsIndex}" annotations.tsv.gz.tbi

    # Ownership, permissions and timestamps are not restored; an object-store mount
    # refuses to set them, and nothing reads them
    mkdir unpacked
    tar --no-same-owner --no-same-permissions -m -xzf "~{tarball}" -C unpacked
    top=$(find unpacked -mindepth 1 -maxdepth 1)
    if [ "$(printf '%s\n' "${top}" | grep -c .)" -ne 1 ] || [ ! -d "${top}/purple" ]; then
      echo "~{tarball} does not look like a wisp primary-stage tarball (one top directory holding purple/)" >&2
      exit 1
    fi

    # Both somatic VCFs are flagged, so the PE run leaves the artifacts out whichever one it
    # reads; the prefiltered one is what it reads by default
    mapfile -t vcfs < <(find "${top}/purple" -maxdepth 1 -name '*.purple.somatic*.vcf.gz' | sort)
    if [ "${#vcfs[@]}" -eq 0 ]; then
      echo "No PURPLE somatic VCF in ~{tarball}" >&2
      exit 1
    fi
    printf 'vcf\trecords\tpass_before\tpass_after\tflagged_ffpe_artifact\n' > "~{outputFileNamePrefix}_wisp_site_report.tsv"
    for vcf in "${vcfs[@]}"; do
      bcftools annotate -a annotations.tsv.gz -h "~{annotationsHeader}" \
          -c CHROM,POS,REF,ALT,INFO/FFPE_PROB,INFO/FFPE_ARTIFACT -Ou "${vcf}" \
        | bcftools filter -m + -s FFPE_ARTIFACT -e 'INFO/FFPE_ARTIFACT=1' -Oz -o flagged.vcf.gz
      records=$(bcftools view -H "${vcf}" | wc -l)
      before=$(bcftools view -H -f PASS "${vcf}" | wc -l)
      after=$(bcftools view -H -f PASS flagged.vcf.gz | wc -l)
      flagged=$(bcftools view -H -i 'FILTER~"FFPE_ARTIFACT"' flagged.vcf.gz | wc -l)
      printf '%s\t%s\t%s\t%s\t%s\n' "$(basename "${vcf}")" "${records}" "${before}" "${after}" "${flagged}" \
        >> "~{outputFileNamePrefix}_wisp_site_report.tsv"
      mv flagged.vcf.gz "${vcf}"
      tabix -f -p vcf "${vcf}"
    done
    cat "~{outputFileNamePrefix}_wisp_site_report.tsv" >&2

    tar -czf "~{repacked}" -C unpacked "$(basename "${top}")"
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
    modules: "~{modules}"
  }

  output {
    File repackedTarball = "~{repacked}"
    File siteReport = "~{outputFileNamePrefix}_wisp_site_report.tsv"
  }
}

task copyOutputs {
  input {
    Array[File] files
    String outputDirectory
    Int jobMemory = 2
    Int cores = 1
    Int timeout = 4
  }

  parameter_meta {
    files: "Workflow outputs to copy"
    outputDirectory: "Destination directory, created if absent, on a filesystem the compute nodes see"
    jobMemory: "Memory allocated for this job (GB)"
    cores: "Number of cores allocated for this job"
    timeout: "Hours before the job is killed"
  }

  command <<<
    set -euo pipefail

    mkdir -p "~{outputDirectory}"
    xargs -a "~{write_lines(files)}" -d '\n' cp -fL -t "~{outputDirectory}"
    ls -l "~{outputDirectory}" >&2
  >>>

  runtime {
    memory: "~{jobMemory} GB"
    cpu: "~{cores}"
    timeout: "~{timeout}"
  }
}
