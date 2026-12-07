# ==============================================================================
# WOLBACHIA SCREEN, HISTORICAL SAMPLES (competitive mapping with bwa aln + mosdepth)
# The historical counterpart of 10a_Wolbachia_screen.smk: same reference, same
# split by genome, same mosdepth and summary table, but a mapping chain for
# short, merged, damaged single-end reads.
#   (i)   The competitive reference of 10a (nuclear + mtDNA + Wolbachia in
#         results/wolbachia_screening/bwa_mapping/reference/), built and
#         indexed by wolb_concat_reference / bwa_index_reference in 10a. bwa aln
#         uses the same index as bwa mem, so modern and historical reads are on
#         the same contigs (needed to combine them for the trees).
#   (ii)  The merged reads (fq1) of every historical run mapped with bwa aln +
#         bwa samse -> merge runs of the same index -> DeDup -m (a read is a
#         duplicate only if both its ends match; as deduplicate_historical in
#         1.1_mapping.smk) -> merge the indices of a sample. No clipOverlap:
#         merged reads have no mates.
#   (iii) Split each sample's BAM into nuclear, mitochondrial and Wolbachia BAMs
#         at MAPQ >= params: run_wolbachia_screen_historical: mapq.
#   (iv)  mosdepth on each of those BAMs, then one table of reads, mean depth,
#         breadth and depth ratios per sample and genome
#         (workflow/scripts/wolbachia_screen_summary.py, as in 10a).
#
# bwa aln settings (params: run_wolbachia_screen_historical) go into every file
# name from the mapping on, as .aln.l<seed>.n<diff>.o<gaps>. The defaults,
# -l 16500 -n 0.01 -o 2, are the usual ancient DNA settings (Schubert et al.
# 2012): a seed longer than any read turns seeding off, so C->T / G->A damage
# near the read ends cannot stop a read from mapping, and -n 0.01 allows more
# differences than bwa's default 0.04. Seeding off is slow (see config.yaml).
#
# bwa aln's MAPQ is 37 for a unique hit, at most 25 when there are suboptimal
# hits and 0 for a repeat, so any mapq from 26 to 37 keeps only MAPQ-37 reads.
#
# Damage is not handled here: depth and breadth do not depend on the bases, so
# transitions only matter where bases are called (the tree workflow).
#
# Needs 10a_Wolbachia_screen.smk included before it (its reference rules and
# WOLB_REF, BWA_REF_DIR, WOLB_GENOMES), but not run_wolbachia_screen: either
# toggle can be on without the other. Uses nothing from
# 10c_InStrain_Wolbachia_screen.smk.
#
# Samples: every historical sample. Only fq1 is mapped, as in map_historical
# (1.1). Read group LB is {sample_id}_{index}: the lanes of an index are one
# PCR library, so duplicates are removed after merging lanes, and not between
# indices.
# ==============================================================================
HWOLB_PARAMS = config.get("params", {}).get("run_wolbachia_screen_historical", {})
HWOLB_SEED = HWOLB_PARAMS.get("aln_seed_length", 16500)
HWOLB_MAXDIFF = HWOLB_PARAMS.get("aln_max_diff", 0.01)
HWOLB_GAPOPEN = HWOLB_PARAMS.get("aln_max_gap_open", 2)
HWOLB_ALN_EXTRA = HWOLB_PARAMS.get("aln_extra", "")
HWOLB_MAPQ = HWOLB_PARAMS.get("mapq", 30)
HWOLB_THRESHOLDS = [int(t) for t in HWOLB_PARAMS.get("breadth_thresholds", [1, 5, 10])]
HWOLB_THREADS_BWA = HWOLB_PARAMS.get("threads_bwa", config.get("threads_mapping", 16))
HWOLB_THREADS_MOSDEPTH = HWOLB_PARAMS.get("threads_mosdepth", 4)

HWOLB_ALN_TAG = f"aln.l{HWOLB_SEED}.n{HWOLB_MAXDIFF}.o{HWOLB_GAPOPEN}"
HWOLB_TAG = f"q{HWOLB_MAPQ}"
HWOLB_COV_TAG = f"{HWOLB_TAG}.bt{'-'.join(str(t) for t in HWOLB_THRESHOLDS)}"

HWOLB_MAP_DIR = "results/wolbachia_screening/bwa_mapping/historical"
# File name of a mapped run / index / sample up to the bwa aln settings
HWOLB_RUN = f"{{sample_id}}.{{run_id}}.{WOLB_REF}.{HWOLB_ALN_TAG}"
HWOLB_INDEX = f"{{sample_id}}.{{index}}.{WOLB_REF}.{HWOLB_ALN_TAG}"
HWOLB_SAMPLE = f"{{sample_id}}.{WOLB_REF}.{HWOLB_ALN_TAG}"

# Every historical sample
HWOLB_SAMPLES_DF = samples_df[samples_df["source"] == "historical"]
HWOLB_SAMPLES = sorted(HWOLB_SAMPLES_DF["sample_id"].unique())

_hwolb_on = config.get("run_wolbachia_screen_historical", False)
if _hwolb_on:
    for _key, _path in [("mtdna_fasta", WOLB_MTDNA_FA), ("wolbachia_fasta", WOLB_WOLBACHIA_FA)]:
        if not _path or not os.path.exists(_path):
            print(f"\nERROR: {_key} '{_path}' (config.yaml, Reference Files) does not exist.\n")
            sys.exit(1)
    if not HWOLB_THRESHOLDS:
        print("\nERROR: params: run_wolbachia_screen_historical: breadth_thresholds needs at least one value.\n")
        sys.exit(1)
    if not HWOLB_SAMPLES:
        print("\nERROR: run_wolbachia_screen_historical is TRUE but historical_csv has no samples.\n")
        sys.exit(1)


def hwolb_genome_bam(sample_id, genome):
    return (f"results/wolbachia_screening/wolbachia_screen/bams/historical/{sample_id}.{WOLB_REF}"
            f".{HWOLB_ALN_TAG}.merged.dedup.merged.{HWOLB_TAG}.{genome}.bam")


def hwolb_mosdepth_prefix(sample_id, genome):
    return (f"results/wolbachia_screening/wolbachia_screen/mosdepth/historical/{sample_id}.{WOLB_REF}"
            f".{HWOLB_ALN_TAG}.merged.dedup.merged.{HWOLB_COV_TAG}.{genome}")


HWOLB_SUMMARY_PREFIX = (f"results/wolbachia_screening/wolbachia_screen/"
                        f"wolbachia_screen_historical.{WOLB_REF}.{HWOLB_ALN_TAG}.{HWOLB_COV_TAG}")

# Requested from the Snakefile target list (section 15)
HWOLB_TARGETS = []
if _hwolb_on:
    HWOLB_TARGETS = [
        f"{HWOLB_SUMMARY_PREFIX}.coverage_long.tsv",
        f"{HWOLB_SUMMARY_PREFIX}.coverage_wide.tsv",
    ] + [
        hwolb_genome_bam(sid, g) for sid in HWOLB_SAMPLES for g in WOLB_GENOMES
    ]


# ------------------------------------------------------------------------------
# Helper functions for the mapping rules
# ------------------------------------------------------------------------------
def hwolb_run_row(wildcards):
    match = HWOLB_SAMPLES_DF[(HWOLB_SAMPLES_DF.sample_id == wildcards.sample_id) &
                             (HWOLB_SAMPLES_DF.run_id == wildcards.run_id)]
    if match.empty:
        raise ValueError(f"No run '{wildcards.run_id}' of historical sample "
                         f"'{wildcards.sample_id}' in the sample sheet")
    return match.iloc[0].to_dict()


def hwolb_rg_string(wildcards):
    """Read group as bwa_rg_string in 10a: LB is the index (see top)."""
    row = hwolb_run_row(wildcards)
    rg_id = str(row.get("rgGroup_ID", "unknown")).strip()
    if rg_id == "unknown":
        rg_id = wildcards.run_id
    platform = str(row.get("platform", "unknown")).strip()
    if platform == "unknown":
        platform = "ILLUMINA"
    index = wildcards.run_id.split("_")[0]
    return (f"@RG\\tID:{wildcards.sample_id}_{rg_id}"
            f"\\tSM:{wildcards.sample_id}"
            f"\\tLB:{wildcards.sample_id}_{index}"
            f"\\tPL:{platform}")


def hwolb_runs_for_index(wildcards):
    """Every run (lane) of a sample with this index."""
    subset = HWOLB_SAMPLES_DF[HWOLB_SAMPLES_DF.sample_id == wildcards.sample_id]
    runs = [r for r in subset["run_id"] if r.split("_")[0] == wildcards.index]
    return expand(f"{HWOLB_MAP_DIR}/{HWOLB_RUN}.bam",
                  sample_id=wildcards.sample_id, run_id=runs)


def hwolb_indices_for_sample(wildcards):
    """Every deduplicated index BAM of a sample."""
    subset = HWOLB_SAMPLES_DF[HWOLB_SAMPLES_DF.sample_id == wildcards.sample_id]
    indices = sorted({r.split("_")[0] for r in subset["run_id"]})
    return expand(f"{HWOLB_MAP_DIR}/{HWOLB_INDEX}.merged.dedup.bam",
                  sample_id=wildcards.sample_id, index=indices)


# ------------------------------------------------------------------------------
# (ii) bwa aln mapping, same chain as the historical vg mapping in 1.1.
#      Everything up to the per-sample BAM is temp(); that BAM is kept.
# ------------------------------------------------------------------------------
rule hwolb_bwa_aln:
    """bwa aln + bwa samse per run (merged single-end reads), sorted."""
    input:
        reads = lambda w: hwolb_run_row(w)["fq1"],
        ref = f"{BWA_REF_DIR}/{WOLB_REF}.fa",
        idx = multiext(f"{BWA_REF_DIR}/{WOLB_REF}.fa", ".amb", ".ann", ".bwt", ".pac", ".sa"),
    output:
        sai = temp(f"{HWOLB_MAP_DIR}/{HWOLB_RUN}.sai"),
        bam = temp(f"{HWOLB_MAP_DIR}/{HWOLB_RUN}.bam"),
        flagstat = f"{HWOLB_MAP_DIR}/stats/bwa_aln/{HWOLB_RUN}.flagstat.txt",
    params:
        aln = f"-l {HWOLB_SEED} -n {HWOLB_MAXDIFF} -o {HWOLB_GAPOPEN} {HWOLB_ALN_EXTRA}",
        rg = hwolb_rg_string,
    threads: HWOLB_THREADS_BWA
    log:
        f"logs/wolbachia_screening/bwa_mapping/bwa_aln/historical/{HWOLB_RUN}.log",
    benchmark:
        f"benchmarks/wolbachia_screening/bwa_mapping/bwa_aln/historical/{HWOLB_RUN}.json"
    conda:
        "../envs/bwa.yaml"
    shell:
        """
        bwa aln -t {threads} {params.aln} {input.ref} {input.reads} > {output.sai} 2> {log}
        bwa samse -r "{params.rg}" {input.ref} {output.sai} {input.reads} 2>> {log} | \
            samtools sort -@ 4 -o {output.bam} - 2>> {log}
        samtools flagstat {output.bam} > {output.flagstat}
        """


rule hwolb_merge_index_lanes:
    """Merges runs with the same index. If only one run exists, it renames for consistency."""
    input:
        hwolb_runs_for_index,
    output:
        temp(f"{HWOLB_MAP_DIR}/{HWOLB_INDEX}.merged.bam"),
    wildcard_constraints:
        index = "[^.]+",
    threads: 4
    conda:
        "../envs/bwa.yaml"
    shell:
        "samtools merge -@ {threads} {output} {input}"


rule hwolb_dedup:
    """
    DeDup on the merged lanes of an index (as deduplicate_historical in 1.1):
    -m, every read is a merged read, so both ends must match; -u, output not
    sorted by DeDup, sorted here. DeDup names its files after the input BAM;
    its json/hist/log go to stats/merged_dedup/. Unmapped reads are kept.
    """
    input:
        bam = f"{HWOLB_MAP_DIR}/{HWOLB_INDEX}.merged.bam",
    output:
        rmdup = temp(f"{HWOLB_MAP_DIR}/dedup/{HWOLB_INDEX}.merged_rmdup.bam"),
        bam = temp(f"{HWOLB_MAP_DIR}/{HWOLB_INDEX}.merged.dedup.bam"),
        json = f"{HWOLB_MAP_DIR}/stats/merged_dedup/{HWOLB_INDEX}.merged.dedup.json",
        hist = f"{HWOLB_MAP_DIR}/stats/merged_dedup/{HWOLB_INDEX}.merged.dedup.hist",
        dedup_log = f"{HWOLB_MAP_DIR}/stats/merged_dedup/{HWOLB_INDEX}.merged.dedup.log",
    wildcard_constraints:
        index = "[^.]+",
    params:
        outdir = f"{HWOLB_MAP_DIR}/dedup",
        stem = lambda w: f"{w.sample_id}.{w.index}.{WOLB_REF}.{HWOLB_ALN_TAG}.merged",
    threads: config.get("threads_dedup", 4)
    log:
        f"logs/wolbachia_screening/bwa_mapping/dedup/historical/{HWOLB_INDEX}.dedup.log",
    benchmark:
        f"benchmarks/wolbachia_screening/bwa_mapping/dedup/historical/{HWOLB_INDEX}.json"
    conda:
        "../envs/dedup.yaml"
    shell:
        """
        dedup -i {input.bam} -m -u -o {params.outdir} &> {log}
        samtools sort -@ {threads} -o {output.bam} {output.rmdup} 2>> {log}
        mv {params.outdir}/{params.stem}.dedup.json {output.json}
        mv {params.outdir}/{params.stem}.hist {output.hist}
        mv {params.outdir}/{params.stem}.log {output.dedup_log}
        """


rule hwolb_merge_sample_indices:
    """Merges different indices for the same sample. Renames if only one index exists."""
    input:
        hwolb_indices_for_sample,
    output:
        bam = f"{HWOLB_MAP_DIR}/{HWOLB_SAMPLE}.merged.dedup.merged.bam",
        bai = f"{HWOLB_MAP_DIR}/{HWOLB_SAMPLE}.merged.dedup.merged.bam.bai",
    threads: 4
    conda:
        "../envs/bwa.yaml"
    shell:
        """
        samtools merge -@ {threads} {output.bam} {input}
        samtools index {output.bam}
        """


# ------------------------------------------------------------------------------
# (iii) + (iv) Split by genome, depth and breadth (as in 10a)
# ------------------------------------------------------------------------------
rule hwolb_split_genome:
    """
    Reads mapped to one genome's contigs at MAPQ >= mapq (as wolb_split_genome
    in 10a). The nreads file is the number of primary mapped reads in the output BAM.
    """
    input:
        bam = f"{HWOLB_MAP_DIR}/{HWOLB_SAMPLE}.merged.dedup.merged.bam",
        bai = f"{HWOLB_MAP_DIR}/{HWOLB_SAMPLE}.merged.dedup.merged.bam.bai",
        bed = f"{BWA_REF_DIR}/{WOLB_REF}.{{genome}}.bed",
    output:
        bam = hwolb_genome_bam("{sample_id}", "{genome}"),
        bai = hwolb_genome_bam("{sample_id}", "{genome}") + ".bai",
        nreads = hwolb_genome_bam("{sample_id}", "{genome}") + ".nreads.txt",
    wildcard_constraints:
        genome = "|".join(WOLB_GENOMES),
    params:
        mapq = HWOLB_MAPQ,
    threads: 4
    log:
        f"logs/wolbachia_screening/wolbachia_screen/split_genome/historical/{HWOLB_SAMPLE}.{HWOLB_TAG}.{{genome}}.log",
    conda:
        "../envs/bwa.yaml"
    shell:
        """
        samtools view -@ {threads} -b -q {params.mapq} -M -L {input.bed} \
            -o {output.bam} {input.bam} 2> {log}
        samtools index {output.bam} 2>> {log}
        samtools view -@ {threads} -c -F 0x904 {output.bam} > {output.nreads} 2>> {log}
        """


rule hwolb_mosdepth:
    """Depth per contig and bases at >= each breadth threshold (as wolb_mosdepth in 10a)."""
    input:
        bam = hwolb_genome_bam("{sample_id}", "{genome}"),
        bai = hwolb_genome_bam("{sample_id}", "{genome}") + ".bai",
        bed = f"{BWA_REF_DIR}/{WOLB_REF}.{{genome}}.bed",
    output:
        summary = hwolb_mosdepth_prefix("{sample_id}", "{genome}") + ".mosdepth.summary.txt",
        thresholds = hwolb_mosdepth_prefix("{sample_id}", "{genome}") + ".thresholds.bed.gz",
        regions = hwolb_mosdepth_prefix("{sample_id}", "{genome}") + ".regions.bed.gz",
    wildcard_constraints:
        genome = "|".join(WOLB_GENOMES),
    params:
        prefix = lambda w: hwolb_mosdepth_prefix(w.sample_id, w.genome),
        mapq = HWOLB_MAPQ,
        thresholds = ",".join(str(t) for t in HWOLB_THRESHOLDS),
    threads: HWOLB_THREADS_MOSDEPTH
    log:
        f"logs/wolbachia_screening/wolbachia_screen/mosdepth/historical/{HWOLB_SAMPLE}.{HWOLB_COV_TAG}.{{genome}}.log",
    benchmark:
        f"benchmarks/wolbachia_screening/wolbachia_screen/mosdepth/historical/{HWOLB_SAMPLE}.{HWOLB_COV_TAG}.{{genome}}.json"
    conda:
        "../envs/mosdepth.yaml"
    shell:
        """
        mosdepth -t {threads} -n -Q {params.mapq} --by {input.bed} \
            --thresholds {params.thresholds} {params.prefix} {input.bam} 2> {log}
        """


rule hwolb_coverage_summary:
    """Reads, mean depth, breadth and depth ratios for every historical sample and genome."""
    input:
        summary = [hwolb_mosdepth_prefix(i, g) + ".mosdepth.summary.txt"
                   for i in HWOLB_SAMPLES for g in WOLB_GENOMES],
        thresholds = [hwolb_mosdepth_prefix(i, g) + ".thresholds.bed.gz"
                      for i in HWOLB_SAMPLES for g in WOLB_GENOMES],
        nreads = [hwolb_genome_bam(i, g) + ".nreads.txt"
                  for i in HWOLB_SAMPLES for g in WOLB_GENOMES],
    output:
        long = f"{HWOLB_SUMMARY_PREFIX}.coverage_long.tsv",
        wide = f"{HWOLB_SUMMARY_PREFIX}.coverage_wide.tsv",
    params:
        units = [("historical", i, g) for i in HWOLB_SAMPLES for g in WOLB_GENOMES],
        thresholds = HWOLB_THRESHOLDS,
        mapq = HWOLB_MAPQ,
    log:
        f"logs/wolbachia_screening/wolbachia_screen/summary/wolbachia_screen_historical.{WOLB_REF}.{HWOLB_ALN_TAG}.{HWOLB_COV_TAG}.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/wolbachia_screen_summary.py"
