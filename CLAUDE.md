# Lsinapis-vgMapping

Snakemake pipeline for population genomics of modern + historical *Leptidea
sinapis* specimens, mapped to a sequence variation graph. Built incrementally,
one new workflow stage per work session — see "Current status" below before
starting new work, and update it as stages are added.

## Running it

```bash
cd /mnt/sda/saad/WW_Trimmed_Reads_WWPaper/Lsinapis-vgMapping
snakemake -n -p        # dry run, full rendered shell commands
snakemake              # actual run
```

- No bare `snakemake` on `PATH` by default on this machine — use the
  `vg_mapping_smk_env` conda env (Snakemake 9.16.2) if it isn't already active.
- `profiles/default/config.yaml` is auto-detected from the repo root: sets
  `cores: 16`, `rerun-triggers: mtime` (edits to a rule alone do NOT trigger a
  rerun — force with `-R <rulename>`), and
  `software-deployment-method: [conda, apptainer]`.
- Background long runs: `nohup snakemake > snakemake_run.log 2>&1 &`.

## Layout

- `Snakefile` — loads `config.yaml`, builds `samples_df` from
  `modern_csv`/`historical_csv`, `include:`s every `workflow/rules/*.smk`, and
  assembles `get_final_targets()` as a numbered list of sections, one per
  analysis toggle (`run_<name>: TRUE/FALSE` in `config.yaml`). Each rule file
  builds its own `<NAME>_TARGETS` list; the Snakefile just extends into it
  when the toggle is on. Follow this pattern for new stages rather than
  inlining target logic in the Snakefile.
- `workflow/rules/*.smk` — one file per pipeline stage, numbered in
  dependency order: `1.1_mapping`, `1.2_subsampling`, `2a_call_genotypes_noTrans`,
  `2b_call_genotypes_rescaled`, `3_diversity_stats`, `4_relatedness`,
  `5_LD_pruning`, `6a_Strucure_angsdPCA` (typo in filename is intentional/
  established, don't "fix" it without renaming deliberately),
  `6b_Structure_NGadmix`, `7_FroH_bcftools`, `9a_ContemporaryNE_est`,
  `9b_ContemporaryNe_pedigree_stability`, `10a_Wolbachia_screen`,
  `10b_Wolbachia_screen_historical`, `10c_InStrain_Wolbachia_screen` (was
  10b until 2026-12-07). All `include:`d
  into one global namespace — later files freely reuse Python-level constants
  and functions from earlier ones (e.g. `REF_NAME`, `samples_df`,
  `KEEP_SAMPLES_REL`, `REL_TAG`, `PRUNE_TAG`).
- `workflow/envs/*.yaml` — one conda env per rule (or small group), pinned
  versions. Even coreutils-only rules (`grep`/`awk`/`cut`) skip `conda:`
  entirely rather than reusing an unrelated env — see
  `individual_heterozygosity` in `3_diversity_stats.smk`.
- `workflow/scripts/` — Python/R/bash scripts invoked via `script:`.
- `utilities/` — standalone helper scripts run by hand from the CLI, not
  wired into Snakemake (no rule, toggle or env). Includes
  `plot_pixy_modern_windows.R` (see session 2026-10-12 below).
- `workflow/schemas/config.schema.yaml` — JSON schema for `config.yaml`
  (every toggle + every `params: run_<name>` block). Not wired in: nothing
  calls `validate()` on it. Add the new toggle/params block here whenever a
  stage is added.
- `config.yaml` — one `run_<name>: TRUE/FALSE` toggle per stage under
  `# --- Analysis Toggles ---`, plus a `params: run_<name>: {...}` block per
  stage with defaults read via `.get()` (never hard `config["params"][...]`
  for new stage-specific params — keep old configs from breaking when a
  stage is added).

## Conventions worth knowing before adding a stage

- **Tag-chaining file names.** Each stage's output tag folds in every
  upstream tag plus its own params, so file names alone are provenance:
  `REL_TAG` (4_relatedness: bam_stage/site filter/bQ/mq/depth/minInd/maf/pval)
  → `LD_TAG` (adds `.maxkb{N}`) → `PRUNE_TAG` (adds `.prunebp{N}.minr2{N}`) →
  `PCA_TAG` (`excl-none` or `excl-<sorted-sample-ids>`, plus
  `.exclpop-<sorted-populations>` only when populations are excluded) → `ADMIX_TAG`
  (= `PRUNE_TAG.PCA_TAG`, K goes in the file name as `.K{kvalue}`). A new stage
  consuming an existing output should depend on the upstream tag/prefix
  variable directly (e.g. `PRUNE_TAG`), not re-derive or hardcode it. Log and benchmark files should also contain tags to they can be differentiated from different runs of the rule
- **conda: vs container:** default to `conda:` with a pinned bioconda/
  conda-forge env. Only reach for `container:` when the tool genuinely has no
  bioconda/conda-forge package (checked via `bioconda-recipes` GitHub
  listing, not just `mamba search` — search past cases: `ngsLD`,
  `prune_graph` and `evalAdmix` have neither). When a `container:` rule is added,
  `apptainer` must already be enabled in `profiles/default/config.yaml`
  (it is, as of `5_LD_pruning.smk`) — no further config needed as long as
  the container only touches paths under the repo working directory
  (apptainer auto-binds `$PWD`).
- **Validate real commands against real data before wiring into a rule.**
  The working pattern so far: build a small real slice of the actual
  upstream output (not synthetic data), run the tool's exact CLI by hand,
  confirm output shape/format, *then* write the rule and confirm with
  `snakemake -n -p` that the rendered command matches what was hand-tested.
  Don't re-litigate this for a tool already proven this way (e.g. don't
  re-pull/re-test the `ngsld` container for a new rule that reuses it).
- **Script rules** (`script:`) get their own conda env even if only stdlib
  is needed (see `workflow/envs/python.yaml`), for reproducibility
  consistency with every other rule — but avoid adding a dependency (e.g.
  pandas) an existing script doesn't need.
- **One top-level folder per workflow** (user, 2026-10-19: use for every
  new workflow). A workflow's results, logs and benchmarks all go under one
  folder named for the workflow, with the same subfolders in each:
  `results/<workflow>/<step>/...`, `logs/<workflow>/<step>/...`,
  `benchmarks/<workflow>/<step>/...`. 10a-10c are the model
  (`wolbachia_screening`, with `bwa_mapping/`, `wolbachia_screen/`,
  `bowtie2_mapping/`, `instrain_wolbachia/` inside). Older stages were not
  changed to fit it.

## Current status (update this section as stages land)

Built and wired into `Snakefile`/`config.yaml`, in dependency order:

1. `1.1_mapping.smk`, `1.2_subsampling.smk` — mapping to the variation graph
   + optional depth subsampling
2. `2a_call_genotypes_noTrans.smk`, `2b_call_genotypes_rescaled.smk` —
   bcftools-based genotyping (two parallel workflows: no-transitions vs.
   mapDamage-rescaled)
3. `3_diversity_stats.smk` — per-sample heterozygosity + pixy pi/dxy/Fst
4. `4_relatedness.smk` — one ANGSD beagle file for all samples
   (`gl_model: GATK`, dedup or rescaled BAM stage), then ngsRelate
   (IBSrelate/SFS) for pairwise R0/R1/KING
5. `5_LD_pruning.smk` — ngsLD (container) → prune_graph (local binary, path
   in `params.run_ld_estimation.prune_graph`) → `prune_beagle.py` →
   LD-pruned, unlinked-SNP beagle file
6. `6a_Strucure_angsdPCA.smk` — drops `params.run_pca.exclude_samples`, then
   every remaining individual of `params.run_pca.exclude_populations`
   (membership from `params.run_pca.poplist`, default `Pops.txt`), from
   the pruned beagle, then PCAngsd
7. `6b_Structure_NGadmix.smk` — NGSadmix for K = 1..`params.run_admixture.max_k`
   on `pca_exclude_beagle`'s output (same samples as the PCA), replicated to
   convergence by `ngsadmix.sh` (from PopGLen; NGSadmix is in
   `workflow/envs/angsd.yaml`), then `plot_admix.R` (plot + convergence summary
   with best-fit K = highest converged K), evalAdmix 0.961 (container) and
   `plot_evaladmix.R` per K. Tested end-to-end on a real slice (every 50th
   site of the relatedness beagle, K = 1-3) via a scratch Snakefile that
   `include:`s the rule file. The real pruned beagle now exists (see below)
   and `run_admixture` is TRUE in `config.yaml`.
8. `7_FroH_bcftools.smk` — `bcftools roh` (`-G30 --ignore-homref --AF-dflt 0.4
   -M <rec_rate> -O r`, settings from zjnolen/polyommatini-temporal-genomics
   `bcftools_roh.smk`) on the biallelic BCFs, for every `params.run_roh`
   dataset (notrans/rescaled) × call type (indCall/jointCall) × every
   `run_genotyping.maxMissing` value. Output is regions only (`RG` lines) in
   `results/roh/{dataset}/`. Hand-tested on the four real notrans jointCall
   BCFs (seconds each; 60 samples); not yet run through Snakemake because the
   repo was locked by the LD run. `rec_rate: "1e-8"` is bcftools' default, not
   a *L. sinapis* estimate. bcftools' "lines total/processed" log line looks
   low (about 11%) because with `--ignore-homref` it counts one sample's
   non-hom-ref sites; that is expected, not a filter problem.

9. `9a_ContemporaryNE_est.smk` (`run_contemporary_ne`, FALSE in
   `config.yaml` until the user starts it) — from a multi-sample VCF named
   in `params.run_contemporary_ne.vcf` (one path or a list; modern and/or
   historical samples): per population in `populations` (membership from
   `poplist`, default `Pops_GTS.txt`) and per `maxMissing` value, a
   population VCF (samples present in the VCF, optionally genotypes with
   FORMAT/DP < `minDP` set to missing, tags recomputed, biallelic
   SNPs, `F_MISSING <= x` within the population, `MAC >= 2`, so singletons
   and sites monomorphic in the population are gone) + bcftools stats; then
   GONE2 and currentNe2 (local binaries, paths in config, no conda), each
   with and without `-x`, same `-r` (`rec_rate`, cM/Mb); `plot_gone2_ne.R`
   (env `r_ne_plot.yaml`) plots both GONE2 Ne trajectories per population
   VCF. Results under `results/contemporary_ne/<vcf name>/{population_vcfs,
   gone2,currentne2}/`, vcf name = file name without `.vcf.gz`/`.vcf`/`.bcf`,
   which also starts every file name (logs/benchmarks likewise). File stem
   `<vcf>.<pop>[.minDP<N>].fmiss<x>.mac2`, then `.gone2.r<rate>.S<seed>.<x|nox>` or
   `.currentne2.r<rate>.<x|nox>`. Real-repo dry run with the toggle on: 96
   jobs, all new. Tested end-to-end (scratch Snakefile defining
   `POPLIST_NT` and including only this file) on chromosomes 1, 4, 5 of
   the 2a notrans jointCall biallelic BCF (567,994 SNPs), Kaz + Dev,
   maxMissing 0.1/0.2: 27 jobs; population VCFs 64,285-158,772 SNPs; GONE2
   -x gave no estimate for Dev (6 samples) and the plot says so; currentNe2
   nox Ne 26.5-35.2 (Dev), 565-566 (Kaz), -x no estimate for any. Not run
   on the real data yet. (Built as `9_ContemporaryNE_est.smk`, renamed to 9a
   the same day at the user's request.)
10. `9b_ContemporaryNe_pedigree_stability.smk` (`run_ne_stability`, FALSE)
   — stability of GONE2/currentNe2 to sample size and composition. One
   population's VCF (`params.run_ne_stability.vcf`, e.g. a 9a population
   VCF); GONE2 and currentNe2 on the full set of `n_max` individuals and on
   every subset of `n_min..n_max` individuals (all combinations), all with
   `-x` or all without (`x`), same `rec_rate` and GONE2 seed. Each job
   writes its subset VCF (samples, then `MAC >= 2` again; missingness not
   re-filtered) into its own `tmp.*` folder, so the rules use the bcftools
   env with the local binaries. Subsets named `n<size>.c<number>`
   (itertools.combinations over sorted sample names, widths fixed by
   `n_max`, so changing `n_min` reuses runs), listed in
   `<vcf>.n<min>-<max>.subsets.tsv`. Plots (`plot_ne_stability_gone2.R`:
   one PDF per subset size below n_max, `<vcf>.n<size>.<gone2 tag>.
   Ne_trajectories.pdf`, full-set trajectory dark navy on top of every
   subset of that size in light blue — user's layout, 2026-10-26, replacing
   a single all-sizes plot; each depends only on its own size's GONE2 runs,
   so plots appear as sizes finish and don't change with n_min; only an
   n_max plot of the full set when n_min = n_max;
   `plot_ne_stability_currentne2.R`: Ne vs n,
   linear regression with equation/R²/p, one panel per currentNe2 estimate
   type) and a table of all currentNe2 estimates. Results under
   `results/contemporary_ne_stability/<vcf name>/{gone2,currentne2,plots}/`.
   The VCF's sample names are read at parse time (gzip header read, also
   for BCF), so the VCF must exist before the toggle is on (clear error
   otherwise); `n_max` must equal its sample count, `n_min >= 3`.
   C(n_max, n) subsets of each size n, n = n_min..n_max (n_max 11, Nth:
   1, 11, 55, 165, 330, 462 for n = 11..6, 1024 in total with n_min 6;
   checked against the rule's enumeration, all unique). An earlier config
   comment gave cumulative totals for n_max 10 (e.g. 638 for n_min 5),
   which the user read as a per-step count; it now gives per-size counts. Tested end-to-end (scratch Snakefile including
   only this file) on the 9a test's Dev `fmiss0.2` VCF (6 samples, 103,183
   SNPs on chromosomes 1, 4, 5), n_min 4, nox: 22 subsets, 48 jobs, every
   subset with GONE2 and currentNe2 estimates; the full set reproduces 9a's
   currentNe2 Ne (26.53). On so little data the subsets scatter widely
   (whole-genome Ne 15-77 at n 4-5; one between-chromosomes estimate 3,148,
   90% CI 62-160,597), so no regression signal (R² 0.004). Regression
   equations go in the facet strips: as text inside the panel they hid
   points. Not run on real data yet.
11. `10a_Wolbachia_screen.smk` (`run_wolbachia_screen`, TRUE; run on the
   real data, coverage tables dated 2026-10-28) — the nuclear reference +
   mtDNA + Wolbachia FASTAs (top-level `mtdna_fasta` / `wolbachia_fasta`) concatenated into
   `results/wolbachia_screening/bwa_mapping/reference/{REF_NAME}_mtWolb.fa`
   (+ `.stb` and one BED per genome), then modern samples (paired-end)
   mapped with bwa mem → merge lanes per index → Picard MarkDuplicates →
   merge indices → clipOverlap
   (`results/wolbachia_screening/bwa_mapping/{source}/`), split by genome at
   MAPQ ≥ `mapq` (`results/wolbachia_screening/wolbachia_screen/bams/`),
   mosdepth per genome, and a long + wide table of reads / mean depth /
   breadth / depth ratios
   (`results/wolbachia_screening/wolbachia_screen/wolbachia_screen.*.coverage_{long,wide}.tsv`).
   No infection call. Tested end-to-end on a slice (see session 2026-10-19).
12. `10b_Wolbachia_screen_historical.smk` (`run_wolbachia_screen_historical`,
   FALSE until the user starts it) — 10a for the historical samples: the
   merged reads (fq1) of each run mapped with `bwa aln -l 16500 -n 0.01 -o 2`
   + `bwa samse` to 10a's competitive reference → merge lanes per index →
   DeDup `-m -u` + sort (as `deduplicate_historical` in 1.1) → merge
   indices (`results/wolbachia_screening/bwa_mapping/historical/`, BAM
   kept), then the same split by genome at MAPQ ≥ `mapq`, mosdepth and
   summary script as 10a (`wolbachia_screen/{bams,mosdepth}/historical/`,
   `wolbachia_screen/wolbachia_screen_historical.*.coverage_{long,wide}.tsv`).
   File names carry `.aln.l<seed>.n<diff>.o<gaps>` after `{REF_NAME}_mtWolb`.
   Uses 10a's `wolb_concat_reference` / `bwa_index_reference` rules and
   `WOLB_REF`, `BWA_REF_DIR`, `WOLB_GENOMES`, `WOLB_MTDNA_FA`,
   `WOLB_WOLBACHIA_FA`, so 10a must be included before it, but
   `run_wolbachia_screen` can be FALSE. No damage handling (see session
   2026-12-07). Tested end-to-end on a slice; real-repo dry run with the
   toggle on: 158 jobs, all 10b (30 runs, 14 samples × 3 genomes).
13. `10c_InStrain_Wolbachia_screen.smk` (`run_instrain_wolbachia`, FALSE;
   was `10b_InStrain_Wolbachia_screen.smk` until 2026-12-07) —
   the user's spec: per sample, all paired-end runs (every lane and index)
   in one bowtie2 call to nuclear + mtDNA + Wolbachia (its own copy,
   `results/wolbachia_screening/bowtie2_mapping/reference/{REF_NAME}_mtWolb.fa`),
   duplicates removed (Picard), then `inStrain profile <bam> <wolbachia.fa>
   -g <prodigal genes.fna> --min_mapq 2` against the Wolbachia FASTA only;
   all samples' `genome_info` tables in
   `results/wolbachia_screening/instrain_wolbachia/instrain.*.genome_info.tsv`. Mapping FASTA,
   profile FASTA, `.stb` and genes file can be swapped in
   `params.run_instrain_wolbachia` (e.g. other microbial genomes). Tested
   end-to-end on the same slice (2 modern samples).
   - 10a and 10c (then called 10b) are independent (user's requirement,
     2026-10-19): neither uses a rule, constant or function of the other, and
     each runs or can be `include:`d alone. Shared inputs live outside both:
     `mtdna_fasta` / `wolbachia_fasta` (top-level config, Reference Files)
     and `samples_df`. Each builds its own concatenated FASTA with the same
     script (`concat_screen_reference.py`), so with both on it is built
     twice. Checked with scratch Snakefiles including 10a only, 10c only
     (also run end-to-end) and both. The new 10b is not independent of 10a
     (it needs the same reference so modern and historical BAMs can be
     combined for the trees); 10c uses nothing from 10b either.
   - All 10a-10c results are under `results/wolbachia_screening/`, and
     their logs and benchmarks under `logs/wolbachia_screening/` and
     `benchmarks/wolbachia_screening/` (user, 2026-10-19), each with the
     same subfolders as before (`bwa_mapping`, `wolbachia_screen`,
     `bowtie2_mapping`, `instrain_wolbachia`).

**Session 2026-12-07 (stage 10b historical screen, 10b → 10c rename):**
- User's request: a historical counterpart of 10a with bwa aln (merged,
  short, damaged reads), named `10b_Wolbachia_screen_historical`; the
  inStrain file became 10c ("not clear whether 10c will actually be run").
  Trees from 10a + 10b, with the transition handling of the modern BAMs, go
  in a separate workflow next session.
- Transitions are not handled in 10b: depth and breadth do not depend on
  base identity, and bwa aln has no transition-blind mode. Seeding off and
  `-n 0.01` are what make it damage-tolerant.
- bwa aln speed, 200k OX20 reads, full competitive reference, 16 threads,
  index in page cache: `-l 16500` 107 s, `-l 1024` 106 s (the same thing
  for reads < 1024 bp), `-l 32` 8 s. On OX20 L2, `-l 32` mapped 182,398
  vs 185,058 reads and 101,611 vs 102,213 at MAPQ ≥ 30; Wolbachia MAPQ ≥ 30
  33 in both. Historical fastqs total about 66 GB gz, about 2.2 billion
  reads (about 29 bytes per read gz), so about 13 days at 16 threads with
  `-l 16500` vs about 1 day with `-l 32`. For comparison, the 1.1 vg
  mapping of the historical runs took about 180 h in total (benchmarks).
  Default left at 16500 (standard aDNA setting); the user's call.
- Historical reads: min length 31, mean 59 (first 100k of NHM087 L1), so
  no extra length filter. About 92% of the OX20 slice mapped.
- bwa aln MAPQ on the slice: 37 (unique), 1-25, or 0; nothing from 26 to 36.
- DeDup 0.12.8 keeps unmapped reads and runs fine with them in the BAM;
  `-u` means "unsorted output" (hence the sort after it), not unmapped.
  OX20 slice (2 lanes): 4,256 of 400,000 reads removed (1.4%).
- `historical_samples.tsv` has the same space-instead-of-tab problem as the
  modern sheet: `NHM096 01_L3` has `NA   22C5Y3LT3_L3_01` as fq2 (so fq2 is
  not "unknown" and rgGroup_ID is `novoseq`), and some rows have the
  platform after a space. 10b maps fq1 only (like `map_historical`), so it
  is harmless: that run's RG ID is `NHM096_novoseq`, PL `ILLUMINA`. The
  sheet was not edited.
- **NUMTs (found while testing, affects 10a too):** most mtDNA reads have
  low MAPQ in the competitive mapping. In 10a's M4 clipped BAM (first 200k
  mt reads) 72k have MAPQ 0, 120k MAPQ 1-29 and 8k MAPQ ≥ 30; XA hits are
  mostly on chromosome 17 (about 4.66 Mb), also 8, 15, 21 and 29. M4's mt
  depth at MAPQ ≥ 30 per kb ranges from 0 (14-16 kb) to about 3,000,
  against 5,000-10,000 without the MAPQ filter, which is why 10a's mtDNA
  breadth_1x is only 0.35-0.62. Historical slice: 5-6 mt reads at MAPQ ≥ 30
  of 128 mapped (103 at MAPQ 0). The 10a/10b mtDNA BAMs at q30 are
  therefore too patchy for a mitogenome consensus; the tree workflow needs
  another way (e.g. mt reads at any MAPQ, or mapping to the mtDNA alone).
  Not changed in 10a/10b. No remapping needed for a lower MAPQ: the
  per-sample BAMs before the split (10a clipped, 10b merged.dedup.merged)
  are kept with every read. mtDNA breadth_1x from the 10a clipped BAMs,
  MAPQ ≥ 30 / 20 / 1 / 0: M4 0.623 / 0.819 / 0.824 / 0.999 (mean depth
  1,044 / 3,143 / 3,420 / 7,514); LsSwe2 0.496 / 0.767 / 0.776 / 0.999
  (29 / 112 / 125 / 270). About 18-22% of the mtDNA is covered only by
  MAPQ-0 reads (an identical nuclear copy), so only MAPQ 0 gives the whole
  mitogenome; lowest 1-kb mean depth at MAPQ 0: 3,123 (M4), 94 (LsSwe2).
  The user suggested ignoring the low-coverage regions instead; checked,
  they are not a few fixed regions: depth < 3 at MAPQ ≥ 1 over 3.0 kb (M4,
  4 stretches) to 7.9 kb (LsKaz1, 13 stretches), always including about
  13.4-16.0 kb. Positions with depth ≥ 3 in all 47 modern samples: 42.5% of
  the mtDNA at MAPQ ≥ 1, 40.7% at ≥ 20, 21.2% at ≥ 30, so a shared mask
  would drop more than half the mitogenome. In those stretches 74-84% (M4)
  and 98-99.6% (LsKaz1, LsSpa1) of reads are MAPQ 0, with XA hits of NM 0
  on chr 17 (about 4,657 kb) and chr 8 (about 7,593 kb): identical copies,
  and they are taking mtDNA reads (chr17 copy 2,189x in M4, 96x in LsKaz1).
  Samples differ mainly through read length (M4 150 bp; Kaz/Spa 111 bp
  mean) and mtDNA depth, not divergence, so historical reads (about 59 bp)
  should be worse. Suggested for the tree workflow: MAPQ 0 on the mtDNA
  contig + a majority-frequency consensus (nuclear-copy reads are about
  nuclear depth, a few % of mtDNA depth); check the historical
  mtDNA/nuclear depth ratio once 10b has run.
- Variable sites for the trees (user's question), 12 random modern samples
  (seed 1: LsKaz4/6/7/8, LsSpa3/6, LsSwe4/8, M1, M2, M4, M10), bcftools
  mpileup -Q 20 -I, a base per sample at depth ≥ 10 (mtDNA) / ≥ 5
  (Wolbachia) with ≥ 80% of reads agreeing. mtDNA (MAPQ ≥ 0, clipped
  BAMs): 14,376 of 15,959 positions called in all 12; 45 variable sites
  (42 transitions, 3 transversions), parsimony-informative 19 Ts, 0 Tv;
  14 more Ts with missing data; 10 haplotypes in 12 samples, 4 with
  transversions only; only 7 sites with a mixed (< 80%) sample, so MAPQ 0
  brings in little nuclear-copy noise. A transversion-only mtDNA tree is
  not workable. Wolbachia (10a q30 BAMs, the 8 infected samples ≥ 5x;
  LsSwe8 at about 4x left out): 1,224,098 of 1,438,040 positions called in
  all; 84 variable sites (53 Ts, 31 Tv), informative 20 Ts, 11 Tv; 6
  haplotypes (5 with Tv only); variable sites spread over 57 10-kb
  windows. 1,107 sites with a mixed sample, half in 4 windows (contig
  NZ_CAMXBO010000002.1 20-80 kb, NZ_CAMXBO010000004.1 30-40 kb), 471 mixed
  in all 8 samples: repeats collapsed in the reference, to be masked.
  Modern infection (10a table): 40 of 47 with Wolbachia breadth_1x
  0.76-0.89; uninfected LsKaz1/3/4/6, LsSwe4/7, M7. Scratch script:
  `snp_summary.py` (not kept in the repo).
- Test: scratch Snakefile including 10a + 10b, 10a's reference symlinked in
  (created .fa first, index files 2 s later, so bwa index was not rerun),
  200k reads each of OX20 L2, OX20 L3, NHM090 L3: 23 jobs, about 3 min.
  OX20: 200,324 nuclear, 5 mt, 67 Wolbachia reads at MAPQ ≥ 30; NHM090:
  99,121 / 6 / 0.

**Session 2026-12-03 (9a/9b fix):** currentNe2 is now built with MAXLOCI
3,000,000 (user, 2026-10-29). It still segfaulted (exit 139, right after
"Measuring d²") on Swe `minDP8.fmiss0.2` (2,577,989 loci): `int
valid_idx[contaloc2]` (currentne2.cpp:1682) is a stack array of 4 bytes per
locus read, over the 8 MB default stack above about 2.09M loci; `-s` does not
shrink it. `cne_currentne2` and `nes_currentne2` now run `ulimit -s unlimited`
first (hard limit here is unlimited). Reproduced by hand: default stack
crashes, 64 MB stack ran past that point (not run to completion). The user
had set `-s 2000000` in `gone2_extra`/`currentne2_extra`; not needed for
currentNe2 with MAXLOCI 3M, and for GONE2 `-x` it replaces the default
20,000 SNPs (lib/console.cpp:258), so -x runs differ from earlier ones.

**Session 2026-10-26 (stages 9a, 9b), things not obvious from the code:**
- The user named 9b `9b_ConctemporaryNe_pedigree_stability`; Claude read
  "Conctemporary" as a typo and used `ContemporaryNe`.
- A first design, `9a_ModernVCFs_for_Ne` (a new modern-only joint call
  with transitions kept), was built and deleted the same day at the user's
  request; the user wants Ne from a VCF they choose instead.
- Installed binaries (user, 2026-10-26): GONE2 v3.0 (Jul 2026) at
  `/mnt/sda/saad/tools/GONE2/gone2`, currentNe2 v2.0 at
  `/mnt/sda/saad/tools/currentNe2/currentne2`; both compiled with
  MAXLOCI 2,000,000, MAXIND 2000, MAXCROMO 1000, and both stop with
  "Reached max number of loci" past that. Not in bioconda, so no conda env.
- Both read only an uncompressed file whose name ends in `.vcf`, both
  default to 64 threads (so `-t` is always set), `-r` is in cM/Mb.
  Their VCF readers need FORMAT to start with GT, read `./.` as missing,
  skip sites with ALT `.`, stop on alleles other than A/C/G/T (so
  multiallelic `A,G` is fatal), and count AC=0 sites towards MAXLOCI.
  GONE2 and currentNe2 both drop SNPs with >= 20% missing by themselves.
- currentNe2 writes `<input>_currentNe2_progress.tmp` next to its input
  (the -x and nox jobs on one VCF would collide), and its `-q` (not in the
  help) suppresses the output file entirely. GONE2 writes
  `<-o>_GONE_progress.tmp` and `<-o>_d2.txt` while running. Hence each job
  decompresses the VCF into its own `tmp.*` folder in the step directory.
- GONE2 `-x` subsamples to 20,000 SNPs by default and writes
  `_GONE2_mix_{Ne,d2,STATS}` (Ne column `N_T`; without -x `Ne_diploids`);
  its STATS gives the number of subpopulations, Fst and migration rate.
  When -x does not converge it writes only STATS ("NOT ESTIMATED") and
  exits 0; when there are too few recombination bins it exits 1 with only
  STATS. The rule treats both as "no estimate" (header-only Ne/d2, note in
  the log); only a missing STATS fails the job. currentNe2 -x that cannot
  estimate ("LD is smaller for linked than for unlinked markers") still
  exits 0 and writes its report. GONE2 runs differ without `-S`
  (`gone2_seed`, default 1); the result also depends on the thread count.
- `rec_rate: 7.4` cM/Mb in the config is `run_roh`'s 7.4e-8 per bp
  converted, not a separate estimate.
- 9a `minDP` (user's request, added after the user had started 9a runs):
  default 0 = off, and `.minDP<N>` goes into the file names only when set,
  so names and outputs from before the option are unchanged. The depth
  filter runs before fill-tags and the missingness filter, so removed
  genotypes count as missing. It is only stricter than the genotyping
  filter above that filter's minimum (the 2a/2b BCFs are dp6-30). On Dev,
  chromosome 47 of the rescaled jointCall biallelic BCF, maxMissing 0.0:
  15,189 SNPs without, 1,540 with minDP 10 (7,062 at maxMissing 0.2).
- Full-genome test, Kaz (10 samples) from the 2a notrans jointCall
  biallelic `fmiss0.2` VCF, `F_MISSING <= 0.2` in Kaz, MAC >= 2: 417,773
  SNPs, 45 chromosomes, 8 threads each. GONE2 nox 49 s / 4 GB, GONE2 -x
  5.4 min (3 subpopulations, Fst 0.030, migration 0.0039), currentNe2 about
  14 min / 50 MB each mode; currentNe2 nox Ne 280 (90% CI 93-842), -x no
  estimate. Sites monomorphic within a population are common after a
  split, hence MAC >= 2 (the user asked for singletons to be removed;
  Claude also removed monomorphic sites, which carry no LD information and
  count towards MAXLOCI).
- Later the same day the user stopped a 9a run and asked for only
  singletons to be removed. Claude switched 9a and 9b to `MAC != 1`
  (monomorphic sites kept, tag `.noSingletons`); after the findings below
  the user chose to go back to `MAC >= 2` / `.mac2`, so the code is as
  before. MAC >= 2 already kept doubletons; the only sites it removes beyond
  singletons are monomorphic ones. Findings, rescaled jointCall biallelic
  BCF (8,744,030 SNPs, 60 samples), maxMissing 0.0, sites kept per
  population, MAC >= 2 -> MAC != 1:
  minDP 0: Dev 987,109 -> 4,567,652; Kaz 1,288,211 -> 3,930,930; Nth
  1,098,661 -> 4,378,689; Spa 312,998 -> 825,695; Swe 2,016,913 ->
  5,190,951. minDP 8: Dev 446,595 -> 2,050,110; Kaz 502,037 -> 1,516,851;
  Nth 469,765 -> 1,863,676; Spa 22,818 -> 59,372; Swe 1,371,085 ->
  3,530,649. Past 2,000,000 both binaries print "Reached max number of
  loci (2000000)" and exit 1 with no output (checked on Swe, minDP 0,
  MAC >= 2), so 9a's GONE2 job fails (no STATS). Both programs drop
  monomorphic sites themselves ("SNPs included in the analysis (only
  polymorphic ...)"): on Dev, chromosomes 1, 4, 5, minDP 8 (55,944 vs
  260,425 sites), GONE2 nox Ne and d2 were identical, currentNe2 nox
  between-chromosome Ne identical (19.20), whole-genome Ne 36.54 -> 35.38,
  because the extra sites widen each chromosome's first-to-last-marker span,
  which sets the genome size in Morgans (3.73 -> 3.74). currentNe2 took 3x
  as long. Still open: Swe at minDP 0 (2,016,913 SNPs with MAC >= 2) is
  over MAXLOCI, so its GONE2/currentNe2 jobs fail unless minDP is raised
  or the binaries are recompiled with a larger MAXLOCI.

**Session 2026-10-19 (stages 10a, 10b; "10b" in this section is the inStrain screen, now 10c), things not obvious from the code:**
- The user wants three separate workflows: the bwa/mosdepth screen (10a),
  the inStrain screen (10b), both modern only for now, and later
  the consensus/tree workflow, which must work for modern AND historical
  samples. The user named the files 10a/10b (first written as 8a); they
  wrote "scrreen" for 10b, Claude used "screen".
- The bwa rules (`bwa_*`) take any reference by name: `{cref}` is looked up
  in `BWA_REFS`, and the FASTA must sit at `BWA_REF_DIR/{cref}.fa`. Only the
  screen's reference uses them now (10b maps with bowtie2).
- Header checks are in `concat_screen_reference.py`: every mtDNA header must
  contain "mitochondri", every Wolbachia header "wolbachia" (case ignored),
  no nuclear header either word, contig names unique. The mtDNA contig name
  is `ENA|FR990201|FR990201.1` (pipes are fine for bwa/samtools/mosdepth).
- Library design (user, 2026-10-19): the lanes of one index are the same
  PCR library, so duplicates are removed after merging lanes; different
  indices are different PCR libraries, so there is no dedup after merging
  indices.
- 10a read group `LB` is `{sample}_{index}`, matching that design. 1.1 sets
  `LB` to the lane at mapping (`get_rg_string`), and Picard groups by `LB`,
  not by file, so `deduplicate_modern` removed duplicates within each lane
  only (the 1.1 Picard metrics list `L1`/`L2` as separate libraries for the
  29 two-lane modern samples; the other 18 have one lane).
- Fixed in 1.1 (2026-10-19, user's request) by `modern_dedup_libraries`,
  between `merge_sample_indices` and `modern_clip_overlap`, modern only:
  `samtools reheader` sets every read group's `LB` to `{sample}_{index}`
  (RG IDs rebuilt from the sample sheet with `get_rg_string`; all 76 existing
  RG IDs matched), then Picard MarkDuplicates again. Its output is temp();
  the clipped BAM keeps its name, so no downstream path changed (the clipped
  name does not show the extra step). `get_rg_string` and the mapping rules
  were not changed, so the mapping params don't change.
  - Because the new intermediate is temp(), a plain `snakemake` sees the
    existing clipped BAMs as up to date ("Nothing to be done"). The rerun is
    opt-in: `snakemake -R modern_dedup_libraries`, which dry-runs to 494 jobs:
    47 × (dedup, clip, clipped stats/depth/qualimap, individual calls), M1-M4
    subsampling, joint calls/merges, and everything downstream including
    ngsLD (43 h, 716 GB). No historical per-sample job is scheduled.
  - Real effect is tiny: on chromosome 47 (pairs with both mates on it),
    LsKaz10 (HiSeq, 2 lanes, 1.7% within-lane duplication) lost 71 of
    439,294 pairs (0.016%), M11 (NovaSeq, 2 lanes, 27-29% within-lane) 277
    of 445,390 (0.06%). Control: MarkDuplicates on the same slice without
    the relabel removed 0. The earlier 207,446 vs 148,590 comparison came
    from a slice of the first reads of each lane and was not representative.
    Whether to rerun is the user's call (not run as of 2026-10-19).
- 10b maps all runs of a sample in one bowtie2 call (user's spec), so it has
  one read group per sample and dedups across indices too, which goes
  against the design above. No effect now (every modern sample has a single
  index, `01`); for multi-index samples (e.g. historical) it would need one
  bowtie2 call per index.
- 34 rows of `modern_samples.tsv` have a space instead of a tab between
  `rgGroup_ID` and `platform` (e.g. `C80HPANXX_L1_01 hiseq2000`), so their
  RG ID contains the platform and PL is missing (`unknown` in the vg BAMs,
  `ILLUMINA` in 10a). Harmless (IDs stay unique); the sheet was not edited.
- mosdepth's summary `total` row only covers contigs that had reads, and
  `regions.bed.gz` rounds the mean to 2 decimals, so the summary script
  computes depth as Σ per-contig `bases` / genome length (from the
  thresholds file, which lists every contig) instead.
- Real-repo dry runs: 10a alone 550 jobs, 10b alone 146 (no 10a job),
  both 695 (47 modern samples, 76 runs). The 10a clipped BAM and the
  per-genome BAMs are kept (the tree workflow will read the mtDNA/Wolbachia
  ones); the 10b deduplicated BAM is kept (inStrain input).
- Envs: `bwa.yaml` (bwa 0.7.19, samtools 1.21), `mosdepth.yaml` (0.3.14),
  `bowtie2.yaml` (2.5.5, samtools 1.21), `prodigal.yaml` (2.6.3),
  `instrain.yaml` (inStrain 1.10.0). inStrain needs the `defaults`
  channel: with conda-forge + bioconda only, the solve ran about 40 min
  without finishing; with `-c conda-forge -c bioconda -c defaults` (the
  user's suggestion) it solved in 2.5 min (python 3.8). The env has no
  samtools; inStrain reads the BAMs through pysam, and `is_dedup` indexes
  them first.
- inStrain `--min_mapq` is strict (MAPQ > value) and applies to either read
  of a pair. Without `-s` every contig is one genome, `all_scaffolds`.
- inStrain writes the 30 `genome_info` columns in a different order from
  run to run (seen between samples of one run), so
  `instrain_genome_info_summary.py` matches columns by name; matching by
  position failed on the second test run.
- No blanks (negative controls) exist for the modern samples; blanks only
  apply to historical samples (user, 2026-10-19). Blank / single-end support
  was written for 10a/10b and then removed at the user's request; both
  screens map paired-end modern reads only and stop with an error on a run
  without fq2. Blanks belong with the historical samples, if those are added.
- Hand test, LsKaz10 slice (3M pairs, slice reference): inStrain on the
  Wolbachia FASTA gave coverage 2.60x, breadth 0.821, breadth_expected
  0.899; 10a's mosdepth on the same reads (bwa) gave 2.69x, 0.824 at 1x.
  bowtie2 end-to-end aligned 26% of the slice reads, bwa mem 53-58% (bwa
  soft-clips reads from chromosomes missing from the slice into it).

**Session 2026-10-05 (stage 6b), things not obvious from the code:**
- `ngsadmix.sh` differs from upstream PopGLen by one line: its last line
  redirected to `"$snakemake_log[0]"`, which writes the log to a file
  literally named `<log>[0]`; now `"${snakemake_log[0]}"`. It also hardcodes
  "top 3" for convergence, so `conv` is fixed at 3 in the rule file
  (`ADMIX_CONV`), not a config option.
- `plot_admix.R` differs from upstream: `(6/45)*length()` crash for >50
  samples fixed, works for a single K, adds `bestLike`/`bestK` columns to the
  convergence summary. `plot_evaladmix.R` is upstream plus row-count checks
  and `dev.off()`; it needs `/usr/local/bin/visFuns.R` from the evalAdmix
  container, so its rule uses `container:` too.
- Admixture plots take populations from `Pops.txt` (all 61 samples), not
  the `Pops_GTS.txt` pixy uses (lacks `NHM091`).
- NGSadmix applies its own `-minMaf 0.05` after samples are excluded
  (45,894 → 45,188 sites on the test slice); evalAdmix applies the same
  filter, so the `.fopt.gz` and beagle stay consistent without extra flags.
- `workflow/envs/r_admix.yaml` and the evalAdmix image are already built
  under `.snakemake/` (the test used the repo's conda/apptainer prefixes).
- Testing pattern while the repo is locked by a running job: a scratch
  directory with a small Snakefile that stubs the upstream constants
  (`REF_NAME`, `PRUNE_TAG`, `PCA_TAG`, `KEEP_SAMPLES_REL`,
  `PCA_KEEP_SAMPLES`, `samples_df`) and `include:`s the one rule file,
  run with `--conda-prefix`/`--apptainer-prefix` pointing at the repo's
  `.snakemake/`.
- Test timing, 45,894 sites × 59 individuals, 4 threads, busy machine: 20
  replicates took under 1 min at K=1, about 7 min at K=2, about 10 min at
  K=3; all three converged at 20 replicates.

**Session 2026-10-12 (pixy window plots, no new pipeline stage):**
- `utilities/plot_pixy_modern_windows.R <pixy_dir> [out_prefix] [modern_pops]
  [min_sites] [min_snps]` reads `pixy_fst.txt`, `pixy_dxy.txt` and
  `pixy_pi.txt` from one pixy output folder and writes
  `<out_prefix>_{fst,dxy,pi}.pdf` (default prefix
  `<pixy_dir>/pixy_modern_windows`). Each PDF is one page: the statistic
  against genomic windows (chromosomes end to end, every other one on a grey
  band, line at y = 0), with one stacked panel per modern pair (Fst, dxy) or
  modern population (pi). Arguments are positional.
- "Modern" is a hardcoded default, `Spa,Kaz,Swe,Nth,Dev` (everything except
  `NthH`/`DevH`), which is also the panel order; the y-axis range is computed
  from the populations passed, so plots of different population sets are not
  on the same scale. Each statistic has its own y-range. pi's axis is cut at
  the 99.9th percentile of the plotted pi windows (0.0112 on `fmiss0.2`), and
  the windows above it (53 of 52,550) are drawn as triangles at the top edge;
  the user asked for the pi panels to use more of their height and accepted
  pi and dxy not sharing an axis. dxy is not cut.
- Default filters: dxy/pi windows need `no_sites >= 100` (`min_sites`), Fst
  windows need `no_snps >= 10` (`min_snps`; pixy's Fst table has no
  `no_sites`). Without them a few near-empty windows dominate: pi/dxy reach
  about 0.11 against a median of 0.004-0.005, and Fst from under 10 SNPs is
  mostly noise. On `fmiss0.2` modern windows this drops 460 of 105,560 (dxy),
  230 of 52,780 (pi) and 848 of 105,312 (Fst). The cutoffs are judgement
  calls, not derived from anything.
- The plot has no jitter. Negative Fst values are real (Hudson estimator):
  about 3% of plotted modern-pair windows, 24% for Kaz vs Swe.
- The user wanted per-window genome scans from the windowed tables, not a
  summary of the `pixy_*_genomewide.tsv` files (those come from
  `workflow/scripts/pixy_genomewide_bootstrap.R`, run by hand, and exist only
  for `fmiss0.1` and `fmiss0.2`).
- The script needs only `ggplot2` and is written to also run on the system R
  (`/usr/bin/Rscript`, R 4.5.2 with ggplot2 3.3.6): it uses `size` rather
  than `linewidth` and base `pdf()` rather than `ggsave()`, whose PNG device
  fails there with "Graphics API version mismatch". The pixy data has 45
  chromosomes: 1 and 4-47 (no 2 or 3).
- Only tested with output to a scratch directory; no plots have been written
  under `results/` by Claude.

**Real data facts** (2026-09-21 relatedness run, `bam_stage: dedup`): 61
samples, 2,294,746 genome-wide SNP sites. Chromosome names are plain
integers.

**Full-genome LD run:** `ngsld_estimate` with `max_kb_dist: 4000` took 43 h
and wrote a 716 GB `.ld.gz`. `ngsld_prune` with the containerised
`prune_graph` (50 kb / r2 0.1) ran 5+ days without finishing. Resolved (user,
reported 2026-10-12) by switching to a local build of a recent `prune_graph`
(`/mnt/sda/saad/tools/prune_graph/target/release/prune_graph`, set in
`config.yaml`); the pruned beagle in `results/ld/` is dated 2026-10-08 and
`results/structure/{pca,ngsadmix}` have output.

**Next planned stages** (plan as of 2026-10-19):

1. **User's plan (2026-10-19):** rerun the pipeline with the 1.1 fix
   (`snakemake -R modern_dedup_libraries`), then run 10a and the inStrain
   screen (now 10c) on the real data and look at the coverage tables, then
   come back for the stages below. Nothing for an infection call is built
   yet. As of 2026-12-07 the rerun is done, 10a has run (tables dated
   2026-10-28), 10c has not, and the new historical screen 10b is built but
   not run.
2. **Wolbachia/mtDNA consensus + trees** (user, 2026-12-07: next session),
   its own workflow, for modern (10a per-genome BAMs) AND historical (10b
   per-genome BAMs) samples. The user wants the post-processing of the
   modern mtDNA/Wolbachia BAMs for transitions (historical: transversions
   only) in this workflow, not in 10a/10b. Also needed here: a way around
   the NUMT problem for mtDNA (session 2026-12-07); possibly a damage check
   (e.g. mapDamage on the historical Wolbachia vs nuclear reads, to tell
   endogenous Wolbachia from modern contamination; not discussed with the
   user yet).
   Earlier proposal (2026-10-12, not confirmed): infected / uninfected sets
   from the screen table (thresholds in config, a checkpoint); haploid calls
   (bcftools, ploidy 1) and a depth-masked consensus per sample for
   Wolbachia and mtDNA from the per-genome BAMs of 10a; IQ-TREE (ModelFinder
   + ultrafast bootstrap); an R script comparing the two trees (tanglegram,
   Robinson-Foulds, optionally AU tests). Open: infection thresholds; mtDNA
   tree for infected samples only or all; outgroups; whether there is enough
   within-species variation; multiple Wolbachia strains per sample;
   packaging of iqtree / R ape / phytools not checked.
3. RoH summary + plots, added to `7_FroH_bcftools.smk`: per-individual FRoH
   and plots from the `bcftools_roh` region files. Not designed yet: needs
   the autosome length for the denominator, a minimum RoH length and length
   bins; the reference repo's `plot_Froh.R`
4. One the RoH run is complete calculate individuals heterozygosity again as in 3_diversity_stats.smk but this time inside and outside RoHs of a specified size
   (zjnolen/polyommatini-temporal-genomics) is the likely starting point.
5. Effective population size: built as `9a_ContemporaryNE_est.smk` and
   `9b_ContemporaryNe_pedigree_stability.smk` (see above). As of
   2026-10-26 the user has switched 9a to the rescaled jointCall biallelic
   BCF (keeps transitions for the modern samples), modern populations only,
   and is running 9a. **Next session (user, 2026-10-26): once 9a has
   finished, cut down the number of 9b subsets** — e.g. a random sample of
   combinations per subset size with a fixed seed. Nth (n_max 11, n_min 6)
   is 1024 subsets = 2048 runs, about 5 days on 16 cores at the
   full-genome Kaz speed. Also then: point the 9b `vcf` at a real 9a
   population VCF (it still names the notrans Kaz file, which 9a no longer
   makes; the config has n_max 11 for Nth). Still open: the recombination
   rate, whether GONE2 `-g 3` (low coverage) is needed for historical
   populations, and a summary table of the 9a currentNe2 estimates (not
   built; 9b has its own).
6. **Mutational load per sample, modern AND historical** (user, 2026-10-19),
   from existing GERP scores and variant-effect prediction (snpEff). Own
   workflow file. Nothing designed yet. What already exists (seen, not
   checked in detail):
   - GERP: five L. sinapis runs of GenErode with different parameter sets,
     `/mnt/sda/saad/WoodWhite/GenErode_gerp_test/{87GenomesOrigParams,
     112Genomes_DefaultParams, 112Genomes_DussexetalParams,
     112Genomes_vanDerValketal2021Params, DussexEtal_parameter}_results/gerp/
     Leptidea_sinapis-GCA_905404315.1-softmasked.autos.ancestral.rates.gz`.
     Which set to use is the user's call.
   - snpEff: a built database at `ref_genome/snpEff/data/
     Leptidea_sinapis-GCA_905404315.1-softmasked/` (`snpEffectPredictor.bin`,
     `genes.gtf`, its own `snpEff.config`); annotation source
     `ref_genome/Leptidea_sinapis-GCA_905404315.1-2021_11-genes.gtf`. The
     snpEff version it was built with is unknown, and the binary database
     must match the snpEff version in the env.
   Open: which genotype set (notrans vs rescaled, indCall vs jointCall,
   fmiss; notrans drops transitions, which also drops many missense and
   loss-of-function sites, so the damage trade-off for historical samples
   matters here); which load measures (e.g. GERP-weighted derived alleles,
   counts of homozygous / heterozygous derived deleterious alleles per
   snpEff impact class); how alleles are polarised (the GERP `.rates` file
   is "ancestral"); a GERP score cutoff; how to correct for differences in
   coverage/missingness between modern and historical samples. GenErode's
   own relative-load calculation is a likely starting point.

See `HANDOFF_2026-09-28.md` for the detailed session log of stages 5–6a
(what was tested, how, and why each design choice was made).
