# ajvar design decisions (living document)

Status: in progress. Raw investigator notes are in `notes/` (some partial: 01 MCMC engine is empty, 05/06 partial).

## Constraints
* No existing command is modified. The only edits to tracked files are `src/vgan.cpp` (dispatch + usage line) and `src/Makefile`
  (`AJVAR_OBJS`, dependency rules at the end). The user's uncommitted WIP in `src/{AlignmentInfo.h,MCMC.cpp,MCMC.h,TrailMix.cpp,precompute.h}` is untouched and is the engine ajvar links against.
* Never run `make -n vgan` (the recipe line contains `$(MAKE)`, so make executes it, including the link) and never `make clean` (it deletes `bin/*`).

## Reusing TrailMix without editing it (verified, notes/02)
* `Trailmix_struct` and `MCMC` are fully public; only `class Trailmix` hides members. ajvar reaches the private ones with the
  explicit-instantiation member-pointer trick (no `#define private public`), see `bench/scratch/reuse-strategy/ajvar_smoke.cpp`.
* Headers that define non-inline functions (`trailmix_functions.h`, `tree.h`, `MCMC_functions.h`, `rpvg_main.hpp`, `writeDeconvolvedReads.h`) must NOT be included
  from a second TU. ajvar re-declares the few free functions it needs (`rpvg_main`, `buildRpvgArguments*`, `convertMapsToVector`, `make_tree_from_dnd`).
  `precompute.h`, `readGAM.h`, `vgan_utils.h` are all `static`/`inline` and safe to include.
* All new ajvar code lives in `namespace ajvar_` to avoid colliding with the many external symbols in the existing objects.

## Engine facts that drive the design
* One `precompute_GAM_trailmix` is the dominant cost (65 s for 2.3k reads on the small graph). It bakes two damage variants per base:
  `damageSeqErrProb` (from `dta->dmg`) and `...NoDamage` (from `dta->dmg_none`); the MCMC picks per source with `dta->is_ancient_vec[y]`.
  A "modern source with low-grade damage" is therefore `dta->dmg_none` initialised from a low-grade `.prof`.
  Because the *endogenous* profile depends on the model (overall damage / endogenous fraction, and the endogenous fraction differs between
  model A and model B), precompute is run once per model.
* `Damage::initDeamProbabilities` appends to six public vectors (sub5p, sub3p, sub5pDiNuc, sub3pDiNuc, subDeam, subDeamDiNuc); `Damage` has no usable
  copy/assign (declared, not defined), so re-initialise by clearing those vectors. It replicates the LAST profile row out to 1000 positions, so ajvar writes profiles
  whose last row is the baseline (not a decaying value). It needs reads >= 15 bp (`MINLENGTHFRAGMENT`).
* The sampler's returned vector holds ACCEPTED states only; the per-iteration trace in `<prefix>Result2_chain<c>.mcmc.gz` has one row per post-burn-in iteration
  (accepted or not) and is the correct posterior sample. `Trace2.detail.mcmc.gz` is not chain-indexed, so each chain needs its own output prefix.
  Mixture weights are per READ; the nucleotide-based contamination (what Schmutzi's mtCont and the benchmark's primary truth use) must be derived from per-source mean fragment length.
* Per-read log-likelihoods are clamped to [log 1e-10, log(1-1e-10)] inside the sampler.
* **fork after OpenMP**: a child that opens a multi-thread OpenMP team after the parent already ran one HANGS (tested, libgomp from GCC 13). A child that only uses
  `num_threads(1)` regions works. ajvar therefore runs each MCMC chain as a forked single-threaded child (`dta->n_threads = 1` inside the child) after precompute; the parent keeps using OpenMP.

## Coordinate system (notes/05)
* The tmfiles graph has 12852 paths, ALL of length 16584 = multiple-sequence-alignment columns; a haplotype lacking a column carries an `N` node. There is no `rCRS` path
  (`H2a2a1` is the rCRS-equivalent). `parsed_pangenome_mapping` (node id -> 0-based column) is the authoritative node-to-column table. Consensus calling is done per MSA column and
  then projected to a linear sequence.

## Truth definitions (notes/04, 07)
* Benchmark primary truth is the **per-nucleotide** modern fraction (`.stats`, "Per Nucleotide"); Schmutzi's mtCont tracks it. RPVG/MCMC proportions are **per read**. ajvar reports both.
* `mix_N` is NOT percent endogenous. 0.5x cells with mix<=50 are broken in the benchmark data (near-empty BAMs).
* The default graph contains haplotypes named `MK388903` (Chagyrskaya8) and `MT576653` (Denisova21): results for those two simulated samples are optimistic (leakage).

## Findings from the first end-to-end tests (2026-10-09)
* **`share/vgan/tmfiles/pantranscriptome.txt` is the 128-haplotype publication file** (byte-identical to `publication_tmfiles/`), so stock `trailmix` aborts in
  RPVG's haplotype-transcript pass (`rpvg_main.hpp:872` assertion) on the 12852-path graph. The correct file exists in `/home/projects2/gabriel/trailmix/tmfiles/`
  (12853 lines). ajvar checks the file against the graph's paths at start-up and, if they disagree, writes a corrected one in its tmp dir (symlinks for the rest);
  it never edits the shared files.
* **Haplotype paths do not all span the same number of columns** (about half are 16593 long, the rest 16584; indels). A node's offset along an arbitrary path is therefore
  NOT a column. ajvar projects everything onto the `H2a2a1` reference path (`AjvarPileup.cpp`): reference nodes own their interval exactly; alternative nodes inherit the
  reference interval of their bubble plus an offset in the alternative chain; bases beyond the interval are insertions and a shorter chain is a deletion.
* **RPVG** takes ~6 min per sample on this graph (clustering ~100 s, then a single-threaded Gibbs run). The two passes are independent, so ajvar runs them concurrently
  (TrailMix runs them in sequence): 13 min -> 6 min.
* **`precompute_GAM_trailmix` is O(reads x mappings x all graph paths)** with three `std::regex` constructions per path (>10 min for 1.3k reads here). It only keeps paths in the
  pruned set or whose parent is, so ajvar passes it exactly that reduced `path_names` (+ a sentinel at index 0, because the unordered_map lookup of unknown names yields 0).
* The damage curve is not a single exponential (sharp terminal component + long shoulder): ajvar fits one or two exponentials by binomial likelihood and bootstraps the fit.
* Mixture proportions in the MCMC are per READ. Per-nucleotide contamination (what Schmutzi's mtCont and the benchmark's primary truth report) is derived from the
  per-source mean fragment length (EM-fitted log-normals) and is reported next to the per-read value.
* Consensus calibration (Chagyrskaya8, 50% mix, 8x, ~3x endogenous depth): ajvar Q30 = 16 substitutions in 11.5k called bases (0.70 callable), Q50 = 0 errors (0.58); Schmutzi's own
  "Q30"/"Q50" sets (log2fasta on its logs) still contain 79/62 substitutions at 0.94/0.89 callable, i.e. its PHRED values are over-confident in this regime.

## Model stage: why the sampler's fraction is not used directly (2026-10-09, second test)
Test cell Chagyrskaya8, mix 50, 8x (truth: 38.5 % of reads, 62.4 % of nucleotides contaminant):
* The sampler's endogenous fraction was 0.30 (70 % "contamination"): its likelihood has **no fragment-length term**, so the many short reads that fit both haplotypes
  equally well say nothing about the proportion, and the long (contaminant) reads are the only informative ones -> the proportion is pulled towards the contaminant.
  Model B (contaminant as the endogenous source) even won by DIC, because DIC was dominated by one chain stuck in a worse mode.
* Fix (all inside ajvar, the sampler is untouched): after the chains, per-read log P(read | source) is recomputed at the posterior-modal node and mean branch position of each
  source with the sampler's own formulas (`per_read_loglik`; it reproduces the sampler's logL to <1 unit: -14338.4 vs -14339.1), then an EM mixture
  `pi * P(read|endo) * LogNormal(len; endo) + (1-pi) * P(read|cont) * LogNormal(len; cont)` with the constraint mu_endo <= mu_cont, and a grid posterior of pi.
  Fragment-length medians come out as 61 vs 168 bp (true: ancient simulated short, modern long).
* Chains with mean logL > 25 below the best chain are excluded (stuck modes; 2 of 4 chains in model A, which is routine for this sampler).
* Models are compared by the maximised mixture log-likelihood (A: 1673 better than B); DIC is reported next to it as a second opinion.
* Result: 39.9 % [37.2, 42.7] of reads (truth 38.5) and 63.5 % [60.8, 66.1] of nucleotides (truth 62.4), model A, endogenous = MK388903's clade.
* Consensus on the same cell: Q0 = 148 substitutions in 16 575 called bases (54 N), Q30 = 17 in 11.4 k, Q50 = 0 in 9.4 k.

## The sampler's mixture is not used for roles and fractions (2026-10-09, third test: Denisova 21, mix 95, 8x; truth 2.7 % of reads, 6.8 % of nucleotides)
Three independent problems made the TrailMix likelihood unusable for the contamination estimate on this cell:
1. **Zero interior damage baseline.** The `.prof` files ajvar handed to the sampler held only the *excess* deamination over the interior rate, with a zero plateau. Reads of the
   simulated (and real) ancient libraries carry C>T / G>A mismatches throughout (interior rate ~3 %), so under the sampler every such base cost the nominal base-error
   probability and 56-73 % of the reads sat on the per-read floor (log 1e-10). Fixed: the profile files now include the interior baseline in every row and as plateau
   (`Profile::base_five/base_three`); the consensus model keeps excess and baseline separate, as before, but its emission model now uses the baseline as well.
2. **Branch-length tolerance.** In `run_tree_proportion` the divergence a source may have from its node's path is proportional to the branch length. A tip such as the
   Denisova-21 haplotype (branch 3e-6) is punished for every deaminated base, while a node with a long branch tolerates them and soaks up the heavily damaged
   reads as a "contaminant": 20 % of the reads were assigned to a Denisovan-adjacent internal node. The k=2 mixture fraction between two sources is therefore not
   a contamination estimate in this regime (chains disagreed with Rhat 6.8 / 23 and the model comparison picked the wrong model by the mixture likelihood while the DIC
   picked the right one).
3. **RPVG's k=2 combination can be one haplotype twice** (posterior 0.998 here): the contaminant (2.7 %) is below what its haplotype search resolves, and the MCMC then
   started from two copies of the same haplotype.

What ajvar does now:
* `choose_sources` flags the degenerate cases (best combination homozygous, or the two sources closer than a tree distance of 0.002) and `discover_contaminant` scores ~70
  clade representatives (maximal clades with a bounded number of leaves; the representative is the clade's ancestral node) as the second genome from the pile itself:
  endogenous genome e = majority sequence of the pile (RPVG's haplotype where the pile is unclear); per candidate c the read-level likelihood of the observations at the columns
  where c differs from e, with explicit deamination (incl. interior baseline), error and mapping models, maximised over the mixture fraction, for both role assignments.
  It takes 2-3 s (no precompute). Denisova 21: best candidate = a modern lineage (597 differing columns), fraction of the endogenous genome 0.954 -> 4.6 % contamination.
* **Roles and fraction** (`pile_role_test`, run on the sampler's placements under both roles and on the contaminant search's pair): the pair with the largest gain over a single genome
  is chosen; the roles are decided by the maximised read-level mixture likelihood incl. fragment lengths (ancient = shorter) for "genome 1 ancient" vs "genome 2 ancient";
  the posterior of the fraction is a grid posterior with the fitted length distributions. The sampler (two models x 4 chains) supplies the tree placements, its own fraction
  and DIC stay in `_models.tsv` / `_summary.tsv` as diagnostics (`sampler_fraction`). If the pile has no usable information (<20 reads at differing columns) the
  sampler-based numbers are used.
* The contaminant's search space for the MCMC is a ball of tree depth 5 around the winning clade representative (depth 10 around the endogenous source): in the diverse
  modern part of the tree a depth-10 ball holds ~440 nodes and the precompute cost grows with the number of paths.

## Bias fixes of the pile-based mixture (2026-10-10)
Checked on cells with known truth (read names encode the true source: `HM229344.1:...` = contaminant) and on purified inputs (endogenous reads only: truth 0 %):
1. **Informative reads are biased towards long fragments.** Only reads that cover a column where the two genomes differ say anything about the mixture by sequence, and the
   longer (contaminant) reads cover more of them. Fitting the mixture to the informative reads only inflated contamination by 5-11 points (Chagyrskaya 8: 45 % vs truth 38.5 %).
   Fixed by keeping every read in the mixture (log-likelihood 0 under both genomes when it has no observation at a differing column) and fitting the fragment-length
   distributions on all reads: Chagyrskaya 8 mix 50: 38.5 % [35.9, 41.3] of reads, 62.0 % of nucleotides (truth 38.5 / 62.4); Denisova 21 mix 95: 3.1 % [2.3, 3.9] / 7.5 % (truth 2.73 / 6.8).
2. **Dense runs of differences are alignment artefacts.** Six endogenous reads at columns > 16370 matched the modern candidate perfectly over 40+ differing columns
   (a stretch of the alignment where the two genomes differ at 55 % of the columns) and gave a 0.7 % false contamination on a pure endogenous input. Columns with more than 6 differences in a
   window of 21 are not used (`diagnostic_columns`). Pure input now: 0.0 % [0, 1.2].
3. **A contaminant candidate must differ at >= 30 columns** from the endogenous genome (`MIN_DIAG_COLUMNS`); a sibling haplotype 16 columns away produced a spurious gain of 123
   log-likelihood units on the pure input (private variants + deamination). Contamination is called only if the two-genome model beats the best single genome by 25 units.
4. The emission model of the consensus now includes the interior deamination baseline (it was zero): the Q0 consensus of Denisova 21 mix 95 went from 263 to 41 substitutions.

## Detection rules and the last fixes before the benchmark (2026-10-10)
* **Majority-sequence correction only for the dominant genome.** The pile's majority sequence replaces the haplotype's bases at columns with a clear majority (>= 3 reads, >= 70 %) to absorb the
  endogenous genome's private variants. In a pile dominated by the *other* genome (95 % contamination) it overwrote the minor genome with the contaminant's sequence (6 differing columns left,
  contamination "not detectable"). `pile_role_test` now fits twice: raw sequences first, then the majority correction on the genome that holds more than half of the reads.
* **Ends of the alignment are masked** (first 40 and last 220 columns of the 16584): reads at columns 16400-16440 of the pure endogenous input matched the other genomes (the circular molecule is cut there;
  the end of the control region is hypervariable and badly aligned), giving a 7 % false contamination even after the dense-window filter.
* **The contaminant search scores every tree node** (12.8 k, ~12 s with 4 threads) instead of ~70 clade representatives.
* **Contamination is called only if** the two-genome model beats the best single genome by >= 25 log-likelihood units **and** the minor genome's reads (posterior > 0.5) number >= 6, show their allele at
  >= 8 distinct differing columns spread over >= 3 one-kb windows. Otherwise the result is "not detectable": 0 with a one-sided 95 % upper limit if that limit is <= 20 %, and NA (undetermined, interval
  [0, upper limit]) if it is larger (almost no ancient reads: e.g. 95 % contamination at 0.1x endogenous depth).
* Reference cells (read-level truth in brackets): Chagyrskaya 8 mix 50 8x 38.5 % [38.5]; Denisova 21 mix 95 8x 3.1 % [2.7]; Chagyrskaya 8 mix 5 16x 89.8 % [91.9]; endogenous reads only: 0.0 % (upper limit 0.5 %).

## Fragment lengths, indels and the first benchmark (2026-10-10)
* **Non-parametric fragment-length densities.** The simulated contaminant's lengths are truncated (mean 169, 5 % below 122, none above ~190), a log-normal puts ~1 % below 122, so contaminant reads of 100-125 bp
  that the sequence cannot place were assigned to the (shorter) endogenous component: modern-endogenous cells were 2-5 points low (L2 mix 35: 46.9 % vs 51.4 %). After the parametric EM, a 3-bp-bin histogram EM
  (smoothed, log-normal pseudo-counts, endogenous kept the shorter component) supplies the densities used for the fraction, the posterior and the consensus read weights: L2 mix 35: 52.1 % [49.9, 54.4].
  The role comparison keeps the parametric log-likelihood (it carries the constraint "ancient fragments are shorter").
* **Columns near indels are not used** (within 12 columns of a column where either genome has no base): a cluster of "differences" at columns 16200-16234 (poly-C tract, length polymorphism) made endogenous
  reads of D4a1d look like a modern contaminant (8.2 % vs 2.9 %); now 3.5 %.
* Tie-breaking: identical sequences (a haplotype and the internal node above it) score identically, real haplotypes (leaves) are listed first.
* MCMC defaults lowered to 6000 iterations / 2000 burn-in (the sampler now supplies candidate genomes and diagnostics only).
* **First benchmark (40 diverse cells, `--no-mcmc`, truth = per-nucleotide modern fraction):** mean absolute error ajvar 1.2 points (median 0.6, bias -0.3, 92 % of the 95 % intervals contain the truth), Schmutzi 13.8-24.1
  (wpred/nopred/contdeam), ContamMix 39 (5.4 with the true contaminant given). ajvar gives no estimate for 5 of 40 cells (95 % contamination at 0.1-0.5x endogenous depth: "undetermined", interval [0, upper limit]) and
  reports 0 with an upper limit for three 2 %-contamination cells at 4x; Schmutzi fails (99 %/boundary) on 8 of 40.
  Consensus (same cells): at PHRED >= 30 / >= 50 ajvar calls 66 % / 47 % of the genome at 1.5-5x endogenous depth against 38-42 % / 29-30 % for Schmutzi's own Q-filtered calls, with fewer substitutions
  (4.3 / 0.3 against 5.9-9.1 / 4.1-5.5 per genome); at > 5x 98.5 % / 96 % callable with 6.8 / 3.2 substitutions against 7.0-9.3 / 5.3-6.9. The unfiltered consensus (Q0) is worse than a plain read majority at
  < 5x endogenous depth (134-275 vs 99-132 substitutions), better than Schmutzi's (390-550).

## Consensus prior on the placed endogenous haplotype (2026-10-10)
Columns with little or no endogenous evidence were called from the read majority (mostly the contaminant) or an arbitrary tie-break. The endogenous base now has a mild prior (`--endo-prior-odds`, default 3;
1 = flat) in favour of the base of the placed endogenous haplotype, so that low-evidence columns default to the nearest known haplotype with a low PHRED (filtered out by Q30/Q50) instead of the contaminant.
Three test cells (odds 1 -> 3): unfiltered substitutions 252 -> 141 (Chagyrskaya 8 mix 35 4x), 209 -> 163 (L2 mix 65 4x), 435 -> 93 (Denisova 21 mix 5 16x); Q30 errors 8 -> 3, 8 -> 2, 2 -> 0 with ~10 % fewer Q30 bases;
Q50 unchanged (0 errors). The prior is a factor of 3 against each other base, so a variant private to the endogenous genome is still called when the reads carry it.
v5 (the frozen binary of the first 735-cell grid) has no such prior; contamination estimates and placements are identical between v5 and v6.
* v6 = v5 + consensus endogenous prior + graceful result for inputs with (almost) no information in `--no-mcmc` mode (contamination `NA`, interval [0, ~0.95], consensus still called) instead of a failure
  (the first 735-cell grid with v5 marks 0.5x cells with a handful of reads as failed; v6 reports them as undetermined).
* **The sampler's placements do not steer the answer.** In the full pipeline (with the MCMC) starting the pile-based refinement from the sampler's placements gave a worse estimate for D4a1d mix 35 16x (56.9 % vs
  52.3 % with truth 51.8 %) although the pile likelihood was higher (a different endogenous node of the D4 clade, mass 0.12): likelihood gains of differently refined pairs are not comparable at this level of
  model misspecification. The starting pair is therefore always RPVG's (or the contaminant search's); the sampler's placements are only tried if that pair gives no usable pile (so default mode and `--no-mcmc`
  give the same contamination estimates and the benchmark numbers apply to both). Tried and rejected: correcting both genomes from the reads assigned to them (T2a1 mix 65 4x 29.7 % vs truth 24.3 %).
* **"Not detectable" is only reported after a whole-tree search.** A first batch showed a confident wrong zero (D4a1d mix 65 at 1x: RPVG's second haplotype was a relative of the first, the pile test of that pair found no
  contamination with an upper limit of 3.4 % while the truth is 24.6 %). Whenever the refined RPVG pair shows no detectable contamination, the contaminant search over all 12.8 k nodes runs and its pair is tested and
  refined too; the pair that is detected (or has the larger gain) is used, so the upper limit refers to the best candidate (now: undetermined, [0, 30.8 %]). Cells that are detected with RPVG's pair are unchanged.
* **v7 (final binary of the 735-cell benchmark)** = v6 + (1) not-detected cells without deamination in the data report NA instead of 0 (a pile of one undamaged genome can be a modern sample or a UDG-treated ancient one);
  (2) the alternating placement refinement is only accepted if it does not lower the two-genome gain (D4a1d mix 20 32x: 77.8 % -> 73.9 %, truth 71.2 %); (3) the posterior of the fraction is pooled over the endogenous (<= 6) and
  contaminant (<= 3) placement alternatives with a placement mass >= 5 % (it widens the interval when the placement is ambiguous).
* **v8** = v7 + `estimate_quality`: every run returns an estimate. Detected contamination and "not detectable, 0 with an upper limit" are reported exactly as in v7; where v7 wrote NA with the interval [0, upper limit]
  v8 writes the posterior median and 95 % interval of the pile fit (the sampler's fraction in default mode when the pile has no usable column, flagged `weak_evidence` although `contamination_detected` stays as in v7; from 2026-12-12 it is `no` in that case, since the sampler gives no verdict) and flags it `weak_evidence` (a pair of genomes was fitted, no verdict) or
  `no_information` (no usable column: the flat prior, 50 % [2.5, 97.5]). The flag is written per basis (`estimate_quality_reads`, `estimate_quality_nucleotides`) to `_contamination.tsv` and `_summary.tsv`; `contamination_detected`
  keeps its meaning. Benchmark (726 cells): the 155 cells that were NA now carry numbers with MAE 22.0 points (87 `weak_evidence`: 15.4, median 2.6, interval too narrow, 57 % coverage; 68 `no_information`: 30.6, flat prior), the 571
  other cells are unchanged (MAE 2.3). Alternatives tried offline on the whole-tree score tables and not adopted (`BENCHMARK.md`, "Candidate-selection alternatives"): averaging over 12 random spread leaves as contaminant (biased towards
  no contamination: bias -36 points), likelihood-weighted averages (collapse onto the best clade), and the best of 16 evenly spaced leaves instead of all 12.8 k nodes (detection power 32 % vs 49 % of the no-call cells).
  Checked in default mode on two cells with the final source (binary `bench/scratch/grid_v8b`, md5 `6a23d99849a3`; the benchmark itself used `grid_v8`, which differs only in this flag): a detected cell is unchanged, an unusable-pile cell gets `weak_evidence`.
  The env var `AJVAR_DEBUG_SCAN_ALL=<dir>` writes the score of every tree node of the contaminant search (`<out>_scan_all.tsv`, `<dir>/tree_nodes.tsv`); output only, results are unchanged.
* **v9 (opt-in, 2026-10-14)** = v8 + the second-genome search proposed as "RPVG k=1/k=2, 16 evenly spaced leaves, both roles", the per-scenario table and the damage / insert-size outputs for the endogenous reads.
  The exhaustive whole-tree search stays the default; the new search is `--candidate-search spread` (spec-faithful: only when RPVG's k=2 pair is degenerate, i.e. one haplotype twice or two genomes closer than 0.002
  = about 30 differences) or `spread-all` (also instead of the whole-tree search when a distinct pair shows no contamination). Binaries of the evaluation: `bench/scratch/grid_v9/bin/vgan` (md5 `8447087e826a`; `spread`, seed 1) and `bench/scratch/grid_v9b/bin/vgan` (md5 `36954062fd09`; `spread-all`, `spread` seed 2), identical except for
  how RPVG k=1 is started (see below); `--no-mcmc`. What was implemented, step by step (assumptions in brackets):
  1. RPVG with ploidy 1 (`--no-rpvg-k1` takes the dominant source of the k=2 pair instead): the most probable single haplotype is the anchor (about 100 s per sample, cached as `rpvg_hap_k1.txt` by `bench/run_cell.sh`;
     copied to `<out>_rpvg_k1_haplotypes.txt`). [Anchor and candidates must differ in >= 30 columns = "not the same haplogroup".]
  2. Role "anchor is endogenous": `--spread-leaves` (16) evenly spaced leaves (farthest-point sampling in a random pool of 400 leaves, seed `--seed`), archaic leaves excluded (leaves below the MRCA of the five archaic accessions
     of the tree: Chagyrskaya 8, Denisova 21 and three more), as contaminant; starting contamination 10 %. Role "anchor is contaminant": 16 evenly spaced leaves, archaic allowed, as endogenous genome; starting contamination 90 %.
     Each candidate is scored by the log-likelihood gain over the anchor alone at the fixed starting fraction (no refinement, no fragment lengths) and the best candidate of each role is kept.
  3. The role with the larger gain starts the pile-based refinement; the difference of the two gains is the stated confidence. The final pair is then tested under both roles (pile test), the difference of the two log-likelihoods
     is again reported, and the better role is the answer. If RPVG's k=2 pair is distinct it is used unchanged and only the two roles are compared (the sampler's start fractions for the two models are 0.427/0.573
     for a 57/43 pair: model A (source 1 endogenous) starts at the share of source 2, model B at the share of source 1; verified).
  4. `<out>_scenarios.tsv` lists every scenario (stage, endogenous / contaminant genome, start and final contamination, log-likelihood, difference to the other role, chosen). The final estimate is the pile-based one in every mode;
     the MCMC models A / B are diagnostics because the sampler's placements were benchmarked worse (see "The sampler's placements do not steer the answer").
  5. `<out>_damage_by_group.tsv` and `<out>_fragment_lengths.tsv`: damage by distance from the read end (5' C>T, 3' G>A, 3' C>T for single-stranded libraries) and insert-size histogram, for all reads and for the reads that belong to
     the endogenous (responsibility >= 0.5, mapq >= 20) or the contaminant genome, each read compared with the genome it belongs to. `share/vgan/plottingScripts/plot_ajvar_profiles.py --prefix <out>` draws the four panels
     (`benchmark/example_profiles_D4a1d_mix_20_c32.png`: the endogenous reads are damaged and short, the contaminant reads undamaged and long).
  **Evaluation** (274 cells where the whole-tree search ran in v8, 155 of them without a verdict in v7; `bench/compare_v9.py`, `bench/results/v9_compare_spread/`): whole-grid MAE 6.50 (exhaustive, v8) / 6.64 (`spread`, seed 1; 6.56 with seed 2 on the 149 cells where it searches) / 6.90 (`spread-all`); cells off by > 20 points 10.5 / 10.6 / 10.1 %. Detected cells among the 119 called ones: 79 / 72 / 74. Where RPVG's pair is degenerate (149 cells) MAE 7.6 vs 8.4 (seed 1) / 7.9 (seed 2); the two seeds give the same estimate (median difference 0.0 points, > 10 points in 3 cells) and lose the same 4 weakly detected cells (the number stays within 1.7 points, flag `weak_evidence`). `spread-all` is biased low on the no-call cells (-9.1 points vs -0.8). Searching 32 leaves takes 3.7 s (median) vs 3.3 s for the whole tree, but needs the RPVG k=1 run (60-110 s); so the spread search is not cheaper and not more accurate here and the exhaustive search stays the default (`BENCHMARK.md`, "The 16-leaf search inside the program"; tables in `benchmark/v9/`).
  **Slow MCMC on narrow search spaces.** The default mode (the 4 sampler chains) is impractical on cells with a degenerate RPVG pair: on D4a1d mix 15 2x the first model's chains ran for more than 23 minutes (about 500 trace lines,
  thousands of `Missing key in detailMap` messages in the engine log); the exhaustive search shows the same behavior on that cell (`bench/results/v9test_exh_default`), so it is a property of the engine on a nearly
  one-genome graph pair, not of the spread search. The evaluation therefore used `--no-mcmc` (the final estimate does not depend on the chains). A step "run 4 chains on the chosen pair" needs a cap on the chain length or a
  convergence test in the engine before it can be run on every cell.
  **Bug found by the evaluation: the k=1 RPVG child deadlocked.** `run_rpvg_k1` started RPVG as a bare `fork()` + `rpvg_main()` (as the k=2 passes do). That is safe before the first OpenMP region, but in `spread-all` the k=1 pass
  also runs in the whole-tree fallback after the pile test, i.e. in a process whose OpenMP thread pool already exists; the child then hung forever (0 CPU, futex wait, 8.9 GB resident; all four job slots of the first
  `spread-all` run were stuck for 3 hours). The child is now a fresh process (`execv` of this binary with the hidden option `--internal-rpvg`, handled first in `Ajvar::run`); the cell that hung finishes in 2 minutes. The
  k=2 passes are unchanged (they run before any OpenMP region).
  After the evaluation the source got an American-English pass (comments, one error message, variable names in the plot scripts) and builds to md5 `b984a03b382f` (`bench/scratch/grid_v9c`); three cells re-run with it (`--no-mcmc --candidate-search spread --seed 1`)
  give the same contamination estimates and quality flags as the evaluation runs.
* **Damage evidence in the role test (`--role-damage`; the default since 2026-10-18, `--no-role-damage` restores the v8 behavior).** A role swap at 99 % endogenous reads (`D4a1d_mix_99_c16 / c32`, `T2a1_mix_99_c32`: 92-94 % reported, truth 1.1-1.2 %) came from a role test that only scored the differing columns and the
  fragment lengths: the overall damage (0.25) cannot be produced by the 5-8 % of reads that the swapped role calls ancient, but that constraint was never part of the likelihood (the profile for a small fraction was silently capped at 0.95). Even the full MCMC run of both models
  (73 min) preferred the wrong role there. Now (`damage_read_loglik` in `AjvarConsensus.cpp`, `pile_role_test` in `Ajvar.cpp`): endogenous damage = overall / (ancient fraction + (1 - ancient fraction) kappa) at every fraction of a grid of 33, each read contributes the likelihood of its terminal
  C>T / G>A events under that profile in addition to its sequence and fragment-length terms, and the role is the larger maximum of the profile (global over the grid; a plain EM iteration got stuck at an infeasible fraction in v1). Fraction, interval and detection rule stay those of the
  sequence + length fit of the chosen role: letting the damage term also move the fraction (v2) shifted 422 cells and raised the median error of confident cells from 0.64 to 1.19. Whole grid (726, `--no-mcmc`): MAE 6.50 -> 5.30, cells off by more than 50 points 20 -> 9, 20 cells change
  (14 better, 4 worse, all four at 0.5-2x), at 16x and above MAE 2.06 -> 0.78 and no cell off by more than 20 (`BENCHMARK.md`, "Damage evidence in the role test"). Binary `bench/scratch/grid_v9g/bin/vgan`, md5 `0ae9c7540a1f`. Not yet applied to the MCMC models (damage fixed from RPVG's start fraction) or
  the contaminant scan; made the default on 2026-10-18 (binary `bench/scratch/grid_v10/bin/vgan`, md5 `29c61ec227d3`; default and `--role-damage` give the results of the v9g run, `--no-role-damage` those of v8, checked on a swap cell and a low-depth cell).
* **Bug fixes from the other checkout applied (2026-11-09).** The commits `1518c4f`, `7474a46` and `5b7165e` of `/home/projects2/gabriel/port_vgan/vgan/vgan` (on top of `780d955` "fixed deam bug", which was already the uncommitted work in this tree) were applied as one patch (`bench/scratch/other_agent_src.patch`; the sources before it are in `bench/scratch/pre_bugfix_src/`): `precompute_GAM` edit-to-mapping indexing and per-base quality / damage positions, HKY `kappa` (`1/22` was integer division = 0),
  `k >= 3` likelihood (the guard was `size() == 2`), the tree-move proposal (symmetric random walk), `srand` once per chain, root child index, soft-clip / N / gap columns on a supported path, same per-read clamps for k = 1 and k >= 2, summary statistics over every post-burn iteration and the most visited branch as `Source`, a detail trace per chain, `-nan` damage entries read as 0, `--is-ancient` per source, `PREFIXsummary.txt`, and the soibean damage-model fixes. `ajvar` reuses the sampler and `precompute_GAM`: its `--no-mcmc` results are unchanged (72 cells identical: the 12 test cells plus 60 random cells), in default mode the final estimate is unchanged (`chagyrskaya8_mix_25_c2`: 64.075 % of reads) and only the sampler diagnostics move (model log-likelihoods a few units, same preferred model). Patched build: `bench/scratch/grid_v11/bin/vgan`, md5 `5b0812a06387`; the plotting script of the other checkout is a different, new script and was not copied.
  Tests of the patched build (2026-11-10): `ajvar --no-mcmc` on 72 cells (12 chosen + 60 random) identical to the stored results; `ajvar` default mode on `chagyrskaya8_mix_25_c2` same final estimate; `trailmix` k = 1, 2, 3 and `k = 3 --is-ancient 1,0,0` with a `-nan` damage profile (warning printed, run completes, `summary.txt` written); `soibean` on `test/input_files/soibean/k1.fq.gz` (`--dbprefix Ursidae`) finishes and names the same source as the pre-patch build (branch position 0.9956 vs 0.9854, tighter variance).

## Role check (2026-12-12)

v18 on 195 Emp_mt_genomes: 36 samples at >= 90 % contamination, 32 of them with published values < 50 % (median 1 %): the roles are reversed. With a
small second genome the two role assignments carry the same sequence information; the damage term of the role test decides, and it can prefer a small,
heavily damaged "ancient" group because it gives each source one damage rate while per-molecule damage is overdispersed (it reversed a correct
sequence-based role in 17 of the 36, and corrected a wrong one in 49 other samples; `bench/results/v18_report/REPORT.md`, addendum). Decision (user,
2026-12-12): keep the estimate but report it as `weak_evidence`, clearly flagged, with the estimate under the other role. The flag comes from an
independent check on reads whose genome is known from their sequence (`role_damage_check`, see README step 7); it never changes a `not_detectable` result.

Thresholds (2026-12-13, v22 run of all 931 benchmark jobs with the first rule, `bench/results/v22_report/`; the state is a function of the per-group
counts in `_summary.tsv`, so other rules were evaluated offline, and an adversarial review recomputed every number).
- First rule: confirmed at P >= 0.95 with >= 30 events per group; uncertain also when `contradicted` with a detected result. It flagged 31 of the 36
  swaps, 144 of 663 correct simulation cells (all with a minority endogenous genome, insufficient_data) and 7 Emp samples through the `contradicted`
  path: 6 with the published haplogroup as endogenous genome (DA160, KK1, AH4, I0100, N31, Ust'-Ishim) and MA1 (haplogroup unknown). In all 7 ajvar
  reports 0.3-4 %, the minor genome is archaic and its reads are more deaminated than the majority's (1.6x in damaged libraries, 4-19x in low-damage
  ones): a damaged minor component, not a role swap; the swapped estimate (95-99.6 %) is far from every published value (0.07-27 %).
- Final rule: confirmed when P(endogenous rate > contaminant rate) >= 0.999 and P(contaminant rate < 0.25 x endogenous rate) >= 0.95, with >= 10
  events per group; uncertain only when the endogenous genome is the minority and the check does not confirm it. `contradicted` with a majority
  endogenous genome is reported with a log note. On v22 the effect-size condition changes no flag; it keeps swaps where both genomes are damaged
  (DA162, DA28: contaminant groups 8-10 % deaminated) from being confirmed in deeper libraries (P alone would reach 0.9998 at twice the reads).
  Ratio of the contaminant's to the endogenous rate: real modern contamination in the ladder samples 0.02-0.12; tested swaps >= 0.21 except Loschbour (0.11).
- Final rule on v22: 35 of the 36 swaps flagged (missed: Loschbour, minor genome archaic and clearly more deaminated, 21/147 vs 153/10069; only the
  implausible archaic endogenous genome identifies it); 0 of 115 correct Emp calls; 7 of 42 Emp samples of unknown role correctness (all reported
  >= 67 %); 0 of 10 known-contamination runs; 114 of 663 correct simulation cells (48 % of the 239 correct cells with a minority endogenous genome:
  26/28 at 1 % endogenous, 21/29 at 5 %, 9-14 of ~30 at 10-35 %; even at 32x most 1-5 % cells stay flagged because library damage is not detected).
- Caveats: the thresholds were chosen on the same swaps. Only 12 of the 36 swaps had >= 10 events in both groups (24 are flagged as
  insufficient_data, i.e. without a test), so the tested result is 11 of 12, with the P threshold just above three swaps at 0.995-0.998; Aes13 is
  excluded only by the 10-event floor. The flags are zero by construction on the correct Emp calls (none has a minority endogenous genome), and on real
  data no correct minority-endogenous call was ever confirmed (the only confirmed one, Loschbour, is a swap): on real data the rule behaves as
  "minority endogenous means uncertain". A reverse swap (modern majority reported as endogenous) is not detected and has no test case; runs without a
  two-genome fit (`not_tested`) are never flagged, even simulations at 98-100 % contamination reported at ~5 % (there only `no_information` warns).

