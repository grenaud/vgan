# vgan ajvar — contamination and endogenous genome of ancient hominin mtDNA

`ajvar` (pronounced EYE-vahr) estimates how much of an ancient-DNA mitochondrial dataset is **modern contamination**, works out **which of the two
sources is the endogenous individual**, places both on the hominin mtDNA tree, and infers the **endogenous genome with a per-base
and per-indel uncertainty**. It does what Schmutzi (Renaud et al. 2015) does, but as one command with no manual iteration and on
the mtDNA pangenome of `vgan trailmix`: nothing is thresholded on hard calls and fed back, so it cannot run away to the 0 % / 99 %
boundaries the way Schmutzi's alternation of "call a genome / estimate the rate" can.

```
vgan ajvar -fq1 reads.fq.gz -o sample -t 8
vgan ajvar -g mapped.gam     -o sample -t 8          # reads already mapped to the TrailMix graph
vgan ajvar -fq1 reads.fq.gz -o sample -t 8 --no-mcmc # skip the MCMC placement models (about a minute after RPVG)
vgan conscons -r sample_replicates.txt.gz -o merged  # re-run the consensus of consensuses on its own
python3 share/vgan/plottingScripts/plot_ajvar_trees.py --prefix sample --title "My sample"
python3 share/vgan/plottingScripts/plot_ajvar_profiles.py --prefix sample          # damage and insert sizes: all reads vs the endogenous reads
vgan ajvar -fq1 reads.fq.gz -o sample -t 8 --candidate-search spread   # second genome from 16 evenly spaced leaves per role (RPVG k=1 anchor) instead of every tree node
vgan ajvar -fq1 reads.fq.gz -o sample -t 8 --no-role-damage   # switch off the default use of every read's terminal damage in the role decision (the v8 behavior; see BENCHMARK.md)
vgan ajvar -fq1 reads.fq.gz -o sample -t 8 --no-k1-model      # MCMC mode: do not run the one-source sampler model K of the k = 1 / k = 2 report
vgan ajvar -fq1 reads.fq.gz -o sample -t 8 --seed 7             # reproducible run: the same output at any -t (see "Performance and reproducibility")
```

Default database: `share/vgan/ajvardb/` (ajvardb, the hominin mtDNA pangenome, 12 850 haplotypes; see its README). `--ajvardb DIR/` selects another.
Download it ([Google Drive](https://drive.google.com/file/d/1RC3QkvP1bDIRLZNNTLEHqsZlI5vuWUSp/view?usp=sharing), 562 MB, unpacks into `ajvardb/`, 1.7 GB;
or `make ajvarfiles` in `src/`):

```
cd $HOME/share/vgan
curl -L -o ajvarfiles.tar.gz "https://drive.usercontent.google.com/download?id=1RC3QkvP1bDIRLZNNTLEHqsZlI5vuWUSp&export=download&confirm=t"
tar -xzf ajvarfiles.tar.gz && rm ajvarfiles.tar.gz
ls ajvardb
```

## What it does

1. **Map** reads with SAFARI (the damage-aware giraffe that TrailMix uses), once.
2. **RPVG** with two sources (as in TrailMix) for the initial mixture: the two haplotypes and their read fractions. The two RPVG passes
   run side by side.
3. **Damage**: the C→T (5′) and G→A (3′) excess over the read interior is counted by distance from each read end and fitted with one or two
   exponentials (binomial likelihood, parametric bootstrap for the uncertainty); the interior rate is kept as a baseline. Library type
   (double/single-stranded) is detected.
4. **Endogenous damage** = overall damage / (π_e + (1−π_e)·κ), π_e the endogenous read fraction and κ (`--modern-damage`, default 0.02) the
   contaminant's deamination relative to the endogenous one. (50 % endogenous and 0.15 overall at the terminal base → 0.30.)
5. **Contaminant search** (only when needed): at low contamination RPVG's best two-haplotype combination is often one haplotype twice (or two
   near-identical ones), i.e. the contaminant is below what its haplotype search resolves. ajvar then scores ~70 clade representatives of the tree as
   the contaminant from the pile itself (Schmutzi's contamination model at the columns where the candidate differs from the endogenous genome, see
   below); the best one becomes the second source (`_scan.tsv`).
6. **Two MCMC models**, 4 chains each, with the TrailMix tree-placement MCMC: model A = RPVG source 1 is the ancient (endogenous-damage)
   source and source 2 modern (low-grade damage); model B swaps the roles. Chains stuck in a worse mode (mean logL ≥ 25 below the best chain)
   are excluded; Rhat and DIC are reported. (`--no-mcmc` skips this step.)
7. **Roles, contamination and placement from the pile.** The sampler's two-source fraction is *not* used as the contamination estimate: its per-read
   likelihood saturates on deaminated reads and tolerates mismatches in proportion to the branch length of the node a source sits on, which
   inflates the contamination of samples with long-branch placements (see `DESIGN.md`). Instead, for the two genomes found above (the sampler's
   placements under either role, RPVG's pair, the contaminant search's pair) ajvar computes, **at the columns where the two genomes differ** (outside
   dense runs of differences, which are alignment artifacts), the read-level mixture likelihood
   `π·P(read | ancient genome, deamination) + (1−π)·P(read | modern genome)` with explicit deamination, interior-baseline and base-error models and the
   fragment-length distributions of the two sources (endogenous = shorter). Every read stays in the mixture, so that the length term corrects the fact
   that informative reads are biased towards long fragments. "Genome 1 ancient" vs "genome 2 ancient" is decided with the terminal damage of **every read**
   (all columns) added to that likelihood: the ancient genome's damage is the overall damage divided by (ancient fraction + (1 − ancient fraction)·κ), so a
   small ancient fraction would need an impossible damage rate and is penalized (`--no-role-damage` switches this off; see `BENCHMARK.md`). The roles decide which model (A or B) is right
   (`_models.tsv`), the posterior of π gives the contamination as a fraction of **reads** and of **nucleotides** (reads weighted by their mean
   length; this is what Schmutzi's mtCont reports) with 95 % intervals, and the same likelihood scores **every tree node** as the endogenous and as the
   contaminant genome (`_placement.tsv`, haplotype resolution). If the two-genome model does not beat the best single genome by 25 log-likelihood
   units (and enough reads, differing columns and windows carry the second genome), contamination is **not detected**. The result is then
   `not_detectable` (estimate 0, one-sided 95 % upper limit in the interval) when the upper limit is at most 20 % and deamination is present; otherwise ajvar
   still returns the posterior median and 95 % interval of the pile fit, flagged `weak_evidence` (no verdict; the interval is conditional on the best pair of
   genomes and too narrow; also the case of default mode when the pile has no usable column and the sampler's fraction is reported) or `no_information` (no usable column in the pile: the flat prior, 50 % [2.5, 97.5]). Every run therefore returns an estimate;
   `estimate_quality_reads` / `estimate_quality_nucleotides` (in `_contamination.tsv` and `_summary.tsv`) say which of `detected`, `not_detectable`,
   `weak_evidence`, `no_information` it is.

   **Role check.** When the second genome is small, the two role assignments carry almost the same sequence information and the role is decided by the
   damage term, which can assign it backwards on real data (an implausible "endogenous" genome with >= 90 % contamination). ajvar therefore checks the
   roles with reads whose genome is known from their sequence: reads that carry alleles of only one of the two genomes at the columns where they differ
   (alleles that deamination could create from the other genome's base, T vs C or A vs G, and alleles within 3 bases of a read end are not used) are
   compared for terminal deamination (5' C->T and 3' C->T or G->A, first 3 bases of each end). `role_check` is `confirmed` when P(the endogenous
   genome's reads are more deaminated) >= 0.999 **and** P(the contaminant's rate is below a quarter of the endogenous rate) >= 0.95 (an effect size, so
   that two damaged genomes are not "confirmed" just because the library is deep), `contradicted` when the first probability is <= 0.001, otherwise
   `inconclusive`; `insufficient_data` with fewer than 10 deamination-informative positions in either group or no deamination in the library. The
   **roles are uncertain** (`roles_uncertain = yes`) when the reported endogenous genome is the minority of the reads (contamination > 50 %) and the
   check does not confirm it. In practice, at >= 90 % contamination the roles are almost always reported as uncertain: the few endogenous reads carry
   too few deamination events. When the endogenous genome is the majority, `role_check` is reported but never changes the result; `contradicted` there
   means that the minor genome's reads look ancient (a damaged second source; the log adds a note), not that the roles are swapped. A reverse swap (a
   modern majority genome reported as endogenous) is not detected by the check.
   When the roles are uncertain, both `estimate_quality` values are `weak_evidence`, the log says `ROLES UNCERTAIN`, and the estimate with the roles swapped is reported
   (`contamination_fraction_of_{reads,nucleotides}_other_role` in `_contamination.tsv`, `contamination_{reads,nucleotides}_other_role[_lo95,_hi95]` and
   `endogenous_source_other_role` in `_summary.tsv`; conditional on the best genome pair). A `not_detectable` result is never changed. The endogenous
   genome (step 8) is still called for the reported endogenous genome.
8. **Endogenous genome**: Schmutzi's joint endogenous/contaminant base model per alignment column — each read is endogenous with a
   probability from its deamination and length (prior counted once), the contaminant's base has an informative prior from the placed
   contaminant haplotype — repeated **1000 times**, each replicate drawing the contamination rate and the damage profile from their
   posteriors. `conscons` merges the replicates into per-base and per-insertion posteriors.

## Outputs (prefix = `-o`)

| file | content |
|---|---|
| `_endogenous.fa`, `_endogenous.q30.fa`, `_endogenous.q50.fa` | unfiltered consensus; bases with PHRED ≥ 30 / ≥ 50 (others N). Insertions are included when their posterior ≥ 0.5 |
| `_endogenous_positions.tsv` | per alignment column: consensus, PHRED, P(A,C,G,T,gap), replicate agreement, position in the unfiltered FASTA |
| `_endogenous_insertions.tsv` | per insertion: posterior over replicates |
| `_contamination.tsv`, `_summary.tsv` | estimates (reads / nucleotides), sources, model, detection, role check (`role_check`, `roles_uncertain`, the estimate with the roles swapped), run diagnostics (sampler fraction, Rhat, chains kept, ...) |
| `_models.tsv` | model A vs B: log-likelihood (pile-based), weight, DIC, fractions, Rhat, chains kept |
| `_placement.tsv`, `_placement_samples.tsv` | pile-based placement of both genomes on the whole tree (posterior mass per node); thinned posterior sample. When the refined pair is rejected and the starting pair is kept, each role is a point mass on the reported node. (Before grid_v25 the rows were empty in that case, and were written under the wrong role when the role test made the second genome the ancient one.) |
| `_placement_mcmc.tsv`, `_placement_mcmc_samples.tsv` | the sampler's placement (node + position along the branch), not written with `--no-mcmc` |
| `_damage.tsv`, `_damage_overall_{5p,3p}.prof`, `_model{A,B}_{endogenous,modern}_{5p,3p}.prof` | damage counts/fits and the profiles used |
| `_scan.tsv` | contaminant search (only if it ran): best clade representatives, their log-likelihood gain and mixture fraction |
| `_scenarios.tsv` | every scenario that was scored (spread selection, the two MCMC models, the pile test of the final pair under both roles): endogenous / contaminant genome, start and final contamination, log-likelihood and its difference to the other role (the degree of confidence) |
| `_damage_by_group.tsv`, `_fragment_lengths.tsv` | damage by distance from the read end and insert-size histogram for all reads and for the reads that belong to the endogenous (responsibility ≥ 0.5) and to the contaminant genome; plotted by `share/vgan/plottingScripts/plot_ajvar_profiles.py --prefix <out>` |
| `_k_models.tsv` | k = 1 / k = 2 likelihood report (reporting only, see below): comment lines (`#`) with the definitions, then one table, one row per hypothesis (log-likelihood, difference to k = 1, `fraction_second_class`, `pi_at_boundary`, BIC, `matches_ajvar_call`) |
| `_k1_placement.tsv` | the 10 best tree nodes of the k = 1 placement of that report and their log-likelihood difference to the best |
| `_rpvg_k1_haplotypes.txt` | RPVG with k=1 (only with `--candidate-search spread*` and a degenerate k=2 pair) |
| `_replicates.txt.gz` | all replicate calls (input of `conscons`) |
| `_rpvg_*.txt`, `_engine.log` | RPVG output, engine log |

PHRED is −10·log₁₀ P(call wrong), merged over the replicates, so uncertainty about the contamination rate and the damage is included.
The columns of the frame are the alignment columns of the reference path `H2a2a1` (rCRS-like, 16 584 columns incl. alignment-only ones);
the FASTA is the called genome in its own coordinates (deleted columns are omitted, called insertions are added).

## The k = 1 / k = 2 likelihood report (`_k_models.tsv`)

ajvar also scores explicit one-genome and two-genome hypotheses on the same reads and the same observations (every aligned base and read gap at a
fixed set of columns that depends only on the database: the ends of the alignment and the surroundings of length-unstable columns, i.e. columns where
at least 1 % of the tree's sequences have a gap or an N, are left out; about 95 % of the columns are kept), so that their log-likelihoods can be
compared directly. This is a report only: none of ajvar's estimates, roles or calls depends on it.

| hypothesis | meaning |
|---|---|
| `k1` | one ancient genome g1: the best tree node of a whole-tree placement (`_k1_placement.tsv`), corrected where the reads show a clear majority base |
| `k2_same_genome` | g1 as both the ancient and the contaminant genome: only the damage class and the fragment-length class differ (the control) |
| `k2_k1genome_ancient` | g1 endogenous (ancient) + the best contaminant over the whole tree |
| `k2_k1genome_contaminant` | g1 contaminant (modern) + the best endogenous genome over the whole tree |
| `ajvar_pair_genome1_ancient`, `ajvar_pair_genome2_ancient` | ajvar's own final pair in both roles (chosen by ajvar's test at the differing columns, not re-optimized here) |
| `k1_tree_node_unrefined` | k1 with the raw tree node sequence |
| `k1_modelK`, `k2_modelA`, `k2_modelB` | MCMC mode: the TrailMix sampler's per-read likelihoods for a one-source model K (started at g1) and for models A and B (each a different genome pair) |

In the two `k2_k1genome_*` rows g1 itself is also a candidate partner. When no other genome beats it by at least 1e-4, the partner is
`none` and the row equals `k2_same_genome`. g1's own raw tree node is never a partner.

How to read it:

* The differences are **descriptive comparisons of the maximized log-likelihoods of fixed hypotheses, not calibrated tests**. The partner is
  maximized over ~12 850 tree nodes, so differences of several log-likelihood units arise without any contamination.
* `k2_same_genome − k1` is what a second fragment-length / damage class buys, without any second genome. Real length distributions are not
  log-normal, so it is usually positive. In the round-3 test set (23 samples) it was 4.5 to 22.2 on the five clean samples and up to about 1040 on contaminated
  ones (344 on a sample with 1 % published contamination).
* `k2_k1genome_ancient − k2_same_genome` and `k2_k1genome_contaminant − k2_same_genome` are what a different genome buys on top of that, with g1 as
  the endogenous or as the contaminant genome. They are ≥ 0 by construction. They can be small or zero for real contamination: the second class may
  already absorb the contaminant's reads, or the contaminant may differ from g1 at only a few covered columns. In the same test set they were
  +5.9, +82.7 and +96.2 on three samples with no or < 0.5 % published contamination.
* `fraction_second_class` (column) and the `fraction_second_class_*` summary keys are the maximum-likelihood mixture weights of the modern /
  contaminant class under each hypothesis. **They are not contamination estimates.** On clean samples they are the weight of a second length /
  damage class (0.5 % to 87 % of the reads in the test samples). ajvar's contamination estimate is `contamination_reads` in `_summary.tsv`. `pi_at_boundary = yes`
  means the fit ran to the end of the searched range.
* **ajvar's contamination call is its detection rule** (`contamination_detected`), not these differences and not the BIC column. The observations
  are treated as independent and a placement is a choice among ~12 850 tree nodes counted as one parameter, so small systematic misfit gives large
  differences, and the BIC is not a detection call.
* When the report and the detection rule disagree, `_k_models.tsv` carries a `# NOTE:` line and the log a `WARNING` line. This happens when
  contamination is detected but no k = 2 row exceeds k1 by 25 log-likelihood units, or when it is not detected but a `k2_k1genome_*` row exceeds
  `k2_same_genome` by 25 or more.
* Sampler rows and pile rows are on different scales and must not be compared with each other.

Summary keys (`_summary.tsv`, after `consensus`; log-likelihoods with 12 significant digits): `k1_genome`, `logL_k1`, `logL_k2_same_genome`,
`logL_k2_k1genome_ancient`, `k2_k1genome_ancient_partner`, `fraction_second_class_k2_k1genome_ancient`, `logL_k2_k1genome_contaminant`,
`k2_k1genome_contaminant_partner`, `fraction_second_class_k2_k1genome_contaminant`, `logL_ajvar_pair_genome1_ancient`, `logL_ajvar_pair_genome2_ancient`,
`fraction_second_class_ajvar_pair_genome1_ancient`, `fraction_second_class_ajvar_pair_genome2_ancient`, `ajvar_pair_genomes`, `sampler_logL_k1`,
`sampler_logL_k2_A`, `sampler_logL_k2_B`. A partner key is `none` when g1 itself is the best partner. Keys are NA when not computed, e.g. the
sampler keys with `--no-mcmc`, or `sampler_logL_k1` with `--no-k1-model`.
Model K (MCMC mode) adds one more sampler run, a little shorter than model A or B. `--no-k1-model` skips it; the model A / B rows are still written.

Length-conditional columns (appended to every row of `_k_models.tsv`): `logL_lencond`, `delta_lencond_vs_k1`, `logL_lenfree`,
`fraction_second_class_lencond`, `length_slope_b`, `partner_lencond`. In the columns above, each class has its own log-normal length density, so a
second class can gain from the shape of the length distribution alone. Here every row uses the same length model: the empirical length distribution of
the scored reads (the same constant in every row), with the class weight a logistic function of the standardized log length,
w_j = 1 / (1 + exp(-(a + b z_j))), where a is set so that the mean of w_j is pi. Both b (|b| <= 15) and pi are maximized. With equal per-read terms, two
classes cannot gain over k1. `logL_lenfree` is the value at b = 0 (sequence and damage only). `length_slope_b < 0` means the modern / second class holds the
longer reads. `partner_lencond` is the `k2_k1genome_*` partner re-evaluated under this model (`none`: g1 itself is as good within 1e-4). Summary keys
(appended): `logL_lencond_k1`, `logL_lencond_k2_same_genome`, `logL_lencond_k2_k1genome_ancient`, `logL_lencond_k2_k1genome_contaminant`,
`logL_lencond_ajvar_pair_genome1_ancient`, `logL_lencond_ajvar_pair_genome2_ancient`, `length_slope_b_k2_same_genome`. These comparisons are descriptive,
as above. Details: `bench/k_models/LENGTH_CONDITIONAL.md`.
The last column, `length_slope_at_boundary`, is `yes` when the maximizing |`length_slope_b`| is at the bound 15 (within 0.01 %), i.e. the class
weight would become even more length-dependent (a nearly length-determined split of the reads); `NA` where no slope is fitted.

## Performance and reproducibility

**Speed.** Since grid_v18 (December 2026) the likelihood computations are much faster on high-coverage data and give **the same values as before**,
bit for bit: the MCMC precompute stores each read's columns once and shares them between models A, B and K, the chains use tabulated substitution
rows and reuse the per-read sums of an unchanged source, and the pile evaluates emissions once per observation type and reuses per-read terms between
neighboring tree nodes. Every sum keeps its order (reads in read order, columns in column order). Wall time and peak memory at `-t 4`, with RPVG
output reused (RPVG itself is unchanged and adds its own time):

| input | before | now | peak memory now |
|---|---|---|---|
| `--no-mcmc`, 18k reads (Mezmaiskaya) | 1:45 | 1:06 | 8.9 GB |
| `--no-mcmc`, 162k reads (Mezmaiskaya, all reads) | 8:20 | 3:39 | 11.8 GB |
| MCMC mode, 18k reads | 8 h 41 min, 56 GB | 13 min | 10.7 GB |
| MCMC mode, 162k reads | not run | 1 h 53 min | 12.4 GB |

In MCMC mode the precompute of each model now takes seconds (it took more than an hour per model on 18k reads); the chains are the main cost (about
3-5 min per model on 18k reads, about 0.05 s per iteration and chain) and grow linearly with the number of reads (25-45 min per model on 162k reads).
Memory is dominated by loading the graph (about 9 GB) and no longer grows much with the number of reads.

**Read order.** The mapper writes the alignments in the order in which its threads finish, so earlier versions gave results that depended on `-t` in
the last digits (and could flip near ties). ajvar now puts the alignments back into the order of the reads in the FASTQ input (two FASTQ files: read
pairs in file order) before anything else uses them. Results are therefore the same at any `-t`. A GAM given with `-g` is used in its own order.
`vgan trailmix` applies the same rule to FASTQ input. Earlier results are reproduced exactly wherever the old run happened to see its reads in
input order (all tested inputs up to about 33 000 reads at `-t 1`); above that, old `-t 1` runs saw a rotated order and differ in the last
printed digits.

**`--seed N`** fixes every random choice: the damage bootstrap, the contaminant search, the consensus replicates and, new in grid_v18, the MCMC
chains (one random stream per chain, derived from N and the chain index). With a fixed seed, all outputs are identical between runs and across `-t`,
except the run-time columns of `_models.tsv` (`precompute_s`, `mcmc_s`) and the progress lines of `_engine.log`. Without `--seed` (the default)
the chains, the bootstrap intervals and the replicates are random, so the sampler's numbers (DIC, Rhat, sampler fraction) vary slightly from run to run.

## Notes and limitations

* One contaminant haplotype is assumed (as in Schmutzi); contaminant deamination is modeled as κ × the endogenous profile.
* Two genomes closer than ~30 differing columns (about 0.2 %) cannot be told apart from private variation of the endogenous genome: such a
  contaminant is not detectable; the result is 0 with an upper limit when that limit is small, otherwise an indicative estimate flagged
  `weak_evidence` / `no_information` (see `estimate_quality`).
* The default graph contains haplotypes named `MK388903` (Chagyrskaya 8) and `MT576653` (Denisova 21): benchmarks on those two
  individuals are optimistic for tree placement.
* `share/vgan/tmfiles/pantranscriptome.txt` in this checkout lists only 128 haplotypes (it is the publication file) and would make RPVG
  abort on the 12 852-haplotype graph; ajvar detects that and writes a correct one in its tmp directory instead of touching the shared file.
* Runtime on the large graph, 4 threads: RPVG ≈ 6 min on a few thousand reads; everything else see "Performance and reproducibility"
  (`--no-mcmc`: RPVG + about a minute on 18k reads; MCMC mode: about 15 min on 18k reads).
