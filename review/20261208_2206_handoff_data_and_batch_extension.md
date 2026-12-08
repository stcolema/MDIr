# Handoff: real data for mdir, and whether to add a batch hierarchy (2026-12-08)

This is for an agent that will have access to `stcolema/MDIr`, the R package
`mdir`, and to the user's batch-correction repository. I have not seen the second
repository; the user describes it as a model for batch correction, and mdir's
`mdir-workflow` vignette lists the argument names it shares with `batchmix`.
Your job is to assess the best next steps. You are not given a finished plan to
carry out.

Below, "verified" means I checked it in this session; everything else is a lead.

## 1. The question

The user wants to apply MDI to real data and to consider extensions for new
domains: other likelihoods, and a hierarchy for batches. The reference application
is the user's PLOS Computational Biology (2025) paper, with Breckels and others. It
integrates *Toxoplasma gondii* hyperLOPIT spatial proteomics with a cell-cycle
expression time series and links gene products across the two.

## 2. State of mdir

The `develop` branch is at 0c3ec32.

- **Views.** `types` are `"G"` (diagonal Gaussian), `"MVN"`, `"C"` (categorical) and
  `"GP"`, plus `"TAGM"` and `"TAGPM"`, which add an outlier component.
  `R/checkTypes.R` holds the list.
- **Semi-supervised views.** Use `fixed`. Unobserved items are `NA`. Components
  without an observed class are exchangeable, so summaries report the observed
  classes plus a summed `"new"` column.
- **Moves.** There is a Gibbs or collapsed slice update for phi; joint label redraws
  across views (`joint_allocation`); split-merge within one view (`split_merge`); and
  parallel tempering (`betas`). There is also SMC (`smcMDI()`, `smcReplicates()`).
  Split-merge and tempering require conjugate, complete-data `"G"`, `"MVN"` or `"C"`
  views (see the `@param` text in `R/callMDI.R`).
- **Cost.** The normalising constant is an exact partition sum, O(3^L) in the number
  of views L. It overflows a double near phi = 370 when there are 16 views. Ten or
  more views are expensive.
- **Correctness (verified).** `review/20261208_0439_sampler_review.md` checks the
  sampler against an exact posterior and finds no bias. Its script is
  `review/20261208_0439_exact_posterior_check.R`. The full suite passes: 232 tests,
  0 failures, 0 skipped. One caution: install from a clean build. A library
  installed from a working tree with stale `src/*.o` files was 2.5 times slower.
- **Known open problem (verified).** In the multimodal vignette's problem, about one
  tempered run in five (13 of 60 seeds) has a chain stuck in an "aligned split": a
  cluster split the same way in two strongly associated views. A longer run does not
  remove it. Whether that mode holds posterior mass is unresolved. Expect the same on
  real data with strongly linked views, and read the diagnostics per chain.

### Where a new likelihood or batch layer plugs in

| Piece | File |
|---|---|
| Density interface | `src/density.h` (`density` class: `sampleKthComponentParameters`, `logLikelihood`, `itemLogLikelihood`, `simulate`, `swapComponents`, `sampleMissingForObservation`, the pooled-hyperparameter hooks) |
| Collapsed marginal for split-merge and tempering | `density.h`: `hasCollapsedMarginal()`, `emptyStats()`, `addItemToStats()`, `logMarginalLikelihood(stats, beta)` with `collapsedStats {n, s, S2}` |
| Existing densities | `src/gaussian.cpp`, `src/mvn.cpp`, `src/categorical.cpp`, `src/gp.cpp` |
| Construction | `src/densityFactory.cpp` (enum switch), `R/checkTypes.R` |
| Outlier components | `src/outlierComponent*.cpp`. `src/mvt.cpp` is a global multivariate t used only as the TAGM outlier density, not a cluster density |
| Predictive and post-processing | `src/predictive.cpp`, `R/predictMDI.R`, `R/predictiveChecks.R`, `R/pointwiseLogLik.R` |

## 3. Candidate data

| Data | What it is | Status |
|---|---|---|
| `pRolocdata::Barylyuk2020ToxoLopit` | *T. gondii* hyperLOPIT (Barylyuk et al. 2020, Cell Host Microbe 28:752) | Bioconductor reachable from the session container (verified). Package not installed or loaded |
| GEO GSE19092 | Behnke et al. 2010 tachyzoite cell-cycle microarray (PMID 20865045) | Verified. The series matrix downloads: about 9,040 probe sets; asynchronous, blocked, then hourly release, in duplicate |
| `pRolocdata` U2OS sets | `hyperLOPITU2OS2017` (2 replicates × 2 TMT 10-plexes, 40 channels); `lopitdcU2OS2018` (3 replicates × 10 fractions) | Documentation read, not loaded |
| *P. falciparum* schizont hyperLOPIT | bioRxiv 10.1101/2025.11.27.690946; two independent experiments, about 3,000 shared proteins; PRIDE PXD070842 | Preprint. Processed tables not located. PRIDE was unreachable from the container |
| *P. falciparum* intraerythrocytic cycle | Bozdech et al. 2003, PLoS Biol 1:E5; 48 hourly microarray points | Paper confirmed, data location not checked |
| Five *Plasmodium* species | Siau et al. 2023, Cell Reports 42:113419; over 12,000 proteins, fractionation-based | Paper confirmed, supplementary tables not located |

## 4. The argument, including where it went wrong

**First step: replicate the *Toxoplasma* analysis with the current mdir.** It checks
the reworked package on the data the method was published on, gives a baseline for
any extension, and both datasets are reachable. Gene identifiers link the two
views; items present in only one view are missing whole views, which the sampler
imputes. This is still my recommendation.

**Where a batch hierarchy belongs.** A batchmix-style batch effect (shift and scale
per batch) concerns *items* that are split across batches and measured on the
*same features*: patients processed at different sites, cells from different donors
or runs, samples on different plates. When MDI clusters genes or proteins, the
common structures are different:

- **LOPIT replicates and TMT plexes are blocks of columns.** Every protein is
  measured in every block, and the blocks are different fractions. That is several
  views of the same items, or concatenated columns, not items in batches.
- **The *P. falciparum* hyperLOPIT has the same structure.** Its two experiments
  were concatenated into 20 fractions.
- **Technical effects in a gene-by-time-point microarray act on columns.** A shift per
  column common to all items is absorbed by the cluster means and barely affects a
  clustering of items.

I earlier recommended testing the batch hierarchy on the U2OS replicates. That was a
mistake for this reason; those data test "replicates as views", not batches. Before
designing anything, check which candidate data have items nested in batches over a
shared feature space.

- **Likely yes:** patient-level multi-omics across centres (TCGA tissue source sites
  or plates), single-cell data across donors and runs, cell lines processed in
  batches. Proteins identified in only some experiments on an aligned fraction
  design might also qualify.
- **Likely no:** the *Toxoplasma* pair, and LOPIT replicate structures generally.

**Two baselines to beat before building a joint model:**

- Batch-correct each view with the user's model, then fit mdir to the corrected
  data. This propagates no uncertainty, but it is cheap.
- For column-block replicates, enter each replicate as its own MDI view. phi between
  replicate views then measures their agreement. This raises L, and the cost grows
  as 3^L.

**A joint model.** A batch layer inside a view does not touch the coupling across
views or the partition sum, so it is local to the density classes. The question
that decides how much of the sampler survives is conjugacy. For example, take
`x_n ~ N(mu_k + m_b, lambda_b Sigma_k)` with a scalar scale per batch, or a
diagonal Gaussian with a known variance scale per item. Given the batch parameters,
these are weighted observations with known weights, and normal-inverse-gamma
(normal-inverse-Wishart) conjugacy holds. In that case:

- `collapsedStats` would carry the weighted sums: the sum of 1/lambda,
  sum x / lambda and sum x x' / lambda, after subtracting `m_b`.
- The per-item Jacobian `lambda_b^{-P/2}` does not depend on the partition and
  cancels from split-merge ratios.

I derived this here without checking it against code or a reference; verify it. A
per-feature batch scale on the covariance of an MVN view, `S_b^{1/2} Sigma_k
S_b^{1/2}`, makes the mean batch-dependent after whitening, and I believe it breaks
the joint conjugacy. Split-merge and tempering would then have to be disabled for
that view or redesigned. Check which form the user's model uses.

**Identifiability.** Batch shifts and cluster means are confounded when a cluster
appears in one batch only. Marker items (semi-supervision) present in several
batches identify the shifts; a prior centred at zero shrinks them otherwise. This
is a statistical precondition to check on each dataset: tabulate markers by batch.

**Other likelihoods**, in the order I would rank them; the ranking is my judgement:

1. A compositional treatment of LOPIT profiles. Fractions are row-normalised. Try
   a log-ratio transform before fitting first. Build a Dirichlet or logistic-normal
   density only if the transform measurably changes the classifications.
2. A multivariate t cluster density, which the user's batch model may already have.
3. Poisson or negative binomial views for counts. These have no conjugate prior, so
   no split-merge or tempering without data augmentation. That means more work and
   slower mixing.

## 5. A suggested evaluation plan

- **Simulation first.** Simulate with known batch effects (shift and scale,
  balanced and confounded designs) and with known associations between views.
  Compare:
  - mdir on uncorrected data;
  - two-stage correction, then mdir;
  - the joint model, if built.

  Measures: ARI with the truth, the calibration of class probabilities on held-out
  markers (Brier score, reliability), coverage of phi, and the cost per effective
  sample.
- **Real data.** Hold out markers, then check accuracy and calibration, posterior
  predictive checks per view, and loo across model variants. Use
  `pointwiseLogLik()` and read the Pareto k values.
- **Diagnostics.** Read rank-normalised Rhat and ESS per chain, and compare across
  independent runs (`compareRuns()`). Expect stuck chains in strongly associated
  views (section 2).

## 6. Not verified

- The user's batch model: its exact form, priors and conjugacy.
- Whether processed tables exist for the *P. falciparum* hyperLOPIT and the
  five-species study.
- Orthology mapping for any comparison across species.
- Whether the PLOS Computational Biology paper's code and processed inputs are
  public. Check with the user or in the paper before rebuilding them from raw data.

## 7. Working conventions the user expects

- Be rigorous and critical, with confidence stated; no flattery; correct your own
  earlier claims when the evidence changes them.
- Cite checked sources, never invented ones.
- Write in British or Hiberno-English, without emojis.
- Never overwrite files: write versioned copies named `YYYYMMDD_HHMM` in local time
  (this convention is used in `review/`).
- Follow your session's git instructions on branches and pushing. Create no pull
  request unless the user asks.
