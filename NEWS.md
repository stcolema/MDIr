# mdir (development version)

## Numerics and efficiency of the C++ core

* Seeded results differ from earlier versions. Gamma draws now come from R's own generator
  (`R::rgamma()`), and the Beta, Dirichlet and inverse-Wishart draws are built from it. Before, they came from
  armadillo's `randg()` and `iwishrnd()`, which under RcppArmadillo seed a new `std::mt19937_64` from a single 31-bit
  integer drawn from R at every call and then use `std::gamma_distribution` or `std::chi_squared_distribution`. The
  algorithms of those are left to the C++ standard library, so the same `set.seed()` gave different chains with
  libc++ (macOS) and libstdc++ (Linux, Windows), and each draw was a function of a 31-bit integer. `set.seed()` now
  gives the same chain on every platform. The inverse-Wishart draw uses the Bartlett decomposition with an exact
  triangular solve, so it is correct for any number of degrees of freedom above `P - 1`, including non-integer values
  below the dimension, where armadillo truncated them. (The sampler uses at least `P + 2`; very close to `P - 1` the
  draws are so ill-conditioned that they need not be numerically positive definite.) Seeding
  a new generator at every draw was also slow: with 30 items, four univariate views and 20 components per view, a
  sweep now takes about half the time it did.
* The Gamma generator that draws several values at once (used for the initial phis and masses) now has the floor at
  the smallest positive normal double and the argument checks of the single-draw version; with a shape below about
  0.01 it could return exactly zero.
* The categorical sampler, and the resampling of `smcMDI()`, could return an index of probability zero when rounding
  left the uniform draw above the cumulative sum. They now return the last index with positive probability.
* The MDI normalising constant is computed on the linear scale and overflows once the product of `1 + phi` over the
  pairs of views exceeds the largest double: with every phi equal, near phi = 370 for 16 views and 4.7e4 for 12
  views. A run that reached this stopped with an error that blamed the mass prior. It now stops with an error that
  names the cause and gives the number of views and the largest phi. `?mdiPrior` describes the region, and the cost
  of the exact calculation for many views.
* The collapsed (`"slice"`) phi update computes the normalising constant once per sweep and finds its value at
  `phi = 0` from it, rather than from a second exact sum for every pair of views. It samples the same distribution
  and costs about the same as the `"gibbs"` update: 0.027 s instead of 0.069 s per sweep with 12 views of 20
  components, and 0.29 s instead of 0.71 s with 14.
* `weightedPSM()` counts the weighted co-clustering in C++: 0.03 s instead of 5.8 s for 200 draws of 800 items with
  200 distinct labels, with the same result to rounding. `createSimilarityMat()` has a new `weights` argument for this.
* The outlier indicators are recorded in C++ only for views with an outlier component; `outliers` keeps its shape
  (draws x items x views, zero in views without outliers), but the run no longer holds a second full-size copy.
* Prior draws of the labels (`simulatePriorPredictive()`, the start of `smcMDI()`) find each item's joint component
  by binary search instead of a linear scan, with the same draws for the same seed: 0.27 s instead of about 2.6 s
  per prior predictive dataset with 2000 items, 4 views and 45 components.
* The class probabilities of an item (`predictMDI()`) build the tables of the partition sum once for all views.
  The results are unchanged, and the cost halves with 8 views.

## Breaking: semi-supervised summaries report identified quantities only

* In a semi-supervised view the components that hold an observed class are anchored, but the others (the "extra"
  components of the overfitted mixture) are exchangeable, and the sampler's label-swap move permutes them within a
  chain; different chains need not agree either. The mean of one extra component's column was therefore not
  identified, and taking `pred` as the argmax over all `K` columns could split one unobserved cluster across codes or
  merge different ones (two clusters whose components were swapped between two chains were merged).
* **The shape of `allocation_probability` has changed.** For a view with `C` observed classes and `K > C` components
  it is now `N x (C + 1)` instead of `N x K`, in `processMCMCChain()`, `processMCMCChains()`,
  `predictFromMultipleChains()`, `compileConsensusClustering()`, `processMixtureModelChain()` and `calcAllocProb()`: a
  column for each observed class (named by its code), then a column `"new"`, the probability of belonging to a class
  not among the observed ones. Each draw's sum over the extra components does not depend on how they are labelled,
  so this column can be averaged over draws and pooled across chains. With `K = C` there is no `"new"` column. The
  `class_probability` of `predictMDI()` is collapsed in the same way.
* `prob` is the row maximum of that matrix; for an item predicted to an unobserved class it is the probability of
  belonging to any unobserved class, not to its particular cluster. `pred` is the code of the most probable observed class; items whose most
  probable column is `"new"` are split into clusters by `salso::salso()` on their own allocations in the view (pooled
  across chains where applicable; their co-clustering with each other only, so that a partition of all items cannot
  place them with an observed class and so give them a cluster their co-clustering does not support), and the clusters get the codes `m + 1`, `m + 2`, ... in order of first appearance, where
  `m` is the largest code observed in any view. This adds one `salso::salso()` call per semi-supervised view that has
  such items. `predictFromMultipleChains()` clusters them once, on the pooled draws.
* The raw per-draw probabilities (`allocation_probabilities`, `N x K x draws`) are kept; their extra columns are not
  identified. Fits now record `n_observed_classes`. Fits made before it was recorded are summarised over all `K`
  columns as before, with a message.

## `K_max`

* A single `K_max` is now used for every view in `callMDI()`, `callMDIWritingToFile()`, `runMCMCChains()`,
  `runMCMCChainsSavingToFile()`, `fitMDI()`, `smcMDI()`, `smcReplicates()`, `adaptLadder()` and
  `simulatePriorPredictive()`; before, a scalar with several views failed with "missing value where TRUE/FALSE
  needed". Any other length than 1 or the number of views, or a value that is not a positive integer, is an error
  with a clear message.
* The default `K_max` is now `min(floor(N / 2), 50)` per view instead of `floor(N / 2)`. Data sets with up to 101
  items are unchanged; larger ones no longer pay `O(N)` components per item and sweep, and their results under the
  default differ from earlier versions (fewer components, so a different model and random stream).
* After the run, `callMDI()` (with `check_prior = TRUE`), `runMCMCChains()`, `fitMDI()`, `callMixtureModel()` and
  `readInSavedSamples()` give a message if a view has all its components occupied in more than 5% of the second half
  of the saved draws (the first half is treated as burn in, since the start is drawn from the prior and often fills
  every component; runs with fewer than 20 draws in that half are not checked): the overfitted-mixture argument
  (Rousseau and Mengersen, 2011) needs more components than occupied clusters.
  `options(mdir.quiet = TRUE)` silences it.

## Semi-supervised fits written to file

* `readInSavedSamples()` now gives semi-supervised views the per-draw class probabilities `processMCMCChain()` needs
  (observed classes plus `"new"`). `callMDIWritingToFile()` now writes them, Rao-Blackwellised and collapsed, to
  `MDIAllocProbSample<s>.bin` beside each sample (equal to what `callMDI()` records for the same seed). For runs
  written before this change they are the frequencies of the saved allocations, with a message that this is a Monte
  Carlo estimate with a higher variance than the Rao-Blackwellised one. `readInSavedSamples()` also computes `N_k`.

## Unobserved items: `NA` instead of placeholder codes

* With `initial_labels_as_intended = FALSE`, the labels of the unfixed items of a semi-supervised view are ignored,
  and they may now be `NA` (`NA` is still an error for fixed items, and anywhere with
  `initial_labels_as_intended = TRUE`). A placeholder code given only to unobserved items is not reserved and could
  equal a code of a new cluster.
* `prepareMDILabels()` has a new argument `unknown`: labels equal to any of its values become `NA` and are left out
  of the class map. The README example uses `prepareMDILabels(..., unknown = "unknown")`.

## Corrected: underflow when the best-fitting component has a tiny weight

* The marginal likelihood of an item (the `joint_likelihood` trace, `pointwiseLogLik()`, the log predictive of
  `predictMDI()`) and its class probabilities rescaled each view's column of `w * g` by the largest log-likelihood
  alone. When the component that fits best has a tiny weight, as an empty component often does, the product across
  views underflowed: three views with weight `1e-200` on the best component and a likelihood gap of 400 nats gave a log
  marginal of `-Inf` (exact value `-1200`) and class probabilities of `NaN`. Each column is now rescaled by its largest
  entry of `log(w) + log(g)`, which leaves the result unchanged up to rounding on ordinary inputs.
* The joint allocation move (`joint_allocation`) rescaled in the same way. It could not stop, but when the best weight
  was subnormal (an empty component at the floor of `rGamma()`) the other entries were rounded to a few multiples of
  the smallest double and the draw was biased. It now uses the same rescaling.
* The rescaling first scales each column by its largest log-likelihood, which needs no log of the weights, and works
  on the log scale only when the largest entry is then below `1e-200`; anything lost to underflow on the direct
  route is below `1e-108` of the largest entry. This keeps the cost per item as it was.
* A `NaN` weight, or a `NaN` log-likelihood of a component with positive weight, gives a `NaN` marginal likelihood
  and `NaN` class probabilities, as before; it is not treated as a component the item cannot belong to.

## Post-processing fixes

* `processMCMCChain()`, `processMCMCChains()`, `predictFromMultipleChains()` and `processMixtureModelChain()` failed
  when the burn in left a single saved draw per chain: the allocations of a view dropped to a vector and `salso::salso()`
  stopped with a Rust panic (`calcFusionProbability()`, the PSM and the GP hyperparameters had the same problem). A
  single draw is now kept as a one-row matrix, and the point estimate of an unsupervised view is that draw, relabelled
  1, 2, ....
* Semi-supervised views now report `pred` in the class codes of `initial_labels`. Before, the observed classes were
  renumbered 1, ..., C in sorted order, so observed codes 1, 3 and 5 came back as 1, 2 and 3 and the fit held nothing
  to translate them back. The fit (`callMDI()`, `callMDIWritingToFile()`, `callMixtureModel()`) now records
  `class_map`, the code of each component, and `pred` from `processMCMCChain()`, `predictFromMultipleChains()`,
  `compileConsensusClustering()` and `processMixtureModelChain()` uses it. Components that hold no observed class
  are given the codes `m + 1`, `m + 2`, ..., where `m` is the largest code observed in any view, so that they cannot
  equal a class observed in this view or another (views often share one coding, as from `prepareMDILabels()`); a
  code given only to unobserved items, such as an "unknown" placeholder, is not reserved (use `NA`, see above). The columns of
  `allocation_probability` and of the `class_probability` of `predictMDI()` are named by code. If every
  semi-supervised view observes the same codes 1, ..., C the output is unchanged apart from the column names; other
  codes (0-based codes, codes with gaps, or views observing different sets of classes) now give different `pred`
  values. Fits saved without `class_map` are processed as before apart from the column names, which are 1, ..., K.
  `predictFromMultipleChains()` and `compileConsensusClustering()` stop if the chains record different codes. The
  accepted codes are unchanged (integers no larger than `K`; see `initial_labels` in `?callMDI`). Fits written to file
  by `callMDIWritingToFile()` record `class_map` (semi-supervised views of such fits can be processed since the
  change above).
* The default `point_estimate_method` of `processMCMCChain()`, `processMCMCChains()`, `predictFromMultipleChains()`,
  `processMixtureModelChain()` and `processMixtureModelChains()` is now `"mean"`, as in `compileConsensusClustering()`
  and `calcAllocProb()`. Element-wise medians of the sampled allocation probabilities need not sum to one (the draws
  (1, 0, 0), (0, 1, 0) and (0, 0, 1) have medians (0, 0, 0)), so `prob` was not always a probability and `pred` could
  be decided by a tie between zeros. `"median"` is still available.
* `processMixtureModelChain()` now handles Gaussian process models (the GP hyperparameters were not wrapped as a
  list per view and processing failed) and keeps `N_k` in the components x views x draws layout of `callMDI()`; it
  used to be draws x views x components, so the burn in removed components instead of draws.
* `calcAllocProb()` stops for an unknown `method` instead of returning `NULL`, and `pointwiseLogLik()` warns that
  `burn` is ignored for a chain that has already been through `processMCMCChain()`.

## A hierarchical prior on the precision of the component-mean prior

* `densityPrior()` has two new arguments, `kappa` (default `0.01`, the value that was hard-coded) and
  `kappa_range` (default `NULL`). `kappa_range = c(lo, hi)` gives the precision `kappa` of the conjugate prior
  `mu_k | Sigma_k ~ N(xi, Sigma_k / kappa)` a log-uniform hyperprior on `[lo, hi]`, shared by the components and
  sampled in every sweep from its full conditional given the occupied components, a Gamma distribution truncated to
  the range. It applies to the `"MVN"`, `"TAGM"` and `"G"` densities, is a pooled hyperparameter (the last column of
  `pooled_hyperparameters`), is drawn from its prior at the start and by `smcMDI()`, and travels with the state in
  tempering exchanges. The default is unchanged and output at the default is bit-identical to the previous version.
* Why: with `kappa = 0.01` the prior standard deviation of a component mean is ten of its own standard deviations, so
  the marginal likelihood of a partition penalises a component far from the grand mean. In a one-dimensional example
  with eight well separated pairs of sub-clusters the posterior probability that the left-most pair splits was 1.00 with
  one, two or four identical pairs present and 0.00 with eight. A log-uniform hyperprior on `[1e-6, 1]`, a fixed
  `kappa = 1e-4` and an independent normal prior on the mean all remove this, and agree on the separation at which a
  single pair splits to within about 0.2 standard deviations (sub-clusters of 3 to 40 items). See `?densityPrior`.

## Guards against underflow of the component weights

* A mass prior that puts almost all of its probability near zero (for example `mdiPrior(mass_shape = 1, mass_rate = 1e3)`)
  made about a third of the runs fail in the first sweep with `randg(): incorrect distribution parameters; a and b
  must be greater than zero`. The prior weights `Gamma(mass / K, rate)` are then astronomically small and `rGamma()`
  floors them at the smallest positive double, so the normalising constant `Z` is a few times that floor; the
  strategic latent variable `v ~ Gamma(N, Z)` overflows, and the next conditional has an infinite rate. Between 1% and 2% of
  runs with `mdiPrior(mass_shape = 1, mass_rate = 10)` failed in this way (4 of 240, 2 of 200 and 1 of 200 seeds).
* Runs that did not fail were not necessarily right: with the weights at the floor, `log(w)` no longer reflects the
  component counts and the sampler used weights that ignore them until the mass recovered.
* The start is now drawn again from the prior whenever the normalising constant, or the largest weight of any view, is
  below `1e-200` (after 1000 failed attempts the run stops and says why). Draws that pass use no extra random numbers, so
  output for the default prior is bit-identical to the previous version (checked for 200 seeds), and so is output for
  `mdiPrior(mass_shape = 1, mass_rate = 10)` except for the seeds that failed or started below the threshold. This truncates the
  starting law, not the model; `smcMDI()` therefore draws its particles from the prior restricted to representable starts.
* Every sweep now checks the same condition and stops with an error that names the cause, instead of continuing with
  weights that the floor has distorted. `rGamma()` reports invalid or overflowing arguments with their values (a zero
  rate used to return `Inf` silently).
* The weight scale is a nuisance coordinate that moves slowly when the mass is small, and the stationary law of the
  total weight, `Gamma(mass, rate)`, has real probability below `1e-200` when the mass is below about 0.01. With a sparse
  mass prior a small share of long runs therefore reaches the stop: 3 to 5 of 1200 chains of 40000 sweeps for `Gamma(1, 10)`
  at N = 9 (three repetitions), none of 260 runs at N = 60 and N = 288. The stop removes those chains, so a sample of the runs that complete is
  very slightly thinner in the lower tail of the mass than the posterior; a reparameterisation in terms of the
  normalised weights would remove the limit.
* Checked against exact enumeration at N = 9 with `Gamma(1, 10)`: partition frequencies agree (chi-squared 10.1 on 15
  degrees of freedom, p = 0.81) and the posterior median of the mass is 0.105 (exact 0.106).

## Gaussian process views at unequally spaced positions: `time_points`

* A Gaussian process view (`"GP"`, `"TAGPM"`) no longer assumes that its columns are one unit apart. Give the
  position of each column with `time_points` (a list with an entry per view; `NULL` keeps 0, 1, ..., P - 1, which
  reproduces the earlier results exactly) in `callMDI()`, `callMDIWritingToFile()`, `callMixtureModel()`,
  `runMCMCChains()`, `runMCMCChainsSavingToFile()`, `fitMDI()`, `smcMDI()` and `simulatePriorPredictive()`. The
  fit stores them, and `simulatePosteriorPredictive()` and `predictMDI()` use the stored values. The positions are
  the same for every item. Items measured at different times need those times as columns, with `NA` for the
  cells not measured, which the sampler imputes (a recovery test with 30% of cells missing is in the tests).
* The kernel uses the positions, and the length scale is in their units. `gp_min_length` in `densityPrior()` is now
  a multiple of the *smallest spacing* between positions (the spacing itself for equally spaced columns), and the
  upper end of the length scale's prior is the distance from the first position to the last. With very unequal
  spacing the smallest spacing is a judgement, not a derived quantity: it never excludes a length scale that the
  closest pair can resolve, but a very close pair lowers the floor for all the others (raise `gp_min_length`).
* Tested against an exact grid posterior of a component's amplitude, length and noise at unequal positions
  (checked to tell the positions from equal spacing, and to fail when the kernel ignores them), the invariance of the
  model to shifting and rescaling the positions, and recovery of two curves at unequal positions with missing cells.
* `runMCMCChainsSavingToFile()` still has no `prior` or `density_prior` argument: it always uses the defaults.

## Vignettes

* New vignette `mdir-gaussian-process`: a time-course view modelled with `type = "GP"`, the proposal windows, what
  `auto_tune` does to the acceptance rate, `final_proposal_windows`, and the draws and predictive check.
* `mdir-workflow` now runs the `loo` comparison (it was not evaluated), and has sections on `mdirControl()` and on
  the argument names shared with `batchmix`, including the differences that remain.
* `mdir-multimodal` reflects the new random stream. The tempered run uses a seed in which no chain is stuck, and the
  text says how often a chain got stuck in an aligned split (13 of 60 seeds), that doubling the run length did not
  remove it (five of ten seeds), and that the chains cannot tell whether that mode holds posterior mass. The
  convergence text reports the Rhat and effective sample sizes the run gives, which fall short of the criteria.

## New: auto-tuning of the Gaussian process proposal windows, and `mdirControl()`

* The proposal windows of the Gaussian process hyperparameters (amplitude, length scale and noise) are now
  adapted while the sampler burns in, towards the acceptance rate of about 0.44 of a one-dimensional random-walk
  Metropolis update (Gelman, Roberts and Gilks, 1996), by a Robbins-Monro recursion with decaying steps
  (step `n^-0.6`; Garthwaite, Fan and Sisson, 2016) that stops after `n_burn` sweeps (default half of `n_iter`),
  so that after burn in the windows are fixed and the chain is an ordinary Metropolis-Hastings chain. The
  windows you give are the starting values. They are adapted for each hyperparameter from the acceptance rate of
  its own proposals over the occupied components, and the windows at the end are returned in
  `final_proposal_windows`. Switch it off with `mdirControl(auto_tune = FALSE)`. The adaptation uses no random
  numbers, so fits without a Gaussian process view are unchanged; fits with one differ from earlier versions
  for the same seed. Checked: badly scaled starting windows (0.002 and 8) move towards the target, and a run
  started from the adapted windows accepts at 0.2 to 0.7; the windows are the same after a longer run if
  `n_burn` is the same; and the existing test of the hyperparameter sampler against the numerically computed
  marginal posterior passes with adaptation on.
* The adapted windows are the only ones a user can set. Two other proposals have fixed scales, which are not
  adapted: the random walk on the log of the mass (standard deviation 0.3) and the one on the standard deviation
  of the population of Gaussian process amplitudes and noises (0.5).
* **`mdirControl()`** bundles `proposal_windows`, `auto_tune` and `n_burn`, as `batchmixControl()` does for
  batchmix, and is passed as `control` to `callMDI()`, `callMixtureModel()`, `callMDIWritingToFile()`,
  `runMCMCChains()`, `runMCMCChainsSavingToFile()` and `fitMDI()`. The argument `proposal_windows` of those
  functions is deprecated: it still works, with a warning, and `control` wins if both are given. Choices of
  what is fitted (`prior`, `density_prior`, `K_max`, `alpha`) and of the moves (`phi_update`, `split_merge`,
  `joint_allocation`, the tempering ladder) stay as arguments.

## Changed: argument names, matching batchmix

* **`R` is now `n_iter`** (number of iterations) in `callMDI()`, `callMixtureModel()`, `callMDIWritingToFile()`,
  `runMCMCChains()`, `runMCMCChainsSavingToFile()` and `fitMDI()`. **`K` is now `K_max`** (upper bound on the number of
  components) in those functions and in `smcMDI()`, `smcReplicates()` and `simulatePriorPredictive()`. Positional calls
  are unaffected, because each argument keeps its position. The old names still work and warn once per call; naming
  both an argument and its old name is an error. The old names will be removed in a later release. `K` stays the name of
  the number of components in the fitted object and in the lower-level helpers (`generateInitialLabels()`,
  `stickBreakingPrior()` and so on), where it is not an upper bound chosen by the user.
* `fitMDI(burn = )` is now **`convergence_burn`**, the name `batchmix::fitBatchMix()` uses for the same thing (the
  iterations dropped when assessing convergence; it does not change the chains). The old name still works, with a
  warning. `burn` keeps its meaning in `assessConvergence()`, `summary()`, `as_draws()`, `pointwiseLogLik()` and the
  other functions that analyse a fit; `n_burn` in `mdirControl()` is the length of the adaptation of the proposal
  windows.
* Fits store `n_iter` alongside `R` (same value), so saved fits and code that reads `fit$R` keep working. `print()` and
  `summary()` report `n_iter`.

## Corrected: tail ESS follows Stan

* `rankNormalizedRhat()` (and so `assessConvergence()`) took the 5% and 95% cut-offs of the tail ESS after splitting the
  chains, which drops the middle draw when the number of draws is odd; `posterior` takes them before. The two now agree
  (for 801 draws the tail ESS was 2972 against 2987, and 1551 against 1562). Even numbers of draws are unchanged. The
  tail ESS is now `NA` when the 5% or 95% quantile indicator is constant (a count of occupied components, say), which
  is what rstan's `ess_tail()` and `posterior::ess_tail()` (which brms calls) return, since the minimum of
  two ESS values is `NA` if either is; before, the smaller ESS of the other quantile was reported. `assessConvergence()` treats an
  undefined tail ESS as not assessable, not as a failure (an undefined Rhat or bulk ESS still fails), so `converged` for
  such a quantity depends on Rhat and the bulk ESS alone.

## Changed: exports are listed explicitly

* The namespace no longer uses `exportPattern()`, which exported every function whose name starts with a letter. It
  lists the functions that carry `@export` (plus `readMCMCsamples()`, `stickBreakingPrior()` and
  `sampleStickBreakingPrior()`). No longer exported, because they are internal engines, validators or density helpers:
  `runMDI()`, `runMDISMC()`, `runMDIWriteToFile()`, the `*Cpp()` functions, `checkDataCorrectInput()`,
  `checkFixedInput()`, `checkLabels()`, `checkNumberOfSamples()`, `checkTypes()`, `processProposalWindows()`,
  `setupOutlierComponents()`, `translateTypes()`, `sampleViewPriorLabels()`, `densityHyperparameters()`, `pNorm()`,
  `gammaLogLikelihood()`, `invGammaLogLikelihood()`, `wishartLogLikelihood()`, `invWishartLogLikelihood()` and
  `mvtLogLikelihood()`. Reach them with `mdir:::` if needed.

## New: joint allocation (`joint_allocation`)

* `callMDI()`, `runMCMCChains()`, `fitMDI()` and `smcMDI()` take `joint_allocation` (default 0, off): the number of views
  whose allocations of one item are drawn together, exactly from their joint conditional given the other items. The draw
  runs view by view with the set-partition sums used for the weights, so its cost is linear in the number of components
  and exponential only in the block size (at most 12), and it does not enumerate joint allocations. Values 2 to 12 draw
  random blocks of that many views. Invariance is checked by enumeration of the joint conditional, by an exact
  two-view posterior and by recovery of the prior.
* In the settings tried (see `verification/joint_allocation`), joint allocation reduces stuck chains only modestly.
  Aligned splits of a cluster in several views persist because the barrier is the rich-get-richer prior, which a joint
  item move does not remove; `split_merge` is the more effective remedy.
* Prior draws of labels (`check_prior`, prior-predictive) no longer fail beyond 5e6 joint allocations: they are drawn
  sequentially.

## New: vignette

* `vignette("mdir-multimodal")`: an end-to-end workflow for multimodal clustering with MDI on simulated data with partial
  agreement between views: prior and prior predictive checks, several chains, convergence for a mixture, fusion
  probabilities, posterior predictive checks, sensitivity to the `phi` prior and `K`, prediction and
  semi-supervised use.

## New: draws formats

* `posterior::as_draws()` (and `as_draws_array()`, `_df()`, `_matrix()`, `_list()`, `_rvars()`) methods for `callMDI()`,
  `runMCMCChains()`/`fitMDI()` output and, with the particle weights attached, for `smcMDI()` ensembles. The variables
  are quantities that do not depend on the cluster labelling (log-likelihoods, `mass`, `phi`, occupied components,
  pooled hyperparameters); sorted weights and allocations are optional. This makes `posterior::summarise_draws()`,
  `subset_draws()`, `resample_draws()` and `bayesplot` available.

## New: plot methods

* `plot()` for fits (`mdir_fit`, `mdir_fit_list`): trace plots (default), densities by chain, Rhat and effective sample
  size, the posterior similarity matrix of a view and the fusion probabilities of view pairs, as ggplot2 objects.
  `plot()` of `assessConvergence()` output and of `smcMDI()` fits (annealing path) are also available. Before, `plot()`
  of a fit failed with an unrelated error from the default method.

## New: split-merge move (`split_merge`)

* `callMDI()`, `runMCMCChains()`, `fitMDI()` and `smcMDI()` take `split_merge`: the number of attempts
  per view and sweep of a sequentially allocated reallocation between two random components
  (Metropolis-Hastings with an exact acceptance ratio; in the style of Dahl, 2005, without anchor items).
  Invariance for finite spaces is proved in Lean 4 and checked by exact enumeration for the kernel
  alone and inside the full sampler (plain, tempered, parallel tempering, observed labels); see
  `verification/tempering/theory.md`, section 5b. **Mixing is not guaranteed.** In the four-cluster
  example it removed the basin-weight problem of pooled independent chains (total variation 0.31 to 0.015;
  0.001 at wider separation), which is an observation about that example.
* Supported: `"G"`, `"MVN"`, `"C"` and `"TAGM"` (outlier component) views, unsupervised or semi-supervised,
  one or several views, with or without missing values (for flagged items the missing cells are imputed from the outlier
  density and the move scores them with the complete-vector outlier density). Tempering refuses both missing values and
  outlier components. Refused: `"GP"` (no collapsed marginal).
  For TAGM the move acts on (component, outlier flag) pairs; checked by exact enumeration of the joint law
  and, for the full sampler, only by agreement with the plain chain.
* `smcMDI()` now refuses `fixed` explicitly (exact prior draws are not available given observed labels).
* The fit's `split_merge` entry holds `moves`, `attempts` and `accepts`.

## New: weighted ensembles, and a map of what is guaranteed

* **`smcMDI()`** runs many particles from exact draws of the prior to the posterior along the
  likelihood-tempered path and weights them (annealed importance sampling / sequential Monte
  Carlo, with a conditional-ESS adaptive or a fixed schedule, systematic or multinomial
  resampling). **`smcReplicates()`** fixes the schedule from a pilot run and runs independent
  ensembles; **`combineSMC()`** pools them by their evidence estimates.
* Guarantees, each with its status in `verification/tempering/theory.md`: with a fixed schedule
  the weighted sum is exactly unbiased for the unnormalised posterior and the evidence estimate is
  unbiased, for any number of particles and without any mixing assumption (Lean 4 for annealed
  importance sampling; exact rational enumeration for resampling schemes; Del Moral, 2004); the
  ratio estimators are consistent as the number of independent runs or particles grows. An
  adaptive schedule is consistent but exactly biased (shown by enumeration). Starting above the
  prior (`beta_start`) is conditional on an exact start, with a proved bound on the bias in
  terms of the start's total-variation error (Lean 4). No bound on the variance is available.
* In the four-cluster example the variance is the problem: with a sharp transition on the
  path from prior to posterior, 20,000 particles had an effective sample size of 1.6, and with
  resampling the effective sample size looked healthy while the mode masses were wrong. Pooling
  independent plain chains converges to the basin weights (total variation distance 0.31 from the
  exact masses with 160 chains).
* Helpers: `smcDiagnostics()`, `smcWeightDiagnostic()` (Pareto k-hat of Vehtari et al., 2024, for
  unresampled runs), `smcWeights()`, `weightedPSM()`, `weightedConsensus()`, `smcPosterior()`,
  `resampleSMC()`, `smcAsChain()` (feeds `processMCMCChain()`), `smcSE()` (jackknife over
  independent runs), `compareRuns()` (agreement of independent runs, for tempered chains too).
  Diagnostics are labelled as having no guarantee.
* Supported: complete data, `G`/`MVN`/`C` views, no outlier component, unsupervised views.

## New: parallel tempering

* **`betas`** (in `callMDI()`, `runMCMCChains()` and `fitMDI()`) runs one replica of the
  sampler at each inverse temperature of a ladder ending at 1 and exchanges neighbouring
  replicas. The replica at `beta` targets `L^beta P`, with `L` the likelihood of the data
  given the labels and component parameters and `P` the rest of the model (priors, the
  coupling of the views through the weights and phis, the strategic latent variable); the
  recorded draws are those of the replica at `beta = 1`. Exchanges are accepted with
  probability `min(1, exp((beta_i - beta_j)(l_j - l_i)))`, `l` the data log-likelihood, and use the
  deterministic even-odd schedule of Syed et al. (2022) by default (`swap_scheme = "deo"`;
  `"seo"` is its reversible, stochastic-parity counterpart). `betas = 1` (the default)
  is the previous sampler, draw for draw (checked on seeded chains of every density,
  with missing data and outliers).
* `ptLadder()` builds a ladder, `ptDiagnostics()` reports exchange rates, the
  estimated communication barrier and round trips, `tuneLadder()` and `adaptLadder()`
  equalise neighbouring rejection rates (Syed et al., 2022, Algorithm 2).
* Supported: complete data, `"G"`, `"MVN"` and `"C"` views, no outlier component; other
  models stop with an error (the tempered conditionals of the missing-data, t-outlier and
  Gaussian process updates are not implemented).
* What was checked (`verification/tempering/`, `tests/testthat/test-tempering.R`): the
  tempered conjugate updates against the closed forms, symbolically (SymPy) and by
  simulation; the exchange acceptance, detailed balance, invariance of every exchange round
  and the cold marginal in Lean 4 with Mathlib (finite state spaces, no `sorry`); the same
  in exact rational arithmetic for a small chain, including that the even-odd scheme is
  invariant but not reversible; and the sampler's label posterior against exact references
  for tiny categorical models (one and two views) and Gaussian models, with negative
  controls that must fail.
* What parallel tempering does not guarantee: finite-time convergence. The
  ergodicity of the product chain and the bounds on mixing are not proved here. In a
  four-cluster example the model's tempering path has a sharp transition, hot replicas
  made 0 to 3 round trips in 20,000 rounds although the exchange rates predicted about
  900, and the cold chain nevertheless recovered the exact mode weights when 12 runs were
  pooled (single runs were still noisy); see the README.

## New: likelihood of the whole model, and prediction

* **`joint_likelihood`** is recorded at every saved draw: the log-likelihood of the
  data under the MDI model with every item's component assignments in all views
  summed out, `log Z(w g) - log Z(w)` per item, where `g` holds the per-view
  component likelihoods (outliers marginalised). It is exact, reuses the
  recursion that gives `Z`, and is checked against enumeration of the joint
  assignments, including missing data and ragged `K`. The existing
  `observed_likelihood` sums over each view separately with that view's own
  normalised weights, which ignores the coupling between views; it equals the
  joint likelihood only when every `phi` is zero (one view, or `phi = 0`), and is
  left unchanged. In a semi-supervised view the observed labels are treated as
  data. The joint likelihood is also monitored by `assessConvergence()` and shown
  by `summary()`. Recording it added no measurable run time (a 3-view, 500-item
  chain took 0.44 s for 200 sweeps recorded every sweep, before and after).
* **`pointwiseLogLik()`** returns the log-likelihood of each item at each draw
  (`save_pointwise = TRUE`), as the draws x items matrix that `loo::waic()` and
  `loo::loo()` take, with the chain of each row.
* **`predictMDI()`** evaluates new items at every saved draw without refitting:
  the log posterior predictive density of each, the probability that it shares a
  component with each fitted item, and, for semi-supervised views, class
  probabilities. Items may have missing entries or whole views missing. The
  calculation is exact given a draw and agrees with enumeration. Class
  probabilities are not returned for unsupervised views, whose labels are not
  identified across draws.

## New: parallel chains

* `runMCMCChains()` and `fitMDI()` gain **`n_cores`** (default 1, or
  `options(mdir.cores)`). Each chain gets its own L'Ecuyer-CMRG stream drawn from
  the user's generator, so results follow `set.seed()` and do not depend on the
  number of cores, nor on whether workers are forked (Unix-alikes) or sockets
  (Windows); the user's generator kind and state are restored. Parallel results
  differ from the serial results for the same seed. As `data.table` does, at most
  two cores are used when `_R_CHECK_LIMIT_CORES_` is set (as `R CMD check
  --as-cran` does); `parallel` (a base package) is the only addition to
  `Imports`. Parallel execution still never starts unless asked.

## Sampling

* **The phis are updated with the strategic latent variable integrated out**
  (`phi_update = "slice"`, the default). `Z` is linear in each `phi`, `Z = A + B
  phi`, so the conditional of `phi` given the weights and labels is explicit and
  one-dimensional, and a slice-sampling update (Neal, 2003) draws from it with
  nothing to tune: the width only affects the number of evaluations, each O(1)
  once `A` and `B` are known. It is a joint draw of `(phi, v)` given the
  weights and labels, so the target is unchanged. The previous update given
  `v` remains available as `phi_update = "gibbs"`, and reproduces the previous
  version's chains exactly for the same seed (checked with three views, missing
  data and outliers).
  * Checked: the draws match the exact conditional (quantiles, L = 3 and 5) with
    lag-1 autocorrelation below 0.05 at very different scales; the sampler
    recovers the prior of every `phi` and mass under a constant likelihood with
    four and five views, as it did with two and three; the posterior of the phis
    agrees with the Gibbs update with three views (16 independent chains each).
    Changing the power of `Z` in the update on purpose makes the full-sampler
    tests fail (checked by hand).
  * Efficiency, measured on simulated data: with two strongly associated views
    (600 items) the effective sample size of `phi` rose about 15-fold (124 to
    1800 per 4000 draws); with three to five moderately associated views (300
    items) the median `phi` effective sample size rose between 1.2 and 2 times
    (three replicates, noisy), with the same run time. Mixing of `mass` and of the
    cluster structure, which limit most fits, is unchanged. With four views and a
    small data set both updates leave a few chains in a slower, higher-`phi`
    mode, so several chains remain necessary.
  * Cost: each `phi` needs two evaluations of the partition recursion (`A` and
    `B`), so for up to eight views the run time is unchanged; with ten views a
    sweep took 11 ms instead of 4.5 ms (100 items, K = 4). Use
    `phi_update = "gibbs"` if the number of views is large and the densities are cheap.
* The recorded `evidence` is unchanged: `Z` at the start of the sweep.

## Output size

* **Allocation probabilities are recorded for semi-supervised views only.** The
  N x K x draws array of `allocation_probabilities` was recorded for every view
  but used only by semi-supervised ones (92 MB against 0.9 MB for the allocations
  in a two-view run with K = 100 and 200 draws; about 1.2 GB per view per chain for
  1000 items, K = 500 and 300 draws). It is now `NULL` for other views.
  `calcAllocProb()` says so if asked for one.

## Console output and workflow

* **Fits print as reports.** `callMDI()` returns an `mdir_fit` and
  `runMCMCChains()` an `mdir_fit_list`. Both are still plain lists (`$` and `[[`
  work as before), but `print()` now gives a short description (views, sampler
  settings, run time, whether a burn in has been applied) instead of dumping
  every sampled array; printing one chain used to produce thousands of lines.
* **`summary()` methods**, laid out after `mclust` and Stan: occupied
  components per view, posterior summaries of the view association `phi` (mean,
  sd, quantiles), mean log-likelihoods and, after `processMCMCChain()`, a
  clustering table per view. For several chains, a per-chain table and the
  convergence diagnostics. The burn in defaults to half of `R` and is stated in
  the output; `summary(fit, burn = )` overrides it.
* **`fitMDI()`** is the recommended entry point. It is `runMCMCChains()` plus
  `assessConvergence()` (same arguments, same order, plus `burn` and
  `verbose`): it reports each chain as it finishes, then a verdict on
  convergence, and attaches the diagnostics as `attr(., "convergence")`. It
  warns if the diagnostics cannot be computed. The sampler is compiled C++ and
  does not report progress within a chain.
* **`runMCMCChains()`** gains `verbose` (default `FALSE`, so existing behaviour
  is unchanged) and rejects an invalid `n_chains`.
* **Convergence output**: `print()` on an `assessConvergence()` result is now a
  fixed-width table (the `converged` column used to wrap onto a separate block),
  shows each chain's mean log-likelihood, and ends with a verdict that separates
  quantities with a high Rhat (chains disagree) from those with only a low ESS
  (chains agree, too few effective samples). `format()` returns the verdict.
  The returned data frame gains attributes `min_ess` and `chain_loglik`; its
  columns are unchanged.
* `processMCMCChains()` keeps the class and the convergence attribute; `[` on a
  list of chains keeps the class and drops the convergence attribute (it
  described the full set).
* Progress and the convergence verdict respect `options(mdir.quiet = TRUE)`,
  which already silenced the prior-sparsity message.

## Performance

* **Faster sampling with many views.** The sums over set partitions that give
  the MDI normalising constant and the rates of the weight conditionals now
  reuse the part that depends on the `phi`s alone, and take the rates of all
  the weights of a view from one pass instead of one pass per weight. On one
  machine a 100-iteration chain took about 0.5 s for 8 views and 2.4 s for 10
  views before, and 0.15 s and 0.55 s after. Fewer than five views are
  unaffected, because the densities dominate there.
* **Faster multivariate normal likelihood** for complete items (no per-item,
  per-component allocation): about 1.7 times faster for a two-view MVN chain
  with 500 items and ten components.
* Apart from the label-swap correction below, the targets and the random number
  streams are unchanged. Compared with the previous version before that
  correction, allocations and all other discrete output were identical and
  continuous output agreed to about 1e-13 relative (bit-identical for one and
  two views); the last digits can differ with more views because the sums are
  accumulated in a different order.

## Deprecated and renamed

* `calcFusionProbabiliy()` and `calcFusionProbabiliyAllViews()` are renamed `calcFusionProbability()` and
  `calcFusionProbabilityAllViews()`. The old names still work and warn.
* The `evidence` element of `callMDI()` output is renamed `normalising_constant` (it is the MDI normalising constant
  `Z` at the start of each saved sweep, not a marginal likelihood). `evidence` remains as an alias.
* Removed unused internal C++ helpers; `stickBreakingPrior()` now calls `sampleStickBreakingPrior()`.

## Corrections

* **Corrections to the sampler and diagnostics.**
  * The outlier weight of a TAGM view was updated with the labelled items counted as non-outliers, although they can
    never be outliers and carry no outlier factor in the likelihood. The conditional is now
    `Beta(a + n_out, b + n_free - n_out)` over the items without an observed label; before, the weight was biased
    towards zero in proportion to the number of labelled items.
  * The label-swap move assumed that the observed classes were the first components of a view. With observed classes
    such as `{0, 2}` (0-based labels with a gap) it moved components that held observed items and silently changed
    the observed labels. The move now exchanges only components that hold no observed item, whatever their index,
    and `callMDI()` recodes the observed classes to `0, 1, ...` in sorted order (other starting labels follow).
    Split-merge never moved observed items; both moves are now tested with gaps, several views, `"TAGM"` and `"C"`.
  * The likelihood of the initial state was recorded as zero in `complete_likelihood` and `observed_likelihood`.
  * Gaussian-process acceptance rates are now accepted over proposed (they could reach 2, and ignored empty components).
  * The effective sample size follows the Stan / Vehtari et al. (2021) estimator exactly (final-term correction,
    only lag 0 rescaled); it agrees with `posterior::ess_bulk()` and `ess_tail()`.
* **Corrections to the R functions.** `generateInitialSemiSupervisedLabels()` paired the class proportions with the wrong
  classes and failed when one class was observed under a code other than 1; `stickBreakingPrior()` drew `Beta(alpha, 1)`
  sticks instead of `Beta(1, alpha)`; `compileConsensusClustering()` kept only the last chain's weights and was off by
  one for `evidence`; `calcAllocProb()` dropped a sample when `burn < thin` (and now drops the initial state like
  `processMCMCChain()`); `callMDIWritingToFile()`/`readInSavedSamples()` failed for a single view;
  `getLikelihood()` mislabelled the iterations when `R` was not a multiple of `thin`;
  `predictFromMultipleChains()` replaced the class predictions of overfitted semi-supervised views by an unrelated
  clustering; `makeCMComparisonSummaryDF()` failed with one depth or width; `processProposalWindows()` failed for a
  vector window in a non-GP view; the unused vector `rHalfCauchy()` set negative draws to zero. `evidence` is documented as the
  normalising constant `Z`, not a marginal likelihood.

* **Label swaps now exchange the weights of one view only.** The move that
  exchanges two components of a view (labels, weights and component parameters)
  also exchanged the weights of every other view, without their labels. The
  same permutation of all views leaves the normalising constant `Z` unchanged, so
  the `-v (Z' - Z)` term of the acceptance ratio was always zero, and the other
  views' weights no longer matched their labels; the ratio was not the ratio of
  the model's target. The acceptance ratio is now `sum_m log(1 + phi_m,l) (A' -
  A) - v (Z' - Z)` with `Z'` from exchanging the two weights of view `l` alone,
  and equals the exact log ratio of the target (checked against enumeration and
  symbolically). Effects of the old move: with equal numbers of components the
  sampler's stationary distribution was slightly wrong (with a constant
  likelihood, 3 components in each of two views and 10 items, the share of items in
  the largest-weight component of a view was about 0.011 too low, against a
  forward simulation of the prior); with different numbers of components the
  recorded weights had non-zero values in unused slots, and a view's weights
  could be moved entirely out of its real slots, making `Z` zero and stopping the
  sampler (a `randg()` error or "Non-finite allocation probabilities"). In 240
  random models of three to five views with unequal numbers of components and
  30,000 sweeps each, the old move stopped 6 of 112 runs without a
  single-component view and 95 of 128 with one, and left non-zero weights in
  unused slots in nearly all runs; none of these occurred after the correction,
  with semi-supervised and unsupervised views mixed. Chains with label swaps (every tenth sweep)
  change; results from earlier versions of models with several views are not
  reproduced exactly.

# mdir 0.10.2

## CRAN readiness

* The package was archived on CRAN (2023-05-31) for installation failures on
  macOS and Fedora/clang and a GNU make `SystemRequirements` note. Both stemmed
  from the parallel build (C++17 `<execution>`, RcppParallel/TBB, `$(shell ...)`
  in `Makevars`), which is removed. See `cran-comments.md`.
* Vignettes: the Quarto tutorial, which needs Bioconductor data, moved to
  `articles/` (not built by CRAN). A new knitr vignette, "A Bayesian workflow
  with mdir", runs on simulated data.
* Examples: several were broken (undefined objects, a missing function, a wrong
  column mapping) or very slow (500 chains); all 42 now run, in under five
  seconds each.
* `DESCRIPTION`: institutional proxy DOI replaced, typo fixed. `aes_string()`
  (deprecated) and the native pipe (which needs R >= 4.1) are no longer used.
* The package help page is now `?mdir-package`.

# mdir 0.10.1

## Partial pooling and guarded Gaussian process priors

* **Variance scale pooled across components** (`"MVN"`, `"TAGM"`, `"G"`). The
  inverse-Wishart / inverse-gamma scale, previously a fixed data-driven value, is
  now diagonal with a Gamma hyperprior centred on that value, updated from the
  occupied components (the exact conditional with empty components integrated
  out). `densityPrior(scale_pool_shape = 0)` restores the fixed scale. The
  pooled scales are saved as `pooled_hyperparameters` and monitored by
  `assessConvergence()`.
* **Gaussian process views** (`"GP"`, `"TAGPM"`) have new priors:
  * The length scale is now an actual length scale, `lambda` in
    `a * exp(-d^2 / (2 * lambda^2))` (previously `lambda^2` was stored under the
    name `length`, so saved values change meaning). It has a hard floor at
    `gp_min_length` (default one measurement spacing) and an inverse-gamma prior
    calibrated to put 1% of its mass below the floor and 1% above the extent of
    the grid. On data with no structure, an unguarded prior put 94% of the
    length-scale draws below one grid unit (median 0.09), where the kernel is
    diagonal and the mean function is white noise; with the guard none fall below
    the floor.
  * Amplitude and noise variance have a log-normal population shared by the
    components, centred on the average data variance, with a half-normal prior on
    its sd. GP data no longer need to be standardised, and the mean function is
    centred on the column means rather than zero.
  * An interweaved non-centred amplitude move and a mixture of random-walk scales
    improve mixing of the amplitude (effective sample size 7 to about 400 in a
    test where the data barely constrain it).
  * At least three measurements per item are required.
* `densityPrior()` collects these options; `mdiPrior()` documentation now states
  the Rousseau and Mengersen (2011) condition (`mass / K` below `d / 2` empties
  superfluous components) with its assumptions (asymptotic, fixed weight prior,
  regular kernel), and `callMDI()` reports a message when the prior median of
  `mass / K` is above `d / 2` (`options(mdir.quiet = TRUE)` silences it).

## Tests

* Marginal posteriors of the pooled scales (one occupied component, with and
  without an empty second component) and of the GP hyperparameters are compared
  with exact numerical posteriors; the GP population update is compared with its
  analytic conditional.

# mdir 0.10.0

This release corrects several errors in the sampler, removes the parallel
execution that made the package unbuildable on CRAN, and adds tools for a
Bayesian workflow. Results from earlier versions should not be reused: the
posterior of the weights, `phi` and mass parameters was wrong (see
"Corrections").

## Missing data

* `NA`/`NaN` entries in any view are treated as missing at random and imputed
  within the sampler (partially collapsed Gibbs: the allocation uses the
  marginal likelihood of the observed entries; the missing entries are then drawn
  from their exact conditional given the new allocation and before the
  parameters are updated). Imputation is exact for multivariate normal,
  diagonal Gaussian, GP, categorical and, for outliers, the multivariate t
  (conditional t with `df + p_obs` degrees of freedom).
* Previously imputed values were drawn under the old allocation, which
  biased clusters together (in one simulation with 40% of entries missing the
  separation of two clusters, truly 2.5, was recovered as 1.6).
* Data-driven prior hyperparameters use the observed entries only
  (pairwise-complete covariance, repaired to be positive definite).
* Input checks: infinite values, columns with no observed value and malformed
  categorical coding are rejected with informative messages.
* `save_imputed = TRUE` records the imputed values at each saved iteration.

## Bayesian workflow

* `simulatePriorPredictive()`, `simulatePosteriorPredictive()`,
  `predictiveCheck()` and `plotPredictiveCheck()`. The simulators live in C++
  next to the priors and samplers so they cannot drift from the fitted model.
* `rankNormalizedRhat()` and `assessConvergence()`: rank-normalised, folded,
  split R-hat and bulk/tail ESS (Vehtari et al., 2021; agrees with
  `posterior::rhat()`/`ess_bulk()`/`ess_tail()` to under 0.2%), applied to
  label-switching-invariant quantities.
* `mdiPrior()` exposes the MDI-level priors, with guidance on choosing them.
* The sampler now records the observed-data log-likelihood, outlier weights and
  (by default) the component parameters.

## Corrections

* Component weights had posterior shape `mass / K + N_k + 1`; the `+ 1` is
  removed (it stopped empty components from being pruned).
* The mass update used rate 1 for the weight prior instead of the rate used to
  draw the weights and lacked the Jacobian of its log-scale proposal.
* `logChoose()` dropped a term for every `k >= 1`, mis-weighting the mixture
  from which the `phi` posterior is sampled.
* The `phi` rate used the wrong pairs of views when there were three or more.
* Label swaps now exchange the component parameters as well as labels and
  weights, and their acceptance ratio includes the change in the normalising
  constant.
* Diagonal Gaussian: variances were used as standard deviations when drawing the
  component means and imputing values; the empirical scale used a test that
  selected incomplete rows.
* GP: the squared-exponential kernel had a sign error (introduced with the
  missing-data work); the hyperparameter Metropolis target was the posterior of
  `mu` rather than the GP prior density of `mu`; empty components drew `mu`
  before their hyperparameters.
* Outliers: a Beta hyperparameter was overwritten with a random number during
  sampling; the outlier likelihood was computed before missing patterns were
  known; labels and outlier status are now drawn jointly.
* The observed-data likelihood summed log terms over components (now a
  log-sum-exp); label sampling could read one past the last component;
  `invWishartLogLikelihood()` had the wrong sign on the scale determinant.
* `predictFromMultipleChains()`/`processMCMCChain()` no longer mis-handle a burn
  in shorter than `thin` or longer than the run.
* `callMDIWritingToFile()`/`readInSavedSamples()` used inconsistent layouts and
  undefined variables.

## Performance and build

* The normalising constant and the rates of the weight and `phi` conditionals
  are computed exactly by a set-partition recursion in `O(3^L + 2^L K L)`
  instead of enumerating `K^L` assignments (2.7 s to 0.02 s for 10 iterations
  with `L = 6`, `K = 10`). In benchmarks with complete data, serial runs were 2 to 3.5 times
  faster than the previous four-threaded runs.
* All `std::execution::par` loops, RcppParallel, TBB and OpenMP flags are
  removed. They shared the random number generator across threads, so results
  were neither reproducible with `set.seed()` nor CRAN-compatible. C++17 is no
  longer forced. `R CMD check` reports no package-related notes or warnings.
* The multivariate normal caches the inverse and log-determinant of each
  covariance rather than recomputing them for every item and component.

## Tests

* A `testthat` suite checks the exact normalising constant and rates against
  brute force, that the sampler recovers its prior under a constant likelihood,
  closed-form conjugate posteriors, the GP hyperparameter posterior against a
  grid, imputation exactness, and the diagnostics against `posterior`.
