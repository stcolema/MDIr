# mdir

Bayesian model-based clustering for multi-modal data integration. MDI jointly analyzes multiple datasets measuring the same samples, borrowing strength across modalities to improve predictions. Particularly useful when one dataset has known labels (e.g., validated protein localizations) and others don't (e.g., GO term annotations).

## Installation

```r
# install.packages("devtools")
devtools::install_github("stcolema/mdir")
```

## Example: Protein Localization Prediction

This example integrates hyperLOPIT proteomic data with Gene Ontology cellular component annotations to predict protein subcellular localization in HEK293T cells. The model learns how strongly the datasets should be coupled and propagates label information from validated markers to unlabeled proteins.

### Load and prepare data

```r
suppressPackageStartupMessages({
  library(mdir)
  library(pRoloc)
  library(pRolocdata)
})

# Load hyperLOPIT data and GO cellular component annotations
data("HEK293T2011")
data("HEK293T2011goCC")

# Extract expression matrices
X1 <- exprs(HEK293T2011)      # LOPIT fractionation profiles
X2 <- exprs(HEK293T2011goCC)  # GO term presence/absence

# Work with proteins common to both datasets
common_proteins <- intersect(rownames(X1), rownames(X2))
X1 <- X1[common_proteins, ]
X2 <- X2[common_proteins, ]

data_list <- list(X1, X2)
```

### Set up semi-supervised learning

Only a subset of proteins have experimentally validated localizations ("markers"). These act as anchor points — the model must assign them to their known compartments while inferring labels for unmarked proteins.

```r
# Extract marker information from both datasets
markers1 <- fData(HEK293T2011)[common_proteins, "markers"]
markers2 <- fData(HEK293T2011goCC)[common_proteins, "markers"]

# Convert character labels to integer class codes. Proteins without a marker
# are labelled "unknown": `unknown =` turns them into NA, so that no class
# code is spent on the placeholder
label_prep <- prepareMDILabels(list(markers1, markers2), unknown = "unknown")
initial_labels <- label_prep$labels_matrix

# Create fixed matrix: 1 = known label (observed), 0 = unknown (infer)
fixed <- 1 * !is.na(initial_labels)

# Allow model to discover clusters beyond known organelles
all_markers <- getMarkerClasses(HEK293T2011)
K_classes <- length(all_markers)
```

### Run the model

`callMDI` fits the model using MCMC sampling. Key parameters:
- `types`: Data types for each dataset (TAGM handles continuous LOPIT profiles with outliers, C handles categorical GO terms)
- `K_max`: Upper bound on clusters (model selects active number)
- `n_iter` and `thin`: 15000 iterations, keeping every 50th (300 samples total)

```r
mdi_result <- callMDI(
  X = data_list,
  n_iter = 15000,
  thin = 50,
  types = c("TAGM", "C"),
  K_max = rep(K_classes + 5, 2),
  initial_labels = initial_labels,
  fixed = fixed,
  initial_labels_as_intended = FALSE
)
```

### Process results

```r
# Discard first 3000 iterations as burn-in, compute posterior similarity matrices
processed_mdi <- processMCMCChain(mdi_result, burn = 3000, construct_psm = TRUE)

# Point estimates: most probable localization for each protein. `pred` is in the
# codes of `initial_labels`. A protein whose most probable class is none of the
# marker classes (the "new" column of `allocation_probability`) is put in a new
# cluster; new clusters have codes above every marker code.
marker_codes <- unique(initial_labels[fixed == 1])
toLocalisation <- function(pred) {
  out <- paste("new cluster", pred - max(marker_codes))
  known <- pred %in% marker_codes
  out[known] <- numericToLabels(pred[known], label_prep$class_map)
  out
}
pred_dataset1 <- toLocalisation(processed_mdi$pred[[1]])
pred_dataset2 <- toLocalisation(processed_mdi$pred[[2]])

# Compare predictions between datasets
comparison <- data.frame(
  protein = common_proteins,
  dataset1 = pred_dataset1,
  dataset2 = pred_dataset2,
  prob1 = processed_mdi$prob[[1]],  # Confidence in prediction
  prob2 = processed_mdi$prob[[2]],
  # Probability of a localisation other than the marker classes
  new1 = processed_mdi$allocation_probability[[1]][, "new"],
  new2 = processed_mdi$allocation_probability[[2]][, "new"]
)

# Examine discordant predictions (biological outliers or poor integration)
discordant <- comparison[pred_dataset1 != pred_dataset2, ]
head(discordant)
```

### Assess integration strength

The parameter φ (phi) quantifies coupling between datasets. High values indicate strong agreement (datasets consistently cluster proteins together), while values near 0 suggest independent structure.

```r
phi_samples <- processed_mdi$phis
cat("Median φ:", median(phi_samples), "\n")
cat("95% CI:", quantile(phi_samples, c(0.025, 0.975)), "\n")

# Visualize: narrow distribution = high confidence in coupling strength
hist(phi_samples, 
     main = "Dataset Integration Strength", 
     xlab = "φ (higher = stronger coupling)",
     breaks = 30)
abline(v = median(phi_samples), col = "red", lwd = 2)
```

### Visualize co-clustering patterns

Posterior similarity matrices (PSMs) show the probability each pair of items (here, gene products) belongs to the same organelle. Proteins in the same compartment form dark blocks along the diagonal.

```r
library(pheatmap)

col_pal <- grDevices::colorRampPalette(c("white", "#146EB4"))(100)

organelle_colors <- c(
  "Chromatin associated" = "#CC79A7",
  "Nucleus"              = "#AA3377",
  "Cytosol"              = "#56B4E9",
  "Cytosol/Nucleus"      = "#88CCEE",
  "Endosome"             = "#009E73",
  "ER"                   = "#E69F00",
  "Golgi"                = "#F0E442",
  "Lysosome"             = "#0072B2",
  "Mitochondrion"        = "#D55E00",
  "PM"                   = "#999933",
  "Ribosome 40S"         = "#882255",
  "Ribosome 60S"         = "#AA4499",
  "unknown"              = "#FFFFFF00"
)

annotation_colors <- list(Marker = organelle_colors)

pheatmap(
  processed_mdi$psms[[1]],
  main = "PSM: LOPIT data",
  annotation_row = data.frame(Marker = markers1, row.names = common_proteins),
  show_rownames = FALSE,
  show_colnames = FALSE,
  color = col_pal,
  annotation_colors = annotation_colors
)

pheatmap(
  processed_mdi$psms[[2]],
  main = "PSM: GO terms",
  annotation_row = data.frame(Marker = markers2, row.names = common_proteins),
  show_rownames = FALSE,
  show_colnames = FALSE,
  color = col_pal,
  annotation_colors = annotation_colors
)
```

### Running multiple chains for diagnostics

Running multiple chains with different starting points helps verify the model has converged to the true posterior rather than a local optimum. Well-mixed chains should explore the same parameter space regardless of initialization.

```r
# Run 3 chains with different random seeds
n_chains <- 3

chains <- runMCMCChains(
  X = data_list, 
  n_chains = n_chains,
  n_iter = 15000,
  thin = 50,
  types = c("TAGM", "C"),
  K_max = rep(K_classes + 10, 2),
  initial_labels = initial_labels,
  fixed = fixed,
  initial_labels_as_intended = FALSE
  )

# Process each chain
processed_chains <- lapply(chains, function(chain) {
  processMCMCChain(chain, burn = 300, construct_psm = TRUE)
})
```

### Compare trace plots

Trace plots show parameter evolution across MCMC iterations. Good convergence: chains overlap and explore the same range. Poor convergence: chains separate or trend upward/downward.

```r
# Extract phi samples from each chain
phi_traces <- data.frame(
  iteration = rep(1:30, n_chains),
  phi = c(processed_chains[[1]]$phis,
          processed_chains[[2]]$phis,
          processed_chains[[3]]$phis),
  chain = rep(1:n_chains, each = 30)
)

# Visualize mixing
library(ggplot2)

ggplot(phi_traces, aes(x = iteration, y = phi, color = factor(chain))) +
  geom_line(alpha = 0.7) +
  labs(title = "φ trace plot: assessing convergence",
       x = "Iteration (post burn-in)",
       y = "φ",
       color = "Chain") +
  theme_minimal()

# Compare posterior distributions across chains
ggplot(phi_traces, aes(x = phi, fill = factor(chain))) +
  geom_density(alpha = 0.5) +
  labs(title = "φ posterior distributions by chain",
       x = "φ",
       y = "Density",
       fill = "Chain") +
  theme_minimal()
```

**What to look for:**
- **Overlapping traces**: Chains agree on parameter range (good)
- **Chains stuck at different values**: Model hasn't converged, run longer or consider consensus clustering (see below)
- **Trends up/down**: Burn-in too short, discard more iterations
- **Similar posterior densities**: Robust inference across initializations

### Consensus clustering: handling local modes

When chains become trapped in different local modes (common in high-dimensional clustering), consensus clustering offers a pragmatic solution. Rather than attempting to run a single very long chain that may never reach the global mode, consensus clustering runs many short chains from different initializations and aggregates their results — an ensemble approach that explores multiple regions of the posterior (and thus with enough chains should capture the global mode and a better description of the uncertainty in the data than a single chain).

```r
# If chains are trapped in local modes, run many short chains
n_consensus_chains <- 100  # More chains compensate for shorter length
R_short <- 500

consensus_chains <- vector("list", n_consensus_chains)

consensus_chains <- runMCMCChains(
  X = data_list, 
  n_chains = n_consensus_chains,
  n_iter = R_short,
  thin = R_short,
  types = c("TAGM", "C"), 
  K_max = rep(K_classes + 10, 2),
  initial_labels = initial_labels,
  fixed = fixed,
  initial_labels_as_intended = FALSE
)

# Aggregate results across chains
consensus_result <- compileConsensusClustering(consensus_chains)

# Or predict from multiple chains (alternative approach)
# predictions <- predictFromMultipleChains(consensus_chains)
```

**Trade-offs**: This approach sacrifices strict Bayesian interpretation (samples may not be correctly weighted) but often yields accurate expected values and explores the posterior more thoroughly than a single long chain. Pooling independent chains weights each mode by how often a chain starts in its basin of attraction, not by its posterior mass, so adding chains does not remove that error. In the example in `verification/tempering/` (four well-separated clusters fitted with three components), 160 pooled chains had a total variation distance of 0.31 from the exact posterior masses of the merge patterns, against 0.01 for the parallel tempering chain at the same temperature (see above). One dataset and one model, so this shows the mechanism, not its size in general. Parallelization across chains offers substantial computational speedup over sequential sampling.

**When to use**: Poor chain mixing (chains converge to different clusterings), multimodal posteriors, or when you need results faster than a single very long chain would provide.

### Multimodal posteriors: parallel tempering and weighted ensembles

A Gibbs chain is asymptotically exact (it converges to the posterior from any start under
positivity of its conditionals), but its finite-time behaviour can be hopeless when modes
are separated by barriers. Pooling independent chains does not repair this: the pooled
estimate converges to the modes weighted by how often a chain *starts* in each basin of
attraction, which is the posterior only if those probabilities equal the posterior masses.
There is no estimator that fixes this from the chains' own samples alone; a correction
needs something that links the modes. Two such tools are provided, with different guarantees
(derivations, proofs and the exact status of each statement are in
`verification/tempering/theory.md`).

**Parallel tempering** (`betas`). One replica of the sampler runs at each inverse temperature
in a ladder ending at 1 and neighbours exchange states; the replica at \(\beta\) targets
\(L^\beta P\) (\(L\) the likelihood of the data given the labels and component parameters,
\(P\) the rest of the model), so \(\beta = 1\) is the posterior.

```r
betas <- ptLadder(8, beta_min = 0.05)           # any ladder is valid; it only affects efficiency
fit <- callMDI(X, n_iter = 5000, thin = 5, types = c("MVN", "MVN"), K_max = c(6, 6), betas = betas)
ptDiagnostics(fit)                              # exchange rates, round trips (no guarantee)
```

`fitMDI()` and `runMCMCChains()` take the same `betas`. *Guaranteed*: each exchange, round and
iteration leaves the product of tempered targets invariant, so the \(\beta = 1\) chain targets
the posterior for any ladder (proved in Lean for finite spaces; ergodic averages converge
under the positivity argued in the theory note). *Not guaranteed*: faster mixing, which is the
reason to use it. The plain chain has the same asymptotic guarantee, and no finite-time bound
is available here.

**Weighted ensembles** (`smcMDI()`, `smcReplicates()`). Many chains start from exact draws of
the prior, are annealed to the posterior along the same path and weighted by their importance
weights (annealed importance sampling / sequential Monte Carlo). *Guaranteed*: with a fixed
schedule the weighted sum is *exactly unbiased* for the unnormalised posterior, and the evidence
estimate is unbiased, for any number of particles and whether or not the Gibbs sweeps mix
(proved in Lean for annealed importance sampling, exact rational enumeration for SMC with
resampling); the ratio estimators are consistent as the number of independent runs grows, with
any fixed number of particles per run. *Not guaranteed*: any bound on the variance. In the
four-cluster example below the path from the prior to the posterior has a sharp transition,
and 20,000 particles had an effective sample size of 1.6; with resampling the effective
sample size looked healthy while the mode masses were wrong. An adaptive schedule is
consistent but not exactly unbiased; `beta_start > 0` is conditional on a start that the
sampler cannot certify (a proved bias bound is in the theory note).

```r
runs <- smcReplicates(X, c("MVN", "MVN"), n_runs = 8, n_particles = 200, K_max = c(6, 6))
smcSE(runs, function(labels) paste(sort(table(labels[, 1])), collapse = "-"))  # jackknife SE over runs
weightedConsensus(runs$combined)                # point estimate and weighted similarity matrix
compareRuns(runs)                               # agreement between independent runs (no guarantee)
```

Helpers: `smcWeights()`, `smcDiagnostics()`, `smcWeightDiagnostic()` (Pareto \(\hat k\)
of the weights of an unresampled run), `weightedPSM()`, `smcPosterior()` (weighted
distribution of any function of the partition, for example the mass of a mode),
`resampleSMC()`, `smcAsChain()` (feeds `processMCMCChain()`), `combineSMC()`,
`smcSE()`, `compareRuns()`.

**Supported**: complete data, `"G"`, `"MVN"` and `"C"` views, no outlier component
(`"TAGM"`, Gaussian process views and missing values are refused); weighted ensembles also need
unsupervised views. Cost: `length(betas)` times a chain for tempering; memory proportional to
the number of particles times the data size for the ensembles.

**What the four-cluster example shows** (`verification/tempering/`; one dataset, one model;
four well-separated clusters fitted with three components, exact posterior masses of the merge
patterns 0.52, 0.30, 0.10, 0.08): single plain chains stayed in one pattern in 10 of 12 runs, and
160 pooled chains had total variation distance 0.31 from the exact masses; the parallel
tempering cold chain recovered the exact masses to within noise when 12 runs were pooled (single runs
were noisy: 0.06 to 0.28); weighted ensembles from the prior failed (wrong, unstable masses),
as explained above; starting particles at \(\beta^* = 0.7\) improved the pooled masses to
0.43/0.32/0.13/0.13, which is an illustration and not a guarantee. Predicted round
trips for tempering (about 900) were far above those observed (0 to 3), so exchange rates alone
do not show that tempering works here. Agreement of independent runs (`compareRuns()`) is the check
to use; it can show failure and cannot prove success.

## Interpreting Results

- **High φ**: Datasets agree in underlying structure
- **Low φ**: Datasets capture independent biological variation, consider analyzing separately
- **PSM blocks**: Well-separated compartments; diffuse PSMs suggest overlapping biology or noise
- **Poor chain mixing**: Re-run with more iterations or check for data quality issues
- **Chains in local modes**: Consider consensus clustering to explore multiple posterior regions

## Model Types

- **G**: Gaussian (diagonal covariance)
- **MVN**: Multivariate normal (full covariance)
- **C**: Categorical
- **GP**: Gaussian process (squared exponential kernel)
- **TAGM**: t-augmented Gaussian (MVN with global MVT for outliers)
- **TAGPM**: t-augmented Gaussian Process (GP with global MVT for outliers)

## References

**Consensus clustering**: Coleman, S., Kirk, P.D.W. & Wallace, C. (2022). [Consensus clustering for Bayesian mixture models](https://doi.org/10.1186/s12859-022-04830-8). *BMC Bioinformatics* 23, 290.

**Practical guide**: Coleman, S. (2024). [Circumventing poor mixing in Bayesian model-based clustering](https://stcolema.github.io/posts/consensusClustering/consensus_clustering.html).

**Semi-supervised MDI**: Coleman, S., et al. (2024). Semi-supervised integration of single-cell transcriptomic and protein spatial distribution data. *bioRxiv*. doi: [10.1101/2024.02.08.579519](https://doi.org/10.1101/2024.02.08.579519)

## Missing data

Entries that are `NA` in any view are treated as missing at random and imputed
inside the sampler, so no pre-imputation is needed. Rows or columns with partial
observations are used as far as they are observed; a column with no observed
value is rejected. Use `save_imputed = TRUE` to record the imputations.

## Bayesian workflow

```r
# 1. Look at what the priors imply before fitting (see ?mdiPrior for guidance)
prior_sims <- simulatePriorPredictive(X, types, K_max = K, n_datasets = 50)
plotPredictiveCheck(X[[1]], prior_sims, column = 1)

# 2. Fit several chains. fitMDI() reports each chain as it finishes and checks
#    convergence (rank-normalised split Rhat and bulk/tail ESS) before returning
chains <- fitMDI(X, n_chains = 4, n_iter = 10000, thin = 10, types = types, K_max = K, convergence_burn = 5000)

# 3. Look at the result: print() is a short report, summary() has per-chain
#    detail and the full convergence table
chains
summary(chains)

# 4. Does the fitted model reproduce the data?
post_sims <- simulatePosteriorPredictive(chains, X, n_draws = 100, burn = 5000)
plotPredictiveCheck(X[[1]], post_sims, style = "statistic", statistic = sd, statistic_name = "SD")
predictiveCheck(X, post_sims, function(m) max(abs(m[, 1])))
```

`fitMDI()` is `runMCMCChains()` plus `assessConvergence()`, with messages; it
stays quiet with `verbose = FALSE` or `options(mdir.quiet = TRUE)`. Printing a
fit, one chain or a list of chains, gives a report rather than the sampled
arrays, and `summary()` gives posterior summaries (in the style of `mclust` and
Stan): occupied components per view, the view association `phi`, and, after
`processMCMCChain()`, a clustering table for each view.

Diagnostics are computed on quantities that do not depend on label switching
(likelihoods, the view association parameters, concentrations, the number of
occupied components and the agreement between views), not on raw component
parameters.
