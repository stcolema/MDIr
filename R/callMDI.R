#' @title Call Multiple Dataset Integration
#' @description Runs a MCMC chain of the integrative clustering method,
#' Multiple Dataset Integration (MDI), to V datasets.
#' @param X Data to cluster. List of matrices with the N items to cluster held
#' in rows.
#' @param n_iter The number of iterations in the sampler.
#' @param thin The factor by which the samples generated are thinned, e.g. if
#' ``thin=50`` only every 50th sample is kept.
#' @param types Character vector indicating density types to use. 'G' (Gaussian
#' with diagonal covariance matrix) 'MVN' (multivariate normal), 'TAGM'
#' (t-adjust Gaussian mixture), 'GP' (MVN with Gaussian process prior on the
#' mean), 'TAGPM' (TAGM with GP prior on the mean), 'C' (categorical).
#' @param K_max The number of components in each view (the upper bound on the
#' number of clusters): a positive integer for each view, or a single one used
#' for every view. The default is \eqn{\min(\lfloor N / 2 \rfloor, 50)} per
#' view. The model is an overfitted mixture (Rousseau and Mengersen, 2011),
#' which needs more components than occupied clusters; after the run a message
#' is given if a view has all its components occupied in more than 5\% of the
#' second half of the saved draws (the first half is treated as burn in; runs
#' with fewer than 20 draws in that half are not checked), in which case raise ``K_max``
#' (see ``check_prior``). Semi-supervised views with no component beyond their
#' observed classes are not checked. The cost per sweep grows linearly with
#' ``K_max``.
#' @param control A \code{\link{mdirControl}} object: the proposal windows of the
#' Gaussian process hyperparameters and whether and for how long they are adapted
#' during burn in.
#' @param R Deprecated; use \code{n_iter}.
#' @param K Deprecated; use \code{K_max}.
#' @param initial_labels Initial clustering. $N x V$ matrix of integers. In a
#' semi-supervised view (one with fixed items) the values of the fixed items are
#' the observed class codes. The sampler numbers the observed classes in sorted
#' order, so that the \eqn{j}-th smallest observed code is component \eqn{j}
#' (component \eqn{j - 1} in the 0-based ``allocations``). ``pred`` and the
#' column names of ``allocation_probability`` (from
#' \code{\link{processMCMCChain}} and related functions) use the original
#' codes; ``class_map`` in the output records the code of each component.
#' Components beyond the \eqn{C} observed classes hold no observed class and are
#' given the codes \eqn{m + 1, \ldots, m + K - C}, where \eqn{m} is the largest
#' code observed in any view, so they never coincide with a class observed in any
#' view (views often share one coding, as from \code{\link{prepareMDILabels}}).
#' These components are exchangeable, so their codes in ``class_map`` do not
#' identify clusters; ``pred`` codes the clusters of items in unobserved
#' classes \eqn{m + 1, m + 2, \ldots} from a point estimate of the partition
#' (see \code{\link{processMCMCChain}}). If every semi-supervised view observes
#' the same codes \eqn{1, \ldots, C}, the codes of the components are
#' \eqn{1, \ldots, K}. The observed codes must be integers no larger than
#' \eqn{K}, and, because unobserved items start at 1, there may be at most
#' \eqn{K} distinct values among the observed codes and 1.
#'
#' Unless ``initial_labels_as_intended = TRUE``, the values of the unfixed items
#' of a semi-supervised view are ignored (they are drawn from the proportions of
#' the observed classes) and may be ``NA``. Use ``NA`` rather than a placeholder
#' code for items of unknown class: a code given only to unobserved items is not
#' reserved, and is taken into account in \eqn{m} only if some view observes it
#' (\code{\link{prepareMDILabels}} turns placeholders into ``NA`` with its
#' argument ``unknown``). ``NA`` is an error for a fixed item, and anywhere when
#' ``initial_labels_as_intended = TRUE``.
#' @param fixed Which items are fixed in their initial label. $N x V$ matrix of
#' 0s and 1s. A view with any 1 is semi-supervised: the labels of its fixed
#' items are held at their codes in ``initial_labels`` (see there for how the
#' codes are numbered).
#' @param alpha The concentration parameter for the stick-breaking prior and the
#' weights in the model.
#' @param initial_labels_as_intended Logical indicating if the passed initial
#' labels are as intended or should ``generateInitialLabels`` be called.
#' @param proposal_windows Deprecated; use \code{control = mdirControl(proposal_windows = ...)}.
#' @param save_parameters Logical. Record the component parameters (means,
#' covariances, category probabilities, ...) at every saved iteration. These are
#' needed for posterior predictive checks (see ``simulatePosteriorPredictive``).
#' Set to ``FALSE`` to save memory for large models.
#' @param prior MDI-level prior hyperparameters, created by
#' \code{\link{mdiPrior}}. See its documentation for the defaults and how to
#' check them with \code{\link{simulatePriorPredictive}}.
#' @param density_prior Density-level (hierarchical) prior options, created by
#' \code{\link{densityPrior}}: pooling of the variance scale across components and
#' the priors of Gaussian process views, including a floor on the GP length scale.
#' @param time_points For Gaussian process views (\code{"GP"}, \code{"TAGPM"}): the
#' position of each column, for example the times of a time course. \code{NULL} (the
#' default) places the columns at 0, 1, ..., P - 1. Otherwise a list with an entry
#' for each view, \code{NULL} or a numeric vector with one finite, distinct value per
#' column (a plain vector is accepted when there is one view). The values need not
#' be equally spaced or sorted, and they are the same for every item: items
#' measured at different positions need those positions as columns, with
#' \code{NA} where an item was not measured. Length scales are in the units of the
#' positions, and \code{gp_min_length} of \code{\link{densityPrior}} is in multiples
#' of the smallest spacing between them.
#' @param check_prior Logical. Report a message if the prior on the weights is on
#' the side of the Rousseau and Mengersen (2011) threshold that duplicates rather
#' than empties superfluous components (see \code{\link{mdiPrior}}), and, after
#' the run, if a view has all its components occupied in more than 5\% of the
#' second half of the saved draws (see ``K_max``). Set \code{options(mdir.quiet = TRUE)} to silence
#' both globally.
#' @param save_imputed Logical. Record the imputed value of every missing entry
#' at every saved iteration (``FALSE`` by default).
#' @param save_pointwise Logical. Record the log-likelihood of every item at every
#' saved iteration (an iterations x N matrix, ``pointwise_likelihood``), for
#' \code{\link{pointwiseLogLik}} and information criteria. ``FALSE`` by default;
#' the total over items (``joint_likelihood``) is always recorded.
#' @param phi_update How the \eqn{\phi} parameters are updated. ``"slice"`` (the
#' default) draws each \eqn{\phi_{lm}} from its conditional with the strategic
#' latent variable integrated out, using one slice-sampling update (Neal, 2003)
#' that needs no tuning. ``"gibbs"`` is the update conditional on the
#' strategic latent variable. Both have the same target;
#' the slice update mixes faster (see ``NEWS.md``).
#' @param betas Inverse temperatures for parallel tempering: a strictly
#' increasing vector in (0, 1] whose last element is 1 (the posterior), for
#' example from \code{\link{ptLadder}}. One replica of the sampler runs at
#' each temperature and neighbouring replicas exchange states. The chain at
#' \code{beta = 1} targets the posterior for any ladder: each exchange leaves the
#' product of tempered targets invariant (proved for finite state spaces, see
#' \code{verification/tempering/theory.md}). That the exchanges speed up mixing is
#' \strong{not} guaranteed, and no finite-time bound is available; the plain chain
#' (\code{betas = 1}, the default) has the same asymptotic guarantee. A single
#' value other than 1 samples the likelihood-tempered target and is only useful
#' for testing. Tempering requires complete data, \code{"G"}, \code{"MVN"} or
#' \code{"C"} views and no outlier component, and multiplies the run time by
#' \code{length(betas)}; see \code{\link{ptDiagnostics}}.
#' @param swap_scheme How replicas are paired for exchange. \code{"deo"}
#' (default) alternates deterministically between even and odd neighbouring
#' pairs, the non-reversible scheme of Syed et al. (2022); \code{"seo"} chooses
#' the parity at random (reversible). Both leave the tempered targets invariant.
#' @param swap_every Attempt exchanges after every \code{swap_every} sweeps.
#' @param split_merge Number of attempts per view and sweep of a split-merge style
#' move: two components are chosen at random, the free items in them are
#' re-allocated one at a time in random order with probability proportional to the
#' item's prior factor times the collapsed predictive density, and the
#' proposal is accepted or rejected exactly (an independence Metropolis-Hastings
#' step; Dahl, 2005). It targets the same posterior (invariance proved for
#' finite spaces, \code{verification/tempering/theory.md}); that it improves mixing
#' is not guaranteed. \code{0} (default) turns it off. Requires \code{"G"},
#' \code{"MVN"}, \code{"C"} or outlier-component (\code{"TAGM"}) views; with an outlier
#' component each item chooses a (component, outlier flag) pair, the outlier option adding the fixed
#' outlier density and leaving the component statistics unchanged. Observed labels
#' (semi-supervised views) and missing values are allowed (the move scores a flagged item with the
#' outlier density of its complete, imputed vector); \code{betas} may be combined with it for views without an outlier
#' component (tempering itself refuses outlier components).
#' @param joint_allocation Size of the blocks of views whose labels are redrawn together for each item (a block of
#' views per item and sweep, after the ordinary allocation step). The labels of an item in the views of
#' a block are drawn from their exact joint conditional given everything else, so the move leaves
#' the posterior invariant (it is a block of a Gibbs sweep). It matters when views are
#' strongly associated: a move of an item in one view alone breaks its agreement with the others and
#' pays a factor (1 + phi) for each view it agrees with, so clusters that are aligned across
#' views are hard to merge or split by single-view moves; a joint move keeps the alignment.
#' Use the number of views to redraw the item in all of them at once; with more views than the block
#' size a random subset of views is used for each item. The cost grows as 3 to the power of
#' the block size, with the number of components entering linearly, so a block of the 2 to 4
#' views is cheap even with 100 components. \code{0} (default) turns it off. Allowed for every
#' density, outlier components, missing values and observed labels, and with \code{betas}.
#' @return An object of class \code{mdir_fit}: a named list containing the
#' sampled partitions, component weights, phi and mass parameters, model fit
#' measures and some details on the model call. It prints as a short report
#' (see \code{\link{print.mdir_fit}}); use \code{summary()} for posterior
#' summaries. Missing data (``NA`` entries in ``X``) are treated as missing at random and
#' imputed within the sampler.
#'
#' The per-item allocation probabilities (``allocation_probabilities``, an
#' \eqn{N \times K \times} draws array per view) are recorded only for
#' semi-supervised views, where they give the class probabilities. For other
#' views the entry is ``NULL``; the allocations are in ``allocations``. Their
#' columns for components beyond the observed classes are not identified (see
#' ``class_map``); \code{\link{processMCMCChain}} sums them in each draw.
#'
#' ``joint_likelihood`` is the log-likelihood of the data under the MDI model
#' with the component assignments of every item summed out, at each saved
#' draw. It differs from ``observed_likelihood``, which sums over each view's
#' components separately with that view's own normalised weights and so ignores
#' the coupling between views (the two coincide when every \eqn{\phi} is zero).
#' In a semi-supervised view the observed labels are treated as data: an item
#' with an observed label contributes the joint density of its data and label.
#' 
#' ``normalising_constant`` is the MDI normalising constant \eqn{Z} at the start of each saved sweep (a trace of the
#' weights and \eqn{\phi}), not a marginal likelihood of the data; use ``joint_likelihood`` or
#' \code{\link{smcMDI}} for that. ``evidence`` is a deprecated alias of the same vector.
#'
#' ``class_map`` is a list with an entry for each view: for a semi-supervised
#' view, the integer vector whose \eqn{k}-th element is the class code (in
#' ``initial_labels``) of component \eqn{k} (component \eqn{k - 1} in the 0-based
#' ``allocations``); \code{NULL} for other views. Fits made before it was
#' recorded are treated as having the codes \eqn{1, \ldots, K}.
#' ``n_observed_classes`` is the number \eqn{C} of observed classes of each
#' view (0 for unsupervised views). In a semi-supervised view the label-swap move
#' of the sampler permutes only the components beyond the first \eqn{C}: these
#' "extra" components hold no observed class and are exchangeable, so their
#' codes in ``class_map`` are placeholders that do not identify a cluster from
#' one draw (or chain) to the next. The summaries of
#' \code{\link{processMCMCChain}}, \code{\link{predictFromMultipleChains}},
#' \code{\link{compileConsensusClustering}} and \code{\link{predictMDI}}
#' therefore report the observed classes and the summed probability of the
#' extra components (``"new"``), and code the clusters of items in unobserved
#' classes from a point estimate of the partition. Fits that do not record
#' ``n_observed_classes`` (made by older versions) are summarised over all
#' \eqn{K} components, as before, with a message.
#' @references Neal, R. M. (2003). Slice sampling. \emph{Annals of Statistics},
#' 31(3), 705-767.
#'
#' Rousseau, J. and Mengersen, K. (2011). Asymptotic behaviour of the posterior
#' distribution in overfitted mixture models. \emph{Journal of the Royal
#' Statistical Society B}, 73(5), 689-710.
#' @examples
#'
#' N <- 100
#' X <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
#' Y <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
#'
#' truth <- c(rep(1, N / 2), rep(2, N / 2))
#' data_modelled <- list(X, Y)
#'
#' V <- length(data_modelled)
#'
#' # This n_iter is much too low for real applications
#' n_iter <- 100
#' thin <- 5
#' burn <- 10
#'
#' K_max <- rep(10, V)
#' types <- rep("G", V)
#'
#' mcmc_out <- callMDI(data_modelled, n_iter, thin, types, K_max = K_max)
#'
#' @export
callMDI <- function(X,
                    n_iter,
                    thin,
                    types,
                    K_max = NULL,
                    initial_labels = NULL,
                    fixed = NULL,
                    alpha = NULL,
                    initial_labels_as_intended = FALSE,
                    proposal_windows = NULL,
                    save_parameters = TRUE,
                    save_imputed = FALSE,
                    prior = mdiPrior(),
                    density_prior = densityPrior(),
                    time_points = NULL,
                    check_prior = TRUE,
                    save_pointwise = FALSE,
                    phi_update = c("slice", "gibbs"),
                    betas = 1,
                    swap_scheme = c("deo", "seo"),
                    swap_every = 1L,
                    split_merge = 0L,
                    joint_allocation = 0L,
                    control = mdirControl(),
                    R = NULL,
                    K = NULL) {
  n_iter <- .mdirRenamedArg(if (missing(n_iter)) NULL else n_iter, R, "n_iter", "R", "callMDI", required = TRUE)
  K_max <- .mdirRenamedArg(if (missing(K_max)) NULL else K_max, K, "K_max", "K", "callMDI")
  K <- K_max
  control <- .mdirResolveControl(
    missing(control), control,
    if (!missing(proposal_windows)) list(proposal_windows = proposal_windows) else list(),
    "callMDI"
  )
  proposal_windows <- control$proposal_windows
  auto_tune <- control$auto_tune
  n_burn <- .mdirResolveAutoTune(auto_tune, control$n_burn, n_iter)

  phi_update <- match.arg(phi_update)
  .mdirCheckCount(split_merge, "split_merge", 0)
  .mdirCheckJointAllocation(joint_allocation)
  swap_scheme <- match.arg(swap_scheme)
  betas <- .mdirCheckLadder(betas)
  if (!is.numeric(swap_every) || length(swap_every) != 1 || is.na(swap_every) || swap_every < 1) {
    stop("`swap_every` must be a positive integer.", call. = FALSE)
  }
  if (!is.logical(save_pointwise) || length(save_pointwise) != 1 || is.na(save_pointwise)) {
    stop("`save_pointwise` must be TRUE or FALSE.", call. = FALSE)
  }

  # Check that n_iter >= thin
  checkNumberOfSamples(n_iter, thin)

  # Check inputs and translate to C++ inputs
  checkDataCorrectInput(X, types)

  # The number of items modelled
  N <- nrow(X[[1]])

  # The number of views modelled
  V <- length(X)

  # The number of measurements in each view
  P <- lapply(X, ncol)

  # The number of components in each view: a single value is used for every
  # view; the default is min(floor(N / 2), 50)
  K <- .mdirResolveKMax(K, N, V)

  no_labels_passed <- is.null(initial_labels)
  if (no_labels_passed) {
    initial_labels <- matrix(1, N, V)
    if (initial_labels_as_intended) {
      stop("Cannot fail to pass initial labels and pass ``initial_labels_as_intended=TRUE``.")
    }
  }

  if (is.null(fixed)) {
    fixed <- matrix(0, N, V)
  }

  # Check that the matrix indicating observed labels is correctly formatted.
  checkFixedInput(fixed, N, V)

  if (check_prior) {
    for (m in .checkSparsity(X, types, K, prior)) message(m)
  }

  # Translate user input into appropriate types for C++ function
  density_types <- translateTypes(types)
  outlier_types <- setupOutlierComponents(types)
  gp_used <- types %in% c("GP", "TAGPM")

  if (is.null(alpha)) {
    alpha <- rep(1, V)
  }

  # The user's class codes, before they are recoded for the sampler
  user_labels <- initial_labels
  # Generate initial labels. Uses the stick-breaking prior if unsupervised,
  # proportions of observed classes is semi-supervised.
  initial_labels <- generateInitialLabels(initial_labels, fixed, K, alpha,
    labels_as_intended = initial_labels_as_intended
  )
  class_map <- .mdirClassMap(user_labels, fixed, K)
  n_observed_classes <- .mdirNObservedClasses(user_labels, fixed)

  proposal_windows <- processProposalWindows(proposal_windows, types)
  time_points <- .mdirTimePoints(time_points, X, types)

  # The allocation probabilities (N x K x draws) are large and only used for
  # semi-supervised views
  is_semisupervised <- apply(fixed, 2, function(x) any(x == 1))

  t_0 <- Sys.time()

  # Pull samples from the MDI model
  mcmc_output <- runMDI(
    n_iter,
    thin,
    X,
    K,
    density_types,
    outlier_types,
    initial_labels,
    fixed,
    proposal_windows,
    save_parameters,
    save_imputed,
    as.numeric(prior),
    as.numeric(density_prior),
    time_points,
    save_allocation_probabilities = as.integer(is_semisupervised),
    save_pointwise = save_pointwise,
    phi_slice = (phi_update == "slice"),
    betas = betas,
    swap_scheme = as.integer(swap_scheme == "seo"),
    swap_every = as.integer(swap_every),
    split_merge = as.integer(split_merge),
    joint_allocation = as.integer(joint_allocation),
    auto_tune = auto_tune,
    n_burn = n_burn
  )
  
  # Traces are returned as one-column matrices; use plain vectors
  for (nm in c("complete_likelihood", "observed_likelihood", "joint_likelihood", "normalising_constant", "mass_acceptance_rate")) {
    mcmc_output[[nm]] <- as.numeric(mcmc_output[[nm]])
  }
  # The windows in use at the end, as plain vectors like the ones passed in
  mcmc_output$final_proposal_windows <- lapply(mcmc_output$final_proposal_windows, as.numeric)
  # `evidence` is the former name of `normalising_constant`; both are kept
  mcmc_output$evidence <- mcmc_output$normalising_constant
  if (!save_pointwise) {
    mcmc_output["pointwise_likelihood"] <- list(NULL)
  }
  mcmc_output$allocation_probabilities[!is_semisupervised] <- list(NULL)
  mcmc_output$sample_ids <- row.names(X[[1]])

  t_1 <- Sys.time()
  time_taken <- t_1 - t_0

  # Record details of model run to output
  # MCMC details
  mcmc_output$thin <- thin
  # `R` is the former name of `n_iter`; kept so saved fits and older code still work
  mcmc_output$n_iter <- n_iter
  mcmc_output$R <- n_iter
  mcmc_output$burn <- 0

  # Density choice
  mcmc_output$types <- types

  # Proportion of missing entries in each view
  mcmc_output$missing_proportion <- vapply(X, function(x) mean(is.na(x)), numeric(1))

  # Dimensions of data
  mcmc_output$P <- P
  mcmc_output$N <- N
  mcmc_output$V <- V

  # Number of components modelled
  mcmc_output$K <- K

  # Record hyperparameter choice
  mcmc_output$alpha <- alpha
  mcmc_output$prior <- prior
  mcmc_output$density_prior <- density_prior
  mcmc_output$time_points <- time_points
  mcmc_output$phi_update <- phi_update
  mcmc_output$betas <- betas
  mcmc_output$split_merge <- c(list(moves = as.integer(split_merge)), mcmc_output$split_merge)
  mcmc_output$joint_allocation <- as.integer(joint_allocation)
  mcmc_output$tempering <- .mdirTidyTempering(mcmc_output$tempering, betas, swap_scheme)

  # Indicate if the model was semi-supervised or unsupervised
  mcmc_output$Semisupervised <- is_semisupervised
  mcmc_output$Overfitted <- rep(TRUE, V)
  mcmc_output$class_map <- class_map
  mcmc_output$n_observed_classes <- n_observed_classes

  # Proposal windows if any used
  mcmc_output$proposal_windows <- proposal_windows
  mcmc_output$auto_tune <- auto_tune
  mcmc_output$n_burn <- n_burn

  for (v in seq(1, V)) {
    if (is_semisupervised[v]) {
      known_labels <- which(fixed[, v] == 1)
      K_fix <- length(unique(initial_labels[known_labels, v]))
      is_overfitted <- (K[v] > K_fix)
      mcmc_output$Overfitted[v] <- is_overfitted
    }
    if (gp_used[v]) {
      hypers <- vector("list", 3)
      names(hypers) <- c("amplitude", "length", "noise")
      hypers$amplitude <- mcmc_output$hypers[[v]][, seq(1, K[v]), drop = FALSE]
      hypers$length <- mcmc_output$hypers[[v]][, seq(K[v] + 1, 2 * K[v]), drop = FALSE]
      hypers$noise <- mcmc_output$hypers[[v]][, seq(2 * K[v] + 1, 3 * K[v]), drop = FALSE]
      mcmc_output$hypers[[v]] <- hypers
    } else {
      mcmc_output$hypers[[v]] <- NA
    }
  }
  
  # Record how long the algorithm took
  mcmc_output$Time <- time_taken

  # After the run: does a view fill every component?
  if (check_prior) {
    for (m in .mdirCheckSaturation(mcmc_output$N_k, K, n_observed_classes)) message(m)
  }

  # A classed list (every `$` access still works): print() and summary() show
  # a report instead of the sampled arrays, see R/mdirFitMethods.R
  class(mcmc_output) <- c("mdir_fit", class(mcmc_output))

  mcmc_output
}
