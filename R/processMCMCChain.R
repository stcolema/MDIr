#' @title Process MCMC chain
#' @description Applies a burn in to and finds a point estimate for the output
#' of ``batchSemiSupervisedMixtureModel``.
#' @param mcmc_output Output from ``batchSemiSupervisedMixtureModel``
#' @param burn The number of MCMC samples to drop as part of a burn in.
#' @param point_estimate_method Summary statistic of the sampled allocation
#' probabilities used to define the point estimate in semi-supervised views.
#' Must be ``'mean'`` (the default) or ``'median'``. Element-wise medians of a
#' probability vector need not sum to one, so ``'median'`` can give rows of
#' ``allocation_probability`` that are not probability vectors.
#' @param construct_psm Logical indicating if PSMs be constructed in the
#' unsupervised views. Defaults to FALSE. If TRUE the PSM is constructed and
#' this is used to infer the point estimate rather than the sampled partitions.
#' @returns A named list similar to the output of
#' ``batchSemiSupervisedMixtureModel`` with some additional entries:
#'  * ``allocation_probability``: $(N x K)$ matrix. The point estimate of
#'  the allocation probabilities for each data point to each class. In
#'  semi-supervised views the columns are named by class code (see
#'  ``class_map`` in \code{\link{callMDI}}).
#'
#'  * ``prob``: $N$ vector. The point estimate of the probability of being
#'  allocated to the class with the highest probability.
#'
#'  * ``pred``: $N$ vector. The predicted class for each sample. In
#'  semi-supervised views this uses the class codes of ``initial_labels``.
#'
#' A single retained draw is allowed; the point estimate of an unsupervised view
#' is then that draw, relabelled 1, 2, ....
#'
#' @examples
#' N <- 100
#' X <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
#' Y <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
#'
#' truth <- c(rep(1, N / 2), rep(2, N / 2))
#' data_modelled <- list(X, Y)
#'
#' V <- length(data_modelled)
#'
#' # This R is much too low for real applications
#' R <- 100
#' thin <- 5
#' burn <- 10
#'
#' K_max <- 10
#' K <- rep(K_max, V)
#' types <- rep("G", V)
#'
#' mcmc_out <- callMDI(data_modelled, R, thin, types, K_max = K)
#' processMCMCChain(mcmc_out, burn)
#' @export
#' @importFrom stats median
#' @importFrom salso salso
processMCMCChain <- function(mcmc_output, burn,
                             point_estimate_method = "mean",
                             construct_psm = FALSE) {

  # Dimensions of the dataset
  N <- mcmc_output$N
  P <- mcmc_output$P
  K <- mcmc_output$K
  V <- mcmc_output$V

  multiple_views <- V > 1

  # The type of mixture model used
  types <- mcmc_output$types

  # Flag indicating if model contains GP
  gp_used <- types %in% c("GP", "TAGPM")

  # Indices for views
  view_inds <- seq(1, V)

  # MCMC iterations and thinning
  R <- mcmc_output$R
  thin <- mcmc_output$thin

  # Is the output semisupervised
  is_semisupervised <- mcmc_output$Semisupervised

  # What summary statistic is used to define our point estimates
  use_median <- point_estimate_method == "median"
  use_mean <- point_estimate_method == "mean"
  wrong_method <- !(use_median | use_mean)
  if (wrong_method) {
    stop("Wrong point estimate method given. Must be one of 'mean' or 'median'")
  }

  # The initial state (saved sample 1) is always dropped, then floor(burn / thin)
  # further saved samples
  eff_burn <- floor(burn / thin) + 1
  n_saved <- floor(R / thin) + 1
  if (eff_burn >= n_saved) {
    stop("The burn in (", burn, ") leaves no saved samples; ", n_saved - 1,
         " iterations were saved (R = ", R, ", thin = ", thin, ").")
  }

  # The indices dropped as part of the burn in
  dropped_indices <- seq_len(eff_burn)

  new_output <- mcmc_output

  new_output$mass <- mcmc_output$mass[-dropped_indices, , drop = F]
  new_output$weights <- mcmc_output$weights[-dropped_indices, , , drop = F]
  if (multiple_views) {
    # The information sharing parameters
    new_output$phis <- mcmc_output$phis[-dropped_indices, , drop = F]
  }

  # The model fit
  new_output$complete_likelihood <- mcmc_output$complete_likelihood[-dropped_indices] # , , drop = F]
  new_output$normalising_constant <- mcmc_output$normalising_constant[-dropped_indices]
  new_output$evidence <- new_output$normalising_constant
  if (!is.null(mcmc_output$observed_likelihood)) {
    new_output$observed_likelihood <- mcmc_output$observed_likelihood[-dropped_indices]
  }
  if (!is.null(mcmc_output$joint_likelihood)) {
    new_output$joint_likelihood <- mcmc_output$joint_likelihood[-dropped_indices]
  }
  if (!is.null(mcmc_output$pointwise_likelihood)) {
    new_output$pointwise_likelihood <- mcmc_output$pointwise_likelihood[-dropped_indices, , drop = FALSE]
  }
  if (!is.null(mcmc_output$outlier_weights)) {
    new_output$outlier_weights <- mcmc_output$outlier_weights[-dropped_indices, , drop = FALSE]
  }
  for (v in view_inds) {
    if (!is.null(mcmc_output$parameters) && length(mcmc_output$parameters[[v]]) > 0) {
      new_output$parameters[[v]] <- mcmc_output$parameters[[v]][-dropped_indices, , drop = FALSE]
    }
    if (!is.null(mcmc_output$pooled_hyperparameters) && length(mcmc_output$pooled_hyperparameters[[v]]) > 0) {
      new_output$pooled_hyperparameters[[v]] <- mcmc_output$pooled_hyperparameters[[v]][-dropped_indices, , drop = FALSE]
    }
    if (!is.null(mcmc_output$imputed) && length(mcmc_output$imputed[[v]]) > 0) {
      new_output$imputed[[v]] <- mcmc_output$imputed[[v]][-dropped_indices, , drop = FALSE]
    }
  }

  # The allocations and outliers
  new_output$allocations <- mcmc_output$allocations[-dropped_indices, , , drop = F]
  new_output$outliers <- mcmc_output$outliers[-dropped_indices, , , drop = F]
  new_output$N_k <- mcmc_output$N_k[, , -dropped_indices, drop = F]

  new_output$allocation_probability <- vector("list", V)
  new_output$allocation_probabilities <- vector("list", V)
  new_output$prob <- vector("list", V)
  new_output$pred <- vector("list", V)

  if (construct_psm) {
    new_output$psms <- vector("list", V)
  }

  for (v in view_inds) {
    if (is_semisupervised[v]) {

      # Drop the allocation probabilities from the warm up period
      new_output$allocation_probabilities[[v]] <- mcmc_output$allocation_probabilities[[v]][, , -dropped_indices, drop = F]

      # The estimate of the allocation probability matrix, the probability of the
      # most probable class and the predicted class
      .summary <- .mdirSemiSupervisedSummary(
        calcAllocProb(new_output, v, method = point_estimate_method),
        .mdirClassCodes(new_output, v)
      )
      new_output$allocation_probability[[v]] <- .summary$allocation_probability

      new_output$prob[[v]] <- .summary$prob
      names(new_output$prob[[v]]) <- new_output$sample_ids

      new_output$pred[[v]] <- .summary$pred
    } else {
      # Keep the draws x items matrix even when one draw is retained
      new_output$pred[[v]] <- suppressWarnings(salso::salso(.mdirViewSlice(new_output$allocations, v)))
    }
    names(new_output$pred[[v]]) <- new_output$sample_ids

    if (construct_psm) {
      .psm <- createSimilarityMat(.mdirViewSlice(new_output$allocations, v))
      row.names(.psm) <- colnames(.psm) <- new_output$sample_ids
      new_output$psms[[v]] <- .psm
    }
    if (gp_used[v]) {
      new_output$hypers[[v]]$amplitude <- new_output$hypers[[v]]$amplitude[-dropped_indices, , drop = FALSE]
      new_output$hypers[[v]]$length <- new_output$hypers[[v]]$length[-dropped_indices, , drop = FALSE]
      new_output$hypers[[v]]$noise <- new_output$hypers[[v]]$noise[-dropped_indices, , drop = FALSE]
    }
  }

  if (multiple_views) {
    new_output$fusion_probabilities <- calcFusionProbabilityAllViews(new_output)
  }

  # Record the applied burn in
  new_output$burn <- burn

  # Return the MCMC object with burn in applied and point estimates found
  new_output
}

# Internal: the draws x items (or draws x components) matrix of view v of a
# draws x . x views array, kept as a matrix when there is a single draw.
.mdirViewSlice <- function(x, v) {
  matrix(x[, , v], nrow = dim(x)[1])
}

# Internal: chains pooled together must share their class codes.
.mdirCheckClassMaps <- function(chains) {
  maps <- lapply(chains, function(x) x$class_map)
  if (!all(vapply(maps, identical, logical(1), maps[[1]]))) {
    stop(
      "The chains record different class codes (class_map): they were fitted ",
      "with different observed classes and cannot be pooled."
    )
  }
  invisible(NULL)
}

# Internal: the class code of each component of semi-supervised view v, i.e.
# the codes of `initial_labels` (see `class_map` in ?callMDI). Fits made before
# `class_map` was recorded use the codes 1, ..., K.
.mdirClassCodes <- function(fit, v) {
  K_v <- fit$K[v]
  codes <- if (length(fit$class_map) >= v) fit$class_map[[v]] else NULL
  if (is.null(codes)) {
    codes <- seq_len(K_v)
  }
  codes
}

# Internal: name the columns of an items x components matrix of allocation
# probabilities by class code and find the most probable class of each item.
.mdirSemiSupervisedSummary <- function(alloc_prob, codes) {
  colnames(alloc_prob) <- codes
  list(
    allocation_probability = alloc_prob,
    prob = apply(alloc_prob, 1, max),
    pred = codes[apply(alloc_prob, 1, which.max)]
  )
}
