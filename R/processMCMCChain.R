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
#' ``batchSemiSupervisedMixtureModel`` with some additional entries, given per
#' view. For a semi-supervised view with \eqn{C} observed classes and
#' \eqn{K} components:
#'  * ``allocation_probability``: \eqn{N \times (C + 1)} matrix. A column
#'  for each observed class, named by its code (see ``class_map`` in
#'  \code{\link{callMDI}}), holding the point estimate (mean or median over
#'  draws) of the Rao-Blackwellised probability of that class; then the
#'  column ``"new"``, the point estimate of the summed probability of the other
#'  \eqn{K - C} components, i.e. of belonging to a class not among the
#'  observed ones. If \eqn{K = C} there is no ``"new"`` column. This used to
#'  be an \eqn{N \times K} matrix (a breaking change): the components that
#'  hold no observed class are exchangeable and the sampler's label-swap move
#'  permutes them, so the mean of any one of their columns mixes different
#'  clusters, whereas their sum in each draw does not depend on their labels.
#'
#'  * ``prob``: \eqn{N} vector, the largest entry of each row of
#'  ``allocation_probability``. For an item predicted to an unobserved class
#'  this is the probability of belonging to any unobserved class, not to the
#'  particular cluster ``pred`` gives it.
#'
#'  * ``pred``: \eqn{N} vector, the predicted class of each item. If the
#'  largest entry of its row is an observed class, ``pred`` is that class's
#'  code. Otherwise the item belongs to an unobserved class: these items are
#'  split into clusters by a label-invariant point estimate of their partition,
#'  \code{salso::salso} on the sampled allocations of these items alone (their
#'  co-clustering with each other, not with the observed classes), and the
#'  clusters are coded \eqn{m + 1, m + 2, \ldots} in order of
#'  first appearance, where \eqn{m} is the largest code observed in any view.
#'  This calls \code{salso::salso} once for each semi-supervised view with
#'  such items, which costs about as much as the point estimate of an
#'  unsupervised view.
#'
#'  * ``allocation_probabilities``: the sampled probabilities of every
#'  component after the burn in (\eqn{N \times K \times} draws), kept as
#'  recorded. Their columns beyond the first \eqn{C} are not identified.
#'
#' For an unsupervised view ``pred`` is \code{salso::salso} on the sampled
#' allocations, and ``allocation_probability`` and ``prob`` are \code{NULL}.
#'
#' Fits that do not record ``n_observed_classes`` (made by older versions) are
#' summarised as before, over all \eqn{K} components with the codes of
#' ``class_map`` (or \eqn{1, \ldots, K}), with a message that the columns of
#' the extra components are not identified.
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
  .mdirProcessChain(mcmc_output, burn, point_estimate_method, construct_psm)
}

# Internal: processMCMCChain(). With `cluster_new = FALSE` the items of a
# semi-supervised view predicted to belong to an unobserved class are left NA in
# `pred` (predictFromMultipleChains() clusters them on the pooled draws).
.mdirProcessChain <- function(mcmc_output, burn,
                              point_estimate_method = "mean",
                              construct_psm = FALSE,
                              cluster_new = TRUE) {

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

      # Drop the allocation probabilities from the warm up period. The raw
      # draws keep all K columns; those of the extra components (holding no
      # observed class) are not identified.
      new_output$allocation_probabilities[[v]] <- mcmc_output$allocation_probabilities[[v]][, , -dropped_indices, drop = F]

      # The estimate of the allocation probability matrix (observed classes and
      # the summed extra components), the probability of the most probable
      # column and the predicted class
      .info <- .mdirClassInfo(new_output, v)
      if (!.info$identified) {
        .mdirUnidentifiedMessage(v)
      }
      .summary <- .mdirSemiSupervisedSummary(
        calcAllocProb(new_output, v, method = point_estimate_method),
        .info,
        .mdirViewSlice(new_output$allocations, v),
        cluster_new = cluster_new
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
  n_obs <- lapply(chains, function(x) x$n_observed_classes)
  if (!all(vapply(maps, identical, logical(1), maps[[1]])) ||
      !all(vapply(n_obs, function(n) identical(as.integer(n), as.integer(n_obs[[1]])), logical(1)))) {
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
  as.integer(codes)
}

# Internal: what is known about the classes of semi-supervised view v.
#   identified: whether the number of observed classes C is known. Components
#     1, ..., C hold the observed classes and are anchored; components
#     C + 1, ..., K ("extra") hold no observed class and are exchangeable, so
#     only their total probability is identified.
#   codes: the codes of the C observed classes (all K codes if not identified).
#   has_new: K > C, i.e. a "new" column (the summed extra components).
#   m: the largest code observed in any view; unobserved clusters are coded
#     m + 1, m + 2, ....
# Fits made before `n_observed_classes` was recorded are identified only when
# the view is not overfitted (K = C).
.mdirClassInfo <- function(fit, v) {
  K_v <- as.integer(fit$K[v])
  codes <- .mdirClassCodes(fit, v)
  C <- NULL
  if (length(fit$n_observed_classes) >= v) {
    C <- as.integer(fit$n_observed_classes[v])
  } else if (length(fit$Overfitted) >= v && isFALSE(fit$Overfitted[v])) {
    C <- K_v
  }
  if (is.null(C)) {
    return(list(identified = FALSE, K = K_v, codes = codes, has_new = FALSE))
  }
  has_new <- K_v > C
  list(
    identified = TRUE, K = K_v, C = C, codes = codes[seq_len(C)], has_new = has_new,
    m = if (has_new) codes[C + 1] - 1L else NA_integer_
  )
}

# Internal: the column names of the summarised allocation probabilities.
.mdirClassColumns <- function(info) {
  if (info$has_new) c(info$codes, "new") else as.character(info$codes)
}

# Internal: collapse an items x K (x draws) array of per-component probabilities
# to items x (C + 1) (x draws): the C observed classes, then the sum over the
# extra components, which is invariant to permutations of them. Unchanged when
# the view has no extra component or C is not known.
.mdirCollapseExtras <- function(x, info) {
  if (!info$identified || !info$has_new) {
    return(x)
  }
  C <- info$C
  observed <- seq_len(C)
  extra <- seq(C + 1, dim(x)[2])
  if (length(dim(x)) == 3) {
    out <- array(0, c(dim(x)[1], C + 1, dim(x)[3]))
    out[, observed, ] <- x[, observed, , drop = FALSE]
    out[, C + 1, ] <- rowSums(aperm(x[, extra, , drop = FALSE], c(1, 3, 2)), dims = 2)
  } else {
    out <- cbind(x[, observed, drop = FALSE], rowSums(x[, extra, drop = FALSE]))
  }
  out
}

# Internal: tell the user that an old fit is summarised over all K columns.
.mdirUnidentifiedMessage <- function(v) {
  if (!isTRUE(getOption("mdir.quiet"))) {
    message(
      "View ", v, ": the fit does not record the number of observed classes ",
      "(`n_observed_classes`), so all K columns of the allocation probabilities are ",
      "summarised as before. The columns of components that hold no observed class are not ",
      "identified (the sampler permutes them). Refit, or set `n_observed_classes` in the fit."
    )
  }
}

# Internal: the point estimates of semi-supervised view v from its items x
# columns matrix of summarised allocation probabilities (see
# .mdirCollapseExtras). `prob` is the row maximum. An item whose most probable
# column is an observed class is predicted as that class's code. The others
# belong to a class not among the observed ones: they are split into clusters by
# a label-invariant point estimate of their partition, salso::salso() on the
# columns of the draws x items matrix `allocations` of the view that hold them,
# and the clusters are coded m + 1, m + 2, ... in order of first appearance. With
# `cluster_new = FALSE` they are left NA (used when the chains are pooled
# later). Old fits (C not known) take the argmax over all K columns, as before.
.mdirSemiSupervisedSummary <- function(alloc_prob, info, allocations = NULL, cluster_new = TRUE, ...) {
  if (!info$identified) {
    colnames(alloc_prob) <- info$codes
    return(list(
      allocation_probability = alloc_prob,
      prob = apply(alloc_prob, 1, max),
      pred = info$codes[apply(alloc_prob, 1, which.max)]
    ))
  }
  colnames(alloc_prob) <- .mdirClassColumns(info)
  best <- apply(alloc_prob, 1, which.max)
  pred <- rep(NA_integer_, nrow(alloc_prob))
  observed <- best <= info$C
  pred[observed] <- info$codes[best[observed]]
  if (any(!observed) && cluster_new) {
    # Partition the items of unobserved classes by their own co-clustering only:
    # salso on all items could place them in an observed class's block, and
    # restricting that partition would then give them a cluster that neither the
    # partition nor their co-clustering supports
    new_items <- which(!observed)
    blocks <- if (length(new_items) == 1) {
      1L
    } else {
      as.integer(suppressWarnings(salso::salso(allocations[, new_items, drop = FALSE], ...)))
    }
    pred[new_items] <- info$m + match(blocks, unique(blocks))
  }
  list(
    allocation_probability = alloc_prob,
    prob = apply(alloc_prob, 1, max),
    pred = pred
  )
}
