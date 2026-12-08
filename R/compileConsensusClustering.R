#' @title Compile Consensus Clustering
#' @description Performs consensus clustering on a list of MCMC chains from
#' ``runMCMCChains``.
#' @param mcmc_lst Output of ``runMCMCChains``.
#' @param D The iteration to use from within the chains. Defaults to the largest
#' possible value, i.e., the length of the chains.
#' @param W The number of chains to use in compiling the consensus clustring.
#' Defaults to the length of ``mcmc_lst`` but can be smaller.
#' @param construct_cm Logical indicating if the consensus matrix should be
#' constructed.
#' @param point_estimate_method Point estimate method for allocation
#' probabilities in semi-supervised views. One of ``"mean"`` (the default) or
#' ``"median"``.
#' @param ... Arguments passed to ``salso::salso`` for inferring a point
#' estimate in unsupervised views, and for clustering the items of unobserved
#' classes in semi-supervised views.
#' @returns A named list similar to the output of ``runMCMCChains``. In a
#' semi-supervised view with \eqn{C} observed classes:
#'
#'  * ``allocation_probability`` is an \eqn{N \times (C + 1)} matrix, the mean
#'  over the \eqn{W} chains of the probability of each observed class (columns
#'  named by code, see ``class_map`` in \code{\link{callMDI}}) and of the summed
#'  probability of the other components (``"new"``) at iteration ``D``. The
#'  other components are exchangeable and need not correspond between chains,
#'  so only their sum is identified. There is no ``"new"`` column if
#'  \eqn{K = C}. This used to have a column for each of the \eqn{K}
#'  components (a breaking change).
#'
#'  * ``prob`` is the largest entry of each row of ``allocation_probability``.
#'
#'  * ``pred`` is the code of the most probable observed class. Items whose most
#'  probable column is ``"new"`` are clustered by \code{salso::salso} on their
#'  own sampled allocations in the view, and the clusters get the codes
#'  \eqn{m + 1, m + 2, \ldots} in order of first appearance, where \eqn{m} is
#'  the largest code observed in any view.
#'
#'  * ``allocation_probabilities`` holds the sampled probabilities of every
#'  component at iteration ``D`` (items x components x chains). The columns of
#'  the components that hold no observed class are not identified.
#' @examples
#' \donttest{
#' N <- 500
#' K <- 4
#' P <- 10
#'
#' X <- generateSimulationDataset(K, N, P)
#' Y <- generateSimulationDataset(K, N, P)
#' Z <- generateSimulationDataset(K, N, P)
#'
#' row.names(Z$data) <- row.names(Y$data) <- row.names(X$data)
#'
#' data_modelled <- list(X$data, Y$data, Z$data)
#' V <- length(data_modelled)
#'
#' # This R is much too low for real applications
#' R <- 300
#' thin <- 30
#'
#' K_max <- 10
#' K <- rep(K_max, V)
#'
#' types <- rep("G", V)
#'
#' n_chains <- 5
#' mcmc_lst <- runMCMCChains(data_modelled, n_chains, R, thin, types, K_max = K)
#' cc <- compileConsensusClustering(mcmc_lst)
#' }
#' @export
compileConsensusClustering <- function(mcmc_lst, D = NULL, W = NULL,
                                       point_estimate_method = "mean",
                                       construct_cm = TRUE,
                                       ...) {
  first_chain <- mcmc_lst[[1]]
  .mdirCheckClassMaps(mcmc_lst)
  D_ub <- first_chain$R
  thin <- first_chain$thin

  N <- first_chain$N
  P <- first_chain$P
  V <- first_chain$V
  VC2 <- choose(V, 2)
  view_inds <- seq(1, V)

  K <- first_chain$K

  types <- first_chain$types
  gp_used <- types %in% c("GP", "TAGPM")

  is_semisupervised <- first_chain$Semisupervised
  multiple_views <- (V > 1)

  if (is.null(D)) {
    D <- D_ub
  }
  if (D > D_ub) {
    stop("D cannot be greater than ", D_ub, " for this list of chains.")
  }

  W_ub <- length(mcmc_lst)
  if (is.null(W)) {
    W <- W_ub
  }
  if (W > W_ub) {
    stop("W cannot be greater than ", W_ub, " for this list of chains.")
  }

  sample_used <- floor(D / thin) + 1
  width_inds <- seq(1, W)

  cc_lst <- list()
  cc_lst <- first_chain

  cc_lst$allocations <- list()
  cc_lst$weights <- list()
  cc_lst$outliers <- list()
  cc_lst$allocation_probabilities <- list()
  cc_lst$N_k <- list()
  cc_lst$hypers <- list()
  cc_lst$acceptance_count <- list()

  cc_lst$n_chains <- W

  cc_lst$mass <- matrix(0, W, V)
  cc_lst$phis <- matrix(0, W, VC2)
  cc_lst$Time <- cc_lst$normalising_constant <- cc_lst$complete_likelihood <- matrix(0, W, 1)

  for (v in view_inds) {
    cc_lst$outliers[[v]] <- cc_lst$allocations[[v]] <- matrix(0, W, N)
    cc_lst$N_k[[v]] <- cc_lst$weights[[v]] <- matrix(0, W, K[v])
    if (is_semisupervised[v]) {
      # As stored in the chains: K columns, or C + 1 for fits read from file
      cc_lst$allocation_probabilities[[v]] <- array(0, c(N, dim(first_chain$allocation_probabilities[[v]])[2], W))
    }
    cc_lst$hypers[[v]] <- cc_lst$acceptance_count[[v]] <- NA
    if (gp_used[v]) {
      cc_lst$acceptance_count[[v]] <- matrix(0, W, 3 * K[v])
      cc_lst$hypers[[v]] <- vector("list", 3)
      names(cc_lst$hypers[[v]]) <- names(first_chain$hypers[[v]])
      for (ii in seq(1, 3)) {
        cc_lst$hypers[[v]][[ii]] <- matrix(0, W, K[v])
      }
    }
  }

  for (w in width_inds) {
    .mcmc <- mcmc_lst[[w]]

    cc_lst$Time[w] <- .mcmc$Time
    cc_lst$normalising_constant[w] <- .mcmc$normalising_constant[sample_used]
    cc_lst$complete_likelihood[w] <- .mcmc$complete_likelihood[sample_used]
    cc_lst$mass[w, ] <- .mcmc$mass[sample_used, ]
    cc_lst$phis[w, ] <- .mcmc$phis[sample_used, ]

    for (v in view_inds) {
      cc_lst$allocations[[v]][w, ] <- .mcmc$allocations[sample_used, , v]
      cc_lst$outliers[[v]][w, ] <- .mcmc$outliers[sample_used, , v]
      cc_lst$N_k[[v]][w, ] <- .mcmc$N_k[seq(1, K[v]), v, sample_used]
      cc_lst$weights[[v]][w, ] <- .mcmc$weights[sample_used, seq_len(K[v]), v]
      if (is_semisupervised[v]) {
        if (!identical(dim(.mcmc$allocation_probabilities[[v]])[2], dim(cc_lst$allocation_probabilities[[v]])[2])) {
          stop("The chains store allocation probabilities of different widths for view ", v, ".", call. = FALSE)
        }
        cc_lst$allocation_probabilities[[v]][, , w] <- .mcmc$allocation_probabilities[[v]][, , sample_used]
      }

      if (gp_used[v]) {
        cc_lst$acceptance_count[[v]][w, ] <- .mcmc$acceptance_count[[v]]
        for (ii in seq(1, 3)) {
          cc_lst$hypers[[v]][[ii]][w, ] <- .mcmc$hypers[[v]][[ii]][sample_used, ]
        }
      }
    }
  }

  cc_lst$evidence <- cc_lst$normalising_constant

  cc_lst$cm <- list()
  for (v in view_inds) {
    if (is_semisupervised[v]) {

      # The estimate of the allocation probability matrix, the probability of the
      # most probable class and the predicted class
      .info <- .mdirClassInfo(cc_lst, v)
      if (!.info$identified) {
        .mdirUnidentifiedMessage(v)
      }
      .summary <- .mdirSemiSupervisedSummary(
        calcAllocProb(cc_lst, v, method = point_estimate_method),
        .info,
        cc_lst$allocations[[v]],
        ...
      )
      cc_lst$allocation_probability[[v]] <- .summary$allocation_probability
      cc_lst$prob[[v]] <- .summary$prob
      cc_lst$pred[[v]] <- .summary$pred
    } else {
      cc_lst$pred[[v]] <- suppressWarnings(salso::salso(cc_lst$allocations[[v]], ...))
    }
    if (construct_cm) {
      cc_lst$cm[[v]] <- createSimilarityMat(cc_lst$allocations[[v]])
    }
  }
  if (multiple_views) {
    cc_lst$fusion_probabilities <- calcFusionProbabilityAllViews(cc_lst, processed = TRUE)
  }
  cc_lst
}
