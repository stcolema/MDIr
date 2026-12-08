#' @title Process MCMC chains
#' @description Applies a burn in to and finds a point estimate for each of the
#' chains outputted from ``runMCMCChains``.
#' @param mcmc_lst Output from ``runMCMCChains``
#' @param burn The number of MCMC samples to drop as part of a burn in.
#' @param point_estimate_method Summary statistic of the sampled allocation
#' probabilities used to define the point estimate in semi-supervised views.
#' Must be ``'mean'`` (the default) or ``'median'``. Element-wise medians of a
#' probability vector need not sum to one.
#' @param construct_psm Logical indicating if PSMs be constructed in the
#' unsupervised views. Defaults to FALSE. If TRUE the PSM is constructed and
#' this is used to infer the point estimate rather than the sampled partitions.
#' @returns A list of chains with the same class as the output of
#' ``runMCMCChains`` (any convergence diagnostics attached to it are kept), each
#' similar to the output of ``callMDI`` with some additional entries:
#'
#'  * ``allocation_probability``: for each semi-supervised view with \eqn{C}
#'  observed classes, an \eqn{N \times (C + 1)} matrix: the point estimate of
#'  the probability of each observed class, then of the summed probability of
#'  the other components (``"new"``). See \code{\link{processMCMCChain}}.
#'
#'  * ``prob``: $N$ vector. The largest entry of each row of
#'  ``allocation_probability``.
#'
#'  * ``pred``: $N$ vector. The predicted class for each sample; in
#'  semi-supervised views the code of the most probable observed class, or a
#'  code above every observed code for items of unobserved classes (see
#'  \code{\link{processMCMCChain}}). Each chain is summarised on its own; use
#'  \code{\link{predictFromMultipleChains}} to pool them.
#'
#' @export
processMCMCChains <- function(mcmc_lst, burn,
                              point_estimate_method = "mean",
                              construct_psm = FALSE) {
  new_output <- lapply(
    mcmc_lst,
    processMCMCChain,
    burn,
    point_estimate_method,
    construct_psm
  )

  # lapply() drops the class and attributes (e.g. the convergence diagnostics
  # attached by fitMDI()), so restore them
  class(new_output) <- class(mcmc_lst)
  attr(new_output, "convergence") <- attr(mcmc_lst, "convergence")

  # Return the MCMC object with burn in applied and point estimates found
  new_output
}
