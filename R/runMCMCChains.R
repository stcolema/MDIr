#' @title Run MCMC Chains
#' @description Run multiple chains of Multiple Dataset Integration (MDI) using
#' the same inputs in each model run.
#' @param X Data to cluster. List of $L$ matrices with the $N$ items to cluster
#' held in rows.
#' @param n_chains Integer. Number of MCMC chains to run.
#' @param n_iter The number of iterations in the sampler.
#' @param thin The factor by which the samples generated are thinned, e.g. if
#' ``thin=50`` only every 50th sample is kept.
#' @param types Character vector indicating density type to use. 'MVN'
#' (multivariate normal), 'TAGM' (t-adjust Gaussian mixture) or 'C' (categorical).
#' @param K_max The number of components in each view: a positive integer for
#' each view, or a single one used for every view. The default is
#' \eqn{\min(\lfloor N / 2 \rfloor, 50)} per view. See \code{\link{callMDI}}.
#' @param control A \code{\link{mdirControl}} object: the proposal windows of the
#' Gaussian process hyperparameters and whether and for how long they are adapted
#' during burn in.
#' @param R Deprecated; use \code{n_iter}.
#' @param K Deprecated; use \code{K_max}.
#' @param initial_labels Initial clustering. $N x L$ matrix.
#' In a semi-supervised view the values of the fixed items are class codes;
#' see ``initial_labels`` in \code{\link{callMDI}} for how they are numbered and
#' reported (``class_map``).
#' @param fixed Which items are fixed in their initial label. $N x L$ matrix.
#' @param alpha The concentration parameter for the stick-breaking prior and the
#' weights in the model.
#' @param initial_labels_as_intended Logical indicating if the passed initial
#' labels are as intended or should ``generateInitialLabels`` be called.
#' @param proposal_windows Deprecated; use \code{control = mdirControl(proposal_windows = ...)}.
#' @param save_parameters,save_imputed,prior,density_prior,time_points See ``callMDI``.
#' @param save_pointwise,phi_update See ``callMDI``.
#' @param betas,swap_scheme,swap_every Parallel tempering within each chain; see
#' \code{\link{callMDI}}.
#' @param split_merge,joint_allocation Split-merge style moves and joint allocation within each
#' chain; see \code{\link{callMDI}}.
#' @param n_cores Number of cores on which to run the chains. The default, one,
#' runs them in turn exactly as before; \code{options(mdir.cores = )} changes the
#' default. With more than one, each chain has its own L'Ecuyer-CMRG random
#' number stream (Unix-alikes fork the workers, Windows starts a socket cluster
#' that loads \pkg{mdir}), so the result depends on the seed but not on the
#' number of cores; it is not the same as the serial result for the same seed.
#' The number is capped at the number of chains and of cores available, and at
#' two while a package is being checked (\code{_R_CHECK_LIMIT_CORES_} is set), as
#' CRAN requires. Progress messages are given when the chains have finished.
#' @param verbose Logical. Report the start and end of each chain (with run
#' time) as a message. \code{FALSE} by default here; \code{\link{fitMDI}}, which
#' also assesses convergence, defaults to \code{TRUE}.
#' @return An object of class \code{mdir_fit_list}: a list with one
#' \code{\link{callMDI}} result per chain, each with the chain number in
#' \code{Chain}. It prints as a short report; \code{summary()} gives per-chain
#' detail.
#' @examples
#' \donttest{
#' N <- 100
#' X <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
#' Y <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
#'
#' truth <- c(rep(1, N / 2), rep(2, N / 2))
#' data_modelled <- list(X, Y)
#'
#' V <- length(data_modelled)
#'
#' # MCMC parameters
#' n_iter <- 5000
#' thin <- 50
#' burn <- 1000
#'
#' K_max <- rep(10, V)
#' types <- rep("G", V)
#'
#' n_chains <- 3
#' mcmc_out <- runMCMCChains(data_modelled, n_chains, n_iter, thin, types, K_max = K_max)
#' }
#' @export
runMCMCChains <- function(X,
                          n_chains,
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
                          verbose = FALSE,
                          save_pointwise = FALSE,
                          phi_update = c("slice", "gibbs"),
                          n_cores = NULL,
                          betas = 1,
                          swap_scheme = c("deo", "seo"),
                          swap_every = 1L,
                          split_merge = 0L,
                          joint_allocation = 0L,
                          control = mdirControl(),
                          R = NULL,
                          K = NULL) {
  n_iter <- .mdirRenamedArg(if (missing(n_iter)) NULL else n_iter, R, "n_iter", "R", "runMCMCChains", required = TRUE)
  K_max <- .mdirRenamedArg(if (missing(K_max)) NULL else K_max, K, "K_max", "K", "runMCMCChains")
  K <- K_max
  control <- .mdirResolveControl(
    missing(control), control,
    if (!missing(proposal_windows)) list(proposal_windows = proposal_windows) else list(),
    "runMCMCChains"
  )
  proposal_windows <- control$proposal_windows
  auto_tune <- control$auto_tune
  n_burn <- .mdirResolveAutoTune(auto_tune, control$n_burn, n_iter)
  phi_update <- match.arg(phi_update)
  swap_scheme <- match.arg(swap_scheme)
  if (!is.numeric(n_chains) || length(n_chains) != 1 || is.na(n_chains) || n_chains < 1) {
    stop("`n_chains` must be a single positive integer.", call. = FALSE)
  }
  n_cores <- .mdirResolveCores(n_cores, n_chains)

  # report prior warnings once rather than for every chain
  K_used <- .mdirResolveKMax(K, nrow(X[[1]]), length(X))
  for (m in .checkSparsity(X, types, K_used, prior)) message(m)

  fit_one <- function() {
    callMDI(X,
      n_iter,
      thin,
      types,
      K_max = K_used,
      initial_labels = initial_labels,
      fixed = fixed,
      alpha = alpha,
      initial_labels_as_intended = initial_labels_as_intended,
      save_parameters = save_parameters,
      save_imputed = save_imputed,
      prior = prior,
      density_prior = density_prior,
      time_points = time_points,
      check_prior = FALSE,
      save_pointwise = save_pointwise,
      phi_update = phi_update,
      betas = betas,
      swap_scheme = swap_scheme,
      swap_every = swap_every,
      split_merge = split_merge,
      joint_allocation = joint_allocation,
      control = control
    )
  }

  if (n_cores > 1) {
    if (verbose) {
      message(sprintf("Running %d chains of %d iterations on %d cores...", n_chains, n_iter, n_cores))
    }
    mcmc_lst <- .mdirRunChainsParallel(n_chains, n_cores, fit_one)
    for (ii in seq_len(n_chains)) {
      mcmc_lst[[ii]]$Chain <- ii
      if (verbose) {
        message(sprintf(
          "Chain %d/%d: finished in %s.", ii, n_chains, .mdirFormatTime(mcmc_lst[[ii]]$Time)
        ))
      }
    }
  } else {
    mcmc_lst <- vector("list", n_chains)
    for (ii in seq_len(n_chains)) {
      if (verbose) {
        message(sprintf("Chain %d/%d: running %d iterations...", ii, n_chains, n_iter))
      }
      mcmc_lst[[ii]] <- fit_one()

      # Record chain number
      mcmc_lst[[ii]]$Chain <- ii

      if (verbose) {
        message(sprintf(
          "Chain %d/%d: finished in %s.", ii, n_chains, .mdirFormatTime(mcmc_lst[[ii]]$Time)
        ))
      }
    }
  }

  # After the run: does a view fill every component? (once per chain)
  for (ii in seq_len(n_chains)) {
    chain_label <- if (n_chains > 1) sprintf("Chain %d, view", ii) else "View"
    for (m in .mdirCheckSaturation(mcmc_lst[[ii]]$N_k, K_used, mcmc_lst[[ii]]$n_observed_classes, chain_label)) {
      message(m)
    }
  }

  # A classed list (a plain list of chains underneath), see R/mdirFitMethods.R
  class(mcmc_lst) <- c("mdir_fit_list", "list")
  mcmc_lst
}
