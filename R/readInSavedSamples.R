#' @title Read in Saved Samples
#' @description Reads in the saved output of `callMDIWritingToFile` and compiles
#' it into a more easily usable format.
#' @param run_details Output from `callMDIWritingToFile` - a list describing the
#' model run, saved sample location, etc.
#' @return A named list containing the sampled partitions, component weights,
#' phi and mass parameters and some details on the model call.
#'
#' For a semi-supervised view, ``allocation_probabilities`` holds, for each item
#' and saved draw, the probability of each of the \eqn{C} observed classes and
#' the summed probability of the other components (``"new"``): items x
#' \eqn{(C + 1)} x draws, the input \code{\link{processMCMCChain}} needs. These
#' are read from the files ``MDIAllocProbSample<s>.bin``, which
#' \code{\link{callMDIWritingToFile}} writes (Rao-Blackwellised probabilities).
#' For runs written by earlier versions they are the empirical
#' frequencies of the saved allocations (0 or 1 per draw), collapsed in the same
#' way, and a message says so: their mean is a Monte Carlo estimate of the
#' allocation probabilities with a higher variance than the Rao-Blackwellised
#' one. ``N_k`` is computed from the allocations, and a message is given if a
#' view fills all its components (see ``K_max`` in \code{\link{callMDI}}).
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
#' # This R is much too low for real applications
#' R <- 100
#' thin <- 5
#' burn <- 10
#'
#' K_max <- 10
#' K <- rep(K_max, V)
#' types <- rep("G", V)
#'
#' model_call <- callMDIWritingToFile(data_modelled, R, thin, types, K_max = K)
#' mcmc_out <- readInSavedSamples(model_call)
#' @export
readInSavedSamples <- function(run_details) {
  N <- run_details$N
  V <- run_details$V
  K <- run_details$K
  n_samples <- run_details$n_samples
  n_param <- run_details$n_param
  dir_path <- run_details$Save_dir
  .output <- readMCMCsamples(n_samples, n_param, dir_path)

  mcmc_output <- run_details
  mcmc_output$allocations <- array(dim = c(n_samples, N, V))
  mcmc_output$weights <- array(0, dim = c(n_samples, max(K), V))

  # Layout of a saved sample: labels (view by view), weights (view by view),
  # masses, phis, complete likelihood, observed likelihood.
  weight_start <- N * V
  for (v in seq_len(V)) {
    mcmc_output$allocations[, , v] <- .output[, N * (v - 1) + seq_len(N), drop = FALSE]
    mcmc_output$weights[, seq_len(K[v]), v] <- .output[, weight_start + seq_len(K[v]), drop = FALSE]
    weight_start <- weight_start + K[v]
  }

  n_phi <- choose(V, 2)
  mcmc_output$mass <- .output[, weight_start + seq_len(V), drop = FALSE]
  mcmc_output$phis <- .output[, weight_start + V + seq_len(n_phi), drop = FALSE]
  mcmc_output$complete_likelihood <- .output[, weight_start + V + n_phi + 1]
  mcmc_output$observed_likelihood <- .output[, weight_start + V + n_phi + 2]

  # Occupancy counts, components x views x draws as from callMDI()
  mcmc_output$N_k <- .mdirCountsFromAllocations(mcmc_output$allocations, K)
  for (m in .mdirCheckSaturation(mcmc_output$N_k, K, mcmc_output$n_observed_classes)) message(m)

  # The class probabilities of the semi-supervised views
  semisupervised <- mcmc_output$Semisupervised
  if (is.null(semisupervised)) {
    semisupervised <- rep(FALSE, V)
  }
  semi <- which(semisupervised)
  mcmc_output$allocation_probabilities <- vector("list", V)
  mcmc_output$allocation_probabilities_collapsed <- rep(FALSE, V)
  if (length(semi) > 0) {
    infos <- lapply(semi, function(v) .mdirClassInfo(mcmc_output, v))
    widths <- vapply(infos, function(info) {
      if (info$identified) length(.mdirClassColumns(info)) else info$K
    }, numeric(1))
    saved <- .mdirReadSavedClassProbs(dir_path, n_samples, N, widths)
    if (is.null(saved) && !isTRUE(getOption("mdir.quiet"))) {
      message(
        "No allocation probabilities were saved with these samples, so the class probabilities of the ",
        "semi-supervised views are the frequencies of the saved allocations. This is a Monte Carlo ",
        "estimate with a higher variance than the Rao-Blackwellised one that callMDI() records."
      )
    }
    for (j in seq_along(semi)) {
      v <- semi[j]
      info <- infos[[j]]
      if (!is.null(saved)) {
        mcmc_output$allocation_probabilities[[v]] <- saved[[j]]
      } else {
        # The allocations as 0/1 probabilities, items x K x draws, then collapsed
        alloc <- .mdirViewSlice(mcmc_output$allocations, v)
        one_hot <- array(0, c(N, info$K, n_samples))
        one_hot[cbind(
          rep(seq_len(N), n_samples),
          as.vector(t(alloc)) + 1,
          rep(seq_len(n_samples), each = N)
        )] <- 1
        mcmc_output$allocation_probabilities[[v]] <- .mdirCollapseExtras(one_hot, info)
      }
      mcmc_output$allocation_probabilities_collapsed[v] <- info$identified
    }
  }

  mcmc_output
}

# Internal: the per-draw class probabilities of the semi-supervised views as
# written by the sampler, or NULL if there are none. Saved sample s (0-based)
# has the file `MDIAllocProbSample<s>.bin`, a column vector of doubles in
# Armadillo's binary format (the header line "ARMA_MAT_BIN_FN008", a line
# "<rows> <cols>", then the values). It holds, for each semi-supervised view in
# order, the items x widths[j] matrix in column-major order: the probabilities
# of the C observed classes, then that of the other components summed (C + 1
# columns; C when K = C).
.mdirReadSavedClassProbs <- function(dir_path, n_samples, N, widths) {
  files <- file.path(dir_path, paste0("MDIAllocProbSample", seq_len(n_samples) - 1, ".bin"))
  if (!all(file.exists(files))) {
    return(NULL)
  }
  out <- lapply(widths, function(w) array(0, c(N, w, n_samples)))
  offsets <- c(0, cumsum(N * widths))
  for (s in seq_len(n_samples)) {
    x <- .mdirReadArmaVector(files[s])
    if (length(x) != sum(N * widths)) {
      stop("'", files[s], "' holds ", length(x), " values; expected ", sum(N * widths), ".", call. = FALSE)
    }
    for (j in seq_along(widths)) {
      out[[j]][, , s] <- x[offsets[j] + seq_len(N * widths[j])]
    }
  }
  out
}

# Internal: the values, in column-major order, of a matrix of doubles saved in
# Armadillo's binary format.
.mdirReadArmaVector <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  header <- readLines(con, n = 2, warn = FALSE)
  if (length(header) < 2 || header[1] != "ARMA_MAT_BIN_FN008") {
    stop("'", path, "' is not a matrix of doubles in Armadillo's binary format.", call. = FALSE)
  }
  dims <- as.numeric(strsplit(trimws(header[2]), " +")[[1]])
  readBin(con, "double", n = prod(dims), size = 8)
}
