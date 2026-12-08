#' @title Call mixture model
#' @description Runs a MCMC chain of a Bayesian mixture model. Essentially a
#' wrapper to allow more intuitive inputs for the single dataset case of MDI.
#' @param X Data to cluster. Matrix with the N items to cluster held
#' in rows.
#' @param n_iter The number of iterations in the sampler.
#' @param thin The factor by which the samples generated are thinned, e.g. if
#' ``thin=50`` only every 50th sample is kept.
#' @param type Character vector indicating density type to use. 'G' (Gaussian
#' with diagonal covariance matrix) 'MVN' (multivariate normal), 'TAGM'
#' (t-adjust Gaussian mixture), 'GP' (MVN with Gaussian process prior on the
#' mean), 'TAGPM' (TAGM with GP prior on the mean), 'C' (categorical).
#' @param K_max Integer indicating the number of components to include (the upper
#' bound on the number of clusters).
#' @param control A \code{\link{mdirControl}} object: the proposal windows of the
#' Gaussian process hyperparameters and whether and for how long they are adapted
#' during burn in.
#' @param R Deprecated; use \code{n_iter}.
#' @param K Deprecated; use \code{K_max}.
#' @param initial_labels Initial clustering. $N$-vector.
#' If any item is fixed, the values of the fixed items are class codes;
#' see ``initial_labels`` in \code{\link{callMDI}} for how they are numbered and
#' reported (``class_map``).
#' @param fixed Which items are fixed in their initial label. $N$-vector.
#' @param alpha The concentration parameter for the stick-breaking prior and the
#' weights in the model.
#' @param initial_labels_as_intended Logical indicating if the passed initial
#' labels are as intended or should ``generateInitialLabels`` be called.
#' @param proposal_windows Deprecated; use \code{control = mdirControl(proposal_windows = ...)}.
#' @param save_parameters,save_imputed,prior,density_prior See ``callMDI``.
#' @param time_points For a Gaussian process (\code{type = "GP"} or \code{"TAGPM"}), a numeric vector
#' with the position of each column; see \code{\link{callMDI}}.
#' @return A named list containing the sampled partitions, component weights,
#' and mass parameters, model fit measures and some details on the model call.
#' @examples
#' N <- 100
#' X <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
#'
#' # This n_iter is much too low for real applications
#' n_iter <- 100
#' thin <- 5
#'
#' alpha <- 1
#' K_max <- 10
#' type <- "MVN"
#'
#' mcmc_out <- callMixtureModel(X, n_iter, thin, type, K_max = K_max)
#'
#' @export
callMixtureModel <- function(X,
                             n_iter,
                             thin,
                             type,
                             K_max = 75,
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
                             control = mdirControl(),
                             R = NULL,
                             K = NULL) {
  n_iter <- .mdirRenamedArg(if (missing(n_iter)) NULL else n_iter, R, "n_iter", "R", "callMixtureModel", required = TRUE)
  K_max <- .mdirRenamedArg(if (missing(K_max)) NULL else K_max, K, "K_max", "K", "callMixtureModel")
  if (is.null(K_max)) K_max <- 75
  K_max <- .mdirResolveKMax(K_max, 1, 1)
  K <- K_max
  control <- .mdirResolveControl(
    missing(control), control,
    if (!missing(proposal_windows)) list(proposal_windows = proposal_windows) else list(),
    "callMixtureModel"
  )
  proposal_windows <- control$proposal_windows
  auto_tune <- control$auto_tune
  n_burn <- .mdirResolveAutoTune(auto_tune, control$n_burn, n_iter)

  # Check that n_iter >= thin
  checkNumberOfSamples(n_iter, thin)

  # Check inputs and translate to C++ inputs
  inputDataValid <- is.matrix(X)
  if (!inputDataValid) {
    stop("Data must be a matrix.")
  }
  checkDataCorrectInput(list(X), type)

  # The number of items modelled
  N <- nrow(X)

  # The number of measurements
  P <- ncol(X)

  # Convert to a list for passing to C++
  X <- list(X)

  # Translate user input into appropriate types for C++ function
  density_type <- translateTypes(type)
  outlier_type <- setupOutlierComponents(type)
  gp_used <- type %in% c("GP", "TAGPM")
  
  if (is.null(alpha)) {
    alpha <- 1
  }

  if (is.null(initial_labels)) {
    initial_labels <- rep(1, N)
  }

  if (is.null(fixed)) {
    fixed <- rep(0, N)
  }

  # Generate initial labels. Uses the stick-breaking prior if unsupervised,
  # proportions of observed classes is semi-supervised.
  initial_labels <- matrix(initial_labels, ncol = 1)
  fixed <- matrix(fixed, ncol = 1)
  # The user's class codes, before they are recoded for the sampler
  user_labels <- initial_labels
  initial_labels <- generateInitialLabels(initial_labels,
    fixed,
    K,
    alpha,
    labels_as_intended = initial_labels_as_intended
  )
  class_map <- .mdirClassMap(user_labels, fixed, K)[[1]]
  n_observed_classes <- .mdirNObservedClasses(user_labels, fixed)
  # for(v in seq(V))
  checkLabels(initial_labels, K)

  proposal_windows <- processProposalWindows(proposal_windows, type)
  time_points <- .mdirTimePoints(time_points, X, type)
  
  t_0 <- Sys.time()

  # Pull samples from the MDI model
  mcmc_output <- runMDI(
    n_iter,
    thin,
    X,
    K,
    density_type,
    outlier_type,
    initial_labels,
    fixed,
    proposal_windows,
    save_parameters,
    save_imputed,
    as.numeric(prior),
    as.numeric(density_prior),
    time_points,
    save_allocation_probabilities = as.integer(any(fixed == 1)),
    save_pointwise = FALSE,
    phi_slice = TRUE,
    betas = numeric(0),
    swap_scheme = 0L,
    swap_every = 1L,
    split_merge = 0L,
    joint_allocation = 0L,
    auto_tune = auto_tune,
    n_burn = n_burn
  )

  mcmc_output$final_proposal_windows <- lapply(mcmc_output$final_proposal_windows, as.numeric)

  t_1 <- Sys.time()
  time_taken <- t_1 - t_0

  # Put the outputs into a more intuitive object for a single dataset and remove
  # the phis
  mcmc_output$allocations <- mcmc_output$allocations[, , 1]
  mcmc_output$phis <- NULL
  # matrix() keeps a single component (K = 1) as a one-column matrix
  mcmc_output$weights <- matrix(mcmc_output$weights[, , 1], nrow = dim(mcmc_output$weights)[1])
  mcmc_output$outliers <- mcmc_output$outliers[, , 1]
  mcmc_output$allocation_probabilities <- mcmc_output$allocation_probabilities[[1]]
  if (!any(fixed == 1)) {
    mcmc_output["allocation_probabilities"] <- list(NULL)
  }
  mcmc_output$pointwise_likelihood <- NULL
  mcmc_output$joint_likelihood <- as.numeric(mcmc_output$joint_likelihood)
  mcmc_output$N_k <- matrix(mcmc_output$N_k[, 1, ], nrow = dim(mcmc_output$N_k)[1])
  mcmc_output$complete_likelihood <- as.numeric(mcmc_output$complete_likelihood)
  mcmc_output$observed_likelihood <- as.numeric(mcmc_output$observed_likelihood)
  mcmc_output$normalising_constant <- NULL
  mcmc_output$evidence <- NULL
  mcmc_output$parameters <- mcmc_output$parameters[[1]]
  mcmc_output$pooled_hyperparameters <- mcmc_output$pooled_hyperparameters[[1]]
  mcmc_output$imputed <- mcmc_output$imputed[[1]]
  mcmc_output$missing_cells <- mcmc_output$missing_cells[[1]]
  mcmc_output$outlier_weights <- mcmc_output$outlier_weights[, 1]
  mcmc_output$mass <- mcmc_output$mass[, 1]


  # Record details of model run to output
  # MCMC details
  mcmc_output$thin <- thin
  mcmc_output$n_iter <- n_iter
  mcmc_output$R <- n_iter
  mcmc_output$burn <- 0

  # Density choice
  mcmc_output$type <- type
  mcmc_output$time_points <- time_points[[1]]

  # Dimensions of data
  mcmc_output$P <- P
  mcmc_output$N <- N

  # Number of components modelled
  mcmc_output$K <- K

  # Record hyperparameter choice
  mcmc_output$alpha <- alpha

  # Indicate if the model was semi-supervised or unsupervised
  mcmc_output$Semisupervised <- is_semisupervised <- any(fixed == 1)

  mcmc_output$Overfitted <- TRUE
  mcmc_output$class_map <- class_map
  mcmc_output$n_observed_classes <- n_observed_classes
  if (is_semisupervised) {
    known_labels <- which(fixed == 1)
    K_fix <- length(unique(initial_labels[known_labels]))
    is_overfitted <- (K > K_fix)
    mcmc_output$Overfitted <- is_overfitted
  }

  if (gp_used) {
    hypers <- vector("list", 3)
    names(hypers) <- c("amplitude", "length", "noise")
    hypers$amplitude <- mcmc_output$hypers[[1]][, seq(1, K), drop = FALSE]
    hypers$length <- mcmc_output$hypers[[1]][, seq(K + 1, 2 * K), drop = FALSE]
    hypers$noise <- mcmc_output$hypers[[1]][, seq(2 * K + 1, 3 * K), drop = FALSE]
    mcmc_output$hypers <- hypers
  } else {
    mcmc_output$hypers <- NA
  }
  
  # Record how long the algorithm took
  mcmc_output$Time <- time_taken

  # After the run: are all K components occupied?
  N_k <- array(mcmc_output$N_k, c(nrow(mcmc_output$N_k), 1, ncol(mcmc_output$N_k)))
  for (m in .mdirCheckSaturation(N_k, K, n_observed_classes, label = "View")) message(m)

  mcmc_output
}
