# Post-processing edge cases: a single retained draw, the class codes of
# semi-supervised views and the default point estimate.

relabel <- function(z) match(z, unique(z))

gp_and_gaussian <- function(N = 20, seed = 1) {
  set.seed(seed)
  X <- list(
    matrix(rnorm(N * 2, rep(c(0, 4), each = N / 2)), N, 2),
    matrix(rnorm(N * 4, rep(c(0, 2), each = N / 2)), N, 4)
  )
  for (v in 1:2) rownames(X[[v]]) <- seq_len(N)
  X
}

coded_classes <- function(codes = c(1, 3, 5), n_each = 20, seed = 1) {
  set.seed(seed)
  N <- n_each * length(codes)
  truth <- rep(codes, each = n_each)
  X <- matrix(rnorm(N * 2, mean = rep(c(-6, 0, 6)[seq_along(codes)], each = n_each)), N, 2)
  rownames(X) <- seq_len(N)
  fixed <- matrix(0, N, 1)
  fixed[as.vector(outer(seq_len(n_each / 2), (seq_along(codes) - 1) * n_each, "+")), 1] <- 1
  list(X = X, truth = truth, fixed = fixed, labels = matrix(truth, N, 1))
}

test_that("one retained draw gives that draw as the point estimate (G and GP views)", {
  set.seed(1)
  X1 <- list(matrix(rnorm(40), 20, 2))
  fit1 <- callMDI(X1, n_iter = 20, thin = 10, types = "G", K_max = 3, check_prior = FALSE)
  pr1 <- processMCMCChain(fit1, burn = 10)
  expect_equal(dim(pr1$allocations), c(1, 20, 1))
  expect_equal(as.vector(pr1$pred[[1]]), relabel(fit1$allocations[3, , 1]))

  X <- gp_and_gaussian()
  fit <- callMDI(X, n_iter = 20, thin = 10, types = c("G", "GP"), K_max = c(3, 3), check_prior = FALSE)
  pr <- processMCMCChain(fit, burn = 10, construct_psm = TRUE)
  for (v in 1:2) {
    expect_equal(unname(as.vector(pr$pred[[v]])), relabel(fit$allocations[3, , v]))
    expect_equal(dim(pr$psms[[v]]), c(20, 20))
  }
  for (h in c("amplitude", "length", "noise")) expect_equal(dim(pr$hypers[[2]][[h]]), c(1, 3))
  expect_length(pr$fusion_probabilities[[1]], 20)

  mm <- callMixtureModel(X[[2]], n_iter = 20, thin = 10, type = "GP", K_max = 3)
  pm <- processMixtureModelChain(mm, burn = 10)
  expect_equal(unname(as.vector(pm$pred[[1]])), relabel(mm$allocations[3, ]))
  expect_equal(dim(pm$N_k), c(3, 1, 1))
  expect_equal(pm$N_k[, 1, 1], mm$N_k[, 3])
})

test_that("one retained draw per chain works for several chains", {
  X <- gp_and_gaussian()
  set.seed(2)
  ch <- runMCMCChains(X, 2, n_iter = 20, thin = 10, types = c("G", "GP"), K_max = c(3, 3))
  processed <- processMCMCChains(ch, burn = 10)
  expect_length(processed, 2)
  pooled <- predictFromMultipleChains(ch, burn = 10, construct_psm = TRUE)
  for (v in 1:2) {
    expect_equal(dim(pooled$allocations[[v]]), c(2, 20))
    expect_equal(dim(pooled$weights[[v]]), c(2, 3))
    expect_equal(dim(pooled$N_k[[v]]), c(2, 3))
    expect_length(pooled$pred[[v]], 20)
  }
  for (h in c("amplitude", "length", "noise")) expect_equal(dim(pooled$hypers[[2]][[h]]), c(2, 3))

  one <- runMCMCChains(X, 1, n_iter = 20, thin = 10, types = c("G", "GP"), K_max = c(3, 3))
  pooled_one <- predictFromMultipleChains(one, burn = 10)
  for (v in 1:2) {
    expect_equal(unname(as.vector(pooled_one$pred[[v]])), relabel(one[[1]]$allocations[3, , v]))
  }
  cc <- compileConsensusClustering(ch, D = 10, W = 1)
  expect_equal(unname(as.vector(cc$pred[[1]])), relabel(ch[[1]]$allocations[2, , 1]))
})

test_that("semi-supervised predictions use the class codes of initial_labels", {
  d <- coded_classes(c(1, 3, 5))
  set.seed(3)
  fit <- callMDI(list(d$X), n_iter = 100, thin = 5, types = "G", K_max = 5,
                 initial_labels = d$labels, fixed = d$fixed, check_prior = FALSE)
  # Components beyond the observed classes get max(observed) + 1, ...
  expect_identical(fit$class_map, list(c(1L, 3L, 5L, 6L, 7L)))
  pr <- processMCMCChain(fit, burn = 50)
  expect_true(all(pr$pred[[1]] %in% fit$class_map[[1]]))
  expect_equal(unname(pr$pred[[1]][d$fixed[, 1] == 1]), d$truth[d$fixed[, 1] == 1])
  expect_gt(mean(pr$pred[[1]] == d$truth), 0.95)
  expect_identical(colnames(pr$allocation_probability[[1]]), c("1", "3", "5", "6", "7"))
  # Column k of the allocation probabilities is component k - 1 of the sampler
  expect_equal(unname(pr$allocation_probability[[1]]), calcAllocProb(fit, 1, burn = 50))

  # A fit saved before class_map was recorded keeps the sampler's numbering
  old <- fit
  old$class_map <- NULL
  pr_old <- processMCMCChain(old, burn = 50)
  expect_equal(unname(pr_old$pred[[1]]), match(d$truth, c(1, 3, 5)))
  expect_equal(unname(pr_old$allocation_probability[[1]]), unname(pr$allocation_probability[[1]]))

  # Several chains and consensus clustering
  set.seed(4)
  ch <- runMCMCChains(list(d$X), 2, n_iter = 60, thin = 5, types = "G", K_max = 5,
                      initial_labels = d$labels, fixed = d$fixed)
  pooled <- predictFromMultipleChains(ch, burn = 30)
  expect_gt(mean(pooled$pred[[1]] == d$truth), 0.95)
  expect_identical(colnames(pooled$allocation_probability[[1]]), c("1", "3", "5", "6", "7"))
  expect_identical(pooled$class_map, fit$class_map)
  cc <- compileConsensusClustering(ch)
  expect_gt(mean(cc$pred[[1]] == d$truth), 0.95)

  # Prediction of new items names the class probabilities by code
  new <- matrix(c(-6, -6, 6, 6), 2, 2, byrow = TRUE)
  np <- predictMDI(ch, list(d$X), new, burn = 30)
  expect_identical(colnames(np$class_probability[[1]]), c("1", "3", "5", "6", "7"))
  expect_equal(unname(apply(np$class_probability[[1]], 1, which.max)), c(1, 3))

  # A single view through callMixtureModel
  set.seed(5)
  mm <- callMixtureModel(d$X, n_iter = 60, thin = 5, type = "G", K_max = 5,
                         initial_labels = d$truth, fixed = d$fixed[, 1])
  expect_identical(mm$class_map, c(1L, 3L, 5L, 6L, 7L))
  pm <- processMixtureModelChain(mm, burn = 30)
  expect_gt(mean(pm$pred[[1]] == d$truth), 0.95)
})

test_that("contiguous class codes 1, ..., C are reported as before", {
  d <- coded_classes(c(1, 2, 3))
  set.seed(6)
  fit <- callMDI(list(d$X), n_iter = 60, thin = 5, types = "G", K_max = 5,
                 initial_labels = d$labels, fixed = d$fixed, check_prior = FALSE)
  expect_identical(fit$class_map, list(1:5))
  pr <- processMCMCChain(fit, burn = 30)
  old <- fit
  old$class_map <- NULL
  pr_old <- processMCMCChain(old, burn = 30)
  expect_identical(pr$pred, pr_old$pred)
  expect_identical(pr$prob, pr_old$prob)
  expect_identical(unname(pr$pred[[1]]), unname(apply(pr$allocation_probability[[1]], 1, which.max)))
})

test_that("the default allocation probabilities are probability vectors", {
  d <- coded_classes(c(1, 2, 3))
  set.seed(7)
  fit <- callMDI(list(d$X), n_iter = 60, thin = 5, types = "G", K_max = 5,
                 initial_labels = d$labels, fixed = d$fixed, check_prior = FALSE)
  pr <- processMCMCChain(fit, burn = 30)
  expect_equal(unname(rowSums(pr$allocation_probability[[1]])), rep(1, nrow(d$X)), tolerance = 1e-12)
  expect_equal(pr$allocation_probability[[1]],
               processMCMCChain(fit, burn = 30, point_estimate_method = "mean")$allocation_probability[[1]])
  expect_equal(dim(processMCMCChain(fit, burn = 30, point_estimate_method = "median")$allocation_probability[[1]]),
               c(nrow(d$X), 5))
})

test_that("calcAllocProb rejects an unknown method", {
  d <- coded_classes(c(1, 2))
  set.seed(8)
  fit <- callMDI(list(d$X), n_iter = 20, thin = 5, types = "G", K_max = 3,
                 initial_labels = d$labels, fixed = d$fixed, check_prior = FALSE)
  expect_error(calcAllocProb(fit, 1, method = "mode"), "must be one of")
  expect_error(calcAllocProb(fit, 1, method = NULL), "must be one of")
})

test_that("pointwiseLogLik warns that a processed chain ignores burn", {
  X <- gp_and_gaussian()
  set.seed(9)
  fit <- callMDI(X, n_iter = 30, thin = 5, types = c("G", "G"), K_max = c(3, 3), check_prior = FALSE,
                 save_pointwise = TRUE)
  pr <- processMCMCChain(fit, burn = 10)
  expect_warning(ll <- pointwiseLogLik(pr, burn = 10), "ignored")
  expect_equal(nrow(ll), 4)
  expect_silent(pointwiseLogLik(pr))
})

test_that("extra components avoid the codes observed in every view", {
  # one coding across views: view 1 observes codes 1 and 3, view 2 observes 1, 3 and 4
  labels <- cbind(rep(c(1, 3, 2), each = 10), rep(c(1, 3, 4), each = 10))
  fixed <- cbind(rep(c(1, 1, 0), each = 10), rep(c(1, 1, 1), each = 10))
  cm <- mdir:::.mdirClassMap(labels, fixed, c(5, 5))
  expect_identical(cm[[1]], c(1L, 3L, 5L, 6L, 7L))
  expect_identical(cm[[2]], c(1L, 3L, 4L, 5L, 6L))
  expect_false(any(cm[[1]][-(1:2)] %in% labels[fixed == 1]))

  # the same codes 1, ..., C in every view give 1, ..., K
  labels <- cbind(rep(1:3, each = 10), rep(1:3, each = 10))
  fixed <- matrix(1, 30, 2)
  cm <- mdir:::.mdirClassMap(labels, fixed, c(5, 4))
  expect_identical(cm, list(1:5, 1:4))
})

test_that("chains with different class codes are not pooled", {
  d <- coded_classes()
  fit_a <- callMDI(list(d$X), n_iter = 20, thin = 10, types = "G", K_max = 6,
                   initial_labels = d$labels, fixed = d$fixed, check_prior = FALSE)
  fit_b <- fit_a
  fit_b$class_map[[1]] <- 1:6
  expect_error(predictFromMultipleChains(list(fit_a, fit_b), burn = 0), "different class codes")
  expect_error(compileConsensusClustering(list(fit_a, fit_b)), "different class codes")
})

test_that("a mixture model with one component can be processed", {
  set.seed(1)
  X <- matrix(rnorm(40), 20, 2)
  rownames(X) <- seq_len(20)
  mm <- callMixtureModel(X, n_iter = 40, thin = 10, type = "G", K_max = 1)
  expect_equal(dim(mm$weights), c(5, 1))
  expect_equal(dim(mm$N_k), c(1, 5))
  pr <- processMixtureModelChain(mm, burn = 10)
  expect_true(all(pr$pred[[1]] == 1))
})
