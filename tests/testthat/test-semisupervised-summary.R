# Semi-supervised summaries use identified quantities only: the observed classes
# and the summed probability of the extra (exchangeable) components. Also the
# K_max argument, fits written to file and NA placeholders for unobserved items.

# A hand-built single-view fit. Items 1-10 are in observed class 1 (component
# 1), items 11-20 in observed class 3 (component 2), items 21-30 in an
# unobserved cluster X and items 31-40 in an unobserved cluster Y. The extra
# components 3, 4 and 5 hold X and Y; `perm` gives, for each draw, the extra
# components X and Y occupy (a permutation of 3:5, first two entries used).
ss_hand_fit <- function(perm, thin = 1) {
  S <- length(perm)
  N <- 40; K <- 5
  cluster <- rep(1:4, each = 10)
  probs <- array(0, c(N, K, S))
  allocations <- matrix(0L, S, N)
  for (s in seq_len(S)) {
    comp <- c(1, 2, perm[[s]][1], perm[[s]][2])
    spare <- perm[[s]][3]
    for (i in seq_len(N)) {
      p <- rep(0, K)
      p[comp[cluster[i]]] <- 0.8
      p[spare] <- 0.05
      p[1] <- p[1] + 0.1
      p[2] <- p[2] + 0.05
      probs[i, , s] <- p / sum(p)
      allocations[s, i] <- comp[cluster[i]] - 1L
    }
  }
  N_k <- array(0, c(K, 1, S))
  for (s in seq_len(S)) N_k[, 1, s] <- tabulate(allocations[s, ] + 1, K)
  list(
    N = N, P = list(2), K = K, V = 1, types = "G", R = (S - 1) * thin, n_iter = (S - 1) * thin,
    thin = thin, burn = 0, alpha = 1, Semisupervised = TRUE, Overfitted = TRUE,
    class_map = list(c(1L, 3L, 4L, 5L, 6L)), n_observed_classes = 2L,
    mass = matrix(1, S, 1), phis = matrix(0, S, 0), weights = array(0.2, c(S, K, 1)),
    complete_likelihood = rep(0, S), normalising_constant = rep(0, S),
    allocations = array(allocations, c(S, N, 1)), outliers = array(0L, c(S, N, 1)),
    N_k = N_k, allocation_probabilities = list(probs), sample_ids = as.character(seq_len(N)),
    hypers = list(NA), Time = 0
  )
}

# The summary the package gave before: average all K columns and take the
# argmax, coded by class_map
old_summary <- function(fit) {
  ap <- rowSums(fit$allocation_probabilities[[1]][, , -1, drop = FALSE], dims = 2) /
    (dim(fit$allocation_probabilities[[1]])[3] - 1)
  fit$class_map[[1]][apply(ap, 1, which.max)]
}

fixed_perm <- function(S) rep(list(3:5), S)
random_perm <- function(S) lapply(seq_len(S), function(s) 2 + sample(3))

test_that("permuting the extra components leaves allocation_probability, prob and pred unchanged", {
  set.seed(1)
  S <- 21
  fit <- ss_hand_fit(fixed_perm(S))
  perm <- random_perm(S)
  # make sure the extras really are permuted between draws
  perm[[2]] <- c(3, 4, 5); perm[[3]] <- c(4, 3, 5); perm[[4]] <- c(5, 4, 3)
  switched <- ss_hand_fit(perm)

  a <- processMCMCChain(fit, burn = 0)
  b <- processMCMCChain(switched, burn = 0)
  expect_identical(colnames(a$allocation_probability[[1]]), c("1", "3", "new"))
  expect_equal(dim(a$allocation_probability[[1]]), c(40, 3))
  expect_equal(a$allocation_probability[[1]], b$allocation_probability[[1]], tolerance = 1e-14)
  expect_equal(a$prob[[1]], b$prob[[1]], tolerance = 1e-14)
  expect_identical(a$pred[[1]], b$pred[[1]])

  # the summed "new" column: 0.8 + 0.05 of the item's own and spare extra
  expect_equal(unname(a$allocation_probability[[1]][21, ]), c(0.1, 0.05, 0.85))
  expect_equal(unname(a$prob[[1]][c(1, 11, 21, 31)]), c(0.9, 0.85, 0.85, 0.85))

  # observed classes keep their codes; X and Y get m + 1 = 4 and m + 2 = 5
  expect_equal(unname(a$pred[[1]]), rep(c(1L, 3L, 4L, 5L), each = 10))

  # the old summary depends on how the extras happen to be labelled
  expect_false(identical(old_summary(fit), old_summary(switched)))
  expect_equal(old_summary(fit), rep(c(1L, 3L, 4L, 5L), each = 10))

  # the raw draws keep all K columns
  expect_equal(dim(a$allocation_probabilities[[1]]), c(40, 5, S - 1))
})

test_that("unobserved clusters are coded in order of first appearance", {
  set.seed(2)
  S <- 11
  # Y is held by a lower-numbered extra than X: the codes still follow item order
  fit <- ss_hand_fit(rep(list(c(5, 3, 4)), S))
  pr <- processMCMCChain(fit, burn = 0)
  expect_equal(unname(pr$pred[[1]][21:40]), rep(c(4L, 5L), each = 10))
  # the old summary coded them by component: X got 6 and Y 4
  expect_equal(unique(old_summary(fit)[21:40]), c(6L, 4L))
})

test_that("a single retained draw is summarised", {
  set.seed(3)
  fit <- ss_hand_fit(list(3:5, c(4, 5, 3)))
  pr <- processMCMCChain(fit, burn = 0)
  expect_equal(dim(pr$allocation_probabilities[[1]]), c(40, 5, 1))
  expect_equal(unname(pr$pred[[1]]), rep(c(1L, 3L, 4L, 5L), each = 10))
  expect_equal(unname(pr$allocation_probability[[1]][31, ]), c(0.1, 0.05, 0.85))
})

test_that("chains with permuted extras are pooled on identified quantities", {
  set.seed(4)
  S <- 11
  chain_a <- ss_hand_fit(fixed_perm(S))
  # In chain B the two unobserved clusters swap components in every draw
  chain_b <- ss_hand_fit(rep(list(c(4, 3, 5)), S))
  pooled <- predictFromMultipleChains(list(chain_a, chain_b), burn = 0)
  expect_identical(colnames(pooled$allocation_probability[[1]]), c("1", "3", "new"))
  expect_equal(unname(pooled$pred[[1]]), rep(c(1L, 3L, 4L, 5L), each = 10))
  expect_equal(unname(pooled$allocation_probability[[1]][25, ]), c(0.1, 0.05, 0.85))
  expect_identical(pooled$n_observed_classes, 2L)

  # The old pooling averaged component columns across chains, merging X and Y
  old_pool <- (rowSums(chain_a$allocation_probabilities[[1]][, , -1], dims = 2) +
    rowSums(chain_b$allocation_probabilities[[1]][, , -1], dims = 2)) / (2 * (S - 1))
  old_pred <- chain_a$class_map[[1]][apply(old_pool, 1, which.max)]
  expect_equal(length(unique(old_pred[21:40])), 1)

  # Randomly permuted draws in both chains give the same result
  b2 <- predictFromMultipleChains(list(ss_hand_fit(random_perm(S)), ss_hand_fit(random_perm(S))), burn = 0)
  expect_equal(b2$allocation_probability[[1]], pooled$allocation_probability[[1]], tolerance = 1e-14)
  expect_identical(b2$pred[[1]], pooled$pred[[1]])

  # One retained draw per chain
  one <- predictFromMultipleChains(list(ss_hand_fit(fixed_perm(2)), ss_hand_fit(list(3:5, c(5, 3, 4)))), burn = 0)
  expect_equal(unname(one$pred[[1]]), rep(c(1L, 3L, 4L, 5L), each = 10))

  # Consensus clustering over chains whose extras disagree
  cc <- compileConsensusClustering(list(chain_a, chain_b, ss_hand_fit(rep(list(c(5, 4, 3)), S))))
  expect_identical(colnames(cc$allocation_probability[[1]]), c("1", "3", "new"))
  expect_equal(unname(cc$pred[[1]]), rep(c(1L, 3L, 4L, 5L), each = 10))
})

test_that("a view with no extra component has no 'new' column", {
  set.seed(5)
  fit <- ss_hand_fit(fixed_perm(5))
  fit$n_observed_classes <- 5L
  fit$class_map <- list(c(1L, 3L, 4L, 5L, 6L))
  pr <- processMCMCChain(fit, burn = 0)
  expect_identical(colnames(pr$allocation_probability[[1]]), c("1", "3", "4", "5", "6"))
  expect_equal(unname(pr$pred[[1]]), rep(c(1L, 3L, 4L, 5L), each = 10))
})

test_that("fits that do not record n_observed_classes are summarised as before", {
  set.seed(6)
  fit <- ss_hand_fit(fixed_perm(5))
  fit$n_observed_classes <- NULL
  op <- options(mdir.quiet = FALSE); on.exit(options(op))
  expect_message(pr <- processMCMCChain(fit, burn = 0), "not identified")
  expect_equal(dim(pr$allocation_probability[[1]]), c(40, 5))
  expect_equal(unname(pr$pred[[1]]), old_summary(fit))
  fit$class_map <- NULL
  expect_message(pr <- processMCMCChain(fit, burn = 0), "n_observed_classes")
  expect_equal(unname(pr$pred[[1]]), rep(1:4, each = 10))
})

# Data with observed classes 1 and 3 and unobserved clusters far from them
ss_real_data <- function(n_unobserved = 2, n = 15) {
  centres <- list(c(-8, -8), c(8, 8), c(-8, 8), c(8, -8))[seq_len(2 + n_unobserved)]
  cluster <- rep(seq_along(centres), each = n)
  X <- t(vapply(cluster, function(k) centres[[k]] + rnorm(2, sd = 0.5), numeric(2)))
  rownames(X) <- seq_len(nrow(X))
  labels <- rep(NA_real_, nrow(X))
  fixed <- rep(0, nrow(X))
  for (k in 1:2) {
    idx <- which(cluster == k)[1:8]
    labels[idx] <- c(1, 3)[k]
    fixed[idx] <- 1
  }
  list(X = X, cluster = cluster, labels = labels, fixed = fixed)
}

test_that("well separated unobserved clusters get one code each", {
  set.seed(7)
  d <- ss_real_data(2)
  fit <- callMDI(list(d$X), n_iter = 300, thin = 5, types = "G", K_max = 6,
                 initial_labels = matrix(d$labels), fixed = matrix(d$fixed))
  expect_identical(fit$n_observed_classes, 2L)
  pr <- processMCMCChain(fit, burn = 100)
  pred <- pr$pred[[1]]
  expect_identical(colnames(pr$allocation_probability[[1]]), c("1", "3", "new"))
  expect_true(all(pred[d$cluster == 1] == 1) && all(pred[d$cluster == 2] == 3))
  code_x <- unique(pred[d$cluster == 3])
  code_y <- unique(pred[d$cluster == 4])
  expect_length(code_x, 1)
  expect_length(code_y, 1)
  expect_equal(sort(c(code_x, code_y)), c(4L, 5L))

  # One unobserved cluster
  set.seed(8)
  d1 <- ss_real_data(1)
  fit1 <- callMDI(list(d1$X), n_iter = 300, thin = 5, types = "G", K_max = 6,
                  initial_labels = matrix(d1$labels), fixed = matrix(d1$fixed))
  pred1 <- processMCMCChain(fit1, burn = 100)$pred[[1]]
  expect_equal(unique(pred1[d1$cluster == 3]), 4L)

  # predictMDI: the observed columns and the summed extras
  new <- matrix(c(-8, -8, 8, 8, -8, 8), 3, 2, byrow = TRUE)
  np <- predictMDI(fit, list(d$X), new, burn = 100)
  cp <- np$class_probability[[1]]
  expect_identical(colnames(cp), c("1", "3", "new"))
  old <- fit
  old$n_observed_classes <- NULL
  op <- options(mdir.quiet = TRUE); on.exit(options(op))
  full <- predictMDI(old, list(d$X), new, burn = 100)$class_probability[[1]]
  expect_equal(dim(full), c(3, 6))
  expect_equal(unname(cp), unname(cbind(full[, 1:2], rowSums(full[, 3:6]))), tolerance = 1e-12)
  expect_equal(unname(apply(cp, 1, which.max)), c(1, 2, 3))
  expect_equal(unname(rowSums(cp)), rep(1, 3), tolerance = 1e-10)
})

test_that("a scalar K_max is used for every view and a bad K_max is refused", {
  set.seed(9)
  N <- 20
  X <- lapply(1:3, function(v) {
    m <- matrix(rnorm(N * 2), N, 2)
    rownames(m) <- seq_len(N)
    m
  })
  fit <- callMDI(X, n_iter = 10, thin = 5, types = rep("G", 3), K_max = 4)
  expect_identical(fit$K, c(4L, 4L, 4L))
  ch <- runMCMCChains(X, 2, n_iter = 10, thin = 5, types = rep("G", 3), K_max = 3)
  expect_identical(ch[[2]]$K, c(3L, 3L, 3L))
  dir <- tempfile(); dir.create(dir)
  det <- callMDIWritingToFile(X, n_iter = 10, thin = 5, types = rep("G", 3), K_max = 4, dir_path = dir)
  expect_identical(det$K, c(4L, 4L, 4L))
  expect_equal(dim(readInSavedSamples(det)$weights), c(3, 4, 3))
  smc <- smcMDI(X, rep("G", 3), K_max = 3, n_particles = 4, schedule = "fixed", betas = c(0.5, 1))
  expect_identical(as.integer(smc$K), c(3L, 3L, 3L))

  expect_error(callMDI(X, n_iter = 10, thin = 5, types = rep("G", 3), K_max = c(3, 4)),
               "single positive integer or one for each of the 3 views")
  expect_error(runMCMCChains(X, 2, n_iter = 10, thin = 5, types = rep("G", 3), K_max = c(3, 4)),
               "one for each of the 3 views")
  expect_error(fitMDI(X, 2, n_iter = 10, thin = 5, types = rep("G", 3), K_max = c(3, 4), verbose = FALSE),
               "one for each of the 3 views")
  expect_error(callMDIWritingToFile(X, n_iter = 10, thin = 5, types = rep("G", 3), K_max = 1:2, dir_path = dir),
               "one for each of the 3 views")
  expect_error(smcMDI(X, rep("G", 3), K_max = 1:2, n_particles = 4), "one for each of the 3 views")
  expect_error(callMDI(X, n_iter = 10, thin = 5, types = rep("G", 3), K_max = 2.5), "positive integers")
  expect_error(callMDI(X, n_iter = 10, thin = 5, types = rep("G", 3), K_max = c(3, 0, 3)), "positive integers")
  expect_error(callMDI(X, n_iter = 10, thin = 5, types = rep("G", 3), K_max = NA_real_), "positive integers")
  expect_error(callMixtureModel(X[[1]], n_iter = 10, thin = 5, type = "G", K_max = c(2, 3)), "single positive integer")
})

test_that("the default K_max is min(floor(N / 2), 50)", {
  set.seed(10)
  make <- function(N) {
    m <- matrix(rnorm(N * 2), N, 2)
    rownames(m) <- seq_len(N)
    list(m, m)
  }
  expect_identical(callMDI(make(30), n_iter = 2, thin = 1, types = c("G", "G"))$K, c(15L, 15L))
  expect_identical(callMDI(make(300), n_iter = 2, thin = 1, types = c("G", "G"))$K, c(50L, 50L))
  expect_identical(mdir:::.mdirResolveKMax(NULL, 101, 2), c(50L, 50L))
  expect_identical(mdir:::.mdirResolveKMax(NULL, 99, 1), 49L)
})

test_that("a view that fills all its components gives a message", {
  set.seed(11)
  N <- 80
  centres <- rbind(c(-6, -6), c(6, 6), c(-6, 6), c(6, -6))
  X <- centres[rep(1:4, each = N / 4), ] + matrix(rnorm(N * 2, sd = 0.5), N, 2)
  rownames(X) <- seq_len(N)
  op <- options(mdir.quiet = FALSE); on.exit(options(op))
  msgs <- capture_messages(callMDI(list(X, X), n_iter = 400, thin = 5, types = c("G", "G"), K_max = 2))
  expect_match(msgs, "^View 1: all 2 components are occupied in 100% of the second half", all = FALSE)
  expect_match(msgs, "^View 2: all 2 components are occupied", all = FALSE)
  msgs <- capture_messages(runMCMCChains(list(X), 2, n_iter = 400, thin = 5, types = "G", K_max = 2))
  expect_match(msgs, "^Chain 2, view 1: all 2 components are occupied", all = FALSE)
  msgs <- capture_messages(callMixtureModel(X, n_iter = 400, thin = 5, type = "G", K_max = 2))
  expect_match(msgs, "K_max` may be too small", all = FALSE)
  # 20 components are enough for 4 clusters
  msgs <- capture_messages(callMDI(list(X), n_iter = 400, thin = 5, types = "G", K_max = 20))
  expect_false(any(grepl("occupied", msgs)))
  # check_prior = FALSE and mdir.quiet silence it
  expect_no_message(callMDI(list(X), n_iter = 400, thin = 5, types = "G", K_max = 2, check_prior = FALSE))
  options(mdir.quiet = TRUE)
  expect_no_message(callMDI(list(X), n_iter = 400, thin = 5, types = "G", K_max = 2))

  # the check itself: more than 5% of the second half of the draws
  N_k <- array(0, c(3, 2, 40))
  N_k[1:2, , ] <- 5
  N_k[3, 1, 21] <- 1                      # 1 of 20 draws: not more than 5%
  N_k[3, 2, 21:22] <- 1                   # 2 of 20 draws
  options(mdir.quiet = FALSE)
  msgs <- mdir:::.mdirCheckSaturation(N_k, c(3, 3))
  expect_length(msgs, 1)
  expect_match(msgs, "^View 2: all 3 components are occupied in 10%")
  # a semi-supervised view with no extra component is not checked
  N_k[3, , ] <- 1
  expect_length(mdir:::.mdirCheckSaturation(N_k, c(3, 3), n_observed = c(3, 0)), 1)
})

test_that("the saturation check leaves out the first half of the draws and short runs", {
  # The start is drawn from the prior and often fills every component: the first
  # half of the saved draws, treated as burn in, is not checked
  N_k <- array(0, c(3, 1, 60))
  N_k[1, 1, ] <- 10
  N_k[, 1, 1:30] <- 1
  op <- options(mdir.quiet = FALSE); on.exit(options(op))
  expect_length(mdir:::.mdirCheckSaturation(N_k, 3), 0)
  N_k[, 1, 31:33] <- 1                    # 3 of 30 draws of the second half
  expect_length(mdir:::.mdirCheckSaturation(N_k, 3), 1)
  # fewer than 20 draws in the second half: nothing is checked
  N_k <- array(1, c(3, 1, 30))
  expect_length(mdir:::.mdirCheckSaturation(N_k, 3), 0)
})

test_that("semi-supervised fits written to file can be processed", {
  set.seed(12)
  d <- ss_real_data(1)
  X <- list(d$X, d$X)
  labels <- cbind(d$labels, NA)
  fixed <- cbind(d$fixed, 0)
  dir <- tempfile(); dir.create(dir)
  det <- callMDIWritingToFile(X, n_iter = 1000, thin = 10, types = c("G", "G"), K_max = c(5, 5),
                              initial_labels = labels, fixed = fixed, dir_path = dir)
  S <- 101                                # saved draws
  dropped <- 1:51                         # the initial state and burn = 500
  expect_identical(det$n_observed_classes, c(2L, 0L))

  # The sampler writes the Rao-Blackwellised probabilities, collapsed, and they equal
  # those callMDI() records for the same seed
  prob_files <- file.path(dir, paste0("MDIAllocProbSample", seq_len(S) - 1, ".bin"))
  expect_true(all(file.exists(prob_files)))
  out_rb <- readInSavedSamples(det)
  set.seed(12)
  d_again <- ss_real_data(1)
  fit <- callMDI(X, n_iter = 1000, thin = 10, types = c("G", "G"), K_max = c(5, 5),
                 initial_labels = labels, fixed = fixed)
  expect_identical(unname(out_rb$allocations), unname(fit$allocations))
  ap <- fit$allocation_probabilities[[1]]
  collapsed <- array(0, c(nrow(d$X), 3, S))
  collapsed[, 1:2, ] <- ap[, 1:2, ]
  collapsed[, 3, ] <- apply(ap[, 3:5, , drop = FALSE], c(1, 3), sum)
  expect_equal(out_rb$allocation_probabilities[[1]], collapsed, tolerance = 1e-12)
  pr_rb <- processMCMCChain(out_rb, burn = 500)
  expect_equal(pr_rb$allocation_probability[[1]], processMCMCChain(fit, burn = 500)$allocation_probability[[1]],
               tolerance = 1e-12)

  # Fallback: no probabilities saved, so the frequencies of the allocations
  unlink(prob_files)
  op <- options(mdir.quiet = FALSE); on.exit(options(op))
  expect_message(out <- readInSavedSamples(det), "Monte Carlo estimate")
  options(mdir.quiet = TRUE)
  expect_equal(dim(out$allocation_probabilities[[1]]), c(nrow(d$X), 3, S))
  expect_null(out$allocation_probabilities[[2]])
  expect_equal(dim(out$N_k), c(5, 2, S))
  pr <- processMCMCChain(out, burn = 500)
  alloc <- out$allocations[-dropped, , 1]
  freq <- cbind(colMeans(alloc == 0), colMeans(alloc == 1), colMeans(alloc >= 2))
  expect_equal(unname(pr$allocation_probability[[1]]), freq)
  expect_identical(colnames(pr$allocation_probability[[1]]), c("1", "3", "new"))
  expect_true(all(pr$pred[[1]][d$cluster == 1] == 1) && all(pr$pred[[1]][d$cluster == 2] == 3))
  expect_equal(unique(pr$pred[[1]][d$cluster == 3]), 4L)
  expect_length(pr$pred[[2]], nrow(d$X))

  # Saved Rao-Blackwellised probabilities (C + 1 columns per draw) are read back
  N <- nrow(d$X)
  saved <- array(0, c(N, 3, S))
  for (s in seq_len(S)) {
    m <- matrix(runif(N * 3), N, 3)
    saved[, , s] <- m / rowSums(m)
  }
  for (s in seq_len(S)) {
    con <- file(file.path(dir, paste0("MDIAllocProbSample", s - 1, ".bin")), "wb")
    writeChar("ARMA_MAT_BIN_FN008\n", con, eos = NULL)
    writeChar(paste0(N * 3, " 1\n"), con, eos = NULL)
    writeBin(as.vector(saved[, , s]), con, size = 8)
    close(con)
  }
  out2 <- readInSavedSamples(det)
  expect_equal(out2$allocation_probabilities[[1]], saved)
  pr2 <- processMCMCChain(out2, burn = 500)
  expect_equal(unname(pr2$allocation_probability[[1]]), rowSums(saved[, , -dropped], dims = 2) / (S - 51))

  # The reader agrees with the sampler's own files
  ref <- mdir:::readMCMCsamples(det$n_samples, det$n_param, dir)
  expect_equal(mdir:::.mdirReadArmaVector(file.path(dir, "MDIMcmcSample3.bin")), ref[4, ])

  # A file of the wrong length is refused
  con <- file(file.path(dir, "MDIAllocProbSample0.bin"), "wb")
  writeChar("ARMA_MAT_BIN_FN008\n2 1\n", con, eos = NULL)
  writeBin(c(0.5, 0.5), con, size = 8)
  close(con)
  expect_error(readInSavedSamples(det), "expected")
})

test_that("NA marks unobserved items of semi-supervised views", {
  set.seed(13)
  d <- ss_real_data(1)
  labels <- cbind(d$labels, NA)
  fixed <- cbind(d$fixed, 0)
  fit <- callMDI(list(d$X, d$X), n_iter = 20, thin = 5, types = c("G", "G"), K_max = c(4, 4),
                 initial_labels = labels, fixed = fixed)
  expect_identical(fit$class_map, list(c(1L, 3L, 4L, 5L), NULL))
  expect_true(all(fit$allocations[1, d$fixed == 1, 1] == rep(0:1, each = 8)))
  mm <- callMixtureModel(d$X, n_iter = 20, thin = 5, type = "G", K_max = 4,
                         initial_labels = d$labels, fixed = d$fixed)
  expect_identical(mm$n_observed_classes, 2L)

  # NA is refused for a fixed item, and when the labels are used as given
  bad <- labels
  bad[1, 1] <- NA
  expect_error(callMDI(list(d$X, d$X), n_iter = 20, thin = 5, types = c("G", "G"), K_max = c(4, 4),
                       initial_labels = bad, fixed = fixed), "NA for a fixed item")
  expect_error(callMDI(list(d$X, d$X), n_iter = 20, thin = 5, types = c("G", "G"), K_max = c(4, 4),
                       initial_labels = labels, fixed = fixed, initial_labels_as_intended = TRUE),
               "initial_labels_as_intended = FALSE")

  # prepareMDILabels() turns placeholders into NA and leaves them out of the map
  v1 <- c("A", "B", "unknown", "C", "unknown")
  v2 <- c("unknown", "C", "A", "missing", "A")
  prep <- prepareMDILabels(list(v1, v2), unknown = c("unknown", "missing"))
  expect_identical(unname(prep$class_map$name_to_num), 1:3)
  expect_identical(names(prep$class_map$name_to_num), c("A", "B", "C"))
  expect_identical(prep$labels_matrix, cbind(c(1L, 2L, NA, 3L, NA), c(NA, 3L, 1L, NA, 1L)))
  expect_identical(prep$original_K, c(3L, 2L))
  # without `unknown` the placeholder is a class
  expect_true("unknown" %in% names(prepareMDILabels(list(v1, v2))$class_map$name_to_num))
})

test_that("new clusters are coded above the largest code observed in any view", {
  # view 1 observes codes 1 and 3 and has an unlabelled cluster; view 2 observes
  # 1, 3 and 4 (one coding across views). The unlabelled cluster of view 1 must not
  # get code 4, which is a class of view 2.
  set.seed(1)
  n <- 20
  X1 <- matrix(rnorm(3 * n * 2, rep(c(-8, 0, 8), each = n)), 3 * n, 2)
  X2 <- matrix(rnorm(3 * n * 2, rep(c(-8, 0, 8), each = n)), 3 * n, 2)
  rownames(X1) <- rownames(X2) <- seq_len(3 * n)
  labels <- cbind(rep(c(1, 3, NA), each = n), rep(c(1, 3, 4), each = n))
  fixed <- cbind(rep(c(1, 1, 0), each = n), rep(1, 3 * n))
  fixed[seq(2, 3 * n, 2), ] <- 0
  labels[fixed == 0] <- NA
  set.seed(2)
  fit <- callMDI(list(X1, X2), 300, 5, c("G", "G"), K_max = c(5, 5), initial_labels = labels,
                 fixed = fixed, check_prior = FALSE)
  pr <- processMCMCChain(fit, 100)
  expect_false(any(pr$pred[[1]] == 4))
  expect_identical(unique(pr$pred[[1]][41:60]), 5L)
})

test_that("the hybrid point estimate clusters unobserved items by their own co-clustering", {
  # Ten items always in observed class 1 (component 0). Eight items in three groups
  # that move together: in each draw each group joins class 1 with probability
  # 0.35-0.44, otherwise all groups not in class 1 share one extra component (with
  # probability 0.74) or each takes its own. Their argmax is "new". A partition of
  # all items, restricted to them, merged the three groups (they co-cluster with
  # class 1 as much as with each other); their own partition separates them. Over
  # 30 seeds of this design the groups were recovered in 29 against 4.
  set.seed(1)
  S <- 400
  g <- c(1, 1, 3, 3, 2, 2, 2, 3)
  pa <- c(0.35, 0.44, 0.44)
  alloc <- matrix(0L, S, 18)
  for (s in seq_len(S)) {
    joint <- runif(1) < 0.74
    for (h in 1:3) {
      alloc[s, 10 + which(g == h)] <- if (runif(1) < pa[h]) 0L else if (joint) 1L else as.integer(h)
    }
  }
  p1 <- colMeans(alloc == 0)
  probs <- cbind(p1, 1 - p1)
  expect_true(all(probs[11:18, 2] > 0.5))
  info <- list(identified = TRUE, K = 4, C = 1, codes = 1L, has_new = TRUE, m = 1L)
  out <- mdir:::.mdirSemiSupervisedSummary(probs, info, alloc)
  expect_true(all(out$pred[1:10] == 1))
  expect_equal(out$pred[11:18], 1L + match(g, unique(g)))
})
