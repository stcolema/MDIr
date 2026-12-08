# Random number generation and numerical guards in the C++ core

test_that("Gamma draws use R's generator: the same seed gives stats::rgamma's draws", {
  xmin <- .Machine$double.xmin
  for (shape in c(1e-3, 0.5, 1, 50)) {
    set.seed(31)
    a <- as.vector(mdir:::rGammaCpp(2000, shape, 3))
    set.seed(31)
    b <- pmax(stats::rgamma(2000, shape, 3), xmin)
    expect_identical(a, b)
  }
})

test_that("the vector Gamma generator has the floor and the checks of the scalar one", {
  set.seed(32)
  x <- mdir:::rGammaCpp(5000, 1e-3, 1)
  # about half of Gamma(0.001) draws lie below the smallest normal double
  expect_gt(mean(x == .Machine$double.xmin), 0.3)
  expect_true(all(x >= .Machine$double.xmin))
  expect_error(mdir:::rGammaCpp(3, -1, 1), "shape")
  expect_error(mdir:::rGammaCpp(3, 1, 0), "rate")
  expect_error(mdir:::rGammaCpp(3, Inf, 1), "shape")
})

test_that("Beta and inverse-Wishart draws have the right distributions", {
  set.seed(33)
  x <- mdir:::rBetaCpp(20000, 2, 10)
  expect_gt(ks.test(x, "pbeta", 2, 10)$p.value, 1e-3)
  P <- 3
  Psi <- matrix(c(2, 0.5, 0.2, 0.5, 1, 0.3, 0.2, 0.3, 1.5), P)
  a <- c(1, -2, 0.5)
  for (df in c(P + 1.5, 9.3)) {
    S <- mdir:::rInvWishartCpp(Psi, df, 5000)
    # a' Sigma a / a' Psi a ~ InvGamma((df - P + 1) / 2, 1 / 2)
    q <- apply(S, 3, function(s) drop(t(a) %*% s %*% a)) / drop(t(a) %*% Psi %*% a)
    expect_gt(ks.test(1 / q, "pgamma", (df - P + 1) / 2, 1 / 2)$p.value, 1e-3)
    # a' Sigma^{-1} a / a' Psi^{-1} a ~ chi-squared(df)
    q2 <- apply(S, 3, function(s) drop(t(a) %*% solve(s, a))) / drop(t(a) %*% solve(Psi, a))
    expect_gt(ks.test(q2, "pchisq", df)$p.value, 1e-3)
  }
  expect_error(mdir:::rInvWishartCpp(Psi, P - 1, 1), "degrees of freedom")
})

test_that("the categorical sampler never returns an index of probability zero", {
  # Probabilities that sum to 0.6 stand in for rounding that leaves the uniform
  # above the cumulative sum: the last positive entry is returned, not the last one
  set.seed(34)
  draws <- mdir:::sampleCategoricalCpp(c(0.3, 0.3, 0, 0), 5000)
  expect_true(all(draws %in% 0:1))
  expect_gt(mean(draws == 1), 0.6)
  # the binary-search version maps each uniform to the same index
  p <- c(0, 0.1, 0, 0.25, 0.4, 0, 0.25, 0)
  set.seed(35)
  scan <- mdir:::sampleCategoricalCpp(p, 5000)
  set.seed(35)
  search <- mdir:::sampleCategoricalCpp(p, 5000, cumulative = TRUE)
  expect_identical(scan, search)
  expect_false(any(p[scan + 1] == 0))
})

test_that("an overflowing normalising constant stops with an error that names the cause", {
  set.seed(36)
  X <- replicate(3, matrix(rnorm(20), 10, 2, dimnames = list(1:10, NULL)), simplify = FALSE)
  # phi of about 1e250: the product of (1 + phi) over the 3 pairs overflows
  expect_error(
    suppressMessages(callMDI(X, n_iter = 4, thin = 1, types = rep("G", 3), K_max = rep(3, 3),
                             prior = mdiPrior(phi_shape = 1, phi_rate = 1e-250))),
    "overflowed double precision.*3 views.*largest phi"
  )
})

test_that("A = Z - phi B in the collapsed phi update matches A computed directly", {
  set.seed(37)
  worst <- 0
  for (L in 2:7) for (rep in 1:5) {
    K <- sample(2:6, L, replace = TRUE)
    w <- matrix(0, max(K), L)
    for (l in seq_len(L)) w[seq_len(K[l]), l] <- rgamma(K[l], 0.5, 1)
    phi <- matrix(rgamma(L * L, 1, 1 / sample(c(1e-3, 1, 100, 1e4), 1)), L, L)
    phi[lower.tri(phi)] <- t(phi)[lower.tri(phi)]
    diag(phi) <- 0
    for (l in 0:(L - 2)) for (m in (l + 1):(L - 1)) {
      r <- mdir:::phiLinearCoefficientsCpp(w, K, phi, l, m)
      worst <- max(worst, abs(r[1] - r[2]) / r[2])
      expect_equal(r[3], mdir:::mdiPhiRateCpp(w, K, phi, l, m))
    }
  }
  expect_lt(worst, 1e-12)
})

test_that("weightedPSM agrees with the direct weighted sum and with the old calculation", {
  set.seed(38)
  S <- 60
  N <- 40
  lab <- matrix(sample(c(2, 5, 9, 11), S * N, replace = TRUE), S, N)
  w <- rexp(S)
  w <- w / sum(w)
  old <- matrix(0, N, N)
  for (k in sort(unique(as.vector(lab)))) {
    ind <- (lab == k) * sqrt(w)
    old <- old + crossprod(ind)
  }
  new <- weightedPSM(lab, weights = w)
  expect_equal(new, old, tolerance = 1e-12)
  expect_equal(createSimilarityMat(lab, weights = 5 * w), new, tolerance = 1e-12)
  expect_equal(createSimilarityMat(lab, weights = rep(2, S)), createSimilarityMat(lab), tolerance = 1e-14)
  # labels are compared, not their values: character labels give the same matrix
  expect_equal(weightedPSM(matrix(letters[lab], S, N), weights = w), new)
  # an item with a missing label has a missing row and column, as before
  lab_na <- lab
  lab_na[3, 7] <- NA
  p_na <- weightedPSM(lab_na, weights = w)
  expect_true(all(is.na(p_na[7, ])) && all(is.na(p_na[, 7])))
  expect_equal(p_na[-7, -7], weightedPSM(lab[, -7], weights = w), tolerance = 1e-12)
  expect_error(createSimilarityMat(lab, weights = rep(1, 3)), "one value")
  expect_error(createSimilarityMat(lab, weights = c(-1, rep(1, S - 1))), "non-negative")
})

test_that("outlier indicators keep their draws x items x views shape, zero in views without outliers", {
  set.seed(39)
  X <- list(matrix(rnorm(60), 30, 2, dimnames = list(1:30, NULL)),
            matrix(rnorm(60), 30, 2, dimnames = list(1:30, NULL)))
  fit <- suppressMessages(callMDI(X, n_iter = 20, thin = 2, types = c("G", "TAGM"), K_max = c(3, 3)))
  expect_equal(dim(fit$outliers), c(11, 30, 2))
  expect_type(fit$outliers, "double")
  expect_true(all(fit$outliers[, , 1] == 0))
  expect_true(all(fit$outliers[, , 2] %in% c(0, 1)))
})

test_that("SMC resampling never picks a particle of weight zero", {
  # Weights whose sum rounding has left below 1 (exaggerated here): systematic
  # positions above the last cumulative sum must go to the last positive weight
  set.seed(4)
  W <- c(0.45, 0.45, 0, 0)
  for (scheme in 0:1) {
    anc <- unlist(lapply(1:500, function(i) mdir:::resampleIndicesCpp(W, scheme)))
    expect_true(all(anc %in% 0:1))
  }
})

test_that("inverse-Wishart draws are exact with degrees of freedom just above P - 1", {
  # With df = 2.05 and P = 3 the last Bartlett diagonal is chi^2 with 0.05 degrees
  # of freedom, often tiny. An approximate (pseudo-inverse) solve then drew from the
  # wrong law: a' Psi a / a' Sigma a, which is chi^2(df - P + 1), failed the KS test
  # with p = 0. (The exact draws are so ill-conditioned that positive definiteness
  # cannot be checked in floating point, so the test is distributional.)
  Psi <- diag(3)
  a <- c(1, -1, 2)
  for (seed in 1:2) {
    set.seed(seed)
    draws <- mdir:::rInvWishartCpp(Psi, 2.05, 4000)
    expect_true(all(is.finite(draws)))
    q <- apply(draws, 3, function(S) sum(a * (Psi %*% a)) / sum(a * (S %*% a)))
    expect_gt(suppressWarnings(ks.test(q, "pchisq", df = 2.05 - 3 + 1))$p.value, 1e-3)
  }
})
