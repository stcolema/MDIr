# The marginal likelihood, class probabilities and joint label draw of an item when the
# component that fits it best has a tiny weight (normal for an empty component). Each view's
# column of w * g must be rescaled by its largest entry, not by the largest likelihood alone,
# or the products across views underflow. Checked against enumeration on the log scale.

su_lse <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}

# Log of each term of the enumeration: sum_l log w + sum_l log g + sum_{l<m} log(1 + phi) 1[k_l = k_m]
su_log_terms <- function(log_g, w, K, phi, use_g = TRUE) {
  grid <- as.matrix(expand.grid(lapply(K, seq_len)))
  L <- length(K)
  lp <- apply(grid, 1, function(k) {
    v <- sum(log(w[cbind(k, seq_len(L))]))
    if (use_g) v <- v + sum(log_g[cbind(k, seq_len(L))])
    for (l in seq_len(L - 1)) for (m in (l + 1):L) if (k[l] == k[m]) v <- v + log1p(phi[l, m])
    v
  })
  list(grid = grid, lp = lp)
}

su_log_marginal <- function(log_g, w, K, phi) {
  su_lse(su_log_terms(log_g, w, K, phi)$lp) - su_lse(su_log_terms(log_g, w, K, phi, FALSE)$lp)
}

su_class_prob <- function(log_g, w, K, phi) {
  tt <- su_log_terms(log_g, w, K, phi)
  p <- exp(tt$lp - su_lse(tt$lp))
  sapply(seq_along(K), function(l) vapply(seq_len(max(K)), function(k) sum(p[tt$grid[, l] == k]), numeric(1)))
}

su_state <- function(w_col, log_g_col, L = 3) {
  K <- rep(length(w_col), L)
  phi <- matrix(0.5, L, L)
  diag(phi) <- 0
  list(w = matrix(w_col, length(w_col), L), log_g = matrix(log_g_col, length(log_g_col), L), K = K, phi = phi)
}

test_that("the marginal likelihood is finite when the best-fitting component has a tiny weight", {
  st <- su_state(c(1e-200, 1, 1), c(0, -400, -400))
  ref <- su_log_marginal(st$log_g, st$w, st$K, st$phi)
  expect_equal(ref, -1200, tolerance = 1e-12)
  expect_equal(mdir:::mdiLogMarginalCpp(st$log_g, st$w, st$K, st$phi), ref, tolerance = 1e-8)

  # weight at the floor of rGamma() (the smallest positive double) on the best fit, the
  # others too poor to register once the column is scaled by the largest likelihood: every
  # entry of the product across views underflowed
  st2 <- su_state(c(5e-324, 1e-3, 1), c(0, -720, -750))
  ref2 <- su_log_marginal(st2$log_g, st2$w, st2$K, st2$phi)
  expect_true(is.finite(ref2))
  expect_equal(mdir:::mdiLogMarginalCpp(st2$log_g, st2$w, st2$K, st2$phi), ref2, tolerance = 1e-8)
})

test_that("the marginal likelihood equals enumeration on both sides of the direct-scaling floor", {
  set.seed(5)
  for (i in seq_len(60)) {
    L <- sample(2:3, 1)
    K <- sample(2:4, L, replace = TRUE)
    w <- matrix(0, max(K), L)
    log_g <- matrix(0, max(K), L)
    for (l in seq_len(L)) {
      w[seq_len(K[l]), l] <- 10^runif(K[l], -320, 0)
      # one weight of order one per view, as the sampler's guard on Z(w) ensures
      w[sample(K[l], 1), l] <- runif(1, 0.1, 1)
      log_g[seq_len(K[l]), l] <- -runif(K[l], 0, 800)
    }
    phi <- matrix(0, L, L)
    phi[upper.tri(phi)] <- rexp(L * (L - 1) / 2) * rbinom(L * (L - 1) / 2, 1, 0.8)
    phi <- phi + t(phi)
    ref <- su_log_marginal(log_g, w, K, phi)
    expect_equal(mdir:::mdiLogMarginalCpp(log_g, w, K, phi), ref, tolerance = 1e-10)
    expect_equal(mdir:::mdiClassProbabilitiesCpp(log_g, w, K, phi),
                 su_class_prob(log_g, w, K, phi), tolerance = 1e-9)
  }
})

test_that("a NaN log-likelihood or weight gives a NaN marginal and NaN class probabilities", {
  st <- su_state(c(0.2, 0.3, 0.5), c(-1, -2, -3))
  st$log_g[1, 1] <- NaN
  expect_true(is.nan(mdir:::mdiLogMarginalCpp(st$log_g, st$w, st$K, st$phi)))
  expect_true(all(is.nan(mdir:::mdiClassProbabilitiesCpp(st$log_g, st$w, st$K, st$phi)[1:3, ])))
  st <- su_state(c(0.2, 0.3, 0.5), c(-1, -2, -3))
  st$w[2, 2] <- NaN
  expect_true(is.nan(mdir:::mdiLogMarginalCpp(st$log_g, st$w, st$K, st$phi)))
  expect_true(all(is.nan(mdir:::mdiClassProbabilitiesCpp(st$log_g, st$w, st$K, st$phi)[1:3, ])))
})

test_that("the class probabilities are finite and equal enumeration when the best fit has a tiny weight", {
  st <- su_state(c(1e-200, 1, 1), c(0, -400, -400))
  cp <- mdir:::mdiClassProbabilitiesCpp(st$log_g, st$w, st$K, st$phi)
  expect_true(all(is.finite(cp)))
  expect_equal(colSums(cp), rep(1, 3), tolerance = 1e-12)
  expect_equal(cp, su_class_prob(st$log_g, st$w, st$K, st$phi), tolerance = 1e-10)

  # the tiny-weight component is the most probable one
  st2 <- su_state(c(1e-200, 1, 1), c(0, -500, -520))
  cp2 <- mdir:::mdiClassProbabilitiesCpp(st2$log_g, st2$w, st2$K, st2$phi)
  expect_true(all(is.finite(cp2)))
  expect_equal(colSums(cp2), rep(1, 3), tolerance = 1e-12)
  expect_equal(cp2, su_class_prob(st2$log_g, st2$w, st2$K, st2$phi), tolerance = 1e-10)
  expect_true(all(cp2[1, ] > 0.99))
})

test_that("the joint label draw equals enumeration when the best fit has a tiny weight", {
  draw_check <- function(st, label, n = 60000) {
    tt <- su_log_terms(st$log_g, st$w, st$K, st$phi)
    p <- exp(tt$lp - su_lse(tt$lp))
    set.seed(21)
    d <- mdir:::jointAllocationDrawCpp(st$log_g, st$w, as.integer(st$K), st$phi,
                                       0:2, c(0L, 0L, 0L), n)
    counts <- tabulate(as.numeric(d %*% cumprod(c(1, st$K[-3]))) + 1, nrow(tt$grid))
    e <- n * p
    z <- (counts - e) / sqrt(pmax(e * (1 - p), 1e-12))
    expect_lt(max(abs(z[e > 1])), 4.5, label = paste("max |z|", label))
    big <- e >= 5
    chi <- sum((counts[big] - e[big])^2 / e[big])
    expect_gt(pchisq(chi, sum(big) - 1, lower.tail = FALSE), 1e-4, label = paste("chi-square", label))
  }
  draw_check(su_state(c(1e-200, 1, 1), c(0, -455, -462)), "weight 1e-200")
  # a subnormal weight: rescaling by the likelihood alone leaves the other entries subnormal
  # too, and their rounding biased the draw
  draw_check(su_state(c(1e-322, 1, 1), c(0, -743, -744)), "subnormal weight")
})
