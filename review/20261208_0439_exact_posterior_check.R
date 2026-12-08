# Usage: Rscript 20261208_0439_exact_posterior_check.R <library path> <default|small>
# Takes about 15 minutes on 2 cores (exact values) plus a few minutes per sampler setting.
# End-to-end exactness check of the MDI sampler on a problem small enough to
# enumerate: N = 5 items, two categorical views, K = 2 components per view.
# p(c | X) is proportional to p(c) p(X | c): p(X | c) is the collapsed
# Dirichlet-categorical likelihood (concentration = empirical category
# frequencies, as in categorical.cpp), and p(c) = E[prod_n p(c_n | w, phi)] over
# the prior of (mass, w, phi), by Monte Carlo. Compared with sampler estimates
# from independent chains (between-chain standard errors).
args <- commandArgs(TRUE)
lib <- args[1]   # e.g. a library holding the build under test
prior_name <- if (length(args) > 1) args[2] else "default"
suppressMessages(library(mdir, lib.loc = lib)); options(mdir.quiet = TRUE)

N <- 5; K <- 2
X <- list(
  matrix(c(0, 0, 0, 1, 1,  0, 0, 1, 1, 1), N, 2),
  matrix(c(0, 0, 1, 1, 1,  0, 0, 1, 1, 0), N, 2)
)
for (v in 1:2) rownames(X[[v]]) <- paste0("i", 1:N)
prior <- if (prior_name == "default") mdiPrior() else mdiPrior(mass_shape = 2, mass_rate = 2)
pr <- unclass(prior)

## --- exact posterior ------------------------------------------------------
alpha <- lapply(X, function(x) lapply(1:ncol(x), function(p) {
  f <- tabulate(x[, p] + 1, nbins = max(x[, p]) + 1) / N
  pmax(f, 1e-3)
}))
lbeta_vec <- function(a) sum(lgamma(a)) - lgamma(sum(a))
log_ml_view <- function(z, v) {
  out <- 0
  for (k in 1:K) {
    members <- which(z == k)
    for (p in seq_along(alpha[[v]])) {
      a <- alpha[[v]][[p]]
      cnt <- tabulate(X[[v]][members, p] + 1, nbins = length(a))
      out <- out + lbeta_vec(a + cnt) - lbeta_vec(a)
    }
  }
  out
}
grid1 <- as.matrix(expand.grid(rep(list(1:K), N)))          # labels of one view
n_conf <- nrow(grid1)
ml1 <- apply(grid1, 1, log_ml_view, v = 1)
ml2 <- apply(grid1, 1, log_ml_view, v = 2)
pairs_idx <- expand.grid(a = 1:n_conf, b = 1:n_conf)
n11 <- rowSums(grid1 == 1)
agree <- function(a, b) rowSums(grid1[a, , drop = FALSE] == grid1[b, , drop = FALSE])
A <- agree(pairs_idx$a, pairs_idx$b)
key <- paste(n11[pairs_idx$a], n11[pairs_idx$b], A)
ukey <- unique(key)
uk <- do.call(rbind, lapply(strsplit(ukey, " "), as.numeric))  # n11 view1, n11 view2, agree

exact_batch <- function(seed, M = 4e6, chunk = 2e5) {
set.seed(seed)
acc_L <- acc_phiL <- acc_massL <- matrix(-Inf, length(ukey), 1)
lse <- function(a, b) { m <- pmax(a, b); ifelse(is.finite(m), m + log(exp(a - m) + exp(b - m)), m) }
for (ch in seq_len(M / chunk)) {
  mass <- matrix(rgamma(2 * chunk, pr["mass_shape"], pr["mass_rate"]), chunk, 2)
  # log Gamma(a, rate) draws without underflow: log G(a + 1) + log(U) / a
  lrg <- function(a) log(rgamma(length(a), a + 1, pr["weight_rate"])) + log(runif(length(a))) / a
  lw1 <- cbind(lrg(mass[, 1] / K), lrg(mass[, 1] / K))
  lw2 <- cbind(lrg(mass[, 2] / K), lrg(mass[, 2] / K))
  phi <- rgamma(chunk, pr["phi_shape"], pr["phi_rate"])
  terms <- cbind(lw1[, 1] + lw2[, 1] + log1p(phi), lw1[, 1] + lw2[, 2],
                 lw1[, 2] + lw2[, 1], lw1[, 2] + lw2[, 2] + log1p(phi))
  tmax <- apply(terms, 1, max)
  logZ <- tmax + log(rowSums(exp(terms - tmax)))
  for (u in seq_along(ukey)) {
    a1 <- uk[u, 1]; a2 <- uk[u, 2]; ag <- uk[u, 3]
    lL <- a1 * lw1[, 1] + (N - a1) * lw1[, 2] + a2 * lw2[, 1] + (N - a2) * lw2[, 2] +
      ag * log1p(phi) - N * logZ
    m <- max(lL)
    acc_L[u] <- lse(acc_L[u], m + log(sum(exp(lL - m))))
    acc_phiL[u] <- lse(acc_phiL[u], m + log(sum(phi * exp(lL - m))))
    acc_massL[u] <- lse(acc_massL[u], m + log(sum(mass[, 1] * exp(lL - m))))
  }
}
idx <- match(key, ukey)
log_post <- acc_L[idx] + ml1[pairs_idx$a] + ml2[pairs_idx$b]
post <- exp(log_post - max(log_post)); post <- post / sum(post)
E_phi <- sum(post * exp(acc_phiL[idx] - acc_L[idx]))
E_mass1 <- sum(post * exp(acc_massL[idx] - acc_L[idx]))
c(
  setNames(colSums(post * cocl(grid1[pairs_idx$a, ])), paste0("v1_", pair_list[, 1], pair_list[, 2])),
  setNames(colSums(post * cocl(grid1[pairs_idx$b, ])), paste0("v2_", pair_list[, 1], pair_list[, 2])),
  setNames(colSums(post * (grid1[pairs_idx$a, ] == grid1[pairs_idx$b, ])), paste0("fuse_", 1:N)),
  phi = E_phi, mass1 = E_mass1
)
}
pair_list <- t(combn(N, 2))
cocl <- function(g) apply(pair_list, 1, function(p) g[, p[1]] == g[, p[2]])
ex_b <- simplify2array(parallel::mclapply(1:10, function(b) exact_batch(990 + b), mc.cores = 2)); exact <- rowMeans(ex_b); se_exact <- apply(ex_b, 1, sd) / sqrt(10)

cat(sprintf("exact: max SE %.5f (co-clustering), phi SE %.4f, mass1 SE %.3f\n",
            max(se_exact[1:25]), se_exact["phi"], se_exact["mass1"]))

## --- sampler --------------------------------------------------------------
summ <- function(fit, burn_frac = 0.1) {
  S <- nrow(fit$phis); keep <- seq(ceiling(burn_frac * S) + 1, S)
  a1 <- fit$allocations[keep, , 1]; a2 <- fit$allocations[keep, , 2]
  c(colMeans(cocl(a1)), colMeans(cocl(a2)), colMeans(a1 == a2),
    phi = mean(fit$phis[keep, 1]), mass1 = mean(fit$mass[keep, 1]))
}
configs <- list(
  slice = list(),
  gibbs = list(phi_update = "gibbs"),
  joint = list(joint_allocation = 2L),
  splitmerge = list(split_merge = 2L),
  tempered = list(betas = ptLadder(3, 0.3)),
  all = list(betas = ptLadder(3, 0.3), split_merge = 2L, joint_allocation = 2L)
)
n_chains <- 16
cat(sprintf("%s prior=%s\n", basename(lib), prior_name))
for (nm in names(configs)) {
  est <- sapply(seq_len(n_chains), function(s) {
    set.seed(1000 + s)
    fit <- tryCatch(do.call(callMDI, c(list(X = X, n_iter = 40000, thin = 2, types = c("C", "C"), K_max = c(K, K),
                                            prior = prior), configs[[nm]])),
                    error = function(e) { cat(nm, "error:", conditionMessage(e), "\n"); NULL })
    if (is.null(fit)) return(rep(NA, length(exact)))
    summ(fit)
  })
  m <- rowMeans(est); se <- apply(est, 1, sd) / sqrt(n_chains)
  z <- (m - exact) / sqrt(se^2 + se_exact^2)
  worst <- order(-abs(z))[1:3]
  cat(sprintf("  %-10s max|z| %5.2f  mean|z| %4.2f  (%s)   phi %.3f vs %.3f, mass1 %.2f vs %.2f\n", nm,
              max(abs(z)), mean(abs(z)),
              paste(sprintf("%s %.3f/%.3f", names(exact)[worst], m[worst], exact[worst]), collapse = "; "),
              m["phi"], exact["phi"], m["mass1"], exact["mass1"]))
}
