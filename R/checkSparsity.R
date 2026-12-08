# Internal: dimension d of the component-specific parameter of a density, as in
# Rousseau and Mengersen (2011). NA where the result is not applicable (GP).
.componentDimension <- function(x, type) {
  P <- ncol(x)
  switch(type,
    "G" = 2 * P,
    "MVN" = P + P * (P + 1) / 2,
    "TAGM" = P + P * (P + 1) / 2,
    "C" = sum(apply(x, 2, function(col) max(col, na.rm = TRUE)))   # sum of (categories - 1)
    ,
    NA_real_
  )
}

# Internal: messages for views where the prior on the weights sits on the side of
# d / 2 that duplicates rather than empties superfluous components
.checkSparsity <- function(X, types, K, prior) {
  msgs <- character(0)
  if (isTRUE(getOption("mdir.quiet"))) {
    return(msgs)
  }
  a_median <- stats::qgamma(0.5, shape = prior[["mass_shape"]], rate = prior[["mass_rate"]])
  for (v in seq_along(X)) {
    d <- .componentDimension(X[[v]], types[v])
    if (is.na(d) || d <= 0) next
    e0 <- a_median / K[v]
    if (e0 > d / 2) {
      msgs <- c(msgs, sprintf(
        paste0("View %d: the prior median of mass / K is %.2f, above d / 2 = %.2f. ",
               "Superfluous components are then expected to duplicate occupied ones ",
               "rather than empty out (Rousseau and Mengersen, 2011; asymptotic guidance). ",
               "See ?mdiPrior."), v, e0, d / 2))
    }
  }
  msgs
}

# Internal: the number of components of each view. NULL gives the default,
# min(floor(N / 2), 50) per view (at least 1); a single value is used for every
# view; otherwise there must be one value per view. Each must be a positive
# integer.
.mdirResolveKMax <- function(K_max, N, V) {
  if (is.null(K_max)) {
    return(rep(as.integer(max(1, min(floor(N / 2), 50))), V))
  }
  if (!is.numeric(K_max) || !(length(K_max) %in% c(1L, V))) {
    stop("`K_max` must be a single positive integer or one for each of the ", V, " views; got ",
         if (is.numeric(K_max)) .mdirPlural(length(K_max), "value") else paste("an object of class", class(K_max)[1]),
         ".", call. = FALSE)
  }
  if (anyNA(K_max) || any(!is.finite(K_max)) || any(K_max < 1) || any(K_max != round(K_max))) {
    stop("`K_max` must hold positive integers.", call. = FALSE)
  }
  as.integer(rep_len(K_max, V))
}

# Internal: messages for views in which every component is occupied in more than
# 5% of the second half of the saved draws (the first half is treated as burn in,
# as for the default adaptation period; the start is drawn from the prior, which
# often fills every component). Nothing is checked with fewer than `min_draws`
# draws in that half. An overfitted mixture
# (Rousseau and Mengersen, 2011) needs more components than occupied clusters,
# so a view that fills all K_max components may have too few. N_k is
# components x views x draws. Semi-supervised views with no free component
# (K = C) are skipped. `label` starts each message, e.g. "Chain 2, view".
.mdirCheckSaturation <- function(N_k, K, n_observed = NULL, label = "View", threshold = 0.05,
                                min_draws = 20) {
  msgs <- character(0)
  if (isTRUE(getOption("mdir.quiet")) || is.null(N_k) || length(dim(N_k)) != 3) {
    return(msgs)
  }
  n_draws <- dim(N_k)[3]
  kept <- seq(floor(n_draws / 2) + 1, n_draws)
  if (n_draws < 2 || length(kept) < min_draws) {
    return(msgs)
  }
  for (v in seq_along(K)) {
    if (!is.null(n_observed) && length(n_observed) >= v && n_observed[v] >= K[v]) {
      next
    }
    counts <- matrix(N_k[seq_len(K[v]), v, kept], nrow = K[v])
    full <- mean(colSums(counts > 0) == K[v])
    if (full > threshold) {
      msgs <- c(msgs, sprintf(
        paste0("%s %d: all %d components are occupied in %.0f%% of the second half of the saved draws. ",
               "`K_max` may be too ",
               "small for the overfitted-mixture approximation, which needs more components than ",
               "occupied clusters; consider raising it (see `K_max` in ?callMDI)."),
        label, v, K[v], 100 * full))
    }
  }
  msgs
}

# Internal: components x views x draws occupancy counts from a draws x items x
# views array of 0-based allocations (for fits that do not record N_k).
.mdirCountsFromAllocations <- function(allocations, K) {
  n_draws <- dim(allocations)[1]
  V <- dim(allocations)[3]
  out <- array(0, c(max(K), V, n_draws))
  for (v in seq_len(V)) {
    a <- .mdirViewSlice(allocations, v)
    for (s in seq_len(n_draws)) {
      out[seq_len(K[v]), v, s] <- tabulate(a[s, ] + 1, K[v])
    }
  }
  out
}
