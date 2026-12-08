// createSimilarityMat.cpp
// =============================================================================
// included dependencies
# include "createSimilarityMat.h"

// =============================================================================
// namespace
using namespace Rcpp ;
using namespace arma ;

// =============================================================================

arma::mat createSimilarityMat(arma::umat allocations, Rcpp::Nullable<Rcpp::NumericVector> weights) {

  const uword N = allocations.n_cols;           // Number of items clustered
  const uword n_iter = allocations.n_rows;      // Number of MCMC samples taken
  mat out = ones < mat > (N, N);                // Output similarity matrix

  // Draw weights, if given: PSM(i, j) = sum_s W_s 1[z_si = z_sj] / sum_s W_s
  const bool weighted = weights.isNotNull();
  arma::vec W;
  double total = 0.0;
  if(weighted) {
    W = Rcpp::as<arma::vec>(weights.get());
    if(W.n_elem != n_iter) {
      Rcpp::stop("createSimilarityMat: `weights` needs one value for each row of `allocations`.");
    }
    for(uword s = 0; s < n_iter; s++) {
      if(!std::isfinite(W(s)) || W(s) < 0.0) {
        Rcpp::stop("createSimilarityMat: the weights must be finite and non-negative.");
      }
      total += W(s);
    }
    if(!(total > 0.0)) {
      Rcpp::stop("createSimilarityMat: the weights must have a positive sum.");
    }
  }

  // Compare every entry to every other entry. As symmetric and diagonal is 1 we
  // only need the (i, j) entries with i < j. Each column holds the labels of an
  // item across draws and is contiguous in memory.
  for (arma::uword i = 0; i + 1 < N; i++){
    const uword* a = allocations.colptr(i);
    for (arma::uword j = i + 1; j < N; j++){
      const uword* b = allocations.colptr(j);
      double entry = 0.0;
      if(weighted) {
        double agree = 0.0;
        for(uword s = 0; s < n_iter; s++) {
          if(a[s] == b[s]) {
            agree += W(s);
          }
        }
        entry = agree / total;
      } else {
        uword agree = 0;
        for(uword s = 0; s < n_iter; s++) {
          agree += (a[s] == b[s]) ? 1 : 0;
        }
        entry = (double) agree / n_iter;
      }
      out(i, j) = entry;
      out(j, i) = entry;
    }
  }
  return out;
};
