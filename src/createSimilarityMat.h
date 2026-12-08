// createSimilarityMat.h
// =============================================================================
// include guard
#ifndef CREATESIMILARITYMAT_H
#define CREATESIMILARITYMAT_H

// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
using namespace arma ;

// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp ;
using namespace arma ;

// =============================================================================
// createSimilarityMat function header

//' @title Create Similarity Matrix
//' @description Constructs a similarity matrix of the pairwise coclustering 
//' rate.
//' @param allocations Matrix of sampled partitions. Columns correspond to 
//' items/samples being clustered, each row is a sampled partition.
//' @param weights Optional non-negative weights of the rows (the sampled
//' partitions), with a positive sum. With weights \eqn{W_s} entry \eqn{(i, j)}
//' is \eqn{\sum_s W_s 1[z_{si} = z_{sj}] / \sum_s W_s}; without them every row
//' has the same weight.
//' @return A symmetric N x N matrix (for N columns in allocations) describing
//' the (weighted) fraction of iterations for which each pairwise combination of
//' points are assigned the same label.
//' @examples
//' 
//' N <- 100
//' X <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
//' Y <- matrix(c(rnorm(N, 0, 1), rnorm(N, 3, 1)), ncol = 2, byrow = TRUE)
//'
//' truth <- c(rep(1, N / 2), rep(2, N / 2))
//' data_modelled <- list(X, Y)
//'
//' V <- length(data_modelled)
//'
//' # This n_iter is much too low for real applications
//' n_iter <- 100
//' thin <- 5
//' burn <- 10
//'
//' K_max <- rep(10, V)
//' types <- rep("G", V)
//'
//' mcmc_out <- callMDI(data_modelled, n_iter, thin, types, K_max = K_max)
//' createSimilarityMat(mcmc_out$allocations[, , 1])
//' @export
// [[Rcpp::export]]
arma::mat createSimilarityMat(arma::umat allocations, Rcpp::Nullable<Rcpp::NumericVector> weights = R_NilValue);

#endif /* CREATESIMILARITYMAT_H */
