// mixture.h
// =============================================================================
// include guard
#ifndef GENFUN_H
#define GENFUN_H

// =============================================================================
// included dependencies
# include <RcppArmadillo.h>

using namespace arma ;

//' @title The Gamma Distribution
//' @description Random generation from the Gamma distribution.
//' @param shape Shape parameter.
//' @param rate Rate parameter.
//' @return Sample from Gamma(shape, rate).
double rGamma(double shape, double rate);

// Draw from the Gamma(shape, rate) distribution truncated to [lower, upper] by
// inversion. A rate of zero (or less) gives the density proportional to
// x^(shape - 1) on the interval, and a shape of zero the density proportional
// to 1 / x (log-uniform), the two limits of the Gamma family.
double rTruncatedGamma(double shape, double rate, double lower, double upper);

// Log-uniform draw on [lower, upper]
double rLogUniform(double lower, double upper);

//' @title The Gamma Distribution
//' @description Random generation from the Gamma distribution.
//' @param N Number of samples to draw.
//' @param shape Shape parameter.
//' @param rate Rate parameter.
//' @return N samples from Gamma(shape, rate).
arma::vec rGamma(uword N, double shape, double rate);

//' @title The Beta Distribution
//' @description Random generation from the Beta distribution.
//' See https://en.wikipedia.org/wiki/Beta_distribution#Related_distributions.
//' Samples from a Beta distribution based using two independent gamma
//' distributions.
//' @param a Shape parameter.
//' @param b Shape parameter.
//' @return Sample from Beta(a, b).
double rBeta(double a, double b);

//' @title The Beta Distribution
//' @description Random generation from the Beta distribution.
//' See https://en.wikipedia.org/wiki/Beta_distribution#Related_distributions.
//' Samples from a Beta distribution based using two independent gamma
//' distributions.
//' @param n The number of samples to draw.
//' @param a Shape parameter.
//' @param b Shape parameter.
//' @return Sample from Beta(a, b).
arma::vec rBeta(arma::uword n, double a, double b);

//' @title Log-sum-exp
//' @description Numerically stable log(sum(exp(x))).
//' @param x Vector of log values.
//' @return log(sum(exp(x))).
double logSumExp(const arma::vec& x);

//' @title Sample from a discrete distribution
//' @description Draws an index from a probability vector by inversion. The 
//' returned index is always valid, even if floating point error leaves the 
//' cumulative sum marginally below one, and an entry with probability zero is
//' never returned (when rounding leaves u above the sum, the last entry with
//' positive probability is).
//' @param probs Probabilities (non-negative, summing to one).
//' @return Index in 0, ..., length(probs) - 1.
arma::uword sampleCategorical(const arma::vec& probs);

// Index of the last entry of probs that is positive (the last index if none is)
arma::uword lastPositiveIndex(const arma::vec& probs);

// Cumulative sums of probs, formed in the order sampleCategorical() forms them
arma::vec categoricalCumulative(const arma::vec& probs);

// The draw of sampleCategorical(probs), for many draws from the same probs: one
// uniform per draw, the same mapping from it to the index, found by binary
// search. cumulative is categoricalCumulative(probs) and last_positive is
// lastPositiveIndex(probs).
arma::uword sampleCategoricalCumulative(const arma::vec& cumulative, arma::uword last_positive);

//' @title Sample mean
//' @description calculate the sample mean of a matrix X accounting for missing values.
//' @param X Matrix
//' @return Vector of the column means of X.
arma::vec sampleMeanRobust(const arma::mat& X);

//' @title Compute covariance
//' @description calculate the sample covariance of a matrix X accounting for missing values.
//' @param X Matrix
//' @return Covariance matrix of X.
arma::mat computeCovarianceRobust(const arma::mat& X);
  
//' @title Robust Cholesky factor
//' @description Lower Cholesky factor of a covariance matrix, adding a small 
//' multiple of the identity if the matrix is numerically indefinite.
//' @param S Symmetric matrix.
//' @return Lower triangular matrix L with L L' = S (plus jitter if required).
arma::mat cholLowerRobust(const arma::mat& S);

//' @title Multivariate normal draw
//' @param mean Mean vector.
//' @param cov Covariance matrix.
//' @return One draw from N(mean, cov).
arma::vec rmvnormChol(const arma::vec& mean, const arma::mat& cov);

// Inverse-Wishart(scale, df) draw (mean scale / (df - P - 1)) by the Bartlett
// decomposition, with R's random number generator; needs df > P - 1.
arma::mat rInvWishart(const arma::mat& scale, double df);

//' @title Conditional multivariate normal
//' @description Moments of the entries `miss` of a N(mu, Sigma) vector given 
//' the entries `obs`, and the squared Mahalanobis distance of the observed part.
//' @param mu Mean.
//' @param Sigma Covariance.
//' @param obs Indices observed.
//' @param miss Indices to condition for.
//' @param x_obs Observed values.
//' @param cond_mean Output conditional mean.
//' @param cond_cov Output conditional covariance.
//' @param mahalanobis_obs Output squared Mahalanobis distance of x_obs.
void conditionalMVN(
    const arma::vec& mu,
    const arma::mat& Sigma,
    const arma::uvec& obs,
    const arma::uvec& miss,
    const arma::vec& x_obs,
    arma::vec& cond_mean,
    arma::mat& cond_cov,
    double& mahalanobis_obs
);

//' @title Calculate sample covariance
//' @description Returns the unnormalised sample covariance. Required as
//' arma::cov() does not work for singletons.
//' @param data Data in matrix format
//' @param sample_mean Sample mean for data
//' @param n The number of samples in data
//' @param n_col The number of columns in data
//' @return One of the parameters required to calculate the posterior of the
//'  Multivariate normal with unknown mean and covariance (the unnormalised
//'  sample covariance).
arma::mat calcSampleCov(
    const arma::mat& data,
    const arma::vec& sample_mean,
    arma::uword N,
    arma::uword P
);

//' @title Log Choose
//' @description Log of the binomial coefficient, computed with lgamma
//' @param n unsigned int (greater than k)
//' @param k unsigned int 
//' @return n choose k
double logChoose(double n, double k);

#endif /* GENFUN_H */
