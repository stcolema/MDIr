
# include "genericFunctions.h"
# include <algorithm>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp ;
using namespace arma ;

//' title The Gamma Distribution
//' description Random generation from the Gamma distribution.
//' param shape Shape parameter.
//' param rate Rate parameter.
//' return Sample from Gamma(shape, rate).
double rGamma(double shape, double rate) {
  // Arguments that cannot describe a Gamma distribution are reported here, with
  // the values, instead of by armadillo (whose message names neither the
  // function nor the values) or, for a zero rate, silently as an infinite draw.
  if(!(shape > 0.0) || !std::isfinite(shape)) {
    Rcpp::stop("rGamma: the shape must be positive and finite (shape = %g, rate = %g).", shape, rate);
  }
  if(!(rate > 0.0) || !std::isfinite(rate)) {
    Rcpp::stop(
      "rGamma: the rate must be positive and finite (shape = %g, rate = %g). A rate of this kind comes from a "
      "normalising constant or a weight that has underflowed or overflowed; see the notes on the mass prior in "
      "?mdiPrior.", shape, rate);
  }
  // R's own Gamma generator, driven by R's uniform stream, so that set.seed()
  // gives the same draws on every platform and a draw is a function of the full
  // random stream. arma::randg would, under RcppArmadillo, seed a fresh
  // std::mt19937_64 from a single 31-bit integer at each call and then use
  // std::gamma_distribution, whose algorithm differs between standard libraries.
  const double x = R::rgamma(shape, 1.0 / rate);
  // A draw that overflows would feed Inf into the next conditional. Stopping is
  // safer than clamping, which would leave the weights at the floor below and
  // make them independent of the component counts without any error.
  if(!std::isfinite(x)) {
    Rcpp::stop("rGamma: the draw overflowed (shape = %g, rate = %g).", shape, rate);
  }
  // Gamma draws with small shape can underflow to exactly zero, which breaks
  // any subsequent log(). Floor at the smallest positive normal double.
  return std::max(x, std::numeric_limits<double>::min());
};

double rLogUniform(double lower, double upper) {
  if(!(lower > 0.0) || !(upper > lower) || !std::isfinite(upper)) {
    Rcpp::stop("rLogUniform: need 0 < lower < upper < Inf (lower = %g, upper = %g).", lower, upper);
  }
  const double u = arma::randu();
  return std::exp(std::log(lower) + u * (std::log(upper) - std::log(lower)));
};

double rTruncatedGamma(double shape, double rate, double lower, double upper) {
  if(!(lower > 0.0) || !(upper > lower) || !std::isfinite(upper)) {
    Rcpp::stop("rTruncatedGamma: need 0 < lower < upper < Inf (lower = %g, upper = %g).", lower, upper);
  }
  if(!(shape >= 0.0) || !std::isfinite(shape) || !std::isfinite(rate)) {
    Rcpp::stop("rTruncatedGamma: invalid shape or rate (shape = %g, rate = %g).", shape, rate);
  }
  if(shape == 0.0 && rate <= 0.0) {
    return rLogUniform(lower, upper);
  }
  const double u = arma::randu();
  if(rate <= 0.0) {
    // Density proportional to x^(shape - 1): invert x^shape
    const double a = std::pow(lower, shape), b = std::pow(upper, shape);
    return std::min(std::max(std::pow(a + u * (b - a), 1.0 / shape), lower), upper);
  }
  if(shape == 0.0) {
    // A limit of the Gamma family: density proportional to exp(-rate x) / x
    // has no closed-form inverse, so use a log-uniform proposal with a
    // rejection step on exp(-rate x).
    for(int it = 0; it < 10000; it++) {
      const double x = rLogUniform(lower, upper);
      if(arma::randu() < std::exp(-rate * (x - lower))) {
        return x;
      }
    }
    return lower;
  }
  const double scale = 1.0 / rate;
  const double F_lo = R::pgamma(lower, shape, scale, 1, 0);
  const double F_hi = R::pgamma(upper, shape, scale, 1, 0);
  if(!(F_hi > F_lo)) {
    // The interval holds no mass in double precision. All the mass is either
    // below the lower end or above the upper end, so the truncated draw
    // sits at the nearer end.
    return (F_lo >= 0.5) ? lower : upper;
  }
  const double x = R::qgamma(F_lo + u * (F_hi - F_lo), shape, scale, 1, 0);
  return std::min(std::max(x, lower), upper);
};

//' title The Gamma Distribution
//' description Random generation from the Gamma distribution.
//' param N Number of samples to draw.
//' param shape Shape parameter.
//' param rate Rate parameter.
//' return N samples from Gamma(shape, rate).
arma::vec rGamma(uword N, double shape, double rate) {
  // N draws of the scalar version, with its argument checks and its floor at the
  // smallest positive normal double (a shape below about 0.01 otherwise gives
  // draws of exactly zero, and log(0) downstream)
  arma::vec out(N);
  for(uword i = 0; i < N; i++) {
    out(i) = rGamma(shape, rate);
  }
  return out;
};

//' title The Beta Distribution
//' description Random generation from the Beta distribution.
//' See https://en.wikipedia.org/wiki/Beta_distribution#Related_distributions.
//' Samples from a Beta distribution based using two independent gamma
//' distributions.
//' param a Shape parameter.
//' param b Shape parameter.
//' return Sample from Beta(a, b).
double rBeta(double a, double b) {
  // Both Gamma draws are floored at the smallest positive normal double, so the
  // ratio is always defined
  const double X = rGamma(a, 1.0);
  const double Y = rGamma(b, 1.0);
  return X / (X + Y);
};

//' title The Beta Distribution
//' description Random generation from the Beta distribution.
//' See https://en.wikipedia.org/wiki/Beta_distribution#Related_distributions.
//' Samples from a Beta distribution based using two independent gamma
//' distributions.
//' param n The number of samples to draw.
//' param a Shape parameter.
//' param b Shape parameter.
//' return Sample from Beta(a, b).
arma::vec rBeta(arma::uword n, double a, double b) {
  const arma::vec X = rGamma(n, a, 1.0);
  const arma::vec Y = rGamma(n, b, 1.0);
  return X / (X + Y);
};

double logSumExp(const arma::vec& x) {
  const double m = x.max();
  if(!std::isfinite(m)) {
    return m;
  }
  return m + std::log(arma::accu(arma::exp(x - m)));
}

arma::uword lastPositiveIndex(const arma::vec& probs) {
  for(arma::uword i = probs.n_elem; i-- > 0;) {
    if(probs(i) > 0.0) {
      return i;
    }
  }
  return probs.n_elem - 1;
}

arma::uword sampleCategorical(const arma::vec& probs) {
  const double u = arma::randu();
  double cumulative = 0.0;
  for(arma::uword i = 0; i + 1 < probs.n_elem; i++) {
    cumulative += probs(i);
    if(u < cumulative) {
      return i;
    }
  }
  // u is at or above the sum of all but the last probability. That selects the
  // last entry, unless rounding left the sum of the probabilities below u and the
  // last entries are zero; an entry with probability zero is never returned.
  return lastPositiveIndex(probs);
}

arma::vec categoricalCumulative(const arma::vec& probs) {
  // The same additions, in the same order, as the scan in sampleCategorical(),
  // so that sampleCategoricalCumulative() returns the same index for the same u
  arma::vec cumulative(probs.n_elem);
  double total = 0.0;
  for(arma::uword i = 0; i < probs.n_elem; i++) {
    total += probs(i);
    cumulative(i) = total;
  }
  return cumulative;
}

arma::uword sampleCategoricalCumulative(const arma::vec& cumulative, arma::uword last_positive) {
  const double u = arma::randu();
  const arma::uword n = cumulative.n_elem;
  if(n < 2) {
    return 0;
  }
  // The first i < n - 1 with u < cumulative(i), as in the scan of
  // sampleCategorical(), by binary search on the non-decreasing sums
  const double* first = cumulative.memptr();
  const double* last = first + (n - 1);
  const double* found = std::upper_bound(first, last, u);
  if(found != last) {
    return (arma::uword) (found - first);
  }
  return last_positive;
}

// Compute mean robustly with missing values
arma::vec sampleMeanRobust(const arma::mat& X) {
  arma::uword P = X.n_cols;
  arma::vec means(P);
  
  for(arma::uword p = 0; p < P; p++) {
    arma::vec col_data = X.col(p);
    arma::uvec finite_indices = arma::find_finite(col_data);
    
    if(finite_indices.n_elem > 0) {
      means(p) = arma::mean(col_data.elem(finite_indices));
    } else {
      means(p) = 0.0; // Default if all missing
    }
  }
  
  return means;
}

// Covariance from pairwise-complete observations. This is used only to set
// data-driven hyperparameters, so an approximation that tolerates any pattern
// of missingness is what is wanted. The pairwise estimate need not be positive
// semi-definite, so negative eigenvalues are lifted to a small positive floor.
// Columns with fewer than two finite values receive unit variance.
arma::mat computeCovarianceRobust(const arma::mat& X) {
  const arma::uword P = X.n_cols;
  arma::mat S(P, P, arma::fill::zeros);
  arma::vec means = sampleMeanRobust(X);
  
  for(arma::uword p = 0; p < P; p++) {
    for(arma::uword q = p; q < P; q++) {
      double total = 0.0;
      arma::uword n_pair = 0;
      for(arma::uword n = 0; n < X.n_rows; n++) {
        if(std::isfinite(X(n, p)) && std::isfinite(X(n, q))) {
          total += (X(n, p) - means(p)) * (X(n, q) - means(q));
          n_pair++;
        }
      }
      if(n_pair > 1) {
        S(p, q) = total / (double) (n_pair - 1);
      } else if(p == q) {
        S(p, q) = 1.0;
      }
      S(q, p) = S(p, q);
    }
  }
  
  arma::vec eigval;
  arma::mat eigvec;
  if(arma::eig_sym(eigval, eigvec, S)) {
    const double floor_value = std::max(1e-8, 1e-6 * eigval.max());
    if(eigval.min() < floor_value) {
      eigval = arma::clamp(eigval, floor_value, arma::datum::inf);
      S = eigvec * arma::diagmat(eigval) * eigvec.t();
      S = 0.5 * (S + S.t());
    }
  }
  return S;
}

// Lower Cholesky factor of a covariance matrix. If the matrix is numerically
// indefinite a multiple of the identity is added, growing geometrically, until
// the factorisation succeeds.
arma::mat cholLowerRobust(const arma::mat& S) {
  arma::mat A = 0.5 * (S + S.t()), Lower;
  if(arma::chol(Lower, A, "lower")) {
    return Lower;
  }
  double jitter = 1e-10 * std::max(arma::trace(A) / (double) A.n_rows, 1e-12);
  for(int attempt = 0; attempt < 12; attempt++) {
    arma::mat B = A;
    B.diag() += jitter;
    if(arma::chol(Lower, B, "lower")) {
      return Lower;
    }
    jitter *= 10.0;
  }
  Rcpp::stop("Covariance matrix is not positive definite and could not be repaired.");
  return Lower;
}

// Inverse-Wishart draw with scale matrix Psi and df degrees of freedom (mean
// Psi / (df - P - 1)), by the Bartlett decomposition: if Psi = L L' and B is lower
// triangular with B(i, i)^2 ~ chi-squared(df - i) (i = 0, ..., P - 1) and
// B(i, j) ~ N(0, 1) below the diagonal, then L^{-T} B B' L^{-1} is Wishart(Psi^{-1},
// df) and its inverse, Y' Y with Y = B^{-1} L', is inverse-Wishart(Psi, df). The
// chi-squared draws use R's generator; armadillo's iwishrnd draws them with
// std::chi_squared_distribution, from an engine seeded with one 31-bit integer per
// call. Valid for any real df > P - 1 (armadillo's generator truncates a
// non-integer df that is below P).
arma::mat rInvWishart(const arma::mat& scale, double df) {
  const arma::uword P = scale.n_rows;
  if(scale.n_cols != P) {
    Rcpp::stop("rInvWishart: the scale matrix must be square.");
  }
  if(!std::isfinite(df) || !(df > (double) P - 1.0)) {
    Rcpp::stop("rInvWishart: the degrees of freedom must exceed P - 1 (df = %g, P = %d).", df, (int) P);
  }
  const arma::mat Lower = cholLowerRobust(scale);
  arma::mat B(P, P, arma::fill::zeros);
  // chi^2_k = 2 Gamma(k / 2, 1); rGamma() floors the draw at DBL_MIN, and R's
  // rchisq(k) is rgamma(k / 2, scale = 2), so the random numbers used are the same
  for(arma::uword i = 0; i < P; i++) {
    B(i, i) = std::sqrt(2.0 * rGamma(0.5 * (df - (double) i), 1.0));
  }
  for(arma::uword j = 0; j + 1 < P; j++) {
    for(arma::uword i = j + 1; i < P; i++) {
      B(i, j) = arma::randn();
    }
  }
  // Y = B^{-1} Lower^T by forward substitution. With df just above P - 1 a
  // diagonal entry of B can be tiny; arma::solve() then substitutes an
  // approximate (pseudo-inverse) solution, which is a draw from the wrong law.
  const arma::mat Lt = Lower.t();
  arma::mat Y(P, P);
  for(arma::uword c = 0; c < P; c++) {
    for(arma::uword i = 0; i < P; i++) {
      double acc = Lt(i, c);
      for(arma::uword k = 0; k < i; k++) {
        acc -= B(i, k) * Y(k, c);
      }
      Y(i, c) = acc / B(i, i);
    }
  }
  const arma::mat out = Y.t() * Y;
  return 0.5 * (out + out.t());
}

// Draw from N(mean, cov) via Cholesky.
arma::vec rmvnormChol(const arma::vec& mean, const arma::mat& cov) {
  arma::mat Lower = cholLowerRobust(cov);
  return mean + Lower * arma::randn<arma::vec>(mean.n_elem);
}

// Conditional distribution of the entries `miss` of a N(mu, Sigma) vector given 
// the entries `obs`. Also returns the squared Mahalanobis distance of x_obs 
// from mu_obs (needed for the multivariate t conditional).
void conditionalMVN(
    const arma::vec& mu,
    const arma::mat& Sigma,
    const arma::uvec& obs,
    const arma::uvec& miss,
    const arma::vec& x_obs,
    arma::vec& cond_mean,
    arma::mat& cond_cov,
    double& mahalanobis_obs
) {
  if(obs.n_elem == 0) {
    cond_mean = mu.elem(miss);
    cond_cov = Sigma.submat(miss, miss);
    mahalanobis_obs = 0.0;
    return;
  }
  arma::mat S_oo = Sigma.submat(obs, obs), S_mo = Sigma.submat(miss, obs);
  arma::mat Lower = cholLowerRobust(S_oo);
  arma::vec diff = x_obs - mu.elem(obs);
  arma::vec z = arma::solve(arma::trimatl(Lower), diff);
  mahalanobis_obs = arma::dot(z, z);
  arma::mat B = arma::solve(arma::trimatl(Lower), S_mo.t());     // L^{-1} S_om
  cond_mean = mu.elem(miss) + B.t() * z;
  cond_cov = Sigma.submat(miss, miss) - B.t() * B;
  cond_cov = 0.5 * (cond_cov + cond_cov.t());
}

// title Calculate sample covariance
// description Returns the unnormalised sample covariance. Required as
// arma::cov() does not work for singletons.
// param data Data in matrix format
// param sample_mean Sample mean for data
// param n The number of samples in data
// param n_col The number of columns in data
// return One of the parameters required to calculate the posterior of the
//  Multivariate normal with uknown mean and covariance (the unnormalised
//  sample covariance).
arma::mat calcSampleCov(const arma::mat& data,
                        const arma::vec& sample_mean,
                        arma::uword N,
                        arma::uword P
) {
  
  mat sample_covariance = zeros<mat>(P, P);
  
  // If n > 0 (as this would crash for empty clusters), and for n = 1 the
  // sample covariance is 0
  if(N > 1){
    // Make explicit copy before centering
    arma::mat centered_data = data;
    centered_data.each_row() -= sample_mean.t();
    sample_covariance = centered_data.t() * centered_data;
    // sample_covariance = ((double) N - 1.0) * cov(data);
  }
  return sample_covariance;
};

double logChoose(double n, double k) {
  if(k < 0.0 || k > n) {
    return -arma::datum::inf;
  }
  return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}
