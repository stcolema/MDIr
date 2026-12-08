// mdiPartition.cpp
// =============================================================================
# include "mdiPartition.h"
# include "genericFunctions.h"

using namespace arma ;

namespace {

// Number of views above which the O(3^L) tables are refused (3^16 ~ 4.3e7).
const uword MAX_VIEWS = 16;

inline uword lowBit(uword x) {
  return x & (~x + 1);
}

// Index of the highest set bit of x (x > 0)
inline uword highIndex(uword x) {
  uword h = 0;
  while((x >> (h + 1)) != 0) {
    h++;
  }
  return h;
}

void checkNumberOfViews(uword L) {
  if(L == 0 || L > MAX_VIEWS) {
    Rcpp::stop("mdiPartitionSum: the number of views must be between 1 and %d.", (int) MAX_VIEWS);
  }
}

// Fills K_min[X], the smallest number of components over the views in X
// (w.n_rows for the empty set), and the index of the highest view in X.
void subsetTables(
    const arma::mat& w,
    const arma::uvec& K,
    std::vector<uword>& K_min,
    std::vector<uword>& high
) {
  const uword L = w.n_cols, n_sets = (uword) 1 << L;
  K_min.assign(n_sets, (uword) w.n_rows);
  high.assign(n_sets, 0);
  for(uword X = 1; X < n_sets; X++) {
    const uword h = highIndex(X);
    high[X] = h;
    K_min[X] = std::min(K_min[X ^ ((uword) 1 << h)], (uword) K(h));
  }
}

// s_X: sum over the components present in every view of X of the product of
// their weights. The products are built by adding the views of X in increasing
// order, the same order as a direct loop over the views.
void weightProductSums(
    const arma::mat& w,
    const std::vector<uword>& K_min,
    const std::vector<uword>& high,
    std::vector<double>& s
) {
  const uword L = w.n_cols, n_sets = (uword) 1 << L;
  s.assign(n_sets, 0.0);
  std::vector<double> prod_w(n_sets, 1.0);
  for(uword k = 0; k < w.n_rows; k++) {
    for(uword X = 1; X < n_sets; X++) {
      const uword h = high[X];
      prod_w[X] = prod_w[X ^ ((uword) 1 << h)] * w(k, h);
      if(k < K_min[X]) {
        s[X] += prod_w[X];
      }
    }
  }
}

// G_X: sum over the set partitions of X of prod_{B} C_B s_B. G[full] is Z.
void setPartitionSums(
    const std::vector<double>& C,
    const std::vector<double>& s,
    std::vector<double>& G
) {
  const uword n_sets = C.size();
  std::vector<double> Cs(n_sets);
  for(uword X = 0; X < n_sets; X++) {
    Cs[X] = C[X] * s[X];
  }
  G.assign(n_sets, 0.0);
  G[0] = 1.0;
  for(uword X = 1; X < n_sets; X++) {
    const uword low = lowBit(X), rest = X ^ low;
    double g = 0.0;
    uword sub = rest;
    while(true) {
      const uword A = sub | low;
      g += Cs[A] * G[X ^ A];
      if(sub == 0) break;
      sub = (sub - 1) & rest;
    }
    G[X] = g;
  }
}

}

std::vector<double> mdiConnectedSums(const arma::mat& phi) {
  const uword L = phi.n_cols;
  checkNumberOfViews(L);
  const uword n_sets = (uword) 1 << L;

  std::vector<double> P(n_sets, 1.0), C(n_sets, 0.0);

  // P_X: product of (1 + phi) over the pairs within X
  for(uword X = 1; X < n_sets; X++) {
    const uword low = lowBit(X), rest = X ^ low;
    uword l = 0;
    while(((uword) 1 << l) != low) { l++; }
    double p = P[rest];
    for(uword m = l + 1; m < L; m++) {
      if(rest & ((uword) 1 << m)) {
        p *= (1.0 + phi(l, m));
      }
    }
    P[X] = p;
  }

  // C_X (connected spanning edge sets). Proper subsets always have smaller
  // numeric value, so a forward pass works.
  for(uword X = 1; X < n_sets; X++) {
    const uword low = lowBit(X), rest = X ^ low;
    double c = P[X];

    // Enumerate A = low | sub for every sub of rest
    uword sub = rest;
    while(true) {
      const uword A = sub | low;
      if(A != X) {
        c -= C[A] * P[X ^ A];
      }
      if(sub == 0) break;
      sub = (sub - 1) & rest;
    }
    C[X] = c;
  }
  return C;
}

bool mdiConnectedSumsFinite(const std::vector<double>& C) {
  for(uword X = 0; X < C.size(); X++) {
    if(!std::isfinite(C[X])) {
      return false;
    }
  }
  return true;
}

void mdiStopOverflow(const arma::mat& phi, const char* quantity, double value) {
  const uword L = phi.n_cols;
  double max_phi = 0.0, log_product = 0.0;
  for(uword l = 0; l + 1 < L; l++) {
    for(uword m = l + 1; m < L; m++) {
      max_phi = std::max(max_phi, phi(l, m));
      log_product += std::log1p(phi(l, m));
    }
  }
  Rcpp::stop(
    "The MDI normalising constant overflowed double precision: %s is %g, with %d views and a largest phi of %g. "
    "The normalising constant grows like the product of (1 + phi) over the %d pairs of views, whose log is %.1f "
    "here, and a double overflows once its log exceeds about 709.8 (for example 16 views with every phi near 370, "
    "or 12 views with every phi near 5e4). The cause is the number of views together with the size of phi, not the "
    "mass prior. Use fewer views, or a prior on phi with less probability on large values (a smaller phi_shape or "
    "a larger phi_rate in mdiPrior()); see ?mdiPrior.",
    quantity, value, (int) L, max_phi, (int) (L * (L - 1) / 2), log_product);
}

double mdiPartitionSumFromC(
    const arma::mat& w,
    const arma::uvec& K,
    const std::vector<double>& C
) {
  const uword L = w.n_cols;
  checkNumberOfViews(L);
  if(C.size() != ((uword) 1 << L)) {
    Rcpp::stop("mdiPartitionSum: the connected sums do not match the number of views.");
  }
  std::vector<uword> K_min, high;
  std::vector<double> s, G;
  subsetTables(w, K, K_min, high);
  weightProductSums(w, K_min, high, s);
  setPartitionSums(C, s, G);
  return G[((uword) 1 << L) - 1];
}

double mdiPartitionSum(
    const arma::mat& w,
    const arma::uvec& K,
    const arma::mat& phi
) {
  checkNumberOfViews(w.n_cols);
  return mdiPartitionSumFromC(w, K, mdiConnectedSums(phi));
}

namespace {

// The tables that every rate of every view shares: K_min and high (subsetTables())
// and the set-partition sums G (setPartitionSums(); G[full] is Z). They depend on
// the weights and the connected sums, not on the view whose rates are wanted.
struct partitionTables {
  std::vector<uword> K_min, high;
  std::vector<double> G;
};

void buildPartitionTables(
    const arma::mat& w,
    const arma::uvec& K,
    const std::vector<double>& C,
    partitionTables& tables
) {
  std::vector<double> s;
  subsetTables(w, K, tables.K_min, tables.high);
  weightProductSums(w, tables.K_min, tables.high, s);
  setPartitionSums(C, s, tables.G);
}

arma::vec weightRatesFromTables(
    const arma::mat& w,
    const arma::uvec& K,
    const std::vector<double>& C,
    const partitionTables& tables,
    arma::uword lstar
) {
  const uword L = w.n_cols;
  const uword n_sets = (uword) 1 << L, full = n_sets - 1, lbit = (uword) 1 << lstar;
  const uword rest_mask = full ^ lbit;
  const std::vector<uword>& K_min = tables.K_min;
  const std::vector<uword>& high = tables.high;
  const std::vector<double>& G = tables.G;

  // Z is linear in w(kstar, lstar). Collecting the terms by the block B of the
  // set partition that holds lstar gives
  //   dZ / dw(k, lstar) = sum_B C_B prod_{j in B \ lstar} w(k, j) G[full \ B],
  // over the blocks B in which every other view has more than k components.
  // G[full \ B] does not involve view lstar.
  arma::vec rates(K(lstar), arma::fill::zeros);
  std::vector<double> prod_w(n_sets, 1.0);
  for(uword k = 0; k < K(lstar); k++) {
    for(uword X = 1; X < n_sets; X++) {
      if(X & lbit) {
        continue;
      }
      const uword h = high[X];
      prod_w[X] = prod_w[X ^ ((uword) 1 << h)] * w(k, h);
    }
    double total = 0.0;
    uword sub = rest_mask;
    while(true) {
      if(k < K_min[sub]) {
        const uword B = sub | lbit;
        total += C[B] * prod_w[sub] * G[full ^ B];
      }
      if(sub == 0) break;
      sub = (sub - 1) & rest_mask;
    }
    rates(k) = total;
  }
  return rates;
}

}

arma::vec mdiWeightRates(
    const arma::mat& w,
    const arma::uvec& K,
    const std::vector<double>& C,
    arma::uword lstar
) {
  const uword L = w.n_cols;
  checkNumberOfViews(L);
  if(C.size() != ((uword) 1 << L)) {
    Rcpp::stop("mdiWeightRates: the connected sums do not match the number of views.");
  }
  partitionTables tables;
  buildPartitionTables(w, K, C, tables);
  return weightRatesFromTables(w, K, C, tables, lstar);
}

double mdiSwapLogRatio(
    const arma::umat& labels,
    const arma::mat& phi,
    const arma::mat& w,
    const arma::uvec& K,
    const std::vector<double>& C,
    double v,
    arma::uword lstar,
    arma::uword k,
    arma::uword kprime,
    double Z_current,
    double& Z_swapped
) {
  const uword N = labels.n_rows, L = labels.n_cols;

  double log_phi_term = 0.0;
  for(uword m = 0; m < L; m++) {
    if(m == lstar) {
      continue;
    }
    uword agree = 0, agree_swapped = 0;
    for(uword n = 0; n < N; n++) {
      const uword c_l = labels(n, lstar), c_m = labels(n, m);
      const uword c_l_swapped = (c_l == k) ? kprime : ((c_l == kprime) ? k : c_l);
      agree += (c_l == c_m) ? 1 : 0;
      agree_swapped += (c_l_swapped == c_m) ? 1 : 0;
    }
    log_phi_term += std::log1p(phi(m, lstar)) * ((double) agree_swapped - (double) agree);
  }

  arma::mat w_swapped = w;
  std::swap(w_swapped(k, lstar), w_swapped(kprime, lstar));
  Z_swapped = mdiPartitionSumFromC(w_swapped, K, C);
  return log_phi_term - v * (Z_swapped - Z_current);
}

double mdiWeightRate(
    const arma::mat& w,
    const arma::uvec& K,
    const arma::mat& phi,
    arma::uword lstar,
    arma::uword kstar
) {
  arma::mat w_unit = w;
  w_unit.col(lstar).zeros();
  w_unit(kstar, lstar) = 1.0;
  return mdiPartitionSum(w_unit, K, phi);
}

double mdiPhiRate(
    const arma::mat& w,
    const arma::uvec& K,
    const arma::mat& phi,
    arma::uword l,
    arma::uword m
) {
  const uword L = w.n_cols;

  // Merged problem: the merged view sits in position 0
  arma::mat w_merged(w.n_rows, L - 1, arma::fill::zeros);
  arma::mat phi_merged(L - 1, L - 1, arma::fill::zeros);
  arma::uvec K_merged(L - 1);

  const uword K_lm = std::min((uword) K(l), (uword) K(m));
  for(uword k = 0; k < K_lm; k++) {
    w_merged(k, 0) = w(k, l) * w(k, m);
  }
  K_merged(0) = K_lm;

  std::vector<uword> others;
  for(uword j = 0; j < L; j++) {
    if(j != l && j != m) {
      others.push_back(j);
    }
  }
  for(uword a = 0; a < others.size(); a++) {
    const uword j = others[a];
    w_merged.col(a + 1) = w.col(j);
    K_merged(a + 1) = K(j);
    const double up = (1.0 + phi(l, j)) * (1.0 + phi(m, j)) - 1.0;
    phi_merged(0, a + 1) = up;
    phi_merged(a + 1, 0) = up;
    for(uword b = a + 1; b < others.size(); b++) {
      phi_merged(a + 1, b + 1) = phi(j, others[b]);
      phi_merged(b + 1, a + 1) = phi(j, others[b]);
    }
  }
  return mdiPartitionSum(w_merged, K_merged, phi_merged);
}

void mdiPhiLinearCoefficients(
    const arma::mat& w,
    const arma::uvec& K,
    const arma::mat& phi,
    arma::uword l,
    arma::uword m,
    double Z,
    double& A,
    double& B
) {
  // The relative error of A = Z - phi B is about c eps Z / A, where c (about 10)
  // reflects the rounding already in Z and B. Above this Z / A it could exceed
  // about 1e-12 (measured: at most 7e-13 for Z / A <= 1e3, 1.2e-11 for Z / A up to
  // 1e4, L = 2 to 10), and A is computed directly.
  const double kMaxZOverA = 1e3;
  const double phi_lm = phi(l, m);
  B = mdiPhiRate(w, K, phi, l, m);
  A = Z - phi_lm * B;
  if(!(A > 0.0) || A < (Z / (1.0 + phi_lm)) * (1.0 - 1e-8) || Z > kMaxZOverA * A) {
    arma::mat phi_zero = phi;
    phi_zero(l, m) = 0.0;
    phi_zero(m, l) = 0.0;
    A = mdiPartitionSum(w, K, phi_zero);
  }
}

// === Marginal likelihood of an item and its class probabilities ==============

namespace {

// Below this largest entry, a column scaled by its largest log-likelihood is
// computed again on the log scale (see scaledColumn())
const double kDirectScaleFloor = 1e-200;

// Fills column j of G with w(., l) * exp(log_g(., l)) divided by its largest entry
// and returns the log of that entry, or -Inf if no entry is positive (+Inf if a
// log-likelihood is +Inf). Entries with w = 0, log g = -Inf or log g = NaN are 0.
// The column is first scaled by the largest log-likelihood alone, which needs no
// log of the weights; only if its largest entry is then below kDirectScaleFloor
// (a tiny weight on the best-fitting component) is it computed on the log scale.
// On the direct route, entries that underflow are more than 1e-108 times the
// largest, so the result is the same to rounding.
double scaledColumn(
    const arma::mat& w,
    const arma::mat& log_g,
    uword l,
    uword K_l,
    arma::mat& G,
    uword j
) {
  double m_g = -arma::datum::inf;
  for(uword k = 0; k < K_l; k++) {
    if(w(k, l) > 0.0 && log_g(k, l) > m_g) {
      m_g = log_g(k, l);
    }
  }
  if(!std::isfinite(m_g)) {
    return m_g;
  }
  double top = 0.0;
  for(uword k = 0; k < K_l; k++) {
    if(w(k, l) > 0.0 && log_g(k, l) > -arma::datum::inf) {
      G(k, j) = w(k, l) * std::exp(log_g(k, l) - m_g);
      top = std::max(top, G(k, j));
    } else {
      G(k, j) = 0.0;
    }
  }
  if(top >= kDirectScaleFloor) {
    for(uword k = 0; k < K_l; k++) {
      G(k, j) /= top;
    }
    return m_g + std::log(top);
  }
  double m = -arma::datum::inf;
  for(uword k = 0; k < K_l; k++) {
    if(w(k, l) > 0.0 && log_g(k, l) > -arma::datum::inf) {
      m = std::max(m, std::log(w(k, l)) + log_g(k, l));
    }
  }
  for(uword k = 0; k < K_l; k++) {
    if(w(k, l) > 0.0 && log_g(k, l) > -arma::datum::inf) {
      G(k, j) = std::exp(std::log(w(k, l)) + log_g(k, l) - m);
    }
  }
  return m;
}

// w * g with each view's column divided by its largest entry (scaledColumn()), so
// a tiny weight on the best-fitting component cannot make the whole column
// underflow. Returns false if a view has no positive finite entry. A NaN weight,
// or a NaN log-likelihood of a component with positive weight, makes G and shift
// NaN, so that it shows in the result. The summed log rescaling is returned in
// shift.
bool scaledWeights(
    const arma::mat& w,
    const arma::uvec& K,
    const arma::mat& log_g,
    arma::mat& G,
    double& shift
) {
  const uword L = w.n_cols;
  G.zeros(w.n_rows, L);
  shift = 0.0;
  for(uword l = 0; l < L; l++) {
    for(uword k = 0; k < K(l); k++) {
      if(std::isnan(w(k, l)) || (w(k, l) > 0.0 && std::isnan(log_g(k, l)))) {
        G.fill(arma::datum::nan);
        shift = arma::datum::nan;
        return true;
      }
    }
    const double m = scaledColumn(w, log_g, l, K(l), G, l);
    if(!std::isfinite(m)) {
      return false;
    }
    shift += m;
  }
  return true;
}

}

double mdiLogNumerator(
    const arma::mat& w,
    const arma::uvec& K,
    const std::vector<double>& C,
    const arma::mat& log_g
) {
  arma::mat G;
  double shift = 0.0;
  if(!scaledWeights(w, K, log_g, G, shift)) {
    return -arma::datum::inf;
  }
  return std::log(mdiPartitionSumFromC(G, K, C)) + shift;
}

arma::mat mdiClassProbabilities(
    const arma::mat& w,
    const arma::uvec& K,
    const std::vector<double>& C,
    const arma::mat& log_g,
    double& log_numerator
) {
  const uword L = w.n_cols;
  arma::mat probs(w.n_rows, L, arma::fill::zeros);
  arma::mat G;
  double shift = 0.0;
  if(!scaledWeights(w, K, log_g, G, shift)) {
    log_numerator = -arma::datum::inf;
    return probs;
  }
  checkNumberOfViews(L);
  if(C.size() != ((uword) 1 << L)) {
    Rcpp::stop("mdiClassProbabilities: the connected sums do not match the number of views.");
  }
  // The subset tables and the set-partition sums do not depend on the view, so
  // they are built once for all views (G[full] is Z(w * g))
  partitionTables tables;
  buildPartitionTables(G, K, C, tables);
  const double Z_G = tables.G[((uword) 1 << L) - 1];
  log_numerator = std::log(Z_G) + shift;
  for(uword l = 0; l < L; l++) {
    const arma::vec rates = weightRatesFromTables(G, K, C, tables, l);
    for(uword k = 0; k < K(l); k++) {
      probs(k, l) = G(k, l) * rates(k) / Z_G;
    }
  }
  return probs;
}

// === Collapsed conditional of a phi ==========================================

namespace {

inline double logAddExp(double a, double b) {
  if(a == -arma::datum::inf) return b;
  if(b == -arma::datum::inf) return a;
  const double m = std::max(a, b);
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

}

double mdiLogPhiConditional(
    double u,
    double N_lm,
    double N,
    double A,
    double B,
    double shape,
    double rate
) {
  const double phi = std::exp(u);
  const double log_Z = logAddExp(std::log(A), std::log(B) + u);
  return shape * u - rate * phi + N_lm * std::log1p(phi) - N * log_Z;
}

double mdiSamplePhiSlice(
    double phi,
    double N_lm,
    double N,
    double A,
    double B,
    double shape,
    double rate
) {
  const double width = 1.0;
  const int max_steps = 50, max_shrink = 200;
  auto f = [&](double u) { return mdiLogPhiConditional(u, N_lm, N, A, B, shape, rate); };

  const double u0 = std::log(phi);
  const double log_level = f(u0) + std::log(arma::randu());

  // Stepping out (Neal, 2003, Figure 3)
  double left = u0 - width * arma::randu(), right = left + width;
  int j = (int) std::floor(max_steps * arma::randu());
  int k = (max_steps - 1) - j;
  while(j > 0 && f(left) > log_level) {
    left -= width;
    j--;
  }
  while(k > 0 && f(right) > log_level) {
    right += width;
    k--;
  }

  // Shrinkage (Neal, 2003, Figure 5)
  for(int i = 0; i < max_shrink; i++) {
    const double u1 = left + arma::randu() * (right - left);
    if(f(u1) > log_level) {
      return std::exp(u1);
    }
    if(u1 < u0) {
      left = u1;
    } else {
      right = u1;
    }
  }
  return phi;
}


// === Exact joint draw of the labels of one item across views ================

std::vector< std::vector<double> > mdiSuffixConnectedSums(const arma::mat& phi) {
  const uword L = phi.n_cols;
  std::vector< std::vector<double> > out(L);
  for(uword t = 0; t < L; t++) {
    if(L - t == 1) {
      out[t] = std::vector<double>{0.0, 1.0};
    } else {
      out[t] = mdiConnectedSums(phi.submat(t, t, L - 1, L - 1));
    }
  }
  return out;
}

arma::uvec mdiSampleJointLabels(
    arma::mat G,
    const arma::uvec& K,
    const arma::mat& phi,
    const std::vector< std::vector<double> >& suffix_C
) {
  const uword L = G.n_cols;
  arma::uvec out(L);

  // The scale of a column does not change the conditional
  for(uword l = 0; l < L; l++) {
    const double m = G.col(l).max();
    if(!(m > 0.0) || !std::isfinite(m)) {
      Rcpp::stop("No component has positive probability for an item in view %d.", (int) l + 1);
    }
    G.col(l) /= m;
  }

  for(uword t = 0; t < L; t++) {
    arma::vec probs(K(t));
    if(L - t == 1) {
      for(uword k = 0; k < K(t); k++) {
        probs(k) = G(k, t);
      }
    } else {
      const arma::mat G_sub = G.cols(t, L - 1);
      const arma::uvec K_sub = K.subvec(t, L - 1);
      const arma::vec rates = mdiWeightRates(G_sub, K_sub, suffix_C[t], 0);
      for(uword k = 0; k < K(t); k++) {
        probs(k) = G(k, t) * rates(k);
      }
    }
    const double total = arma::accu(probs);
    if(!(total > 0.0) || !std::isfinite(total)) {
      Rcpp::stop("Non-finite joint allocation probabilities.");
    }
    const uword c = sampleCategorical(probs / total);
    out(t) = c;
    for(uword j = t + 1; j < L; j++) {
      if(c < K(j)) {
        G(c, j) *= 1.0 + phi(t, j);
      }
    }
  }
  return out;
}

arma::uvec mdiSampleJointBlock(
    const arma::mat& log_g,
    const arma::mat& w,
    const arma::uvec& K,
    const arma::mat& phi,
    const arma::uvec& block,
    const arma::uvec& current,
    const std::vector< std::vector<double> >* suffix_C
) {
  const uword L = w.n_cols, b = block.n_elem;
  std::vector<bool> in_block(L, false);
  for(uword j = 0; j < b; j++) {
    in_block[block(j)] = true;
  }

  arma::mat G(w.n_rows, b, arma::fill::zeros);
  arma::uvec K_block(b);
  arma::mat phi_block(b, b, arma::fill::zeros);
  for(uword j = 0; j < b; j++) {
    const uword l = block(j);
    K_block(j) = K(l);
    // w * g with the column rescaled to a largest entry of 1, as in scaledWeights()
    const double top = scaledColumn(w, log_g, l, K(l), G, j);
    if(!std::isfinite(top)) {
      Rcpp::stop("No component has positive probability for an item in view %d.", (int) l + 1);
    }
    // Views outside the block, held at their current labels
    for(uword m = 0; m < L; m++) {
      if(!in_block[m] && current(m) < K(l)) {
        G(current(m), j) *= 1.0 + phi(l, m);
      }
    }
    for(uword i = 0; i < b; i++) {
      if(i != j) {
        phi_block(j, i) = phi(l, block(i));
      }
    }
  }

  if(suffix_C != nullptr) {
    return mdiSampleJointLabels(G, K_block, phi_block, *suffix_C);
  }
  return mdiSampleJointLabels(G, K_block, phi_block, mdiSuffixConnectedSums(phi_block));
}
