// runMDIWriteToFile.cpp
// =============================================================================
# include "runMDIWriteToFile.h"

using namespace Rcpp ;
using namespace arma ;

// Each saved sample is one binary file holding a vector with layout
//   [ labels (N * L, view by view) | weights (sum(K), view by view) | 
//     mass (L) | phis (L (L - 1) / 2) | complete likelihood | observed likelihood ]
// If a view is semi-supervised, sample s also has the file MDIAllocProbSample<s>.bin:
// for each semi-supervised view in order, the N x W allocation probabilities in
// column-major order, where the first C columns are the C observed classes (which the
// recoding places at components 0, ..., C - 1) and, if K > C, the last is the summed
// probability of the other components (W = C + 1; W = C if K = C). The other
// components are exchangeable, so only their sum is identified (see
// readInSavedSamples()).
void runMDIWriteToFile(
    arma::uword R,
    arma::uword thin,
    arma::field< arma::mat > Y,
    arma::uvec K,
    arma::uvec mixture_types,
    arma::uvec outlier_types,
    arma::umat labels,
    arma::umat fixed,
    arma::field< arma::vec > proposal_windows,
    std::string save_dir,
    arma::vec prior,
    arma::vec density_prior,
    arma::field< arma::vec > time_points,
    bool auto_tune,
    arma::uword n_burn
) {
  
  if(thin < 1) {
    Rcpp::stop("thin must be a positive integer.");
  }
  
  mdi my_mdi(Y, mixture_types, outlier_types, K, labels, fixed, prior, density_prior, time_points);
  // A single view has no phi: its slot is left out so the layout matches the R reader
  const uword L = my_mdi.L, N = my_mdi.N, LC2 = (my_mdi.L > 1) ? my_mdi.LC2 : 0, K_sum = accu(K);
  const std::string gen_filename = save_dir + "/MDIMcmcSample";
  
  for(uword l = 0; l < L; l++) {
    if(mixture_types[l] == 3) {
      my_mdi.mixtures[l]->density_ptr->receiveHyperParametersProposalWindows(proposal_windows[l]);
    }
  }
  
  // The number of observed classes of each semi-supervised view (0 if unsupervised)
  uvec n_observed(L, fill::zeros);
  uword prob_len = 0;
  for(uword l = 0; l < L; l++) {
    const uvec fixed_items = find(fixed.col(l) == 1);
    if(fixed_items.n_elem > 0) {
      const uvec observed = labels.col(l);
      n_observed(l) = unique(observed.elem(fixed_items)).eval().n_elem;
      prob_len += N * (n_observed(l) + (K(l) > n_observed(l) ? 1 : 0));
    }
  }
  const std::string prob_filename = save_dir + "/MDIAllocProbSample";
  vec prob_vec(prob_len);

  vec save_vec(N * L + K_sum + L + LC2 + 2);
  const uword weight_offset = N * L, mass_offset = weight_offset + K_sum, 
    phi_offset = mass_offset + L, likelihood_offset = phi_offset + LC2;
  
  auto save_sample = [&](uword s) {
    uword weight_start = weight_offset;
    for(uword l = 0; l < L; l++) {
      save_vec.subvec(l * N, (l + 1) * N - 1) = conv_to<vec>::from(my_mdi.labels.col(l));
      save_vec.subvec(weight_start, weight_start + K(l) - 1) = my_mdi.w(span(0, K(l) - 1), l);
      weight_start += K(l);
    }
    save_vec.subvec(mass_offset, mass_offset + L - 1) = my_mdi.mass;
    if(LC2 > 0) {
      save_vec.subvec(phi_offset, phi_offset + LC2 - 1) = my_mdi.phis;
    }
    save_vec(likelihood_offset) = my_mdi.complete_likelihood;
    save_vec(likelihood_offset + 1) = my_mdi.observed_likelihood;
    
    const std::string filename = gen_filename + std::to_string(s) + ".bin";
    if(!save_vec.save(filename)) {
      Rcpp::stop("Could not write MCMC sample to '%s'.", filename);
    }

    if(prob_len > 0) {
      uword start = 0;
      for(uword l = 0; l < L; l++) {
        const uword C = n_observed(l);
        if(C == 0) {
          continue;
        }
        const mat& alloc = my_mdi.mixtures[l]->alloc;
        for(uword c = 0; c < C; c++) {
          prob_vec.subvec(start, start + N - 1) = alloc.col(c);
          start += N;
        }
        if(K(l) > C) {
          prob_vec.subvec(start, start + N - 1) = sum(alloc.cols(C, K(l) - 1), 1);
          start += N;
        }
      }
      const std::string prob_file = prob_filename + std::to_string(s) + ".bin";
      if(!prob_vec.save(prob_file)) {
        Rcpp::stop("Could not write allocation probabilities to '%s'.", prob_file);
      }
    }
  };
  
  my_mdi.complete_likelihood = accu(my_mdi.complete_likelihood_vec);
  my_mdi.observed_likelihood = accu(my_mdi.observed_likelihood_vec);
  uword save_ind = 0;
  save_sample(save_ind);
  
  for(uword r = 0; r < R; r++) {
    Rcpp::checkUserInterrupt();
    my_mdi.sweep(r);
    if(auto_tune && r < n_burn) {
      for(uword l = 0; l < L; l++) {
        my_mdi.mixtures[l]->density_ptr->adaptHyperParametersProposalWindows();
      }
    }
    if((r + 1) % thin == 0) {
      save_ind++;
      save_sample(save_ind);
    }
  }
};
