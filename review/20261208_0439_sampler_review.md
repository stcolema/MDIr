# Has this branch made the sampler worse? Review of 6ab4eb9..9eb6227 (2026-12-08)

**Conclusion.** No. The changes leave every update's target distribution as it was,
and the sampler is faster. Three kinds of evidence support this:

- Reading the code: each change to the C++ core is exact or changes only rounding.
- An end-to-end check against an exact posterior: no bias in either build, under two
  priors and six sampler settings.
- The rate of chains stuck in a different mode on the multimodal vignette's problem:
  13 of 60 seeds on both builds.

Confidence: high that no bias was introduced. The exact check would see a bias of
about 0.005 in a posterior probability, and only on a small categorical problem. It
is moderate that mixing is unchanged: 60 seeds per build exclude a change of more
than about 15 percentage points in the stuck rate, not smaller changes. But the
argument in section 1 says that rate cannot change at all.

The stuck chains are a property of the model and of these moves, and they predate
this branch. Section 4 says what that implies.

## 1. What changed in the sampler, and why each change keeps the target

The changes that reach the transition kernel or the initial state (`git diff
6ab4eb9..HEAD -- src`) are listed below. The sweep (`mdi::sweep()`), the set of moves
and their order are unchanged.

| Change | Effect on the law of the chain |
|---|---|
| Gamma draws from `R::rgamma(shape, 1 / rate)` instead of `arma::randg` | Both are exact Gamma samplers with the same parameterisation. Only the random stream changes. The old one reseeded `mt19937_64` from a 31-bit integer at every call. |
| Beta and Dirichlet built from those Gamma draws | Same construction as before. |
| Inverse-Wishart by Bartlett decomposition with forward substitution | Exact for any real df > P - 1. If `Psi = L L'` and `B` is the Bartlett factor, then `L^{-T} B B' L^{-1} ~ W(Psi^{-1}, df)` for any square root `L` of `Psi`, so `Y'Y` with `Y = B^{-1} L'` is IW(`Psi`, df). armadillo's draw was also exact for df >= P, which covers every df the sampler uses (at least P + 2). So the law of the MVN parameter draws is unchanged. The KS tests in `test-numerics-rng.R` confirm it. |
| `sampleCategorical()` returns the last index with positive probability when rounding leaves u above the total | Previously it could return an index of probability zero. This only changes an event that rounding made possible. |
| SMC resampling: the same | Same as above. |
| Collapsed phi update: `A = Z - phi B` instead of a second partition sum | Algebraically identical, because Z is linear in each phi. A is recomputed directly when the subtraction loses accuracy (Z / A > 1e3, or A outside its bounds). The sweep recomputes Z directly after the phi update, before v is drawn. |
| `w * g` rescaled by its largest entry (allocation, joint block, class probabilities) | The scale cancels when the probabilities are normalised. Checked against log-scale enumeration in `test-scaling-underflow.R`. |
| Prior label draws by binary search on the cumulative sums | Each uniform maps to the same index as the linear scan. |
| Vector Gamma draws (initial phi and mass) floored at `DBL_MIN` | Same floor as the scalar draws already had. Changes the initial law only on an event of probability below about 1e-3 for shapes above 0.01. |

The initial labels (`generateInitialLabels()`) changed only in how `NA` is handled.
The default `K_max` changed, but that is a choice of model, and the vignette sets K
explicitly.

So the initial law and every transition kernel are the same in distribution as
before. The law of the whole chain is therefore the same, and so is the probability
of any path event, such as a chain becoming stuck. The empirical checks below test
this argument; they are not the main evidence for it.

## 2. End-to-end check against an exact posterior

Script: `20261208_0439_exact_posterior_check.R`.

**Design.**

- N = 5 items, two categorical views of two binary features, K = 2 per view.
- `p(c | X) ∝ p(c) p(X | c)` over all 1024 joint label configurations.
- `p(X | c)` is the collapsed Dirichlet-categorical likelihood, with the
  concentration `categorical.cpp` uses (the empirical frequencies).
- `p(c)` is the expectation of `prod_n p(c_n | w, phi)` over the prior of mass,
  weights and phi. It is estimated from 4e7 prior draws in 10 batches, with weights
  drawn on the log scale so that nothing underflows. Its Monte Carlo SE is at most
  4e-5 on any probability.
- Targets: 20 co-clustering probabilities, 5 fusion probabilities, E[phi | X] and
  E[mass_1 | X].
- Sampler: 16 independent chains of 40,000 iterations for each setting. The SE comes
  from the spread between chains.

The check covers both priors, `mdiPrior()` and `mass ~ Gamma(2, 2)`. The second
gives small concentrations and weights near underflow. It also covers six settings:

- slice phi update;
- Gibbs phi update;
- `joint_allocation = 2`;
- `split_merge = 2`;
- tempering with `ptLadder(3, 0.3)`;
- all of the last three together.

So it exercises the weights, mass, phi, v, the label swaps, the categorical component
draws, allocation, the joint draw, split-merge and tempering swaps. It does not
exercise the Gaussian or MVN component draws. Those use the same Gamma generator, and
their inverse-Wishart draw is tested separately.

**Results.** There are 324 comparisons per build (2 priors × 6 settings × 27
quantities), with t on 15 degrees of freedom.

| Build | share with abs(t) > 2.13 (nominal 5%) | share with abs(t) > 2.95 (nominal 1%) | mean t | largest error in a probability |
|---|---|---|---|---|
| this branch | 3.7% | 0.9% | -0.03 | 0.006 |
| 6ab4eb9 | 1.5% | 0.3% | -0.02 | 0.005 |

The quantities within a run are correlated, so these shares are descriptive, not
exact tests. Neither build shows a systematic error. Posterior phi is 10.85 against
an exact 10.855 under the default prior, and mass_1 is 1.18 against 1.18 under the
small prior.

## 3. Mixing on the multimodal vignette's problem

The set-up is the tempered run of `mdir-multimodal`: four chains, `ptLadder(4, 0.1)`
and `split_merge = 2`. A seed counts as having a stuck chain if the per-chain means of
the joint log-likelihood differ by more than 5. Such chains also have Rhat above about
1.3.

| Build | 3000 iterations | 6000 iterations |
|---|---|---|
| this branch | 13/60 (95% CI 0.12-0.34) | 5/10 |
| 6ab4eb9 | 13/60 (0.12-0.34) | 3/10 |

The worst Rhat among the reported quantities has a median of 1.101 on both builds at
3000 iterations. At 3000 iterations the 95% interval for the difference between the
builds is -0.15 to 0.15. The first 30 seeds gave 7 against 3 and the next 30 gave 6
against 10, so a split of that size is noise.

Doubling the run length did not lower the rate. With 10 seeds the increase is not
significant: Fisher p = 0.3, pooling builds over seeds 201-210. My earlier statement
that a longer run makes it worse overreached. The vignette and NEWS now say only that
a longer run does not remove it.

**Speed.** One chain of the tempered run takes 1.8 s on this branch against 2.7 s on
6ab4eb9 (1000 iterations); a plain chain takes 0.5 s against 0.8 s (3000 iterations).

A test library installed from the working tree was 2.5 times slower than both. It
had reused stale object files from earlier builds, which R's `make` does not rebuild
when only a header changes. Its draws matched the clean build seed for seed, so the
results obtained with it stand. The untracked objects have been removed from `src/`.

## 4. What this does not settle

- **The stuck mode.** About one tempered run in five has a chain in an aligned split,
  with a higher likelihood and more occupied components, and it does not leave within
  the run. This is the same on both builds. Two explanations fit the runs: the mode
  holds posterior mass that shorter chains have not reached, or it holds little mass
  and chains enter it and very rarely leave. They cannot tell these apart. The
  vignette's summaries describe the other mode.
  - To settle it, run `smcMDI()` or `smcReplicates()` on that problem, or estimate how
    often chains move between the modes over much longer runs.
  - A move that merges or splits a cluster in two strongly associated views at once
    would target this barrier directly. The present split-merge acts on one view.
- **Pre-existing approximation.** Gamma draws are floored at the smallest normal
  double, about 2.2e-308. A weight that would have been smaller enters the mass
  update with log w = -708 instead of its true value, which favours a larger mass.
  This only arises for an empty component with shape mass / K below about 0.01. Under
  `mass ~ Gamma(2, 2)` the exact check shows no visible effect (mass_1 within 0.01).
  It predates this branch and is left as it is.
- **Scope of the exact check.** It is one small problem with categorical views. A
  bias that appears only with many items, or only in the Gaussian and MVN updates,
  would not show here. For those updates the evidence is the KS tests of the
  inverse-Wishart draw and the fact that their call sites did not change, apart from
  the generator.
