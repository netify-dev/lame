// no floating-point contraction in this file: the draws do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;


// Poisson replicates with period exposure: Z is the unexposed log rate, lambda = exposure * exp(Z)
// [[Rcpp::export]]
arma::mat simY_pois_exposure(const arma::mat& EZ, double exposure, bool bipartite = false) {
  if (!std::isfinite(exposure) || exposure < 0) {
    Rcpp::stop("Poisson exposure must be finite and nonnegative.");
  }
  int n_a = EZ.n_rows;
  int n_b = EZ.n_cols;
  bool square = (n_a == n_b);
  arma::mat Y(n_a, n_b);
  for (int i = 0; i < n_a; i++) {
    for (int j = 0; j < n_b; j++) {
      if ((square && !bipartite && i == j) || std::isnan(EZ(i,j))) {
        Y(i,j) = NA_REAL;
      } else {
        double lambda = exposure == 0 ? 0.0 : std::exp(EZ(i,j) + std::log(exposure));
        if (!std::isfinite(lambda)) {
          Rcpp::stop("The simulated Poisson rate overflowed; no clipped count draw was substituted.");
        }
        Y(i,j) = R::rpois(lambda);
      }
    }
  }
  return Y;
}

// draw from the unexposed log rate; square bipartite diagonals are observations.
// [[Rcpp::export(name = "simY_pois_cpp")]]
arma::mat simY_pois(const arma::mat& EZ, bool bipartite = false) {
  return simY_pois_exposure(EZ, 1.0, bipartite);
}
