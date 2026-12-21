// no floating-point contraction in this file: the draws do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
// Four-cycle counting for bipartite networks
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace arma;
using namespace Rcpp;

// Count 4-cycles per slice in a (nA x nB x T) cube.
// A 4-cycle in bipartite is: i->j->k->l->i where i,k are in A and j,l are in B
// Counts via row-pair common neighbors: sum_{i<k} C(c_{ik}, 2) where c_{ik} = |N(i) ∩ N(k)|
// Treats any nonzero as an edge. Missing values should be pre-imputed to 0.
// [[Rcpp::export(rng = false)]]
arma::vec count_four_cycles_bip_cpp(const arma::cube& Y) {
  const unsigned int T = Y.n_slices;
  arma::vec out(T, fill::zeros);
  
  for (unsigned int t = 0; t < T; ++t) {
    // Binarize the network slice
    mat Yt = Y.slice(t);
    Yt.transform([](double v) { return (std::abs(v) > 0.0) ? 1.0 : 0.0; });
    
    // Row-pair common-neighbor counts: C = Y * Y^T
    mat C = Yt * Yt.t();  // nA x nA
    C.diag().zeros();     // Remove self-loops (i==k)
    
    // Extract strictly upper triangular (i < k)
    mat Cu = trimatu(C, 1);
    
    // Count 4-cycles: sum_{i<k} c_{ik} * (c_{ik} - 1) / 2
    mat term = (Cu % (Cu - 1.0)) * 0.5;
    out(t) = accu(term);
  }
  
  return out;
}
