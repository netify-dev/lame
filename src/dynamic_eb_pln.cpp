// no floating-point contraction in this file: the draws do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
// Compiled kernels of the dynamic empirical-Bayes Poisson estimator (lame_dynamic_als() with family = "poisson"):
// the Poisson-lognormal cell of ae_pln.h with the fourth cumulant of the posterior of the noise, which gives the
// second derivative of the information in the predictor, and the same cell expected over a Gaussian predictor with
// the score, the information and the first two derivatives of the information. The cell and its arithmetic are those
// of pln_node() (ae_pln.h; R/ame_als_pln.R has the derivation): with pi(zeta) ~ exp(y zeta - exp(zeta) - (zeta - eta)^2 /
// (2 ve)) the posterior of zeta = eta + e, an exponential family in eta / ve, the derivatives of the log likelihood are
// its cumulants,
//
//     l' = E[e] / ve ,   w = -l'' = (ve - Var e) / ve^2 ,   h' = dw/deta = -kappa3 / ve^3 ,   h'' = -kappa4 / ve^4 ,
//
// and the pln_node() weights of the nodes carry everything else. Like the kernels of ae_pln_kernels.cpp, each function
// takes whole vectors, allocates its outputs before the loop, calls no R API inside it and writes each output element
// once, so the result does not depend on the number of threads. The R reference is .lde_pln_node_r() in
// tests/testthat/helper-reference-engines-dynamic-als.R, which these agree with to rounding.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include "ae_kernels.h"
#include "ae_pln.h"
#include "ae_kernel_args.h"
#include "ae_pln_cells.h"

using namespace Rcpp;
using namespace lame_ae;

// The cells of the Poisson-lognormal likelihood at the linear predictors `eta` (variance of the noise `ve`,
// recycled): the log likelihood l, the score s, the observed information w, its first and second derivatives hp and
// hpp in eta, and the second moment ee and the mean me of the posterior of the noise. `lgy` is lgamma(y + 1); `zk`
// and `lwk` the nodes and the log weights of the inner Gauss-Hermite rule. Zero off the observed cells and where the
// predictor is not finite.
// [[Rcpp::export(rng = false)]]
List lde_pln_cells_cpp(const NumericVector& y, const NumericVector& eta, const NumericVector& ve,
                       const NumericVector& lgy, const NumericVector& zk, const NumericVector& lwk,
                       int threads = 1) {
	return pln_node_cells<true>(y, eta, ve, lgy, zk, lwk, threads);
}

// The cells expected over a Gaussian predictor N(m, v) (the outer Gauss-Hermite rules zo, wo of the predictor, the
// variances vcut above which a cell takes the next rule, as in ae_pln_cells_cpp) and the inner rule of the noise: the
// expected score es, information ew, first and second derivatives of the information eh and ehh, the expected log
// likelihood el, the expected second moment of the noise ee, and the log of the expected probability of the count, lm
// = log E_eta p(y | eta), which is the marginal log likelihood of the cell with the predictor integrated out of the
// likelihood (not of its logarithm) and is the Poisson-lognormal log likelihood at the mean m with the variance v + ve,
// formed by its own inner rule (zk2, lwk2) because the variance it integrates over is larger than the noise's.
// Zero off the observed cells.
// [[Rcpp::export(rng = false)]]
List lde_pln_expect_cpp(const NumericVector& y, const NumericVector& lgy, const NumericVector& m,
                        const NumericVector& v, const NumericVector& ve, const List& zo, const List& wo,
                        const NumericVector& vcut, const NumericVector& zk, const NumericVector& lwk,
                        const NumericVector& zk2, const NumericVector& lwk2, int threads = 1) {
	const std::size_t n = y.size();
	check_pln_expect(y, lgy, m, zk, lwk);
	check_pln_rule(zk2, lwk2);
	const OuterRules rules(zo, wo, vcut);
	const Vec vin(v, n, "v"), vv(ve, n, "ve");
	const int K = (int) zk.size();
	const int K2 = (int) zk2.size();
	const double* zp2 = zk2.begin();
	const double* lp2 = lwk2.begin();
	NumericVector es(n), ew(n), eh(n), ehh(n), el(n), ee(n), lm(n);
	const double* yp = y.begin();
	const double* mp = m.begin();
	const double* gp = lgy.begin();
	const double* zp = zk.begin();
	const double* lp = lwk.begin();
	double *so = es.begin(), *wo_ = ew.begin(), *ho = eh.begin(), *hho = ehh.begin(), *lo = el.begin(),
	       *eo = ee.begin(), *mo = lm.begin();
	for_cells((std::ptrdiff_t) n, threads, [&](std::ptrdiff_t i) {
		if (!std::isfinite(yp[i]) || !std::isfinite(mp[i])) return;
		const double mm = mp[i];
		const double vi = std::max(vin(i), 0.0);
		const double vei = vv(i);
		const PlnExpect e = pln_expect_cell<true>(rules, yp[i], mm, vi, vei, K, zp, lp, gp[i]);
		so[i] = e.s;
		wo_[i] = e.w;
		ho[i] = e.hp;
		hho[i] = e.hpp;
		lo[i] = e.l;
		eo[i] = e.ee;
		// the marginal log likelihood: the cell at the mean m with the noise variance v + ve
		const PlnNode nm = pln_node<true>(yp[i], mm, vei + vi, K2, zp2, lp2, gp[i]);
		mo[i] = nm.l;
	});
	return List::create(Named("es") = es, Named("ew") = ew, Named("eh") = eh, Named("ehh") = ehh, Named("el") = el,
	                    Named("ee") = ee, Named("lm") = lm);
}
