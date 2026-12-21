// The vector kernels of the Poisson-lognormal cell (ae_pln.h) shared by the empirical-Bayes Poisson estimators
// (ae_pln_kernels.cpp, dynamic_eb_pln.cpp): the cells at their linear predictors and the sums of a cell over the
// outer Gauss-Hermite rule of a Gaussian predictor. kFourth = true is the dynamic route, which also forms the second
// derivative of the information (pln_node<true>). Each kernel allocates its outputs before the loop, calls no R API
// inside it and writes each output element once, so the result does not depend on the number of threads.

#ifndef LAME_AE_PLN_CELLS_H
#define LAME_AE_PLN_CELLS_H

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include "ae_kernels.h"
#include "ae_pln.h"
#include "ae_kernel_args.h"

namespace lame_ae {

// The cells of the Poisson-lognormal likelihood at the linear predictors `eta` (variance of the noise `ve`,
// recycled): the log likelihood l, the score s, the observed information w, its derivative hp in eta (and with
// kFourth its second derivative hpp), and the second moment ee and the mean me of the posterior of the noise. `lgy`
// is lgamma(y + 1); `zk` and `lwk` the nodes and the log weights of the inner Gauss-Hermite rule. Zero off the
// observed cells and where the predictor is not finite.
template <bool kFourth>
Rcpp::List pln_node_cells(const Rcpp::NumericVector& y, const Rcpp::NumericVector& eta, const Rcpp::NumericVector& ve,
                          const Rcpp::NumericVector& lgy, const Rcpp::NumericVector& zk, const Rcpp::NumericVector& lwk,
                          int threads) {
	using Rcpp::Named;
	const std::size_t n = y.size();
	if ((std::size_t) eta.size() != n || (std::size_t) lgy.size() != n) Rcpp::stop("'y', 'eta' and 'lgy' must have the same length.");
	check_pln_rule(zk, lwk);
	const Vec vv(ve, n, "ve");
	const int K = (int) zk.size();
	Rcpp::NumericVector l(n), s(n), w(n), hp(n), hpp(kFourth ? n : 0), ee(n), me(n);
	const double* yp = y.begin();
	const double* ep = eta.begin();
	const double* gp = lgy.begin();
	const double* zp = zk.begin();
	const double* lp = lwk.begin();
	double *lo = l.begin(), *so = s.begin(), *wo = w.begin(), *ho = hp.begin(), *hho = hpp.begin(), *eo = ee.begin(),
	       *mo = me.begin();
	for_cells((std::ptrdiff_t) n, threads, [&](std::ptrdiff_t i) {
		if (!std::isfinite(yp[i]) || !std::isfinite(ep[i])) return;
		const PlnNode nd = pln_node<kFourth>(yp[i], ep[i], vv(i), K, zp, lp, gp[i]);
		lo[i] = nd.l;
		so[i] = nd.s;
		wo[i] = nd.w;
		ho[i] = nd.hp;
		if constexpr (kFourth) hho[i] = nd.hpp;
		eo[i] = nd.ee;
		mo[i] = nd.me;
	});
	if constexpr (kFourth) {
		return Rcpp::List::create(Named("l") = l, Named("s") = s, Named("w") = w, Named("hp") = hp, Named("hpp") = hpp,
		                          Named("ee") = ee, Named("me") = me);
	} else {
		(void) hho;
		return Rcpp::List::create(Named("l") = l, Named("s") = s, Named("w") = w, Named("hp") = hp, Named("ee") = ee,
		                          Named("me") = me);
	}
}

// the checks of a kernel over cells whose predictor is N(m, v): the lengths and the inner rule
inline void check_pln_expect(const Rcpp::NumericVector& y, const Rcpp::NumericVector& lgy, const Rcpp::NumericVector& m,
                             const Rcpp::NumericVector& zk, const Rcpp::NumericVector& lwk) {
	const std::size_t n = y.size();
	if ((std::size_t) m.size() != n || (std::size_t) lgy.size() != n) Rcpp::stop("'y', 'm' and 'lgy' must have the same length.");
	check_pln_rule(zk, lwk);
}

// the weighted sums of the cell over the outer rule of its predictor N(mm, vi) (vi at least zero), the noise variance
// vei: the score s, the information w, the log likelihood l, the second moment of the noise ee and, with kFourth, the
// first and second derivatives hp and hpp of the information (zero otherwise)
struct PlnExpect {
	double s, w, hp, hpp, l, ee;
};

template <bool kFourth>
inline PlnExpect pln_expect_cell(const OuterRules& rules, double y, double mm, double vi, double vei, int K,
                                 const double* zp, const double* lp, double lgy) {
	const double sdv = std::sqrt(vi);
	const int rule = rules.pick(vi);
	const int Ko = rules.gk[rule];
	const double* rz = rules.gz[rule];
	const double* rw = rules.gw[rule];
	PlnExpect e = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
	for (int j = 0; j < Ko; ++j) {
		const PlnNode nd = pln_node<kFourth>(y, mm + sdv * rz[j], vei, K, zp, lp, lgy);
		e.s += rw[j] * nd.s;
		e.w += rw[j] * nd.w;
		if constexpr (kFourth) {
			e.hp += rw[j] * nd.hp;
			e.hpp += rw[j] * nd.hpp;
		}
		e.l += rw[j] * nd.l;
		e.ee += rw[j] * nd.ee;
	}
	return e;
}

}  // namespace lame_ae

#endif
