// no floating-point contraction in this file: the results do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
// normal cells of the empirical-bayes fit (R/ame_als_gauss.R, R/ame_als_gauss_pair.R): the
// operations of the R expressions in their order, pair sums in long double as sum() takes them, and
// each output element written once, so the result is that of the R code at any number of threads

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include "ae_kernels.h"

using namespace Rcpp;
using namespace lame_ae;

namespace {

// pmax(v, 0) of one element, NaN kept
inline double clamp0(double v) {
	return 0.0 > v ? 0.0 : v;
}

// the cells of the pairs (1-based `one`, `two`), which the single-cell rule leaves out
std::vector<char> pair_mask(std::size_t n, const IntegerVector& one, const IntegerVector& two) {
	std::vector<char> mask(n, 0);
	for (R_xlen_t k = 0; k < one.size(); ++k) mask[(std::size_t) one[k] - 1] = 1;
	for (R_xlen_t k = 0; k < two.size(); ++k) mask[(std::size_t) two[k] - 1] = 1;
	return mask;
}

// the dim of `from` on `to`, or its length for a vector, as array(0, .ae_dims(from)) has
void copy_dim(SEXP from, NumericVector& to) {
	SEXP d = Rf_getAttrib(from, R_DimSymbol);
	if (Rf_isNull(d)) {
		to.attr("dim") = IntegerVector::create((int) Rf_xlength(from));
	} else {
		to.attr("dim") = d;
	}
}

} // namespace

// working problem of normal cells with predictor N(m, v) (.ae_gauss_cells): z, w, ell, ee, zero off
// observed and pair cells; `v` is recycled over the cells, `ve` over the observed cells
// [[Rcpp::export(rng = false)]]
List ae_gauss_cells_cpp(const NumericVector& y, const NumericVector& m, const NumericVector& v,
                        const NumericVector& ve, const IntegerVector& one, const IntegerVector& two,
                        int threads = 1) {
	const std::size_t n = y.size();
	if ((std::size_t) m.size() != n) stop("'y' and 'm' must have the same length.");
	const std::size_t nv = v.size(), nve = ve.size();
	if (nv == 0 || nve == 0) stop("'v' and 've' must have elements.");
	const std::vector<char> mask = pair_mask(n, one, two);
	NumericVector z(n), w(n), ell(n), ee(n);
	const double* yp = y.begin();
	const double* mp = m.begin();
	const double* vp = v.begin();
	double* zp = z.begin();
	double* wp = w.begin();
	double* lp = ell.begin();
	double* ep = ee.begin();
	// one observed cell at noise variance s, with c0 = -log(2 pi s) / 2
	auto cell = [&](std::size_t i, double s, double c0) {
		const double vv = clamp0(vp[i % nv]);
		const double d = yp[i] - mp[i];
		const double r2 = d * d;
		zp[i] = yp[i];
		wp[i] = 1.0 / s;
		lp[i] = c0 - 0.5 * (r2 + vv) / s;
		ep[i] = r2 + vv;
	};
	const int nt = resolve_threads(threads);
	(void) nt;
	const std::ptrdiff_t nn = (std::ptrdiff_t) n;
	if (nve == 1) {
		const double s = ve[0];
		const double c0 = -0.5 * std::log(2.0 * M_PI * s);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static) if (nt > 1)
#endif
		for (std::ptrdiff_t i = 0; i < nn; ++i) {
			if (!mask[i] && std::isfinite(yp[i]) && std::isfinite(mp[i])) cell((std::size_t) i, s, c0);
		}
	} else {
		std::size_t k = 0;
		for (std::size_t i = 0; i < n; ++i) {
			if (!(!mask[i] && std::isfinite(yp[i]) && std::isfinite(mp[i]))) continue;
			const double s = ve[k++ % nve];
			cell(i, s, -0.5 * std::log(2.0 * M_PI * s));
		}
	}
	copy_dim(y, z);
	copy_dim(y, w);
	copy_dim(y, ell);
	copy_dim(y, ee);
	return List::create(Named("z") = z, Named("w") = w, Named("ell") = ell, Named("ee") = ee);
}

// cavity weight 1 / (ve + v) of the observed cells (.ae_gauss_info_w), zero off them and the pair
// cells; `v` is recycled over the cells, `ve` over the observed cells
// [[Rcpp::export(rng = false)]]
NumericVector ae_gauss_info_w_cpp(const NumericVector& y, const NumericVector& m, const NumericVector& v,
                                  const NumericVector& ve, const IntegerVector& one, const IntegerVector& two,
                                  int threads = 1) {
	const std::size_t n = y.size();
	if ((std::size_t) m.size() != n) stop("'y' and 'm' must have the same length.");
	const std::size_t nv = v.size(), nve = ve.size();
	if (nv == 0 || nve == 0) stop("'v' and 've' must have elements.");
	const std::vector<char> mask = pair_mask(n, one, two);
	NumericVector out(n);
	const double* yp = y.begin();
	const double* mp = m.begin();
	const double* vp = v.begin();
	double* op = out.begin();
	const int nt = resolve_threads(threads);
	(void) nt;
	const std::ptrdiff_t nn = (std::ptrdiff_t) n;
	if (nve == 1) {
		const double s = ve[0];
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static) if (nt > 1)
#endif
		for (std::ptrdiff_t i = 0; i < nn; ++i) {
			if (!mask[i] && std::isfinite(yp[i]) && std::isfinite(mp[i])) op[i] = 1.0 / (s + clamp0(vp[(std::size_t) i % nv]));
		}
	} else {
		std::size_t k = 0;
		for (std::size_t i = 0; i < n; ++i) {
			if (!mask[i] && std::isfinite(yp[i]) && std::isfinite(mp[i])) op[i] = 1.0 / (ve[k++ % nve] + clamp0(vp[i % nv]));
		}
	}
	copy_dim(y, out);
	return out;
}

// working problem when dyads are pairs (.ae_gauss_pair_cells): response less rho times the other
// cell's residual; pair ell, ee in its first cell; cw, G = W y and the pair sums A and B
// [[Rcpp::export(rng = false)]]
List ae_gauss_pair_cells_cpp(const NumericVector& y, const NumericVector& eta, const NumericVector& V3,
                             const IntegerVector& one, const IntegerVector& two, const NumericVector& y1,
                             const NumericVector& y2, const NumericVector& cvv, double rho, double ve,
                             int threads = 1) {
	const std::size_t n = y.size();
	const R_xlen_t np = one.size();
	if ((std::size_t) eta.size() != n || (std::size_t) V3.size() != n) stop("Incompatible lengths for the pair cells.");
	if (two.size() != np || y1.size() != np || y2.size() != np || cvv.size() != np) {
		stop("Incompatible lengths for the pairs.");
	}
	List wk = ae_gauss_cells_cpp(y, eta, V3, NumericVector::create(ve), one, two, threads);
	NumericVector z = wk["z"], w = wk["w"], ell = wk["ell"], ee = wk["ee"];
	NumericVector cw(n), G(n);
	copy_dim(y, cw);
	copy_dim(y, G);
	const double* yp = y.begin();
	const double* ep = eta.begin();
	const double* vp = V3.begin();
	const int* o1 = one.begin();
	const int* o2 = two.begin();
	double* zp = z.begin();
	double* wp = w.begin();
	double* lp = ell.begin();
	double* eep = ee.begin();
	double* cp = cw.begin();
	double* gp = G.begin();
	const std::vector<char> mask = pair_mask(n, one, two);
	const int nt = resolve_threads(threads);
	(void) nt;
	// G of the other observed cells, w z
	const std::ptrdiff_t nn = (std::ptrdiff_t) n;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static) if (nt > 1)
#endif
	for (std::ptrdiff_t i = 0; i < nn; ++i) {
		if (!mask[i] && std::isfinite(yp[i])) gp[i] = wp[i] * zp[i];
	}
	const double q = 1.0 - rho * rho;
	const double k = 1.0 / (ve * q);
	const double ck = -rho * k;
	const double s0 = -std::log(2.0 * M_PI * ve) - 0.5 * std::log(q);
	const double hk = 0.5 * k;
	const double r2rho = 2.0 * rho;
	std::vector<double> ta(np), tb(np);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static) if (nt > 1)
#endif
	for (R_xlen_t p = 0; p < np; ++p) {
		const std::size_t a = (std::size_t) o1[p] - 1, b = (std::size_t) o2[p] - 1;
		const double r1 = y1[p] - ep[a];
		const double r2 = y2[p] - ep[b];
		const double s2 = r1 * r1 + r2 * r2 + vp[a] + vp[b];
		const double cr = r1 * r2 + cvv[p];
		ta[p] = s2;
		tb[p] = cr;
		zp[a] = y1[p] - rho * r2;
		zp[b] = y2[p] - rho * r1;
		wp[a] = k;
		wp[b] = k;
		cp[a] = ck;
		cp[b] = ck;
		gp[a] = k * (y1[p] - rho * y2[p]);
		gp[b] = k * (y2[p] - rho * y1[p]);
		const double inner = s2 - r2rho * cr;
		eep[a] = inner / q;
		eep[b] = 0.0;
		lp[a] = s0 - hk * inner;
		lp[b] = 0.0;
	}
	long double sa = 0.0L, sb = 0.0L;
	for (R_xlen_t p = 0; p < np; ++p) {
		sa += (long double) ta[p];
		sb += (long double) tb[p];
	}
	return List::create(
		Named("z") = z,
		Named("w") = w,
		Named("ell") = ell,
		Named("ee") = ee,
		Named("cw") = cw,
		Named("G") = G,
		Named("A") = (double) sa,
		Named("B") = (double) sb
	);
}

// cavity weights when dyads are pairs (.ae_gauss_pair_info_w): the inverse of the pair covariance
// ve [[1, rho], [rho, 1]] + [[v1, cv], [cv, v2]], and 1 / (ve + v) on the other observed cells
// [[Rcpp::export(rng = false)]]
List ae_gauss_pair_info_w_cpp(const NumericVector& y, const NumericVector& eta, const NumericVector& V3,
                              const IntegerVector& one, const IntegerVector& two, const NumericVector& cv,
                              double rho, double ve, int threads = 1) {
	const std::size_t n = y.size();
	const R_xlen_t np = one.size();
	if ((std::size_t) eta.size() != n || (std::size_t) V3.size() != n) stop("Incompatible lengths for the pair weights.");
	if (two.size() != np || cv.size() != np) stop("Incompatible lengths for the pairs.");
	NumericVector w = ae_gauss_info_w_cpp(y, eta, V3, NumericVector::create(ve), one, two, threads);
	NumericVector cw(n);
	copy_dim(y, cw);
	const double* vp = V3.begin();
	const int* o1 = one.begin();
	const int* o2 = two.begin();
	double* wp = w.begin();
	double* cp = cw.begin();
	const double rv = rho * ve;
	const int nt = resolve_threads(threads);
	(void) nt;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static) if (nt > 1)
#endif
	for (R_xlen_t p = 0; p < np; ++p) {
		const std::size_t a = (std::size_t) o1[p] - 1, b = (std::size_t) o2[p] - 1;
		const double c11 = ve + vp[a];
		const double c22 = ve + vp[b];
		const double c12 = rv + cv[p];
		const double det = c11 * c22 - c12 * c12;
		wp[a] = c22 / det;
		wp[b] = c11 / det;
		cp[a] = -c12 / det;
		cp[b] = -c12 / det;
	}
	return List::create(Named("w") = w, Named("cw") = cw);
}

// covariance of the additive parts of a pair's two predictors (.ae_pair_cov), from the covariance S
// of the stacked effects: S[i, j] + S[i, nr + i] + S[nr + j, j] + S[nr + j, nr + i], 1-based
// [[Rcpp::export(rng = false)]]
NumericVector ae_pair_cov_cpp(const NumericMatrix& S, const IntegerVector& i, const IntegerVector& j, int nr) {
	const R_xlen_t np = i.size();
	if (j.size() != np) stop("Incompatible lengths for the pairs.");
	const std::size_t ld = (std::size_t) S.nrow();
	const double* sp = S.begin();
	NumericVector out(np);
	for (R_xlen_t p = 0; p < np; ++p) {
		const std::size_t a = (std::size_t) i[p] - 1, b = (std::size_t) j[p] - 1;
		const std::size_t ra = (std::size_t) nr + a, rb = (std::size_t) nr + b;
		out[p] = sp[a + ld * b] + sp[a + ld * ra] + sp[rb + ld * b] + sp[rb + ld * ra];
	}
	return out;
}
