// no floating-point contraction in this file: the results do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
// the sweep of the soft-thresholded majorize-minimize update of an undirected low-rank block
// (.ae_lowrank_em_mm()): the symmetrised target and the product with its change, each element
// formed by the arithmetic of the R expressions in that function, so the result is that of R

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include "ae_kernels.h"

using namespace Rcpp;
using namespace lame_ae;

// (A + t(A)) / 2 of A = o with the observed cells `cells` (1-based, increasing) moved to
// o + w (rbar - o), w in the order of the cells
// [[Rcpp::export(rng = false)]]
NumericMatrix ae_mm_target_cpp(const NumericMatrix& o, const NumericMatrix& rbar, const NumericVector& w,
                               const IntegerVector& cells) {
	const int n = o.nrow();
	if (o.ncol() != n || rbar.nrow() != n || rbar.ncol() != n || w.size() != cells.size()) {
		stop("The target needs square matrices of one size and a weight per observed cell.");
	}
	const R_xlen_t nn = (R_xlen_t) n * n;
	std::vector<double> a(o.begin(), o.end());
	const double* rb = rbar.begin();
	for (R_xlen_t k = 0; k < cells.size(); ++k) {
		const R_xlen_t i = (R_xlen_t) cells[k] - 1;
		if (i < 0 || i >= nn) stop("An observed cell lies outside the matrix.");
		a[i] = a[i] + w[k] * (rb[i] - a[i]);
	}
	NumericMatrix out(n, n);
	double* op = out.begin();
	for (int j = 0; j < n; ++j) {
		for (int i = 0; i < n; ++i) {
			op[i + (R_xlen_t) j * n] = (a[i + (R_xlen_t) j * n] + a[j + (R_xlen_t) i * n]) / 2.0;
		}
	}
	return out;
}

// u %*% (l * t(u)) summed in column order from zero as the reference blas does, and
// max(abs(product - o)), NA where a difference is not a number; NULL where u or l is not finite
// [[Rcpp::export(rng = false)]]
SEXP ae_mm_product_cpp(const NumericMatrix& u, const NumericVector& l, const NumericMatrix& o, int threads = 1) {
	const int n = u.nrow();
	const int r = u.ncol();
	if (l.size() != r || o.nrow() != n || o.ncol() != n) stop("The product needs one value per column of u.");
	for (R_xlen_t i = 0; i < u.size(); ++i) {
		if (!std::isfinite(u[i])) return R_NilValue;
	}
	for (int k = 0; k < r; ++k) {
		if (!std::isfinite(l[k])) return R_NilValue;
	}
	NumericMatrix out(n, n);
	const double* up = u.begin();
	const double* lp = l.begin();
	const double* opp = o.begin();
	double* cp = out.begin();
	const int nt = n >= 256 ? resolve_threads(threads) : 1;
	std::vector<double> col_max(n, 0.0);
	std::vector<int> col_nan(n, 0);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static) if (nt > 1)
#endif
	for (int j = 0; j < n; ++j) {
		double mx = 0.0;
		int bad = 0;
		for (int i = 0; i < n; ++i) {
			double s = 0.0;
			for (int k = 0; k < r; ++k) s += up[i + (R_xlen_t) k * n] * (lp[k] * up[j + (R_xlen_t) k * n]);
			cp[i + (R_xlen_t) j * n] = s;
			const double d = std::fabs(s - opp[i + (R_xlen_t) j * n]);
			if (std::isnan(d)) bad = 1;
			else if (d > mx) mx = d;
		}
		col_max[j] = mx;
		col_nan[j] = bad;
	}
	double delta = 0.0;
	bool bad = false;
	for (int j = 0; j < n; ++j) {
		if (col_nan[j]) bad = true;
		if (col_max[j] > delta) delta = col_max[j];
	}
	return List::create(Named("product") = out, Named("delta") = bad ? NA_REAL : delta);
}
