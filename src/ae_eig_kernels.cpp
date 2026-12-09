// leading eigenpairs of a symmetric matrix (R/ame_als_lowrank.R): block iteration from the vectors
// of the last call, else the tridiagonal reduction of eigen() with bisection at both ends of the
// spectrum, inverse iteration for the vectors there and the back-transformation of the kept pairs

#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
# define FCONE
#endif
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

// eigenvalues il..iu (ascending, 1-based) of the tridiagonal (d, e), vectors in its basis;
// false when bisection or inverse iteration does not converge
bool tridiag_pairs(int n, const std::vector<double>& d, const std::vector<double>& e, int il, int iu,
                   std::vector<double>& w, std::vector<double>& z) {
	char range = 'I', order = 'B';
	double vl = 0.0, vu = 0.0, abstol = 0.0;
	int m = 0, nsplit = 0, info = 0;
	std::vector<double> wall((std::size_t) n), work(5 * (std::size_t) n);
	std::vector<int> iblock((std::size_t) n), isplit((std::size_t) n), iwork(3 * (std::size_t) n);
	F77_CALL(dstebz)(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d.data(), e.data(), &m, &nsplit,
                   wall.data(), iblock.data(), isplit.data(), work.data(), iwork.data(), &info FCONE FCONE);
	if (info != 0 || m != iu - il + 1) return false;
	z.assign((std::size_t) n * m, 0.0);
	std::vector<int> ifail((std::size_t) m);
	int ldz = n;
	F77_CALL(dstein)(&n, d.data(), e.data(), &m, wall.data(), iblock.data(), isplit.data(), z.data(), &ldz,
                   work.data(), iwork.data(), ifail.data(), &info);
	if (info != 0) return false;
	// ascending order across split-off blocks, vectors alongside
	std::vector<int> idx((std::size_t) m);
	for (int k = 0; k < m; ++k) idx[k] = k;
	std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) { return wall[a] < wall[b]; });
	std::vector<double> zs((std::size_t) n * m);
	w.assign((std::size_t) m, 0.0);
	for (int k = 0; k < m; ++k) {
		w[k] = wall[idx[k]];
		std::copy(z.begin() + (std::size_t) n * idx[k], z.begin() + (std::size_t) n * (idx[k] + 1),
		          zs.begin() + (std::size_t) n * k);
	}
	z.swap(zs);
	return true;
}

// deterministic start vector `c` of the block (0-based), no random numbers
void probe(int n, int c, double* x) {
	const double step = 0.7548776662466927 * (c + 1);
	for (int i = 0; i < n; ++i) x[i] = std::sin(0.5 + step * (i + 1) + 0.3 * c);
}

// orthonormal columns of `x` (n x p) by Gram-Schmidt twice; a column that vanishes against the
// ones before it takes the next deterministic start vector
void orthonormal(int n, int p, std::vector<double>& x, int& next_probe) {
	for (int j = 0; j < p; ++j) {
		double* xj = x.data() + (std::size_t) n * j;
		for (int attempt = 0; attempt < 8; ++attempt) {
			double before = 0.0;
			for (int i = 0; i < n; ++i) before += xj[i] * xj[i];
			for (int pass = 0; pass < 2; ++pass) {
				for (int k = 0; k < j; ++k) {
					const double* xk = x.data() + (std::size_t) n * k;
					double dot = 0.0;
					for (int i = 0; i < n; ++i) dot += xk[i] * xj[i];
					for (int i = 0; i < n; ++i) xj[i] -= dot * xk[i];
				}
			}
			double after = 0.0;
			for (int i = 0; i < n; ++i) after += xj[i] * xj[i];
			if (after > 1e-16 * before && after > 0.0) {
				const double sc = 1.0 / std::sqrt(after);
				for (int i = 0; i < n; ++i) xj[i] *= sc;
				break;
			}
			probe(n, next_probe++, xj);
		}
	}
}

// eigenpairs of a small symmetric matrix, ascending; false on failure
bool small_eigen(int p, std::vector<double>& h, std::vector<double>& val, std::vector<double>& vec) {
	char jobv = 'V', range = 'A', uplo = 'L';
	int lda = p, il = 0, iu = 0, m = 0, ldz = p, lwork = -1, liwork = -1, info = 0, itmp = 0;
	double vl = 0.0, vu = 0.0, abstol = 0.0, tmp = 0.0;
	std::vector<int> isuppz(2 * (std::size_t) p);
	val.assign((std::size_t) p, 0.0);
	vec.assign((std::size_t) p * p, 0.0);
	F77_CALL(dsyevr)(&jobv, &range, &uplo, &p, h.data(), &lda, &vl, &vu, &il, &iu, &abstol, &m, val.data(),
                   vec.data(), &ldz, isuppz.data(), &tmp, &lwork, &itmp, &liwork, &info FCONE FCONE FCONE);
	if (info != 0) return false;
	lwork = std::max(1, (int) tmp);
	liwork = std::max(1, itmp);
	std::vector<double> work((std::size_t) lwork);
	std::vector<int> iwork((std::size_t) liwork);
	F77_CALL(dsyevr)(&jobv, &range, &uplo, &p, h.data(), &lda, &vl, &vu, &il, &iu, &abstol, &m, val.data(),
                   vec.data(), &ldz, isuppz.data(), work.data(), &lwork, iwork.data(), &liwork, &info FCONE FCONE FCONE);
	return info == 0 && m == p;
}

} // namespace

// the `R` eigenpairs of symmetric `A` largest in absolute value, in the order of eigen(); NULL
// when a pair read is within 1e-6 of the spectral radius of another or of a dropped one, or when
// `A` is non-finite, has a norm LAPACK rescales or is too small for both ends
// [[Rcpp::export(rng = false)]]
SEXP ae_sym_lead_cpp(const NumericMatrix& A, int R) {
	const int n = A.nrow();
	if (R < 1 || A.ncol() != n || 2 * (R + 1) > n) return R_NilValue;
	std::vector<double> a(A.begin(), A.end());
	double anrm = 0.0;
	for (double v : a) {
		if (!std::isfinite(v)) return R_NilValue;
		anrm = std::max(anrm, std::fabs(v));
	}
	// the range in which dsyevr leaves the matrix unscaled
	const double safmin = DBL_MIN, eps = DBL_EPSILON * 0.5;
	const double rmin = std::sqrt(safmin / eps);
	const double rmax = std::min(std::sqrt(1.0 / safmin), 1.0 / std::sqrt(std::sqrt(safmin)));
	if (!(anrm >= rmin && anrm <= rmax)) return R_NilValue;

	// tridiagonal reduction, lower triangle as eigen() reads it
	char uplo = 'L';
	int lda = n, info = 0, lwork = -1;
	std::vector<double> d((std::size_t) n), e((std::size_t) n), tau((std::size_t) n);
	double tmp = 0.0;
	F77_CALL(dsytrd)(&uplo, &n, a.data(), &lda, d.data(), e.data(), tau.data(), &tmp, &lwork, &info FCONE);
	if (info != 0) return R_NilValue;
	lwork = std::max(1, (int) tmp);
	std::vector<double> work((std::size_t) lwork);
	F77_CALL(dsytrd)(&uplo, &n, a.data(), &lda, d.data(), e.data(), tau.data(), work.data(), &lwork,
                   &info FCONE);
	if (info != 0) return R_NilValue;

	// R + 1 eigenvalues at each end: the R that can be kept and the nearest one left out
	std::vector<double> wb, zb, wt, zt;
	if (!tridiag_pairs(n, d, e, 1, R + 1, wb, zb)) return R_NilValue;
	if (!tridiag_pairs(n, d, e, n - R, n, wt, zt)) return R_NilValue;
	const double radius = std::max(std::fabs(wb[0]), std::fabs(wt[R]));
	const double tol = 1e-6 * radius;
	if (!(tol > 0.0)) return R_NilValue;

	// candidates in the decreasing order of eigen(): the top end, then the bottom end
	const int nc = 2 * (R + 1);
	std::vector<double> cval((std::size_t) nc);
	std::vector<const double*> cvec((std::size_t) nc);
	for (int k = 0; k <= R; ++k) {
		cval[k] = wt[R - k];
		cvec[k] = zt.data() + (std::size_t) n * (R - k);
		cval[R + 1 + k] = wb[R - k];
		cvec[R + 1 + k] = zb.data() + (std::size_t) n * (R - k);
	}
	for (int k = 0; k + 1 < nc; ++k) {
		if (k == R) continue;
		if (cval[k] - cval[k + 1] <= tol) return R_NilValue;
	}
	std::vector<int> ord((std::size_t) nc);
	for (int k = 0; k < nc; ++k) ord[k] = k;
	std::stable_sort(ord.begin(), ord.end(), [&](int x, int y) {
		return std::fabs(cval[x]) > std::fabs(cval[y]);
	});
	// the kept pairs and their order by absolute value must not hinge on rounding
	for (int k = 0; k < R; ++k) {
		if (std::fabs(cval[ord[k]]) - std::fabs(cval[ord[k + 1]]) <= tol) return R_NilValue;
	}

	NumericVector values(R);
	NumericMatrix vectors(n, R);
	for (int k = 0; k < R; ++k) {
		values[k] = cval[ord[k]];
		std::copy(cvec[ord[k]], cvec[ord[k]] + n, vectors.begin() + (std::size_t) n * k);
	}

	// back to the basis of `A`
	char side = 'L', trans = 'N';
	int ncol = R, ldc = n;
	lwork = -1;
	F77_CALL(dormtr)(&side, &uplo, &trans, &n, &ncol, a.data(), &lda, tau.data(), vectors.begin(), &ldc, &tmp,
                   &lwork, &info FCONE FCONE FCONE);
	if (info != 0) return R_NilValue;
	lwork = std::max(1, (int) tmp);
	work.assign((std::size_t) lwork, 0.0);
	F77_CALL(dormtr)(&side, &uplo, &trans, &n, &ncol, a.data(), &lda, tau.data(), vectors.begin(), &ldc,
                   work.data(), &lwork, &info FCONE FCONE FCONE);
	if (info != 0) return R_NilValue;
	return List::create(Named("values") = values, Named("vectors") = vectors);
}

// the `R` eigenpairs of symmetric `A` largest in absolute value by block iteration with a
// Rayleigh-Ritz step from the columns of `start`, at least the last column a deterministic vector;
// NULL when the sweeps do not settle them or the kept pairs are within 1e-6 of the radius
// [[Rcpp::export(rng = false)]]
SEXP ae_sym_block_cpp(const NumericMatrix& A, int R, SEXP start) {
	const int n = A.nrow();
	const int p = R + 3;
	if (R < 1 || A.ncol() != n || n < 40 || n < 8 * p) return R_NilValue;
	const double* a = A.begin();
	for (R_xlen_t k = 0; k < A.size(); ++k) if (!std::isfinite(a[k])) return R_NilValue;

	// the start: the columns given, then deterministic vectors
	std::vector<double> q((std::size_t) n * p, 0.0);
	int given = 0;
	if (!Rf_isNull(start) && Rf_isReal(start) && Rf_isMatrix(start) && Rf_nrows(start) == n) {
		given = std::min(p - 1, Rf_ncols(start));
		const double* s0 = REAL(start);
		for (std::size_t k = 0; k < (std::size_t) n * given; ++k) {
			if (!std::isfinite(s0[k])) return R_NilValue;
			q[k] = s0[k];
		}
	}
	int next_probe = 0;
	for (int j = given; j < p; ++j) probe(n, next_probe++, q.data() + (std::size_t) n * j);
	orthonormal(n, p, q, next_probe);

	const int max_sweeps = 60;
	std::vector<double> z((std::size_t) n * p), x((std::size_t) n * p), ax((std::size_t) n * p);
	std::vector<double> h((std::size_t) p * p), val, vec, theta((std::size_t) p);
	std::vector<int> ord((std::size_t) p);
	double res_prev = -1.0;
	int slow = 0;
	for (int sweep = 1; sweep <= max_sweeps; ++sweep) {
		// z = A q, each column summed over the columns of `A` in order
		std::fill(z.begin(), z.end(), 0.0);
		for (int j = 0; j < p; ++j) {
			double* zj = z.data() + (std::size_t) n * j;
			const double* qj = q.data() + (std::size_t) n * j;
			for (int k = 0; k < n; ++k) {
				const double c = qj[k];
				const double* ak = a + (std::size_t) n * k;
				for (int i = 0; i < n; ++i) zj[i] += ak[i] * c;
			}
		}
		// Rayleigh-Ritz on the block
		for (int j = 0; j < p; ++j) {
			for (int k = 0; k <= j; ++k) {
				double s1 = 0.0, s2 = 0.0;
				const double* qk = q.data() + (std::size_t) n * k;
				const double* qj = q.data() + (std::size_t) n * j;
				const double* zj = z.data() + (std::size_t) n * j;
				const double* zk = z.data() + (std::size_t) n * k;
				for (int i = 0; i < n; ++i) {
					s1 += qk[i] * zj[i];
					s2 += qj[i] * zk[i];
				}
				h[k + (std::size_t) p * j] = h[j + (std::size_t) p * k] = 0.5 * (s1 + s2);
			}
		}
		if (!small_eigen(p, h, val, vec)) return R_NilValue;
		// decreasing values, then by absolute value with ties in that order
		for (int k = 0; k < p; ++k) ord[k] = p - 1 - k;
		std::stable_sort(ord.begin(), ord.end(), [&](int u, int v) { return std::fabs(val[u]) > std::fabs(val[v]); });
		for (int k = 0; k < p; ++k) theta[k] = val[ord[k]];
		std::fill(x.begin(), x.end(), 0.0);
		std::fill(ax.begin(), ax.end(), 0.0);
		for (int k = 0; k < p; ++k) {
			double* xk = x.data() + (std::size_t) n * k;
			double* axk = ax.data() + (std::size_t) n * k;
			for (int l = 0; l < p; ++l) {
				const double w = vec[l + (std::size_t) p * ord[k]];
				const double* ql = q.data() + (std::size_t) n * l;
				const double* zl = z.data() + (std::size_t) n * l;
				for (int i = 0; i < n; ++i) {
					xk[i] += ql[i] * w;
					axk[i] += zl[i] * w;
				}
			}
		}
		const double radius = std::fabs(theta[0]);
		if (!(radius > 0.0)) return R_NilValue;
		// residual of each kept pair against the distance to the other Ritz values
		double worst = 0.0;
		for (int k = 0; k < R; ++k) {
			double gap = radius;
			for (int l = 0; l < p; ++l) if (l != k) gap = std::min(gap, std::fabs(theta[k] - theta[l]));
			const double* xk = x.data() + (std::size_t) n * k;
			const double* axk = ax.data() + (std::size_t) n * k;
			double rr = 0.0;
			for (int i = 0; i < n; ++i) {
				const double d = axk[i] - theta[k] * xk[i];
				rr += d * d;
			}
			if (!(gap > 0.0)) return R_NilValue;
			worst = std::max(worst, std::sqrt(rr) / gap);
		}
		// a direction above the cut and missing from the start grows against the last Ritz vector
		// by rate per sweep; enough sweeps for any share above 1 / (25 n) of a deterministic vector
		double last = 0.0;
		for (int i = 0; i < n; ++i) last += ax[i + (std::size_t) n * (p - 1)] * ax[i + (std::size_t) n * (p - 1)];
		const double rate = std::sqrt(last) / std::fabs(theta[R - 1]);
		if (sweep >= 2 && !(rate < 1.0)) return R_NilValue;
		const double powers = rate > 0.0 ? std::log(1e-6 / (25.0 * n)) / (2.0 * std::log(rate)) : 1.0;
		if (sweep >= 2 && powers > max_sweeps - 1) return R_NilValue;
		if (sweep >= 2 && worst <= 1e-13 && sweep - 1 >= powers) {
			const double tol = 1e-6 * radius;
			for (int k = 0; k < R; ++k) {
				if (std::fabs(theta[k]) - std::fabs(theta[k + 1]) <= tol) return R_NilValue;
			}
			// the largest entry of each vector positive
			for (int k = 0; k < p; ++k) {
				double* xk = x.data() + (std::size_t) n * k;
				int imax = 0;
				for (int i = 1; i < n; ++i) if (std::fabs(xk[i]) > std::fabs(xk[imax])) imax = i;
				if (xk[imax] < 0.0) for (int i = 0; i < n; ++i) xk[i] = -xk[i];
			}
			NumericVector values(R);
			NumericMatrix vectors(n, R), basis(n, p);
			for (int k = 0; k < R; ++k) values[k] = theta[k];
			std::copy(x.begin(), x.begin() + (std::size_t) n * R, vectors.begin());
			std::copy(x.begin(), x.end(), basis.begin());
			return List::create(Named("values") = values, Named("vectors") = vectors, Named("basis") = basis);
		}
		// give up where the residuals need more sweeps than are left, or stall
		if (sweep >= 2 && worst > 1e-13 && rate > 0.0 && std::log(1e-13 / worst) / std::log(rate) > max_sweeps - sweep) {
			return R_NilValue;
		}
		if (sweep >= 3 && worst > 1e-13 && res_prev > 0.0 && worst > 0.7 * res_prev) {
			if (++slow >= 3) return R_NilValue;
		} else {
			slow = 0;
		}
		res_prev = worst;
		// the next block spans A times the Ritz vectors
		q.swap(ax);
		orthonormal(n, p, q, next_probe);
	}
	return R_NilValue;
}
