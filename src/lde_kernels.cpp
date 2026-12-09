// no floating-point contraction in this file: the results do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
// dense products of the dynamic empirical-bayes fit: each element sums its products in index order
// from zero, as the reference blas does for R's own product, and each output column is written by
// one thread, so the result is that of R at any number of threads

#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
# define FCONE
#endif
#include <cmath>
#include <cstring>
#include <vector>
#include "ae_kernels.h"

using namespace Rcpp;
using namespace lame_ae;

namespace {

// a plain double matrix with finite entries and no dimnames; R's own operation takes the rest
bool plain_matrix(SEXP x) {
	if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x)) return false;
	if (!Rf_isNull(Rf_getAttrib(x, R_DimNamesSymbol))) return false;
	const double* p = REAL(x);
	const R_xlen_t n = Rf_xlength(x);
	for (R_xlen_t i = 0; i < n; ++i) {
		if (!std::isfinite(p[i])) return false;
	}
	return true;
}

int threads_for(double flops, int ncol_tiles, int threads) {
	if (flops < 2e6 || ncol_tiles < 2) return 1;
	return std::min(resolve_threads(threads), ncol_tiles);
}

// c = op(a) op(b), an m x n result over k terms; lda and ldb are the stored leading dimensions
template <bool TA, bool TB>
void mm_kernel(const double* a, int lda, const double* b, int ldb, double* c, int m, int n, int k, int nt) {
	const int nj = (n + 3) / 4;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static) if (nt > 1)
#endif
	for (int jt = 0; jt < nj; ++jt) {
		const int j = 4 * jt;
		auto A = [&](int i, int l) -> double {
			return TA ? a[(std::size_t) l + (std::size_t) i * lda] : a[(std::size_t) i + (std::size_t) l * lda];
		};
		auto B = [&](int l, int jj) -> double {
			return TB ? b[(std::size_t) jj + (std::size_t) l * ldb] : b[(std::size_t) l + (std::size_t) jj * ldb];
		};
		if (j + 4 <= n) {
			int i = 0;
			for (; i + 4 <= m; i += 4) {
				double c00 = 0, c10 = 0, c20 = 0, c30 = 0, c01 = 0, c11 = 0, c21 = 0, c31 = 0;
				double c02 = 0, c12 = 0, c22 = 0, c32 = 0, c03 = 0, c13 = 0, c23 = 0, c33 = 0;
				for (int l = 0; l < k; ++l) {
					const double a0 = A(i, l), a1 = A(i + 1, l), a2 = A(i + 2, l), a3 = A(i + 3, l);
					const double b0 = B(l, j), b1 = B(l, j + 1), b2 = B(l, j + 2), b3 = B(l, j + 3);
					c00 += a0 * b0; c10 += a1 * b0; c20 += a2 * b0; c30 += a3 * b0;
					c01 += a0 * b1; c11 += a1 * b1; c21 += a2 * b1; c31 += a3 * b1;
					c02 += a0 * b2; c12 += a1 * b2; c22 += a2 * b2; c32 += a3 * b2;
					c03 += a0 * b3; c13 += a1 * b3; c23 += a2 * b3; c33 += a3 * b3;
				}
				double* cp = c + (std::size_t) i + (std::size_t) j * m;
				cp[0] = c00; cp[1] = c10; cp[2] = c20; cp[3] = c30; cp += m;
				cp[0] = c01; cp[1] = c11; cp[2] = c21; cp[3] = c31; cp += m;
				cp[0] = c02; cp[1] = c12; cp[2] = c22; cp[3] = c32; cp += m;
				cp[0] = c03; cp[1] = c13; cp[2] = c23; cp[3] = c33;
			}
			for (; i < m; ++i) {
				for (int jj = j; jj < j + 4; ++jj) {
					double s = 0;
					for (int l = 0; l < k; ++l) s += A(i, l) * B(l, jj);
					c[(std::size_t) i + (std::size_t) jj * m] = s;
				}
			}
		} else {
			for (int jj = j; jj < n; ++jj) {
				for (int i = 0; i < m; ++i) {
					double s = 0;
					for (int l = 0; l < k; ++l) s += A(i, l) * B(l, jj);
					c[(std::size_t) i + (std::size_t) jj * m] = s;
				}
			}
		}
	}
}

} // namespace

// op(a) op(b) with op the transpose where `ta` or `tb` is set (a %*% b, crossprod, tcrossprod);
// NULL when an input is not a plain finite double matrix or the dimensions do not conform
// [[Rcpp::export(rng = false)]]
SEXP lde_mm_cpp(SEXP a, SEXP b, bool ta = false, bool tb = false, int threads = 1) {
	if (ta && tb) return R_NilValue;
	if (!plain_matrix(a) || !plain_matrix(b)) return R_NilValue;
	const int ar = Rf_nrows(a), ac = Rf_ncols(a), br = Rf_nrows(b), bc = Rf_ncols(b);
	const int m = ta ? ac : ar;
	const int k = ta ? ar : ac;
	const int kb = tb ? bc : br;
	const int n = tb ? br : bc;
	if (k != kb || m == 0 || n == 0 || k == 0) return R_NilValue;
	NumericMatrix out(m, n);
	const int nt = threads_for(2.0 * m * n * k, (n + 3) / 4, threads);
	const double* pa = REAL(a);
	const double* pb = REAL(b);
	double* pc = out.begin();
	if (ta) {
		mm_kernel<true, false>(pa, ar, pb, br, pc, m, n, k, nt);
	} else if (tb) {
		mm_kernel<false, true>(pa, ar, pb, br, pc, m, n, k, nt);
	} else {
		mm_kernel<false, false>(pa, ar, pb, br, pc, m, n, k, nt);
	}
	return out;
}

// backsolve(r, x, transpose = TRUE) for an upper-triangular r: solves r' z = x column by column in
// the order of the reference blas (dtrsm); NULL where backsolve() itself is to be called
// [[Rcpp::export(rng = false)]]
SEXP lde_backsolve_t_cpp(SEXP r, SEXP x, int threads = 1) {
	if (!plain_matrix(r) || !plain_matrix(x)) return R_NilValue;
	const int nrr = Rf_nrows(r), k = Rf_ncols(r), nrx = Rf_nrows(x), ncx = Rf_ncols(x);
	if (k <= 0 || k > nrr || k > nrx || ncx == 0) return R_NilValue;
	const double* rr = REAL(r);
	for (int i = 0; i < k; ++i) {
		if (rr[(std::size_t) i * (nrr + 1)] == 0.0) return R_NilValue;
	}
	NumericMatrix out(k, ncx);
	const double* px = REAL(x);
	double* pz = out.begin();
	for (int j = 0; j < ncx; ++j) {
		std::memcpy(pz + (std::size_t) j * k, px + (std::size_t) j * nrx, (std::size_t) k * sizeof(double));
	}
	const int nt = threads_for((double) k * k * ncx, ncx, threads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static) if (nt > 1)
#endif
	for (int j = 0; j < ncx; ++j) {
		double* bj = pz + (std::size_t) j * k;
		for (int i = 0; i < k; ++i) {
			const double* ri = rr + (std::size_t) i * nrr;
			double temp = bj[i];
			for (int l = 0; l < i; ++l) temp -= ri[l] * bj[l];
			temp /= ri[i];
			bj[i] = temp;
		}
	}
	return out;
}

namespace {

// a list of plain matrices of one shape (rows, cols), else false
bool plain_list(const List& x, int& rows, int& cols) {
	rows = -1;
	cols = -1;
	for (R_xlen_t t = 0; t < x.size(); ++t) {
		SEXP m = x[t];
		if (!plain_matrix(m)) return false;
		if (t == 0) {
			rows = Rf_nrows(m);
			cols = Rf_ncols(m);
		} else if (Rf_nrows(m) != rows || Rf_ncols(m) != cols) {
			return false;
		}
	}
	return x.size() > 0 && rows > 0 && cols > 0;
}

bool finite_span(const double* x, R_xlen_t n) {
	for (R_xlen_t i = 0; i < n; ++i) {
		if (!std::isfinite(x[i])) return false;
	}
	return true;
}

bool finite_vector(const NumericVector& b) {
	for (R_xlen_t i = 0; i < b.size(); ++i) {
		if (!std::isfinite(b[i])) return false;
	}
	return b.size() > 0;
}

} // namespace

// the recursion of .lde_xx_solve(), b recycled as R does; NULL where the R code runs
// [[Rcpp::export(rng = false)]]
SEXP lde_xx_solve_cpp(const List& Si, const List& C, const NumericVector& b, int threads = 1) {
	const int Tt = Si.size();
	int qs, qs2, r, rr;
	if (Tt == 0 || C.size() != Tt || !plain_list(Si, qs, qs2) || qs != qs2) return R_NilValue;
	if (!plain_list(C, rr, r) || rr != qs || !finite_vector(b)) return R_NilValue;
	const R_xlen_t len = (R_xlen_t) qs * r;
	const R_xlen_t nb = b.size();
	if (len % nb != 0) return R_NilValue;
	const double* pb = b.begin();
	const int nt = threads_for(2.0 * qs * qs * r, (r + 3) / 4, threads);
	std::vector<std::vector<double>> w(Tt, std::vector<double>(len));
	std::vector<double> tmp(len);
	std::memcpy(w[0].data(), REAL(C[0]), len * sizeof(double));
	for (int t = 1; t < Tt; ++t) {
		// a non-finite intermediate takes R's own product from the start
		if (!finite_span(w[t - 1].data(), len)) return R_NilValue;
		mm_kernel<false, false>(REAL(Si[t - 1]), qs, w[t - 1].data(), qs, tmp.data(), qs, r, qs, nt);
		const double* ct = REAL(C[t]);
		double* wt = w[t].data();
		for (R_xlen_t k = 0; k < len; ++k) wt[k] = ct[k] + pb[k % nb] * tmp[k];
	}
	if (!finite_span(w[Tt - 1].data(), len)) return R_NilValue;
	List Y(Tt);
	NumericMatrix last(qs, r);
	mm_kernel<false, false>(REAL(Si[Tt - 1]), qs, w[Tt - 1].data(), qs, last.begin(), qs, r, qs, nt);
	Y[Tt - 1] = last;
	for (int t = Tt - 2; t >= 0; --t) {
		const double* yn = REAL(Y[t + 1]);
		const double* wt = w[t].data();
		for (R_xlen_t k = 0; k < len; ++k) tmp[k] = wt[k] + pb[k % nb] * yn[k];
		if (!finite_span(tmp.data(), len)) return R_NilValue;
		NumericMatrix yt(qs, r);
		mm_kernel<false, false>(REAL(Si[t]), qs, tmp.data(), qs, yt.begin(), qs, r, qs, nt);
		Y[t] = yt;
	}
	return Y;
}

// the backward recursion of .lde_omega(), the lag sums in long double as colSums() takes them;
// NULL where the R code runs
// [[Rcpp::export(rng = false)]]
SEXP lde_omega_cpp(const List& Si, const NumericVector& b, bool lag = true, int threads = 1) {
	const int Tt = Si.size();
	int qs, qs2;
	if (Tt == 0 || !plain_list(Si, qs, qs2) || qs != qs2 || !finite_vector(b)) return R_NilValue;
	const R_xlen_t len = (R_xlen_t) qs * qs;
	const R_xlen_t nb = b.size();
	if (len % nb != 0) return R_NilValue;
	const double* pb = b.begin();
	const int nt = threads_for(2.0 * qs * qs * qs, (qs + 3) / 4, threads);
	List Om(Tt);
	List Ol(std::max(Tt - 1, 0));
	Om[Tt - 1] = Si[Tt - 1];
	std::vector<double> Z(len), M(len);
	for (int t = Tt - 2; t >= 0; --t) {
		const double* st = REAL(Si[t]);
		const double* on = REAL(Om[t + 1]);
		if (!finite_span(on, len)) return R_NilValue;
		for (R_xlen_t k = 0; k < len; ++k) Z[k] = pb[k % nb] * st[k];
		if (!finite_span(Z.data(), len)) return R_NilValue;
		if (lag) {
			NumericVector lt(qs);
			for (int j = 0; j < qs; ++j) {
				long double s = 0;
				for (int i = 0; i < qs; ++i) {
					const R_xlen_t k = (R_xlen_t) i + (R_xlen_t) j * qs;
					const double zk = Z[k] * on[k];
					s += zk;
				}
				lt[j] = (double) s;
			}
			Ol[t] = lt;
		}
		mm_kernel<false, false>(on, qs, Z.data(), qs, M.data(), qs, qs, qs, nt);
		if (!finite_span(M.data(), len)) return R_NilValue;
		NumericMatrix ot(qs, qs);
		mm_kernel<true, false>(Z.data(), qs, M.data(), qs, ot.begin(), qs, qs, qs, nt);
		double* po = ot.begin();
		for (R_xlen_t k = 0; k < len; ++k) po[k] = st[k] + po[k];
		Om[t] = ot;
	}
	return List::create(Named("diag") = Om, Named("lag") = Ol);
}

// colSums(X_t^2) and colSums(X_t * X_t+1) of .lde_posterior() in long double as colSums() takes
// them, X_t = backsolve(chz, t(Y_t), transpose = TRUE); NULL where the R code runs
// [[Rcpp::export(rng = false)]]
SEXP lde_post_sums_cpp(SEXP chz, const List& Y, int threads = 1) {
	const int Tt = Y.size();
	int qs, r;
	if (Tt == 0 || !plain_matrix(chz) || !plain_list(Y, qs, r)) return R_NilValue;
	const int nrr = Rf_nrows(chz), k = Rf_ncols(chz);
	if (k != r || k > nrr) return R_NilValue;
	const double* rr = REAL(chz);
	for (int i = 0; i < k; ++i) {
		if (rr[(std::size_t) i * (nrr + 1)] == 0.0) return R_NilValue;
	}
	NumericMatrix vs(qs, Tt);
	NumericMatrix cl(qs, std::max(Tt - 1, 0));
	std::vector<const double*> py(Tt);
	for (int t = 0; t < Tt; ++t) py[t] = REAL(Y[t]);
	const int nt = threads_for((double) k * k * qs * Tt, qs, threads);
	double* pvs = vs.begin();
	double* pcl = cl.begin();
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if (nt > 1)
#endif
	{
		std::vector<double> x((std::size_t) k * Tt);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
		for (int j = 0; j < qs; ++j) {
			for (int t = 0; t < Tt; ++t) {
				double* xt = x.data() + (std::size_t) t * k;
				// column j of t(Y_t) is row j of Y_t
				for (int i = 0; i < k; ++i) xt[i] = py[t][(std::size_t) j + (std::size_t) i * qs];
				for (int i = 0; i < k; ++i) {
					const double* ri = rr + (std::size_t) i * nrr;
					double temp = xt[i];
					for (int l = 0; l < i; ++l) temp -= ri[l] * xt[l];
					temp /= ri[i];
					xt[i] = temp;
				}
				long double s = 0;
				for (int i = 0; i < k; ++i) {
					const double sq = xt[i] * xt[i];
					s += sq;
				}
				pvs[(std::size_t) j + (std::size_t) t * qs] = (double) s;
			}
			for (int t = 0; t + 1 < Tt; ++t) {
				const double* xa = x.data() + (std::size_t) t * k;
				const double* xb = x.data() + (std::size_t) (t + 1) * k;
				long double s = 0;
				for (int i = 0; i < k; ++i) {
					const double pr = xa[i] * xb[i];
					s += pr;
				}
				pcl[(std::size_t) j + (std::size_t) t * qs] = (double) s;
			}
		}
	}
	return List::create(Named("vs") = vs, Named("cl") = cl);
}

namespace {

// chol(): the upper factor of the leading n x n block of s (leading dimension lds) by dpotrf, the
// lower triangle zero; false where chol() would fail
bool chol_upper(const double* s, int lds, int n, double* out) {
	for (int j = 0; j < n; ++j) {
		for (int i = 0; i < n; ++i) out[(std::size_t) i + (std::size_t) j * n] = i <= j ? s[(std::size_t) i + (std::size_t) j * lds] : 0.0;
	}
	int info = 0;
	F77_CALL(dpotrf)("U", &n, out, &n, &info FCONE);
	return info == 0;
}

// chol2inv() of an upper factor by dpotri, the lower triangle mirrored; false where it would fail
bool chol_inverse(const double* ch, int n, double* out) {
	for (int j = 0; j < n; ++j) {
		for (int i = 0; i <= j; ++i) out[(std::size_t) i + (std::size_t) j * n] = ch[(std::size_t) i + (std::size_t) j * n];
	}
	int info = 0;
	F77_CALL(dpotri)("U", &n, out, &n, &info FCONE);
	if (info != 0) return false;
	for (int j = 0; j < n; ++j) {
		for (int i = j + 1; i < n; ++i) out[(std::size_t) i + (std::size_t) j * n] = out[(std::size_t) j + (std::size_t) i * n];
	}
	return true;
}

// 2 * sum(log(diag(ch))), the sum in long double as sum() takes it
double log_det(const double* ch, int n) {
	long double s = 0;
	for (int i = 0; i < n; ++i) {
		const double l = std::log(ch[(std::size_t) i * (n + 1)]);
		s += l;
	}
	return 2 * (double) s;
}

} // namespace

// .lde_factor() with a diagonal path-level coupling `cdiag`: forward elimination, border solve,
// the border's Schur complement, its factors and log determinants
// [[Rcpp::export(rng = false)]]
SEXP lde_factor_cpp(const List& A, const NumericVector& b, const List& C, SEXP Hzz, int nl, const List& cdiag,
                    int threads = 1) {
	const int Tt = A.size();
	int qs, qs2, r, rr;
	if (Tt == 0 || C.size() != Tt || cdiag.size() != Tt || !plain_list(A, qs, qs2) || qs != qs2) return R_NilValue;
	if (!plain_list(C, rr, r) || rr != qs || !plain_matrix(Hzz) || !finite_vector(b)) return R_NilValue;
	if (Rf_nrows(Hzz) != r || Rf_ncols(Hzz) != r || nl != qs || nl > r || b.size() != qs) return R_NilValue;
	for (int t = 0; t < Tt; ++t) {
		SEXP cd = cdiag[t];
		if (TYPEOF(cd) != REALSXP || Rf_xlength(cd) == 0 || !finite_span(REAL(cd), Rf_xlength(cd))) return R_NilValue;
		if (((R_xlen_t) nl * r) % Rf_xlength(cd) != 0) return R_NilValue;
	}
	const R_xlen_t len = (R_xlen_t) qs * qs;
	const R_xlen_t nb = b.size();
	// tcrossprod(b): b_i b_j, recycled over the period block
	const R_xlen_t nbb = nb * nb;
	if (len % nbb != 0) return R_NilValue;
	std::vector<double> bb(nbb);
	for (R_xlen_t j = 0; j < nb; ++j) {
		for (R_xlen_t i = 0; i < nb; ++i) bb[i + j * nb] = i <= j ? b[j] * b[i] : b[i] * b[j];
	}
	List Si(Tt);
	std::vector<double> S(len), ch(len);
	double logdet = 0;
	const double* prev = nullptr;
	for (int t = 0; t < Tt; ++t) {
		const double* at = REAL(A[t]);
		if (t == 0) {
			std::memcpy(S.data(), at, len * sizeof(double));
		} else {
			for (R_xlen_t k = 0; k < len; ++k) {
				const double d = bb[k % nbb] * prev[k];
				S[k] = at[k] - d;
			}
		}
		if (!chol_upper(S.data(), qs, qs, ch.data())) return R_NilValue;
		logdet = logdet + log_det(ch.data(), qs);
		NumericMatrix si(qs, qs);
		if (!chol_inverse(ch.data(), qs, si.begin())) return R_NilValue;
		Si[t] = si;
		prev = REAL(Si[t]);
	}
	SEXP Y = PROTECT(lde_xx_solve_cpp(Si, C, b, threads));
	if (Rf_isNull(Y)) {
		UNPROTECT(1);
		return R_NilValue;
	}
	List Yl(Y);
	// the border block less the levels' diagonal coupling and the other border columns' products
	const int m = r - nl;
	NumericMatrix Sz(r, r);
	std::memcpy(Sz.begin(), REAL(Hzz), (std::size_t) r * r * sizeof(double));
	double* sz = Sz.begin();
	std::vector<double> P((std::size_t) std::max(m, 1) * r);
	const int nt = threads_for(2.0 * m * r * qs, (r + 3) / 4, threads);
	for (int t = 0; t < Tt; ++t) {
		const double* yt = REAL(Yl[t]);
		const double* cd = REAL(cdiag[t]);
		const R_xlen_t ncd = Rf_xlength(cdiag[t]);
		for (int j = 0; j < r; ++j) {
			for (int i = 0; i < nl; ++i) {
				const R_xlen_t k = (R_xlen_t) i + (R_xlen_t) j * nl;
				const double d = cd[k % ncd] * yt[(std::size_t) i + (std::size_t) j * qs];
				sz[(std::size_t) i + (std::size_t) j * r] = sz[(std::size_t) i + (std::size_t) j * r] - d;
			}
		}
		if (m > 0) {
			const double* ct = REAL(C[t]) + (std::size_t) nl * qs;
			mm_kernel<true, false>(ct, qs, yt, qs, P.data(), m, r, qs, nt);
			for (int j = 0; j < r; ++j) {
				for (int i = 0; i < m; ++i) {
					double& z = sz[(std::size_t) (nl + i) + (std::size_t) j * r];
					z = z - P[(std::size_t) i + (std::size_t) j * m];
				}
			}
		}
	}
	// (Sz + t(Sz)) / 2
	std::vector<double> szt((std::size_t) r * r);
	for (int j = 0; j < r; ++j) {
		for (int i = 0; i < r; ++i) szt[(std::size_t) i + (std::size_t) j * r] = (sz[(std::size_t) i + (std::size_t) j * r] + sz[(std::size_t) j + (std::size_t) i * r]) / 2;
	}
	std::memcpy(sz, szt.data(), szt.size() * sizeof(double));
	if (!finite_span(sz, (R_xlen_t) r * r)) {
		UNPROTECT(1);
		return R_NilValue;
	}
	NumericMatrix chz(r, r), Szi(r, r), chl(nl, nl);
	if (!chol_upper(sz, r, r, chz.begin()) || !chol_inverse(chz.begin(), r, Szi.begin()) || !chol_upper(sz, r, nl, chl.begin())) {
		UNPROTECT(1);
		return R_NilValue;
	}
	List out = List::create(
		Named("Si") = Si,
		Named("Y") = Yl,
		Named("Sz") = Sz,
		Named("Szi") = Szi,
		Named("chz") = chz,
		Named("chl") = chl,
		Named("logdet_xx") = logdet,
		Named("logdet_z") = log_det(chz.begin(), r),
		Named("logdet_l") = log_det(chl.begin(), nl)
	);
	UNPROTECT(1);
	return out;
}

// the conditional blocks of .lde_posterior(): Om_t[ix, ix] + crossprod(X), X = backsolve(chl,
// t(Y_t[ix, il]), transpose = TRUE), ix the first qx and il the first nl unknowns
// [[Rcpp::export(rng = false)]]
SEXP lde_cond_cpp(SEXP chl, const List& Y, const List& Om, int qx, int nl_fac, int threads = 1) {
	const int Tt = Y.size();
	int qs, r, qo, qo2;
	if (Tt == 0 || Om.size() != Tt || !plain_matrix(chl) || !plain_list(Y, qs, r) || !plain_list(Om, qo, qo2)) return R_NilValue;
	const int nrr = Rf_nrows(chl), nl = Rf_ncols(chl);
	if (nl != nl_fac || nl > nrr || nl > r || qx < 1 || qx > qs || qx > qo || qx > qo2) return R_NilValue;
	const double* rr = REAL(chl);
	for (int i = 0; i < nl; ++i) {
		if (rr[(std::size_t) i * (nrr + 1)] == 0.0) return R_NilValue;
	}
	const int nts = threads_for((double) nl * nl * qx, qx, threads);
	const int ntm = threads_for(2.0 * qx * qx * nl, (qx + 3) / 4, threads);
	List out(Tt);
	std::vector<double> X((std::size_t) nl * qx), P((std::size_t) qx * qx);
	for (int t = 0; t < Tt; ++t) {
		const double* yt = REAL(Y[t]);
		double* px = X.data();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nts) schedule(static) if (nts > 1)
#endif
		for (int j = 0; j < qx; ++j) {
			double* xj = px + (std::size_t) j * nl;
			for (int i = 0; i < nl; ++i) xj[i] = yt[(std::size_t) j + (std::size_t) i * qs];
			for (int i = 0; i < nl; ++i) {
				const double* ri = rr + (std::size_t) i * nrr;
				double temp = xj[i];
				for (int l = 0; l < i; ++l) temp -= ri[l] * xj[l];
				temp /= ri[i];
				xj[i] = temp;
			}
		}
		mm_kernel<true, false>(X.data(), nl, X.data(), nl, P.data(), qx, qx, nl, ntm);
		const double* ot = REAL(Om[t]);
		NumericMatrix ct(qx, qx);
		double* pc = ct.begin();
		for (int j = 0; j < qx; ++j) {
			for (int i = 0; i < qx; ++i) {
				pc[(std::size_t) i + (std::size_t) j * qx] = ot[(std::size_t) i + (std::size_t) j * qo] + P[(std::size_t) i + (std::size_t) j * qx];
			}
		}
		out[t] = ct;
	}
	return out;
}
