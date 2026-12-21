// The R side of the compiled kernels of the fast routes (ae_*.cpp, dynamic_eb_*.cpp): the checks and views of
// their vector arguments, the outer quadrature rules of a cell expectation, the columns of a kernel's result and
// the small symmetric eigenproblem. Each is used before or after a kernel's loop, never inside it, so the loops
// themselves stay free of the R API.

#ifndef LAME_AE_KERNEL_ARGS_H
#define LAME_AE_KERNEL_ARGS_H

#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
# define FCONE
#endif
#include <algorithm>
#include <cstddef>
#include <vector>
#include "ae_pln.h"

namespace lame_ae {

// a vector that is either of full length or a scalar to recycle
template <class RV, class T>
struct RecycledVec {
	const T* p;
	std::ptrdiff_t stride;
	RecycledVec(const RV& x, std::size_t n, const char* name) {
		if (x.size() == 1 && n != 1) {
			stride = 0;
		} else if ((std::size_t) x.size() == n) {
			stride = 1;
		} else {
			Rcpp::stop("Incompatible lengths: '%s' has %d elements, expected %d.", name, (int) x.size(), (int) n);
		}
		p = x.begin();
	}
	T operator()(std::ptrdiff_t i) const { return p[stride * i]; }
};

typedef RecycledVec<Rcpp::NumericVector, double> Vec;
typedef RecycledVec<Rcpp::IntegerVector, int> IVec;

// the inner Gauss-Hermite rule of the Poisson-lognormal cell (nodes and log weights)
inline void check_pln_rule(const Rcpp::NumericVector& zk, const Rcpp::NumericVector& lwk) {
	if (zk.size() < 1 || zk.size() > kPlnMaxNodes || zk.size() != lwk.size()) {
		Rcpp::stop("The inner quadrature rule must have between 1 and %d nodes.", kPlnMaxNodes);
	}
}

// the outer Gauss-Hermite rules of a predictor N(m, v) (zo, wo: lists of the rules; vcut: the variances above which a
// cell takes the next rule)
struct OuterRules {
	int nrule;
	std::vector<const double*> gz, gw;
	std::vector<int> gk;
	std::vector<Rcpp::NumericVector> zs, ws;
	const double* vc;
	OuterRules(const Rcpp::List& zo, const Rcpp::List& wo, const Rcpp::NumericVector& vcut) : nrule(zo.size()) {
		if (nrule < 1 || wo.size() != nrule || vcut.size() != nrule - 1) Rcpp::stop("The outer quadrature rules are not valid.");
		gz.resize(nrule);
		gw.resize(nrule);
		gk.resize(nrule);
		zs.resize(nrule);
		ws.resize(nrule);
		for (int r = 0; r < nrule; ++r) {
			zs[r] = Rcpp::as<Rcpp::NumericVector>(zo[r]);
			ws[r] = Rcpp::as<Rcpp::NumericVector>(wo[r]);
			if (zs[r].size() < 1 || zs[r].size() != ws[r].size()) Rcpp::stop("The outer quadrature rules are not valid.");
			gz[r] = zs[r].begin();
			gw[r] = ws[r].begin();
			gk[r] = (int) zs[r].size();
		}
		vc = vcut.begin();
	}
	// the rule of a cell whose predictor variance is vi: the first when vi is at most vcut[0], and so on
	int pick(double vi) const {
		int rule = 0;
		while (rule < nrule - 1 && vi > vc[rule]) ++rule;
		return rule;
	}
};

// `nout` result columns of length n and their data pointers
inline void alloc_columns(int nout, R_xlen_t n, std::vector<Rcpp::NumericVector>& out, std::vector<double*>& op) {
	out.resize(nout);
	op.resize(nout);
	for (int j = 0; j < nout; ++j) {
		out[j] = Rcpp::NumericVector(n);
		op[j] = out[j].begin();
	}
}

// the result of an expectation of the pair problem over the predictors (Fisher information): 6 columns, 12 with
// `deriv`, 19 with `rho_deriv`
inline Rcpp::List pair_expect_list(const std::vector<Rcpp::NumericVector>& out, bool deriv, bool rho_deriv) {
	using Rcpp::Named;
	Rcpp::List res = Rcpp::List::create(Named("ell") = out[0], Named("psi1") = out[1], Named("psi2") = out[2],
	                                    Named("I11") = out[3], Named("I22") = out[4], Named("I12") = out[5]);
	if (deriv) {
		res["I11a"] = out[6]; res["I11b"] = out[7]; res["I22a"] = out[8];
		res["I22b"] = out[9]; res["I12a"] = out[10]; res["I12b"] = out[11];
	}
	if (rho_deriv) {
		res["s0"] = out[12]; res["rc0"] = out[13]; res["psi1r"] = out[14]; res["psi2r"] = out[15];
		res["I11r"] = out[16]; res["I22r"] = out[17]; res["I12r"] = out[18];
	}
	return res;
}

// eigenpairs of a small symmetric matrix (lower triangle of h, overwritten), ascending, by the LAPACK routine that R's
// eigen() calls (dsyevr, all eigenvalues); false on failure
inline bool small_eigen(int p, std::vector<double>& h, std::vector<double>& val, std::vector<double>& vec) {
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

}  // namespace lame_ae

#endif
