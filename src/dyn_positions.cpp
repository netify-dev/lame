// no floating-point contraction in this file: the draws do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
// posterior sds of the reported dynamic_uv positions: each draw's period product is factored
// and matched onto them (a rotation when directed, column matching when symmetric or bipartite)

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {

using arma::mat;
using arma::vec;

struct pairs_t {
	mat u, v;
	vec d;
};

// leading pairs of a core: singular pairs, or for symmetric the n_pos positive and k - n_pos
// negative eigenpairs
pairs_t core_pairs(const mat& P, int k, int kind, int n_pos) {
	pairs_t pr;
	if (kind == 1) {
		vec ev;
		mat evec;
		arma::eig_sym(ev, evec, 0.5 * (P + P.t()));
		std::vector<arma::uword> pos, neg;
		for (arma::uword i = 0; i < ev.n_elem; i++) {
			if (ev(i) > 0) pos.push_back(i);
			else if (ev(i) < 0) neg.push_back(i);
		}
		std::sort(pos.begin(), pos.end(), [&](arma::uword a, arma::uword b) { return ev(a) > ev(b); });
		std::sort(neg.begin(), neg.end(), [&](arma::uword a, arma::uword b) { return ev(a) < ev(b); });
		std::vector<arma::uword> pick;
		for (int i = 0; i < std::min(n_pos, (int) pos.size()); i++) pick.push_back(pos[i]);
		for (int i = 0; i < std::min(k - n_pos, (int) neg.size()); i++) pick.push_back(neg[i]);
		arma::uvec pk(pick);
		pr.u = evec.cols(pk);
		pr.v = pr.u;
		pr.d = ev.elem(pk);
		return pr;
	}
	mat su, sv;
	vec sd;
	arma::svd(su, sd, sv, P);
	pr.u = su.head_cols(k);
	pr.v = sv.head_cols(k);
	pr.d = sd.head(k);
	return pr;
}

// orthonormal basis of the columns of A (qr.Q of the thin decomposition)
mat basis(const mat& A) {
	mat Q, R;
	arma::qr_econ(Q, R, A);
	return Q;
}

// rotation of X onto Y (orthogonal procrustes, .dyn_rotation)
mat rotation(const mat& X, const mat& Y) {
	mat M = X.t() * Y;
	if (!M.is_finite()) return arma::eye(X.n_cols, X.n_cols);
	mat su, sv;
	vec sd;
	arma::svd(su, sd, sv, M);
	return su * sv.t();
}

} // namespace

// [[Rcpp::export(name = ".dyn_pos_moments_cpp", rng = false)]]
Rcpp::List dyn_pos_moments_cpp(Rcpp::NumericVector Ud, Rcpp::NumericVector Vd, Rcpp::NumericVector Gd, Rcpp::IntegerVector keep,
	arma::cube U_ref, arma::cube V_ref, Rcpp::List rows_u, Rcpp::List cols_v, int kind, int k, int n_pos, arma::vec scale,
	double side, arma::vec col_sign) {
	const int n_u = U_ref.n_rows, R_u = U_ref.n_cols, T = U_ref.n_slices;
	const int n_v = V_ref.n_rows, R_v = V_ref.n_cols;
	const size_t su = (size_t) n_u * R_u, sv = (size_t) n_v * R_v;
	arma::cube U_sum(n_u, R_u, T, arma::fill::zeros), U_sq(n_u, R_u, T, arma::fill::zeros);
	arma::cube V_sum(n_v, R_v, T, arma::fill::zeros), V_sq(n_v, R_v, T, arma::fill::zeros);
	std::vector<arma::uvec> ru(T), cv(T);
	for (int t = 0; t < T; t++) {
		Rcpp::IntegerVector a = rows_u[t], b = cols_v[t];
		ru[t] = arma::conv_to<arma::uvec>::from(Rcpp::as<std::vector<int>>(a)) - 1;
		cv[t] = arma::conv_to<arma::uvec>::from(Rcpp::as<std::vector<int>>(b)) - 1;
	}
	const int K = k;
	const double ninf = -std::numeric_limits<double>::infinity();
	// first-period strengths of each kept draw, in the order of the reported dimensions
	Rcpp::NumericMatrix d_draws(keep.size(), K);
	std::fill(d_draws.begin(), d_draws.end(), NA_REAL);
	int s_row = -1;
	for (int s : keep) {
		const size_t s0 = (size_t) (s - 1);
		s_row++;
		mat G = kind == 2 ? mat(Gd.begin() + s0 * R_u * R_v, R_u, R_v) : arma::eye(R_u, R_u);
		for (int t = 0; t < T; t++) {
			const mat Us(Ud.begin() + (s0 * T + t) * su, n_u, R_u);
			const mat Vs(Vd.begin() + (s0 * T + t) * sv, n_v, R_v);
			// leading pairs of the draw's product from small decompositions (.dyn_draw_pairs)
			const mat qu = basis(Us);
			pairs_t pr;
			if (kind == 1) {
				const mat core = (qu.t() * Us) * (qu.t() * Vs).t();
				pr = core_pairs(core, k, kind, n_pos);
				pr.u = qu * pr.u;
				pr.v = pr.u;
			} else {
				const mat qv = basis(Vs);
				const mat core = (qu.t() * Us) * G * (qv.t() * Vs).t();
				pr = core_pairs(core, k, kind, n_pos);
				pr.u = qu * pr.u;
				pr.v = qv * pr.v;
			}
			if (t == 0) {
				if (kind == 1) {
					int ip = 0, in = 0;
					std::vector<double> pos, neg;
					for (arma::uword i = 0; i < pr.d.n_elem; i++) {
						if (pr.d(i) > 0) pos.push_back(pr.d(i));
						else if (pr.d(i) < 0) neg.push_back(-pr.d(i));
					}
					for (int j = 0; j < K; j++) {
						const bool positive = col_sign.n_elem == 0 || col_sign(j) > 0;
						if (positive) { if (ip < (int) pos.size()) d_draws(s_row, j) = pos[ip]; ip++; }
						else { if (in < (int) neg.size()) d_draws(s_row, j) = neg[in]; in++; }
					}
				} else {
					for (int j = 0; j < std::min(K, (int) pr.d.n_elem); j++) d_draws(s_row, j) = pr.d(j);
				}
			}
			mat Uc(n_u, R_u, arma::fill::zeros), Vc(n_v, R_v, arma::fill::zeros);
			const mat ref_U = U_ref.slice(t), ref_V = V_ref.slice(t);
			if (kind == 0) {
				const int kk = (int) pr.d.n_elem;
				for (int j = 0; j < kk; j++) {
					const double w = std::sqrt(std::max(pr.d(j), 0.0));
					Uc.col(j) = pr.u.col(j) * w;
					Vc.col(j) = pr.v.col(j) * w;
				}
				const mat X = arma::join_cols(Uc.rows(ru[t]), Vc.rows(cv[t]));
				const mat Y = arma::join_cols(ref_U.rows(ru[t]), ref_V.rows(cv[t]));
				const mat Q = rotation(X, Y);
				Uc = Uc * Q;
				Vc = Vc * Q;
			} else {
				// each column takes the pair that agrees most with the reference column, then its fixed scale
				const int kp = (int) pr.d.n_elem;
				mat agree = pr.u.rows(ru[t]).t() * ref_U.cols(0, K - 1).eval().rows(ru[t]);
				if (kind != 1) agree += pr.v.rows(cv[t]).t() * ref_V.cols(0, K - 1).eval().rows(cv[t]);
				agree.elem(arma::find_nonfinite(agree)).zeros();
				mat score(kp, K);
				for (int i = 0; i < kp; i++)
					for (int j = 0; j < K; j++) {
						const bool ok = col_sign.n_elem == 0 || ((pr.d(i) > 0) - (pr.d(i) < 0)) == (int) col_sign(j);
						score(i, j) = ok ? std::fabs(agree(i, j)) : ninf;
					}
				std::vector<int> pair_of(K, -1);
				std::vector<double> flip(K, 1.0);
				for (int step = 0; step < std::min(kp, K); step++) {
					double best = ninf;
					int bi = -1, bj = -1;
					// the first maximum in column order, as which(arr.ind = TRUE)[1, ]
					for (int j = 0; j < K; j++)
						for (int i = 0; i < kp; i++)
							if (score(i, j) > best) {
								best = score(i, j);
								bi = i;
								bj = j;
							}
					if (bi < 0 || !std::isfinite(best)) break;
					pair_of[bj] = bi;
					flip[bj] = agree(bi, bj) < 0 ? -1.0 : 1.0;
					score.row(bi).fill(ninf);
					score.col(bj).fill(ninf);
				}
				for (int j = 0; j < K; j++) {
					const int p = pair_of[j];
					if (p < 0 || scale(j) == 0 || pr.d(p) / scale(j) <= 0) continue;
					const double w = flip[j] * std::sqrt(pr.d(p) / scale(j));
					Uc.col(j) = pr.u.col(p) * w * side;
					Vc.col(j) = pr.v.col(p) * w / side;
				}
			}
			U_sum.slice(t) += Uc;
			U_sq.slice(t) += Uc % Uc;
			V_sum.slice(t) += Vc;
			V_sq.slice(t) += Vc % Vc;
		}
	}
	return Rcpp::List::create(Rcpp::Named("U_sum") = U_sum, Rcpp::Named("U_sq") = U_sq, Rcpp::Named("V_sum") = V_sum,
		Rcpp::Named("V_sq") = V_sq, Rcpp::Named("d_draws") = d_draws);
}
