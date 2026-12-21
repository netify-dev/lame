// no floating-point contraction in this file: the draws do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
// compiled core of ame() and lame(): the whole chain of one fit in one call
// one-mode and two-mode, one or T periods, families normal, binary, ordinal and poisson
// priors come in from R/ame_core.R; one state (cstate), one function per step, xoshiro256++ streams

// [[Rcpp::depends(RcppArmadillo)]]
#include "ame_core_common.h"
#include "core_pool.h"
#include "ae_kernels.h"
#include "r_conditions.h"
#include <algorithm>

namespace {

using namespace amek;

struct cdata {
	int two, fam; // two-mode; 0 normal, 1 binary, 2 ordinal, 3 poisson
	int nr, nc, T, p, R1, R2;        // one-mode: nr = nc, R1 = R2 = R
	size_t ncell;
	std::vector<signed char> yc; // per cell, period: 1/0 binary, 1 observed, -1 missing
	// ordinal: category code in the period (0-based); -1 missing
	std::vector<int> yv;
	// poisson: count, held as a double so counts beyond the integer range stay exact; -1 missing
	std::vector<double> yn;
	// poisson: log exposure per period (empty: none; -inf: zero exposure)
	std::vector<double> loff;
	std::vector<double> X;           // design, index ((t * p + k) * ncell + cell)
	std::vector<int> one, xk;        // constant-one slices; the others
	mat Xr, Xc, XX, XXt; // row and column totals, cross products, over all periods
	mat XrXr, XcXc, XrXc;
	vec xtot;                        // totals of each slice over cells and periods
	bool dyn_ab, dyn_uv;             // moving effects, moving positions (lame flavour)
	bool dyn_b0 = false; // intercept path (slice 0) with centred moving effects
	bool rvar, cvar, dcor; // row effects, column effects, dyadic correlation
	arma::cube Xr3, Xc3; // row, column totals per slice and period (nr/nc x p x T)
	mat xtot3;                       // totals per slice and period (p x T)
	// symmetric one-mode: one latent value per pair i < j, held in both cells; a = b, V = U diag(L)
	// the design comes in symmetrised, x*_ij = (x_ij + x_ji) / 2
	bool sym = false;
	double npair = 0;                // pairs per period, n (n - 1) / 2
	mat Xs, XXs; // actor totals of x* (n x p) and cross products over pairs
	arma::cube Xs3;                  // actor totals of each period (n x p x T)
	mat xs3;                         // totals over the pairs per slice and period (p x T)
	// time gaps between periods, gap[t - 1] from period t - 1 to t; over a gap d the ar(1) has
	// coefficient rho^d, innovation variance w (1 - rho^(2 d)); rho < 0 only with integer gaps
	// tpar: periods at an odd distance from the first; gidx / gval: each transition's distinct gap
	std::vector<double> gap;
	bool gap_unit = true, gap_int = true;
	std::vector<int> tpar, gidx;
	std::vector<double> gval;
	// kind of the moving positions' transitions: 0 ar1, 1 t (a local scale per actor, side and
	// transition, directed one-mode only), 2 snap (a reset indicator per actor, side and transition)
	int uvkind = 0;
	// moving coefficients: slices dk move, slice k at dpos[k] of the path (-1: static), sk static
	// xq[k]: row of slice k in IPX (-1: constant); block dgrp of kind gkind (0 ar1, 1 rw1, 2 Kfix)
	// and scale lam; XX3 / XXt3: cross products per period; dyn_icpt: the intercept moves
	int nd = 0, ng = 0;
	std::vector<int> dk, dpos, sk, xq, dgrp, gkind;
	vec lam;
	std::vector<mat> Kfix;
	arma::cube XX3, XXt3;
	bool dyn_icpt = false;
	// actor-specific slopes: slice pa (-1: none) times a path per row (pa_row) or column actor
	int pa = -1, npa = 0;
	bool pa_row = true;
	// has_off: moving part of the predictor kept per cell (OFF); orbit_ok: zero-mean gaussian
	// coefficient prior, so the scale orbits carry the moving coefficients
	bool has_off = false, orbit_ok = true;
	// period-specific dyadic correlation (rhot): directed one-mode normal fits, fixed positions
	bool dyn_rho = false;
	// directed one-mode: actors never observed as sender (emp_r) or as receiver (emp_c), and the
	// cells of those sides over all periods (index t * ncell + cell)
	std::vector<int> emp_r, emp_c;
	std::vector<size_t> emp_cells;
	// explicit ordinal cutpoints in the state (alpha), codes yv over all periods (0-based, -1 missing)
	// alpha_box > 0: proper prior of the joint-distribution test, cutpoints uniform below alpha_box
	bool ord_ex = false;
	double alpha_box = 0.0;
	// covariate ridges: direction m moves slice rk[m], a row (rside 0) or column (rside 1) covariate,
	// on a static coefficient (rp[m] = -1, prior row rq[m]) or path rp[m] at period rt[m] (-1: all);
	// offsets in the effects (rlev, rdev) and intercept (rb0, rb0_kind, ric) keep every predictor
	int nrd = 0, rb0_kind = 0, ric = -1;
	std::vector<int> rk, rq, rp, rt, rside;
	std::vector<vec> rlev;
	std::vector<mat> rdev;
	mat rb0;
	inline const double* xp(int t, int k) const { return X.data() + ((size_t) t * p + k) * ncell; }
};

// symmetric: the response code of a pair (i < j), from the upper cell, else the lower one
inline int pair_y(const signed char* yc, size_t ij, size_t ji) { return yc[ij] >= 0 ? yc[ij] : yc[ji]; }
inline int pair_v(const signed char* yc, const int* yv, size_t ij, size_t ji) { return yc[ij] >= 0 ? yv[ij] : yv[ji]; }
inline double pair_v(const signed char* yc, const double* yn, size_t ij, size_t ji) { return yc[ij] >= 0 ? yn[ij] : yn[ji]; }

struct cprior {
	mat iV0;
	bool beta_s2;                    // coefficient prior precision iV0 / s2 (two-mode panels)
	bool center;                     // effects constrained to sum to zero (panels)
	mat Sab0;
	double eta0, s20, nu0, rho_power;
	int rho_steps;
	mat Suv0;                        // one-mode factor prior IW(kappa0, kappa0 Suv0)
	double kappa0;
	double wG, G_cap;                // two-mode: vec(G) ~ N(0, wG I), cut at |G| <= G_cap
	bool rasab;                      // amen's rescaling move (ame, one-mode binary)
	int SS;
	double sab_tiny; // variance reported for a margin switched off (one-mode)
	int scale_every;                 // binary scale orbit every k sweeps (0: off)
	// moving effects: intercept random walk, effect deviations ar(1)
	mat iV0x; // prior precision of static coefficients but the intercept
	// first state of the intercept path ~ N(b0_mean, b0_var)
	double b0_mean = 0.0, b0_var, sb_shape, sb_scale, rab_mean, rab_sd, sab_shape, sab_scale;
	double ab_cap = inf_d; // cap on the deviations' stationary variance
	// moving positions: ar(1) per coordinate, priors on rho_uv and the stationary variance w
	// (innov: the inverse gamma w_shape, w_scale is on the innovation variance w (1 - rho_uv^2))
	double ruv_mean, ruv_sd, w_shape, w_scale, w_cap, sig_cap, box;
	bool innov = false;
	// kind t: local scales ~ gamma(t_nu / 2, rate t_nu / 2); kind snap: a reset lands on N(0, kap2 I)
	// (kap2 <= 0: kap2 = w), resets ~ bernoulli(pi_snap), pi_snap ~ beta(pi_a, pi_b)
	double t_nu = 4.0, kap2 = 0.0, pi_a = 1.0, pi_b = 9.0;
	bool cap_s2 = false; // normal response: caps w_cap, ab_cap in units of s2
	bool gauge_moves;
	bool uv_gauge_static = false; // static one-mode positions: gauge moves U A, V A^-T
	// symmetric positions: L_r ~ N(0, l_var), u_ir ~ N(0, 1 / tau_r), tau_r ~ gamma(1, rate 1/2)
	// tau_r held at 1 / n up to shrink_after; uv_split_sym: scale split of each column and its weight
	double l_var = 1.0;
	int shrink_after = 0;
	bool uv_split_sym = false;
	// moving coefficients: iVs prior precision of static slices, v0 prior variance of ar1 means and
	// rw2 / matern32 levels, m0r, b0r first state of rw1 paths; rho_beta ~ N(rb_mean, rb_sd^2) on
	// (rb_lo, rb_up), sigma_beta^2 ~ IG(sg_shape, sg_scale); pool_sigma, pool_rho pool these priors
	mat iVs;
	vec v0, m0r, b0r;
	bool v0_s2 = false, pool_sigma = false, pool_rho = false;
	double rb_mean = 0.8, rb_sd = 0.15, rb_lo = 0.0, rb_up = 0.999, sg_shape = 2.0, sg_scale = 0.04;
	// actor-specific slopes: variance ~ IG(sa_shape, sa_scale), (1 + rho) / 2 ~ beta(ra_s1, ra_s2)
	double sa_shape = 2.0, sa_scale = 1.0, ra_s1 = 2.0, ra_s2 = 2.0;
};

struct cstate {
	arma::cube Z;
	vec beta, a, b;
	mat Sab;                         // one-mode covariance of (a_i, b_i); two-mode diag(va, vb)
	double s2, rho;
	vec rhot; // dyn_rho: correlation per period (rho: their mean)
	vec s2t; // dyn_rho: error variance per period (s2: their mean)
	vec alpha;                       // ord_ex: the cutpoints (K - 1, alpha(0) = 0)
	double tau_prop = 0.5;           // ord_ex: proposal sd of the marginal cutpoint step
	mat U, V, G, Puv;
	// moving terms: a, b above are the levels when dyn_ab
	vec b0;                          // intercept path (T), dyn_ab
	mat da, db;                      // effect deviations (nr x T, nc x T)
	mat Aeff, Beff;                  // effects of each period (levels plus deviations)
	double rho_ab, sig_ab, sig_b;
	arma::cube Ud, Vd;               // positions per period (dyn_uv)
	double rho_uv, w_uv;
	// kind t: local scales of U and V (n x T); kind snap: reset indicators (n x T, period 1 zero)
	// and the reset probability; symmetric: del_v is del_u
	mat lam_u, lam_v, del_u, del_v;
	double pi_snap = 0.1;
	// draws of w_uv under a finite cap, and those where the cap cut more than half
	double cap_draws = 0, cap_hits = 0;
	// prior-bound rejections: position path outside the box (uv), G draw past its cap (g)
	bool uv_rail_now = false;
	double split_visits = 0, split_moved = 0; // scale split of static positions: visits, moves
	bool split_now = false, split_ran = false; // split of moving positions ran / moved this sweep
	double uv_rail = 0, g_rail = 0;
	vec L; // symmetric: weights of U diag(L) U'
	// moving coefficients: paths (nd x T; their beta slots held at 0), ar1 means, block persistence,
	// block innovation sd, pooled prior hyperparameters; actor-specific slopes (npa x T), their
	// persistence and innovation variance; OFF the moving part of the predictor per cell
	mat bd, th;
	vec mu, rho_g, sig_g;
	double pool_b = 0.04, pool_m = 0.0, pool_tau = 1.0, rho_a = 0.8, sig_a2 = 0.1;
	arma::cube OFF;
};

// error variance of period t (dyn_rho: its own)
inline double s2_at(const cdata& D, const cstate& S, int t) { return D.dyn_rho ? S.s2t(t) : S.s2; }

// ar(1) coefficient over a time gap d: r^d (a negative r only with integer gaps, D.gap_int)
inline double ar_pow(double r, double d) {
	if (d == 1.0) return r;
	if (r >= 0.0) return std::pow(r, d);
	const double m = std::pow(-r, d);
	return (std::llround(d) % 2) ? -m : m;
}

// transitions of the deviations over the gaps: into period t, coefficient f(t) = r^d and
// innovation variance factor q(t) = (1 - r^(2 d)) / (1 - r^2); a unit gap gives f = r, q = 1
inline void ab_trans(const cdata& D, double r, vec& f, vec& q) {
	f.zeros(D.T);
	q.ones(D.T);
	for (int t = 1; t < D.T; t++) {
		const double d = D.gap[t - 1];
		f(t) = ar_pow(r, d);
		if (d != 1.0) q(t) = (1.0 - f(t) * f(t)) / (1.0 - r * r);
	}
}

// moving coefficient m: prior variance of its ar1 mean or of its rw2 / matern32 level
// a prior precision of the coefficients (iV0, or iV0x of the static ones but the intercept), over s2 with beta_s2
inline mat beta_prior_prec(const cprior& P, const mat& iV, double s2) { return P.beta_s2 ? mat(iV / s2) : iV; }

inline double coef_v0(const cprior& P, const cstate& S, int m) { return P.v0(m) * (P.v0_s2 ? S.s2 : 1.0); }

// moving coefficient m: prior precision of its path (T x T) at persistence r and variance s2b,
// first state included (ar1 stationary, rw1 N(m0r, b0r), rw2 / matern32 level N(0, v0));
// unit: the transition part alone at unit variance and scale, without the first state's prior
inline mat coef_path_prec(const cdata& D, const cprior& P, const cstate& S, int m, double r, double s2b, bool unit = false) {
	const int T = D.T, kind = D.gkind[D.dgrp[m]];
	mat Q(T, T, arma::fill::zeros);
	if (kind == 2) {
		Q = D.Kfix[m];
	} else {
		if (kind == 0) Q(0, 0) = 1.0 - r * r;
		for (int t = 1; t < T; t++) {
			const double d = D.gap[t - 1];
			double f, q;
			if (kind == 0) {
				f = ar_pow(r, d);
				q = d == 1.0 ? 1.0 : (1.0 - f * f) / (1.0 - r * r);
			} else {
				f = 1.0;
				q = d;
			}
			Q(t, t) += 1.0 / q;
			Q(t - 1, t - 1) += f * f / q;
			Q(t, t - 1) -= f / q;
			Q(t - 1, t) -= f / q;
		}
	}
	if (unit) return Q;
	Q /= s2b * D.lam(m);
	if (kind == 1) Q(0, 0) += 1.0 / P.b0r(m);
	if (kind == 2) Q(0, 0) += 1.0 / coef_v0(P, S, m);
	return Q;
}

// the path of moving coefficient m as its prior reads it: an ar1 path less its mean
inline vec coef_dev(const cdata& D, const cstate& S, int m) {
	vec x = S.bd.row(m).t();
	if (D.gkind[D.dgrp[m]] == 0) x -= S.mu(m);
	return x;
}

inline void chol_psd(const mat& A, mat& L);

#include "ame_core_families.h"

struct cwork {
	int nb;
	std::vector<int> zb, cb;
	arma::cube EZ;
	arma::cube UVm; // U V' or U G V' per period (one slice if static)
	mat E;
	arma::cube E3; // Z minus all but the product per period (dyn_uv)
	mat rs, cs, mn1, mx0, ipx, ipxt, sc;
	vec rs_t, cs_t, mn1_t, mx0_t, ipx_t, ipxt_t;
	mat RS, CS, IPX, IPXT; // per period: row, column totals of Z - UV, X products
	double s11, s22, s12, s1, s2, sd, ss;
	arma::cube ev;
	mat etv;
	mat eu;
	vec etu, m0v, ev_r, etv_r, ee, la, ua, a_old, delta;
	std::vector<double> sc_es, sc_mm, sc_off; // scale orbit: scaled part, fixed part, dyad factor
	std::vector<signed char> sc_sg;
	std::vector<double> sc_t1, sc_t2, sc_t3; // scale orbit: per-cell terms of one evaluation
	double sc_visits = 0, sc_moved = 0, sc_evals = 0;
	int sweep = 0;                   // index of the current sweep (1-based)
	// binary Z already drawn by step_actor_move this sweep: the latent step takes only statistics
	bool z_fresh = false;
	// the lean schedule of this block (ctl$lean, R/chains.R)
	bool lean = false;
	// the joint-distribution test's stress form (ctl$geweke = 2): the joint step every sweep
	bool hmc_each = false;
	int burn = 0;                    // sweeps of burn-in (the cutpoint step's tuning)
	std::vector<xo_rng> xo;
	fwork F;                         // ordinal and poisson latent layers (families.h)
	// moving coefficients, actor-specific slopes: residual per cell (nr x nc x T) and the moving
	// slices' products with it per period (PDT: with the transposed slice, one-mode directed)
	arma::cube RR;
	mat PD, PDT;
	// dyn_rho: residual statistics per period and block (6 T x blocks), their totals (6 x T);
	// E2: the position step's residual summed over periods with weights cx_t
	mat sct, st;
	mat E2;
};

// the arrays of period t that a latent pass reads: the product U V' (one slice if static), the offset (null without
// one), Z, its mean and the observed codes; xq takes the period's slices of the covariates of the statistics
struct latent_period {
	const double* UV;
	const double* OF;
	double* Z;
	const double* EZ;
	const signed char* yc;
};

inline latent_period latent_at(const cdata& D, cstate& S, const cwork& W, int t, std::vector<const double*>& xq) {
	for (int q = 0; q < (int) xq.size(); q++) xq[q] = D.xp(t, D.xk[q]);
	return {W.UVm.slice(D.dyn_uv ? t : 0).memptr(), D.has_off ? S.OFF.slice(t).memptr() : nullptr, S.Z.slice(t).memptr(),
	        W.EZ.slice(t).memptr(), D.yc.data() + (size_t) t * D.ncell};
}

// z less the product and the offset of cell c: the part of z that the statistics of the fixed terms take
inline double uv_resid(double z, const double* UV, const double* OF, size_t c) { return z - UV[c] - (OF ? OF[c] : 0.0); }

// the statistics of one cell c with latent z and mean ez (two-mode and symmetric passes): the squared residual into ss,
// z less the product and the offset (uv_resid) into the row total rsi and the column's running total acc, and its
// products with the covariates into ipx
inline void cell_stats(double z, double ez, const double* UV, const double* OF, size_t c, const std::vector<const double*>& xq,
                       std::vector<double>& ipx, double& ss, double& rsi, double& acc) {
	const double r = z - ez;
	ss += r * r;
	const double tt = uv_resid(z, UV, OF, c);
	rsi += tt;
	acc += tt;
	for (int q = 0; q < (int) xq.size(); q++) ipx[q] += xq[q][c] * tt;
}

// latent layer: the only family-specific step

// one-mode latent step: dyad pairs with correlation rho, the diagonal from its own law;
// accumulates the statistics of s2, rho, the coefficients and the rescaling move's row extremes
template <int FAM, class RNG>
void latent_one(const cdata& D, cstate& S, cwork& W, RNG& g, int j0, int j1, int blk) {
	const int n = D.nr, nx = (int) D.xk.size();
	double rho = S.rho;
	double sdn = std::sqrt(S.s2);
	double sz = std::sqrt(1.0 - rho * rho), isz = 1.0 / sz;
	double cc = 0.5 * (std::sqrt(1.0 + rho) + std::sqrt(1.0 - rho));
	double dd = 0.5 * (std::sqrt(1.0 + rho) - std::sqrt(1.0 - rho));
	double sdiag = std::sqrt(S.s2 * (1.0 + rho));
	double* mn1 = W.mn1.colptr(blk);
	double* mx0 = W.mx0.colptr(blk);
	double s11 = 0, s22 = 0, s12 = 0, s1 = 0, s2 = 0, sdg = 0;
	const bool keep = FAM == 1 && W.z_fresh;
	std::vector<double> ipx(nx), ipxt(nx);
	std::vector<const double*> xq(nx);
	// dyn_rho: period t's correlation and residual statistics (s11, s22, s12, s1, s2, diagonal)
	double p11 = 0, p22 = 0, p12 = 0, p1 = 0, p2 = 0, pdg = 0;
	for (int t = 0; t < D.T; t++) {
		if (D.dyn_rho) {
			rho = S.rhot(t);
			sz = std::sqrt(1.0 - rho * rho);
			isz = 1.0 / sz;
			cc = 0.5 * (std::sqrt(1.0 + rho) + std::sqrt(1.0 - rho));
			dd = 0.5 * (std::sqrt(1.0 + rho) - std::sqrt(1.0 - rho));
			sdn = std::sqrt(S.s2t(t));
			sdiag = std::sqrt(S.s2t(t) * (1.0 + rho));
			p11 = p22 = p12 = p1 = p2 = pdg = 0.0;
		}
		// statistics of period t: row and column totals of Z - UV, covariate products (block accumulators); the moving
		// part of the predictor is left out of the statistics, as the product is
		const auto [UV, OF, Z, EZ, yc] = latent_at(D, S, W, t, xq);
		double* rs = W.rs.colptr(blk) + (size_t) t * n;
		double* cs = W.cs.colptr(blk) + (size_t) t * n;
		for (int q = 0; q < nx; q++) ipx[q] = ipxt[q] = 0.0;
		for (int j = j0; j < j1; j++) {
			const size_t cj = (size_t) j * n;
			double csj = 0.0, rsj = 0.0;
			for (int i = 0; i < j; i++) {
				const size_t ij = cj + i, ji = (size_t) i * n + j;
				const double ez1 = EZ[ij], ez2 = EZ[ji];
				double z1 = Z[ij], z2 = Z[ji];
				const int y1 = yc[ij], y2 = yc[ji];
				if (FAM == 1) {
					if (!keep) {
						if (y1 <= y2) {
							z1 = draw_z(g, y1, ez1 + rho * (z2 - ez2), sz, isz);
							z2 = draw_z(g, y2, ez2 + rho * (z1 - ez1), sz, isz);
						} else {
							z2 = draw_z(g, y2, ez2 + rho * (z1 - ez1), sz, isz);
							z1 = draw_z(g, y1, ez1 + rho * (z2 - ez2), sz, isz);
						}
						const double e1 = g.norm(), e2 = g.norm();
						const double p1 = ez1 + cc * e1 + dd * e2, p2 = ez2 + cc * e2 + dd * e1;
						if (sign_ok(y1, p1) && sign_ok(y2, p2)) {
							z1 = p1;
							z2 = p2;
						}
						Z[ij] = z1;
						Z[ji] = z2;
					}
					if (y1 == 1) {
						if (z1 < mn1[i]) mn1[i] = z1;
					} else if (y1 == 0) {
						if (z1 > mx0[i]) mx0[i] = z1;
					}
					if (y2 == 1) {
						if (z2 < mn1[j]) mn1[j] = z2;
					} else if (y2 == 0) {
						if (z2 > mx0[j]) mx0[j] = z2;
					}
				} else if (FAM == 3) {
					const double n1 = D.yn[(size_t) t * D.ncell + ij], n2 = D.yn[(size_t) t * D.ncell + ji];
					const double o = pois_off(D, t);
					double* exz = W.F.exz.data() + (size_t) t * D.ncell;
					if (o == 0.0) pois_pair(g, W.F, z1, z2, ez1, ez2, y1, y2, n1, n2, rho, S.s2, exz[ij], exz[ji]);
					else if (std::isfinite(o)) {
						// exposure: the poisson terms at z + log exposure
						z1 += o;
						z2 += o;
						pois_pair(g, W.F, z1, z2, ez1 + o, ez2 + o, y1, y2, n1, n2, rho, S.s2, exz[ij], exz[ji]);
						z1 -= o;
						z2 -= o;
					} else
						pois_pair(g, W.F, z1, z2, ez1, ez2, -1, -1, n1, n2, rho, S.s2, exz[ij], exz[ji]);
					Z[ij] = z1;
					Z[ji] = z2;
				} else if (FAM == 0 && (y1 < 0 || y2 < 0)) {
					if (y1 < 0 && y2 < 0) {
						const double e1 = g.norm(), e2 = g.norm();
						z1 = ez1 + sdn * (cc * e1 + dd * e2);
						z2 = ez2 + sdn * (cc * e2 + dd * e1);
					} else if (y1 < 0) {
						z1 = ez1 + rho * (z2 - ez2) + sdn * sz * g.norm();
					} else {
						z2 = ez2 + rho * (z1 - ez1) + sdn * sz * g.norm();
					}
					Z[ij] = z1;
					Z[ji] = z2;
				}
				const double r1 = z1 - ez1, r2 = z2 - ez2;
				s11 += r1 * r1;
				s22 += r2 * r2;
				s12 += r1 * r2;
				s1 += r1;
				s2 += r2;
				if (D.dyn_rho) {
					p11 += r1 * r1;
					p22 += r2 * r2;
					p12 += r1 * r2;
					p1 += r1;
					p2 += r2;
				}
				const double t1 = uv_resid(z1, UV, OF, ij), t2 = uv_resid(z2, UV, OF, ji);
				rs[i] += t1;
				csj += t1;
				rsj += t2;
				cs[i] += t2;
				for (int q = 0; q < nx; q++) {
					ipx[q] += xq[q][ij] * t1 + xq[q][ji] * t2;
					ipxt[q] += xq[q][ji] * t1 + xq[q][ij] * t2;
				}
			}
			const size_t jj = cj + j;
			const double ezd = EZ[jj];
			const double zd = keep ? Z[jj] : ezd + sdiag * g.norm();
			Z[jj] = zd;
			sdg += (zd - ezd) * (zd - ezd);
			if (D.dyn_rho) pdg += (zd - ezd) * (zd - ezd);
			const double td = uv_resid(zd, UV, OF, jj);
			rs[j] += rsj + td;
			cs[j] += csj + td;
			for (int q = 0; q < nx; q++) {
				ipx[q] += xq[q][jj] * td;
				ipxt[q] += xq[q][jj] * td;
			}
		}
		for (int q = 0; q < nx; q++) {
			W.ipx(q + nx * t, blk) += ipx[q];
			W.ipxt(q + nx * t, blk) += ipxt[q];
		}
		if (D.dyn_rho) {
			double* st = W.sct.colptr(blk) + (size_t) 6 * t;
			st[0] += p11;
			st[1] += p22;
			st[2] += p12;
			st[3] += p1;
			st[4] += p2;
			st[5] += pdg;
		}
	}
	double* sc = W.sc.colptr(blk);
	sc[0] += s11;
	sc[1] += s22;
	sc[2] += s12;
	sc[3] += s1;
	sc[4] += s2;
	sc[5] += sdg;
}

// two-mode: independent cells, truncated draws (binary) and missing cells (normal)
template <int FAM, class RNG>
void latent_two(const cdata& D, cstate& S, cwork& W, RNG& g, int j0, int j1, int blk) {
	const int nr = D.nr, nx = (int) D.xk.size();
	const double sdn = std::sqrt(S.s2);
	double ss = 0.0;
	std::vector<double> ipx(nx);
	std::vector<const double*> xq(nx);
	for (int t = 0; t < D.T; t++) {
		const auto [UV, OF, Z, EZ, yc] = latent_at(D, S, W, t, xq);
		double* rs = W.rs.colptr(blk) + (size_t) t * nr;
		double* cs = W.cs.colptr(blk) + (size_t) t * D.nc;
		for (int q = 0; q < nx; q++) ipx[q] = 0.0;
		for (int j = j0; j < j1; j++) {
			const size_t cj = (size_t) j * nr;
			double csj = 0.0;
			for (int i = 0; i < nr; i++) {
				const size_t ij = cj + i;
				const double ez = EZ[ij];
				double z = Z[ij];
				const int y = yc[ij];
				if (FAM == 1) {
					if (!W.z_fresh) z = draw_z(g, y, ez, 1.0, 1.0);
					Z[ij] = z;
				} else if (FAM == 3) {
					const double o = pois_off(D, t);
					double& exz = W.F.exz[(size_t) t * D.ncell + ij];
					if (o == 0.0) z = pois_one(g, W.F, z, ez, y, D.yn[(size_t) t * D.ncell + ij], S.s2, exz);
					else if (std::isfinite(o)) z = pois_one(g, W.F, z + o, ez + o, y, D.yn[(size_t) t * D.ncell + ij], S.s2, exz) - o;
					else z = pois_one(g, W.F, z, ez, -1, -1, S.s2, exz);
					Z[ij] = z;
				} else if (FAM == 0 && y < 0) {
					z = ez + sdn * g.norm();
					Z[ij] = z;
				}
				cell_stats(z, ez, UV, OF, ij, xq, ipx, ss, rs[i], csj);
			}
			cs[j] += csj;
		}
		for (int q = 0; q < nx; q++) W.ipx(q + nx * t, blk) += ipx[q];
	}
	W.sc(0, blk) += ss;
}

// symmetric one-mode: one latent value per pair i < j, z ~ N(eta*_ij, s2), held in both cells;
// accumulates squared residuals and the actor totals (rs) and slice products (ipx) of z - UV;
// the diagonal is not in the model and is set to its mean
template <int FAM, class RNG>
void latent_sym(const cdata& D, cstate& S, cwork& W, RNG& g, int j0, int j1, int blk) {
	const int n = D.nr, nx = (int) D.xk.size();
	const double sdn = std::sqrt(S.s2);
	double ss = 0.0;
	std::vector<double> ipx(nx);
	std::vector<const double*> xq(nx);
	for (int t = 0; t < D.T; t++) {
		const auto [UV, OF, Z, EZ, yc] = latent_at(D, S, W, t, xq);
		double* rs = W.rs.colptr(blk) + (size_t) t * n;
		for (int q = 0; q < nx; q++) ipx[q] = 0.0;
		const double* yn = D.yn.data() + (size_t) t * D.ncell;
		const double o = FAM == 3 ? pois_off(D, t) : 0.0;
		double* exz = FAM == 3 ? W.F.exz.data() + (size_t) t * D.ncell : nullptr;
		for (int j = j0; j < j1; j++) {
			const size_t cj = (size_t) j * n;
			double rsj = 0.0;
			for (int i = 0; i < j; i++) {
				const size_t ij = cj + i, ji = (size_t) i * n + j;
				const double ez = EZ[ij];
				double z = Z[ij];
				if (FAM == 1) {
					z = draw_z(g, pair_y(yc, ij, ji), ez, 1.0, 1.0);
				} else if (FAM == 3) {
					const int y = pair_y(yc, ij, ji);
					const double cnt = y >= 0 ? pair_v(yc, yn, ij, ji) : -1.0;
					if (o == 0.0) z = pois_cell(g, W.F, z, ez, S.s2, y, cnt, exz[ij]);
					else if (std::isfinite(o)) z = pois_cell(g, W.F, z + o, ez + o, S.s2, y, cnt, exz[ij]) - o;
					else z = pois_cell(g, W.F, z, ez, S.s2, -1, -1, exz[ij]);
					exz[ji] = exz[ij];
				} else if (FAM == 0 && pair_y(yc, ij, ji) < 0) {
					z = ez + sdn * g.norm();
				}
				Z[ij] = z;
				Z[ji] = z;
				cell_stats(z, ez, UV, OF, ij, xq, ipx, ss, rs[i], rsj);
			}
			rs[j] += rsj;
			Z[cj + j] = EZ[cj + j];
		}
		for (int q = 0; q < nx; q++) W.ipx(q + nx * t, blk) += ipx[q];
	}
	W.sc(0, blk) += ss;
}

// totals over periods of the per-period statistics (the steps of the fixed terms read these)
inline void stat_totals(cwork& W) {
	W.rs_t = arma::sum(W.RS, 1);
	W.cs_t = arma::sum(W.CS, 1);
	if (!W.IPX.is_empty()) {
		W.ipx_t = arma::sum(W.IPX, 1);
		W.ipxt_t = arma::sum(W.IPXT, 1);
	}
}

template <int FAM> void step_latent(const cdata& D, cstate& S, cwork& W, int threads) {
	W.rs.zeros();
	W.cs.zeros();
	W.sc.zeros();
	if (D.dyn_rho) W.sct.zeros();
	if (!W.ipx.is_empty()) {
		W.ipx.zeros();
		W.ipxt.zeros();
	}
	if (FAM == 1 && !D.two) {
		W.mn1.fill(inf_d);
		W.mx0.fill(-inf_d);
	}
	const int nb = W.nb;
	// ordinal: the rank-likelihood draw first; the pass below then only takes the statistics
	if (FAM == 2) {
		if (D.ord_ex) {
			// explicit cutpoints: latent draw, cutpoint step, latent draw again
			ord_draw_ex(D, S, W.EZ, W.xo[0]);
			ord_alpha_step(D, S, W.EZ, W.F, W.sweep, W.burn, W.xo[0]);
			ord_draw_ex(D, S, W.EZ, W.xo[0]);
		} else
			ord_draw(D, S, W.EZ, W.F, W.xo[0]);
	}
	core_for(nb, threads, [&](int b) {
		if (D.two)
			latent_two<FAM>(D, S, W, W.xo[b], W.zb[b], W.zb[b + 1], b);
		else if (D.sym)
			latent_sym<FAM>(D, S, W, W.xo[b], W.zb[b], W.zb[b + 1], b);
		else
			latent_one<FAM>(D, S, W, W.xo[b], W.zb[b], W.zb[b + 1], b);
	});
	W.RS = arma::reshape(arma::sum(W.rs, 1), D.nr, D.T);
	W.CS = arma::reshape(arma::sum(W.cs, 1), D.nc, D.T);
	if (!W.ipx.is_empty()) {
		const int nx = (int) D.xk.size();
		W.IPX = arma::reshape(arma::sum(W.ipx, 1), nx, D.T);
		W.IPXT = arma::reshape(arma::sum(W.ipxt, 1), nx, D.T);
	}
	stat_totals(W);
	vec sc = arma::sum(W.sc, 1);
	W.s11 = sc(0);
	W.s22 = sc(1);
	W.s12 = sc(2);
	W.s1 = sc(3);
	W.s2 = sc(4);
	W.sd = sc(5);
	W.ss = sc(0);
	if (D.dyn_rho) W.st = arma::reshape(arma::sum(W.sct, 1), 6, D.T);
	if (FAM == 1 && !D.two) {
		W.mn1_t = arma::min(W.mn1, 1);
		W.mx0_t = arma::max(W.mx0, 1);
	}
}

// residual variance

template <class RNG> void step_s2(const cdata& D, const cprior& P, cstate& S, const cwork& W, RNG& g) {
	double count, ss;
	if (D.sym) {
		// one observation per pair
		count = (double) D.T * D.npair;
		ss = W.ss;
	} else if (!D.two && D.dyn_rho) {
		// each period's variance from its own pairs under its own correlation, independent priors
		vec s2n(D.T);
		const double cnt = (double) D.nr * D.nr;
		for (int t = 0; t < D.T; t++) {
			const double rho = S.rhot(t), *st = W.st.colptr(t);
			const double sst = (st[0] + st[1] - 2.0 * rho * st[2]) / (1.0 - rho * rho) + st[5] / (1.0 + rho);
			s2n(t) = rinvgamma(g, (cnt + P.nu0) / 2.0, (sst + P.nu0 * P.s20) / 2.0);
		}
		// a cap in units of s2 holds the mean variance above its cut; a draw below it keeps the state
		if (P.cap_s2 && D.dyn_ab && P.ab_cap < inf_d &&
				arma::mean(s2n) < S.sig_ab * S.sig_ab / (P.ab_cap * (1.0 - S.rho_ab * S.rho_ab))) return;
		S.s2t = s2n;
		S.s2 = arma::mean(s2n);
		return;
	} else if (!D.two) {
		const double rho = S.rho;
		count = (double) D.T * D.nr * D.nr;
		ss = (W.s11 + W.s22 - 2.0 * rho * W.s12) / (1.0 - rho * rho) + W.sd / (1.0 + rho);
	} else {
		count = (double) D.T * D.nr * D.nc;
		ss = W.ss;
	}
	if (P.beta_s2) {
		double cnt, quad;
		coef_s2_terms(D, P, S, cnt, quad);
		count += cnt;
		ss += quad;
	}
	const double s2n = rinvgamma(g, (count + P.nu0) / 2.0, (ss + P.nu0 * P.s20) / 2.0);
	// caps in units of s2 cut the conditional at s2 >= stationary variance / cap; a draw below the cut
	// keeps the current s2 (independence metropolis)
	if (P.cap_s2) {
		double lower = 0.0;
		if (D.dyn_uv && P.w_cap < inf_d) lower = std::max(lower, S.w_uv / P.w_cap);
		if (D.dyn_ab && P.ab_cap < inf_d) lower = std::max(lower, S.sig_ab * S.sig_ab / (P.ab_cap * (1.0 - S.rho_ab * S.rho_ab)));
		if (s2n < lower) return;
	}
	S.s2 = s2n;
}

// dyadic correlation (one-mode): truncated random-walk metropolis, prior (1 - rho^2)^power;
// then the diagonal redrawn under the new rho

// m pairs with residual sums s11, s22, s12, s1, s2: P.rho_steps metropolis steps from rho
template <class RNG> double rho_steps(const cprior& P, double s2v, double m, double s11, double s22, double s12, double s1,
	double s2, double rho0, RNG& g) {
	const double emcp = s12 / s2v, emss = (s11 + s22) / s2v;
	const double c12 = s12 - s1 * s2 / m, c11 = s11 - s1 * s1 / m, c22 = s22 - s2 * s2 / m;
	const double rr = c12 / std::sqrt(c11 * c22);
	double sr = 2.0 * (1.0 - rr * rr) / std::sqrt(m);
	if (!(sr > 0) || !std::isfinite(sr)) sr = 1.0 / std::sqrt(m);
	auto target = [&](double r) {
		const double l = std::log1p(r) + std::log1p(-r);
		return -0.5 * (m * l + (emss - 2.0 * r * emcp) / (1.0 - r * r)) + P.rho_power * l;
	};
	auto logq = [&](double r) { return std::log(R::pnorm((1.0 - r) / sr, 0.0, 1.0, 1, 0) - R::pnorm((-1.0 - r) / sr, 0.0, 1.0, 1, 0)); };
	double out = rho0;
	for (int k = 0; k < P.rho_steps; k++) {
		const double rho = out;
		const double lo = R::pnorm((-1.0 - rho) / sr, 0.0, 1.0, 1, 0), hi = R::pnorm((1.0 - rho) / sr, 0.0, 1.0, 1, 0);
		const double rho1 = rho + sr * R::qnorm(lo + (hi - lo) * g.unif(), 0.0, 1.0, 1, 0);
		if (!std::isfinite(rho1) || !rho_inside(rho1)) continue;
		const double lhr = target(rho1) - target(rho) + logq(rho) - logq(rho1);
		if (std::log(g.unif()) < lhr) out = rho1;
	}
	return out;
}

template <class RNG> void step_rho(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	if (D.dyn_rho) {
		// each period's correlation from its own pairs (independent flat priors)
		const double mt = 0.5 * D.nr * (D.nr - 1.0);
		for (int t = 0; t < D.T; t++) {
			const double* st = W.st.colptr(t);
			S.rhot(t) = rho_steps(P, S.s2t(t), mt, st[0], st[1], st[2], st[3], st[4], S.rhot(t), g);
		}
		S.rho = arma::mean(S.rhot);
	} else
		S.rho = rho_steps(P, S.s2, 0.5 * D.T * D.nr * (D.nr - 1.0), W.s11, W.s22, W.s12, W.s1, W.s2, S.rho, g);
	// diagonal refresh, with the statistics of the coefficient step updated
	const int n = D.nr, nx = (int) D.xk.size();
	double sdiag = std::sqrt(S.s2 * (1.0 + S.rho));
	for (int t = 0; t < D.T; t++) {
		if (D.dyn_rho) sdiag = std::sqrt(S.s2t(t) * (1.0 + S.rhot(t)));
		double* Z = S.Z.slice(t).memptr();
		const double* EZ = W.EZ.slice(t).memptr();
		for (int i = 0; i < n; i++) {
			const size_t ii = (size_t) i * n + i;
			const double zn = EZ[ii] + sdiag * g.norm();
			const double dl = zn - Z[ii];
			Z[ii] = zn;
			W.RS(i, t) += dl;
			W.CS(i, t) += dl;
			for (int q = 0; q < nx; q++) {
				const double x = D.xp(t, D.xk[q])[ii];
				W.IPX(q, t) += x * dl;
				W.IPXT(q, t) += x * dl;
			}
		}
	}
	stat_totals(W);
}

// coefficients and additive effects: one joint gaussian draw, the coefficients with the effects
// integrated out, then the effects given them

inline vec full_ip(const cdata& D, const vec& part, const vec& tot) {
	vec out(D.p);
	int q = 0;
	for (int k = 0; k < D.p; k++) out(k) = D.one[k] ? arma::accu(tot) : part(q++);
	return out;
}

template <class RNG> void draw_mvn(RNG& g, const mat& Pr, const vec& h, vec& out) {
	const int p = Pr.n_rows;
	mat Vb = inv_spd(Pr);
	vec mb = Vb * h;
	mat L;
	if (!chol_small(Vb, L)) chol_psd(Vb, L);
	vec z(p);
	for (int i = 0; i < p; i++) z(i) = g.norm();
	out = mb + L * z;
}

// moving coefficients: the static coefficients from the joint conditional with the moving slots at
// zero, under the prior iVs of the static slices; Pd and hd are the data parts over every slice
template <class RNG> void draw_static(const cdata& D, const cprior& P, cstate& S, RNG& g, const mat& Pd, const vec& hd) {
	const int ps = (int) D.sk.size();
	S.beta.zeros();
	if (ps == 0) return;
	const arma::uvec si = arma::conv_to<arma::uvec>::from(D.sk);
	const mat Pr = beta_prior_prec(P, P.iVs, S.s2);
	mat Ps = Pd.submat(si, si) + Pr;
	Ps = 0.5 * (Ps + Ps.t());
	vec bx;
	draw_mvn(g, Ps, vec(hd.elem(si)), bx);
	for (int q = 0; q < ps; q++) S.beta(D.sk[q]) = bx(q);
}

// the prior precision of the coefficients' conditional (prior mean zero): beta_prior_prec(), zero with moving
// coefficients (the static slices take theirs in draw_static())
inline mat coef_prior_prec(const cdata& D, const cprior& P, double s2) {
	return D.nd > 0 ? mat(D.p, D.p, arma::fill::zeros) : beta_prior_prec(P, P.iV0, s2);
}

// the coefficients from their conditional with precision Pb (symmetrised here) and linear term hb: the static slices
// with moving coefficients, else all of beta
template <class RNG> inline void draw_coef(const cdata& D, const cprior& P, cstate& S, RNG& g, mat& Pb, const vec& hb) {
	Pb = 0.5 * (Pb + Pb.t());
	if (D.nd > 0) draw_static(D, P, S, g, Pb, hb);
	else draw_mvn(g, Pb, hb, S.beta);
}

// standard normal draws for n1 and n2 actors, each set centred on its mean
template <class RNG> inline void centred_norms(RNG& g, int n1, int n2, vec& e1, vec& e2) {
	e1.set_size(n1);
	e2.set_size(n2);
	for (int i = 0; i < n1; i++) e1(i) = g.norm();
	for (int j = 0; j < n2; j++) e2(j) = g.norm();
	e1 -= arma::mean(e1);
	e2 -= arma::mean(e2);
}

// the means (ma, mb) of the two margins' effects from N(Q0i (l, l)', Q0i); when the 2 x 2 factor fails, Q0i is
// factored as positive semi-definite
template <class RNG> inline void draw_means2(RNG& g, const mat& Q0i, double l, double& ma, double& mb) {
	vec l0(2);
	l0.fill(l);
	vec mu = Q0i * l0;
	mat L0;
	if (!chol_small(Q0i, L0)) chol_psd(Q0i, L0);
	const double z1 = g.norm(), z2 = g.norm();
	ma = mu(0) + L0(0, 0) * z1;
	mb = mu(1) + L0(1, 0) * z1 + L0(1, 1) * z2;
}

// one-mode, both margins switched off: the coefficients given the rest (no effects). whitened cells
// w_ij = td r_ij + to r_ji are independent with unit variance (the diagonal by td + to)
template <class RNG> void step_coef_one_off(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int p = D.p;
	double td, to;
	ise2(S.s2, S.rho, td, to);
	const double c2 = td * td + to * to, cx = 2.0 * td * to;
	S.a.zeros();
	S.b.zeros();
	if (p > 0) {
		vec ipx = full_ip(D, W.ipx_t, W.rs_t), ipxt = full_ip(D, W.ipxt_t, W.rs_t);
		mat iV0 = coef_prior_prec(D, P, S.s2);
		mat Pb = iV0 + c2 * D.XX + cx * D.XXt;
		vec hb = c2 * ipx + cx * ipxt;
		draw_coef(D, P, S, g, Pb, hb);
	}
}

// prior covariance of the effects for the joint draws: a margin switched off has a zero row and
// column, so its effects stay at zero while the active margin is still integrated out
inline mat sab_active(const cdata& D, const mat& Sab) {
	mat out = Sab;
	if (!D.rvar) {
		out.row(0).zeros();
		out.col(0).zeros();
	}
	if (!D.cvar) {
		out.row(1).zeros();
		out.col(1).zeros();
	}
	return out;
}

// the posterior moments of the effects of a one-mode fit in the whitened scale iS (one margin switched off: its prior
// covariance row and column are zero, sab_active): M = (T n I + Sabs^-1)^-1, computed as (T n Sabs + I)^-1 Sabs so a
// singular Sabs needs no inverse, and with uncentred effects Q0i = (T n^2 J + n Sabs^-1)^-1 = (T n J Sabs + I)^-1 Sabs / n
// and q0 = 1' Q0i 1 (left as they are with centred effects)
inline void effect_moments_one(const cdata& D, const cprior& P, const cstate& S, const mat& iS, double T, double nn,
                               mat& M, mat& Q0i, double& q0) {
	mat Sabs = iS * sab_active(D, S.Sab) * iS;
	mat Lsab, Sinv;
	const bool sab_full = D.rvar && D.cvar && chol_small(Sabs, Lsab);
	if (sab_full) {
		Sinv = inv_spd(Sabs);
		M = inv_spd(mat(T * nn * arma::eye(2, 2) + Sinv));
	} else {
		M = arma::solve(mat(T * nn * Sabs + arma::eye(2, 2)), Sabs);
		M = 0.5 * (M + M.t());
	}
	if (!P.center) {
		if (sab_full) {
			mat Q0 = T * nn * nn * arma::ones(2, 2) + nn * Sinv;
			Q0i = inv_spd(Q0);
		} else {
			Q0i = arma::solve(mat(T * nn * Sabs * arma::ones(2, 2) + arma::eye(2, 2)), Sabs) / nn;
			Q0i = 0.5 * (Q0i + Q0i.t());
		}
		q0 = arma::accu(Q0i);
	}
}

// the effects (a, b) of a one-mode fit given the coefficients, from the whitened residual sums K1, K2 (overwritten) and
// their total Sr, with the moments of effect_moments_one()
template <class RNG> inline void draw_effects_one(const cdata& D, const cprior& P, cstate& S, RNG& g, const mat& M,
                                                  const mat& Q0i, const mat& iS, vec& K1, vec& K2, double Sr) {
	const int n = D.nr;
	mat L;
	if (!chol_small(M, L)) chol_psd(M, L);
	vec e1, e2;
	centred_norms(g, n, n, e1, e2);
	K1 -= arma::mean(K1);
	K2 -= arma::mean(K2);
	double ma = 0.0, mb = 0.0;
	if (!P.center) draw_means2(g, Q0i, Sr, ma, mb);
	mat iSi = inv_spd(iS);
	for (int i = 0; i < n; i++) {
		const double w1 = K1(i) * M(0, 0) + K2(i) * M(1, 0) + L(0, 0) * e1(i) + ma;
		const double w2 = K1(i) * M(0, 1) + K2(i) * M(1, 1) + L(1, 0) * e1(i) + L(1, 1) * e2(i) + mb;
		S.a(i) = w1 * iSi(0, 0) + w2 * iSi(1, 0);
		S.b(i) = w1 * iSi(0, 1) + w2 * iSi(1, 1);
	}
	// a margin switched off: its effects are zero (the draw above gives zero up to rounding)
	if (!D.rvar) S.a.zeros();
	if (!D.cvar) S.b.zeros();
}

// dyn_rho: coefficients and effects of a directed one-mode fit with a correlation per period;
// period t whitens a pair by (td_t, to_t); in the coordinates iS (a, b), iS the square root of
// K / T, the joint draw is that of step_coef_one (one margin off: sab_active; both off: none)
template <class RNG> void step_coef_one_dr(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int n = D.nr, p = D.p, T = D.T;
	const double nn = n, TT = T;
	vec c2t(T), cxt(T);
	double lp = 0.0, lm = 0.0;
	for (int t = 0; t < T; t++) {
		double td, to;
		ise2(S.s2t(t), S.rhot(t), td, to);
		c2t(t) = td * td + to * to;
		cxt(t) = 2.0 * td * to;
		lp += (td + to) * (td + to);
		lm += (td - to) * (td - to);
	}
	// data parts of the coefficients, the weighted totals of the effects and of the design
	mat Pd(p, p, arma::fill::zeros), Xrw(n, p, arma::fill::zeros), Xcw(n, p, arma::fill::zeros);
	vec hd(p, arma::fill::zeros), ha(n, arma::fill::zeros), hb(n, arma::fill::zeros);
	for (int t = 0; t < T; t++) {
		ha += c2t(t) * W.RS.col(t) + cxt(t) * W.CS.col(t);
		hb += cxt(t) * W.RS.col(t) + c2t(t) * W.CS.col(t);
		if (p == 0) continue;
		Pd += c2t(t) * D.XX3.slice(t) + cxt(t) * D.XXt3.slice(t);
		const vec ip = W.IPX.is_empty() ? vec() : vec(W.IPX.col(t)), ipt = W.IPXT.is_empty() ? vec() : vec(W.IPXT.col(t));
		const vec tot = W.RS.col(t);
		hd += c2t(t) * full_ip(D, ip, tot) + cxt(t) * full_ip(D, ipt, tot);
		Xrw += c2t(t) * D.Xr3.slice(t) + cxt(t) * D.Xc3.slice(t);
		Xcw += cxt(t) * D.Xr3.slice(t) + c2t(t) * D.Xc3.slice(t);
	}
	mat iV0 = (p == 0 || D.nd > 0) ? mat(p, p, arma::fill::zeros) : beta_prior_prec(P, P.iV0, S.s2);
	if (!D.rvar && !D.cvar) {
		S.a.zeros();
		S.b.zeros();
		if (p > 0) {
			mat Pb = iV0 + Pd;
			vec hbt = hd;
			draw_coef(D, P, S, g, Pb, hbt);
		}
		return;
	}
	// effective whitening iS and its inverse (eigenvalues: root means of (td +/- to)^2)
	const double sp = std::sqrt(lp / TT), sm = std::sqrt(lm / TT);
	const double te = 0.5 * (sp + sm), oe = 0.5 * (sp - sm);
	const double ie = 0.5 * (1.0 / sp + 1.0 / sm), io = 0.5 * (1.0 / sp - 1.0 / sm);
	mat iS(2, 2);
	iS(0, 0) = iS(1, 1) = te;
	iS(0, 1) = iS(1, 0) = oe;
	mat M, Q0i;
	double q0 = 0.0;
	effect_moments_one(D, P, S, iS, TT, nn, M, Q0i, q0);
	vec zr = ie * ha + io * hb, zc = io * ha + ie * hb;
	const double Stot = arma::accu(zr);
	const mat Xrs = ie * Xrw + io * Xcw, Xcs = io * Xrw + ie * Xcw;
	const vec sx = p > 0 ? vec(arma::sum(Xrs, 0).t()) : vec();
	if (p > 0) {
		mat A11 = Xrs.t() * Xrs - sx * sx.t() / nn;
		mat A22 = Xcs.t() * Xcs - sx * sx.t() / nn;
		mat A12 = Xrs.t() * Xcs - sx * sx.t() / nn;
		vec b11 = Xrs.t() * zr - sx * Stot / nn, b22 = Xcs.t() * zc - sx * Stot / nn;
		vec b12 = Xrs.t() * zc - sx * Stot / nn, b21 = Xcs.t() * zr - sx * Stot / nn;
		mat Pb = iV0 + Pd - (M(0, 0) * A11 + M(1, 1) * A22 + M(0, 1) * (A12 + A12.t())) - q0 * sx * sx.t();
		vec hbt = hd - (M(0, 0) * b11 + M(1, 1) * b22 + M(0, 1) * (b12 + b21)) - q0 * sx * Stot;
		draw_coef(D, P, S, g, Pb, hbt);
	}
	// effects given the coefficients
	vec K1 = zr, K2 = zc;
	double Sr = Stot;
	if (p > 0) {
		K1 -= Xrs * S.beta;
		K2 -= Xcs * S.beta;
		Sr -= arma::dot(sx, S.beta);
	}
	draw_effects_one(D, P, S, g, M, Q0i, iS, K1, K2, Sr);
}

template <class RNG> void step_coef_one(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	if (D.dyn_rho) {
		step_coef_one_dr(D, P, S, W, g);
		return;
	}
	if (!D.rvar && !D.cvar) {
		step_coef_one_off(D, P, S, W, g);
		return;
	}
	const int n = D.nr, p = D.p;
	const double T = D.T, nn = n;
	double td, to;
	ise2(S.s2, S.rho, td, to);
	mat iS(2, 2);
	iS(0, 0) = iS(1, 1) = td;
	iS(0, 1) = iS(1, 0) = to;
	mat M, Q0i;
	double q0 = 0.0;
	effect_moments_one(D, P, S, iS, T, nn, M, Q0i, q0);
	vec zr = td * W.rs_t + to * W.cs_t, zc = td * W.cs_t + to * W.rs_t;
	const double Stot = arma::accu(zr);
	const double c2 = td * td + to * to, cx = 2.0 * td * to;
	if (p > 0) {
		vec ipx = full_ip(D, W.ipx_t, W.rs_t), ipxt = full_ip(D, W.ipxt_t, W.rs_t);
		const vec sx = (td + to) * D.xtot;
		mat XrXc_t = D.XrXc.t();
		mat A11 = td * td * D.XrXr + to * to * D.XcXc + td * to * (D.XrXc + XrXc_t) - sx * sx.t() / nn;
		mat A22 = td * td * D.XcXc + to * to * D.XrXr + td * to * (D.XrXc + XrXc_t) - sx * sx.t() / nn;
		mat A12 = td * td * D.XrXc + td * to * D.XrXr + td * to * D.XcXc + to * to * XrXc_t - sx * sx.t() / nn;
		vec xr_zr = D.Xr.t() * zr, xc_zr = D.Xc.t() * zr, xr_zc = D.Xr.t() * zc, xc_zc = D.Xc.t() * zc;
		vec b11 = td * xr_zr + to * xc_zr - sx * Stot / nn;   // Xrs'(I-J)zr
		vec b22 = td * xc_zc + to * xr_zc - sx * Stot / nn;   // Xcs'(I-J)zc
		vec b12 = td * xr_zc + to * xc_zc - sx * Stot / nn;   // Xrs'(I-J)zc
		vec b21 = td * xc_zr + to * xr_zr - sx * Stot / nn;   // Xcs'(I-J)zr
		mat iV0 = coef_prior_prec(D, P, S.s2);
		mat Pb = iV0 + c2 * D.XX + cx * D.XXt - (M(0, 0) * A11 + M(1, 1) * A22 + M(0, 1) * (A12 + A12.t())) - q0 * sx * sx.t();
		vec hb = c2 * ipx + cx * ipxt -
			(M(0, 0) * b11 + M(1, 1) * b22 + M(0, 1) * (b12 + b21)) - q0 * sx * Stot;
		draw_coef(D, P, S, g, Pb, hb);
	}
	// effects given the coefficients
	vec K1 = zr, K2 = zc;
	double Sr = Stot;
	for (int k = 0; k < p; k++) {
		const double bk = S.beta(k);
		const double* xr = D.Xr.colptr(k);
		const double* xc = D.Xc.colptr(k);
		for (int i = 0; i < n; i++) {
			K1(i) -= bk * (td * xr[i] + to * xc[i]);
			K2(i) -= bk * (td * xc[i] + to * xr[i]);
		}
		Sr -= bk * (td + to) * D.xtot(k);
	}
	draw_effects_one(D, P, S, g, M, Q0i, iS, K1, K2, Sr);
}

// symmetric one-mode, r_ij = z_ij - UV_ij = x*_ij' beta + a_i + a_j + e: coefficients with the
// effects integrated out, then the effects (precision alpha I + c 11'; centred: alpha I on the
// sum-zero subspace); nvar = FALSE: no effects
template <class RNG> void step_coef_sym(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int n = D.nr, p = D.p;
	const double s2 = S.s2, T = D.T, nn = n;
	const bool act = D.rvar;
	const double alpha = act ? T * (nn - 2.0) / s2 + 1.0 / S.Sab(0, 0) : 1.0, cc = T / s2;
	const double cpart = P.center ? 0.0 : cc / (alpha + nn * cc);
	const vec& zs = W.rs_t;
	const double zsum = arma::accu(zs);
	if (p > 0) {
		vec ipx(p);
		int q = 0;
		for (int k = 0; k < p; k++) ipx(k) = D.one[k] ? 0.5 * zsum : W.ipx_t(q++);
		const mat iV0 = coef_prior_prec(D, P, s2);
		mat Pb = iV0 + D.XXs / s2;
		vec hb = ipx / s2;
		if (act) {
			const vec xsum = arma::sum(D.Xs, 0).t();
			mat XtX = D.Xs.t() * D.Xs;
			vec Xtz = D.Xs.t() * zs;
			const double w1 = P.center ? 1.0 / nn : cpart;
			XtX -= w1 * xsum * xsum.t();
			Xtz -= w1 * xsum * zsum;
			Pb -= XtX / (alpha * s2 * s2);
			hb -= Xtz / (alpha * s2 * s2);
		}
		draw_coef(D, P, S, g, Pb, hb);
	}
	S.a.zeros();
	if (act) {
		vec h = zs;
		if (p > 0) h -= D.Xs * S.beta;
		h /= s2;
		const double sh = arma::accu(h);
		vec x = P.center ? vec((h - sh / nn) / alpha) : vec((h - cc * sh / (alpha + nn * cc)) / alpha);
		vec z(n);
		for (int i = 0; i < n; i++) z(i) = g.norm();
		const double zb = arma::mean(z);
		x += (z - zb) / std::sqrt(alpha) + (P.center ? 0.0 : zb / std::sqrt(alpha + nn * cc));
		S.a = x;
	}
	S.b = S.a;
}

template <class RNG> void step_coef_two(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int nr = D.nr, nc = D.nc, p = D.p;
	const double T = D.T, s2 = S.s2, va = S.Sab(0, 0), vb = S.Sab(1, 1);
	// a margin switched off has no effects: its terms drop out of the marginal of the coefficients
	const bool ra = D.rvar, cb = D.cvar;
	const double qa = T * nc / s2 + 1.0 / va, qb = T * nr / s2 + 1.0 / vb;
	const vec& zr = W.rs_t;
	const vec& zc = W.cs_t;
	const double Stot = arma::accu(zr);
	double q0 = 0.0;
	mat Q0i;
	const int na = (ra ? 1 : 0) + (cb ? 1 : 0);
	if (!P.center && na > 0) {
		mat Q0(na, na);
		Q0.fill(T * nr * nc / s2);
		int q = 0;
		if (ra) Q0(q, q) += nr / va, q++;
		if (cb) Q0(q, q) += nc / vb;
		Q0i = inv_spd(Q0);
		q0 = arma::accu(Q0i);
	}
	if (p > 0) {
		vec ipx = full_ip(D, W.ipx_t, W.rs_t);
		const vec& sx = D.xtot;
		mat Arr = D.XrXr - sx * sx.t() / nr, Acc = D.XcXc - sx * sx.t() / nc;
		vec br = D.Xr.t() * zr - sx * Stot / nr, bc = D.Xc.t() * zc - sx * Stot / nc;
		mat iV0 = coef_prior_prec(D, P, s2);
		const double is4 = 1.0 / (s2 * s2);
		mat Pb = iV0 + D.XX / s2 - q0 * is4 * sx * sx.t();
		vec hb = ipx / s2 - q0 * is4 * sx * Stot;
		if (ra) {
			Pb -= is4 * Arr / qa;
			hb -= is4 * br / qa;
		}
		if (cb) {
			Pb -= is4 * Acc / qb;
			hb -= is4 * bc / qb;
		}
		draw_coef(D, P, S, g, Pb, hb);
	}
	vec K1 = zr, K2 = zc;
	double Sr = Stot;
	for (int k = 0; k < p; k++) {
		K1 -= S.beta(k) * D.Xr.col(k);
		K2 -= S.beta(k) * D.Xc.col(k);
		Sr -= S.beta(k) * D.xtot(k);
	}
	K1 -= arma::mean(K1);
	K2 -= arma::mean(K2);
	vec e1, e2;
	centred_norms(g, nr, nc, e1, e2);
	double ma = 0.0, mb = 0.0;
	if (!P.center && na == 2) {
		draw_means2(g, Q0i, Sr / s2, ma, mb);
	} else if (!P.center && na == 1) {
		const double m1 = Q0i(0, 0) * Sr / s2 + std::sqrt(Q0i(0, 0)) * g.norm();
		if (ra) ma = m1; else mb = m1;
	}
	const double sa = 1.0 / std::sqrt(qa), sb = 1.0 / std::sqrt(qb);
	for (int i = 0; i < nr; i++) S.a(i) = ra ? K1(i) / (s2 * qa) + sa * e1(i) + ma : 0.0;
	for (int j = 0; j < nc; j++) S.b(j) = cb ? K2(j) / (s2 * qb) + sb * e2(j) + mb : 0.0;
}

// positions

// the residual of column j of period t without the product term, Z - a - b - X beta - offset, over the n rows of the
// column: written into out, or with kAcc added to it (each term then taken off the running sum, as the period means need)
template <bool kAcc>
inline void resid_col(const cdata& D, const cstate& S, int j, int t, int n, double* __restrict out) {
	const size_t cj = (size_t) j * n;
	const double* __restrict Zj = S.Z.slice(t).memptr() + cj;
	const double bj = S.Beff(j, t) + (D.dyn_ab ? S.b0(t) : 0.0);
	const double* __restrict at = S.Aeff.colptr(t);
	if constexpr (kAcc) {
		for (int i = 0; i < n; i++) out[i] += Zj[i] - at[i] - bj;
	} else {
		for (int i = 0; i < n; i++) out[i] = Zj[i] - at[i] - bj;
	}
	for (int k = 0; k < D.p; k++) {
		if (D.dyn_ab && D.one[k]) continue;
		const double bk = S.beta(k);
		if (D.one[k]) {
			for (int i = 0; i < n; i++) out[i] -= bk;
		} else {
			const double* __restrict xk = D.xp(t, k) + cj;
			for (int i = 0; i < n; i++) out[i] -= bk * xk[i];
		}
	}
	if (D.has_off) {
		const double* __restrict oj = S.OFF.slice(t).memptr() + cj;
		for (int i = 0; i < n; i++) out[i] -= oj[i];
	}
}

// E (period mean, one-mode) of Z - X beta - a - b, with E V and E' V for the current V
void pass_e_one(const cdata& D, cstate& S, cwork& W, int threads) {
	const int n = D.nr, R = D.R1, nb = W.nb;
	const double iT = 1.0 / D.T;
	W.ev.zeros();
	core_for(nb, threads, [&](int blk) {
		double* evb = W.ev.slice(blk).memptr();
		for (int j = W.cb[blk]; j < W.cb[blk + 1]; j++) {
			const size_t cj = (size_t) j * n;
			double* __restrict Ej = W.E.memptr() + cj;
			for (int i = 0; i < n; i++) Ej[i] = 0.0;
			for (int t = 0; t < D.T; t++) resid_col<true>(D, S, j, t, n, Ej);
			for (int i = 0; i < n; i++) Ej[i] *= iT;
			for (int r = 0; r < R; r++) {
				const double* __restrict Vr = S.V.colptr(r);
				double* __restrict evr = evb + (size_t) r * n;
				const double vjr = Vr[j];
				double et = 0.0;
#pragma omp simd reduction(+ : et)
				for (int i = 0; i < n; i++) {
					evr[i] += Ej[i] * vjr;
					et += Ej[i] * Vr[i];
				}
				W.etv(j, r) = et;
			}
		}
	});
	for (int blk = 1; blk < nb; blk++) W.ev.slice(0) += W.ev.slice(blk);
}

// dyn_rho: period sums E = sum_t c2_t E_t and E2 = sum_t cx_t E_t of Z_t - X_t beta - a - b,
// with E V and E2' V for the current V
void pass_e_one_dr(const cdata& D, cstate& S, cwork& W, const vec& c2, const vec& cx, int threads) {
	const int n = D.nr, R = D.R1, nb = W.nb;
	W.ev.zeros();
	core_for(nb, threads, [&](int blk) {
		double* evb = W.ev.slice(blk).memptr();
		std::vector<double> e(n);
		for (int j = W.cb[blk]; j < W.cb[blk + 1]; j++) {
			const size_t cj = (size_t) j * n;
			double* __restrict Ej = W.E.memptr() + cj;
			double* __restrict Fj = W.E2.memptr() + cj;
			for (int i = 0; i < n; i++) Ej[i] = Fj[i] = 0.0;
			for (int t = 0; t < D.T; t++) {
				resid_col<false>(D, S, j, t, n, e.data());
				const double w2 = c2(t), wx = cx(t);
				for (int i = 0; i < n; i++) {
					Ej[i] += w2 * e[i];
					Fj[i] += wx * e[i];
				}
			}
			for (int r = 0; r < R; r++) {
				const double* __restrict Vr = S.V.colptr(r);
				double* __restrict evr = evb + (size_t) r * n;
				const double vjr = Vr[j];
				double et = 0.0;
				for (int i = 0; i < n; i++) {
					evr[i] += Ej[i] * vjr;
					et += Fj[i] * Vr[i];
				}
				W.etv(j, r) = et;
			}
		}
	});
	for (int blk = 1; blk < nb; blk++) W.ev.slice(0) += W.ev.slice(blk);
}

// dyn_rho: E2 u and E' u
void pass_eu_one_dr(const cdata& D, cwork& W, const double* u, int threads) {
	const int n = D.nr, nb = W.nb;
	W.eu.zeros();
	core_for(nb, threads, [&](int blk) {
		double* __restrict eub = W.eu.colptr(blk);
		for (int j = W.cb[blk]; j < W.cb[blk + 1]; j++) {
			const double* __restrict Ej = W.E.memptr() + (size_t) j * n;
			const double* __restrict Fj = W.E2.memptr() + (size_t) j * n;
			const double uj = u[j];
			double et = 0.0;
			for (int i = 0; i < n; i++) {
				eub[i] += Fj[i] * uj;
				et += Ej[i] * u[i];
			}
			W.etu(j) = et;
		}
	});
	for (int blk = 1; blk < nb; blk++) W.eu.col(0) += W.eu.col(blk);
}

void pass_eu_one(const cdata& D, cwork& W, const double* u, int threads) {
	const int n = D.nr, nb = W.nb;
	W.eu.zeros();
	core_for(nb, threads, [&](int blk) {
		double* __restrict eub = W.eu.colptr(blk);
		for (int j = W.cb[blk]; j < W.cb[blk + 1]; j++) {
			const double* __restrict Ej = W.E.memptr() + (size_t) j * n;
			const double uj = u[j];
			double et = 0.0;
#pragma omp simd reduction(+ : et)
			for (int i = 0; i < n; i++) {
				eub[i] += Ej[i] * uj;
				et += Ej[i] * u[i];
			}
			W.etu(j) = et;
		}
	});
	for (int blk = 1; blk < nb; blk++) W.eu.col(0) += W.eu.col(blk);
}

template <class RNG, class F> double slice1(RNG& g, F lf, double x0, double w, double lo, double hi);

// one-mode static positions: U V' is unchanged by U -> U A, V -> V A^-T; slice steps along the
// overall split, column scales and shears (unit jacobian), under the matrix-t density of [U, V]
// with the row precision integrated out (Psi = kappa0 Suv0), redrawn at the next position step
template <class RNG> void step_uv_gauge_static(const cprior& P, cstate& S, RNG& g) {
	const int R = S.U.n_cols, n = S.U.n_rows;
	if (R < 1 || n < 2) return;
	const mat Psi = P.kappa0 * P.Suv0;
	const double ex = -0.5 * (n + P.kappa0);
	mat Wm = arma::join_rows(S.U, S.V);
	mat Sm = Wm.t() * Wm;
	mat L;
	auto lp = [&](const mat& Sx) {
		if (!chol_small(mat(Psi + Sx), L)) return -inf_d;
		double ld = 0.0;
		for (int j = 0; j < 2 * R; j++) ld += std::log(L(j, j));
		return 2.0 * ex * ld;
	};
	vec d(2 * R);
	// overall split, then the scale of each column
	for (int k = -1; k < R; k++) {
		auto dvec = [&](double u) {
			d.ones();
			if (k < 0) { d.head(R).fill(std::exp(u)); d.tail(R).fill(std::exp(-u)); }
			else { d(k) = std::exp(u); d(R + k) = std::exp(-u); }
		};
		auto lg = [&](double u) { dvec(u); return lp(mat(Sm % (d * d.t()))); };
		const double u = slice1(g, lg, 0.0, 0.5, -inf_d, inf_d);
		if (k < 0) S.split_visits += 1;
		if (!std::isfinite(u) || u == 0.0) continue;
		if (k < 0) S.split_moved += 1;
		dvec(u);
		S.U.each_row() %= d.head(R).t();
		S.V.each_row() %= d.tail(R).t();
		Sm = Sm % (d * d.t());
	}
	// shears: U_l -> U_l + h U_k, V_k -> V_k - h V_l
	for (int k = 0; k < R; k++)
		for (int l = 0; l < R; l++) {
			if (l == k || !(Sm(k, k) > 0.0) || !(Sm(R + l, R + l) > 0.0)) continue;
			auto Bm = [&](double h) {
				mat B = arma::eye(2 * R, 2 * R);
				B(k, l) = h;
				B(R + l, R + k) = -h;
				return B;
			};
			auto lg = [&](double h) { const mat B = Bm(h); return lp(mat(B.t() * Sm * B)); };
			const double h = slice1(g, lg, 0.0, 0.5 * std::sqrt(Sm(R + l, R + l) / Sm(k, k)), -inf_d, inf_d);
			if (!std::isfinite(h) || h == 0.0) continue;
			S.U.col(l) += h * S.U.col(k);
			S.V.col(k) -= h * S.V.col(l);
			const mat B = Bm(h);
			Sm = B.t() * Sm * B;
		}
}

// one-mode: Suv | U, V (inverse wishart), then each rank column of U and of V from its gaussian
// conditional (amen's rUV_fc, on the period mean with variance s2 / T)
template <class RNG> void step_pos_one(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int n = D.nr, R = D.R1;
	double gg, dd;
	ise2(S.s2 / D.T, S.rho, gg, dd);
	double gd2 = gg * gg + dd * dd, gdx = 2.0 * gg * dd;
	// dyn_rho: a column's precision is C2 |w|^2 I + CX w w', its linear term E w + E2' w (v side:
	// E' w + E2 w), E, E2 the period sums weighted by c2_t, cx_t; the other columns' product leaves
	// E with weight C2 and E2 with weight CX
	const bool dr = D.dyn_rho;
	vec c2t, cxt;
	if (dr) {
		c2t.set_size(D.T);
		cxt.set_size(D.T);
		for (int t = 0; t < D.T; t++) {
			double td, to;
			ise2(S.s2t(t), S.rhot(t), td, to);
			c2t(t) = td * td + to * to;
			cxt(t) = 2.0 * td * to;
		}
		gd2 = arma::accu(c2t);
		gdx = arma::accu(cxt);
	}
	{
		mat Sp = P.kappa0 * P.Suv0;
		for (int l = 0; l < 2 * R; l++) {
			const double* cl = l < R ? S.U.colptr(l) : S.V.colptr(l - R);
			for (int m = 0; m <= l; m++) {
				const double* cm = m < R ? S.U.colptr(m) : S.V.colptr(m - R);
				double t = 0.0;
				for (int i = 0; i < n; i++) t += cl[i] * cm[i];
				Sp(l, m) += t;
				if (m != l) Sp(m, l) += t;
			}
		}
		S.Puv = rwish(g, inv_spd(Sp), n + P.kappa0);
	}
	if (dr) pass_e_one_dr(D, S, W, c2t, cxt, threads);
	else pass_e_one(D, S, W, threads);
	std::vector<int> ord(R);
	shuffle_order(g, ord);
	std::vector<double> b0(std::max(1, 2 * R - 1));
	for (int oi = 0; oi < R; oi++) {
		const int r = ord[oi];
		for (int side = 0; side < 2; side++) {
			const int idx = side == 0 ? r : R + r;
			// conditional prior from the precision of (u_i, v_i)
			const double pii = S.Puv(idx, idx);
			double v0 = 1.0 / pii;
			{
				int q = 0;
				for (int l = 0; l < 2 * R; l++)
					if (l != idx) b0[q++] = -S.Puv(idx, l) / pii;
			}
			W.m0v.zeros();
			{
				int q = 0;
				for (int l = 0; l < 2 * R; l++) {
					if (l == idx) continue;
					const double* col = l < R ? S.U.colptr(l) : S.V.colptr(l - R);
					const double bl = b0[q++];
					for (int i = 0; i < n; i++) W.m0v(i) += bl * col[i];
				}
			}
			// the fixed side: v_r for the draw of u_r, u_r for the draw of v_r
			const double* w = side == 0 ? S.V.colptr(r) : S.U.colptr(r);
			// with dyn_rho the period weights are in E and E2 (ew = ev_r + etv_r on both sides) and the other columns'
			// parts take theirs, gd2 and gdx; without, a factor of one leaves each part as it is
			const double k2 = dr ? gd2 : 1.0, kx = dr ? gdx : 1.0;
			if (side == 0) {
				W.ev_r = W.ev.slice(0).col(r);
				W.etv_r = W.etv.col(r);
				for (int r2 = 0; r2 < R; r2++) {
					if (r2 == r) continue;
					W.ev_r -= k2 * arma::dot(S.V.col(r2), S.V.col(r)) * S.U.col(r2);
					W.etv_r -= kx * arma::dot(S.U.col(r2), S.V.col(r)) * S.V.col(r2);
				}
			} else {
				if (dr) pass_eu_one_dr(D, W, w, threads);
				else pass_eu_one(D, W, w, threads);
				W.ev_r = W.eu.col(0);
				W.etv_r = W.etu;
				for (int r2 = 0; r2 < R; r2++) {
					if (r2 == r) continue;
					W.ev_r -= kx * arma::dot(S.V.col(r2), S.U.col(r)) * S.U.col(r2);
					W.etv_r -= k2 * arma::dot(S.U.col(r2), S.U.col(r)) * S.V.col(r2);
				}
			}
			double ssw = 0.0;
			for (int i = 0; i < n; i++) ssw += w[i] * w[i];
			const double a = gd2 * ssw + 1.0 / v0;
			const double c = -gdx / (a * a + a * gdx * ssw);
			// Es w (u side) or Es' w (v side)
			auto ew = [&](int i) {
				if (dr) return W.ev_r(i) + W.etv_r(i);
				return side == 0 ? gd2 * W.ev_r(i) + gdx * W.etv_r(i) : gd2 * W.etv_r(i) + gdx * W.ev_r(i);
			};
			double tsum = 0.0;
			for (int i = 0; i < n; i++) tsum += (ew(i) + W.m0v(i) / v0) * w[i];
			const double ah = std::sqrt(1.0 / a), bh = c / (std::sqrt(1.0 / a + ssw * c) + std::sqrt(1.0 / a));   // (sqrt(1/a + ssw c) - sqrt(1/a)) / ssw, exact at ssw = 0
			double se = 0.0;
			for (int i = 0; i < n; i++) {
				W.ee(i) = g.norm();
				se += w[i] * W.ee(i);
			}
			double* out = side == 0 ? S.U.colptr(r) : S.V.colptr(r);
			for (int i = 0; i < n; i++) out[i] = ew(i) / a + c * w[i] * tsum + W.m0v(i) / (a * v0) + ah * W.ee(i) + bh * w[i] * se;
		}
	}
}

// symmetric positions: the weight L_r ~ N(0, l_var) given the coordinates, from the pairs of
// every period (E symmetric: the residual without the product), observation variance s2
inline void sym_weight_stats(const mat& E, const mat& U, const vec& L, int r, double& lin, double& quad) {
	const int n = U.n_rows, R = U.n_cols;
	const vec ur = U.col(r);
	const vec ur2 = arma::square(ur);
	// sum over pairs of E_ij u_ir u_jr: (u' E u - sum_i E_ii u_ir^2) / 2
	double uEu = arma::as_scalar(ur.t() * E * ur);
	for (int i = 0; i < n; i++) uEu -= E(i, i) * ur2(i);
	double cross = 0.0;
	for (int s = 0; s < R; s++) {
		if (s == r) continue;
		const double d = arma::dot(ur, U.col(s));
		cross += L(s) * (d * d - arma::dot(ur2, arma::square(U.col(s))));
	}
	lin += 0.5 * (uEu - cross);
	const double a = arma::accu(ur2);
	quad += 0.5 * (a * a - arma::accu(arma::square(ur2)));
}

// scale split of each column against its weight: U_r -> c U_r, L_r -> L_r / c^2 keeps U L U';
// a slice step on log c under the density with tau_r integrated out, jacobian c^(n - 2)
template <class RNG> void step_uv_split_sym(const cprior& P, cstate& S, bool hier, RNG& g) {
	const int R = S.U.n_cols, n = S.U.n_rows;
	if (R < 1 || n < 2) return;
	bool moved = false;
	for (int r = 0; r < R; r++) {
		const double a = arma::accu(arma::square(S.U.col(r)));
		if (!(a > 0.0)) continue;
		const double l2 = S.L(r) * S.L(r);
		auto lg = [&](double u) {
			const double pu = hier ? -0.5 * (n + 2.0) * std::log1p(std::exp(2.0 * u) * a) : -std::exp(2.0 * u) * a / (2.0 * n);
			return pu - std::exp(-4.0 * u) * l2 / (2.0 * P.l_var) + (n - 2.0) * u;
		};
		const double u = slice1(g, lg, 0.0, 0.5, -inf_d, inf_d);
		if (!std::isfinite(u) || u == 0.0) continue;
		S.U.col(r) *= std::exp(u);
		S.L(r) *= std::exp(-2.0 * u);
		moved = true;
	}
	S.split_visits += 1;
	if (moved) S.split_moved += 1;
}

// symmetric static positions on the period mean (variance s2 / T): tau_r (1 / n while shrinking
// is off), four passes over the rows in random order, then each weight L_r and the scale split
template <class RNG> void step_pos_sym(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int n = D.nr, R = D.R1;
	const double s2e = S.s2 / D.T;
	pass_e_one(D, S, W, threads);
	const mat& E = W.E;
	const bool hier = W.sweep > P.shrink_after;
	vec tau(R);
	for (int r = 0; r < R; r++)
		tau(r) = hier ? rgamma1(g, (2.0 + n) / 2.0) / ((1.0 + arma::accu(arma::square(S.U.col(r)))) / 2.0) : 1.0 / n;
	mat UtU = S.U.t() * S.U;
	const mat Lm = arma::diagmat(S.L);
	std::vector<int> ord(n);
	mat Q(R, R), Lq;
	vec ei(R), z(R);
	for (int pass = 0; pass < 4; pass++) {
		shuffle_order(g, ord);
		for (int oi = 0; oi < n; oi++) {
			const int i = ord[oi];
			const arma::rowvec ui = S.U.row(i);
			// sum over j != i of E_ij u_j
			ei = S.U.t() * E.col(i) - E(i, i) * ui.t();
			Q = Lm * (UtU - ui.t() * ui) * Lm / s2e;
			Q.diag() += tau;
			const mat Qi = inv_spd(0.5 * (Q + Q.t()));
			if (!chol_small(Qi, Lq)) chol_psd(Qi, Lq);
			for (int r = 0; r < R; r++) z(r) = g.norm();
			const vec un = Qi * (S.L % ei) / s2e + Lq * z;
			UtU += un * un.t() - ui.t() * ui;
			S.U.row(i) = un.t();
		}
	}
	for (int r = 0; r < R; r++) {
		double lin = 0.0, quad = 0.0;
		sym_weight_stats(E, S.U, S.L, r, lin, quad);
		const double prec = 1.0 / P.l_var + quad / s2e;
		S.L(r) = lin / s2e / prec + g.norm() / std::sqrt(prec);
	}
	if (P.uv_split_sym) step_uv_split_sym(P, S, hier, g);
	S.V = S.U * arma::diagmat(S.L);
}

// index of the static intercept (-1 when there is none or it moves)
inline int static_intercept(const cdata& D) {
	// with moving coefficients the static prior is the marginal iVs: the joint step is left out
	if (D.dyn_ab || D.nd > 0) return -1;
	for (int k = 0; k < D.p; k++) if (D.one[k]) return k;
	return -1;
}

// two-mode: the static intercept and the rows of one side drawn jointly, the intercept with the
// rows integrated out, then the rows; a proposal with a coordinate outside the box is rejected
template <class RNG> bool joint_b0_rows(RNG& g, const cprior& P, cstate& S, int k0, const mat& Om, const mat& Hc,
	const vec& gv, double sumE, double N, double s2, double box, mat& X) {
	const int d = Om.n_rows, n = Hc.n_cols;
	const double b0 = S.beta(k0);
	mat L;
	if (!chol_small(Om, L)) L = arma::chol(Om, "lower");
	mat Hr = Hc;
	Hr.each_col() += b0 * gv;
	mat rhs(d, n + 1);
	rhs.cols(0, n - 1) = Hr;
	rhs.col(n) = gv;
	const mat Xs = arma::solve(arma::trimatu(L.t()), arma::solve(arma::trimatl(L), rhs));
	const vec xg = Xs.col(n);
	const vec hsum = arma::sum(Hr, 1);
	// prior of the intercept given the other coefficients (precision iV0, or iV0 / s2; mean zero)
	const mat iV0 = beta_prior_prec(P, P.iV0, s2);
	double prec = N / s2 - n * arma::dot(gv, xg) + iV0(k0, k0);
	double lin = (sumE + N * b0) / s2 - arma::dot(xg, hsum);
	for (int k = 0; k < (int) S.beta.n_elem; k++) if (k != k0) lin -= iV0(k0, k) * S.beta(k);
	const double bnew = lin / prec + g.norm() / std::sqrt(prec);
	X = Xs.cols(0, n - 1);
	X.each_col() -= bnew * xg;
	mat Zs(d, n);
	for (int i = 0; i < n; i++)
		for (int r = 0; r < d; r++) Zs(r, i) = g.norm();
	X += arma::solve(arma::trimatu(L.t()), Zs);
	if (box < inf_d && arma::abs(X).max() > box) return false;
	S.beta(k0) = bnew;
	return true;
}

// two-mode positions: rows of U, rows of V, then vec(G), each from its gaussian conditional
template <class RNG> void step_pos_two(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int nr = D.nr, nc = D.nc, R1 = D.R1, R2 = D.R2, p = D.p;
	const double T = D.T, s2 = S.s2;
	mat Wv = S.V * S.G.t();          // nc x R1
	mat EW(nr, R1, arma::fill::zeros);
	// E = sum_t (Z_t - X_t beta) - T (a_i + b_j), with E W
	for (int j = 0; j < nc; j++) {
		const size_t cj = (size_t) j * nr;
		double* Ej = W.E.memptr() + cj;
		for (int i = 0; i < nr; i++) Ej[i] = 0.0;
		for (int t = 0; t < D.T; t++) {
			const double* Zj = S.Z.slice(t).memptr() + cj;
			const double bt = S.Beff(j, t) + (D.dyn_ab ? S.b0(t) : 0.0);
			for (int i = 0; i < nr; i++) Ej[i] += Zj[i] - S.Aeff(i, t) - bt;
			for (int k = 0; k < p; k++) {
				const double bk = S.beta(k);
				if (D.one[k]) {
					for (int i = 0; i < nr; i++) Ej[i] -= bk;
				} else {
					const double* xk = D.xp(t, k) + cj;
					for (int i = 0; i < nr; i++) Ej[i] -= bk * xk[i];
				}
			}
			if (D.has_off) {
				const double* oj = S.OFF.slice(t).memptr() + cj;
				for (int i = 0; i < nr; i++) Ej[i] -= oj[i];
			}
		}
		for (int r = 0; r < R1; r++) {
			const double wjr = Wv(j, r);
			double* ewr = EW.colptr(r);
			for (int i = 0; i < nr; i++) ewr[i] += Ej[i] * wjr;
		}
	}
	auto draw_rows = [&](const mat& Wm, const mat& EWm, mat& out) {
		const int Rk = Wm.n_cols;
		mat Qm = arma::eye(Rk, Rk) + T * (Wm.t() * Wm) / s2;
		mat Qi = inv_spd(Qm), L;
		if (!chol_small(Qi, L)) chol_psd(Qi, L);
		mat mu = EWm * Qi / s2;      // rows: Qi W' e_i / s2 (Qi symmetric)
		for (int i = 0; i < (int) out.n_rows; i++) {
			vec z(Rk);
			for (int r = 0; r < Rk; r++) z(r) = g.norm();
			out.row(i) = mu.row(i) + (L * z).t();
		}
	};
	const int k0 = static_intercept(D);
	if (k0 >= 0) {
		const mat Om = arma::eye(R1, R1) + T * (Wv.t() * Wv) / s2;
		const vec gv = T * arma::sum(Wv, 0).t() / s2;
		const double b0 = S.beta(k0);
		mat X;
		if (joint_b0_rows(g, P, S, k0, Om, EW.t() / s2, gv, arma::accu(W.E), (double) nr * nc * T, s2, inf_d, X)) {
			S.U = X.t();
			W.E -= T * (S.beta(k0) - b0);
		}
	} else {
		draw_rows(Wv, EW, S.U);
	}
	// E' U, then the rows of V given W = U G
	mat EtU(nc, R1);
	for (int j = 0; j < nc; j++) {
		const double* Ej = W.E.memptr() + (size_t) j * nr;
		for (int r = 0; r < R1; r++) {
			const double* ur = S.U.colptr(r);
			double t = 0.0;
			for (int i = 0; i < nr; i++) t += Ej[i] * ur[i];
			EtU(j, r) = t;
		}
	}
	mat Wu = S.U * S.G;              // nr x R2
	draw_rows(Wu, EtU * S.G, S.V);
	// vec(G): precision kron(V'V, U'U) T / s2 + I / wG, linear vec(U' E V) / s2
	mat Pg = T * arma::kron(S.V.t() * S.V, S.U.t() * S.U) / s2 + arma::eye(R1 * R2, R1 * R2) / P.wG;
	mat UEV = EtU.t() * S.V;         // R1 x R2
	vec hg = arma::vectorise(UEV) / s2;
	vec gnew;
	draw_mvn(g, Pg, hg, gnew);
	if (!(P.G_cap < inf_d) || arma::abs(gnew).max() <= P.G_cap) S.G = arma::reshape(gnew, R1, R2);
	else S.g_rail += 1;
}

// generalised inverse gaussian draw on [xlo, xhi], density x^(lam - 1) exp(-(chi / x + psi x) / 2),
// by ratio of uniforms on u = log x with an exact bounding rectangle; NaN after 10,000 failed
// tries (the caller keeps the state, which leaves the target invariant)
template <class RNG> double rgig_cut(RNG& g, double lam, double chi, double psi, double xlo, double xhi) {
	if (!(chi > 0.0) || !(psi > 0.0) || !std::isfinite(chi) || !std::isfinite(psi) || !(xhi > xlo)) return NAN;
	auto lf = [&](double u) { return lam * u - 0.5 * (chi * std::exp(-u) + psi * std::exp(u)); };
	auto dlf = [&](double u) { return lam + 0.5 * chi * std::exp(-u) - 0.5 * psi * std::exp(u); };
	const double ulo = xlo > 0.0 ? std::log(xlo) : -inf_d, uhi = xhi < inf_d ? std::log(xhi) : inf_d;
	double m = std::log((lam + std::sqrt(lam * lam + chi * psi)) / psi);
	m = std::min(std::max(m, ulo), uhi);
	const double lfm = lf(m);
	// k(u) = 1 + (u - m) lf'(u) / 2, the derivative of (u - m) sqrt(f(u) / f(m)) up to a factor:
	// decreasing above m and increasing below it, one root on each side
	auto kf = [&](double u) { return 1.0 + 0.5 * (u - m) * dlf(u); };
	auto hv = [&](double u) { return (u - m) * std::exp(0.5 * (lf(u) - lfm)); };
	auto root = [&](double a, double b) {
		for (int it = 0; it < 200 && std::fabs(b - a) > 1e-12 * (1.0 + std::fabs(a)); it++) {
			const double c = 0.5 * (a + b);
			if ((kf(c) > 0.0) == (kf(a) > 0.0)) a = c; else b = c;
		}
		return 0.5 * (a + b);
	};
	const double s0 = 1.0 / std::sqrt(0.5 * (chi * std::exp(-m) + psi * std::exp(m)));
	double v_hi = 0.0, v_lo = 0.0, s;
	if (m < uhi) {
		s = s0;
		for (int k = 0; k < 200 && kf(m + s) > 0.0 && m + s < uhi; k++) s *= 2.0;
		const double b = std::min(m + s, uhi);
		v_hi = hv(kf(b) > 0.0 ? b : root(m, b));
	}
	if (m > ulo) {
		s = s0;
		for (int k = 0; k < 200 && kf(m - s) > 0.0 && m - s > ulo; k++) s *= 2.0;
		const double a = std::max(m - s, ulo);
		v_lo = hv(kf(a) > 0.0 ? a : root(a, m));
	}
	if (!(v_hi > v_lo)) return std::exp(m);
	for (int it = 0; it < 10000; it++) {
		const double v1 = g.unif(), v2 = v_lo + (v_hi - v_lo) * g.unif();
		if (!(v1 > 0.0)) continue;
		const double u = m + v2 / v1;
		if (u >= ulo && u <= uhi && 2.0 * std::log(v1) <= lf(u) - lfm) return std::exp(u);
	}
	return NAN;
}

// variance components

template <class RNG> mat draw_sab_iw(const cprior& P, const vec& a, const vec& b, double nu, RNG& g) {
	mat Sp = P.eta0 * P.Sab0;
	Sp(0, 0) += arma::dot(a, a);
	Sp(1, 1) += arma::dot(b, b);
	Sp(0, 1) += arma::dot(a, b);
	Sp(1, 0) = Sp(0, 1);
	return inv_spd(rwish(g, inv_spd(Sp), nu));
}

// the variance of one margin's effects x (n actors, c = 1 with centred effects) from its inverse gamma conditional, prior
// scale s0
template <class RNG> inline double margin_var(RNG& g, const cprior& P, int n, int c, double s0, const vec& x) {
	return rinvgamma(g, (P.eta0 + n - c) / 2.0, (P.eta0 * s0 + arma::dot(x, x)) / 2.0);
}

template <class RNG> void step_var(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int c = P.center ? 1 : 0;
	if (D.sym) {
		// one effect per actor: va, reported for both margins, held at sab_tiny with nvar = FALSE
		const double va = D.rvar ? margin_var(g, P, D.nr, c, P.Sab0(0, 0), S.a)
			: P.sab_tiny;
		S.Sab.zeros(2, 2);
		S.Sab(0, 0) = S.Sab(1, 1) = va;
	} else if (!D.two && !(D.rvar && D.cvar)) {
		// one margin: inverse gamma for its variance, the other reported at sab_tiny; none: zero
		S.Sab.zeros(2, 2);
		if (D.rvar) {
			S.Sab(0, 0) = margin_var(g, P, D.nr, c, P.Sab0(0, 0), S.a);
			S.Sab(1, 1) = P.sab_tiny;
		} else if (D.cvar) {
			S.Sab(0, 0) = P.sab_tiny;
			S.Sab(1, 1) = margin_var(g, P, D.nr, c, P.Sab0(1, 1), S.b);
		}
	} else if (!D.two) {
		S.Sab = draw_sab_iw(P, S.a, S.b, P.eta0 + D.nr - c, g);
		if (P.rasab && D.fam == 1) {
			const int n = D.nr;
			W.a_old = S.a;
			for (int i = 0; i < n; i++) {
				W.la(i) = S.a(i) - W.mn1_t(i);
				W.ua(i) = S.a(i) - W.mx0_t(i);
			}
			for (int ss = 0; ss < P.SS; ss++) {
				const double s12 = S.Sab(0, 1), s22 = S.Sab(1, 1), s11 = S.Sab(0, 0);
				const double sa = std::sqrt(s11 - s12 * s12 / s22);
				for (int i = 0; i < n; i++) {
					const double ea = S.b(i) * s12 / s22;
					S.a(i) = ea + sa * rtn_two(g, (W.la(i) - ea) / sa, (W.ua(i) - ea) / sa);
				}
				S.Sab = draw_sab_iw(P, S.a, S.b, P.eta0 + n, g);
			}
			W.delta = S.a - W.a_old;
		}
	} else {
		// a margin switched off keeps its variance (it enters nothing)
		if (D.rvar) S.Sab(0, 0) = margin_var(g, P, D.nr, c, P.Sab0(0, 0), S.a);
		if (D.cvar) S.Sab(1, 1) = margin_var(g, P, D.nc, c, P.Sab0(1, 1), S.b);
		S.Sab(0, 1) = S.Sab(1, 0) = 0.0;
	}
}

// predictor: the rescaling shift of Z, the latent product and E[Z] for the next sweep

// effects of each period from the levels (and deviations)
inline void refresh_eff(const cdata& D, cstate& S) {
	S.Aeff.set_size(D.nr, D.T);
	S.Beff.set_size(D.nc, D.T);
	for (int t = 0; t < D.T; t++) {
		S.Aeff.col(t) = S.a;
		S.Beff.col(t) = S.b;
		if (D.dyn_ab) {
			S.Aeff.col(t) += S.da.col(t);
			S.Beff.col(t) += S.db.col(t);
		}
	}
}

void pass_pred(const cdata& D, cstate& S, cwork& W, bool shift, bool keep, arma::cube& UVPS, int threads) {
	const int nr = D.nr, nc = D.nc, R1 = D.R1, Tuv = D.dyn_uv ? D.T : 1;
	// U V' (one-mode) or U G V' (two-mode) of each period, column j = U w_j, w_j row j of V (V G')
	arma::cube Wt(nc, std::max(R1, 1), Tuv, arma::fill::zeros);
	if (R1 > 0)
		for (int t = 0; t < Tuv; t++) {
			const mat Vx = D.dyn_uv ? mat(S.Vd.slice(t)) : S.V;
			Wt.slice(t) = D.two ? mat(Vx * S.G.t()) : Vx;
		}
	core_for(nc, threads, [&](int j) {
		const size_t cj = (size_t) j * nr;
		if (R1 > 0)
			for (int t = 0; t < Tuv; t++) {
				double* __restrict UVj = W.UVm.slice(t).memptr() + cj;
				const double* Ub = D.dyn_uv ? S.Ud.slice(t).memptr() : S.U.memptr();
				for (int i = 0; i < nr; i++) UVj[i] = 0.0;
				for (int r = 0; r < R1; r++) {
					const double wr = Wt(j, r, t);
					const double* __restrict Ur = Ub + (size_t) r * nr;
					for (int i = 0; i < nr; i++) UVj[i] += Ur[i] * wr;
				}
				if (keep) {
					double* __restrict up = UVPS.slice(t).memptr() + cj;
					for (int i = 0; i < nr; i++) up[i] += UVj[i];
				}
			}
		for (int t = 0; t < D.T; t++) {
			const double* __restrict UVj = W.UVm.slice(D.dyn_uv ? t : 0).memptr() + cj;
			double* __restrict EZj = W.EZ.slice(t).memptr() + cj;
			if (shift) {
				double* __restrict Zj = S.Z.slice(t).memptr() + cj;
				for (int i = 0; i < nr; i++) Zj[i] += W.delta(i);
			}
			const double bj = S.Beff(j, t) + (D.dyn_ab ? S.b0(t) : 0.0);
			const double* __restrict at = S.Aeff.colptr(t);
			for (int i = 0; i < nr; i++) EZj[i] = at[i] + bj + UVj[i];
			for (int k = 0; k < D.p; k++) {
				if (D.dyn_ab && D.one[k]) continue;
				const double bk = S.beta(k);
				if (D.one[k]) {
					for (int i = 0; i < nr; i++) EZj[i] += bk;
				} else {
					const double* __restrict xk = D.xp(t, k) + cj;
					for (int i = 0; i < nr; i++) EZj[i] += bk * xk[i];
				}
			}
			if (D.has_off) {
				const double* __restrict oj = S.OFF.slice(t).memptr() + cj;
				for (int i = 0; i < nr; i++) EZj[i] += oj[i];
			}
		}
	});
}

// binary scale orbit: coefficients and additive effects times c > 0, invariant measure dc / c
// (liu and wu 1999); a metropolis-hastings step on log c with the cells integrated out, gaussian
// proposal from the local quadratic expansion; then Z redrawn given the dyad factor and predictor

// log Phi(x) and the inverse mills ratio phi(x) / Phi(x) by cody's rational approximations (R's
// pnorm_both) with one exponential; in the tails y^2 = yy + e exactly (dekker's product)
inline double cody_central(double x) {
	static const double a[5] = {2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582,
		18154.981253343561249, 0.065682337918207449113};
	static const double b[4] = {47.20258190468824187, 976.09855173777669322, 10260.932208618978205,
		45507.789335026729956};
	const double xsq = x * x;
	double xnum = a[4] * xsq, xden = xsq;
	for (int i = 0; i < 3; i++) {
		xnum = (xnum + a[i]) * xsq;
		xden = (xden + b[i]) * xsq;
	}
	return 0.5 + x * (xnum + a[3]) / (xden + b[3]);
}
inline double cody_tail(double y) {
	static const double c[9] = {0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979,
		597.27027639480026226, 2494.5375852903726711, 6848.1904505362823326, 11602.651437647350124,
		9842.7148383839780218, 1.0765576773720192317e-8};
	static const double d[8] = {22.266688044328115691, 235.38790178262499861, 1519.377599407554805,
		6485.558298266760755, 18615.571640885098091, 34900.952721145977266, 38912.003286093271411,
		19685.429676859990727};
	static const double p[6] = {0.21589853405795699, 0.1274011611602473639, 0.022235277870649807,
		0.001421619193227893466, 2.9112874951168792e-5, 0.02307344176494017303};
	static const double q[5] = {1.28426009614491121, 0.468238212480865118, 0.0659881378689285515,
		0.00378239633202758244, 7.29751555083966205e-5};
	if (y <= 5.656854249492380195206754896838) {
		double xnum = c[8] * y, xden = y;
		for (int i = 0; i < 7; i++) {
			xnum = (xnum + c[i]) * y;
			xden = (xden + d[i]) * y;
		}
		return (xnum + c[7]) / (xden + d[7]);
	}
	const double xsq = 1.0 / (y * y);
	double xnum = p[5] * xsq, xden = xsq;
	for (int i = 0; i < 4; i++) {
		xnum = (xnum + p[i]) * xsq;
		xden = (xden + q[i]) * xsq;
	}
	const double t = xsq * (xnum + p[4]) / (xden + q[4]);
	return (0.398942280401432677939946059934 - t) / y;
}

// y^2 = yy + e exactly (dekker's product)
inline double sq_err(double y, double yy) {
	const double cs = 134217729.0 * y, hi = cs - (cs - y), lo = y - hi;
	return ((hi * hi - yy) + 2.0 * hi * lo) + lo * lo;
}
inline double log_pnorm_lam(double x, double& lam) {
	const double y = std::fabs(x);
	if (y <= 0.67448975) {
		const double ph = cody_central(x);
		lam = 0.398942280401432677939946059934 * std::exp(-0.5 * x * x) / ph;
		return std::log(ph);
	}
	const double yy = y * y, e = sq_err(y, yy), r = cody_tail(y);
	if (x < 0.0) {
		lam = 0.398942280401432677939946059934 / r;
		return std::log(r) - 0.5 * yy - 0.5 * e;
	}
	const double q = std::exp(-0.5 * yy) * (1.0 - 0.5 * e) * r;
	lam = 0.398942280401432677939946059934 * q / (r * (1.0 - q));
	return std::log1p(-q);
}
inline double log_pnorm(double x) {
	const double y = std::fabs(x);
	if (y <= 0.67448975) return std::log(cody_central(x));
	const double yy = y * y, e = sq_err(y, yy), r = cody_tail(y);
	if (x < 0.0) return std::log(r) - 0.5 * yy - 0.5 * e;
	return std::log1p(-std::exp(-0.5 * yy) * (1.0 - 0.5 * e) * r);
}

// two-mode binary fits with moving positions of kind ar1 or t over two or more periods
inline bool size_on(const cdata& D) { return D.two && D.fam == 1 && D.dyn_uv && D.R1 > 0 && D.uvkind != 2 && D.T >= 2; }
// directed one-mode binary fits of the same kind; the cells are independent given the dyad factor
inline bool size1_on(const cdata& D) {
	return !D.two && !D.sym && D.fam == 1 && D.dyn_uv && D.R1 > 0 && D.uvkind != 2 && D.T >= 2 && !D.dyn_rho;
}

// binary fits with zero prior means (D.orbit_ok) take the scale orbit, except fits with moving
// effects whose joint step (directed one-mode, moving positions of kind ar1 or t) moves the
// coefficients
inline bool scale_on(const cdata& D) {
	if (D.fam != 1 || !D.orbit_ok) return false;
	return !(D.dyn_ab && !D.two && !D.sym && D.dyn_uv && D.R1 > 0 && D.uvkind != 2 && D.T >= 2);
}

template <class RNG> void step_scale(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	// two-mode fits with positions: G joins the scaled block, so every product is scaled by c too
	const bool with_g = D.two && D.R1 > 0 && S.G.n_elem > 0;
	const int nr = D.nr, nc = D.nc;
	const size_t ncell = D.ncell;
	const bool one = !D.two;
	const double rho = one ? S.rho : 0.0;
	const double sdc = std::sqrt(1.0 - std::fabs(rho)), isd = 1.0 / sdc;
	const double sgr = rho >= 0 ? 1.0 : -1.0;
	W.sc_visits += 1;
	// prior terms of the scaled block
	double A = 0.0, d = D.nd > 0 ? 0.0 : D.p;
	{
		if (D.dyn_b0) {
			// moving effects with an intercept: the intercept path (held at 0 in beta) under its random walk,
			// the other coefficients under iV0x
			const mat iVx = beta_prior_prec(P, P.iV0x, S.s2);
			const int nx = (int) D.xk.size();
			for (int q = 0; q < nx; q++)
				for (int r = 0; r < nx; r++) A += S.beta(D.xk[q]) * iVx(q, r) * S.beta(D.xk[r]);
			double ss = S.b0(0) * S.b0(0) / P.b0_var;
			for (int t = 1; t < D.T; t++) {
				const double e = S.b0(t) - S.b0(t - 1);
				ss += e * e / (S.sig_b * S.sig_b * D.gap[t - 1]);
			}
			A += ss;
			d = nx + D.T;
		} else if (D.nd == 0) {
			mat iV0 = beta_prior_prec(P, P.iV0, S.s2);
			A += arma::as_scalar(S.beta.t() * iV0 * S.beta);
		}
		dyn_prior_form(D, P, S, A, d);
		ab_prior_form(D, P, S, A, d);
		// moving effects: the deviations scale with the levels, under their ar(1) prior
		dev_prior_form(D, P, S, A, d);
		if (with_g) {
			A += arma::accu(arma::square(S.G)) / P.wG;
			d += (double) S.G.n_elem;
		}
	}
	const double u_cap = with_g && P.G_cap < inf_d ? std::log(P.G_cap / arma::abs(S.G).max()) : inf_d;
	// dyad factor given Z (one-mode, rho != 0), and the cells of the likelihood
	W.sc_es.clear();
	W.sc_mm.clear();
	W.sc_sg.clear();
	W.sc_off.assign(ncell * D.T, 0.0);
	for (int t = 0; t < D.T; t++) {
		const double* UV = W.UVm.slice(D.dyn_uv ? t : 0).memptr();
		const double* Z = S.Z.slice(t).memptr();
		const double* EZ = W.EZ.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * ncell;
		double* off = W.sc_off.data() + (size_t) t * ncell;
		if (one && rho != 0.0) {
			const double prec = 1.0 / std::fabs(rho) + 2.0 / (sdc * sdc), sdf = 1.0 / std::sqrt(prec);
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < j; i++) {
					const size_t ij = (size_t) j * nr + i, ji = (size_t) i * nr + j;
					const double e1 = Z[ij] - EZ[ij], e2 = Z[ji] - EZ[ji];
					const double f = (e1 + sgr * e2) / (sdc * sdc) / prec + sdf * g.norm();
					off[ij] = f;
					off[ji] = sgr * f;
				}
		}
		for (size_t c = 0; c < ncell; c++) {
			int y = yc[c];
			if (D.sym) {
				// symmetric: each pair once, from its upper cell
				const size_t i = c % nr, j = c / nr;
				if (i >= j) continue;
				y = pair_y(yc, c, i * nr + j);
			}
			if (y < 0) continue;
			if (one && (c % nr) == (c / nr)) continue;
			W.sc_es.push_back(with_g ? EZ[c] : EZ[c] - UV[c]);
			W.sc_mm.push_back((with_g ? 0.0 : UV[c]) + off[c]);
			W.sc_sg.push_back(y == 1 ? 1 : -1);
		}
	}
	const size_t m = W.sc_es.size();
	const double* es = W.sc_es.data();
	const double* mm = W.sc_mm.data();
	const signed char* sg = W.sc_sg.data();
	// log density on the orbit, u = log c relative to the current state, with its first two derivatives
	// the cells' terms in chunks on the call's threads, then summed in cell order
	W.sc_t1.resize(m);
	W.sc_t2.resize(m);
	W.sc_t3.resize(m);
	double* t1 = W.sc_t1.data();
	double* t2 = W.sc_t2.data();
	double* t3 = W.sc_t3.data();
	const int nch = (int) std::min<size_t>(64, (m + 2047) / 2048);
	auto lg = [&](double u, double& d1, double& d2) {
		const double k = std::exp(u);
		core_for(nch, threads, [&](int h) {
			const size_t c0 = m * h / nch, c1 = m * (h + 1) / nch;
			for (size_t c = c0; c < c1; c++) {
				const double x = sg[c] * (k * es[c] + mm[c]) * isd;
				double lam;
				t1[c] = log_pnorm_lam(x, lam);
				const double dx = sg[c] * k * es[c] * isd;
				t2[c] = lam * dx;
				t3[c] = -lam * (x + lam) * dx * dx + lam * dx;
			}
		});
		double ll = 0.0, g1 = 0.0, g2 = 0.0;
		for (size_t c = 0; c < m; c++) {
			ll += t1[c];
			g1 += t2[c];
			g2 += t3[c];
		}
		W.sc_evals += 1;
		d1 = d - A * k * k + g1;
		d2 = -2.0 * A * k * k + g2;
		return d * u - 0.5 * A * k * k + ll;
	};
	// Metropolis-Hastings with a Gaussian Newton-step proposal; reverse proposal at the proposed point
	auto prop = [&](double u, double d1, double d2, double& mu, double& sd) {
		const double v = d2 < -1e-8 ? -1.0 / d2 : 1e-2;
		sd = std::sqrt(v);
		mu = u + d1 * v;
	};
	double g1a, g2a, g1b, g2b, mua, sda, mub, sdb;
	const double l0 = lg(0.0, g1a, g2a);
	if (!std::isfinite(l0)) return;
	prop(0.0, g1a, g2a, mua, sda);
	const double u_prop = mua + sda * g.norm();
	if (u_prop > u_cap) return;
	const double l1 = lg(u_prop, g1b, g2b);
	if (!std::isfinite(l1)) return;
	prop(u_prop, g1b, g2b, mub, sdb);
	const double lq_fwd = -0.5 * (u_prop - mua) * (u_prop - mua) / (sda * sda) - std::log(sda);
	const double lq_rev = -0.5 * (0.0 - mub) * (0.0 - mub) / (sdb * sdb) - std::log(sdb);
	if (!(std::log(g.unif()) < l1 - l0 + lq_rev - lq_fwd)) return;
	const double u_new = u_prop;
	const double kc = std::exp(u_new);
	if (kc == 1.0) return;
	W.sc_moved += 1;
	S.beta *= kc;
	S.a *= kc;
	S.b *= kc;
	if (D.dyn_b0) S.b0 *= kc;
	if (D.dyn_ab) {
		S.da *= kc;
		S.db *= kc;
	}
	if (with_g) S.G *= kc;
	scale_dyn(D, S, kc);
	// Z given the factor and the scaled predictor
	const double sdiag = std::sqrt(1.0 + rho);
	for (int t = 0; t < D.T; t++) {
		const double* UV = W.UVm.slice(D.dyn_uv ? t : 0).memptr();
		double* Z = S.Z.slice(t).memptr();
		const double* EZ = W.EZ.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * ncell;
		const double* off = W.sc_off.data() + (size_t) t * ncell;
		for (size_t c = 0; c < ncell; c++) {
			const double eta = with_g ? kc * EZ[c] : kc * (EZ[c] - UV[c]) + UV[c];
			if (D.sym) {
				const size_t i = c % nr, j = c / nr;
				if (i > j) continue;
				if (i == j) {
					Z[c] = eta;
					continue;
				}
				Z[c] = Z[i * nr + j] = draw_z(g, pair_y(yc, c, i * nr + j), eta, 1.0, 1.0);
				continue;
			}
			if (one && (c % nr) == (c / nr)) {
				Z[c] = eta + sdiag * g.norm();
				continue;
			}
			const double mu = eta + off[c];
			Z[c] = draw_z(g, yc[c], mu, sdc, isd);
		}
	}
}

// reciprocity of directed binary fits, drawn with the latent pairs integrated out; the latent
// array is then drawn exactly given rho (every rho_coll_every sweeps, at the start of the sweep)

inline bool rho_coll_on(const cdata& D) { return D.fam == 1 && !D.two && !D.sym && D.dcor && !D.dyn_rho; }
const int rho_coll_every = 25;

// (x, y) ~ N(0, [1 r; r 1]) given x > a, y > b, drawn exactly: x from its marginal by rejection
// from a tilted normal (tangent envelope at the mode), then y given x from its truncated normal
template <class RNG> void rbvn_orthant(RNG& g, double a, double b, double r, double& x, double& y) {
	const bool swap = b > a;
	if (swap) std::swap(a, b);
	const double sd = std::sqrt(1.0 - r * r), rs = r / sd;
	auto mills = [](double z) { return std::exp(lame_ae::dnorm_log(z) - lame_ae::log_pnorm(z)); };
	double x0 = std::max(a, 0.0);
	for (int it = 0; it < 40 && r != 0.0; it++) {
		const double z = (r * x0 - b) / sd, m = mills(z);
		const double d1 = -x0 + rs * m, d2 = -1.0 - rs * rs * std::max(m * (z + m), 0.0);
		const double nx = std::max(a, x0 - d1 / d2);
		const bool done = std::fabs(nx - x0) < 1e-10;
		x0 = nx;
		if (done) break;
	}
	const double z0 = (r * x0 - b) / sd;
	const double tilt = r == 0.0 ? 0.0 : rs * mills(z0);
	const double lenv = lame_ae::log_pnorm(z0) - tilt * x0;
	for (;;) {
		const double xx = tilt + rtn_lower(g, a - tilt);
		if (r == 0.0 || std::log(g.unif()) < lame_ae::log_pnorm((r * xx - b) / sd) - tilt * xx - lenv) {
			x = xx;
			break;
		}
	}
	y = r * x + sd * rtn_lower(g, (b - r * x) / sd);
	if (swap) std::swap(x, y);
}

template <class RNG> void step_rho_coll(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int n = D.nr, nb = W.nb;
	const double sc = std::sqrt(S.s2), isc = 1.0 / sc;
	// pairs with both cells observed, per column block: scaled thresholds and the product of the signs
	std::vector<std::vector<double>> ta(nb), tb(nb);
	std::vector<std::vector<signed char>> ts(nb);
	core_for(nb, threads, [&](int blk) {
		for (int t = 0; t < D.T; t++) {
			const double* EZ = W.EZ.slice(t).memptr();
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			for (int j = W.zb[blk]; j < W.zb[blk + 1]; j++)
				for (int i = 0; i < j; i++) {
					const size_t ij = (size_t) j * n + i, ji = (size_t) i * n + j;
					if (yc[ij] < 0 || yc[ji] < 0) continue;
					const double s1 = yc[ij] == 1 ? 1.0 : -1.0, s2 = yc[ji] == 1 ? 1.0 : -1.0;
					ta[blk].push_back(s1 * EZ[ij] * isc);
					tb[blk].push_back(s2 * EZ[ji] * isc);
					ts[blk].push_back(s1 * s2 > 0.0 ? 1 : -1);
				}
		}
	});
	std::vector<double> part(nb);
	auto lf = [&](double r) {
		if (!rho_inside(r)) return -inf_d;
		core_for(nb, threads, [&](int blk) {
			lame_ae::PlanCache pc;
			const std::vector<double>& A = ta[blk];
			const std::vector<double>& B = tb[blk];
			const std::vector<signed char>& C = ts[blk];
			double s = 0.0;
			for (size_t k = 0; k < A.size(); k++) s += lame_ae::log_phi2_plan(A[k], B[k], pc.get(C[k] > 0 ? r : -r));
			part[blk] = s;
		});
		double s = 0.0;
		for (int blk = 0; blk < nb; blk++) s += part[blk];
		if (!std::isfinite(s)) return -inf_d;
		return s + P.rho_power * (std::log1p(r) + std::log1p(-r));
	};
	const double r1 = slice1(g, lf, S.rho, 0.1, -1.0, 1.0);
	if (r1 == S.rho) return;
	S.rho = r1;
	// the latent array given the new rho (missing cells uncut)
	const double sdc = std::sqrt(1.0 - r1 * r1), sdiag = sc * std::sqrt(1.0 + r1);
	core_for(nb, threads, [&](int blk) {
		auto& gb = W.xo[blk];
		for (int t = 0; t < D.T; t++) {
			double* Z = S.Z.slice(t).memptr();
			const double* EZ = W.EZ.slice(t).memptr();
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			for (int j = W.zb[blk]; j < W.zb[blk + 1]; j++) {
				for (int i = 0; i < j; i++) {
					const size_t ij = (size_t) j * n + i, ji = (size_t) i * n + j;
					const double e1 = EZ[ij], e2 = EZ[ji];
					const int y1 = yc[ij], y2 = yc[ji];
					if (y1 >= 0 && y2 >= 0) {
						const double s1 = y1 == 1 ? 1.0 : -1.0, s2 = y2 == 1 ? 1.0 : -1.0;
						double x, y;
						rbvn_orthant(gb, -s1 * e1 * isc, -s2 * e2 * isc, r1 * s1 * s2, x, y);
						Z[ij] = e1 + sc * s1 * x;
						Z[ji] = e2 + sc * s2 * y;
					} else if (y1 >= 0) {
						const double u = draw_z(gb, y1, e1 * isc, 1.0, 1.0) - e1 * isc;
						Z[ij] = e1 + sc * u;
						Z[ji] = e2 + sc * (r1 * u + sdc * gb.norm());
					} else if (y2 >= 0) {
						const double u = draw_z(gb, y2, e2 * isc, 1.0, 1.0) - e2 * isc;
						Z[ji] = e2 + sc * u;
						Z[ij] = e1 + sc * (r1 * u + sdc * gb.norm());
					} else {
						const double u = gb.norm();
						Z[ij] = e1 + sc * u;
						Z[ji] = e2 + sc * (r1 * u + sdc * gb.norm());
					}
				}
				const size_t jj = (size_t) j * n + j;
				Z[jj] = EZ[jj] + sdiag * gb.norm();
			}
		}
	});
}

// collapsed per-actor move of binary fits: an actor's level with its position (two-mode: its path)
// by one Metropolis-Hastings step with the latent array integrated out given the dyad factor,
// then Z; centring is kept through the intercept, so only the actor's own cells change

inline mat inv_act(const mat& A, const std::vector<int>& act);
inline void ar_trans(const cdata& D, double r, double w, vec& f, vec& q);
inline void kind_trans(const cdata& D, const cprior& P, const cstate& S, bool vside, int i, const vec& fa, const vec& qa,
	double w, vec& f, vec& q, double& w0);

inline bool actor_on(const cdata& D) {
	if (D.fam != 1 || D.sym || D.nr < 3 || (D.two && D.nc < 3) || D.pa >= 0 || D.dyn_rho) return false;
	const bool lev = D.rvar || D.cvar;
	if (D.two) return size_on(D);
	return lev || (D.R1 > 0 && !D.dyn_uv);
}

// every 5th sweep (two-mode: every 4th)
inline int actor_every(const cdata& D) { return D.two ? 4 : 5; }

// log prior of the intercept along a shift c of every period, -(q c^2 + 2 l c) / 2;
// kinds: 1 the dyn_b0 path, 2 the moving intercept path, 3 the static intercept, 0 none
struct icpt_form {
	int kind = 0, pm = -1;
	double q = 0.0, l = 0.0;
};
inline icpt_form icpt_shift_form(const cdata& D, const cprior& P, const cstate& S) {
	icpt_form f;
	if (!(D.p > 0 && D.one[0])) return f;
	if (D.dyn_b0) {
		f.kind = 1;
		f.q = 1.0 / P.b0_var;
		f.l = (S.b0(0) - P.b0_mean) / P.b0_var;
		return f;
	}
	if (D.dyn_icpt) {
		const int pm = D.dpos[0], gg = D.dgrp[pm];
		f.kind = 2;
		f.pm = pm;
		if (D.gkind[gg] == 0) {
			const double v0 = coef_v0(P, S, pm);
			f.q = 1.0 / v0;
			f.l = S.mu(pm) / v0;
		} else {
			const mat Qm = coef_path_prec(D, P, S, pm, S.rho_g(gg), S.sig_g(gg) * S.sig_g(gg));
			vec h(D.T, arma::fill::zeros);
			if (D.gkind[gg] == 1) h(0) = P.m0r(pm) / P.b0r(pm);
			f.q = arma::accu(Qm);
			f.l = arma::accu(Qm * coef_dev(D, S, pm) - h);
		}
		return f;
	}
	if (D.dyn_ab) return f;
	if (D.nd == 0) {
		const mat Pr = beta_prior_prec(P, P.iV0, S.s2);
		f.kind = 3;
		f.q = Pr(0, 0);
		f.l = arma::dot(Pr.row(0).t(), S.beta);
		return f;
	}
	int q = -1;
	for (int r = 0; r < (int) D.sk.size(); r++) if (D.sk[r] == 0) q = r;
	if (q < 0) return f;
	const mat Pr = beta_prior_prec(P, P.iVs, S.s2);
	vec bx(D.sk.size());
	for (size_t r = 0; r < D.sk.size(); r++) bx(r) = S.beta(D.sk[r]);
	f.kind = 3;
	f.q = Pr(q, q);
	f.l = arma::dot(Pr.row(q).t(), bx);
	return f;
}
inline void icpt_shift(const cdata& D, cstate& S, icpt_form& f, double c) {
	if (f.kind == 1) S.b0 += c;
	else if (f.kind == 2) {
		S.bd.row(f.pm) += c;
		if (D.gkind[D.dgrp[f.pm]] == 0) S.mu(f.pm) += c;
		for (int t = 0; t < D.T; t++) S.OFF.slice(t) += c;
	} else if (f.kind == 3) S.beta(0) += c;
	f.l += f.q * c;
}

// one Metropolis-Hastings step on x with the Gaussian proposal of the local quadratic expansion,
// x' ~ N(x + H^-1 gr, H^-1); the targets are log-concave, so H is positive definite
template <class RNG, class F> bool newton_mh(RNG& g, F lg, vec& x) {
	const int k = x.n_elem;
	vec g0, g1;
	mat H0, H1, L0, L1;
	const double l0 = lg(x, g0, H0);
	if (!std::isfinite(l0) || !chol_small(H0, L0)) return false;
	vec z(k);
	for (int i = 0; i < k; i++) z(i) = g.norm();
	const vec m0 = x + arma::solve(arma::trimatu(L0.t()), arma::solve(arma::trimatl(L0), g0));
	const vec x1 = m0 + arma::solve(arma::trimatu(L0.t()), z);
	const double l1 = lg(x1, g1, H1);
	if (!std::isfinite(l1) || !chol_small(H1, L1)) return false;
	const vec m1 = x1 + arma::solve(arma::trimatu(L1.t()), arma::solve(arma::trimatl(L1), g1));
	const vec r = L1.t() * (x - m1);
	double ld0 = 0.0, ld1 = 0.0;
	for (int i = 0; i < k; i++) {
		ld0 += std::log(L0(i, i));
		ld1 += std::log(L1(i, i));
	}
	if (!(std::log(g.unif()) < l1 - l0 + (-0.5 * arma::dot(r, r) + ld1) - (-0.5 * arma::dot(z, z) + ld0))) return false;
	x = x1;
	return true;
}

// the prior precision Qb and linear term hb of the dyn_b0 intercept path: N(b0_mean, b0_var) in the first period, then a
// random walk with variance sig_b^2 per unit of gap
inline void b0_walk_prior(const cdata& D, const cprior& P, const cstate& S, mat& Qb, vec& hb) {
	const int T = D.T;
	Qb.zeros(T, T);
	hb.zeros(T);
	Qb(0, 0) = 1.0 / P.b0_var;
	hb(0) = P.b0_mean / P.b0_var;
	const double sb2 = S.sig_b * S.sig_b;
	for (int t = 1; t < T; t++) {
		const double w = 1.0 / (sb2 * D.gap[t - 1]);
		Qb(t - 1, t - 1) += w;
		Qb(t, t) += w;
		Qb(t - 1, t) -= w;
		Qb(t, t - 1) -= w;
	}
}

// the shared factor of each pair i < j (column j outer) of one period with nrow rows: f = ((A_ij - B_ij) + sgr (A_ji -
// B_ji)) / v / prec + sdf e, e standard normal, put in out_ij and sgr f in out_ji (added to them with kAdd)
template <bool kAdd, class RNG>
inline void pair_factor(RNG& g, int nrow, int ncol, const double* A, const double* B, double sgr, double v, double prec,
                        double sdf, double* out) {
	for (int j = 0; j < ncol; j++)
		for (int i = 0; i < j; i++) {
			const size_t ij = (size_t) j * nrow + i, ji = (size_t) i * nrow + j;
			const double f = ((A[ij] - B[ij]) + sgr * (A[ji] - B[ji])) / v / prec + sdf * g.norm();
			if constexpr (kAdd) {
				out[ij] += f;
				out[ji] += sgr * f;
			} else {
				out[ij] = f;
				out[ji] = sgr * f;
			}
		}
}

template <class RNG> void step_actor_move(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int n = D.nr, nc = D.nc, T = D.T, R = D.R1;
	const size_t ncell = D.ncell;
	const bool two = D.two;
	const double rho = two ? 0.0 : S.rho;
	const double sdc = std::sqrt(1.0 - std::fabs(rho)), isd = 1.0 / sdc;
	const double sgr = rho >= 0.0 ? 1.0 : -1.0;
	const bool cen = P.center;
	icpt_form ic = icpt_shift_form(D, P, S);
	bool lev = D.rvar || D.cvar;
	if (cen && ic.kind == 0) lev = false;
	const bool pos = !two && R > 0 && !D.dyn_uv;
	// two-mode: the moving path with the level (the class is size_on: moving positions)
	const bool pth = two;
	if (!lev && !pos && !pth) return;
	// the levels' prior precision over the active margins
	std::vector<int> act;
	if (D.rvar) act.push_back(0);
	if (D.cvar) act.push_back(1);
	const mat Pab = lev ? inv_act(S.Sab, act) : mat(2, 2, arma::fill::zeros);
	// the positions' precision, drawn from its conditional
	mat Puv;
	if (pos) {
		const mat Wm = arma::join_rows(S.U, S.V);
		Puv = rwish(g, inv_spd(mat(P.kappa0 * P.Suv0 + Wm.t() * Wm)), n + P.kappa0);
	}
	// the shared dyad factor given Z (directed, rho != 0)
	W.sc_off.assign(ncell * T, 0.0);
	if (rho != 0.0) {
		const double prec = 1.0 / std::fabs(rho) + 2.0 / (sdc * sdc), sdf = 1.0 / std::sqrt(prec);
		for (int t = 0; t < T; t++)
			pair_factor<false>(g, n, n, S.Z.slice(t).memptr(), W.EZ.slice(t).memptr(), sgr, sdc * sdc, prec, sdf,
			                   W.sc_off.data() + (size_t) t * ncell);
	}
	double* EZa = W.EZ.memptr();
	double* UVa = W.UVm.memptr();
	const double* offa = W.sc_off.data();
	// observed cells of one actor's side: base predictor without the actor's own product, sign, partner
	// weights and, for paths, where the cell's period block starts in x
	std::vector<double> cb, cw;
	std::vector<signed char> cs;
	std::vector<int> cpb;
	std::vector<mat> Wp(T);
	int Rs = 0, o = 0, k = 0;
	auto gather = [&](int i, bool row, const mat& Os) {
		cb.clear();
		cs.clear();
		cw.clear();
		cpb.clear();
		const arma::cube& Xd = row ? S.Ud : S.Vd;
		const int np = two && row ? nc : n;
		for (int t = 0; t < T; t++) {
			const signed char* yc = D.yc.data() + (size_t) t * ncell;
			for (int j = 0; j < np; j++) {
				if (!two && j == i) continue;
				const size_t c = row ? (size_t) j * n + i : (size_t) i * n + j;
				const int y = yc[c];
				if (y < 0) continue;
				double b = EZa[(size_t) t * ncell + c] + offa[(size_t) t * ncell + c];
				if (pos) {
					const mat& Xs = row ? S.U : S.V;
					for (int r = 0; r < R; r++) {
						b -= Xs(i, r) * Os(j, r);
						cw.push_back(Os(j, r));
					}
				}
				if (pth) {
					for (int r = 0; r < Rs; r++) {
						b -= Xd(i, r, t) * Wp[t](j, r);
						cw.push_back(Wp[t](j, r));
					}
					cpb.push_back(o + t * Rs);
				}
				cb.push_back(b);
				cs.push_back(y == 1 ? 1 : -1);
			}
		}
	};
	// a change dv (one value per partner) of the actor's cells in every period, the diagonal by ddiag
	auto shift_cells = [&](int i, bool row, const vec& dv, double ddiag) {
		const int np = two && row ? nc : n;
		for (int t = 0; t < T; t++) {
			double* EZ = EZa + (size_t) t * ncell;
			for (int j = 0; j < np; j++) {
				if (!two && j == i) continue;
				EZ[row ? (size_t) j * n + i : (size_t) i * n + j] += dv(j);
			}
			if (!two) EZ[(size_t) i * n + i] += ddiag;
		}
	};
	auto shift_uv = [&](int i, bool row, const vec& dv, double ddiag) {
		for (int j = 0; j < n; j++) {
			if (j == i) continue;
			UVa[row ? (size_t) j * n + i : (size_t) i * n + j] += dv(j);
		}
		UVa[(size_t) i * n + i] += ddiag;
	};
	// joint log conditional of the level shift d (when the margin is on, o = 1) and the side's position
	// x, plus the probit factors of the side's cells; two-mode: x is the path, period by period, under
	// its AR(1) prior with tridiagonal precision (diagonal qd, off-diagonal qo)
	double a1 = 0.0, a2 = 1.0;
	mat Pc;
	vec mu, qd, qo;
	// the sums run in local accumulators (gradient ga, lower triangle of H by rows in ha)
	std::vector<double> ga, ha, cl_lp, cl_c1, cl_c2;
	auto joint_lg = [&](const vec& x, vec& gr, mat& H) {
		gr.zeros(k);
		H.zeros(k, k);
		double ll = 0.0;
		const double d = o ? x(0) : 0.0;
		if (o) {
			ll = -0.5 * a2 * d * d - a1 * d;
			gr(0) = -a2 * d - a1;
			H(0, 0) = a2;
		}
		if (pos) {
			const vec dx = x.subvec(o, k - 1) - mu;
			const vec pd = Pc * dx;
			ll -= 0.5 * arma::dot(dx, pd);
			gr.subvec(o, k - 1) = -pd;
			H.submat(o, o, k - 1, k - 1) = Pc;
		}
		if (pth) {
			if (P.box < inf_d && arma::abs(x.subvec(o, k - 1)).max() > P.box) return -inf_d;
			for (int r = 0; r < Rs; r++)
				for (int t = 0; t < T; t++) {
					const int it = o + t * Rs + r;
					double qx = qd(t) * x(it);
					if (t > 0) qx += qo(t) * x(it - Rs);
					if (t < T - 1) qx += qo(t + 1) * x(it + Rs);
					ll -= 0.5 * x(it) * qx;
					gr(it) = -qx;
					H(it, it) = qd(t);
					if (t > 0) H(it, it - Rs) = H(it - Rs, it) = qo(t);
				}
		}
		const int Rp = pos ? R : Rs;
		ga.resize(k);
		ha.resize((size_t) k * (k + 1) / 2);
		for (int r = 0; r < k; r++) {
			ga[r] = gr(r);
			for (int q = 0; q <= r; q++) ha[(size_t) r * (r + 1) / 2 + q] = H(r, q);
		}
		double* gp = ga.data();
		double* hp = ha.data();
		const double* xq = x.memptr();
		const size_t ncl = cb.size();
		// the cells' terms in chunks on the call's threads, then summed in cell order
		cl_lp.resize(ncl);
		cl_c1.resize(ncl);
		cl_c2.resize(ncl);
		auto cell_terms = [&](size_t c0, size_t c1) {
			for (size_t c = c0; c < c1; c++) {
				const int pb = pth ? cpb[c] : o;
				double eta = cb[c] + d;
				const double* w = cw.data() + c * Rp;
				for (int r = 0; r < Rp; r++) eta += xq[pb + r] * w[r];
				const double s = cs[c], xx = s * eta * isd;
				double lam;
				cl_lp[c] = log_pnorm_lam(xx, lam);
				cl_c1[c] = lam * s * isd;
				cl_c2[c] = lam * (xx + lam) * isd * isd;
			}
		};
		const int nch = threads > 1 ? (int) std::min<size_t>(threads, ncl / 256) : 0;
		if (nch > 1)
			core_for(nch, threads, [&](int h) { cell_terms(ncl * h / nch, ncl * (h + 1) / nch); });
		else
			cell_terms(0, ncl);
		for (size_t c = 0; c < ncl; c++) {
			// pb: where the cell's position block starts in x
			const int pb = pth ? cpb[c] : o;
			const double* w = cw.data() + c * Rp;
			ll += cl_lp[c];
			const double c1 = cl_c1[c], c2 = cl_c2[c];
			if (o) {
				gp[0] += c1;
				hp[0] += c2;
			}
			for (int r = 0; r < Rp; r++) {
				const int rr = pb + r;
				double* hr = hp + (size_t) rr * (rr + 1) / 2;
				gp[rr] += c1 * w[r];
				if (o) hr[0] += c2 * w[r];
				for (int q = 0; q <= r; q++) hr[pb + q] += c2 * w[r] * w[q];
			}
		}
		for (int r = 0; r < k; r++) {
			gr(r) = ga[r];
			for (int q = 0; q <= r; q++) H(r, q) = H(q, r) = ha[(size_t) r * (r + 1) / 2 + q];
		}
		return ll;
	};
	auto perm = [&](int m) {
		std::vector<int> ord(m);
		shuffle_order(g, ord);
		return ord;
	};
	const int nmax = std::max(n, nc);
	vec dv(nmax), duv(nmax);
	bool lev_moved = false;
	// one actor's visit over the sides s0 <= side < s1 (one-mode: both sides; two-mode: one side):
	// the side's level with its static position or its path
	auto visit = [&](int i, int s0, int s1) {
		for (int side = s0; side < s1; side++) {
			const bool row = side == 0;
			o = lev && (row ? D.rvar : D.cvar) ? 1 : 0;
			Rs = pth ? (row ? D.R1 : D.R2) : 0;
			k = o + (pos ? R : 0) + Rs * T;
			if (k == 0) continue;
			if (pth) {
				vec fa, qa, f, q;
				double w0;
				ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
				kind_trans(D, P, S, !row, i, fa, qa, S.w_uv, f, q, w0);
				qd.set_size(T);
				qo.zeros(T);
				for (int t = 0; t < T; t++) {
					qd(t) = (t == 0 ? 1.0 / w0 : 1.0 / q(t)) + (t < T - 1 ? f(t + 1) * f(t + 1) / q(t + 1) : 0.0);
					if (t > 0) qo(t) = -f(t) / q(t);
				}
			}
			const int m = row ? 0 : 1;
			const double nn = two && !row ? nc : n;
			const double cfac = cen ? 1.0 / nn : 0.0;
			if (o) {
				a1 = 0.0;
				for (int s = 0; s < 2; s++) {
					if (Pab(m, s) == 0.0) continue;
					const vec& ls = s == 0 ? S.a : S.b;
					a1 += Pab(m, s) * (ls(i) - (cen ? arma::mean(ls) : 0.0));
				}
				a2 = Pab(m, m) * (cen ? (nn - 1.0) / nn : 1.0);
				if (cen) {
					a1 += cfac * ic.l;
					a2 += cfac * cfac * ic.q;
				}
			}
			mat& Xs = row ? S.U : S.V;
			const mat& Os = row ? S.V : S.U;
			if (pos) {
				const arma::uvec is = row ? arma::regspace<arma::uvec>(0, R - 1) : arma::regspace<arma::uvec>(R, 2 * R - 1);
				const arma::uvec io = row ? arma::regspace<arma::uvec>(R, 2 * R - 1) : arma::regspace<arma::uvec>(0, R - 1);
				Pc = Puv.submat(is, is);
				mu = -arma::solve(Pc, mat(Puv.submat(is, io))) * Os.row(i).t();
			}
			gather(i, row, Os);
			vec x(k);
			if (o) x(0) = 0.0;
			if (pos) x.subvec(o, k - 1) = Xs.row(i).t();
			if (pth) {
				const arma::cube& Xd = row ? S.Ud : S.Vd;
				for (int t = 0; t < T; t++)
					for (int r = 0; r < Rs; r++) x(o + t * Rs + r) = Xd(i, r, t);
			}
			const vec x0 = x;
			if (!newton_mh(g, joint_lg, x)) continue;
			const double d = o ? x(0) : 0.0;
			if (d != 0.0) {
				vec& lv = row ? S.a : S.b;
				lev_moved = true;
				if (cen) lv -= d / nn;
				lv(i) += d;
				if (cen) icpt_shift(D, S, ic, cfac * d);
			}
			if (pth) {
				// the actor's cells of every period move by the level's shift and the change of the product
				arma::cube& Xd = row ? S.Ud : S.Vd;
				const int np = row ? nc : n;
				for (int t = 0; t < T; t++) {
					double* EZ = EZa + (size_t) t * ncell;
					double* UV = UVa + (size_t) t * ncell;
					const mat& Wm = Wp[t];
					for (int j = 0; j < np; j++) {
						double v = 0.0;
						for (int r = 0; r < Rs; r++) v += (x(o + t * Rs + r) - Xd(i, r, t)) * Wm(j, r);
						const size_t c = row ? (size_t) j * n + i : (size_t) i * n + j;
						EZ[c] += v + d;
						UV[c] += v;
					}
					for (int r = 0; r < Rs; r++) Xd(i, r, t) = x(o + t * Rs + r);
				}
				continue;
			}
			double ddiag = d, duvd = 0.0;
			duv.zeros();
			if (pos) {
				const vec dx = x.subvec(o, k - 1) - x0.subvec(o, k - 1);
				for (int j = 0; j < n; j++) {
					double v = 0.0;
					for (int r = 0; r < R; r++) v += dx(r) * Os(j, r);
					duv(j) = v;
				}
				for (int r = 0; r < R; r++) duvd += row ? dx(r) * S.V(i, r) : S.U(i, r) * dx(r);
				shift_uv(i, row, duv, duvd);
				Xs.row(i) = x.subvec(o, k - 1).t();
			}
			dv = duv + d;
			ddiag += duvd;
			shift_cells(i, row, dv, ddiag);
		}
	};
	if (two) {
		// the paths' partner weights: rows of V_t G' (row actors), then of U_t G (column actors)
		for (int t = 0; t < T; t++) Wp[t] = S.Vd.slice(t) * S.G.t();
		for (int i : perm(n)) visit(i, 0, 1);
		for (int t = 0; t < T; t++) Wp[t] = S.Ud.slice(t) * S.G;
		for (int j : perm(nc)) visit(j, 1, 2);
	} else
		for (int i : perm(n)) visit(i, 0, 2);
	// the intercept path of moving effects (dyn_b0) by one Newton-proposal step under its random walk,
	// with the latent array integrated out given the factor
	if (D.dyn_b0 && lev && !two) {
		mat Qb;
		vec hb;
		b0_walk_prior(D, P, S, Qb, hb);
		std::vector<std::vector<double>> pb(T), bl(T), bg(T), bh(T);
		std::vector<std::vector<signed char>> ps(T);
		for (int t = 0; t < T; t++) {
			const signed char* yc = D.yc.data() + (size_t) t * ncell;
			for (int j = 0; j < n; j++)
				for (int i = 0; i < n; i++) {
					const size_t c = (size_t) j * n + i;
					if (i == j || yc[c] < 0) continue;
					pb[t].push_back(EZa[(size_t) t * ncell + c] + offa[(size_t) t * ncell + c] - S.b0(t));
					ps[t].push_back(yc[c] == 1 ? 1 : -1);
				}
			bl[t].resize(pb[t].size());
			bg[t].resize(pb[t].size());
			bh[t].resize(pb[t].size());
		}
		auto b0_lg = [&](const vec& x, vec& gr, mat& H) {
			const vec qx = Qb * x;
			double ll = arma::dot(x, hb) - 0.5 * arma::dot(x, qx);
			gr = hb - qx;
			H = Qb;
			// the cells' terms of each period in chunks on the call's threads, then summed in cell order
			const int nch = threads > 1 ? threads : 1;
			core_for(T * nch, threads, [&](int h) {
				const int t = h / nch, q = h % nch;
				const size_t m = pb[t].size(), c0 = m * q / nch, c1 = m * (q + 1) / nch;
				for (size_t c = c0; c < c1; c++) {
					const double sg = ps[t][c], xx = sg * (pb[t][c] + x(t)) * isd;
					double lam;
					bl[t][c] = log_pnorm_lam(xx, lam);
					bg[t][c] = lam * sg * isd;
					bh[t][c] = lam * (xx + lam) * isd * isd;
				}
			});
			for (int t = 0; t < T; t++) {
				const size_t m = pb[t].size();
				double g1 = 0.0, h1 = 0.0;
				for (size_t c = 0; c < m; c++) {
					ll += bl[t][c];
					g1 += bg[t][c];
					h1 += bh[t][c];
				}
				gr(t) += g1;
				H(t, t) += h1;
			}
			return ll;
		};
		vec x = S.b0;
		if (newton_mh(g, b0_lg, x)) {
			for (int t = 0; t < T; t++) {
				const double d = x(t) - S.b0(t);
				double* EZ = EZa + (size_t) t * ncell;
				for (size_t c = 0; c < ncell; c++) EZ[c] += d;
			}
			S.b0 = x;
		}
	}
	if (lev_moved) refresh_eff(D, S);
	// Z given the factor and the updated predictor (missing cells uncut, diagonal from its law);
	// an exact draw, so the latent step of this sweep keeps it
	const double sdiag = std::sqrt(1.0 + rho);
	for (int t = 0; t < T; t++) {
		double* Z = S.Z.slice(t).memptr();
		const double* EZ = W.EZ.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * ncell;
		const double* off = W.sc_off.data() + (size_t) t * ncell;
		if (two) {
			for (size_t c = 0; c < ncell; c++) Z[c] = draw_z(g, yc[c], EZ[c], 1.0, 1.0);
			continue;
		}
		for (int j = 0; j < n; j++)
			for (int i = 0; i < n; i++) {
				const size_t c = (size_t) j * n + i;
				Z[c] = i == j ? EZ[c] + sdiag * g.norm() : draw_z(g, yc[c], EZ[c] + off[c], sdc, isd);
			}
	}
	W.z_fresh = true;
}

// moving terms (lame() with dynamic_ab and/or dynamic_uv)

// lower factor of a small positive semidefinite matrix (zero columns where a pivot vanishes)
inline void chol_psd(const mat& A, mat& L) {
	const int d = A.n_rows;
	L.zeros(d, d);
	double sc = 0.0;
	for (int j = 0; j < d; j++) sc = std::max(sc, std::fabs(A(j, j)));
	const double tol = 1e-13 * std::max(sc, 1e-300);
	for (int j = 0; j < d; j++) {
		double s = A(j, j);
		for (int k = 0; k < j; k++) s -= L(j, k) * L(j, k);
		if (s <= tol) continue;
		const double ljj = std::sqrt(s);
		L(j, j) = ljj;
		for (int i = j + 1; i < d; i++) {
			double t = A(i, j);
			for (int k = 0; k < j; k++) t -= L(i, k) * L(j, k);
			L(i, j) = t / ljj;
		}
	}
}

template <class RNG> inline vec rnormv(RNG& g, int d) {
	vec z(d);
	for (int i = 0; i < d; i++) z(i) = g.norm();
	return z;
}

// slice sampler (neal 2003) on [lo, hi]: stepping out with width w, then shrinkage
template <class RNG, class F> double slice1(RNG& g, F lf, double x0, double w, double lo, double hi) {
	const double l0 = lf(x0);
	if (!std::isfinite(l0)) return x0;
	const double thr = l0 + std::log(g.unif());
	double L = x0 - w * g.unif(), U = L + w;
	L = std::max(L, lo);
	U = std::min(U, hi);
	for (int k = 0; k < 50 && L > lo && lf(L) > thr; k++) L = std::max(L - w, lo);
	for (int k = 0; k < 50 && U < hi && lf(U) > thr; k++) U = std::min(U + w, hi);
	for (int it = 0; it < 500; it++) {
		const double x = L + (U - L) * g.unif();
		const double v = lf(x);
		if (std::isfinite(v) && v > thr) return x;
		if (x < x0) L = x; else U = x;
	}
	return x0;
}

// gamma(shape, rate) draw restricted to tau >= tlo
template <class RNG> double rgamma_low(RNG& g, double shape, double rate, double tlo) {
	if (!(tlo > 0.0)) return rgamma1(g, shape) / rate;
	const double lq = R::pgamma(tlo, shape, 1.0 / rate, 0, 1);
	const double u = g.unif();
	return R::qgamma(std::log(u) + lq, shape, 1.0 / rate, 0, 1);
}

// von mises draw (best and fisher 1979)
template <class RNG> double rvonmises(RNG& g, double mu, double kappa) {
	if (kappa < 1e-8) return 2.0 * M_PI * g.unif();
	const double tau = 1.0 + std::sqrt(1.0 + 4.0 * kappa * kappa);
	// for small kappa this equal form avoids the cancellation in tau - sqrt(2 tau)
	const double rr = (kappa < 1e-4) ? 2.0 * kappa / (tau + std::sqrt(2.0 * tau)) :
		(tau - std::sqrt(2.0 * tau)) / (2.0 * kappa);
	const double r = (1.0 + rr * rr) / (2.0 * rr);
	for (;;) {
		const double u1 = g.unif(), u2 = g.unif(), u3 = g.unif();
		const double z = std::cos(M_PI * u1);
		const double f = (1.0 + r * z) / (r + z);
		const double c = kappa * (r - f);
		if (c * (2.0 - c) - u2 > 0.0 || std::log(c / u2) + 1.0 - c >= 0.0) {
			const double th = (u3 > 0.5 ? 1.0 : -1.0) * std::acos(std::max(-1.0, std::min(1.0, f)));
			return mu + th;
		}
	}
}

inline double log_i0(double k) { return std::log(R::bessel_i(k, 0.0, 2.0)) + k; }

// moving additive effects: a_it = a_i + d^a_it, b_jt = b_j + d^b_jt, deviations AR(1) per actor;
// with an intercept the effects are centred, without one their means are a block of their own
// (draw_effect_means); a margin switched off is zero throughout

// inverse of the block on `act` of a positive semidefinite matrix, zeros elsewhere
inline mat inv_act(const mat& A, const std::vector<int>& act) {
	if (act.size() == A.n_rows) return inv_spd(A);
	mat out(A.n_rows, A.n_cols, arma::fill::zeros);
	if (act.empty()) return out;
	arma::uvec ix(act.size());
	for (size_t k = 0; k < act.size(); k++) ix(k) = (arma::uword) act[k];
	out.submat(ix, ix) = inv_spd(mat(A.submat(ix, ix)));
	return out;
}

// the active components of the state (level a, level b, deviation a, deviation b)
inline std::vector<int> ab_active(bool ra, bool ca) {
	std::vector<int> act;
	if (ra) act.push_back(0);
	if (ca) act.push_back(1);
	if (ra) act.push_back(2);
	if (ca) act.push_back(3);
	return act;
}

// without an intercept: the means over actors of the levels and deviations, seen only through the
// residual's grand mean; one FFBS draw of (level a, level b, deviation a, deviation b), writing
// the level means (ml) and the deviation means (md, 2 x T) and returning m
template <class RNG> vec draw_effect_means(const vec& y, const vec& ov, double ha, double hb, const mat& L0, double qa, double qb,
	double rab, const vec& fv, const vec& qv, const std::vector<int>& act, RNG& g, vec& ml, mat& md) {
	const int T = y.n_elem;
	// the transition into period t
	std::vector<mat> Fs(T), Qs(T);
	for (int t = 1; t < T; t++) {
		Fs[t] = arma::eye(4, 4);
		Fs[t](2, 2) = Fs[t](3, 3) = fv(t);
		Qs[t].zeros(4, 4);
		Qs[t](2, 2) = qa * qv(t);
		Qs[t](3, 3) = qb * qv(t);
	}
	vec H(4);
	H(0) = H(2) = ha;
	H(1) = H(3) = hb;
	mat P1(4, 4, arma::fill::zeros);
	P1.submat(0, 0, 1, 1) = L0;
	P1(2, 2) = qa / (1.0 - rab * rab);
	P1(3, 3) = qb / (1.0 - rab * rab);
	std::vector<vec> mf(T);
	std::vector<mat> Pf(T);
	vec mp(4, arma::fill::zeros);
	mat Pp = P1;
	for (int t = 0; t < T; t++) {
		if (t > 0) {
			mp = Fs[t] * mf[t - 1];
			Pp = Fs[t] * Pf[t - 1] * Fs[t].t() + Qs[t];
		}
		const vec PH = Pp * H;
		const double Sm = arma::dot(H, PH) + ov(t);
		mf[t] = mp + PH * ((y(t) - arma::dot(H, mp)) / Sm);
		Pf[t] = Pp - PH * PH.t() / Sm;
		Pf[t] = 0.5 * (Pf[t] + Pf[t].t());
	}
	mat Lc;
	chol_psd(Pf[T - 1], Lc);
	vec st = mf[T - 1] + Lc * rnormv(g, 4);
	md.set_size(2, T);
	md(0, T - 1) = st(2);
	md(1, T - 1) = st(3);
	for (int t = T - 2; t >= 0; t--) {
		const mat& Fm = Fs[t + 1];
		const mat Pn = Fm * Pf[t] * Fm.t() + Qs[t + 1];
		const mat J = Pf[t] * Fm.t() * inv_act(0.5 * (Pn + Pn.t()), act);
		const mat Cc = Pf[t] - J * Fm * Pf[t];
		chol_psd(0.5 * (Cc + Cc.t()), Lc);
		st = mf[t] + J * (st - Fm * mf[t]) + Lc * rnormv(g, 4);
		md(0, t) = st(2);
		md(1, t) = st(3);
	}
	ml = st.head(2);
	vec m(T);
	for (int t = 0; t < T; t++) m(t) = ha * (ml(0) + md(0, t)) + hb * (ml(1) + md(1, t));
	return m;
}

// the intercept path (random walk with gap-scaled increments) by FFBS from the per-period
// residual means y_t, observation variance ov
template <class RNG> void draw_b0_path(const cdata& D, const cprior& P, cstate& S, const vec& y, const vec& ov, RNG& g) {
	const int T = y.n_elem;
	const double q = S.sig_b * S.sig_b;
	vec mf(T), Pf(T);
	double mp = P.b0_mean, Pp = P.b0_var;
	for (int t = 0; t < T; t++) {
		const double K = Pp / (Pp + ov(t));
		mf(t) = mp + K * (y(t) - mp);
		Pf(t) = (1.0 - K) * Pp;
		mp = mf(t);
		if (t < T - 1) Pp = Pf(t) + q * D.gap[t];
	}
	S.b0(T - 1) = mf(T - 1) + std::sqrt(Pf(T - 1)) * g.norm();
	for (int t = T - 2; t >= 0; t--) {
		const double qt = q * D.gap[t];
		const double v = 1.0 / (1.0 / Pf(t) + 1.0 / qt);
		S.b0(t) = v * (mf(t) / Pf(t) + S.b0(t + 1) / qt) + std::sqrt(v) * g.norm();
	}
}

// the covariance recursion of a forward filter shared by every actor: transitions Fs, Qs into period t, first covariance
// P1, observation matrix Hm; gain(Pp, t, K) sets the gain K of period t from the predicted covariance Pp. Fills the
// filtered covariances Pf and the gains Kg
template <class Gain>
inline void ffbs_cov(const mat& P1, const std::vector<mat>& Fs, const std::vector<mat>& Qs, const mat& Hm, const Gain& gain,
                     std::vector<mat>& Pf, std::vector<mat>& Kg) {
	const int T = (int) Fs.size();
	mat Pp = P1;
	for (int t = 0; t < T; t++) {
		if (t > 0) Pp = Fs[t] * Pf[t - 1] * Fs[t].t() + Qs[t];
		gain(Pp, t, Kg[t]);
		Pf[t] = Pp - Kg[t] * Hm * Pp;
		Pf[t] = 0.5 * (Pf[t] + Pf[t].t());
	}
}

// the smoother gains Jb and the Cholesky factors Lc of the backward draws, from the filtered covariances Pf and the
// transitions Fs, Qs; inv(Pn) inverts the predicted covariance of the next period
template <class Inv>
inline void ffbs_gains(const std::vector<mat>& Pf, const std::vector<mat>& Fs, const std::vector<mat>& Qs, const Inv& inv,
                       std::vector<mat>& Jb, std::vector<mat>& Lc) {
	const int T = (int) Pf.size();
	for (int t = 0; t < T - 1; t++) {
		const mat Pn = Fs[t + 1] * Pf[t] * Fs[t + 1].t() + Qs[t + 1];
		Jb[t] = Pf[t] * Fs[t + 1].t() * inv(Pn);
		mat Cc = Pf[t] - Jb[t] * Fs[t + 1] * Pf[t];
		chol_psd(0.5 * (Cc + Cc.t()), Lc[t]);
	}
	chol_psd(Pf[T - 1], Lc[T - 1]);
}

// one backward draw of a k-dimensional state path from the filtered means mf: keep(t, st) takes the state of each
// period from the last to the first; returns the state of the first period
template <class RNG, class Keep>
inline vec ffbs_draw(RNG& g, int k, const std::vector<vec>& mf, const std::vector<mat>& Fs, const std::vector<mat>& Jb,
                     const std::vector<mat>& Lc, const Keep& keep) {
	const int T = (int) mf.size();
	vec st = mf[T - 1] + Lc[T - 1] * rnormv(g, k);
	keep(T - 1, st);
	for (int t = T - 2; t >= 0; t--) {
		st = mf[t] + Jb[t] * (st - Fs[t + 1] * mf[t]) + Lc[t] * rnormv(g, k);
		keep(t, st);
	}
	return st;
}

// the effects of one margin, independent over actors: one FFBS draw per actor of (level, deviation)
// observed by O(i, t) with variance ov; levels into lev, deviations into dev
template <class RNG> void ffbs_lev_dev(const mat& O, double ov, double v_lev, double rab, double q, const vec& fv, const vec& qv,
	RNG& g, vec& lev, mat& dev) {
	const int n = O.n_rows, T = O.n_cols;
	// the transition into period t
	std::vector<mat> Fs(T), Qs(T);
	for (int t = 1; t < T; t++) {
		Fs[t] = arma::eye(2, 2);
		Fs[t](1, 1) = fv(t);
		Qs[t].zeros(2, 2);
		Qs[t](1, 1) = q * qv(t);
	}
	mat Hm(1, 2, arma::fill::ones);
	mat P1(2, 2, arma::fill::zeros);
	P1(0, 0) = v_lev;
	P1(1, 1) = q / (1.0 - rab * rab);
	std::vector<mat> Pf(T), Kg(T), Jb(T), Lc(T);
	ffbs_cov(P1, Fs, Qs, Hm, [&](const mat& Pp, int, mat& K) {
		const double Sm = arma::as_scalar(Hm * Pp * Hm.t()) + ov;
		K = Pp * Hm.t() / Sm;
	}, Pf, Kg);
	ffbs_gains(Pf, Fs, Qs, [](const mat& Pn) { return inv_spd(Pn); }, Jb, Lc);
	lev.set_size(n);
	dev.set_size(n, T);
	std::vector<vec> mf(T);
	for (int i = 0; i < n; i++) {
		vec mp(2, arma::fill::zeros);
		for (int t = 0; t < T; t++) {
			if (t > 0) mp = Fs[t] * mf[t - 1];
			mf[t] = mp + Kg[t] * (O(i, t) - mp(0) - mp(1));
		}
		const vec st = ffbs_draw(g, 2, mf, Fs, Jb, Lc, [&](int t, const vec& x) { dev(i, t) = x(1); });
		lev(i) = st(0);
	}
}

// the effects of a margin as centred parts plus given means: levels x (n), deviations dx (n x T)
inline void set_means(vec& x, mat& dx, double ml, const arma::rowvec& md) {
	x = x - arma::mean(x) + ml;
	dx.each_row() -= arma::mean(dx, 0);
	dx.each_row() += md;
}

// row and column totals of Z - UV - x beta per period (static coefficients), from the totals of Z - UV
inline void ab_totals(const cdata& D, const cstate& S, const cwork& W, mat& R0, mat& C0) {
	const int T = D.T, nx = (int) D.xk.size();
	R0 = W.RS;
	C0 = W.CS;
	for (int t = 0; t < T; t++)
		for (int q = 0; q < nx; q++) {
			const int k = D.xk[q];
			R0.col(t) -= S.beta(k) * D.Xr3.slice(t).col(k);
			C0.col(t) -= S.beta(k) * D.Xc3.slice(t).col(k);
		}
}

// the part of the predictor shared by every cell of a period: the intercept path drawn from the residual's grand
// means y (observation variance ov), zero with a moving intercept (a coefficient path, out of the totals; the effects
// are centred), else the effects' means that means() draws
template <class RNG, class Means>
inline vec ab_shared_part(const cdata& D, const cprior& P, cstate& S, const vec& y, const vec& ov, RNG& g, const Means& means) {
	if (D.dyn_b0) {
		draw_b0_path(D, P, S, y, ov, g);
		return S.b0;
	}
	if (D.dyn_icpt) return vec(D.T, arma::fill::zeros);
	return means();
}

// the static coefficients other than the intercept (with moving coefficients, the static slices sk) from their
// conditional: fill(xs, ns, Gm, h) forms the data precision Gm and the linear term h, prior() gives the prior precision;
// totals() then refreshes the margins' totals
template <class RNG, class Fill, class Prior, class Totals>
inline void draw_static_x(const cdata& D, cstate& S, RNG& g, const Fill& fill, const Prior& prior, const Totals& totals) {
	const std::vector<int>& xs = D.nd > 0 ? D.sk : D.xk;
	const int ns = (int) xs.size();
	if (ns == 0) return;
	mat Gm(ns, ns);
	vec h(ns, arma::fill::zeros);
	fill(xs, ns, Gm, h);
	const mat& Pr = prior();
	mat Pb = 0.5 * (Gm + Pr + (Gm + Pr).t());
	vec bx;
	draw_mvn(g, Pb, h, bx);
	for (int q = 0; q < ns; q++) S.beta(xs[q]) = bx(q);
	totals();
}

// one-mode directed: the intercept path (or the effects' means), the static coefficients, then
// each actor's levels and deviations by FFBS; centring by the mean over actors is exact
template <class RNG> void step_dyn_ab(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int n = D.nr, T = D.T;
	const double nn = n;
	double td, to;
	ise2(S.s2, S.rho, td, to);
	const double c2 = td * td + to * to, cx = 2.0 * td * to;
	// dyn_rho: each period's pair whitening and correlation
	vec tdt(T), tot(T), rht(T);
	for (int t = 0; t < T; t++) {
		rht(t) = D.dyn_rho ? S.rhot(t) : S.rho;
		if (D.dyn_rho) ise2(S.s2t(t), rht(t), tdt(t), tot(t));
		else {
			tdt(t) = td;
			tot(t) = to;
		}
	}
	const bool ra = D.rvar, ca = D.cvar;
	const std::vector<int> act = ab_active(ra, ca);
	// the deviations' transitions over the gaps
	vec fv, qv;
	ab_trans(D, S.rho_ab, fv, qv);
	// row and column totals of Z - UV - x beta (static coefficients)
	auto totals = [&](mat& R0, mat& C0) { ab_totals(D, S, W, R0, C0); };
	mat R0, C0;
	totals(R0, C0);
	// the part of the predictor shared by every cell of a period (intercept path or effects' means),
	// observed by the residual's grand mean with variance s2 (1 + rho) / n^2
	vec y(T), ovm(T);
	for (int t = 0; t < T; t++) {
		y(t) = arma::accu(R0.col(t)) / (nn * nn);
		ovm(t) = s2_at(D, S, t) * (1.0 + rht(t)) / (nn * nn);
	}
	vec ml(2, arma::fill::zeros);
	mat md(2, T, arma::fill::zeros);
	const vec m = ab_shared_part(D, P, S, y, ovm, g, [&]() {
		mat L0 = S.Sab / nn;
		if (!ra) L0.row(0).zeros(), L0.col(0).zeros();
		if (!ca) L0.row(1).zeros(), L0.col(1).zeros();
		const double qm = S.sig_ab * S.sig_ab / nn;
		vec me = draw_effect_means(y, ovm, 1.0, 1.0, L0, ra ? qm : 0.0, ca ? qm : 0.0, S.rho_ab, fv, qv, act, g, ml, md);
		set_means(S.a, S.da, ml(0), md.row(0));
		set_means(S.b, S.db, ml(1), md.row(1));
		refresh_eff(D, S);
		return me;
	});
	// static coefficients other than the intercept (with moving coefficients, the static slices sk)
	draw_static_x(D, S, g, [&](const std::vector<int>& xs, int ns, mat& Gm, vec& h) {
		if (D.dyn_rho) {
			Gm.zeros();
			for (int t = 0; t < T; t++) {
				const double w2 = tdt(t) * tdt(t) + tot(t) * tot(t), wx = 2.0 * tdt(t) * tot(t);
				for (int q = 0; q < ns; q++)
					for (int r = 0; r < ns; r++) Gm(q, r) += w2 * D.XX3(xs[q], xs[r], t) + wx * D.XXt3(xs[q], xs[r], t);
			}
		} else
			for (int q = 0; q < ns; q++)
				for (int r = 0; r < ns; r++) Gm(q, r) = c2 * D.XX(xs[q], xs[r]) + cx * D.XXt(xs[q], xs[r]);
		for (int q = 0; q < ns; q++) {
			const int k = xs[q], qx = D.xq[k];
			double hq = 0.0, hqt = 0.0;
			for (int t = 0; t < T; t++) {
				const vec xr = D.Xr3.slice(t).col(k), xc = D.Xc3.slice(t).col(k);
				const double eff = arma::dot(S.Aeff.col(t), xr) + arma::dot(S.Beff.col(t), xc);
				const double efft = arma::dot(S.Aeff.col(t), xc) + arma::dot(S.Beff.col(t), xr);
				const double et = W.IPX(qx, t) - S.b0(t) * D.xtot3(k, t) - eff;
				const double ett = W.IPXT(qx, t) - S.b0(t) * D.xtot3(k, t) - efft;
				if (D.dyn_rho) {
					hq += (tdt(t) * tdt(t) + tot(t) * tot(t)) * et + 2.0 * tdt(t) * tot(t) * ett;
				} else {
					hq += et;
					hqt += ett;
				}
			}
			h(q) = D.dyn_rho ? hq : c2 * hq + cx * hqt;
		}
	}, [&]() -> const mat& { return P.iV0x; }, [&]() { totals(R0, C0); });
	// effects: per-period observation of (a_it, b_it) from the whitened totals, covariance Rn = Se / n
	// and o = Rn iS (K1, K2)' (one value for all periods without dyn_rho)
	std::vector<mat> Rn(T), Mo(T);
	for (int t = 0; t < T; t++) {
		if (t > 0 && !D.dyn_rho) {
			Rn[t] = Rn[0];
			Mo[t] = Mo[0];
			continue;
		}
		mat iS(2, 2);
		iS(0, 0) = iS(1, 1) = tdt(t);
		iS(0, 1) = iS(1, 0) = tot(t);
		mat Se(2, 2);
		Se(0, 0) = Se(1, 1) = s2_at(D, S, t);
		Se(0, 1) = Se(1, 0) = s2_at(D, S, t) * rht(t);
		Rn[t] = Se / nn;
		Mo[t] = Rn[t] * iS;
	}
	const double rab = S.rho_ab, q = S.sig_ab * S.sig_ab;
	// the transition into period t
	std::vector<mat> Fs(T), Qs(T);
	for (int t = 1; t < T; t++) {
		Fs[t] = arma::eye(4, 4);
		Fs[t](2, 2) = Fs[t](3, 3) = fv(t);
		Qs[t].zeros(4, 4);
		Qs[t](2, 2) = ra ? q * qv(t) : 0.0;
		Qs[t](3, 3) = ca ? q * qv(t) : 0.0;
	}
	mat Hm(2, 4, arma::fill::zeros);
	Hm(0, 0) = Hm(1, 1) = Hm(0, 2) = Hm(1, 3) = 1.0;
	mat P1(4, 4, arma::fill::zeros);
	P1.submat(0, 0, 1, 1) = S.Sab;
	P1(2, 2) = P1(3, 3) = q / (1.0 - rab * rab);
	// a margin switched off: its components have no variance (the effects of that margin are zero)
	if (!ra) P1.row(0).zeros(), P1.col(0).zeros(), P1(2, 2) = 0.0;
	if (!ca) P1.row(1).zeros(), P1.col(1).zeros(), P1(3, 3) = 0.0;
	// shared covariance recursion
	std::vector<mat> Pf(T), Kg(T), Jb(T), Lc(T);
	ffbs_cov(P1, Fs, Qs, Hm, [&](const mat& Pp, int t, mat& K) {
		const mat Sm = Hm * Pp * Hm.t() + Rn[t];
		K = Pp * Hm.t() * inv_spd(Sm);
	}, Pf, Kg);
	ffbs_gains(Pf, Fs, Qs, [&](const mat& Pn) { return inv_act(Pn, act); }, Jb, Lc);
	mat lev(n, 2), dev_a(n, T), dev_b(n, T);
	std::vector<vec> mf(T);
	for (int i = 0; i < n; i++) {
		vec mp(4, arma::fill::zeros);
		for (int t = 0; t < T; t++) {
			if (t > 0) mp = Fs[t] * mf[t - 1];
			const double R = R0(i, t) - nn * m(t), C = C0(i, t) - nn * m(t);
			vec K(2);
			K(0) = tdt(t) * R + tot(t) * C;
			K(1) = tdt(t) * C + tot(t) * R;
			const vec o = Mo[t] * K;
			mf[t] = mp + Kg[t] * (o - Hm * mp);
		}
		const vec st = ffbs_draw(g, 4, mf, Fs, Jb, Lc, [&](int t, const vec& x) {
			dev_a(i, t) = x(2);
			dev_b(i, t) = x(3);
		});
		lev(i, 0) = st(0);
		lev(i, 1) = st(1);
	}
	// centring: levels and every period's deviations sum to zero over actors; without an intercept
	// the means drawn above are added back
	S.a = lev.col(0);
	S.b = lev.col(1);
	S.da = dev_a;
	S.db = dev_b;
	set_means(S.a, S.da, ml(0), md.row(0));
	set_means(S.b, S.db, ml(1), md.row(1));
	if (!ra) S.a.zeros(), S.da.zeros();
	if (!ca) S.b.zeros(), S.db.zeros();
	refresh_eff(D, S);
}

// two-mode: the effects of one margin by FFBS, actor i observed by its totals Tot(i, t) / nother less the shared part
// m_t (variance s2 / nother), then put on the means (ml, md); zero when the margin is switched off (on = false)
template <class RNG> inline void two_margin_lev_dev(bool on, const mat& Tot, double nother, const vec& m, double s2,
                                                    double v_lev, double rab, double q, const vec& fv, const vec& qv, RNG& g,
                                                    vec& x, mat& dx, double ml, const arma::rowvec& md) {
	if (!on) {
		x.zeros();
		dx.zeros();
		return;
	}
	mat O = Tot / nother;
	O.each_row() -= m.t();
	vec lev;
	mat dev;
	ffbs_lev_dev(O, s2 / nother, v_lev, rab, q, fv, qv, g, lev, dev);
	x = lev;
	dx = dev;
	set_means(x, dx, ml, md);
}

// two-mode: given the shared part m_t, centred row and column effects are independent; row actor i
// observed by R_it / nc - m_t (variance s2 / nc), column actor j by C_jt / nr - m_t (s2 / nr)
template <class RNG> void step_dyn_ab_two(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int nr = D.nr, nc = D.nc, T = D.T;
	const double s2 = S.s2, N = (double) nr * nc;
	const bool ra = D.rvar, ca = D.cvar;
	// the deviations' transitions over the gaps
	vec fv, qv;
	ab_trans(D, S.rho_ab, fv, qv);
	auto totals = [&](mat& R0, mat& C0) { ab_totals(D, S, W, R0, C0); };
	mat R0, C0;
	totals(R0, C0);
	// intercept path or the effects' means, from the residual's grand mean (variance s2 / (nr nc))
	vec y(T);
	for (int t = 0; t < T; t++) y(t) = arma::accu(R0.col(t)) / N;
	vec ml(2, arma::fill::zeros);
	mat md(2, T, arma::fill::zeros);
	vec ovv(T);
	ovv.fill(s2 / N);
	const vec m = ab_shared_part(D, P, S, y, ovv, g, [&]() {
		mat L0(2, 2, arma::fill::zeros);
		L0(0, 0) = ra ? S.Sab(0, 0) / nr : 0.0;
		L0(1, 1) = ca ? S.Sab(1, 1) / nc : 0.0;
		const double q = S.sig_ab * S.sig_ab;
		vec me = draw_effect_means(y, ovv, 1.0, 1.0, L0, ra ? q / nr : 0.0, ca ? q / nc : 0.0, S.rho_ab, fv, qv, ab_active(ra, ca), g,
			ml, md);
		set_means(S.a, S.da, ml(0), md.row(0));
		set_means(S.b, S.db, ml(1), md.row(1));
		refresh_eff(D, S);
		return me;
	});
	// static coefficients other than the intercept (prior N(0, g_k s2) on two-mode panels)
	draw_static_x(D, S, g, [&](const std::vector<int>& xs, int ns, mat& Gm, vec& h) {
		for (int q = 0; q < ns; q++)
			for (int r = 0; r < ns; r++) Gm(q, r) = D.XX(xs[q], xs[r]) / s2;
		for (int q = 0; q < ns; q++) {
			const int k = xs[q], qx = D.xq[k];
			double hq = 0.0;
			for (int t = 0; t < T; t++)
				hq += W.IPX(qx, t) - S.b0(t) * D.xtot3(k, t) - arma::dot(S.Aeff.col(t), D.Xr3.slice(t).col(k)) -
					arma::dot(S.Beff.col(t), D.Xc3.slice(t).col(k));
			h(q) = hq / s2;
		}
	}, [&]() { return beta_prior_prec(P, P.iV0x, s2); }, [&]() { totals(R0, C0); });
	// rows, then columns
	const double rab = S.rho_ab, q = S.sig_ab * S.sig_ab;
	two_margin_lev_dev(ra, R0, (double) nc, m, s2, S.Sab(0, 0), rab, q, fv, qv, g, S.a, S.da, ml(0), md.row(0));
	two_margin_lev_dev(ca, C0, (double) nr, m, s2, S.Sab(1, 1), rab, q, fv, qv, g, S.b, S.db, ml(1), md.row(1));
	refresh_eff(D, S);
}

// dynamics parameters of the effects' deviations and of the intercept path; a transition over gap d
// has coefficient r^d and variance s_ab^2 (1 - r^(2 d)) / (1 - r^2); r >= 0 unless every gap is
// an integer; intercept increments over gap d have variance sig_b^2 d
template <class RNG> void step_dyn_ab_hyper(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const int T = D.T;
	const double cdrop = P.center ? 1.0 : 0.0;
	const int G = std::max((int) D.gval.size(), 1);
	double A1 = 0, A = 0, B = 0, C = 0, m = 0;
	vec Ag(G, arma::fill::zeros), Bg(G, arma::fill::zeros), Cg(G, arma::fill::zeros), ng(G, arma::fill::zeros);
	auto add = [&](const mat& dm) {
		const int n = dm.n_rows;
		for (int i = 0; i < n; i++) {
			A1 += dm(i, 0) * dm(i, 0);
			for (int t = 1; t < T; t++) {
				if (D.gap_unit) {
					A += dm(i, t) * dm(i, t);
					B += dm(i, t) * dm(i, t - 1);
					C += dm(i, t - 1) * dm(i, t - 1);
				} else {
					const int q = D.gidx[t - 1];
					Ag(q) += dm(i, t) * dm(i, t);
					Bg(q) += dm(i, t) * dm(i, t - 1);
					Cg(q) += dm(i, t - 1) * dm(i, t - 1);
				}
			}
		}
		m += n - cdrop;
	};
	if (D.rvar) add(S.da);
	if (!D.sym && D.cvar) add(S.db);
	// transitions per path with each gap value
	if (!D.gap_unit)
		for (int t = 1; t < T; t++) ng(D.gidx[t - 1]) += 1.0;
	const double cnt = m * T;
	// quadratic form of the paths at r; gap_ld: the sum of log q over a path's unequal gaps
	auto SS = [&](double r) {
		if (D.gap_unit) return (1.0 - r * r) * A1 + A - 2.0 * r * B + r * r * C;
		double s = (1.0 - r * r) * A1;
		for (int q = 0; q < G; q++) {
			if (ng(q) == 0.0) continue;
			const double f = ar_pow(r, D.gval[q]), qq = (1.0 - f * f) / (1.0 - r * r);
			s += (Ag(q) - 2.0 * f * Bg(q) + f * f * Cg(q)) / qq;
		}
		return s;
	};
	auto gap_ld = [&](double r) {
		double s = 0.0;
		for (int q = 0; q < G; q++) {
			if (ng(q) == 0.0) continue;
			const double f = ar_pow(r, D.gval[q]);
			s += ng(q) * std::log((1.0 - f * f) / (1.0 - r * r));
		}
		return s;
	};
	// r_ab with the innovation variance integrated out, then s_ab^2 given r_ab; under a cap on the
	// stationary variance (s_ab^2 <= cap (1 - r^2)) the marginal of r_ab carries the cut's probability
	const double ash = P.sab_shape + cnt / 2.0;
	const double cap = P.ab_cap * (P.cap_s2 ? S.s2 : 1.0);
	auto smax = [&](double r) { return cap * (1.0 - r * r); };
	auto lf = [&](double r) {
		const double z = (r - P.rab_mean) / P.rab_sd, b = P.sab_scale + SS(r) / 2.0;
		double v = -0.5 * z * z + 0.5 * m * std::log1p(-r * r) - ash * std::log(b);
		if (!D.gap_unit) v -= 0.5 * m * gap_ld(r);
		if (cap < inf_d) v += R::pgamma(1.0 / smax(r), ash, 1.0 / b, 0, 1);
		return v;
	};
	S.rho_ab = slice1(g, lf, S.rho_ab, 0.2, D.gap_int ? -0.99 : 0.0, 0.99);
	const double s2ab = 1.0 / rgamma_low(g, ash, P.sab_scale + SS(S.rho_ab) / 2.0, (cap < inf_d) ? 1.0 / smax(S.rho_ab) : 0.0);
	S.sig_ab = std::sqrt(s2ab);
	if (!D.dyn_b0) return;
	double inc = 0.0;
	for (int t = 1; t < T; t++) inc += (S.b0(t) - S.b0(t - 1)) * (S.b0(t) - S.b0(t - 1)) / D.gap[t - 1];
	S.sig_b = std::sqrt(rinvgamma(g, P.sb_shape + 0.5 * (T - 1), P.sb_scale + 0.5 * inc));
}

// covariate ridges: moving a node covariate's coefficient against the effects and the intercept
// leaves every predictor unchanged; the steps along all such directions are drawn jointly from
// their Gaussian conditional, which the sweep's conditional draws cross slowly

// the ridge directions of a fit (center: centred effects with an intercept in slice 0; nprior: the
// size of the static coefficients' prior)
void setup_ridges(cdata& D, bool center, size_t nprior) {
	D.nrd = 0;
	D.rk.clear(); D.rq.clear(); D.rp.clear(); D.rt.clear(); D.rside.clear(); D.rlev.clear(); D.rdev.clear();
	if (!D.dyn_ab && D.nd == 0) return;
	const int nr = D.nr, nc = D.nc, T = D.T;
	const std::vector<int>& xs = D.nd > 0 ? D.sk : D.xk;
	const bool cen = center && D.p > 0 && D.one[0];
	D.ric = -1;
	D.rb0_kind = !cen ? 0 : D.dyn_b0 ? 1 : D.dyn_icpt ? 2 : 3;
	if (D.rb0_kind == 3) {
		for (int q = 0; q < (int) xs.size(); q++) if (xs[q] == 0) D.ric = q;
		if (D.ric < 0) return;
	}
	auto same = [](double u, double v) { return std::abs(u - v) <= 1e-10 * (1.0 + std::abs(v)); };
	std::vector<vec> b0c;
	auto add = [&](int k, int q, int pm, int t, int side, const vec& lev, const mat& dev, const vec& v) {
		// a static coefficient steps under its prior; a static intercept only by a step equal each period
		if ((pm < 0 || D.rb0_kind == 3) && nprior != xs.size()) return;
		if (D.rb0_kind == 3)
			for (int s = 1; s < T; s++) if (!same(v(s), v(0))) return;
		D.rk.push_back(k);
		D.rq.push_back(q);
		D.rp.push_back(pm);
		D.rt.push_back(t);
		D.rside.push_back(side);
		D.rlev.push_back(lev);
		D.rdev.push_back(dev);
		b0c.push_back(v);
	};
	for (int k = 0; k < D.p; k++) {
		if (D.one[k] || k == D.pa) continue;
		const int pm = D.nd > 0 ? D.dpos[k] : -1;
		if (pm < 0 && !D.dyn_ab) continue;
		int q = -1;
		if (pm < 0) {
			for (int r = 0; r < (int) xs.size(); r++) if (xs[r] == k) q = r;
			if (q < 0) continue;
		}
		int side = 0;
		mat x;
		if (D.sym) {
			// x*_ij = c_i + c_j over the pairs i < j of every period: c from actor totals, checked pair by pair
			if (!D.rvar || nr < 3) continue;
			x.set_size(nr, T);
			bool ok = true;
			for (int t = 0; t < T && ok; t++) {
				const double* xk = D.xp(t, k);
				const double tot = D.xs3(k, t) / (nr - 1.0);
				for (int i = 0; i < nr; i++) x(i, t) = (D.Xs3(i, k, t) - tot) / (nr - 2.0);
				for (int j = 0; j < nr && ok; j++)
					for (int i = 0; i < j && ok; i++)
						if (!same(xk[(size_t) j * nr + i], x(i, t) + x(j, t))) ok = false;
			}
			if (!ok) continue;
		} else {
			// every cell of every period, the diagonal of a directed fit included (it is in the model)
			bool row = true, col = true;
			for (int t = 0; t < T && (row || col); t++) {
				const double* xk = D.xp(t, k);
				for (int j = 0; j < nc && (row || col); j++)
					for (int i = 0; i < nr; i++) {
						const double v = xk[(size_t) j * nr + i];
						if (row && !same(v, xk[i])) row = false;
						if (col && !same(v, xk[(size_t) j * nr])) col = false;
					}
			}
			if (row == col || (row && !D.rvar) || (col && !D.cvar)) continue;
			side = row ? 0 : 1;
			const int n = row ? nr : nc;
			x.set_size(n, T);
			for (int t = 0; t < T; t++) {
				const double* xk = D.xp(t, k);
				for (int i = 0; i < n; i++) x(i, t) = row ? xk[i] : xk[(size_t) i * nr];
			}
		}
		// the step of the effects' totals and of the intercept (symmetric: both ends of a pair carry c)
		vec v(T, arma::fill::zeros);
		if (cen) {
			const arma::rowvec mt = arma::mean(x, 0);
			x.each_row() -= mt;
			v = mt.t() * (D.sym ? 2.0 : 1.0);
		}
		const int n = x.n_rows;
		if (pm < 0) {
			// a static coefficient against moving effects
			const vec lev = arma::mean(x, 1);
			mat dev = x;
			dev.each_col() -= lev;
			add(k, q, -1, -1, side, lev, dev, v);
		} else if (D.dyn_ab) {
			// each period of a moving coefficient's path against moving effects
			for (int t = 0; t < T; t++) {
				mat st(n, T, arma::fill::zeros);
				st.col(t) = x.col(t);
				const vec lev = x.col(t) / (double) T;
				mat dev = st;
				dev.each_col() -= lev;
				vec vt(T, arma::fill::zeros);
				vt(t) = v(t);
				add(k, -1, pm, t, side, lev, dev, vt);
			}
		} else {
			// a moving coefficient's whole path against fixed effects, when centred x_it is constant over time
			bool flat = true;
			for (int t = 1; t < T && flat; t++)
				for (int i = 0; i < n && flat; i++) if (!same(x(i, t), x(i, 0))) flat = false;
			if (flat) add(k, -1, pm, -1, side, vec(x.col(0)), mat(), v);
		}
	}
	D.nrd = (int) D.rk.size();
	D.rb0.zeros(T, D.nrd);
	for (int m = 0; m < D.nrd; m++) D.rb0.col(m) = b0c[m];
}

// precision (T x T) of a deviation path at unit innovation variance, stationary start (ab_trans)
inline mat dev_path_prec(const vec& f, const vec& q, double rab) {
	const int T = f.n_elem;
	mat Q(T, T, arma::fill::zeros);
	Q(0, 0) = 1.0 - rab * rab;
	for (int t = 1; t < T; t++) {
		Q(t, t) += 1.0 / q(t);
		Q(t - 1, t - 1) += f(t) * f(t) / q(t);
		Q(t, t - 1) -= f(t) / q(t);
		Q(t - 1, t) -= f(t) / q(t);
	}
	return Q;
}

// one joint draw of the steps along every ridge direction from their Gaussian conditional
template <class RNG> void step_cov_ridge(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const int K = D.nrd, T = D.T;
	mat Q(K, K, arma::fill::zeros);
	vec C(K, arma::fill::zeros);
	// the static coefficients under their prior (iV0x with moving effects, else iVs; two-mode: / s2),
	// stepped by their own direction and, for a static intercept, by minus rb0
	const std::vector<int>& xs = D.nd > 0 ? D.sk : D.xk;
	bool any_static = false;
	for (int m = 0; m < K; m++) if (D.rp[m] < 0 || D.rb0_kind == 3) any_static = true;
	if (any_static) {
		const mat& P0 = D.dyn_ab ? P.iV0x : P.iVs;
		const mat Pr = P.beta_s2 ? mat(P0 / S.s2) : P0;
		mat SV(xs.size(), K, arma::fill::zeros);
		for (int m = 0; m < K; m++) {
			if (D.rp[m] < 0) SV(D.rq[m], m) += 1.0;
			if (D.rb0_kind == 3) SV(D.ric, m) -= D.rb0(0, m);
		}
		vec bx(xs.size());
		for (size_t q = 0; q < xs.size(); q++) bx(q) = S.beta(xs[q]);
		Q += SV.t() * Pr * SV;
		C -= SV.t() * (Pr * bx);
	}
	// the moving coefficients' paths (the intercept's too for rb0_kind 2), each under its kind's prior;
	// an ar1 path as its mean, which takes the mean of the step, plus the deviation
	const int ip = D.rb0_kind == 2 ? D.dpos[0] : -1;
	for (int pm = 0; pm < D.nd; pm++) {
		mat PM(T, K, arma::fill::zeros);
		bool hit = pm == ip;
		for (int m = 0; m < K; m++) {
			if (D.rp[m] != pm) continue;
			hit = true;
			if (D.rt[m] >= 0) PM(D.rt[m], m) = 1.0;
			else PM.col(m).ones();
		}
		if (!hit) continue;
		if (pm == ip) PM -= D.rb0;
		const int gg = D.dgrp[pm];
		const mat Qm = coef_path_prec(D, P, S, pm, S.rho_g(gg), S.sig_g(gg) * S.sig_g(gg));
		if (D.gkind[gg] == 0) {
			const arma::rowvec mv = arma::mean(PM, 0);
			mat PD = PM;
			PD.each_row() -= mv;
			const double iv0 = 1.0 / coef_v0(P, S, pm);
			Q += PD.t() * Qm * PD + iv0 * (mv.t() * mv);
			C -= PD.t() * (Qm * coef_dev(D, S, pm)) + iv0 * S.mu(pm) * mv.t();
		} else {
			vec h(T, arma::fill::zeros);
			if (D.gkind[gg] == 1) h(0) = P.m0r(pm) / P.b0r(pm);
			Q += PM.t() * Qm * PM;
			C -= PM.t() * (Qm * coef_dev(D, S, pm) - h);
		}
	}
	// the levels: (a_i, b_i) ~ N(0, Sab) over the active margins (two-mode and symmetric: separate
	// variances); with moving effects, the deviations' AR(1) path per actor
	std::vector<int> act;
	if (D.rvar) act.push_back(0);
	if (D.cvar && !D.sym) act.push_back(1);
	const mat Pab = inv_act(S.Sab, act);
	mat Qd;
	if (D.dyn_ab) {
		vec fv, qv;
		ab_trans(D, S.rho_ab, fv, qv);
		Qd = dev_path_prec(fv, qv, S.rho_ab) / (S.sig_ab * S.sig_ab);
	}
	const vec* lv[2] = {&S.a, &S.b};
	const mat* dv[2] = {&S.da, &S.db};
	for (int m = 0; m < K; m++) {
		const int sm = D.rside[m];
		for (int s = 0; s < 2; s++)
			if (Pab(sm, s) != 0.0 && (s == sm || !D.two)) C(m) += Pab(sm, s) * arma::dot(D.rlev[m], *lv[s]);
		mat DQ;
		if (D.dyn_ab) {
			DQ = D.rdev[m] * Qd;
			C(m) += arma::accu(DQ % *dv[sm]);
		}
		for (int l = 0; l < K; l++) {
			const int sl = D.rside[l];
			if (Pab(sm, sl) != 0.0 && (sm == sl || !D.two)) Q(m, l) += Pab(sm, sl) * arma::dot(D.rlev[m], D.rlev[l]);
			if (D.dyn_ab && sm == sl) Q(m, l) += arma::accu(DQ % D.rdev[l]);
		}
	}
	// the dyn_b0 intercept path, less rb0 times the steps: its random walk
	if (D.rb0_kind == 1) {
		mat Qb;
		vec h;
		b0_walk_prior(D, P, S, Qb, h);
		Q += D.rb0.t() * Qb * D.rb0;
		C += D.rb0.t() * (Qb * S.b0 - h);
	}
	// Q depends only on the variances, held by the step, so skipping a singular Q keeps the draw exact
	Q = 0.5 * (Q + Q.t());
	mat Lq;
	if (!arma::chol(Lq, Q, "lower")) return;
	vec d;
	draw_mvn(g, Q, C, d);
	for (int m = 0; m < K; m++) {
		const int pm = D.rp[m];
		if (pm < 0) S.beta(D.rk[m]) += d(m);
		else {
			const int k = D.rk[m];
			const int t0 = D.rt[m] >= 0 ? D.rt[m] : 0, t1 = D.rt[m] >= 0 ? D.rt[m] + 1 : T;
			for (int t = t0; t < t1; t++) {
				S.bd(pm, t) += d(m);
				// the moving part of the predictor carries the path
				double* O = S.OFF.slice(t).memptr();
				const double* xk = D.xp(t, k);
				for (size_t c = 0; c < D.ncell; c++) O[c] += d(m) * xk[c];
			}
			if (D.gkind[D.dgrp[pm]] == 0) S.mu(pm) += d(m) * (double) (t1 - t0) / (double) T;
		}
		if (D.rside[m] == 0) {
			S.a -= d(m) * D.rlev[m];
			if (D.dyn_ab) S.da -= d(m) * D.rdev[m];
		} else {
			S.b -= d(m) * D.rlev[m];
			if (D.dyn_ab) S.db -= d(m) * D.rdev[m];
		}
	}
	if (D.sym) {
		S.b = S.a;
		if (D.dyn_ab) S.db = S.da;
	}
	const vec sh = D.rb0 * d;
	if (D.rb0_kind == 1) S.b0 -= sh;
	else if (D.rb0_kind == 2) {
		S.bd.row(ip) -= sh.t();
		if (D.gkind[D.dgrp[ip]] == 0) S.mu(ip) -= arma::mean(sh);
		for (int t = 0; t < T; t++) S.OFF.slice(t) -= sh(t);
	} else if (D.rb0_kind == 3) S.beta(0) -= sh(0);
	refresh_eff(D, S);
}

// moving positions

// E3: Z - (everything but the product) per period
void pass_e3(const cdata& D, cstate& S, cwork& W, int threads) {
	const int nr = D.nr, nc = D.nc;
	core_for(nc, threads, [&](int j) {
		for (int t = 0; t < D.T; t++) {
			const size_t cj = (size_t) j * nr;
			resid_col<false>(D, S, j, t, nr, W.E3.slice(t).memptr() + cj);
		}
	});
}

// AR(1) transitions over the periods' gaps, persistence r per unit time, stationary variance w:
// f(t) = r^d and q(t) = w (1 - f(t)^2) into period t (t >= 1; f(0) = 0, q(0) = w)
inline void ar_trans(const cdata& D, double r, double w, vec& f, vec& q) {
	f.zeros(D.T);
	q.set_size(D.T);
	q(0) = w;
	for (int t = 1; t < D.T; t++) {
		f(t) = ar_pow(r, D.gap[t - 1]);
		q(t) = w * (1.0 - f(t) * f(t));
	}
}

// one coordinate path x_1..T (rows of X: R x T) by FFBS: x_1 ~ N(0, w I),
// x_t = f(t) x_{t-1} + N(0, q(t) I), observation precision Lam[t] and linear term h.col(t)
template <class RNG> void ffbs_path(RNG& g, const vec& f, const vec& q, double w, const std::vector<mat>& Lam, const mat& h, mat& out) {
	const int R = h.n_rows, T = h.n_cols;
	std::vector<mat> Pf(T);
	mat mf(R, T);
	const mat I = arma::eye(R, R);
	for (int t = 0; t < T; t++) {
		mat Pp = t == 0 ? mat(w * I) : mat(f(t) * f(t) * Pf[t - 1] + q(t) * I);
		vec mp = t == 0 ? vec(R, arma::fill::zeros) : vec(f(t) * mf.col(t - 1));
		const mat Ip = inv_spd(Pp);
		Pf[t] = inv_spd(Ip + Lam[t]);
		mf.col(t) = Pf[t] * (Ip * mp + h.col(t));
	}
	out.set_size(R, T);
	mat L;
	chol_psd(Pf[T - 1], L);
	out.col(T - 1) = mf.col(T - 1) + L * rnormv(g, R);
	for (int t = T - 2; t >= 0; t--) {
		const mat Cc = inv_spd(inv_spd(Pf[t]) + (f(t + 1) * f(t + 1) / q(t + 1)) * I);
		const vec mm = Cc * (inv_spd(Pf[t]) * mf.col(t) + (f(t + 1) / q(t + 1)) * out.col(t + 1));
		chol_psd(Cc, L);
		out.col(t) = mm + L * rnormv(g, R);
	}
}

inline bool in_box(const mat& X, double box) { return !(box < inf_d) || arma::abs(X).max() <= box; }

// kinds t and snap of moving positions

// transitions of actor i's path (side v: V) under its kind, from the AR(1) ones fa, qa: kind t
// divides the variances by the local scales; at a snap reset, coefficient 0 and variance kappa^2
// (kappa^2 defaults to w)
inline void kind_trans(const cdata& D, const cprior& P, const cstate& S, bool vside, int i, const vec& fa, const vec& qa,
	double w, vec& f, vec& q, double& w0) {
	f = fa;
	q = qa;
	w0 = w;
	if (D.uvkind == 1) {
		const mat& L = vside ? S.lam_v : S.lam_u;
		w0 = w / L(i, 0);
		for (int t = 1; t < D.T; t++) q(t) = qa(t) / L(i, t);
	} else if (D.uvkind == 2) {
		const mat& Dl = vside ? S.del_v : S.del_u;
		const double k2 = P.kap2 > 0.0 ? P.kap2 : w;
		for (int t = 1; t < D.T; t++)
			if (Dl(i, t) > 0.5) {
				f(t) = 0.0;
				q(t) = k2;
			}
	}
}

// snap: log odds of a reset over the gap d into period t, P(reset) = 1 - (1 - pi)^d;
// on a unit gap log(pi / (1 - pi)), `lpi`
inline double snap_lodds(const cdata& D, double pi, double lpi, int t) {
	const double d = D.gap[t - 1];
	if (d == 1.0) return lpi;
	const double l0 = d * std::log1p(-pi);
	return std::log(-std::expm1(l0)) - l0;
}

// snap: each (delta_t, x_t), t >= 2, of one actor's path, jointly given the neighbouring states and
// period t's data: the indicator from its odds with x_t integrated out (drift or reset), then x_t
// from the chosen branch; a position outside the box keeps the state
template <class RNG> void snap_visit(const cdata& D, const cprior& P, cstate& S, mat& Dl, int i, const vec& fa, const vec& qa,
	double w, const std::vector<mat>& Lam, const mat& h, mat& path, RNG& g) {
	const int R = path.n_rows, T = D.T;
	const double k2 = P.kap2 > 0.0 ? P.kap2 : w;
	const double lpi = std::log(S.pi_snap) - std::log1p(-S.pi_snap);
	const mat I = arma::eye(R, R);
	mat Ci[2], L;
	vec mu[2];
	for (int t = 1; t < T; t++) {
		const bool fwd = t < T - 1 && Dl(i, t + 1) < 0.5;
		const double cf = fwd ? fa(t + 1) * fa(t + 1) / qa(t + 1) : 0.0;
		const vec lf = fwd ? vec((fa(t + 1) / qa(t + 1)) * path.col(t + 1)) : vec(R, arma::fill::zeros);
		double lml[2];
		for (int b = 0; b < 2; b++) {
			const double vb = b ? k2 : qa(t);
			const vec mb = b ? vec(R, arma::fill::zeros) : vec(fa(t) * path.col(t - 1));
			const mat Pm = Lam[t] + (1.0 / vb + cf) * I;
			const vec l = mb / vb + lf + h.col(t);
			Ci[b] = inv_spd(Pm);
			mu[b] = Ci[b] * l;
			double ld, sg;
			arma::log_det(ld, sg, Pm);
			lml[b] = -0.5 * R * std::log(vb) - arma::dot(mb, mb) / (2.0 * vb) + 0.5 * arma::dot(l, mu[b]) - 0.5 * ld;
		}
		const double lo = snap_lodds(D, S.pi_snap, lpi, t) + lml[1] - lml[0];
		const double p1 = lo >= 0.0 ? 1.0 / (1.0 + std::exp(-lo)) : std::exp(lo) / (1.0 + std::exp(lo));
		const int d = g.unif() < p1 ? 1 : 0;
		chol_psd(Ci[d], L);
		const vec x = mu[d] + L * rnormv(g, R);
		if (!in_box(x, P.box)) {
			S.uv_rail_now = true;
			continue;
		}
		path.col(t) = x;
		Dl(i, t) = d;
	}
}

// kinds t and snap: one actor's path from its own transitions by FFBS, kept when inside the box;
// under snap then each (delta_t, x_t) (snap_visit); `cur` the current path; false when unchanged
template <class RNG> bool kind_path(const cdata& D, const cprior& P, cstate& S, bool vside, int i, const vec& fa, const vec& qa,
	double w, const std::vector<mat>& Lam, const mat& h, const mat& cur, mat& path, RNG& g) {
	vec f, q;
	double w0;
	kind_trans(D, P, S, vside, i, fa, qa, w, f, q, w0);
	ffbs_path(g, f, q, w0, Lam, h, path);
	const bool ok = in_box(path, P.box);
	if (!ok) S.uv_rail_now = true;
	if (D.uvkind != 2) return ok;
	if (!ok) path = cur;
	snap_visit(D, P, S, vside ? S.del_v : S.del_u, i, fa, qa, w, Lam, h, path, g);
	return true;
}

// kind t: each local scale from its Gamma((nu + R) / 2, (nu + q) / 2) conditional, q the squared
// standardised first position or innovation
template <class RNG> void draw_lam(const cdata& D, const cprior& P, cstate& S, const vec& fa, const vec& qa, RNG& g) {
	for (int side = 0; side < 2; side++) {
		const arma::cube& X = side == 0 ? S.Ud : S.Vd;
		mat& L = side == 0 ? S.lam_u : S.lam_v;
		const int n = X.n_rows;
		const double sh = 0.5 * (P.t_nu + X.n_cols);
		for (int t = 0; t < D.T; t++)
			for (int i = 0; i < n; i++) {
				const double qq = t == 0 ? arma::accu(arma::square(X.slice(0).row(i))) / qa(0)
					: arma::accu(arma::square(X.slice(t).row(i) - fa(t) * X.slice(t - 1).row(i))) / qa(t);
				L(i, t) = rgamma1(g, sh) / (0.5 * (P.t_nu + qq));
			}
	}
}

// weight of actor i's transition into period t: 1 (ar1), its local scale (t), 0 at a reset (snap)
inline double kind_w(const cdata& D, const cstate& S, bool vside, int i, int t) {
	if (D.uvkind == 1) return (vside ? S.lam_v : S.lam_u)(i, t);
	if (D.uvkind == 2) return (vside ? S.del_v : S.del_u)(i, t) > 0.5 ? 0.0 : 1.0;
	return 1.0;
}

// X_t' W X_{t-1} with W the transition weights into period t (kind_w)
inline mat kind_cross(const cdata& D, const cstate& S, bool vside, int t) {
	const arma::cube& X = vside ? S.Vd : S.Ud;
	vec wt(X.n_rows);
	for (int i = 0; i < (int) X.n_rows; i++) wt(i) = kind_w(D, S, vside, i, t);
	mat Xp = X.slice(t - 1);
	Xp.each_col() %= wt;
	return X.slice(t).t() * Xp;
}

// one-mode: each actor's whole path of u_i given the other rows and V, then each v_j's path given
// U; a path outside the box is rejected (the box cuts the joint density)
template <class RNG> void step_pos_dyn_one(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int n = D.nr, R = D.R1, T = D.T;
	const double rho = S.rho, s2t = S.s2 * (1.0 - rho * rho), sdg = S.s2 * (1.0 + rho);
	vec fa, qa;
	ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
	pass_e3(D, S, W, threads);
	for (int side = 0; side < 2; side++) {
		arma::cube& Xs = side == 0 ? S.Ud : S.Vd;     // drawn
		const arma::cube& Ys = side == 0 ? S.Vd : S.Ud; // fixed
		std::vector<mat> EY(T), EtY(T), YY(T), YX(T);
		for (int t = 0; t < T; t++) {
			const mat& E = W.E3.slice(t);
			const mat Y = Ys.slice(t), X = Xs.slice(t);
			// u side: E V and E' V; v side: E' U and E U
			EY[t] = side == 0 ? mat(E * Y) : mat(E.t() * Y);
			EtY[t] = side == 0 ? mat(E.t() * Y) : mat(E * Y);
			YY[t] = Y.t() * Y;
			YX[t] = Y.t() * X;
		}
		std::vector<mat> Lam(T);
		mat h(R, T), path, cur(R, T);
		for (int i = 0; i < n; i++) {
			for (int t = 0; t < T; t++) {
				const vec y = Ys.slice(t).row(i).t(), x = Xs.slice(t).row(i).t();
				cur.col(t) = x;
				const double Eii = W.E3(i, i, t);
				const vec lin = (EY[t].row(i).t() - y * Eii) - rho * ((EtY[t].row(i).t() - y * Eii) - (YX[t] * y - y * arma::dot(x, y)));
				h.col(t) = lin / s2t + y * (Eii / sdg);
				Lam[t] = (YY[t] - y * y.t()) / s2t + (y * y.t()) / sdg;
			}
			if (D.uvkind == 0) {
				ffbs_path(g, fa, qa, S.w_uv, Lam, h, path);
				if (!in_box(path, P.box)) { S.uv_rail_now = true; continue; }
			} else if (!kind_path(D, P, S, side == 1, i, fa, qa, S.w_uv, Lam, h, cur, path, g)) continue;
			for (int t = 0; t < T; t++) {
				const vec y = Ys.slice(t).row(i).t();
				YX[t] += y * (path.col(t) - cur.col(t)).t();
				Xs.slice(t).row(i) = path.col(t).t();
			}
		}
	}
	if (D.uvkind == 1) draw_lam(D, P, S, fa, qa, g);
}

// two-mode: the paths of the rows of one side given the other (vside false: U, n rows of rank R; true: V), one row at a
// time: an FFBS draw (ar1) or kind_path(); a path outside the box is not taken (ar1) and sets the rail flag
template <class RNG>
inline void two_side_paths(const cdata& D, const cprior& P, cstate& S, RNG& g, bool vside, int n, int R, const vec& fa,
                           const vec& qa, const std::vector<mat>& Lam, const std::vector<mat>& EW, double s2, mat& h,
                           mat& path) {
	const int T = D.T;
	arma::cube& Xd = vside ? S.Vd : S.Ud;
	h.set_size(R, T);
	mat cur(R, T);
	for (int i = 0; i < n; i++) {
		for (int t = 0; t < T; t++) h.col(t) = EW[t].row(i).t() / s2;
		if (D.uvkind == 0) {
			ffbs_path(g, fa, qa, S.w_uv, Lam, h, path);
			if (!in_box(path, P.box)) { S.uv_rail_now = true; continue; }
		} else {
			for (int t = 0; t < T; t++) cur.col(t) = Xd.slice(t).row(i).t();
			if (!kind_path(D, P, S, vside, i, fa, qa, S.w_uv, Lam, h, cur, path, g)) continue;
		}
		for (int t = 0; t < T; t++) Xd.slice(t).row(i) = path.col(t).t();
	}
}

// two-mode: rows of U_t given V_t G' (paths), rows of V_t given U_t G, then vec(G) (cut at G_cap)
template <class RNG> void step_pos_dyn_two(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int nr = D.nr, nc = D.nc, R1 = D.R1, R2 = D.R2, T = D.T;
	const double s2 = S.s2;
	vec fa, qa;
	ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
	pass_e3(D, S, W, threads);
	std::vector<mat> Lam(T), EW(T);
	mat h, path, gm(R1, T);
	for (int t = 0; t < T; t++) {
		const mat Wv = S.Vd.slice(t) * S.G.t();
		EW[t] = W.E3.slice(t) * Wv;
		Lam[t] = Wv.t() * Wv / s2;
		gm.col(t) = arma::sum(Wv, 0).t() / s2;
	}
	// the intercept drawn jointly with the row paths, for ar1 only (other kinds draw rows one by one)
	const int k0 = D.uvkind == 0 ? static_intercept(D) : -1;
	if (k0 >= 0) {
		// stacked path precision kron(Q, I) + blockdiag(Lam), Q the AR(1) prior
		const int d = R1 * T;
		mat Q(T, T, arma::fill::zeros);
		for (int t = 0; t < T; t++) {
			Q(t, t) = (t == 0 ? 1.0 / S.w_uv : 1.0 / qa(t)) + (t < T - 1 ? fa(t + 1) * fa(t + 1) / qa(t + 1) : 0.0);
			if (t > 0) Q(t, t - 1) = Q(t - 1, t) = -fa(t) / qa(t);
		}
		mat Om = arma::kron(Q, arma::eye(R1, R1)), Hc(d, nr);
		double sumE = 0.0;
		for (int t = 0; t < T; t++) {
			Om.submat(t * R1, t * R1, t * R1 + R1 - 1, t * R1 + R1 - 1) += Lam[t];
			Hc.rows(t * R1, t * R1 + R1 - 1) = EW[t].t() / s2;
			sumE += arma::accu(W.E3.slice(t));
		}
		const double b0 = S.beta(k0);
		mat X;
		if (joint_b0_rows(g, P, S, k0, Om, Hc, arma::vectorise(gm), sumE, (double) nr * nc * T, s2, P.box, X)) {
			for (int t = 0; t < T; t++) S.Ud.slice(t) = X.rows(t * R1, t * R1 + R1 - 1).t();
			W.E3 -= S.beta(k0) - b0;
		} else S.uv_rail_now = true;
	} else {
		two_side_paths(D, P, S, g, false, nr, R1, fa, qa, Lam, EW, s2, h, path);
	}
	std::vector<mat> EtU(T);
	for (int t = 0; t < T; t++) {
		EtU[t] = W.E3.slice(t).t() * S.Ud.slice(t);
		const mat Wu = S.Ud.slice(t) * S.G;
		EW[t] = EtU[t] * S.G;
		Lam[t] = Wu.t() * Wu / s2;
	}
	two_side_paths(D, P, S, g, true, nc, R2, fa, qa, Lam, EW, s2, h, path);
	mat Pg = arma::eye(R1 * R2, R1 * R2) / P.wG;
	vec hg(R1 * R2, arma::fill::zeros);
	for (int t = 0; t < T; t++) {
		const mat U = S.Ud.slice(t), V = S.Vd.slice(t);
		Pg += arma::kron(V.t() * V, U.t() * U) / s2;
		hg += arma::vectorise(EtU[t].t() * V) / s2;
	}
	vec gnew;
	draw_mvn(g, 0.5 * (Pg + Pg.t()), hg, gnew);
	if (!(P.G_cap < inf_d) || arma::abs(gnew).max() <= P.G_cap) S.G = arma::reshape(gnew, R1, R2);
	else S.g_rail += 1;
}

// sufficient statistics of all coordinate paths: sum x_1^2, sum_{t>1} x_t^2, x_t x_{t-1}, x_{t-1}^2
inline void uv_path_stats(const cstate& S, double& A1, double& A, double& B, double& C, double& M) {
	A1 = A = B = C = 0.0;
	const int T = S.Ud.n_slices;
	for (const arma::cube* X : {&S.Ud, &S.Vd}) {
		A1 += arma::accu(arma::square(X->slice(0)));
		for (int t = 1; t < T; t++) {
			A += arma::accu(arma::square(X->slice(t)));
			B += arma::accu(X->slice(t) % X->slice(t - 1));
			C += arma::accu(arma::square(X->slice(t - 1)));
		}
	}
	M = (double) (S.Ud.n_rows * S.Ud.n_cols + S.Vd.n_rows * S.Vd.n_cols);
}

// per gap value: sums of x_t^2, x_t x_{t-1}, x_{t-1}^2 over the transitions and their count;
// `sym` uses U alone
inline void path_stats_gap(const cdata& D, const cstate& S, bool sym, vec& Ag, vec& Bg, vec& Cg, vec& ng) {
	const int G = (int) D.gval.size();
	Ag.zeros(G);
	Bg.zeros(G);
	Cg.zeros(G);
	ng.zeros(G);
	for (int t = 1; t < D.T; t++) ng(D.gidx[t - 1]) += 1.0;
	std::vector<const arma::cube*> xs = {&S.Ud};
	if (!sym) xs.push_back(&S.Vd);
	for (const arma::cube* X : xs)
		for (int t = 1; t < D.T; t++) {
			const int q = D.gidx[t - 1];
			Ag(q) += arma::accu(arma::square(X->slice(t)));
			Bg(q) += arma::accu(X->slice(t) % X->slice(t - 1));
			Cg(q) += arma::accu(arma::square(X->slice(t - 1)));
		}
}

// mirror rho -> -rho: flip the paths at an odd distance from the first period (integer gaps only)
inline void mirror_paths(const cdata& D, cstate& S) {
	for (int t = 1; t < D.T; t++) {
		if (D.gap_unit ? (t % 2 == 0) : (D.tpar[t] == 0)) continue;
		S.Ud.slice(t) *= -1.0;
		S.Vd.slice(t) *= -1.0;
	}
}

// the gauge move of the sign of rho_uv (with gaps of integer length): rho_uv -> -rho_uv with the paths mirrored, a
// Metropolis step under the prior of rho_uv
template <class RNG> inline void gauge_flip_rho_uv(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	if (P.gauge_moves && D.gap_int) {
		const double r = S.rho_uv;
		const double zo = (r - P.ruv_mean) / P.ruv_sd, zn = (-r - P.ruv_mean) / P.ruv_sd;
		if (std::log(g.unif()) < -0.5 * zn * zn + 0.5 * zo * zo) {
			S.rho_uv = -r;
			mirror_paths(D, S);
		}
	}
}

// kinds t and snap: the paths' terms in (rho_uv, w), stationary sums (A1, n1) and per-gap
// transition sums (Ag, Bg, Cg, ng); `sym` uses U alone
inline void kind_stats(const cdata& D, const cprior& P, const cstate& S, bool sym, double& A1, double& n1, vec& Ag, vec& Bg,
	vec& Cg, vec& ng) {
	const int G = std::max((int) D.gval.size(), 1);
	A1 = n1 = 0.0;
	Ag.zeros(G);
	Bg.zeros(G);
	Cg.zeros(G);
	ng.zeros(G);
	for (int side = 0; side < (sym ? 1 : 2); side++) {
		const arma::cube& X = side == 0 ? S.Ud : S.Vd;
		const int n = X.n_rows, R = X.n_cols;
		for (int i = 0; i < n; i++) {
			const double s0 = arma::accu(arma::square(X.slice(0).row(i)));
			A1 += (D.uvkind == 1 ? kind_w(D, S, side == 1, i, 0) : 1.0) * s0;
			n1 += R;
			for (int t = 1; t < D.T; t++) {
				const double xx = arma::accu(arma::square(X.slice(t).row(i)));
				if (D.uvkind == 2 && kind_w(D, S, side == 1, i, t) == 0.0) {
					if (!(P.kap2 > 0.0)) {
						A1 += xx;
						n1 += R;
					}
					continue;
				}
				const double wt = D.uvkind == 1 ? kind_w(D, S, side == 1, i, t) : 1.0;
				const int q = D.gidx[t - 1];
				Ag(q) += wt * xx;
				Bg(q) += wt * arma::dot(X.slice(t).row(i), X.slice(t - 1).row(i));
				Cg(q) += wt * arma::accu(arma::square(X.slice(t - 1).row(i)));
				ng(q) += R;
			}
		}
	}
}

// snap: the reset probability given the resets; a beta draw on unit gaps, otherwise a slice step
// on logit(pi), a transition over gap d resetting with probability 1 - (1 - pi)^d
template <class RNG> void step_pi_snap(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	if (D.T < 2) return;
	if (D.gap_unit) {
		double k = 0.0, m = 0.0;
		for (int side = 0; side < (D.sym ? 1 : 2); side++) {
			const mat& Dl = side == 0 ? S.del_u : S.del_v;
			k += arma::accu(Dl.cols(1, D.T - 1));
			m += (double) Dl.n_rows * (D.T - 1);
		}
		const double x = rgamma1(g, P.pi_a + k), y = rgamma1(g, P.pi_b + m - k);
		S.pi_snap = x / (x + y);
		return;
	}
	const int G = (int) D.gval.size();
	vec kg(G, arma::fill::zeros), mg(G, arma::fill::zeros);
	for (int side = 0; side < (D.sym ? 1 : 2); side++) {
		const mat& Dl = side == 0 ? S.del_u : S.del_v;
		for (int t = 1; t < D.T; t++) {
			const int q = D.gidx[t - 1];
			kg(q) += arma::accu(Dl.col(t));
			mg(q) += (double) Dl.n_rows;
		}
	}
	// log density of u = logit(pi), with the jacobian pi (1 - pi)
	auto lf = [&](double u) {
		const double l1 = u >= 0.0 ? -std::log1p(std::exp(-u)) : u - std::log1p(std::exp(u)), l0 = l1 - u;   // log pi, log(1 - pi)
		double v = P.pi_a * l1 + P.pi_b * l0;
		for (int q = 0; q < G; q++) {
			if (mg(q) == 0.0) continue;
			const double ln = D.gval[q] * l0;   // log P(no reset over the gap)
			if (kg(q) > 0.0) v += kg(q) * std::log(-std::expm1(ln));
			v += (mg(q) - kg(q)) * ln;
		}
		return v;
	};
	const double u0 = std::log(S.pi_snap) - std::log1p(-S.pi_snap);
	const double u = slice1(g, lf, u0, 1.0, -inf_d, inf_d);
	S.pi_snap = u >= 0.0 ? 1.0 / (1.0 + std::exp(-u)) : std::exp(u) / (1.0 + std::exp(u));
}

// snap: flip the sign of every path from period t0 on, seen only by the transition into t0;
// metropolis with that period's reset indicators integrated out, then the indicators themselves
template <class RNG> void step_snap_flip(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const int T = D.T;
	const double w = D.sym ? 1.0 : S.w_uv;
	vec fa, qa;
	ar_trans(D, S.rho_uv, w, fa, qa);
	const double k2 = P.kap2 > 0.0 ? P.kap2 : w;
	const double lpi = std::log(S.pi_snap) - std::log1p(-S.pi_snap);
	const int nside = D.sym ? 1 : 2;
	auto lse = [](double a, double b) { return a > b ? a + std::log1p(std::exp(b - a)) : b + std::log1p(std::exp(a - b)); };
	for (int t = 1; t < T; t++) {
		const double lo = snap_lodds(D, S.pi_snap, lpi, t);
		const double lp1 = lame_ae::log_plogis(lo), lp0 = lame_ae::log_plogis(-lo);
		const double f = fa(t), q = qa(t);
		// per actor and side: the reset branch and the drift branch at the current and flipped sign
		double dl = 0.0;
		for (int side = 0; side < nside; side++) {
			const arma::cube& X = side == 0 ? S.Ud : S.Vd;
			const int R = X.n_cols;
			const double c1 = lp1 - 0.5 * R * std::log(k2), c0 = lp0 - 0.5 * R * std::log(q);
			for (int i = 0; i < (int) X.n_rows; i++) {
				const double xx = arma::accu(arma::square(X.slice(t).row(i))), yy = arma::accu(arma::square(X.slice(t - 1).row(i)));
				const double xy = arma::dot(X.slice(t).row(i), X.slice(t - 1).row(i));
				const double l1 = c1 - xx / (2.0 * k2);
				const double l0c = c0 - (xx - 2.0 * f * xy + f * f * yy) / (2.0 * q);
				const double l0f = c0 - (xx + 2.0 * f * xy + f * f * yy) / (2.0 * q);
				dl += lse(l0f, l1) - lse(l0c, l1);
			}
		}
		if (std::log(g.unif()) < dl)
			for (int s = t; s < T; s++) {
				S.Ud.slice(s) *= -1.0;
				S.Vd.slice(s) *= -1.0;
			}
		// the indicators of period t given the paths (the flipped ones when accepted)
		for (int side = 0; side < nside; side++) {
			const arma::cube& X = side == 0 ? S.Ud : S.Vd;
			mat& Dl = side == 0 ? S.del_u : S.del_v;
			const int R = X.n_cols;
			const double c1 = lp1 - 0.5 * R * std::log(k2), c0 = lp0 - 0.5 * R * std::log(q);
			for (int i = 0; i < (int) X.n_rows; i++) {
				const double xx = arma::accu(arma::square(X.slice(t).row(i)));
				const double dd = arma::accu(arma::square(X.slice(t).row(i) - f * X.slice(t - 1).row(i)));
				const double l = (c1 - xx / (2.0 * k2)) - (c0 - dd / (2.0 * q));
				const double p1 = l >= 0.0 ? 1.0 / (1.0 + std::exp(-l)) : std::exp(l) / (1.0 + std::exp(l));
				Dl(i, t) = g.unif() < p1 ? 1.0 : 0.0;
			}
		}
	}
	if (D.sym) S.del_v = S.del_u;
}

// rho_uv by slice sampling with w integrated out (inverse gamma of shape `ash` and rate rate(r), cut at wmax(r), the cut
// probability enters; ldet(r) the log of the paths' density factors), then w, then the gauge move of the sign of rho_uv;
// under the innovation prior the inverse gamma is on v = w (1 - r^2)
template <class RNG, class Rate, class Ldet>
inline void draw_rho_w_uv(const cdata& D, const cprior& P, cstate& S, RNG& g, double ash, double w_cap, const Rate& rate,
                          const Ldet& ldet) {
	auto wmax = [&](double r) { return std::min(w_cap, (P.sig_cap < inf_d) ? P.sig_cap * P.sig_cap / (1.0 - r * r) : inf_d); };
	// the cut on the variance the inverse gamma is on
	auto vmax = [&](double r) { return P.innov ? wmax(r) * (1.0 - r * r) : wmax(r); };
	auto lf = [&](double r) {
		const double z = (r - P.ruv_mean) / P.ruv_sd, b = rate(r), vm = vmax(r);
		double v = -0.5 * z * z + ldet(r) - ash * std::log(b);
		if (vm < inf_d) v += R::pgamma(1.0 / vm, ash, 1.0 / b, 0, 1);   // log P(tau >= 1 / vmax)
		return v;
	};
	S.rho_uv = slice1(g, lf, S.rho_uv, 0.2, D.gap_int ? -0.99 : 0.0, 0.99);
	{
		const double vm = vmax(S.rho_uv);
		if (vm < inf_d) {
			S.cap_draws += 1;
			if (R::pgamma(1.0 / vm, ash, 1.0 / rate(S.rho_uv), 0, 1) < std::log(0.5)) S.cap_hits += 1;
		}
		const double v = 1.0 / rgamma_low(g, ash, rate(S.rho_uv), (vm < inf_d) ? 1.0 / vm : 0.0);
		S.w_uv = P.innov ? v / (1.0 - S.rho_uv * S.rho_uv) : v;
	}
	gauge_flip_rho_uv(D, P, S, g);
}

// kinds t and snap: rho_uv with w integrated out, then w, then the mirror rho -> -rho
// and, under snap, the reset probability
template <class RNG> void step_uv_hyper_kind(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	double A1, n1;
	vec Ag, Bg, Cg, ng;
	kind_stats(D, P, S, false, A1, n1, Ag, Bg, Cg, ng);
	const int G = (int) Ag.n_elem;
	auto fq = [&](double r, int q) { return D.gval.empty() ? r : ar_pow(r, D.gval[q]); };
	// per gap value: the transitions' quadratic form in units of w, and counts times log(1 - f^2)
	auto gap_ss = [&](double r) {
		double s = 0.0;
		for (int q = 0; q < G; q++) {
			if (ng(q) == 0.0) continue;
			const double f = fq(r, q);
			s += (Ag(q) - 2.0 * f * Bg(q) + f * f * Cg(q)) / (1.0 - f * f);
		}
		return s;
	};
	auto gap_ld = [&](double r) {
		double l = 0.0;
		for (int q = 0; q < G; q++) {
			if (ng(q) == 0.0) continue;
			const double f = fq(r, q);
			l += ng(q) * std::log(1.0 - f * f);
		}
		return l;
	};
	const double ntot = n1 + arma::accu(ng);
	const double ash = P.w_shape + 0.5 * ntot;
	const double w_cap = P.w_cap * (P.cap_s2 ? S.s2 : 1.0);
	auto rate = [&](double r) {
		const double s = gap_ss(r);
		return P.innov ? P.w_scale + 0.5 * (1.0 - r * r) * (A1 + s) : P.w_scale + 0.5 * (A1 + s);
	};
	// innovation prior: the inverse gamma is on v = w (1 - r^2)
	auto ldet = [&](double r) {
		const double om = 1.0 - r * r;
		return P.innov ? 0.5 * ntot * std::log(om) - 0.5 * gap_ld(r) : -0.5 * gap_ld(r);
	};
	draw_rho_w_uv(D, P, S, g, ash, w_cap, rate, ldet);
	if (D.uvkind == 2) step_pi_snap(D, P, S, g);
}

template <class RNG> void step_uv_hyper(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	if (D.uvkind != 0) {
		step_uv_hyper_kind(D, P, S, g);
		return;
	}
	const int T = D.T;
	double A1, A, B, C, M;
	uv_path_stats(S, A1, A, B, C, M);
	vec Ag, Bg, Cg, ng;
	if (!D.gap_unit) path_stats_gap(D, S, false, Ag, Bg, Cg, ng);
	auto Q = [&](double r) { return A - 2.0 * r * B + r * r * C; };
	// per gap value: the transitions' quadratic form in units of w, and n log(1 - f^2)
	auto gap_ss = [&](double r) {
		double s = 0.0;
		for (int q = 0; q < (int) D.gval.size(); q++) {
			const double f = ar_pow(r, D.gval[q]);
			s += (Ag(q) - 2.0 * f * Bg(q) + f * f * Cg(q)) / (1.0 - f * f);
		}
		return s;
	};
	auto gap_ld = [&](double r) {
		double l = 0.0;
		for (int q = 0; q < (int) D.gval.size(); q++) {
			const double f = ar_pow(r, D.gval[q]);
			l += ng(q) * std::log(1.0 - f * f);
		}
		return l;
	};
	// rho_uv with w integrated out (inverse gamma cut at wmax(r), the cut probability enters), then w;
	// under the innovation prior the inverse gamma is on v = w (1 - r^2)
	const double ash = P.w_shape + 0.5 * M * T;
	const double w_cap = P.w_cap * (P.cap_s2 ? S.s2 : 1.0);
	auto rate = [&](double r) {
		if (!D.gap_unit) {
			const double s = gap_ss(r);
			return P.innov ? P.w_scale + 0.5 * (1.0 - r * r) * (A1 + s) : P.w_scale + 0.5 * (A1 + s);
		}
		return P.innov ? P.w_scale + 0.5 * ((1.0 - r * r) * A1 + Q(r)) : P.w_scale + 0.5 * (A1 + Q(r) / (1.0 - r * r));
	};
	// log of the paths' density factors in (1 - r^2) and (1 - f^2) (with unit gaps f = r)
	auto ldet = [&](double r) {
		const double om = 1.0 - r * r;
		if (!D.gap_unit) return P.innov ? 0.5 * M * (T * std::log(om) - gap_ld(r)) : -0.5 * M * gap_ld(r);
		return P.innov ? 0.5 * M * std::log(om) : -0.5 * M * (T - 1) * std::log(om);
	};
	draw_rho_w_uv(D, P, S, g, ash, w_cap, rate, ldet);
}

// non-centred draws of rho_uv, then w, for moving positions with the standardised innovations held,
// then the latent array given the new paths

// the rows of one side's paths at persistence r and variance w: body(i, f, q, w0) with the transitions of row i
template <class F>
inline void uv_ar_rows(const cdata& D, const cprior& P, const cstate& S, bool vside, double r, double w, int nrow, const F& body) {
	vec fa, qa, f, q;
	double w0;
	ar_trans(D, r, w, fa, qa);
	for (int i = 0; i < nrow; i++) {
		kind_trans(D, P, S, vside, i, fa, qa, w, f, q, w0);
		body(i, f, q, w0);
	}
}

// standardised innovations of one side's paths at persistence r and variance w; uv_colour inverts
inline void uv_whiten(const cdata& D, const cprior& P, const cstate& S, bool vside, double r, double w, const arma::cube& X,
	arma::cube& E) {
	E.set_size(arma::size(X));
	uv_ar_rows(D, P, S, vside, r, w, (int) X.n_rows, [&](int i, const vec& f, const vec& q, double w0) {
		for (int k = 0; k < (int) X.n_cols; k++) {
			E(i, k, 0) = X(i, k, 0) / std::sqrt(w0);
			for (int t = 1; t < D.T; t++) E(i, k, t) = (X(i, k, t) - f(t) * X(i, k, t - 1)) / std::sqrt(q(t));
		}
	});
}

inline void uv_colour(const cdata& D, const cprior& P, const cstate& S, bool vside, double r, double w, const arma::cube& E,
	arma::cube& X) {
	X.set_size(arma::size(E));
	uv_ar_rows(D, P, S, vside, r, w, (int) E.n_rows, [&](int i, const vec& f, const vec& q, double w0) {
		for (int k = 0; k < (int) E.n_cols; k++) {
			X(i, k, 0) = std::sqrt(w0) * E(i, k, 0);
			for (int t = 1; t < D.T; t++) X(i, k, t) = f(t) * X(i, k, t - 1) + std::sqrt(q(t)) * E(i, k, t);
		}
	});
}

// the product of each period, U_t V_t' (one-mode) or U_t G V_t' (two-mode)
inline void uv_prod_cube(const cdata& D, const cstate& S, const arma::cube& Uc, const arma::cube& Vc, arma::cube& P) {
	P.set_size(D.nr, D.nc, D.T);
	for (int t = 0; t < D.T; t++)
		P.slice(t) = D.two ? mat(Uc.slice(t) * S.G * Vc.slice(t).t()) : mat(Uc.slice(t) * Vc.slice(t).t());
}

// which fits take the non-centred and joint steps, and how often; binary directed fits integrate
// the latent array out, poisson carries it, the others hold it on the observed cells
inline bool moves_on(const cdata& D) { return !(D.fam == 3 && D.two) && D.uvkind != 2; }
inline bool nc_integ(const cdata& D) { return D.fam == 1 && !D.two; }
inline bool hmc_on(const cdata& D) { return moves_on(D) && nc_integ(D) && D.R1 > 0; }
inline int nc_every(const cdata& D) {
	if (!moves_on(D)) return 0;
	return nc_integ(D) ? (D.dyn_ab ? 5 : 2) : 3;
}

// joint step: every 5th sweep with moving effects (trajectory 4 to 8), else every 3rd (10 to 20)
inline int hmc_every(const cdata& D) { return D.dyn_ab ? 5 : 3; }
inline double hmc_time(const cdata& D) { return D.dyn_ab ? 4.0 : 10.0; }

// lean schedule of binary directed fits with moving positions: blocks chosen by the chain policy
// skip the persistence, size, path, joint, actor and split moves; both kernels keep the posterior
inline bool lean_on(const cdata& D) { return hmc_on(D) && D.dyn_uv && D.T >= 2; }

// one visit's parts: start products P0, per-cell base B, binary 1 / sd and gaussian scale iq
struct uvnc_vis {
	arma::cube P0, B;
	double isd = 1.0, iq = 0.0, rho = 0.0;
};

// the visit's parts at the current state; integrated fits draw the shared dyad factor given Z
template <class RNG> void nc_setup(const cdata& D, cstate& S, cwork& W, RNG& g, int threads, uvnc_vis& V) {
	const int nr = D.nr, nc = D.nc, T = D.T, fam = D.fam;
	const bool integ = nc_integ(D);
	pass_e3(D, S, W, threads);
	if (D.R1 > 0) uv_prod_cube(D, S, S.Ud, S.Vd, V.P0);
	else V.P0.zeros(nr, nc, T);
	V.rho = D.two ? 0.0 : S.rho;
	V.B.set_size(nr, nc, T);
	for (int t = 0; t < T; t++) {
		const double* Z = S.Z.slice(t).memptr();
		const double* E = W.E3.slice(t).memptr();
		const double* p0 = V.P0.slice(t).memptr();
		double* b = V.B.slice(t).memptr();
		const double lo = fam == 3 ? pois_off(D, t) : 0.0;
		for (size_t c = 0; c < D.ncell; c++) {
			const double e = E[c] - p0[c];   // the residual Z - mean
			b[c] = integ ? Z[c] - e : (fam == 3 ? Z[c] + lo : e);
		}
	}
	const double k = std::fabs(V.rho), sgr = V.rho >= 0.0 ? 1.0 : -1.0;
	if (integ) {
		V.isd = 1.0 / std::sqrt(1.0 - k);
		if (k > 0.0) {
			const double prec = 1.0 / k + 2.0 / (1.0 - k), sdf = 1.0 / std::sqrt(prec);
			for (int t = 0; t < T; t++)
				pair_factor<true>(g, nr, nc, W.E3.slice(t).memptr(), V.P0.slice(t).memptr(), sgr, 1.0 - k, prec, sdf,
				                  V.B.slice(t).memptr());
		}
	} else if (fam != 3) {
		V.iq = 1.0 / (2.0 * S.s2 * (1.0 - V.rho * V.rho));
	}
}

// log-likelihood change for a change Dc of every cell's predictor (probit, poisson or gaussian);
// Gc, when given, receives the derivative with respect to each cell's change
double nc_ll(const cdata& D, const uvnc_vis& V, const arma::cube& Dc, int threads, arma::cube* Gc = nullptr) {
	const int nr = D.nr, nc = D.nc, fam = D.fam;
	const bool integ = nc_integ(D);
	const double rho = V.rho;
	if (Gc) Gc->zeros(nr, nc, D.T);
	std::vector<double> part(nc, 0.0);
	core_for(nc, threads, [&](int j) {
		double s = 0.0;
		const size_t cj = (size_t) j * nr;
		for (int t = 0; t < D.T; t++) {
			const double* dc = Dc.slice(t).memptr();
			const double* b = V.B.slice(t).memptr();
			double* gc = Gc ? Gc->slice(t).memptr() : nullptr;
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			if (integ) {
				for (int i = 0; i < nr; i++) {
					const size_t c = cj + i;
					if (yc[c] < 0 || (!D.two && i == j)) continue;
					const double sg = yc[c] == 1 ? 1.0 : -1.0, x = sg * (b[c] + dc[c]) * V.isd;
					if (gc) {
						double lam;
						s += log_pnorm_lam(x, lam);
						gc[c] = sg * V.isd * lam;
					} else
						s += log_pnorm(x);
				}
			} else if (fam == 3) {
				if (!std::isfinite(pois_off(D, t))) continue;
				const double* yn = D.yn.data() + (size_t) t * D.ncell;
				for (int i = 0; i < nr; i++) {
					const size_t c = cj + i;
					if (yc[c] < 0 || (!D.two && i == j)) continue;
					const double z = b[c] + dc[c], ez = std::exp(z);
					s += yn[c] * z - ez;
				}
			} else if (D.two) {
				for (int i = 0; i < nr; i++) {
					const size_t c = cj + i;
					if (yc[c] < 0) continue;
					const double e = b[c], en = e - dc[c];
					s += e * e - en * en;
				}
			} else {
				for (int i = 0; i < j; i++) {
					const size_t ij = cj + i, ji = (size_t) i * nr + j;
					const bool o1 = yc[ij] >= 0, o2 = yc[ji] >= 0;
					if (!o1 && !o2) continue;
					const double e1 = b[ij], e2 = b[ji];
					const double n1 = o1 ? e1 - dc[ij] : e1, n2 = o2 ? e2 - dc[ji] : e2;
					s += e1 * e1 - 2.0 * rho * e1 * e2 + e2 * e2 - (n1 * n1 - 2.0 * rho * n1 * n2 + n2 * n2);
				}
			}
		}
		part[j] = s;
	});
	double s = 0.0;
	for (int j = 0; j < nc; j++) s += part[j];
	return (integ || fam == 3) ? s : s * V.iq;
}

// the latent array after a change Dc of the predictor (drawn, carried or held by family);
// E3 and the poisson cache follow Z
template <class RNG> void nc_finish(const cdata& D, cstate& S, cwork& W, const uvnc_vis& V, const arma::cube& Dc, RNG& g) {
	const int nr = D.nr, fam = D.fam;
	const bool integ = nc_integ(D);
	const double sdc = 1.0 / V.isd;
	for (int t = 0; t < D.T; t++) {
		double* Z = S.Z.slice(t).memptr();
		double* E = W.E3.slice(t).memptr();
		const double* dc = Dc.slice(t).memptr();
		const double* b = V.B.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		const double lo = fam == 3 ? pois_off(D, t) : 0.0;
		double* xz = fam == 3 ? W.F.exz.data() + (size_t) t * D.ncell : nullptr;
		for (size_t c = 0; c < D.ncell; c++) {
			const double d = dc[c];
			const bool diag = !D.two && (c % nr) == (c / nr);
			double zn;
			if (integ && !diag) zn = draw_z(g, yc[c], b[c] + d, sdc, V.isd);
			else if (fam != 3 && yc[c] >= 0 && !diag) zn = Z[c];
			else zn = Z[c] + d;
			E[c] += zn - Z[c];
			Z[c] = zn;
			if (fam == 3 && yc[c] >= 0 && std::isfinite(lo)) xz[c] = std::exp(zn + lo);
		}
	}
}

template <class RNG> void step_uv_nc(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int every = nc_every(D);
	if (D.T < 2 || every == 0 || W.sweep % every != 0) return;
	uvnc_vis V;
	nc_setup(D, S, W, g, threads, V);
	arma::cube Eu, Ev, Un, Vn, Pn;
	const double r0 = S.rho_uv, w0 = S.w_uv;
	uv_whiten(D, P, S, false, r0, w0, S.Ud, Eu);
	uv_whiten(D, P, S, true, r0, w0, S.Vd, Ev);
	// log-likelihood of the paths at (r, w), -inf outside the box
	auto llp = [&](double r, double w) {
		uv_colour(D, P, S, false, r, w, Eu, Un);
		uv_colour(D, P, S, true, r, w, Ev, Vn);
		if (P.box < inf_d && std::max(arma::abs(Un).max(), arma::abs(Vn).max()) > P.box) return -inf_d;
		uv_prod_cube(D, S, Un, Vn, Pn);
		Pn -= V.P0;
		return nc_ll(D, V, Pn, threads);
	};
	const double sig2 = P.sig_cap < inf_d ? P.sig_cap * P.sig_cap : inf_d;
	// rho_uv at fixed w: normal prior, the innovation prior's term, cut w (1 - r^2) <= sig_cap^2
	auto lr = [&](double r) {
		const double om = 1.0 - r * r;
		if (w0 * om > sig2) return -inf_d;
		const double z = (r - P.ruv_mean) / P.ruv_sd;
		double v = -0.5 * z * z;
		if (P.innov) v += -P.w_shape * std::log(om) - P.w_scale / (w0 * om);
		return v + llp(r, w0);
	};
	const double r1 = slice1(g, lr, r0, 0.05, D.gap_int ? -0.99 : 0.0, 0.99);
	// log w at fixed rho_uv: inverse gamma prior with its jacobian, cut at w_cap and sig_cap^2
	const double om1 = 1.0 - r1 * r1;
	const double w_cap = P.w_cap * (P.cap_s2 ? S.s2 : 1.0);
	const double uhi = std::min(w_cap < inf_d ? std::log(w_cap) : inf_d, sig2 < inf_d ? std::log(sig2 / om1) : inf_d);
	auto lw = [&](double u) {
		const double w = std::exp(u), v = P.innov ? w * om1 : w;
		return -P.w_shape * std::log(v) - P.w_scale / v + llp(r1, w);
	};
	const double u1 = slice1(g, lw, std::log(w0), 0.2, -inf_d, uhi);
	const double w1 = std::exp(u1);
	uv_colour(D, P, S, false, r1, w1, Eu, Un);
	uv_colour(D, P, S, true, r1, w1, Ev, Vn);
	S.Ud = Un;
	S.Vd = Vn;
	S.rho_uv = r1;
	S.w_uv = w1;
	uv_prod_cube(D, S, Un, Vn, Pn);
	Pn -= V.P0;
	nc_finish(D, S, W, V, Pn, g);
}

// size of each period's product, two-mode binary moving positions, latent array integrated out:
// metropolis-hastings on G -> c G over every period, then U_t, V_t -> s U_t, s V_t one period at a
// time; the latent array and E3 are left for step_uv_size_path
template <class RNG> void uv_size_draws(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int nr = D.nr, nc = D.nc, T = D.T;
	arma::cube P0;
	uv_prod_cube(D, S, S.Ud, S.Vd, P0);
	// observed cells per period, by column: a = s mean / sd, b = s product / sd, s the response sign
	const bool one = !D.two;
	const double sdz = one ? std::sqrt(1.0 - std::fabs(S.rho)) : std::sqrt(S.s2), isd = 1.0 / sdz;
	std::vector<std::vector<double>> av(T), bv(T);
	std::vector<std::vector<int>> cs(T, std::vector<int>(nc + 1, 0));
	for (int t = 0; t < T; t++) {
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		const double* Z = S.Z.slice(t).memptr();
		const double* E = W.E3.slice(t).memptr();
		const double* p0 = P0.slice(t).memptr();
		const double* off = one ? W.sc_off.data() + (size_t) t * D.ncell : nullptr;
		av[t].reserve(D.ncell);
		bv[t].reserve(D.ncell);
		for (int j = 0; j < nc; j++) {
			for (int i = 0; i < nr; i++) {
				const size_t c = (size_t) j * nr + i;
				if (yc[c] < 0 || (one && i == j)) continue;
				const double sg = yc[c] == 1 ? isd : -isd;
				av[t].push_back(sg * (Z[c] - E[c] + p0[c] + (one ? off[c] : 0.0)));
				bv[t].push_back(sg * p0[c]);
			}
			cs[t][j + 1] = (int) av[t].size();
		}
	}
	// log likelihood of period t (t < 0: all periods), products times 1 + k, and two derivatives in k
	std::vector<double> part(3 * nc);
	auto llk = [&](int t, double k, double& g1, double& g2) {
		double s = 0.0;
		g1 = g2 = 0.0;
		for (int tt = t < 0 ? 0 : t; tt < (t < 0 ? T : t + 1); tt++) {
			const double* a = av[tt].data();
			const double* b = bv[tt].data();
			const int* c0 = cs[tt].data();
			core_for(nc, threads, [&](int j) {
				double l = 0.0, d1 = 0.0, d2 = 0.0;
				for (int c = c0[j]; c < c0[j + 1]; c++) {
					const double x = a[c] + k * b[c];
					double lam;
					const double lp = log_pnorm_lam(x, lam);
					l += lp;
					d1 += lam * b[c];
					d2 -= lam * (x + lam) * b[c] * b[c];
				}
				part[3 * j] = l;
				part[3 * j + 1] = d1;
				part[3 * j + 2] = d2;
			});
			for (int j = 0; j < nc; j++) {
				s += part[3 * j];
				g1 += part[3 * j + 1];
				g2 += part[3 * j + 2];
			}
		}
		return s;
	};
	auto shift = [&](int t, double k, double m) {
		double* a = av[t].data();
		double* b = bv[t].data();
		for (size_t c = 0; c < av[t].size(); c++) { a[c] += k * b[c]; b[c] *= m; }
	};
	// one metropolis-hastings step on u with a gaussian proposal from the local quadratic expansion;
	// returns the accepted u (0 when rejected)
	auto nmh = [&](auto lf, double hi) {
		auto prop = [](double u, double d1, double d2, double& mu, double& sd) {
			const double v = d2 < -1e-8 ? -1.0 / d2 : 1e-2;
			sd = std::sqrt(v);
			mu = u + d1 * v;
		};
		double d1a, d2a, d1b, d2b, mua, sda, mub, sdb;
		const double l0 = lf(0.0, d1a, d2a);
		if (!std::isfinite(l0)) return 0.0;
		prop(0.0, d1a, d2a, mua, sda);
		const double u1 = mua + sda * g.norm();
		if (!(u1 < hi)) return 0.0;
		const double l1 = lf(u1, d1b, d2b);
		if (!std::isfinite(l1)) return 0.0;
		prop(u1, d1b, d2b, mub, sdb);
		const double lq_fwd = -0.5 * (u1 - mua) * (u1 - mua) / (sda * sda) - std::log(sda);
		const double lq_rev = -0.5 * mub * mub / (sdb * sdb) - std::log(sdb);
		return std::log(g.unif()) < l1 - l0 + lq_rev - lq_fwd ? u1 : 0.0;
	};
	// every period: G -> c G, u = log c (k = c - 1)
	const double gg = one ? 0.0 : arma::accu(arma::square(S.G)), dimG = (double) S.G.n_elem;
	const double gmax = one || S.G.n_elem == 0 ? 0.0 : arma::abs(S.G).max();
	if (!one && gg > 0.0) {
		const double hi = P.G_cap < inf_d && gmax > 0.0 ? std::log(P.G_cap / gmax) : inf_d;
		auto lf = [&](double u, double& d1, double& d2) {
			const double c = std::exp(u);
			double g1, g2;
			const double l = llk(-1, c - 1.0, g1, g2);
			d1 = -c * c * gg / P.wG + dimG + g1 * c;
			d2 = -2.0 * c * c * gg / P.wG + g2 * c * c + g1 * c;
			return -c * c * gg / (2.0 * P.wG) + dimG * u + l;
		};
		const double u = nmh(lf, hi);
		if (u != 0.0) {
			const double c = std::exp(u);
			S.G *= c;
			for (int t = 0; t < T; t++) shift(t, c - 1.0, c);
		}
	}
	// one period at a time: U_t, V_t -> s U_t, s V_t, u = log s (k = s^2 - 1)
	vec fa, qa, f, q;
	ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
	const double dimt = (double) (nr * S.Ud.n_cols + nc * S.Vd.n_cols);
	for (int t = 0; t < T; t++) {
		double A = 0.0, B = 0.0, xmax = 0.0;
		for (int side = 0; side < 2; side++) {
			const arma::cube& X = side == 0 ? S.Ud : S.Vd;
			for (int i = 0; i < (int) X.n_rows; i++) {
				double w0;
				kind_trans(D, P, S, side == 1, i, fa, qa, S.w_uv, f, q, w0);
				for (int k = 0; k < (int) X.n_cols; k++) {
					const double x = X(i, k, t);
					xmax = std::max(xmax, std::fabs(x));
					if (t == 0) A += x * x / w0;
					else { A += x * x / q(t); B += f(t) * x * X(i, k, t - 1) / q(t); }
					if (t < T - 1) { A += f(t + 1) * f(t + 1) * x * x / q(t + 1); B += f(t + 1) * x * X(i, k, t + 1) / q(t + 1); }
				}
			}
		}
		if (!(xmax > 0.0)) continue;
		const double hi = P.box < inf_d ? std::log(P.box / xmax) : inf_d;
		auto lf = [&](double u, double& d1, double& d2) {
			const double s = std::exp(u), s2 = s * s;
			double g1, g2;
			const double l = llk(t, s2 - 1.0, g1, g2);
			d1 = -(A * s2 - B * s) + dimt + 2.0 * s2 * g1;
			d2 = -(2.0 * A * s2 - B * s) + 4.0 * s2 * s2 * g2 + 4.0 * s2 * g1;
			return -0.5 * (A * s2 - 2.0 * B * s) + dimt * u + l;
		};
		const double u = nmh(lf, hi);
		if (u == 0.0) continue;
		const double s = std::exp(u);
		S.Ud.slice(t) *= s;
		S.Vd.slice(t) *= s;
		shift(t, s * s - 1.0, s * s);
	}
}

// directed binary positions: one elliptical slice step (murray, adams and mackay 2010) on each
// actor's whole path under its ar(1) prior, latent array integrated out given the dyad factor;
// then the latent array given the new predictor (two-mode fits, paths = false, take only this)
template <class RNG> void uv_path_draws(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, bool paths) {
	const int nr = D.nr, nc = D.nc, T = D.T;
	// one-mode: the cells given the dyad factor (W.sc_off), sd sqrt(1 - |rho|), the diagonal left out
	const bool one = !D.two;
	const double sdz = one ? std::sqrt(1.0 - std::fabs(S.rho)) : std::sqrt(S.s2), isd = 1.0 / sdz;
	arma::cube P0;
	uv_prod_cube(D, S, S.Ud, S.Vd, P0);
	// the mean of every cell (one-mode: plus the factor), kept current as the paths move
	arma::cube M = S.Z - W.E3 + P0;
	if (one)
		for (int t = 0; t < T; t++) {
			const double* off = W.sc_off.data() + (size_t) t * D.ncell;
			double* m = M.slice(t).memptr();
			for (size_t c = 0; c < D.ncell; c++) m[c] += off[c];
		}
	vec fa, qa, f, q;
	ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
	auto side = [&](bool vside) {
		arma::cube& X = vside ? S.Vd : S.Ud;
		const int n = X.n_rows, R = X.n_cols, no = vside ? nr : nc;
		// partner weights per period: rows of V_t (senders) or of U_t (receivers)
		std::vector<mat> Wt(T);
		for (int t = 0; t < T; t++) Wt[t] = mat(vside ? S.Ud.slice(t) : S.Vd.slice(t));
		mat x0(R, T), x(R, T), nu(R, T), xn(R, T);
		std::vector<double> sg(no * T), mm(no * T);
		std::vector<char> ob(no * T);
		for (int i = 0; i < n; i++) {
			double w0;
			kind_trans(D, P, S, vside, i, fa, qa, S.w_uv, f, q, w0);
			for (int t = 0; t < T; t++)
				for (int k = 0; k < R; k++) x0(k, t) = X(i, k, t);
			// the actor's cells: sign and current mean
			for (int t = 0; t < T; t++) {
				const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
				for (int o = 0; o < no; o++) {
					const size_t c = vside ? (size_t) i * nr + o : (size_t) o * nr + i;
					const int y = yc[c];
					ob[t * no + o] = y >= 0 && o != i;
					sg[t * no + o] = y == 1 ? isd : -isd;
					mm[t * no + o] = M(c % nr, c / nr, t);
				}
			}
			auto ll = [&](const mat& xx) {
				if (P.box < inf_d && arma::abs(xx).max() > P.box) return -inf_d;
				double s = 0.0;
				for (int t = 0; t < T; t++) {
					const vec dlt = xx.col(t) - x0.col(t);
					const mat& Wm = Wt[t];
					for (int o = 0; o < no; o++) {
						if (!ob[t * no + o]) continue;
						double e = mm[t * no + o];
						for (int k = 0; k < R; k++) e += dlt(k) * Wm(o, k);
						s += log_pnorm(sg[t * no + o] * e);
					}
				}
				return s;
			};
			// a draw from the path prior
			for (int k = 0; k < R; k++) {
				nu(k, 0) = std::sqrt(w0) * g.norm();
				for (int t = 1; t < T; t++) nu(k, t) = f(t) * nu(k, t - 1) + std::sqrt(q(t)) * g.norm();
			}
			const double l0 = ll(x0);
			if (!std::isfinite(l0)) continue;
			const double thr = l0 + std::log(g.unif());
			double th = 2.0 * M_PI * g.unif(), lo = th - 2.0 * M_PI, hi = th;
			bool ok = false;
			for (int it = 0; it < 200; it++) {
				xn = x0 * std::cos(th) + nu * std::sin(th);
				if (ll(xn) > thr) { ok = true; break; }
				if (th < 0.0) lo = th; else hi = th;
				th = lo + (hi - lo) * g.unif();
			}
			if (!ok) continue;
			// the new path and the means of the actor's cells
			for (int t = 0; t < T; t++) {
				const vec dlt = xn.col(t) - x0.col(t);
				for (int k = 0; k < R; k++) X(i, k, t) = xn(k, t);
				const vec dm = Wt[t] * dlt;
				for (int o = 0; o < no; o++) {
					if (vside) M(o, i, t) += dm(o);
					else M(i, o, t) += dm(o);
				}
			}
		}
	};
	if (paths) {
		side(false);
		side(true);
	}
	// the latent array given the new predictor (one-mode diagonal sd sqrt(1 + rho)); E3 follows Z
	const double sdiag = one ? std::sqrt(1.0 + S.rho) : 0.0;
	for (int t = 0; t < T; t++) {
		double* Z = S.Z.slice(t).memptr();
		double* E = W.E3.slice(t).memptr();
		const double* m = M.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		for (size_t c = 0; c < D.ncell; c++) {
			const double zn = one && (c % nr) == (c / nr) ? m[c] + sdiag * g.norm() : draw_z(g, yc[c], m[c], sdz, isd);
			E[c] += zn - Z[c];
			Z[c] = zn;
		}
	}
}

// size and path draws of binary moving positions with the latent array integrated out, then the
// latent array given the new predictor; one-mode fits first draw the shared dyad factor given Z
const int size_path_every = 10;
inline int size1_every(const cdata& D) { return D.dyn_ab ? 10 : 2; }
const int path1_every = 10;

template <class RNG> void step_uv_size_path(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const bool one = size1_on(D);
	if (!(size_on(D) || one) || W.sweep % (one ? size1_every(D) : size_path_every) != 0) return;
	// one-mode: the paths every path1_every-th sweep (a multiple of size1_every)
	const bool paths = one && W.sweep % path1_every == 0;
	pass_e3(D, S, W, threads);
	if (one) {
		const int n = D.nr;
		const double k = std::fabs(S.rho), sgr = S.rho >= 0.0 ? 1.0 : -1.0;
		W.sc_off.assign(D.ncell * D.T, 0.0);
		if (k > 0.0) {
			arma::cube P0;
			uv_prod_cube(D, S, S.Ud, S.Vd, P0);
			const double prec = 1.0 / k + 2.0 / (1.0 - k), sdf = 1.0 / std::sqrt(prec);
			for (int t = 0; t < D.T; t++)
				pair_factor<false>(g, n, n, W.E3.slice(t).memptr(), P0.slice(t).memptr(), sgr, 1.0 - k, prec, sdf,
				                   W.sc_off.data() + (size_t) t * D.ncell);
		}
	}
	uv_size_draws(D, P, S, W, g, threads);
	uv_path_draws(D, P, S, W, g, paths);
}

// joint hamiltonian monte carlo move of binary directed fits: position paths, effect levels and
// deviations and static coefficients together, whitened by their priors, latent array integrated
// out given the dyad factor; then the latent array given the state

// helmert contrasts: n x (n - 1), orthonormal columns orthogonal to the ones
inline mat helmert(int n) {
	mat H(n, std::max(n - 1, 0), arma::fill::zeros);
	for (int k = 1; k < n; k++) {
		const double s = 1.0 / std::sqrt((double) k * (k + 1));
		for (int i = 0; i < k; i++) H(i, k - 1) = s;
		H(k, k - 1) = -k * s;
	}
	return H;
}

// colour the rows of E by an ar(1) with transitions f, q and first variance w0;
// ar_colour_grad is its transpose
inline mat ar_colour(const mat& E, const vec& f, const vec& q, double w0) {
	mat X(arma::size(E));
	X.col(0) = std::sqrt(w0) * E.col(0);
	for (int t = 1; t < (int) E.n_cols; t++) X.col(t) = f(t) * X.col(t - 1) + std::sqrt(q(t)) * E.col(t);
	return X;
}
inline mat ar_colour_grad(const mat& GX, const vec& f, const vec& q, double w0) {
	const int T = GX.n_cols;
	mat GE(arma::size(GX));
	vec a = GX.col(T - 1);
	for (int t = T - 1; t >= 0; t--) {
		if (t < T - 1) a = GX.col(t) + f(t + 1) * a;
		GE.col(t) = (t == 0 ? std::sqrt(w0) : std::sqrt(q(t))) * a;
	}
	return GE;
}

// squared colouring coefficients summed over the periods each innovation reaches
inline vec ar_reach(const vec& f, const vec& q, double w0) {
	const int T = f.n_elem;
	vec out(T);
	for (int t = 0; t < T; t++) {
		double c = t == 0 ? std::sqrt(w0) : std::sqrt(q(t)), s = c * c;
		for (int u = t + 1; u < T; u++) {
			c *= f(u);
			s += c * c;
		}
		out(t) = s;
	}
	return out;
}

// gradient in the paths mapped to the standardised innovations (the transpose of uv_colour)
inline void uv_colour_grad(const cdata& D, const cprior& P, const cstate& S, bool vside, double r, double w, const arma::cube& GX,
	arma::cube& GE) {
	GE.set_size(arma::size(GX));
	const int T = D.T;
	uv_ar_rows(D, P, S, vside, r, w, (int) GX.n_rows, [&](int i, const vec& f, const vec& q, double w0) {
		for (int k = 0; k < (int) GX.n_cols; k++) {
			double a = GX(i, k, T - 1);
			for (int t = T - 1; t >= 0; t--) {
				if (t < T - 1) a = GX(i, k, t) + f(t + 1) * a;
				GE(i, k, t) = (t == 0 ? std::sqrt(w0) : std::sqrt(q(t))) * a;
			}
		}
	});
}

template <class RNG> void step_joint_hmc(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	if (D.T < 2 || !hmc_on(D) || W.sweep % (W.hmc_each ? 1 : hmc_every(D)) != 0) return;
	const int nr = D.nr, nc = D.nc, T = D.T, R1 = D.R1, R2 = D.R2;
	uvnc_vis V;
	nc_setup(D, S, W, g, threads, V);
	// information of one observed cell at the share of ties (for the mass), and the observed share
	double nobs = 0.0, npos = 0.0;
	for (int t = 0; t < T; t++) {
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		for (size_t c = 0; c < D.ncell; c++) {
			if (yc[c] < 0 || (c % nr) == (c / nr)) continue;
			nobs += 1.0;
			npos += yc[c] == 1 ? 1.0 : 0.0;
		}
	}
	if (nobs == 0.0) return;
	const double ofr = nobs / ((double) T * nr * (nr - 1));
	const double pp = std::min(std::max(npos / nobs, 1e-3), 1.0 - 1e-3), zp = R::qnorm(pp, 0.0, 1.0, 1, 0);
	const double ph = std::exp(-0.5 * zp * zp - 0.918938533204672742);
	const double kap = ph * ph / (pp * (1.0 - pp)) * V.isd * V.isd;
	// state blocks: static coefficients, effect levels, deviation paths and positions, each whitened
	const bool coef = D.nd == 0 && D.pa < 0 && !D.xk.empty() && D.has_off == false;
	const int nx = coef ? (int) D.xk.size() : 0;
	const bool dab = D.dyn_ab;
	// coefficient prior: iV0x around 0 with moving effects, else N(0, iV0^-1) given the intercept
	mat Lc;
	vec mx(nx, arma::fill::zeros);
	if (coef) {
		mat Pc;
		if (dab) Pc = beta_prior_prec(P, P.iV0x, S.s2);
		else {
			const mat P0 = beta_prior_prec(P, P.iV0, S.s2);
			const arma::uvec ix = arma::conv_to<arma::uvec>::from(D.xk);
			std::vector<int> one;
			for (int k = 0; k < D.p; k++) if (D.one[k]) one.push_back(k);
			Pc = P0.submat(ix, ix);
			if (!one.empty()) {
				const arma::uvec io = arma::conv_to<arma::uvec>::from(one);
				mx -= arma::solve(0.5 * (Pc + Pc.t()), mat(P0.submat(ix, io)) * vec(S.beta.elem(io)));
			}
		}
		if (!chol_small(0.5 * (Pc + Pc.t()), Lc)) return;
	}
	const bool cen = P.center;
	// the levels (a_i, b_i) of the active margins jointly
	const bool ra = D.rvar, ca = D.cvar;
	struct lgrp { int n, k; mat H, C; std::vector<int> m; };
	std::vector<lgrp> lg;
	{
		std::vector<int> m;
		if (ra) m.push_back(0);
		if (ca) m.push_back(1);
		if (!m.empty()) {
			const arma::uvec ix = arma::conv_to<arma::uvec>::from(m);
			mat Cc;
			if (!chol_small(mat(S.Sab.submat(ix, ix)), Cc)) return;
			lg.push_back({nr, cen ? nr - 1 : nr, cen ? helmert(nr) : mat(arma::eye(nr, nr)), Cc, m});
		}
	}
	// the deviation paths (moving effects only)
	const bool rd = ra && dab, cd = ca && dab;
	const mat Ha = rd ? (cen ? helmert(nr) : mat(arma::eye(nr, nr))) : mat();
	const mat Hb = cd ? (cen ? helmert(nc) : mat(arma::eye(nc, nc))) : mat();
	vec fab, qab;
	const double wab = dab ? S.sig_ab * S.sig_ab / (1.0 - S.rho_ab * S.rho_ab) : 1.0;
	if (dab) ar_trans(D, S.rho_ab, wab, fab, qab);
	// offsets of the blocks in the coordinate vector
	int nth = nx;
	std::vector<int> lo_l;
	for (const auto& q : lg) { lo_l.push_back(nth); nth += q.k * (int) q.m.size(); }
	const int lo_da = nth; if (rd) nth += Ha.n_cols * T;
	const int lo_db = nth; if (cd) nth += Hb.n_cols * T;
	// intercept path (dyn_b0): first state N(b0_mean, b0_var), increments N(0, sig_b^2 d) over gap d
	const bool ib = D.dyn_b0;
	const int lo_b0 = nth; if (ib) nth += T;
	vec sb0(T, arma::fill::zeros);
	if (ib) {
		sb0(0) = std::sqrt(P.b0_var);
		for (int t = 1; t < T; t++) sb0(t) = S.sig_b * std::sqrt(D.gap[t - 1]);
	}
	const vec b00 = S.b0;
	const int lo_u = nth; nth += nr * R1 * T;
	const int lo_v = nth; nth += nc * R2 * T;
	// the current state in these coordinates
	vec th0(nth);
	const vec beta0 = S.beta;
	if (coef) {
		vec bx(nx);
		for (int q = 0; q < nx; q++) bx(q) = S.beta(D.xk[q]);
		th0.head(nx) = Lc.t() * (bx - mx);
	}
	const mat A0 = S.Aeff, B0 = S.Beff;
	for (size_t gi = 0; gi < lg.size(); gi++) {
		const auto& q = lg[gi];
		mat Lv(q.n, q.m.size());
		for (size_t c = 0; c < q.m.size(); c++) Lv.col(c) = q.m[c] == 0 ? S.a : S.b;
		const mat Xi = arma::solve(arma::trimatl(q.C), (q.H.t() * Lv).t()).t();
		th0.subvec(lo_l[gi], lo_l[gi] + Xi.n_elem - 1) = arma::vectorise(Xi);
	}
	auto ar_whiten = [&](const mat& X) {
		mat E(arma::size(X));
		E.col(0) = X.col(0) / std::sqrt(wab);
		for (int t = 1; t < T; t++) E.col(t) = (X.col(t) - fab(t) * X.col(t - 1)) / std::sqrt(qab(t));
		return E;
	};
	if (rd) th0.subvec(lo_da, lo_da + Ha.n_cols * T - 1) = arma::vectorise(ar_whiten(Ha.t() * S.da));
	if (cd) th0.subvec(lo_db, lo_db + Hb.n_cols * T - 1) = arma::vectorise(ar_whiten(Hb.t() * S.db));
	if (ib) {
		th0(lo_b0) = (S.b0(0) - P.b0_mean) / sb0(0);
		for (int t = 1; t < T; t++) th0(lo_b0 + t) = (S.b0(t) - S.b0(t - 1)) / sb0(t);
	}
	arma::cube Eu, Ev;
	uv_whiten(D, P, S, false, S.rho_uv, S.w_uv, S.Ud, Eu);
	uv_whiten(D, P, S, true, S.rho_uv, S.w_uv, S.Vd, Ev);
	th0.subvec(lo_u, lo_u + Eu.n_elem - 1) = arma::vectorise(Eu);
	th0.subvec(lo_v, lo_v + Ev.n_elem - 1) = arma::vectorise(Ev);
	// state of a coordinate vector: coefficients, effects, intercept path and positions
	struct hstate { vec bx; vec a, b, b0; mat da, db, Ae, Be; arma::cube U, Vc, Pr; };
	auto decode = [&](const vec& th, hstate& h) {
		if (coef) h.bx = mx + arma::solve(arma::trimatu(Lc.t()), vec(th.head(nx)));
		h.a = S.a; h.b = S.b;
		for (size_t gi = 0; gi < lg.size(); gi++) {
			const auto& q = lg[gi];
			const mat Xi = arma::reshape(th.subvec(lo_l[gi], lo_l[gi] + q.k * q.m.size() - 1), q.k, q.m.size());
			const mat Lv = q.H * Xi * q.C.t();
			for (size_t c = 0; c < q.m.size(); c++) (q.m[c] == 0 ? h.a : h.b) = Lv.col(c);
		}
		h.b0 = b00;
		if (ib) {
			h.b0(0) = P.b0_mean + sb0(0) * th(lo_b0);
			for (int t = 1; t < T; t++) h.b0(t) = h.b0(t - 1) + sb0(t) * th(lo_b0 + t);
		}
		h.da = S.da; h.db = S.db;
		if (rd) h.da = Ha * ar_colour(arma::reshape(th.subvec(lo_da, lo_da + Ha.n_cols * T - 1), Ha.n_cols, T), fab, qab, wab);
		if (cd) h.db = Hb * ar_colour(arma::reshape(th.subvec(lo_db, lo_db + Hb.n_cols * T - 1), Hb.n_cols, T), fab, qab, wab);
		if (dab) {
			h.Ae = h.da; h.Ae.each_col() += h.a;
			h.Be = h.db; h.Be.each_col() += h.b;
		} else {
			h.Ae = arma::repmat(h.a, 1, T);
			h.Be = arma::repmat(h.b, 1, T);
		}
		arma::cube Eh(nr, R1, T), Fh(nc, R2, T);
		std::copy(th.begin() + lo_u, th.begin() + lo_u + Eh.n_elem, Eh.begin());
		std::copy(th.begin() + lo_v, th.begin() + lo_v + Fh.n_elem, Fh.begin());
		uv_colour(D, P, S, false, S.rho_uv, S.w_uv, Eh, h.U);
		uv_colour(D, P, S, true, S.rho_uv, S.w_uv, Fh, h.Vc);
		uv_prod_cube(D, S, h.U, h.Vc, h.Pr);
	};
	// the change of every cell's predictor
	arma::cube Dc(nr, nc, T);
	auto change = [&](const hstate& h) {
		Dc = h.Pr - V.P0;
		for (int t = 0; t < T; t++) {
			mat Ds = Dc.slice(t);
			const vec da = h.Ae.col(t) - A0.col(t), db = h.Be.col(t) - B0.col(t);
			Ds.each_col() += da;
			Ds.each_row() += db.t();
			if (ib) Ds += h.b0(t) - b00(t);
			for (int q = 0; q < nx; q++) {
				const int k = D.xk[q];
				const double dbk = h.bx(q) - beta0(k);
				if (dbk == 0.0) continue;
				const double* xk = D.xp(t, k);
				double* d = Ds.memptr();
				for (size_t c = 0; c < D.ncell; c++) d[c] += dbk * xk[c];
			}
			Dc.slice(t) = Ds;
		}
	};
	// potential (minus the log density) and its gradient
	arma::cube Gc;
	auto potential = [&](const vec& th, vec* grad, hstate& h) {
		decode(th, h);
		if (P.box < inf_d && std::max(arma::abs(h.U).max(), arma::abs(h.Vc).max()) > P.box) return inf_d;
		change(h);
		const double ll = nc_ll(D, V, Dc, threads, grad ? &Gc : nullptr);
		if (!std::isfinite(ll)) return inf_d;
		if (grad) {
			vec gl(nth, arma::fill::zeros);
			for (int q = 0; q < nx; q++) {
				double sq = 0.0;
				for (int t = 0; t < T; t++) {
					const double* xk = D.xp(t, D.xk[q]);
					const double* gc = Gc.slice(t).memptr();
					for (size_t c = 0; c < D.ncell; c++) sq += xk[c] * gc[c];
				}
				gl(q) = sq;
			}
			if (coef) gl.head(nx) = arma::solve(arma::trimatl(Lc), vec(gl.head(nx)));
			mat RS(nr, T), CS(nc, T);
			for (int t = 0; t < T; t++) {
				RS.col(t) = arma::sum(Gc.slice(t), 1);
				CS.col(t) = arma::sum(Gc.slice(t), 0).t();
			}
			for (size_t gi = 0; gi < lg.size(); gi++) {
				const auto& q = lg[gi];
				mat Gl(q.n, q.m.size());
				for (size_t c = 0; c < q.m.size(); c++) Gl.col(c) = q.m[c] == 0 ? vec(arma::sum(RS, 1)) : vec(arma::sum(CS, 1));
				const mat Gx = q.H.t() * Gl * q.C;
				gl.subvec(lo_l[gi], lo_l[gi] + Gx.n_elem - 1) = arma::vectorise(Gx);
			}
			if (rd) gl.subvec(lo_da, lo_da + Ha.n_cols * T - 1) = arma::vectorise(ar_colour_grad(Ha.t() * RS, fab, qab, wab));
			if (cd) gl.subvec(lo_db, lo_db + Hb.n_cols * T - 1) = arma::vectorise(ar_colour_grad(Hb.t() * CS, fab, qab, wab));
			if (ib) {
				double acc_t = 0.0;
				for (int t = T - 1; t >= 0; t--) {
					acc_t += arma::accu(Gc.slice(t));
					gl(lo_b0 + t) = sb0(t) * acc_t;
				}
			}
			arma::cube GU(nr, R1, T), GV(nc, R2, T), GEu, GEv;
			for (int t = 0; t < T; t++) {
				GU.slice(t) = Gc.slice(t) * h.Vc.slice(t);
				GV.slice(t) = Gc.slice(t).t() * h.U.slice(t);
			}
			uv_colour_grad(D, P, S, false, S.rho_uv, S.w_uv, GU, GEu);
			uv_colour_grad(D, P, S, true, S.rho_uv, S.w_uv, GV, GEv);
			gl.subvec(lo_u, lo_u + GEu.n_elem - 1) = arma::vectorise(GEu);
			gl.subvec(lo_v, lo_v + GEv.n_elem - 1) = arma::vectorise(GEv);
			*grad = th - gl;
		}
		return 0.5 * arma::dot(th, th) - ll;
	};
	// the mass: 1 + the expected information of each coordinate at the held hyperparameters
	vec M(nth, arma::fill::ones);
	if (coef) {
		mat Xs(nx, nx);
		for (int q = 0; q < nx; q++)
			for (int r = 0; r < nx; r++) Xs(q, r) = D.XX(D.xk[q], D.xk[r]);
		const mat Li = arma::inv(arma::trimatl(Lc));
		M.head(nx) += kap * ofr * arma::diagvec(Li * Xs * Li.t());
	}
	for (size_t gi = 0; gi < lg.size(); gi++) {
		const auto& q = lg[gi];
		for (size_t c = 0; c < q.m.size(); c++) {
			double v = 0.0;
			for (size_t m = 0; m < q.m.size(); m++) v += q.C(m, c) * q.C(m, c) * (q.m[m] == 0 ? nc : nr) * T;
			M.subvec(lo_l[gi] + c * q.k, lo_l[gi] + (c + 1) * q.k - 1) += kap * ofr * v;
		}
	}
	if (dab) {
		const vec rch = ar_reach(fab, qab, wab);
		if (rd) for (int t = 0; t < T; t++) M.subvec(lo_da + t * Ha.n_cols, lo_da + (t + 1) * Ha.n_cols - 1) += kap * ofr * nc * rch(t);
		if (cd) for (int t = 0; t < T; t++) M.subvec(lo_db + t * Hb.n_cols, lo_db + (t + 1) * Hb.n_cols - 1) += kap * ofr * nr * rch(t);
	}
	if (ib) {
		const double ncl = (double) nr * (nc - (D.two ? 0 : 1));
		for (int t = 0; t < T; t++) M(lo_b0 + t) += kap * ofr * ncl * sb0(t) * sb0(t) * (T - t);
	}
	{
		vec fa, qa, f, q;
		double w0;
		ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
		for (int side = 0; side < 2; side++) {
			const int n = side == 0 ? nr : nc, R = side == 0 ? R1 : R2, no = side == 0 ? nc : nr, lo = side == 0 ? lo_u : lo_v;
			for (int i = 0; i < n; i++) {
				kind_trans(D, P, S, side == 1, i, fa, qa, S.w_uv, f, q, w0);
				const vec rch = ar_reach(f, q, w0);
				for (int t = 0; t < T; t++)
					for (int k = 0; k < R; k++) M(lo + i + n * k + n * R * t) += kap * ofr * no * S.w_uv * rch(t);
			}
		}
	}
	// leapfrog
	const double eps = 2.0 * std::pow((double) nth, -0.25);
	const int L0 = (int) std::ceil(hmc_time(D) / eps), L = L0 + (int) std::floor(g.unif() * (L0 + 1));
	vec th = th0, gr(nth), pm(nth);
	for (int k = 0; k < nth; k++) pm(k) = std::sqrt(M(k)) * g.norm();
	hstate h;
	const double U0 = potential(th, &gr, h);
	const double K0 = 0.5 * arma::accu(arma::square(pm) / M);
	double U1 = U0;
	bool ok = std::isfinite(U0);
	for (int l = 0; l < L && ok; l++) {
		pm -= 0.5 * eps * gr;
		th += eps * (pm / M);
		U1 = potential(th, &gr, h);
		if (!std::isfinite(U1)) { ok = false; break; }
		pm -= 0.5 * eps * gr;
	}
	const double K1 = ok ? 0.5 * arma::accu(arma::square(pm) / M) : 0.0;
	const bool acc = ok && std::log(g.unif()) < (U0 + K0) - (U1 + K1);
	if (acc) {
		if (coef) for (int q = 0; q < nx; q++) S.beta(D.xk[q]) = h.bx(q);
		S.a = h.a; S.b = h.b; S.da = h.da; S.db = h.db;
		if (ib) S.b0 = h.b0;
		refresh_eff(D, S);
		S.Ud = h.U;
		S.Vd = h.Vc;
	} else
		Dc.zeros();
	nc_finish(D, S, W, V, Dc, g);
	// the residual of the position steps after a change of the effects or coefficients
	if (acc) pass_e3(D, S, W, threads);
}

// the log scale u of the split U e^u, V e^-u under the density exp(-(au e^2u - 2 bu e^u + av e^-2u - 2 bv e^-u) / 2), by a
// slice step from 0 within the range that keeps both sides in the box (largest magnitudes mu_, mv_); 0 when the range
// excludes 0 or the step gives no finite move
template <class RNG> inline double gauge_scale_draw(RNG& g, double au, double bu, double av, double bv, double mu_, double mv_,
                                                    double box) {
	const double hi = box < inf_d && mu_ > 0.0 ? std::log(box / mu_) : inf_d;
	const double lo = box < inf_d && mv_ > 0.0 ? std::log(mv_ / box) : -inf_d;
	if (lo > 0.0 || hi < 0.0) return 0.0;
	auto lg = [&](double u) {
		const double e = std::exp(u), ie = 1.0 / e;
		return -0.5 * (au * e * e - 2.0 * bu * e + av * ie * ie - 2.0 * bv * ie);
	};
	const double u = slice1(g, lg, 0.0, 0.25, lo, hi);
	return std::isfinite(u) ? u : 0.0;
}

// split of directed moving positions: U_t -> U_t A, V_t -> V_t A^-T keeps every U_t V_t', so only
// the paths' prior sees A; exact draws of the overall split, each period's split, column scales
// and shears, a draw past the box keeping the state
// the shear of the paths over periods t0..T-1: column l of U plus h times column k, column k of V less h times column
// l; false, and nothing moved, when a path would leave the box
inline bool shear_paths(cstate& S, int t0, int T, int k, int l, double h, double box) {
	if (box < inf_d) {
		double m = 0.0;
		for (int t = t0; t < T; t++)
			m = std::max(m, std::max(arma::abs(S.Ud.slice(t).col(l) + h * S.Ud.slice(t).col(k)).max(),
				arma::abs(S.Vd.slice(t).col(k) - h * S.Vd.slice(t).col(l)).max()));
		if (m > box) return false;
	}
	for (int t = t0; t < T; t++) {
		S.Ud.slice(t).col(l) += h * S.Ud.slice(t).col(k);
		S.Vd.slice(t).col(k) -= h * S.Vd.slice(t).col(l);
	}
	return true;
}

template <class RNG> void step_uv_split_dyn(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const int T = D.T, R = D.R1, n = D.nr;
	const double box = P.box;
	vec fa, qa, f, q;
	ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
	// each actor's transitions under its kind: coefficient F(i, t) (0 at t = 0), variance Q(i, t)
	mat Fu(n, T), Qu(n, T), Fv(n, T), Qv(n, T);
	for (int side = 0; side < 2; side++)
		for (int i = 0; i < n; i++) {
			double w0;
			kind_trans(D, P, S, side == 1, i, fa, qa, S.w_uv, f, q, w0);
			mat& F = side == 0 ? Fu : Fv;
			mat& Q = side == 0 ? Qu : Qv;
			F.row(i) = f.t();
			F(i, 0) = 0.0;
			Q.row(i) = q.t();
			Q(i, 0) = w0;
		}
	auto moment = [&](const arma::cube& X, const mat& F, const mat& Q) {
		mat M(R, R, arma::fill::zeros);
		vec d(R);
		for (int i = 0; i < n; i++)
			for (int t = 0; t < T; t++) {
				for (int k = 0; k < R; k++) d(k) = X(i, k, t) - (t == 0 ? 0.0 : F(i, t) * X(i, k, t - 1));
				M += d * d.t() / Q(i, t);
			}
		return M;
	};
	auto amax = [&](const arma::cube& X, int t0, int t1, int col) {
		double m = 0.0;
		for (int t = t0; t < t1; t++) m = std::max(m, col < 0 ? arma::abs(X.slice(t)).max() : arma::abs(X.slice(t).col(col)).max());
		return m;
	};
	// x = c^2 scaling the U side by c and the V side by 1 / c, from GIG(0, chi, psi) cut to the box
	auto draw_x = [&](double chi, double psi, double mu_, double mv_) {
		const double xhi = box < inf_d && mu_ > 0.0 ? (box / mu_) * (box / mu_) : inf_d;
		const double xlo = box < inf_d ? (mv_ / box) * (mv_ / box) : 0.0;
		if (!(xhi > xlo) || xlo > 1.0 || xhi < 1.0) return (double) NAN;
		return rgig_cut(g, 0.0, chi, psi, xlo, xhi);
	};
	S.split_ran = true;
	// the overall split
	{
		const double x = draw_x(arma::trace(moment(S.Vd, Fv, Qv)), arma::trace(moment(S.Ud, Fu, Qu)), amax(S.Ud, 0, T, -1),
			amax(S.Vd, 0, T, -1));
		if (std::isfinite(x) && x > 0.0 && x != 1.0) {
			const double c = std::sqrt(x);
			S.Ud *= c;
			S.Vd /= c;
			S.split_now = true;
		}
	}
	// one period at a time
	auto per = [&](const arma::cube& X, const mat& F, const mat& Q, int t, double& A, double& B) {
		A = 0.0;
		B = 0.0;
		for (int i = 0; i < n; i++) {
			double sq = 0.0;
			for (int k = 0; k < R; k++) sq += X(i, k, t) * X(i, k, t);
			A += sq / Q(i, t);
			if (t > 0 && F(i, t) != 0.0) {
				double cr = 0.0;
				for (int k = 0; k < R; k++) cr += X(i, k, t) * X(i, k, t - 1);
				B += F(i, t) * cr / Q(i, t);
			}
			if (t < T - 1 && F(i, t + 1) != 0.0) {
				double cr = 0.0;
				for (int k = 0; k < R; k++) cr += X(i, k, t + 1) * X(i, k, t);
				A += F(i, t + 1) * F(i, t + 1) * sq / Q(i, t + 1);
				B += F(i, t + 1) * cr / Q(i, t + 1);
			}
		}
	};
	for (int t = 0; t < T; t++) {
		double au, bu, av, bv;
		per(S.Ud, Fu, Qu, t, au, bu);
		per(S.Vd, Fv, Qv, t, av, bv);
		if (!(au > 0.0) || !(av > 0.0)) continue;
		const double mu_ = amax(S.Ud, t, t + 1, -1), mv_ = amax(S.Vd, t, t + 1, -1);
		const double u = gauge_scale_draw(g, au, bu, av, bv, mu_, mv_, box);
		if (u == 0.0) continue;
		const double c = std::exp(u);
		S.Ud.slice(t) *= c;
		S.Vd.slice(t) /= c;
		S.split_now = true;
	}
	// R >= 2: column scales and shears, every period
	if (R >= 2) {
	mat Mu = moment(S.Ud, Fu, Qu), Mv = moment(S.Vd, Fv, Qv);
	for (int k = 0; k < R; k++) {
		const double x = draw_x(Mv(k, k), Mu(k, k), amax(S.Ud, 0, T, k), amax(S.Vd, 0, T, k));
		if (!std::isfinite(x) || !(x > 0.0) || x == 1.0) continue;
		const double c = std::sqrt(x);
		for (int t = 0; t < T; t++) {
			S.Ud.slice(t).col(k) *= c;
			S.Vd.slice(t).col(k) /= c;
		}
		Mu.row(k) *= c;
		Mu.col(k) *= c;
		Mv.row(k) /= c;
		Mv.col(k) /= c;
		S.split_now = true;
	}
	for (int k = 0; k < R; k++)
		for (int l = 0; l < R; l++) {
			if (l == k) continue;
			const double prec = Mu(k, k) + Mv(l, l);
			if (!(prec > 0.0)) continue;
			const double h = -(Mu(k, l) - Mv(k, l)) / prec + g.norm() / std::sqrt(prec);
			if (!shear_paths(S, 0, T, k, l, h, box)) continue;
			// M_U -> A' M_U A, A = I + h e_k e_l'; M_V -> B' M_V B, B = I - h e_l e_k'
			Mu.col(l) += h * Mu.col(k);
			Mu.row(l) += h * Mu.row(k);
			Mv.col(k) -= h * Mv.col(l);
			Mv.row(k) -= h * Mv.row(l);
			S.split_now = true;
		}
	}
	// the same column scales and shears on each tail t0..T, where the transition into t0 adds the
	// cross term C; scales by a slice step, shears gaussian, the box a cut
	auto tail_mom = [&](const arma::cube& X, const mat& F, const mat& Q, int t0, mat& M, mat& C) {
		M.zeros(R, R);
		C.zeros(R, R);
		vec d(R), x(R), y(R);
		for (int i = 0; i < n; i++) {
			for (int k = 0; k < R; k++) {
				x(k) = X(i, k, t0);
				y(k) = X(i, k, t0 - 1);
			}
			M += x * x.t() / Q(i, t0);
			if (F(i, t0) != 0.0) C += F(i, t0) * x * y.t() / Q(i, t0);
			for (int t = t0 + 1; t < T; t++) {
				for (int k = 0; k < R; k++) d(k) = X(i, k, t) - F(i, t) * X(i, k, t - 1);
				M += d * d.t() / Q(i, t);
			}
		}
	};
	mat Mu, Mv, Cu, Cv;
	for (int t0 = 1; t0 < T; t0++) {
		for (int k = 0; k < R; k++) {
			tail_mom(S.Ud, Fu, Qu, t0, Mu, Cu);
			tail_mom(S.Vd, Fv, Qv, t0, Mv, Cv);
			const double au = Mu(k, k), bu = Cu(k, k), av = Mv(k, k), bv = Cv(k, k);
			if (!(au > 0.0) || !(av > 0.0)) continue;
			const double mu_ = amax(S.Ud, t0, T, k), mv_ = amax(S.Vd, t0, T, k);
			const double u = gauge_scale_draw(g, au, bu, av, bv, mu_, mv_, box);
			if (u == 0.0) continue;
			const double c = std::exp(u);
			for (int t = t0; t < T; t++) {
				S.Ud.slice(t).col(k) *= c;
				S.Vd.slice(t).col(k) /= c;
			}
			S.split_now = true;
		}
		for (int k = 0; k < R; k++)
			for (int l = 0; l < R; l++) {
				if (l == k) continue;
				tail_mom(S.Ud, Fu, Qu, t0, Mu, Cu);
				tail_mom(S.Vd, Fv, Qv, t0, Mv, Cv);
				const double prec = Mu(k, k) + Mv(l, l);
				if (!(prec > 0.0)) continue;
				const double h = -((Mu(k, l) - Cu(k, l)) - (Mv(l, k) - Cv(l, k))) / prec + g.norm() / std::sqrt(prec);
				if (!shear_paths(S, t0, T, k, l, h, box)) continue;
				S.split_now = true;
			}
	}
}

// tail gauge: from each period t on, rotate or reflect the paths (one-mode: the sign at rank one, O(2) on
// coordinate pairs above it; two-mode: reflections along the singular vectors of G), drawn from the conditional of the
// transition into t; counted in split_visits and split_moved
template <class RNG> void step_tail_gauge(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const int T = D.T, R1 = D.R1, R2 = D.R2;
	// the transition t - 1 -> t sees the tail's move through f(t) / q(t)
	vec fa, qa;
	ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
	bool drawn = false, moved = false;
	if (!D.two) {
		// rank one has no pair of coordinates to turn: the sign of the tail is drawn from its conditional,
		// as for symmetric paths (step_tail_gauge_sym)
		if (R1 == 1)
			for (int t = 1; t < T; t++) {
				const double b = D.uvkind == 0 ? arma::dot(S.Ud.slice(t).col(0), S.Ud.slice(t - 1).col(0)) + arma::dot(S.Vd.slice(t).col(0), S.Vd.slice(t - 1).col(0))
					: arma::as_scalar(kind_cross(D, S, false, t) + kind_cross(D, S, true, t));
				const double x = 2.0 * fa(t) / qa(t) * b;
				const double pf = x > 0 ? std::exp(-x) / (1.0 + std::exp(-x)) : 1.0 / (1.0 + std::exp(x));
				drawn = true;
				if (!(g.unif() < pf)) continue;
				for (int s = t; s < T; s++) {
					S.Ud.slice(s) *= -1.0;
					S.Vd.slice(s) *= -1.0;
				}
				moved = true;
			}
		for (int t = 1; t < T; t++)
			for (int k = 0; k < R1; k++)
				for (int l = k + 1; l < R1; l++) {
					const double kfac = fa(t) / qa(t);
					// kinds t and snap: each actor's transition weighted by its local scale, a reset with weight 0
					const mat B = D.uvkind == 0 ? mat(S.Ud.slice(t).t() * S.Ud.slice(t - 1) + S.Vd.slice(t).t() * S.Vd.slice(t - 1))
						: mat(kind_cross(D, S, false, t) + kind_cross(D, S, true, t));
					const double F11 = kfac * B(k, k), F22 = kfac * B(l, l), F12 = kfac * B(k, l), F21 = kfac * B(l, k);
					// rotation: c (F11 + F22) + s (F21 - F12); reflection: c (F11 - F22) + s (F12 + F21)
					const double k1 = std::hypot(F11 + F22, F21 - F12), k2 = std::hypot(F11 - F22, F12 + F21);
					const double p1 = 1.0 / (1.0 + std::exp(log_i0(k2) - log_i0(k1)));
					const bool rot = g.unif() < p1;
					const double ph = rot ? std::atan2(F21 - F12, F11 + F22) : std::atan2(F12 + F21, F11 - F22);
					const double th = rvonmises(g, ph, rot ? k1 : k2);
					const double c = std::cos(th), sn = std::sin(th);
					mat Q2(2, 2);
					if (rot) {
						Q2(0, 0) = c; Q2(0, 1) = -sn; Q2(1, 0) = sn; Q2(1, 1) = c;
					} else {
						Q2(0, 0) = c; Q2(0, 1) = sn; Q2(1, 0) = sn; Q2(1, 1) = -c;
					}
					arma::uvec cols = {(arma::uword) k, (arma::uword) l};
					drawn = true;
					bool ok = true;
					std::vector<mat> nu(T - t), nv(T - t);
					for (int s = t; s < T && ok; s++) {
						nu[s - t] = S.Ud.slice(s).cols(cols) * Q2;
						nv[s - t] = S.Vd.slice(s).cols(cols) * Q2;
						ok = in_box(nu[s - t], P.box) && in_box(nv[s - t], P.box);
					}
					if (!ok) continue;
					for (int s = t; s < T; s++) {
						S.Ud.slice(s).cols(cols) = nu[s - t];
						S.Vd.slice(s).cols(cols) = nv[s - t];
					}
					moved = true;
				}
	} else {
		mat Pm, Qm;
		vec dv;
		arma::svd(Pm, dv, Qm, S.G);
		const int K = std::min(R1, R2);
		for (int t = 1; t < T; t++)
			for (int k = 0; k < K; k++) {
				const vec pk = Pm.col(k), qk = Qm.col(k);
				const double kfac = fa(t) / qa(t);
				const mat BU = D.uvkind == 0 ? mat(S.Ud.slice(t).t() * S.Ud.slice(t - 1)) : kind_cross(D, S, false, t);
				const mat BV = D.uvkind == 0 ? mat(S.Vd.slice(t).t() * S.Vd.slice(t - 1)) : kind_cross(D, S, true, t);
				const double dlt = -2.0 * kfac * (arma::as_scalar(pk.t() * BU * pk) + arma::as_scalar(qk.t() * BV * qk));
				drawn = true;
				if (!(g.unif() < 1.0 / (1.0 + std::exp(-dlt)))) continue;
				const mat Hp = arma::eye(R1, R1) - 2.0 * pk * pk.t(), Hq = arma::eye(R2, R2) - 2.0 * qk * qk.t();
				bool ok = true;
				std::vector<mat> nu(T - t), nv(T - t);
				for (int s = t; s < T && ok; s++) {
					nu[s - t] = S.Ud.slice(s) * Hp;
					nv[s - t] = S.Vd.slice(s) * Hq;
					ok = in_box(nu[s - t], P.box) && in_box(nv[s - t], P.box);
				}
				if (!ok) continue;
				for (int s = t; s < T; s++) {
					S.Ud.slice(s) = nu[s - t];
					S.Vd.slice(s) = nv[s - t];
				}
				moved = true;
			}
	}
	if (drawn || S.split_ran) {
		S.split_visits += 1;
		if (moved || S.split_now) S.split_moved += 1;
	}
	S.split_now = S.split_ran = false;
}

// symmetric moving terms

// symmetric moving positions U_t L U_t' with unit-variance ar(1) paths: each actor's whole path
// given the other rows, then each weight L_r given the paths; a path outside the box is rejected
template <class RNG> void step_pos_dyn_sym(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int n = D.nr, R = D.R1, T = D.T;
	const double s2 = S.s2;
	vec fa, qa;
	ar_trans(D, S.rho_uv, 1.0, fa, qa);
	pass_e3(D, S, W, threads);
	std::vector<mat> UU(T), Lam(T);
	for (int t = 0; t < T; t++) UU[t] = S.Ud.slice(t).t() * S.Ud.slice(t);
	const mat Lm = arma::diagmat(S.L);
	mat h(R, T), path, cur(R, T);
	for (int i = 0; i < n; i++) {
		for (int t = 0; t < T; t++) {
			const mat& Ut = S.Ud.slice(t);
			const vec ui = Ut.row(i).t();
			const vec ei = Ut.t() * W.E3.slice(t).col(i) - W.E3(i, i, t) * ui;
			Lam[t] = Lm * (UU[t] - ui * ui.t()) * Lm / s2;
			h.col(t) = S.L % ei / s2;
		}
		if (D.uvkind == 0) {
			ffbs_path(g, fa, qa, 1.0, Lam, h, path);
			if (!in_box(path, P.box)) { S.uv_rail_now = true; continue; }
		} else {
			for (int t = 0; t < T; t++) cur.col(t) = S.Ud.slice(t).row(i).t();
			if (!kind_path(D, P, S, false, i, fa, qa, 1.0, Lam, h, cur, path, g)) continue;
		}
		for (int t = 0; t < T; t++) {
			const vec ui = S.Ud.slice(t).row(i).t(), un = path.col(t);
			UU[t] += un * un.t() - ui * ui.t();
			S.Ud.slice(t).row(i) = un.t();
		}
	}
	for (int r = 0; r < R; r++) {
		double lin = 0.0, quad = 0.0;
		for (int t = 0; t < T; t++) sym_weight_stats(W.E3.slice(t), S.Ud.slice(t), S.L, r, lin, quad);
		const double prec = 1.0 / P.l_var + quad / s2;
		S.L(r) = lin / s2 / prec + g.norm() / std::sqrt(prec);
	}
	for (int t = 0; t < T; t++) S.Vd.slice(t) = S.Ud.slice(t) * arma::diagmat(S.L);
	if (D.uvkind == 2) S.del_v = S.del_u;
}

// rho_uv of the unit-variance paths by a slice step, cut to +/-0.99 and 1 - rho^2 <= sig_cap^2,
// then the mirror rho -> -rho (U_t L U_t' unchanged); unequal gaps enter by gap value
template <class RNG> void step_uv_hyper_sym(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const double sig2 = P.sig_cap < inf_d ? P.sig_cap * P.sig_cap : inf_d;
	if (D.uvkind == 2) {
		// snap: the drifting transitions only, then the mirror and the reset probability
		double A1, n1;
		vec Ag, Bg, Cg, ng;
		kind_stats(D, P, S, true, A1, n1, Ag, Bg, Cg, ng);
		auto lf = [&](double r) {
			if (1.0 - r * r > sig2) return -inf_d;
			double v = -0.5 * std::pow((r - P.ruv_mean) / P.ruv_sd, 2);
			for (int q = 0; q < (int) Ag.n_elem; q++) {
				if (ng(q) == 0.0) continue;
				const double f = D.gval.empty() ? r : ar_pow(r, D.gval[q]), of = 1.0 - f * f;
				v -= 0.5 * ng(q) * std::log(of) + (Ag(q) - 2.0 * f * Bg(q) + f * f * Cg(q)) / (2.0 * of);
			}
			return v;
		};
		if (D.T > 1) S.rho_uv = slice1(g, lf, S.rho_uv, 0.2, D.gap_int ? -0.99 : 0.0, 0.99);
		S.w_uv = 1.0;
		gauge_flip_rho_uv(D, P, S, g);
		step_pi_snap(D, P, S, g);
		return;
	}
	const int T = D.T;
	double A = 0, B = 0, C = 0;
	for (int t = 1; t < T; t++) {
		A += arma::accu(arma::square(S.Ud.slice(t)));
		B += arma::accu(S.Ud.slice(t) % S.Ud.slice(t - 1));
		C += arma::accu(arma::square(S.Ud.slice(t - 1)));
	}
	const double m = (double) S.Ud.n_rows * S.Ud.n_cols * (T - 1);
	vec Ag, Bg, Cg, ng;
	if (!D.gap_unit) path_stats_gap(D, S, true, Ag, Bg, Cg, ng);
	const double mr = (double) S.Ud.n_rows * S.Ud.n_cols;
	auto lf = [&](double r) {
		const double om = 1.0 - r * r, z = (r - P.ruv_mean) / P.ruv_sd;
		if (om > sig2) return -inf_d;
		if (!D.gap_unit) {
			double v = -0.5 * z * z;
			for (int q = 0; q < (int) D.gval.size(); q++) {
				const double f = ar_pow(r, D.gval[q]), of = 1.0 - f * f;
				v -= 0.5 * mr * ng(q) * std::log(of) + (Ag(q) - 2.0 * f * Bg(q) + f * f * Cg(q)) / (2.0 * of);
			}
			return v;
		}
		return -0.5 * z * z - 0.5 * m * std::log(om) - (A - 2.0 * r * B + r * r * C) / (2.0 * om);
	};
	if (T > 1) S.rho_uv = slice1(g, lf, S.rho_uv, 0.2, D.gap_int ? -0.99 : 0.0, 0.99);
	S.w_uv = 1.0;
	gauge_flip_rho_uv(D, P, S, g);
}

// tail gauge of symmetric paths: the sign of each column on each tail, drawn from its conditional
template <class RNG> void step_tail_gauge_sym(const cdata& D, cstate& S, RNG& g) {
	const int T = D.T, R = D.R1;
	vec fa, qa;
	ar_trans(D, S.rho_uv, 1.0, fa, qa);
	bool moved = false;
	for (int t = 1; t < T; t++)
		for (int r = 0; r < R; r++) {
			// the transition t - 1 -> t: f / (1 - f^2) (rho / (1 - rho^2) on unit gaps)
			const double kfac = fa(t) / qa(t);
			const double b = D.uvkind == 0 ? arma::dot(S.Ud.slice(t).col(r), S.Ud.slice(t - 1).col(r))
				: arma::as_scalar(kind_cross(D, S, false, t).submat(r, r, r, r));
			const double x = 2.0 * kfac * b;
			const double pf = x > 0 ? std::exp(-x) / (1.0 + std::exp(-x)) : 1.0 / (1.0 + std::exp(x));
			if (!(g.unif() < pf)) continue;
			for (int s = t; s < T; s++) {
				S.Ud.slice(s).col(r) *= -1.0;
				S.Vd.slice(s).col(r) *= -1.0;
			}
			moved = true;
		}
	S.split_visits += 1;
	if (moved || S.split_now) S.split_moved += 1;
	S.split_now = false;
}

// scale of each coordinate of symmetric paths against its weight: U_r -> c U_r, L_r -> L_r / c^2,
// log c by a slice step, the box a cut
template <class RNG> void step_uv_split_dyn_sym(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const int n = D.nr, R = D.R1, T = D.T;
	vec fa, qa, f, q;
	ar_trans(D, S.rho_uv, 1.0, fa, qa);
	vec a(R, arma::fill::zeros);
	for (int i = 0; i < n; i++) {
		double w0;
		kind_trans(D, P, S, false, i, fa, qa, 1.0, f, q, w0);
		for (int t = 0; t < T; t++)
			for (int r = 0; r < R; r++) {
				const double d = S.Ud(i, r, t) - (t == 0 ? 0.0 : f(t) * S.Ud(i, r, t - 1));
				a(r) += d * d / (t == 0 ? w0 : q(t));
			}
	}
	const double lam = (double) n * T - 2.0;
	for (int r = 0; r < R; r++) {
		if (!(a(r) > 0.0)) continue;
		double xm = 0.0;
		for (int t = 0; t < T; t++) xm = std::max(xm, arma::abs(S.Ud.slice(t).col(r)).max());
		const double hi = P.box < inf_d && xm > 0.0 ? std::log(P.box / xm) : inf_d;
		if (hi < 0.0) continue;
		const double ar = a(r), l2 = S.L(r) * S.L(r);
		auto lg = [&](double u) { return -std::exp(2.0 * u) * ar / 2.0 - std::exp(-4.0 * u) * l2 / (2.0 * P.l_var) + lam * u; };
		const double u = slice1(g, lg, 0.0, 0.25, -inf_d, hi);
		if (!std::isfinite(u) || u == 0.0) continue;
		const double c = std::exp(u);
		for (int t = 0; t < T; t++) S.Ud.slice(t).col(r) *= c;
		S.L(r) /= c * c;
		S.split_now = true;
	}
	if (S.split_now)
		for (int t = 0; t < T; t++) S.Vd.slice(t) = S.Ud.slice(t) * arma::diagmat(S.L);
}

// poisson symmetric moving positions: each weight L_r moved with the latent values carried
// (z_ijt + d u_irt u_jrt keeps Z - EZ), d by a slice step; every 2nd sweep
inline bool lcarry_on(const cdata& D) { return D.fam == 3 && D.sym && D.dyn_uv && D.R1 > 0 && D.T > 1; }
const int lcarry_every = 2;

template <class RNG> void step_uv_lcarry_sym(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	if (!lcarry_on(D) || W.sweep % lcarry_every != 0) return;
	const int n = D.nr, R = D.R1, T = D.T;
	const double ilv = 1.0 / P.l_var;
	std::vector<double> pp, yy, ee, em;
	bool moved = false;
	for (int r = 0; r < R; r++) {
		pp.clear();
		yy.clear();
		ee.clear();
		double info = ilv;
		for (int t = 0; t < T; t++) {
			const double o = pois_off(D, t);
			if (!std::isfinite(o)) continue;
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			const double* yn = D.yn.data() + (size_t) t * D.ncell;
			const double* Z = S.Z.slice(t).memptr();
			const double* u = S.Ud.slice(t).colptr(r);
			for (int j = 0; j < n; j++)
				for (int i = 0; i < j; i++) {
					const size_t ij = (size_t) j * n + i, ji = (size_t) i * n + j;
					if (pair_y(yc, ij, ji) < 0) continue;
					const double pq = u[i] * u[j], y = pair_v(yc, yn, ij, ji);
					pp.push_back(pq);
					yy.push_back(y);
					ee.push_back(std::exp(Z[ij] + o));
					info += y * pq * pq;
				}
		}
		const double L0 = S.L(r);
		const size_t m = pp.size();
		em.resize(m);
		double d_last = NAN;
		auto lg = [&](double d) {
			double v = -0.5 * (L0 + d) * (L0 + d) * ilv;
			for (size_t q = 0; q < m; q++) {
				const double x = pp[q] * d, e1 = std::expm1(x);
				em[q] = e1;
				v += yy[q] * x - ee[q] * e1;
			}
			d_last = d;
			return v;
		};
		const double d = slice1(g, lg, 0.0, 2.0 / std::sqrt(info), -inf_d, inf_d);
		if (!std::isfinite(d) || d == 0.0) continue;
		S.L(r) = L0 + d;
		moved = true;
		const bool last = d == d_last;
		size_t q = 0;
		for (int t = 0; t < T; t++) {
			const double o = pois_off(D, t);
			const bool fin = std::isfinite(o);
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			double* Z = S.Z.slice(t).memptr();
			double* xz = W.F.exz.data() + (size_t) t * D.ncell;
			const double* u = S.Ud.slice(t).colptr(r);
			for (int j = 0; j < n; j++)
				for (int i = 0; i < j; i++) {
					const size_t ij = (size_t) j * n + i, ji = (size_t) i * n + j;
					const double z = Z[ij] + d * u[i] * u[j];
					Z[ij] = Z[ji] = z;
					if (fin && pair_y(yc, ij, ji) >= 0) {
						xz[ij] = xz[ji] = last ? ee[q] * (1.0 + em[q]) : std::exp(z + o);
						q++;
					}
				}
		}
	}
	if (moved)
		for (int t = 0; t < T; t++) S.Vd.slice(t) = S.Ud.slice(t) * arma::diagmat(S.L);
}

// symmetric moving effects: the intercept path, the static coefficients, then each actor's level
// and deviation path by FFBS (the effects of each period sum to zero)
template <class RNG> void step_dyn_ab_sym(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int n = D.nr, T = D.T, nx = (int) D.xk.size();
	const double nn = n, s2 = S.s2, np = D.npair;
	// the deviations' transitions over the gaps
	vec fv, qv;
	ab_trans(D, S.rho_ab, fv, qv);
	auto totals = [&](mat& R0) {
		R0 = W.RS;
		for (int t = 0; t < T; t++)
			for (int q = 0; q < nx; q++) R0.col(t) -= S.beta(D.xk[q]) * D.Xs3.slice(t).col(D.xk[q]);
	};
	mat R0;
	totals(R0);
	// the part of every pair's mean shared by the period: the intercept path or the effects' mean
	vec y(T);
	for (int t = 0; t < T; t++) y(t) = 0.5 * arma::accu(R0.col(t)) / np;
	vec ml(2, arma::fill::zeros);
	mat md(2, T, arma::fill::zeros);
	vec ovv(T);
	ovv.fill(s2 / np);
	const vec m = ab_shared_part(D, P, S, y, ovv, g, [&]() {
		mat L0(2, 2, arma::fill::zeros);
		L0(0, 0) = S.Sab(0, 0) / nn;
		vec me = draw_effect_means(y, ovv, 2.0, 0.0, L0, S.sig_ab * S.sig_ab / nn, 0.0, S.rho_ab, fv, qv, std::vector<int>{0, 2}, g,
			ml, md);
		set_means(S.a, S.da, ml(0), md.row(0));
		S.b = S.a;
		S.db = S.da;
		refresh_eff(D, S);
		return me;
	});
	// static coefficients other than the intercept, given the path and the effects
	draw_static_x(D, S, g, [&](const std::vector<int>& xs, int ns, mat& Gm, vec& h) {
		for (int q = 0; q < ns; q++)
			for (int r = 0; r < ns; r++) Gm(q, r) = D.XXs(xs[q], xs[r]) / s2;
		for (int q = 0; q < ns; q++) {
			const int k = xs[q], qx = D.xq[k];
			double hq = 0.0;
			for (int t = 0; t < T; t++)
				hq += W.IPX(qx, t) - S.b0(t) * D.xs3(k, t) - arma::dot(S.Aeff.col(t), D.Xs3.slice(t).col(k));
			h(q) = hq / s2;
		}
	}, [&]() -> const mat& { return P.iV0x; }, [&]() { totals(R0); });
	// effects: state (level, deviation), observation level + deviation with variance s2 / (n - 2)
	const double rab = S.rho_ab, q = S.sig_ab * S.sig_ab, ov = s2 / (nn - 2.0);
	mat O(n, T);
	for (int i = 0; i < n; i++)
		for (int t = 0; t < T; t++) O(i, t) = (R0(i, t) - (nn - 1.0) * m(t)) / (nn - 2.0);
	vec lev;
	mat dev;
	ffbs_lev_dev(O, ov, S.Sab(0, 0), rab, q, fv, qv, g, lev, dev);
	S.a = lev;
	S.da = dev;
	set_means(S.a, S.da, ml(0), md.row(0));
	S.b = S.a;
	S.db = S.da;
	refresh_eff(D, S);
}

// two-mode scale move: U, V and sigma times c, G divided by c^2; only the priors of w and G and
// the cuts enter (exact slice draw)
template <class RNG> void step_bip_scale(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const double w = S.w_uv, gg = arma::accu(arma::square(S.G)), dimG = (double) S.G.n_elem;
	double xmax = 0.0;
	for (int t = 0; t < D.T; t++) xmax = std::max(xmax, std::max(arma::abs(S.Ud.slice(t)).max(), arma::abs(S.Vd.slice(t)).max()));
	const double gmax = arma::abs(S.G).max(), om = 1.0 - S.rho_uv * S.rho_uv;
	double hi = inf_d, lo = -inf_d;
	if (P.box < inf_d && xmax > 0) hi = std::min(hi, std::log(P.box / xmax));
	const double w_cap = P.w_cap * (P.cap_s2 ? S.s2 : 1.0);
	if (w_cap < inf_d) hi = std::min(hi, 0.5 * std::log(w_cap / w));
	if (P.sig_cap < inf_d) hi = std::min(hi, 0.5 * std::log(P.sig_cap * P.sig_cap / (w * om)));
	if (P.G_cap < inf_d && gmax > 0) lo = 0.5 * std::log(gmax / P.G_cap);
	// the variance the inverse gamma is on: w, or w (1 - rho_uv^2) under the innovation prior
	const double v0 = P.innov ? w * om : w;
	// snap with a fixed reset scale: the reset positions add their prior ratio and jacobian
	double rss = 0.0, rcnt = 0.0;
	if (D.uvkind == 2 && P.kap2 > 0.0)
		for (int side = 0; side < 2; side++) {
			const arma::cube& X = side == 0 ? S.Ud : S.Vd;
			const mat& Dl = side == 0 ? S.del_u : S.del_v;
			for (int t = 1; t < D.T; t++)
				for (int i = 0; i < (int) X.n_rows; i++)
					if (Dl(i, t) > 0.5) {
						rss += arma::accu(arma::square(X.slice(t).row(i)));
						rcnt += X.n_cols;
					}
		}
	auto lf = [&](double u) {
		const double c2 = std::exp(2.0 * u), vn = c2 * v0;
		// inverse gamma density of c^2 v with its jacobian, and the normal prior of G / c^2
		double v = -(P.w_shape + 1.0) * std::log(vn) - P.w_scale / vn + 2.0 * u - gg / (c2 * c2 * 2.0 * P.wG) - 2.0 * dimG * u;
		if (rcnt > 0.0) v += -(c2 - 1.0) * rss / (2.0 * P.kap2) + rcnt * u;
		return v;
	};
	const double u = slice1(g, lf, 0.0, 0.5, lo, hi);
	if (u == 0.0) return;
	const double c = std::exp(u);
	S.Ud *= c;
	S.Vd *= c;
	S.w_uv *= c * c;
	S.G /= c * c;
}

// two-mode gauge draw: U -> U A, G -> A^-1 G B^-T, V -> V B keeps every U_t G V_t' and the
// likelihood; column scales from a GIG, shears from a gaussian, exact under the G_cap and box cuts
template <class RNG> void step_uv_g_scale(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const bool dyn = D.dyn_uv;
	const int R1 = S.G.n_rows, R2 = S.G.n_cols, T = dyn ? D.T : 1;
	if (R1 < 1 || R2 < 1) return;
	arma::cube Us, Vs;
	if (!dyn) {
		if ((int) S.U.n_cols != R1 || (int) S.V.n_cols != R2) return;
		Us = arma::cube(S.U.memptr(), S.U.n_rows, R1, 1);
		Vs = arma::cube(S.V.memptr(), S.V.n_rows, R2, 1);
	}
	arma::cube& Uc = dyn ? S.Ud : Us;
	arma::cube& Vc = dyn ? S.Vd : Vs;
	if ((int) Uc.n_cols != R1 || (int) Vc.n_cols != R2) return;
	const double wG = P.wG, cap = P.G_cap, box = dyn ? P.box : inf_d;
	// the moment matrices of the two sides
	vec fa, qa, f, q;
	if (dyn) ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
	auto moment = [&](const arma::cube& X, bool vside) {
		const int R = X.n_cols;
		mat M(R, R, arma::fill::zeros);
		if (!dyn) {
			const mat Xm(const_cast<double*>(X.memptr()), X.n_rows, R, false, true);
			return mat(Xm.t() * Xm);
		}
		vec d(R);
		for (int i = 0; i < (int) X.n_rows; i++) {
			double w0;
			kind_trans(D, P, S, vside, i, fa, qa, S.w_uv, f, q, w0);
			for (int t = 0; t < T; t++) {
				const double qt = t == 0 ? w0 : q(t), ft = t == 0 ? 0.0 : f(t);
				for (int k = 0; k < R; k++) d(k) = X(i, k, t) - (t == 0 ? 0.0 : ft * X(i, k, t - 1));
				M += d * d.t() / qt;
			}
		}
		return M;
	};
	auto colmax = [&](const arma::cube& X, int k) {
		double m = 0.0;
		for (int t = 0; t < T; t++) m = std::max(m, arma::abs(X.slice(t).col(k)).max());
		return m;
	};
	auto side = [&](arma::cube& X, mat& Gm, bool vside) {
		// Gm: the rows of G that the columns of X carry (G for U, G' for V)
		const int R = X.n_cols, Ro = Gm.n_cols;
		const double nX = (double) X.n_rows * T;
		mat M = moment(X, vside);
		for (int r = 0; r < R; r++) {
			const double gm = arma::abs(Gm.row(r)).max(), xm = colmax(X, r);
			const double xlo = cap < inf_d && cap > 0.0 ? (gm / cap) * (gm / cap) : 0.0;
			const double xhi = box < inf_d && xm > 0.0 ? (box / xm) * (box / xm) : inf_d;
			const double x = rgig_cut(g, 0.5 * (nX - Ro), arma::dot(Gm.row(r), Gm.row(r)) / wG, M(r, r), xlo, xhi);
			if (!(x > 0.0) || !std::isfinite(x)) continue;
			const double c = std::sqrt(x);
			for (int t = 0; t < T; t++) X.slice(t).col(r) *= c;
			Gm.row(r) /= c;
			M.row(r) *= c;
			M.col(r) *= c;
		}
		for (int k = 0; k < R; k++)
			for (int l = 0; l < R; l++) {
				if (l == k) continue;
				const double prec = M(k, k) + arma::dot(Gm.row(l), Gm.row(l)) / wG;
				if (!(prec > 0.0)) continue;
				const double mu = -(M(l, k) - arma::dot(Gm.row(k), Gm.row(l)) / wG) / prec;
				const double h = mu + g.norm() / std::sqrt(prec);
				const arma::rowvec gk = Gm.row(k) - h * Gm.row(l);
				if (cap < inf_d && arma::abs(gk).max() > cap) continue;
				if (box < inf_d) {
					double m = 0.0;
					for (int t = 0; t < T; t++) m = std::max(m, arma::abs(X.slice(t).col(l) + h * X.slice(t).col(k)).max());
					if (m > box) continue;
				}
				for (int t = 0; t < T; t++) X.slice(t).col(l) += h * X.slice(t).col(k);
				Gm.row(k) = gk;
				// M -> B' M B, B = I + h e_k e_l'
				M.col(l) += h * M.col(k);
				M.row(l) += h * M.row(k);
			}
	};
	side(Uc, S.G, false);
	mat Gt = S.G.t();
	side(Vc, Gt, true);
	S.G = Gt.t();
	if (!dyn) {
		S.U = Us.slice(0);
		S.V = Vs.slice(0);
	}
}

// moving coefficients and actor-specific slopes: their part of the predictor is kept per cell in
// OFF, an offset to the static coefficients, the effects and the positions

// OFF of every cell from the paths and the actor-specific slopes
void refresh_off(const cdata& D, cstate& S, int threads) {
	if (!D.has_off) return;
	const int nr = D.nr, nc = D.nc;
	core_for(D.T, threads, [&](int t) {
		double* O = S.OFF.slice(t).memptr();
		std::fill(O, O + D.ncell, 0.0);
		for (int m = 0; m < D.nd; m++) {
			const double bm = S.bd(m, t);
			const double* x = D.xp(t, D.dk[m]);
			for (size_t c = 0; c < D.ncell; c++) O[c] += bm * x[c];
		}
		if (D.pa >= 0) {
			const double* x = D.xp(t, D.pa);
			const double* th = S.th.colptr(t);
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < nr; i++) {
					const size_t c = (size_t) j * nr + i;
					O[c] += x[c] * th[D.pa_row ? i : j];
				}
		}
	});
}

// the residual of every cell at the current state: Z less the product and the rest of the predictor
void pass_resid(const cdata& D, cstate& S, cwork& W, int threads) {
	const int nr = D.nr, nc = D.nc;
	core_for(nc, threads, [&](int j) {
		const size_t cj = (size_t) j * nr;
		for (int t = 0; t < D.T; t++) {
			const double* __restrict Zj = S.Z.slice(t).memptr() + cj;
			const double* __restrict UVj = W.UVm.slice(D.dyn_uv ? t : 0).memptr() + cj;
			const double* __restrict Oj = S.OFF.slice(t).memptr() + cj;
			double* __restrict Rj = W.RR.slice(t).memptr() + cj;
			const double bj = S.Beff(j, t) + (D.dyn_ab ? S.b0(t) : 0.0);
			const double* __restrict at = S.Aeff.colptr(t);
			for (int i = 0; i < nr; i++) Rj[i] = Zj[i] - UVj[i] - at[i] - bj - Oj[i];
			for (int k = 0; k < D.p; k++) {
				if (D.dyn_ab && D.one[k]) continue;
				const double bk = S.beta(k);
				if (bk == 0.0) continue;
				if (D.one[k]) {
					for (int i = 0; i < nr; i++) Rj[i] -= bk;
				} else {
					const double* __restrict xk = D.xp(t, k) + cj;
					for (int i = 0; i < nr; i++) Rj[i] -= bk * xk[i];
				}
			}
		}
	});
}

// products of the moving slices with the residual per period (one-mode directed: also transposed)
// the inner product s of two cell arrays x and y of one period (symmetric: over the pairs i < j) and, one-mode
// directed, st, the sum over the cells of x_ji y_ij
inline void cell_dots(const cdata& D, const double* x, const double* y, double& s, double& st) {
	const int nr = D.nr;
	if (D.sym) {
		for (int j = 0; j < nr; j++)
			for (int i = 0; i < j; i++) s += x[(size_t) j * nr + i] * y[(size_t) j * nr + i];
	} else {
		for (size_t c = 0; c < D.ncell; c++) s += x[c] * y[c];
		if (!D.two)
			for (int j = 0; j < nr; j++)
				for (int i = 0; i < nr; i++) st += x[(size_t) i * nr + j] * y[(size_t) j * nr + i];
	}
}

void proj_moving(const cdata& D, cwork& W, int threads) {
	const int nd = D.nd;
	const bool tr = !D.two && !D.sym;
	W.PD.set_size(nd, D.T);
	W.PDT.set_size(tr ? nd : 0, D.T);
	core_for(D.T, threads, [&](int t) {
		const double* R = W.RR.slice(t).memptr();
		for (int m = 0; m < nd; m++) {
			const double* x = D.xp(t, D.dk[m]);
			double s = 0.0, st = 0.0;
			cell_dots(D, x, R, s, st);
			W.PD(m, t) = s;
			if (tr) W.PDT(m, t) = st;
		}
	});
}

// x ~ N(Q^-1 h, Q^-1), Q positive definite (a jitter on the diagonal if a pivot is lost)
template <class RNG> void draw_prec(RNG& g, const mat& Q, const vec& h, vec& out) {
	const int n = Q.n_rows;
	mat Qs = 0.5 * (Q + Q.t()), L;
	const double sc = std::max(arma::abs(Qs.diag()).max(), 1e-300);
	double jit = 1e-13 * sc;
	for (int k = 0; k < 30 && !arma::chol(L, Qs, "lower"); k++) {
		Qs.diag() += jit;
		jit *= 10.0;
	}
	const vec m = arma::solve(arma::trimatu(L.t()), arma::solve(arma::trimatl(L), h));
	out = m + arma::solve(arma::trimatu(L.t()), rnormv(g, n));
}

// joint Gaussian draw of the moving coefficient paths and the ar1 means, given the residual;
// one-mode directed fits whiten each pair, and each path has the prior of its kind
template <class RNG> void step_beta_paths(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g) {
	const int nd = D.nd, T = D.T;
	double w1, wx = 0.0;
	if (D.two || D.sym) w1 = 1.0 / S.s2;
	else {
		double td, to;
		ise2(S.s2, S.rho, td, to);
		w1 = td * td + to * to;
		wx = 2.0 * td * to;
	}
	std::vector<int> imu(nd, -1);
	int N = nd * T;
	for (int m = 0; m < nd; m++)
		if (D.gkind[D.dgrp[m]] == 0) imu[m] = N++;
	mat Q(N, N, arma::fill::zeros);
	vec h(N, arma::fill::zeros);
	for (int t = 0; t < T; t++) {
		const int o = t * nd;
		if (D.dyn_rho) {
			// period t's own pair whitening
			double td, to;
			ise2(S.s2t(t), S.rhot(t), td, to);
			w1 = td * td + to * to;
			wx = 2.0 * td * to;
		}
		for (int a = 0; a < nd; a++)
			for (int b = 0; b < nd; b++)
				Q(o + a, o + b) = w1 * D.XX3(D.dk[a], D.dk[b], t) + (wx != 0.0 ? wx * D.XXt3(D.dk[a], D.dk[b], t) : 0.0);
		for (int a = 0; a < nd; a++) {
			double v = w1 * W.PD(a, t) + (wx != 0.0 ? wx * W.PDT(a, t) : 0.0);
			for (int b = 0; b < nd; b++) v += Q(o + a, o + b) * S.bd(b, t);
			h(o + a) = v;
		}
	}
	for (int m = 0; m < nd; m++) {
		const int gg = D.dgrp[m];
		const mat Qm = coef_path_prec(D, P, S, m, S.rho_g(gg), S.sig_g(gg) * S.sig_g(gg));
		for (int s = 0; s < T; s++)
			for (int t = 0; t < T; t++) Q(s * nd + m, t * nd + m) += Qm(s, t);
		if (imu[m] >= 0) {
			const int j = imu[m];
			const vec rs = arma::sum(Qm, 1);
			for (int t = 0; t < T; t++) {
				Q(t * nd + m, j) -= rs(t);
				Q(j, t * nd + m) -= rs(t);
			}
			Q(j, j) += arma::accu(Qm) + 1.0 / coef_v0(P, S, m);
		}
		if (D.gkind[gg] == 1) h(m) += P.m0r(m) / P.b0r(m);
	}
	vec x;
	draw_prec(g, Q, h, x);
	for (int m = 0; m < nd; m++) {
		for (int t = 0; t < T; t++) S.bd(m, t) = x(t * nd + m);
		S.mu(m) = imu[m] >= 0 ? x(imu[m]) : 0.0;
	}
}

// per block: ar1 persistence with the innovation variance integrated out (slice sampler), then
// the innovation variance (other kinds: the variance alone, persistence 1); then the pooled scale
// and the mean and variance of the logit persistences
template <class RNG> void step_beta_hyper(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const int T = D.T;
	const double sh = P.sg_shape, sc = P.pool_sigma ? S.pool_b : P.sg_scale;
	const double lo = P.rb_lo, up = P.rb_up;
	for (int gg = 0; gg < D.ng; gg++) {
		std::vector<int> ms;
		for (int m = 0; m < D.nd; m++)
			if (D.dgrp[m] == gg) ms.push_back(m);
		if (ms.empty()) continue;
		const double nm = (double) ms.size();
		std::vector<vec> xs;
		for (int m : ms) xs.push_back(coef_dev(D, S, m));
		if (D.gkind[gg] == 0) {
			auto qd = [&](double r, double& ld) {
				double q = 0.0;
				ld = 0.0;
				for (size_t k = 0; k < ms.size(); k++) {
					const vec& x = xs[k];
					double s = (1.0 - r * r) * x(0) * x(0);
					for (int t = 1; t < T; t++) {
						const double d = D.gap[t - 1];
						const double f = ar_pow(r, d), qt = d == 1.0 ? 1.0 : (1.0 - f * f) / (1.0 - r * r);
						const double e = x(t) - f * x(t - 1);
						s += e * e / qt;
						if (d != 1.0) ld -= 0.5 * std::log(qt);
					}
					q += s / D.lam(ms[k]);
					ld += 0.5 * std::log1p(-r * r);
				}
				return q;
			};
			const double cnt = nm * T, ash = sh + cnt / 2.0;
			auto lf = [&](double r) {
				if (!(r > -1.0 && r < 1.0) || (r < 0.0 && !D.gap_int)) return -inf_d;
				double lp;
				if (P.pool_rho) {
					if (!(r > lo && r < up)) return -inf_d;
					const double th = std::log((r - lo) / (up - r)), z = (th - S.pool_m) / S.pool_tau;
					lp = -0.5 * z * z + std::log(up - lo) - std::log(r - lo) - std::log(up - r);
				} else {
					const double z = (r - P.rb_mean) / P.rb_sd;
					lp = -0.5 * z * z;
				}
				double ld;
				const double q = qd(r, ld);
				return lp + ld - ash * std::log(sc + q / 2.0);
			};
			const double r = slice1(g, lf, S.rho_g(gg), 0.1, lo, up);
			S.rho_g(gg) = r;
			double ld;
			S.sig_g(gg) = std::sqrt(rinvgamma(g, ash, sc + qd(r, ld) / 2.0));
		} else {
			double q = 0.0;
			for (size_t k = 0; k < ms.size(); k++) {
				const mat Qu = coef_path_prec(D, P, S, ms[k], 1.0, 1.0, true);
				q += arma::as_scalar(xs[k].t() * Qu * xs[k]) / D.lam(ms[k]);
			}
			S.rho_g(gg) = 1.0;
			S.sig_g(gg) = std::sqrt(rinvgamma(g, sh + nm * (T - 1) / 2.0, sc + q / 2.0));
		}
	}
	if (P.pool_sigma) {
		double ip = 0.0;
		for (int gg = 0; gg < D.ng; gg++) ip += 1.0 / (S.sig_g(gg) * S.sig_g(gg));
		S.pool_b = rgamma1(g, P.sg_shape + D.ng * sh) / (P.sg_scale + ip);
	}
	if (P.pool_rho) {
		std::vector<double> th;
		for (int gg = 0; gg < D.ng; gg++)
			if (D.gkind[gg] == 0) th.push_back(std::log((S.rho_g(gg) - lo) / (up - S.rho_g(gg))));
		const double B = (double) th.size();
		double st = 0.0;
		for (double v : th) st += v;
		const double tau2 = S.pool_tau * S.pool_tau, prec = 1.0 / 100.0 + B / tau2;
		S.pool_m = (st / tau2) / prec + g.norm() / std::sqrt(prec);
		double ss = 0.0;
		for (double v : th) ss += (v - S.pool_m) * (v - S.pool_m);
		S.pool_tau = std::sqrt(rinvgamma(g, 2.0 + B / 2.0, 0.5 + ss / 2.0));
	}
}

// actor-specific slope paths theta (npa x T), each a stationary AR(1), summing to zero over actors;
// uncoupled cells: each path from its own Gaussian, then conditioned on the sums (kriging);
// coupled pairs: centred paths in a helmert basis, by forward elimination and backward sampling
template <class RNG> void step_pa(const cdata& D, cstate& S, cwork& W, RNG& g, int threads) {
	const int nr = D.nr, nc = D.nc, T = D.T, na = D.npa;
	const bool coup = !D.two && D.dcor;
	double c2a, cxa;
	if (D.two) {
		c2a = 1.0 / S.s2;
		cxa = 0.0;
	} else {
		double td, to;
		ise2(S.s2, S.rho, td, to);
		c2a = td * td + to * to;
		cxa = 2.0 * td * to;
	}
	mat Hd(na, T), Bv(na, T);
	std::vector<mat> Hc(coup ? T : 0);
	core_for(T, threads, [&](int t) {
		double c2, cx;
		if (D.dyn_rho) {
			// period t's own pair whitening
			double td, to;
			ise2(S.s2t(t), S.rhot(t), td, to);
			c2 = td * td + to * to;
			cx = 2.0 * td * to;
		} else {
			c2 = c2a;
			cx = cxa;
		}
		const double* x = D.xp(t, D.pa);
		const double* R = W.RR.slice(t).memptr();
		const double* th = S.th.colptr(t);
		vec hd(na, arma::fill::zeros), bv(na, arma::fill::zeros);
		mat Hm;
		if (coup) Hm.zeros(na, na);
		for (int j = 0; j < nc; j++)
			for (int i = 0; i < nr; i++) {
				const size_t c = (size_t) j * nr + i;
				const double xv = x[c];
				if (xv == 0.0) continue;
				const int a = D.pa_row ? i : j;
				if (!D.two && i == j) {
					hd(a) += (c2 + cx) * xv * xv;
					bv(a) += (c2 + cx) * xv * R[c];
					continue;
				}
				hd(a) += c2 * xv * xv;
				if (coup) {
					const size_t ct = (size_t) i * nr + j;
					bv(a) += xv * (c2 * R[c] + cx * R[ct]);
					Hm(a, D.pa_row ? j : i) += cx * xv * x[ct];
				} else
					bv(a) += c2 * xv * R[c];
			}
		// the actors' own part back into the linear term
		for (int a = 0; a < na; a++) bv(a) += hd(a) * th[a];
		if (coup) {
			bv += Hm * vec(S.th.col(t));
			Hm.diag() += hd;
			Hc[t] = Hm;
		}
		Hd.col(t) = hd;
		Bv.col(t) = bv;
	});
	const double r = S.rho_a, sa2 = S.sig_a2;
	auto cprior_t = [&](int t) {
		if (T == 1) return (1.0 - r * r) / sa2;
		return (t == 0 || t == T - 1) ? 1.0 / sa2 : (1.0 + r * r) / sa2;
	};
	const double o = -r / sa2;
	if (!coup) {
		mat Ssum(T, T, arma::fill::zeros), X(na, T);
		vec xsum(T, arma::fill::zeros);
		std::vector<mat> Sg(na);
		for (int a = 0; a < na; a++) {
			mat Pi(T, T, arma::fill::zeros);
			for (int t = 0; t < T; t++) {
				Pi(t, t) = cprior_t(t) + Hd(a, t);
				if (t > 0) Pi(t, t - 1) = Pi(t - 1, t) = o;
			}
			Sg[a] = inv_spd(Pi);
			mat L;
			if (!chol_small(Sg[a], L)) chol_psd(Sg[a], L);
			const vec xa = Sg[a] * vec(Bv.row(a).t()) + L * rnormv(g, T);
			X.row(a) = xa.t();
			Ssum += Sg[a];
			xsum += xa;
		}
		const vec w = arma::solve(0.5 * (Ssum + Ssum.t()), xsum);
		for (int a = 0; a < na; a++) S.th.row(a) = X.row(a) - (Sg[a] * w).t();
		return;
	}
	// orthonormal basis of the centred subspace (helmert)
	mat Bm(na, na - 1, arma::fill::zeros);
	for (int k = 0; k < na - 1; k++) {
		const double v = 1.0 / std::sqrt((k + 1.0) * (k + 2.0));
		for (int i = 0; i <= k; i++) Bm(i, k) = v;
		Bm(k + 1, k) = -(k + 1.0) * v;
	}
	std::vector<mat> Si(T);
	std::vector<vec> y(T);
	for (int t = 0; t < T; t++) {
		mat A = Bm.t() * Hc[t] * Bm;
		A.diag() += cprior_t(t);
		vec b = Bm.t() * vec(Bv.col(t));
		if (t > 0) {
			A -= o * o * Si[t - 1];
			b -= o * (Si[t - 1] * y[t - 1]);
		}
		Si[t] = inv_spd(mat(0.5 * (A + A.t())));
		y[t] = b;
	}
	vec eta;
	for (int t = T - 1; t >= 0; t--) {
		const vec mm = t == T - 1 ? vec(Si[t] * y[t]) : vec(Si[t] * (y[t] - o * eta));
		mat L;
		if (!arma::chol(L, mat(0.5 * (Si[t] + Si[t].t())), "lower")) chol_psd(Si[t], L);
		eta = mm + L * rnormv(g, na - 1);
		S.th.col(t) = Bm * eta;
	}
}

// slope persistence with the innovation variance integrated out (slice sampler, beta prior on
// (1 + rho) / 2), then the innovation variance
template <class RNG> void step_pa_hyper(const cdata& D, const cprior& P, cstate& S, RNG& g) {
	const int T = D.T, na = D.npa;
	double A1 = 0, A = 0, B = 0, C = 0;
	for (int i = 0; i < na; i++) {
		A1 += S.th(i, 0) * S.th(i, 0);
		for (int t = 1; t < T; t++) {
			A += S.th(i, t) * S.th(i, t);
			B += S.th(i, t) * S.th(i, t - 1);
			C += S.th(i, t - 1) * S.th(i, t - 1);
		}
	}
	const double dim = na - 1.0, cnt = dim * T, ash = P.sa_shape + cnt / 2.0;
	auto SS = [&](double r) { return (1.0 - r * r) * A1 + A - 2.0 * r * B + r * r * C; };
	auto lf = [&](double r) {
		return (P.ra_s1 - 1.0) * std::log1p(r) + (P.ra_s2 - 1.0) * std::log1p(-r) + 0.5 * dim * std::log1p(-r * r) -
			ash * std::log(P.sa_scale + SS(r) / 2.0);
	};
	S.rho_a = slice1(g, lf, S.rho_a, 0.2, -0.99, 0.99);
	S.sig_a2 = rinvgamma(g, ash, P.sa_scale + SS(S.rho_a) / 2.0);
}

// joint-distribution test: data redrawn from the model given the state (geweke 2004)

template <class RNG> void redraw_data(cdata& D, cstate& S, cwork& W, RNG& g) {
	const int nr = D.nr, nc = D.nc;
	for (int t = 0; t < D.T; t++) {
		const double sdn = D.fam == 1 ? 1.0 : std::sqrt(s2_at(D, S, t));
		double* Z = S.Z.slice(t).memptr();
		const double* EZ = W.EZ.slice(t).memptr();
		signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		if (D.two) {
			for (size_t c = 0; c < D.ncell; c++) Z[c] = EZ[c] + sdn * g.norm();
		} else if (D.sym) {
			// one value per pair, both cells; the diagonal at its mean
			for (int j = 0; j < nc; j++) {
				for (int i = 0; i < j; i++) {
					const double z = EZ[(size_t) j * nr + i] + sdn * g.norm();
					Z[(size_t) j * nr + i] = Z[(size_t) i * nr + j] = z;
				}
				Z[(size_t) j * nr + j] = EZ[(size_t) j * nr + j];
			}
		} else {
			const double rho = D.dyn_rho ? S.rhot(t) : S.rho;
			const double cc = 0.5 * (std::sqrt(1.0 + rho) + std::sqrt(1.0 - rho)), dd = 0.5 * (std::sqrt(1.0 + rho) - std::sqrt(1.0 - rho));
			for (int j = 0; j < nc; j++) {
				for (int i = 0; i < j; i++) {
					const size_t ij = (size_t) j * nr + i, ji = (size_t) i * nr + j;
					const double e1 = g.norm(), e2 = g.norm();
					Z[ij] = EZ[ij] + sdn * (cc * e1 + dd * e2);
					Z[ji] = EZ[ji] + sdn * (cc * e2 + dd * e1);
				}
				const size_t jj = (size_t) j * nr + j;
				Z[jj] = EZ[jj] + sdn * std::sqrt(1.0 + rho) * g.norm();
			}
		}
		// binary: observed cells take the signs of the redrawn latent values
		if (D.fam == 1)
			for (size_t c = 0; c < D.ncell; c++)
				if (yc[c] >= 0 && (D.two || (c % nr) != (c / nr))) yc[c] = Z[c] > 0.0 ? 1 : 0;
		if (D.fam == 3) {
			double* yn = D.yn.data() + (size_t) t * D.ncell;
			for (size_t c = 0; c < D.ncell; c++) {
				if (!D.two && (c % nr) == (c / nr)) continue;
				// symmetric: one count per pair, both cells
				if (D.sym && (c % nr) > (c / nr)) continue;
				yn[c] = rpois1(g, std::exp(Z[c] + pois_off(D, t)));
				if (D.sym) yn[(c % nr) * nr + c / nr] = yn[c];
			}
		}
	}
	if (D.fam == 2 && D.ord_ex) {
		// explicit cutpoints: each cell's category from its latent value (symmetric: each pair once)
		for (int t = 0; t < D.T; t++) {
			const double* Z = S.Z.slice(t).memptr();
			int* yv = D.yv.data() + (size_t) t * D.ncell;
			for (size_t c = 0; c < D.ncell; c++) {
				const int i = (int) (c % nr), j = (int) (c / nr);
				if (i == j || (D.sym && i > j)) continue;
				int k = 0;
				while (k < (int) S.alpha.n_elem && Z[c] > S.alpha(k)) k++;
				yv[c] = k;
				if (D.sym) yv[(size_t) i * nr + j] = k;
			}
		}
	} else if (D.fam == 2)
		ord_relabel(D, S, W.F);
}

// set-up


// element nm of a list as a T, dflt when the list has no element of that name
template <class T> inline T list_or(const Rcpp::List& L, const char* nm, T dflt) {
	return L.containsElementNamed(nm) ? Rcpp::as<T>(L[nm]) : dflt;
}

void parse_data(Rcpp::List dat, cdata& D) {
	D.two = Rcpp::as<int>(dat["two"]);
	D.fam = Rcpp::as<int>(dat["fam"]);
	D.nr = Rcpp::as<int>(dat["nr"]);
	D.nc = Rcpp::as<int>(dat["nc"]);
	D.T = Rcpp::as<int>(dat["T"]);
	D.p = Rcpp::as<int>(dat["p"]);
	D.R1 = Rcpp::as<int>(dat["R1"]);
	D.R2 = Rcpp::as<int>(dat["R2"]);
	D.ncell = (size_t) D.nr * D.nc;
	Rcpp::IntegerVector y = dat["yc"];
	D.yc.resize(y.size());
	for (R_xlen_t i = 0; i < y.size(); i++) D.yc[i] = (signed char) y[i];
	Rcpp::NumericVector x = dat["X"];      // array nr x nc x p x T
	D.X.resize(x.size());
	// R order: cell fastest, then k, then t: the same as ((t * p + k) * ncell + cell)
	std::copy(x.begin(), x.end(), D.X.begin());
	if (dat.containsElementNamed("yv")) {
		Rcpp::IntegerVector yv = dat["yv"];
		D.yv.assign(yv.begin(), yv.end());
	} else
		D.yv.assign(D.yc.size(), -1);
	if (dat.containsElementNamed("yn")) {
		Rcpp::NumericVector yn = dat["yn"];
		D.yn.assign(yn.begin(), yn.end());
	} else
		D.yn.assign(D.yv.begin(), D.yv.end());
	if (dat.containsElementNamed("loff")) {
		Rcpp::NumericVector lo = dat["loff"];
		D.loff.assign(lo.begin(), lo.end());
	}
	Rcpp::IntegerVector one = dat["one"];
	D.one.assign(one.begin(), one.end());
	D.xk.clear();
	for (int k = 0; k < D.p; k++)
		if (!D.one[k]) D.xk.push_back(k);
	// summaries over periods
	const int nr = D.nr, nc = D.nc, p = D.p;
	D.Xr.zeros(nr, p);
	D.Xc.zeros(nc, p);
	D.XX.zeros(p, p);
	D.XXt.zeros(p, p);
	for (int t = 0; t < D.T; t++)
		for (int k = 0; k < p; k++) {
			const double* xk = D.xp(t, k);
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < nr; i++) {
					D.Xr(i, k) += xk[(size_t) j * nr + i];
					D.Xc(j, k) += xk[(size_t) j * nr + i];
				}
			for (int l = 0; l <= k; l++) {
				const double* xl = D.xp(t, l);
				double s = 0.0, st = 0.0;
				for (size_t c = 0; c < D.ncell; c++) s += xk[c] * xl[c];
				if (!D.two)
					for (int j = 0; j < nc; j++)
						for (int i = 0; i < nr; i++) st += xk[(size_t) j * nr + i] * xl[(size_t) i * nr + j];
				D.XX(k, l) += s;
				D.XX(l, k) = D.XX(k, l);
				D.XXt(k, l) += st;
				D.XXt(l, k) = D.XXt(k, l);
			}
		}
	D.dyn_ab = list_or<bool>(dat, "dyn_ab", false);
	D.dyn_uv = list_or<bool>(dat, "dyn_uv", false);
	// time gaps (default: every gap 1)
	D.gap.assign(std::max(D.T - 1, 0), 1.0);
	if (dat.containsElementNamed("gaps")) {
		Rcpp::NumericVector gp = dat["gaps"];
		if ((int) gp.size() != D.T - 1) Rcpp::stop("gaps must have one value per transition (T - 1)");
		for (int t = 0; t < D.T - 1; t++) {
			if (!(gp[t] > 0.0) || !std::isfinite(gp[t])) Rcpp::stop("gaps must be positive and finite");
			D.gap[t] = std::abs(gp[t] - 1.0) <= 1e-10 ? 1.0 : (double) gp[t];
		}
	}
	D.gap_unit = D.gap_int = true;
	D.tpar.assign(D.T, 0);
	D.gidx.assign(std::max(D.T - 1, 0), 0);
	D.gval.clear();
	{
		long long k = 0;
		for (int t = 0; t < D.T - 1; t++) {
			const double d = D.gap[t];
			if (d != 1.0) D.gap_unit = false;
			if (std::abs(d - std::round(d)) > 1e-10) D.gap_int = false;
			k += std::llround(d);
			D.tpar[t + 1] = (int) (k % 2);
			int gi = -1;
			for (int q = 0; q < (int) D.gval.size(); q++)
				if (D.gval[q] == d) gi = q;
			if (gi < 0) {
				gi = (int) D.gval.size();
				D.gval.push_back(d);
			}
			D.gidx[t] = gi;
		}
	}
	D.uvkind = list_or<int>(dat, "uvkind", 0);
	if (D.uvkind < 0 || D.uvkind > 2) Rcpp::stop("unknown kind of moving positions");
	D.rvar = list_or<bool>(dat, "rvar", true);
	D.cvar = list_or<bool>(dat, "cvar", true);
	// moving effects: the intercept, if any, is slice 0 and moves with them
	D.dyn_b0 = D.dyn_ab && D.p > 0 && D.one[0];
	if (D.dyn_ab)
		for (int k = 1; k < D.p; k++)
			if (D.one[k]) Rcpp::stop("moving effects take the intercept as slice 0 only");
	// moving effects need a margin of effects in the model
	const bool sym_in = !D.two && list_or<bool>(dat, "sym", false);
	if (D.dyn_ab && !(D.rvar || (!sym_in && D.cvar))) Rcpp::stop("moving effects need a margin of effects in the model");
	D.dcor = !D.two && (list_or<bool>(dat, "dcor", true));
	D.Xr3.zeros(nr, p, D.T);
	D.Xc3.zeros(nc, p, D.T);
	D.xtot3.zeros(p, D.T);
	for (int t = 0; t < D.T; t++)
		for (int k = 0; k < p; k++) {
			const double* xk = D.xp(t, k);
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < nr; i++) {
					D.Xr3(i, k, t) += xk[(size_t) j * nr + i];
					D.Xc3(j, k, t) += xk[(size_t) j * nr + i];
				}
			D.xtot3(k, t) = arma::accu(D.Xr3.slice(t).col(k));
		}
	D.sym = !D.two && list_or<bool>(dat, "sym", false);
	if (D.dyn_uv && D.uvkind == 1 && (D.two || D.sym)) Rcpp::stop("t positions are carried for directed one-mode fits only");
	if (D.sym) {
		// summaries over the pairs i < j of the symmetrised design
		D.dcor = false;
		D.npair = 0.5 * nr * (nr - 1.0);
		D.Xs.zeros(nr, p);
		D.XXs.zeros(p, p);
		D.Xs3.zeros(nr, p, D.T);
		D.xs3.zeros(p, D.T);
		std::vector<double> xv(p);
		for (int t = 0; t < D.T; t++)
			for (int j = 0; j < nr; j++)
				for (int i = 0; i < j; i++) {
					const size_t c = (size_t) j * nr + i;
					for (int k = 0; k < p; k++) {
						xv[k] = D.xp(t, k)[c];
						D.Xs3(i, k, t) += xv[k];
						D.Xs3(j, k, t) += xv[k];
						D.xs3(k, t) += xv[k];
					}
					for (int k = 0; k < p; k++)
						for (int l = 0; l <= k; l++) D.XXs(k, l) += xv[k] * xv[l];
				}
		for (int k = 0; k < p; k++)
			for (int l = 0; l < k; l++) D.XXs(l, k) = D.XXs(k, l);
		for (int t = 0; t < D.T; t++) D.Xs += D.Xs3.slice(t);
	}
	// moving coefficients: slices dk (0-based), block dgrp, block kind gkind (0 ar1, 1 rw1,
	// 2 rw2 or matern32 with the fixed change precision Kfix) and innovation scale lam
	D.dpos.assign(p, -1);
	D.nd = D.ng = 0;
	if (dat.containsElementNamed("dk")) {
		Rcpp::IntegerVector dk = dat["dk"], dg = dat["dgrp"], gk = dat["gkind"];
		D.dk.assign(dk.begin(), dk.end());
		D.dgrp.assign(dg.begin(), dg.end());
		D.gkind.assign(gk.begin(), gk.end());
		D.nd = (int) D.dk.size();
		D.ng = (int) D.gkind.size();
		D.lam = Rcpp::as<vec>(dat["lam"]);
		Rcpp::List kf = dat["Kfix"];
		if ((int) D.dgrp.size() != D.nd || (int) D.lam.n_elem != D.nd || (int) kf.size() != D.nd)
			Rcpp::stop("moving coefficients: one block, scale and change precision per coefficient");
		if (D.nd > 0 && D.T < 2) Rcpp::stop("moving coefficients need at least two periods");
		for (int m = 0; m < D.nd; m++) {
			if (D.dk[m] < 0 || D.dk[m] >= p || D.dpos[D.dk[m]] >= 0) Rcpp::stop("moving coefficients: invalid slice");
			if (D.dgrp[m] < 0 || D.dgrp[m] >= D.ng) Rcpp::stop("moving coefficients: invalid block");
			if (!(D.lam(m) > 0.0) || !std::isfinite(D.lam(m))) Rcpp::stop("moving coefficients: invalid scale");
			D.dpos[D.dk[m]] = m;
			D.Kfix.push_back(Rcpp::as<mat>(kf[m]));
			if (D.gkind[D.dgrp[m]] == 2 && (D.Kfix[m].n_rows != (arma::uword) D.T || D.Kfix[m].n_cols != (arma::uword) D.T))
				Rcpp::stop("moving coefficients: change precision of the wrong size");
		}
	}
	D.sk.clear();
	for (int k = 0; k < p; k++)
		if (D.dpos[k] < 0) D.sk.push_back(k);
	D.xq.assign(p, -1);
	for (int q = 0; q < (int) D.xk.size(); q++) D.xq[D.xk[q]] = q;
	// a correlation per period
	D.dyn_rho = list_or<bool>(dat, "dyn_rho", false);
	if (D.dyn_rho && (D.fam != 0 || D.two || D.sym || !D.dcor || D.dyn_uv))
		Rcpp::stop("a correlation per period is carried for directed one-mode normal fits with dcor and static positions only");
	if (D.nd > 0) {
		// the moving intercept is one of the moving coefficients (dyn_b0 serves moving effects alone)
		D.dyn_b0 = false;
		D.dyn_icpt = p > 0 && D.one[0] && D.dpos[0] >= 0;
	}
	D.ord_ex = list_or<bool>(dat, "ord_ex", false);
	if (D.ord_ex && (D.fam != 2 || D.two)) Rcpp::stop("explicit cutpoints are carried for one-mode ordinal fits only");
	D.alpha_box = list_or<double>(dat, "alpha_box", 0.0);
	if (D.nd > 0 || D.dyn_rho) {
		// cross products of the slices per period (symmetric: over the pairs of the symmetrised design)
		D.XX3.zeros(p, p, D.T);
		D.XXt3.zeros(p, p, D.T);
		for (int t = 0; t < D.T; t++)
			for (int k = 0; k < p; k++)
				for (int l = 0; l <= k; l++) {
					const double* xk = D.xp(t, k);
					const double* xl = D.xp(t, l);
					double v = 0.0, vt = 0.0;
					cell_dots(D, xl, xk, v, vt);
					D.XX3(k, l, t) = D.XX3(l, k, t) = v;
					D.XXt3(k, l, t) = D.XXt3(l, k, t) = vt;
				}
	}
	// actor-specific slopes of slice pa: one path per row actor (pa_row) or column actor
	D.pa = list_or<int>(dat, "pa", -1);
	if (D.pa >= 0) {
		if (D.pa >= p || D.one[D.pa] || D.sym) Rcpp::stop("actor-specific slopes: invalid slice");
		D.pa_row = Rcpp::as<bool>(dat["pa_row"]);
		D.npa = D.pa_row ? nr : nc;
	}
	D.has_off = D.nd > 0 || D.pa >= 0;
	if (!D.two && !D.sym) {
		std::vector<char> rseen(nr, 0), cseen(nr, 0);
		for (int t = 0; t < D.T; t++) {
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			for (int j = 0; j < nr; j++)
				for (int i = 0; i < nr; i++)
					if (i != j && yc[(size_t) j * nr + i] >= 0) rseen[i] = cseen[j] = 1;
		}
		std::vector<char> mark(D.ncell, 0);
		for (int i = 0; i < nr; i++) {
			if (!rseen[i]) {
				D.emp_r.push_back(i);
				for (int j = 0; j < nr; j++) mark[(size_t) j * nr + i] = 1;
			}
			if (!cseen[i]) {
				D.emp_c.push_back(i);
				for (int j = 0; j < nr; j++) mark[(size_t) i * nr + j] = 1;
			}
		}
		for (int t = 0; t < D.T; t++)
			for (size_t c = 0; c < D.ncell; c++)
				if (mark[c]) D.emp_cells.push_back((size_t) t * D.ncell + c);
	}
	D.XrXr = D.Xr.t() * D.Xr;
	D.XcXc = D.Xc.t() * D.Xc;
	D.XrXc = D.two ? mat() : mat(D.Xr.t() * D.Xc);
	D.xtot = arma::sum(D.Xr, 0).t();
}

void parse_prior(Rcpp::List pr, cprior& P) {
	P.iV0 = Rcpp::as<mat>(pr["iV0"]);
	P.beta_s2 = Rcpp::as<bool>(pr["beta_s2"]);
	P.center = Rcpp::as<bool>(pr["center"]);
	P.Sab0 = Rcpp::as<mat>(pr["Sab0"]);
	P.eta0 = Rcpp::as<double>(pr["eta0"]);
	P.s20 = Rcpp::as<double>(pr["s20"]);
	P.nu0 = Rcpp::as<double>(pr["nu0"]);
	P.rho_power = Rcpp::as<double>(pr["rho_power"]);
	P.rho_steps = Rcpp::as<int>(pr["rho_steps"]);
	// symmetric fits have no factor wishart prior (none is passed)
	P.Suv0 = list_or<mat>(pr, "Suv0", mat());
	P.kappa0 = list_or<double>(pr, "kappa0", 0.0);
	P.wG = Rcpp::as<double>(pr["wG"]);
	P.G_cap = Rcpp::as<double>(pr["G_cap"]);
	P.rasab = Rcpp::as<bool>(pr["rasab"]);
	P.SS = Rcpp::as<int>(pr["SS"]);
	P.sab_tiny = list_or<double>(pr, "sab_tiny", 1e-8);
	P.scale_every = list_or<int>(pr, "scale_every", 0);
	auto num = [&](const char* nm, double dflt) { return list_or<double>(pr, nm, dflt); };
	P.iV0x = list_or<mat>(pr, "iV0x", mat());
	P.b0_mean = num("b0_mean", 0.0);
	P.b0_var = num("b0_var", 10.0);
	P.sb_shape = num("sb_shape", 2.0);
	P.sb_scale = num("sb_scale", 0.04);
	P.rab_mean = num("rab_mean", 0.8);
	P.rab_sd = num("rab_sd", 0.15);
	P.sab_shape = num("sab_shape", 2.0);
	P.sab_scale = num("sab_scale", 1.0);
	P.ab_cap = num("ab_cap", inf_d);
	P.innov = list_or<bool>(pr, "uv_innov", false);
	P.cap_s2 = list_or<bool>(pr, "cap_s2", false);
	P.ruv_mean = num("ruv_mean", 0.7);
	P.ruv_sd = num("ruv_sd", 0.3);
	P.w_shape = num("w_shape", 2.0);
	P.w_scale = num("w_scale", 0.5);
	P.w_cap = num("w_cap", inf_d);
	P.sig_cap = num("sig_cap", inf_d);
	P.box = num("box", inf_d);
	P.t_nu = num("t_nu", 4.0);
	P.kap2 = num("kap2", 0.0);
	P.pi_a = num("pi_a", 1.0);
	P.pi_b = num("pi_b", 9.0);
	P.gauge_moves = list_or<bool>(pr, "gauge_moves", true);
	P.uv_gauge_static = list_or<bool>(pr, "uv_gauge_static", false);
	P.l_var = num("l_var", 1.0);
	P.shrink_after = list_or<int>(pr, "shrink_after", 0);
	P.uv_split_sym = list_or<bool>(pr, "uv_split_sym", false);
	// moving coefficients and actor-specific slopes
	if (pr.containsElementNamed("iVs")) {
		P.iVs = Rcpp::as<mat>(pr["iVs"]);
		P.v0 = Rcpp::as<vec>(pr["v0"]);
		P.m0r = Rcpp::as<vec>(pr["m0r"]);
		P.b0r = Rcpp::as<vec>(pr["b0r"]);
		P.v0_s2 = Rcpp::as<bool>(pr["v0_s2"]);
		P.pool_sigma = Rcpp::as<bool>(pr["pool_sigma"]);
		P.pool_rho = Rcpp::as<bool>(pr["pool_rho"]);
		P.rb_mean = num("rb_mean", 0.8);
		P.rb_sd = num("rb_sd", 0.15);
		P.rb_lo = num("rb_lo", 0.0);
		P.rb_up = num("rb_up", 0.999);
		P.sg_shape = num("sg_shape", 2.0);
		P.sg_scale = num("sg_scale", 0.04);
	}
	P.sa_shape = num("sa_shape", 2.0);
	P.sa_scale = num("sa_scale", 1.0);
	P.ra_s1 = num("ra_s1", 2.0);
	P.ra_s2 = num("ra_s2", 2.0);
}

void parse_init(Rcpp::List in, const cdata& D, cstate& S) {
	Rcpp::NumericVector z = in["Z"];
	S.Z.set_size(D.nr, D.nc, D.T);
	S.a = Rcpp::as<vec>(in["a"]);
	S.b = Rcpp::as<vec>(in["b"]);
	// the starts are checked in r (.lame_start_vals_model); a size that slips through stops here, before
	// anything is copied into the sampler's arrays
	if ((arma::uword) z.size() != S.Z.n_elem || S.a.n_elem != (arma::uword) D.nr || S.b.n_elem != (arma::uword) D.nc)
		Rcpp::stop("start values: Z, a or b does not have the size of the model");
	std::copy(z.begin(), z.end(), S.Z.memptr());
	S.beta = Rcpp::as<vec>(in["beta"]);
	S.Sab = Rcpp::as<mat>(in["Sab"]);
	if (D.dyn_rho) {
		// one start per period (a single value is recycled); rho and s2 hold their means
		vec r0 = Rcpp::as<vec>(in["rho"]), v0 = Rcpp::as<vec>(in["s2"]);
		if (r0.n_elem == (arma::uword) D.T) S.rhot = r0;
		else if (r0.n_elem == 1) S.rhot = vec(D.T).fill(r0(0));
		else Rcpp::stop("a correlation per period takes one start per period");
		if (v0.n_elem == (arma::uword) D.T) S.s2t = v0;
		else if (v0.n_elem == 1) S.s2t = vec(D.T).fill(v0(0));
		else Rcpp::stop("an error variance per period takes one start per period");
		S.rho = arma::mean(S.rhot);
		S.s2 = arma::mean(S.s2t);
	} else {
		S.s2 = Rcpp::as<double>(in["s2"]);
		S.rho = Rcpp::as<double>(in["rho"]);
	}
	if (D.ord_ex) {
		S.alpha = Rcpp::as<vec>(in["alpha"]);
		if (S.alpha.n_elem < 1 || S.alpha(0) != 0.0 || (S.alpha.n_elem > 1 && arma::any(arma::diff(S.alpha) <= 0.0)))
			Rcpp::stop("explicit cutpoints: the start is not anchored at zero and increasing");
		if (in.containsElementNamed("tau_prop")) S.tau_prop = Rcpp::as<double>(in["tau_prop"]);
	}
	S.U = Rcpp::as<mat>(in["U"]);
	S.V = Rcpp::as<mat>(in["V"]);
	S.G = Rcpp::as<mat>(in["G"]);
	if (D.R1 > 0 && (S.U.n_rows != (arma::uword) D.nr || S.U.n_cols != (arma::uword) D.R1 || S.V.n_rows != (arma::uword) D.nc))
		Rcpp::stop("start values: U or V does not have the size of the model");
	if (D.R1 == 0) {
		S.U.set_size(D.nr, 0);
		S.V.set_size(D.nc, 0);
	}
	S.Puv = arma::eye(2 * D.R1, 2 * D.R1);
	if (D.sym) {
		// one effect per actor, V = U diag(L), no dyadic correlation
		S.L = list_or<vec>(in, "L", vec(D.R1, arma::fill::ones));
		if ((int) S.L.n_elem != D.R1) S.L.ones(D.R1);
		S.b = S.a;
		S.rho = 0.0;
		S.V = S.U * arma::diagmat(S.L);
	}
	auto num = [&](const char* nm, double dflt) { return list_or<double>(in, nm, dflt); };
	S.b0 = list_or<vec>(in, "b0", vec(D.T, arma::fill::zeros));
	S.da.zeros(D.nr, D.T);
	S.db.zeros(D.nc, D.T);
	S.rho_ab = num("rho_ab", 0.8);
	S.sig_ab = num("sig_ab", 0.1);
	S.sig_b = num("sig_b", 0.1);
	S.rho_uv = num("rho_uv", 0.7);
	// a negative persistence needs integer gaps: a negative start takes its mirror image
	if (!D.gap_int && S.rho_uv < 0.0) S.rho_uv = -S.rho_uv;
	if (!D.gap_int && S.rho_ab < 0.0) S.rho_ab = -S.rho_ab;
	S.w_uv = num("w_uv", 1.0);
	if (D.dyn_ab && in.containsElementNamed("da")) {
		S.da = Rcpp::as<mat>(in["da"]);
		S.db = D.sym ? S.da : Rcpp::as<mat>(in["db"]);
	}
	if (D.dyn_uv) {
		if (in.containsElementNamed("Ud")) {
			// copies, so the state never shares an r array's memory (two starts may be one r object)
			const arma::cube ud = Rcpp::as<arma::cube>(in["Ud"]), vd = Rcpp::as<arma::cube>(in["Vd"]);
			S.Ud = ud;
			S.Vd = vd;
		} else {
			S.Ud.set_size(D.nr, D.R1, D.T);
			S.Vd.set_size(D.nc, D.R2, D.T);
			for (int t = 0; t < D.T; t++) {
				S.Ud.slice(t) = S.U;
				S.Vd.slice(t) = S.V;
			}
		}
		if (D.sym)
			for (int t = 0; t < D.T; t++) S.Vd.slice(t) = S.Ud.slice(t) * arma::diagmat(S.L);
		// state of the position kind: local scales (t), resets (snap; never in the first period)
		// and the reset probability
		auto side_mat = [&](const char* nm, int n, double fill) {
			mat m(n, D.T);
			m.fill(fill);
			if (in.containsElementNamed(nm)) {
				const mat x = Rcpp::as<mat>(in[nm]);
				if ((int) x.n_rows == n && (int) x.n_cols == D.T) m = x;
			}
			return m;
		};
		if (D.uvkind == 1) {
			S.lam_u = side_mat("lam_u", D.nr, 1.0);
			S.lam_v = side_mat("lam_v", D.nc, 1.0);
		} else if (D.uvkind == 2) {
			S.del_u = side_mat("del_u", D.nr, 0.0);
			S.del_v = D.sym ? S.del_u : side_mat("del_v", D.nc, 0.0);
			S.del_u.col(0).zeros();
			S.del_v.col(0).zeros();
			S.pi_snap = num("pi_snap", 0.1);
		}
	}
	// moving coefficients (their slots of beta at 0) and actor-specific slopes
	if (D.nd > 0) {
		S.bd = Rcpp::as<mat>(in["bd"]);
		S.mu = Rcpp::as<vec>(in["mu"]);
		S.rho_g = Rcpp::as<vec>(in["rho_g"]);
		S.sig_g = Rcpp::as<vec>(in["sig_g"]);
		if ((int) S.bd.n_rows != D.nd || (int) S.bd.n_cols != D.T || (int) S.mu.n_elem != D.nd ||
				(int) S.rho_g.n_elem != D.ng || (int) S.sig_g.n_elem != D.ng) Rcpp::stop("moving coefficients: starting state of the wrong size");
		S.pool_b = num("pool_b", 0.04);
		S.pool_m = num("pool_m", 0.0);
		S.pool_tau = num("pool_tau", 1.0);
		for (int m = 0; m < D.nd; m++) S.beta(D.dk[m]) = 0.0;
	}
	if (D.pa >= 0) {
		S.th = Rcpp::as<mat>(in["th"]);
		if ((int) S.th.n_rows != D.npa || (int) S.th.n_cols != D.T) Rcpp::stop("actor-specific slopes: starting state of the wrong size");
		S.rho_a = num("rho_a", 0.8);
		S.sig_a2 = num("sig_a2", 0.1);
	}
	if (D.has_off) {
		S.OFF.zeros(D.nr, D.nc, D.T);
		refresh_off(D, S, 1);
	}
	refresh_eff(D, S);
}

void setup_cwork(const cdata& D, cwork& W, int nb) {
	const int nr = D.nr, nc = D.nc;
	nb = std::max(1, std::min(nb, nc));
	W.nb = nb;
	W.EZ.set_size(nr, nc, D.T);
	W.UVm.zeros(nr, nc, D.dyn_uv ? D.T : 1);
	W.E.set_size(nr, nc);
	if (D.dyn_uv) W.E3.set_size(nr, nc, D.T);
	W.zb.assign(nb + 1, nc);
	W.zb[0] = 0;
	if (!D.two) {
		const double tot = 0.5 * nc * (nc + 1.0);
		int j = 0;
		for (int b = 1; b < nb; b++) {
			const double target = tot * b / nb;
			while (j < nc && 0.5 * (j + 1.0) * (j + 2.0) < target) j++;
			W.zb[b] = std::max(W.zb[b - 1], j);
		}
	} else
		for (int b = 0; b <= nb; b++) W.zb[b] = (int) (((long long) nc * b) / nb);
	W.cb.assign(nb + 1, nc);
	for (int b = 0; b <= nb; b++) W.cb[b] = (int) (((long long) nc * b) / nb);
	const int nmax = std::max(nr, nc);
	W.rs.set_size((size_t) nr * D.T, nb);
	W.cs.set_size((size_t) nc * D.T, nb);
	W.mn1.set_size(nr, nb);
	W.mx0.set_size(nr, nb);
	const int nx = (int) D.xk.size();
	if (nx > 0) {
		W.ipx.set_size((size_t) nx * D.T, nb);
		W.ipxt.set_size((size_t) nx * D.T, nb);
	}
	W.sc.set_size(6, nb);
	if (D.dyn_rho) {
		W.sct.zeros((size_t) 6 * D.T, nb);
		W.st.zeros(6, D.T);
		if (D.R1 > 0) W.E2.set_size(nr, nc);
	}
	if (!D.two && D.R1 > 0) {
		W.ev.set_size(nr, D.R1, nb);
		W.etv.set_size(nr, D.R1);
		W.eu.set_size(nr, nb);
		W.etu.set_size(nr);
	}
	if (D.has_off) W.RR.set_size(nr, nc, D.T);
	W.m0v.set_size(nmax);
	W.ev_r.set_size(nmax);
	W.etv_r.set_size(nmax);
	W.ee.set_size(nmax);
	W.la.set_size(nr);
	W.ua.set_size(nr);
	W.a_old.set_size(nr);
	W.delta.zeros(nr);
	// one stream per block of columns, seeded from r's generator (set.seed(seed) by the caller)
	W.xo.resize(nb);
	for (int b = 0; b < nb; b++) {
		uint64_t hi = (uint64_t) (unif_rand() * 4294967296.0), lo = (uint64_t) (unif_rand() * 4294967296.0);
		W.xo[b].seed((hi << 32) ^ lo);
	}
}


// storage at the stored draws; nothing per sweep goes back to r

// denominators of the one-mode goodness-of-fit statistics, kept between draws (gof_one)
struct gof_cache {
	double nmiss = -1.0, dm3 = 0.0, dmt = 0.0;
};

struct cstore {
	double loff_now = 0.0;           // poisson: log exposure of the period being replicated
	double rho_now = 0.0;            // dyn_rho: the correlation of the period being replicated
	double s2_now = 0.0;             // dyn_rho: the error variance of the period being replicated
	std::vector<double> ex_levels;   // ord_ex: the observed levels of the categories
	mat DAL;                         // ord_ex: the cutpoints of each draw, draws x (K - 1)
	std::vector<int> at;             // the stored sweeps (1-based), increasing
	size_t at_next = 0;              // the next entry of at
	int cap = 0; // room for draws, grown as they arrive (at most nkeep)
	bool icpt, center_rep, gof, save_a, save_b, save_uv, sum_a, sum_b, chain_a, chain_b, chain_g;
	// uv_mean (ame() fits with an intercept and a margin off): the reported intercept carries the
	// product's mean ubar' G vbar, removed from the reported term; UVM holds it per draw
	bool uv_mean = false;
	vec UVM;
	int thin_ab, thin_uv, nkeep, n_rep;
	std::vector<double> ord_levels, ord_cum;   // ordinal replicate: categories and cumulative shares
	mat BETA, VC, GOF, CH;
	vec APS, APS2, BPS, BPS2;
	mat UVPS, YPS, Asamp, Bsamp;
	arma::cube Usamp, Vsamp, Gsamp;
	int k = 0, kab = 0, kuv = 0;
	mat ys, ys2;                     // replicate buffers
	bool ll_aug = false; // lame(): augmented-data scores of the observed cells
	mat LLA;
	Rcpp::RObject cg; // ame(): user GOF function of a replicate, or NULL
	int ncg = 0;
	bool interrupted = false; // the user interrupted the GOF function
	mat CG;
	std::vector<double> zbuf;
	gof_cache gcache;
	// symmetric: row and column coefficients of each node covariate, stored at their mean
	std::vector<int> tie_r, tie_c;
	mat DL; // symmetric panels: weights L, draws x R
	// panels (lame()): the state of every stored draw, from which r builds the stored output, and the
	// per-period predictive sums and goodness of fit computed here
	std::vector<std::vector<double>> ord_levels_t, ord_cum_t;   // ordinal replicate of each period
	std::vector<gof_cache> gcache_t;
	std::vector<mat> ys_t;           // each period's replicate, for its statistics
	mat DBETA, DB0, DH; // coefficients, intercept path, scalar parameters
	mat DRHO;                        // dyn_rho: each period's correlation, draws x T
	mat DS2;                         // dyn_rho: each period's error variance, draws x T
	mat DA, DB; // effect levels, nr x draws and nc x draws
	arma::cube DAt, DBt;             // moving effects of each period, nr x T x draws
	arma::cube DU, DV, DG;           // positions: nr x (R1 T or R1) x draws; G: R1 x R2 x draws
	arma::cube YPS3, GOF3;           // nr x nc x T; draws x statistics x T
	// moving coefficients: paths (draws x nd T), means, block persistence and sd, pooled terms;
	// actor-specific slopes (npa x T x draws), their persistence and variance
	mat DBD, DMU, DRG, DSG, DPL, DPA;
	arma::cube DTH;
	// snap positions: the reset probability and the resets of each side (n x T x draws; symmetric: U's)
	vec DPI;
	arma::cube DDU, DDV;
};

// latent replicate z = EZ + noise; one-mode pairs correlated by rho, diagonal missing
template <class RNG> void rep_latent(const cdata& D, const mat& EZ, double rho, double sd, mat& z, RNG& g) {
	const int nr = D.nr, nc = D.nc;
	z.set_size(nr, nc);
	if (D.two) {
		for (size_t c = 0; c < D.ncell; c++) z[c] = EZ[c] + sd * g.norm();
		return;
	}
	if (D.sym) {
		// one value per pair, mirrored
		for (int j = 0; j < nc; j++) {
			for (int i = 0; i < j; i++) z(i, j) = z(j, i) = EZ(i, j) + sd * g.norm();
			z(j, j) = NAN;
		}
		return;
	}
	const double cc = 0.5 * (std::sqrt(1.0 + rho) + std::sqrt(1.0 - rho)), dd = 0.5 * (std::sqrt(1.0 + rho) - std::sqrt(1.0 - rho));
	for (int j = 0; j < nc; j++) {
		for (int i = 0; i < j; i++) {
			const double e1 = g.norm(), e2 = g.norm();
			z(i, j) = EZ(i, j) + sd * (cc * e1 + dd * e2);
			z(j, i) = EZ(j, i) + sd * (cc * e2 + dd * e1);
		}
		z(j, j) = NAN;
	}
}

// explicit cutpoints: expected category given the predictor (symmetric: mean of the pair)
inline void ex_mean_term(const cdata& D, const cstate& S, const cstore& O, const mat& EZ, mat& term) {
	const int nr = D.nr;
	for (size_t c = 0; c < D.ncell; c++) {
		if (!std::isfinite(EZ[c]) || std::isnan(term[c])) continue;
		const size_t ct = (c % nr) * nr + c / nr;
		const double eta = D.sym ? 0.5 * EZ[c] + 0.5 * EZ[ct] : EZ[c];
		double v = O.ex_levels[0];
		for (int k = 0; k < (int) S.alpha.n_elem; k++)
			v += (O.ex_levels[k + 1] - O.ex_levels[k]) * R::pnorm(eta - S.alpha(k), 0.0, 1.0, 1, 0);
		term[c] = v;
	}
}

// the posterior predictive replicate of the family (simY_nrm, simY_bin, simY_ord, simY_pois)
template <class RNG> void draw_rep(const cdata& D, const cstate& S, const mat& EZ, cstore& O, mat& y, RNG& g) {
	const double rho = D.two ? 0.0 : (D.dyn_rho ? O.rho_now : S.rho);
	const double sd = (D.fam == 0 || D.fam == 3 || D.two) ? std::sqrt(D.dyn_rho ? O.s2_now : S.s2) : 1.0;
	rep_latent(D, EZ, rho, D.fam == 2 ? 1.0 : sd, y, g);
	if (D.fam == 1) {
		for (size_t c = 0; c < D.ncell; c++) if (!std::isnan(y[c])) y[c] = y[c] > 0.0 ? 1.0 : 0.0;
	} else if (D.fam == 2 && D.ord_ex) {
		// explicit cutpoints: the category of each latent value (.simY_ord_explicit)
		for (size_t c = 0; c < D.ncell; c++) {
			if (std::isnan(y[c])) continue;
			int k = 0;
			while (k < (int) S.alpha.n_elem && y[c] > S.alpha(k)) k++;
			y[c] = O.ex_levels[k];
		}
	} else if (D.fam == 2) {
		// categories at the observed shares: interior cuts are type-7 quantiles of the latent replicate
		O.zbuf.clear();
		// symmetric: each pair once
		for (size_t c = 0; c < D.ncell; c++)
			if (!std::isnan(y[c]) && !(D.sym && (c % D.nr) > (c / D.nr))) O.zbuf.push_back(y[c]);
		// only the order statistics at the cuts are needed: each is put in place by a selection over the
		// cells above the last one placed (the cuts ascend), the same values a full sort gives
		const int K = (int) O.ord_levels.size(), N = (int) O.zbuf.size();
		std::vector<double> thr(std::max(K - 1, 0));
		double* z = O.zbuf.data();
		int placed = -1;
		auto place = [&](int q) {
			if (q > placed) {
				std::nth_element(z + placed + 1, z + q, z + N);
				placed = q;
			}
			return z[q];
		};
		for (int k = 0; k < K - 1; k++) {
			const double h = (N - 1) * O.ord_cum[k];
			const int lo = (int) std::floor(h);
			const int hi = std::min(lo + 1, N - 1);
			const double zl = place(lo);
			thr[k] = zl + (h - lo) * (place(hi) - zl);
		}
		for (size_t c = 0; c < D.ncell; c++) {
			if (std::isnan(y[c])) continue;
			int b = 0;
			while (b < K - 1 && thr[b] < y[c]) b++;
			y[c] = O.ord_levels[b];
		}
	} else if (D.fam == 3) {
		for (size_t c = 0; c < D.ncell; c++) {
			if (std::isnan(y[c])) continue;
			// symmetric: one count per pair, written to both cells
			const size_t i = c % D.nr, j = c / D.nr;
			if (D.sym && i > j) continue;
			const double lam = std::exp(y[c] + O.loff_now);
			y[c] = std::isfinite(lam) ? rpois1(g, lam) : NAN;
			if (D.sym) y[i * D.nr + j] = y[c];
		}
	}
}

// a posterior predictive replicate (into O.ys) and its mean term: ordinal with exact means the exact mean, ordinal the
// average of the replicate and n_rep - 1 further ones, binary pnorm(EZ) (the binary latent draw has unit variance),
// normal EZ, poisson the replicate itself
template <class RNG> inline void rep_mean_term(const cdata& D, const cstate& S, const mat& EZ, cstore& O, mat& term, RNG& g) {
	draw_rep(D, S, EZ, O, O.ys, g);
	term = O.ys;
	if (D.fam == 2 && D.ord_ex) {
		ex_mean_term(D, S, O, EZ, term);
	} else if (D.fam != 3) {
		if (D.fam == 2) {
			// ordinal: the average of the replicate and n_rep - 1 further ones
			for (int r = 1; r < O.n_rep; r++) {
				draw_rep(D, S, EZ, O, O.ys2, g);
				for (size_t c = 0; c < D.ncell; c++) term[c] += std::isnan(O.ys2[c]) ? O.ys[c] : O.ys2[c];
			}
			term /= (double) O.n_rep;
		} else {
			for (size_t c = 0; c < D.ncell; c++) {
				if (!std::isfinite(EZ[c]) || std::isnan(O.ys[c])) continue;
				term[c] = D.fam == 1 ? R::pnorm(EZ[c], 0.0, 1.0, 1, 0) : EZ[c];
			}
		}
	}
}

// one-mode goodness-of-fit statistics of y (missing cells NaN); the cycle and transitivity
// denominators depend only on the missing pattern and are cached in C
// sym: E E' equals E E, so one product serves both dependence statistics
vec gof_one(mat Y, gof_cache& C, bool sym = false) {
	vec stats(5, arma::fill::zeros);
	Y.diag().fill(arma::datum::nan);
	const int n = Y.n_rows, m = Y.n_cols;
	vec row_means(n);
	int nv = 0;
	for (int i = 0; i < n; i++) {
		arma::rowvec r = Y.row(i);
		arma::uvec f = arma::find_finite(r);
		if (f.n_elem > 0) row_means(nv++) = arma::mean(r(f));
	}
	stats(0) = nv > 1 ? arma::stddev(row_means.head(nv)) : 0.0;
	vec col_means(m);
	nv = 0;
	for (int j = 0; j < m; j++) {
		vec cl = Y.col(j);
		arma::uvec f = arma::find_finite(cl);
		if (f.n_elem > 0) col_means(nv++) = arma::mean(cl(f));
	}
	stats(1) = nv > 1 ? arma::stddev(col_means.head(nv)) : 0.0;
	vec yv = arma::vectorise(Y), ytv = arma::vectorise(Y.t());
	// cells finite in y and in its transpose, ascending (the intersection of the two finite sets)
	arma::uvec valid(yv.n_elem);
	arma::uword nvalid = 0;
	for (arma::uword c = 0; c < yv.n_elem; c++)
		if (std::isfinite(yv[c]) && std::isfinite(ytv[c])) valid[nvalid++] = c;
	valid.resize(nvalid);
	if (valid.n_elem > 1) {
		vec y1 = yv(valid), y2 = ytv(valid);
		const double s1 = arma::stddev(y1), s2 = arma::stddev(y2);
		if (std::isfinite(s1) && std::isfinite(s2) && s1 > 0.0 && s2 > 0.0) {
			const double r = arma::as_scalar(arma::cor(y1, y2));
			stats(2) = std::isfinite(r) ? r : 0.0;
		}
	}
	arma::uvec f = arma::find_finite(yv);
	const double ym = f.n_elem ? arma::mean(yv(f)) : 0.0;
	const double ysd = f.n_elem > 1 ? arma::stddev(yv(f)) : 1.0;
	mat E = Y - ym;
	E.elem(arma::find_nonfinite(E)).zeros();
	const double nmiss = (double) (Y.n_elem - f.n_elem);
	if (nmiss != C.nmiss) {
		mat Dm(n, m, arma::fill::ones);
		Dm.elem(arma::find_nonfinite(Y)).zeros();
		const mat Dt = Dm.t();
		C.dm3 = arma::accu((Dm * Dm) % Dt);
		C.dmt = arma::accu((Dm * Dt) % Dt);
		C.nmiss = nmiss;
	}
	const mat Et = E.t();
	const double cden = C.dm3 * std::pow(ysd, 3);
	const double tden = C.dmt * std::pow(ysd, 3);
	const bool c_ok = std::isfinite(cden) && cden > 0.0, t_ok = std::isfinite(tden) && tden > 0.0;
	if (sym) {
		const double a = (c_ok || t_ok) ? arma::accu((E * E) % Et) : 0.0;
		if (c_ok) { const double v = a / cden; stats(3) = std::isfinite(v) ? v : 0.0; }
		if (t_ok) { const double v = a / tden; stats(4) = std::isfinite(v) ? v : 0.0; }
	} else {
		if (c_ok) {
			const double v = arma::accu((E * E) % Et) / cden;
			stats(3) = std::isfinite(v) ? v : 0.0;
		}
		if (t_ok) {
			const double v = arma::accu((E * Et) % Et) / tden;
			stats(4) = std::isfinite(v) ? v : 0.0;
		}
	}
	for (int k = 0; k < 5; k++) if (!std::isfinite(stats(k))) stats(k) = 0.0;
	return stats;
}

// sd of the finite entries (r's sd(x, na.rm = TRUE)); NaN below two
inline double sd_finite(const vec& x) {
	arma::uvec f = arma::find_finite(x);
	return f.n_elem > 1 ? arma::stddev(x(f)) : NAN;
}

// two-mode goodness-of-fit statistics: sd of row and column means, then four-cycle dependence
// (normal) or the four-cycle count of ties: nonzero cells, or for an ordinal response (ord) the
// cells above `lowest`, the lowest category observed in the network (period)
vec gof_two(const mat& Y, bool normal, bool ord, double lowest) {
	vec st(3);
	const int nr = Y.n_rows, nc = Y.n_cols;
	vec rm(nr), cm(nc);
	for (int i = 0; i < nr; i++) {
		double t = 0.0;
		int k = 0;
		for (int j = 0; j < nc; j++) if (std::isfinite(Y(i, j))) t += Y(i, j), k++;
		rm(i) = k ? t / k : NAN;
	}
	for (int j = 0; j < nc; j++) {
		double t = 0.0;
		int k = 0;
		for (int i = 0; i < nr; i++) if (std::isfinite(Y(i, j))) t += Y(i, j), k++;
		cm(j) = k ? t / k : NAN;
	}
	st(0) = sd_finite(rm);
	st(1) = sd_finite(cm);
	if (!normal) {
		mat B(nr, nc);
		for (size_t c = 0; c < Y.n_elem; c++) B[c] = (ord ? Y[c] > lowest : std::fabs(Y[c]) > 0.0) ? 1.0 : 0.0;
		mat C = B * B.t();
		double tot = 0.0;
		for (int k = 1; k < nr; k++)
			for (int i = 0; i < k; i++) tot += C(i, k) * (C(i, k) - 1.0) * 0.5;
		st(2) = tot;
		return st;
	}
	mat O(nr, nc);
	for (size_t c = 0; c < Y.n_elem; c++) O[c] = std::isfinite(Y[c]) ? 1.0 : 0.0;
	mat Cm = O * O.t();
	double nrect = 0.0;
	for (int k = 1; k < nr; k++)
		for (int i = 0; i < k; i++) nrect += Cm(i, k) * (Cm(i, k) - 1.0) / 2.0;
	st(2) = NAN;
	if (nrect == 0.0) return st;
	arma::uvec f = arma::find_finite(Y);
	vec y = Y(f);
	const double scale = arma::abs(y).max();
	if (!std::isfinite(scale) || scale == 0.0) return st;
	y /= scale;
	const double spread = y.n_elem > 1 ? arma::stddev(y) : NAN;
	if (!std::isfinite(spread) || spread == 0.0) return st;
	mat E(nr, nc, arma::fill::zeros);
	E(f) = (y - arma::mean(y)) / spread;
	mat cross = E * E.t(), sq = arma::square(E) * arma::square(E).t();
	double tot = 0.0;
	for (int k = 1; k < nr; k++)
		for (int i = 0; i < k; i++) tot += (cross(i, k) * cross(i, k) - sq(i, k)) / 2.0;
	st(2) = tot / nrect;
	return st;
}

// symmetric node covariates: row and column coefficients set to their mean
inline void tie_nodes(const cstore& O, vec& bet) {
	for (size_t q = 0; q < O.tie_r.size(); q++) {
		const double m = 0.5 * (bet(O.tie_r[q]) + bet(O.tie_c[q]));
		bet(O.tie_r[q]) = bet(O.tie_c[q]) = m;
	}
}

template <class RNG> void store_draw(const cdata& D, const cstate& S, cwork& W, cstore& O, RNG& g) {
	const int nr = D.nr, nc = D.nc, R1 = D.R1, R2 = D.R2, p = D.p;
	const bool two = D.two;
	const bool uv = two ? (R1 > 0 && R2 > 0) : R1 > 0;
	vec a = S.a, b = S.b, bet = S.beta;
	tie_nodes(O, bet);
	mat U = S.U, V = S.V;
	const mat Gm = two ? S.G : mat(arma::eye(R1, R1));
	// the average of the product the reported intercept carries (uv_mean), the positions as drawn
	double uvm = 0.0;
	if (O.uv_mean && uv && O.icpt && p > 0 && std::isfinite(bet(0))) {
		uvm = arma::as_scalar(arma::mean(U, 0) * Gm * arma::mean(V, 0).t());
		bet(0) += uvm;
	}
	// identified form: positions centred over actors; the removed row, column and grand means go
	// to a, b and the intercept (to the senders without an intercept)
	if (O.center_rep && uv) {
		arma::rowvec ub = arma::mean(U, 0), vb = arma::mean(V, 0);
		if (!(arma::all(arma::abs(ub) < 1e-10) && arma::all(arma::abs(vb) < 1e-10))) {
			U.each_row() -= ub;
			V.each_row() -= vb;
			vec arow = U * Gm * vb.t(), bcol = V * Gm.t() * ub.t();
			const double cst = arma::as_scalar(ub * Gm * vb.t());
			if (O.icpt && p > 0 && std::isfinite(bet(0)))
				bet(0) += cst;
			else if (D.sym) {
				// a shared actor effect appears twice in each predictor
				arow += 0.5 * cst;
				bcol += 0.5 * cst;
			} else
				arow += cst;
			a += arow;
			b += bcol;
		}
	}
	// one effect per actor: b is a, exactly
	if (D.sym) b = a;
	const int k = O.k++;
	O.BETA.row(k) = bet.t();
	O.VC(k, 0) = S.Sab(0, 0);
	O.VC(k, 1) = S.Sab(0, 1);
	O.VC(k, 2) = S.Sab(1, 1);
	O.VC(k, 3) = two ? 0.0 : S.rho;
	O.VC(k, 4) = S.s2;
	if (D.ord_ex) O.DAL.row(k) = S.alpha.t();
	if (O.uv_mean) O.UVM(k) = uvm;
	mat UVr;
	if (uv) UVr = U * Gm * V.t() - uvm;
	// summaries of the chain policy (.lame_chain_draw)
	if (O.CH.n_cols > 0) {
		int c = 0;
		auto rms = [](const vec& x) { return std::sqrt(arma::mean(arma::square(x))); };
		if (O.chain_a) {
			O.CH(k, c++) = rms(a);
			O.CH(k, c++) = arma::abs(a).max();
		}
		if (O.chain_b) {
			O.CH(k, c++) = rms(b);
			O.CH(k, c++) = arma::abs(b).max();
		}
		if (uv) {
			O.CH(k, c++) = std::sqrt(arma::accu(arma::square(UVr)) / ((double) nr * nc));
			O.CH(k, c++) = std::log(std::sqrt(arma::accu(arma::square(U))) / std::sqrt(arma::accu(arma::square(V))));
			if (O.chain_g) O.CH(k, c++) = std::sqrt(arma::accu(arma::square(S.G)));
		}
	}
	if (O.sum_a) {
		O.APS += a;
		O.APS2 += arma::square(a);
	}
	if (O.sum_b) {
		O.BPS += b;
		O.BPS2 += arma::square(b);
	}
	if (uv) O.UVPS += UVr;
	if (O.save_uv && uv && (k + 1) % O.thin_uv == 0 && O.kuv < (int) O.Usamp.n_slices) {
		O.Usamp.slice(O.kuv) = U;
		O.Vsamp.slice(O.kuv) = V;
		if (two) O.Gsamp.slice(O.kuv) = S.G;
		O.kuv++;
	}
	if ((O.save_a || O.save_b) && (k + 1) % O.thin_ab == 0) {
		if (O.save_a && O.kab < (int) O.Asamp.n_cols) O.Asamp.col(O.kab) = a;
		if (O.save_b && O.kab < (int) O.Bsamp.n_cols) O.Bsamp.col(O.kab) = b;
		O.kab++;
	}
	// posterior predictive replicate, its mean term and its goodness-of-fit row
	const mat& EZ = W.EZ.slice(0);
	mat term;
	rep_mean_term(D, S, EZ, O, term, g);
	O.YPS += term;
	if (O.gof) {
		mat ym = O.ys;
		for (size_t c = 0; c < D.ncell; c++) if (D.yc[c] < 0) ym[c] = NAN;
		O.GOF.row(k) = (two ? gof_two(ym, D.fam == 0, D.fam == 2, D.fam == 2 ? O.ord_levels[0] : 0.0) : gof_one(ym, O.gcache, D.sym)).t();
		if (O.ncg > 0) {
			// called between sweeps, on this thread only
			Rcpp::RObject ymr = Rcpp::wrap(ym);
			Rcpp::Shield<SEXP> call(Rf_lang2(O.cg, ymr));
			Rcpp::RObject r = lame_r::call_guarded(call, O.interrupted);
			if (O.interrupted) return;
			Rcpp::NumericVector v(r);
			for (int q = 0; q < O.ncg; q++) O.CG(k, q) = q < (int) v.size() ? v[q] : NA_REAL;
		}
	}
}

// panels (lame()): the state of the draw as it is (r builds the reported form), and per period
// the posterior predictive replicate, its mean term and its goodness-of-fit row
template <class RNG> void store_draw_panel(const cdata& D, const cstate& S, cwork& W, cstore& O, RNG& g, int threads) {
	const int nr = D.nr, nc = D.nc, T = D.T, R1 = D.R1, R2 = D.R2;
	const bool two = D.two;
	const int k = O.k++;
	vec bet = S.beta;
	tie_nodes(O, bet);
	O.DBETA.row(k) = bet.t();
	if (D.sym && R1 > 0) O.DL.row(k) = S.L.t();
	if (D.dyn_ab) O.DB0.row(k) = S.b0.t();
	O.DH(k, 0) = S.Sab(0, 0);
	O.DH(k, 1) = S.Sab(0, 1);
	O.DH(k, 2) = S.Sab(1, 1);
	O.DH(k, 3) = two ? 0.0 : S.rho;
	if (D.dyn_rho) {
		O.DRHO.row(k) = S.rhot.t();
		O.DS2.row(k) = S.s2t.t();
	}
	if (D.ord_ex) O.DAL.row(k) = S.alpha.t();
	O.DH(k, 4) = S.s2;
	O.DH(k, 5) = S.rho_ab;
	O.DH(k, 6) = S.sig_ab;
	O.DH(k, 7) = S.sig_b;
	O.DH(k, 8) = S.rho_uv;
	O.DH(k, 9) = S.w_uv;
	O.DA.col(k) = S.a;
	O.DB.col(k) = S.b;
	if (D.nd > 0) {
		O.DBD.row(k) = arma::vectorise(S.bd).t();
		O.DMU.row(k) = S.mu.t();
		O.DRG.row(k) = S.rho_g.t();
		O.DSG.row(k) = S.sig_g.t();
		O.DPL(k, 0) = S.pool_b;
		O.DPL(k, 1) = S.pool_m;
		O.DPL(k, 2) = S.pool_tau;
	}
	if (D.pa >= 0) {
		O.DTH.slice(k) = S.th;
		O.DPA(k, 0) = S.rho_a;
		O.DPA(k, 1) = S.sig_a2;
	}
	if (D.dyn_uv && D.uvkind == 2) {
		O.DPI(k) = S.pi_snap;
		O.DDU.slice(k) = S.del_u;
		if (!D.sym) O.DDV.slice(k) = S.del_v;
	}
	if (D.dyn_ab) {
		O.DAt.slice(k) = S.Aeff;
		O.DBt.slice(k) = S.Beff;
	}
	if (O.ll_aug) {
		// in the order of the observed cells over (row, column, period), as lame() indexes its scores
		double c0 = -0.5 * std::log(2.0 * M_PI * S.s2), h = 0.5 / S.s2;
		size_t q = 0;
		for (int t = 0; t < T; t++) {
			if (D.dyn_rho) {
				c0 = -0.5 * std::log(2.0 * M_PI * S.s2t(t));
				h = 0.5 / S.s2t(t);
			}
			const double* Z = S.Z.slice(t).memptr();
			const double* EZ = W.EZ.slice(t).memptr();
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < nr; i++) {
					const size_t c = (size_t) j * nr + i;
					if (yc[c] < 0 || (!two && i == j) || (D.sym && i > j)) continue;
					const double d = Z[c] - EZ[c];
					O.LLA(k, q++) = c0 - h * d * d;
				}
		}
	}
	if (R1 > 0 && (!two || R2 > 0)) {
		if (D.dyn_uv) {
			for (int t = 0; t < T; t++) {
				O.DU.slice(k).cols(t * R1, (t + 1) * R1 - 1) = S.Ud.slice(t);
				O.DV.slice(k).cols(t * R2, (t + 1) * R2 - 1) = S.Vd.slice(t);
			}
		} else {
			O.DU.slice(k) = S.U;
			O.DV.slice(k) = S.V;
		}
		if (two) O.DG.slice(k) = S.G;
	}
	for (int t = 0; t < T; t++) {
		const mat& EZ = W.EZ.slice(t);
		O.loff_now = pois_off(D, t);
		if (D.dyn_rho) {
			O.rho_now = S.rhot(t);
			O.s2_now = S.s2t(t);
		}
		if (D.fam == 2) {
			O.ord_levels = O.ord_levels_t[t];
			O.ord_cum = O.ord_cum_t[t];
		}
		mat term;
		rep_mean_term(D, S, EZ, O, term, g);
		O.YPS3.slice(t) += term;
		if (O.gof) {
			mat& ym = O.ys_t[t];
			ym = O.ys;
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			for (size_t c = 0; c < D.ncell; c++) if (yc[c] < 0) ym[c] = NAN;
		}
	}
	// each period's replicate statistics on the call's threads (no random draws, own caches)
	if (O.gof)
		core_for(T, threads, [&](int t) {
			const vec st = two ? gof_two(O.ys_t[t], D.fam == 0, D.fam == 2, D.fam == 2 ? O.ord_levels_t[t][0] : 0.0) : gof_one(O.ys_t[t], O.gcache_t[t], D.sym);
			for (int q = 0; q < (int) st.n_elem; q++) O.GOF3(k, q, t) = st(q);
		});
}

// ordinal fits with data-induced cutpoints and a moving intercept: the likelihood is invariant
// to period shifts of z, so the intercept path is redrawn from its prior and z and the predictor
// move by the change (an exact translation)
template <class RNG> void ord_icpt_move(const cdata& D, const cprior& P, cstate& S, arma::cube& EZc, RNG& g) {
	const int T = D.T;
	vec d(T);
	if (D.dyn_b0) {
		S.sig_b = std::sqrt(rinvgamma(g, P.sb_shape, P.sb_scale));
		vec nb(T);
		nb(0) = P.b0_mean + std::sqrt(P.b0_var) * g.norm();
		for (int t = 1; t < T; t++) nb(t) = nb(t - 1) + S.sig_b * std::sqrt(D.gap[t - 1]) * g.norm();
		d = nb - S.b0;
		S.b0 = nb;
	} else {
		const int ip = D.dpos[0], gg = D.dgrp[ip];
		const mat Q = coef_path_prec(D, P, S, ip, S.rho_g(gg), S.sig_g(gg) * S.sig_g(gg));
		vec h(T, arma::fill::zeros);
		if (D.gkind[gg] == 1) h(0) = P.m0r(ip) / P.b0r(ip);
		vec x;
		draw_mvn(g, Q, h, x);
		d = x - coef_dev(D, S, ip);
		S.bd.row(ip) += d.t();
		for (int t = 0; t < T; t++) S.OFF.slice(t) += d(t);
	}
	for (int t = 0; t < T; t++) {
		S.Z.slice(t) += d(t);
		EZc.slice(t) += d(t);
	}
}

// a side with no observed cell in any period (emp_r, emp_c): its effect and position from their
// conditional prior, its cells moved with their mean so every residual is kept; observed means
// stay (under centring the other actors and the intercept compensate)
template <class RNG> void step_empty_sides(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads) {
	const int n = D.nr, T = D.T, R = D.R1;
	const double nn = n;
	const bool cen = P.center;
	icpt_form ic = icpt_shift_form(D, P, S);
	const size_t nce = D.emp_cells.size();
	std::vector<double> ez0(nce);
	const double* EZa = W.EZ.memptr();
	for (size_t k = 0; k < nce; k++) ez0[k] = EZa[D.emp_cells[k]];
	std::vector<int> act;
	if (D.rvar) act.push_back(0);
	if (D.cvar) act.push_back(1);
	// levels move when a shift can be carried by the intercept (centred) or freely (not centred)
	const bool lev = !act.empty() && (!cen || (D.dyn_ab ? ic.kind == 1 : ic.kind != 0));
	const mat Pab = lev ? inv_act(S.Sab, act) : mat(2, 2, arma::fill::zeros);
	const double kap = cen ? (nn - 1.0) / nn : 1.0, cf = cen ? 1.0 / nn : 0.0;
	// moving effects: the deviations' prior precision (T x T) and the intercept path's
	mat Qd, Qb;
	vec hb;
	if (lev && D.dyn_ab) {
		vec fv, qv;
		ab_trans(D, S.rho_ab, fv, qv);
		const double q = S.sig_ab * S.sig_ab;
		Qd.zeros(T, T);
		Qd(0, 0) = (1.0 - S.rho_ab * S.rho_ab) / q;
		for (int t = 1; t < T; t++) {
			const double w = 1.0 / (q * qv(t));
			Qd(t - 1, t - 1) += fv(t) * fv(t) * w;
			Qd(t, t) += w;
			Qd(t - 1, t) -= fv(t) * w;
			Qd(t, t - 1) -= fv(t) * w;
		}
		if (cen) {
			b0_walk_prior(D, P, S, Qb, hb);
		}
	}
	// static positions: the precision of (u_i, v_i) from its conditional; moving: the transitions
	mat Puv;
	if (R > 0 && !D.dyn_uv) {
		const mat Wm = arma::join_rows(S.U, S.V);
		Puv = rwish(g, inv_spd(mat(P.kappa0 * P.Suv0 + Wm.t() * Wm)), n + P.kappa0);
	}
	vec fa, qa;
	if (R > 0 && D.dyn_uv) ar_trans(D, S.rho_uv, S.w_uv, fa, qa);
	for (int side = 0; side < 2; side++) {
		const bool row = side == 0;
		const int m = row ? 0 : 1;
		for (int i : row ? D.emp_r : D.emp_c) {
			if (lev && (row ? D.rvar : D.cvar)) {
				vec& lv = row ? S.a : S.b;
				double lin = 0.0;
				for (int s = 0; s < 2; s++) {
					if (Pab(m, s) == 0.0) continue;
					const vec& ls = s == 0 ? S.a : S.b;
					lin += Pab(m, s) * (ls(i) - (cen ? arma::mean(ls) : 0.0));
				}
				if (!D.dyn_ab) {
					double a2 = Pab(m, m) * kap, a1 = lin;
					if (cen) {
						a1 += cf * ic.l;
						a2 += cf * cf * ic.q;
					}
					const double d = -a1 / a2 + g.norm() / std::sqrt(a2);
					if (cen) lv -= d / nn;
					lv(i) += d;
					if (cen) icpt_shift(D, S, ic, cf * d);
				} else {
					// x = (level shift, deviation shifts of every period)
					mat& dv = row ? S.da : S.db;
					mat H(T + 1, T + 1, arma::fill::zeros);
					vec l(T + 1, arma::fill::zeros);
					H(0, 0) = Pab(m, m) * kap;
					l(0) = lin;
					vec di = dv.row(i).t();
					if (cen) di -= arma::mean(dv, 0).t();
					H.submat(1, 1, T, T) = kap * Qd;
					l.subvec(1, T) = Qd * di;
					if (cen) {
						mat A(T, T + 1, arma::fill::zeros);
						A.col(0).fill(1.0 / nn);
						A.submat(0, 1, T - 1, T) = arma::eye(T, T) / nn;
						H += A.t() * Qb * A;
						l += A.t() * (Qb * S.b0 - hb);
					}
					H = 0.5 * (H + H.t());
					vec x;
					draw_mvn(g, H, vec(-l), x);
					if (cen) lv -= x(0) / nn;
					lv(i) += x(0);
					for (int t = 0; t < T; t++) {
						if (cen) {
							dv.col(t) -= x(t + 1) / nn;
							S.b0(t) += (x(0) + x(t + 1)) / nn;
						}
						dv(i, t) += x(t + 1);
					}
				}
			}
			if (R == 0) continue;
			if (!D.dyn_uv) {
				mat& Xs = row ? S.U : S.V;
				const mat& Os = row ? S.V : S.U;
				const arma::uvec is = row ? arma::regspace<arma::uvec>(0, R - 1) : arma::regspace<arma::uvec>(R, 2 * R - 1);
				const arma::uvec io = row ? arma::regspace<arma::uvec>(R, 2 * R - 1) : arma::regspace<arma::uvec>(0, R - 1);
				const mat Pc = Puv.submat(is, is);
				const vec h = -mat(Puv.submat(is, io)) * Os.row(i).t();
				vec x;
				draw_mvn(g, Pc, h, x);
				Xs.row(i) = x.t();
			} else {
				arma::cube& Xd = row ? S.Ud : S.Vd;
				const std::vector<mat> Lam(T, mat(R, R, arma::fill::zeros));
				const mat h(R, T, arma::fill::zeros);
				mat cur(R, T), path;
				for (int t = 0; t < T; t++) cur.col(t) = Xd.slice(t).row(i).t();
				bool ok;
				if (D.uvkind == 0) {
					ffbs_path(g, fa, qa, S.w_uv, Lam, h, path);
					ok = in_box(path, P.box);
					if (!ok) S.uv_rail_now = true;
				} else
					ok = kind_path(D, P, S, !row, i, fa, qa, S.w_uv, Lam, h, cur, path, g);
				if (ok)
					for (int t = 0; t < T; t++) Xd.slice(t).row(i) = path.col(t).t();
			}
		}
	}
	refresh_eff(D, S);
	arma::cube none;
	pass_pred(D, S, W, false, false, none, threads);
	double* Za = S.Z.memptr();
	EZa = W.EZ.memptr();
	for (size_t k = 0; k < nce; k++) Za[D.emp_cells[k]] += EZa[D.emp_cells[k]] - ez0[k];
}

template <class RNG> void sweep(const cdata& D, const cprior& P, cstate& S, cwork& W, RNG& g, int threads,
	arma::cube& UVPS) {
	const bool two = D.two;
	const bool want_s2 = D.fam == 0 || D.fam == 3;
	if (rho_coll_on(D) && W.sweep % rho_coll_every == 0) step_rho_coll(D, P, S, W, g, threads);
	const bool full = !W.lean;
	if (actor_on(D) && full && W.sweep % actor_every(D) == 0) step_actor_move(D, P, S, W, g, threads);
	if (!D.emp_cells.empty()) step_empty_sides(D, P, S, W, g, threads);
	switch (D.fam) {
		case 1: step_latent<1>(D, S, W, threads); break;
		case 2: step_latent<2>(D, S, W, threads); break;
		case 3: step_latent<3>(D, S, W, threads); break;
		default: step_latent<0>(D, S, W, threads);
	}
	W.z_fresh = false;
	if (want_s2) step_s2(D, P, S, W, g);
	if (D.dcor) step_rho(D, P, S, W, g);
	if (D.sym && D.dyn_ab)
		step_dyn_ab_sym(D, P, S, W, g);
	else if (D.sym)
		step_coef_sym(D, P, S, W, g);
	else if (D.dyn_ab && two)
		step_dyn_ab_two(D, P, S, W, g);
	else if (D.dyn_ab)
		step_dyn_ab(D, P, S, W, g);
	else if (two)
		step_coef_two(D, P, S, W, g);
	else
		step_coef_one(D, P, S, W, g);
	refresh_eff(D, S);
	// moving coefficients, then actor-specific slopes, each given the rest at the current state
	if (D.nd > 0) {
		pass_resid(D, S, W, threads);
		proj_moving(D, W, threads);
		step_beta_paths(D, P, S, W, g);
		refresh_off(D, S, threads);
	}
	if (D.pa >= 0) {
		pass_resid(D, S, W, threads);
		step_pa(D, S, W, g, threads);
		refresh_off(D, S, threads);
	}
	// the coefficients of row and column covariates along their ridges with the moving effects
	if (D.nrd > 0) step_cov_ridge(D, P, S, g);
	if (D.R1 > 0 && D.sym) {
		if (D.dyn_uv) {
			step_pos_dyn_sym(D, P, S, W, g, threads);
			if (S.uv_rail_now) S.uv_rail += 1;
			S.uv_rail_now = false;
			step_uv_lcarry_sym(D, P, S, W, g);
			step_uv_hyper_sym(D, P, S, g);
			if (D.uvkind == 2 && D.T > 1) step_snap_flip(D, P, S, g);
			if (P.gauge_moves && D.T > 1) {
				step_uv_split_dyn_sym(D, P, S, g);
				step_tail_gauge_sym(D, S, g);
			}
		} else
			step_pos_sym(D, P, S, W, g, threads);
	} else if (D.R1 > 0) {
		if (D.dyn_uv) {
			if (two)
				step_pos_dyn_two(D, P, S, W, g, threads);
			else
				step_pos_dyn_one(D, P, S, W, g, threads);
			if (S.uv_rail_now) S.uv_rail += 1;
			S.uv_rail_now = false;
			step_uv_hyper(D, P, S, g);
			if (D.uvkind == 2 && D.T > 1) step_snap_flip(D, P, S, g);
			if (full) {
				step_uv_nc(D, P, S, W, g, threads);
				step_uv_size_path(D, P, S, W, g, threads);
				step_joint_hmc(D, P, S, W, g, threads);
			}
			if (P.gauge_moves && D.T > 1) {
				if (!two && full) step_uv_split_dyn(D, P, S, g);
				step_tail_gauge(D, P, S, g);
			}
			if (two) {
				step_bip_scale(D, P, S, g);
				// gauge of the paths, matching the class of the size and path steps
				if (size_on(D)) step_uv_g_scale(D, P, S, g);
			}
		} else if (two) {
			step_pos_two(D, P, S, W, g);
			step_uv_g_scale(D, P, S, g);
		} else {
			step_pos_one(D, P, S, W, g, threads);
			if (P.uv_gauge_static) step_uv_gauge_static(P, S, g);
		}
	}
	step_var(D, P, S, W, g);
	if (D.dyn_ab) step_dyn_ab_hyper(D, P, S, g);
	if (D.nd > 0) step_beta_hyper(D, P, S, g);
	if (D.pa >= 0) step_pa_hyper(D, P, S, g);
	refresh_eff(D, S);
	pass_pred(D, S, W, P.rasab && D.fam == 1 && !two && !D.sym, false, UVPS, threads);
	if (P.scale_every > 0 && scale_on(D) && W.sweep % P.scale_every == 0) {
		const double moved_before = W.sc_moved;
		step_scale(D, P, S, W, g, threads);
		refresh_eff(D, S);
		if (W.sc_moved > moved_before) pass_pred(D, S, W, false, false, UVPS, threads);
	}
	// family moves after the predictor pass; each keeps W.EZ current, then the effect totals follow
	if (D.fam == 2 && W.F.ord_every > 0 && W.sweep % W.F.ord_every == 0) {
		W.F.ord_visits += 1;
		ord_moves(D, P, S, W.EZ, W.UVm, g, D.orbit_ok, W.F.ord_affine, W.F.ord_loc, W.F.ord_moved);
		if (W.F.ord_loc && (D.dyn_b0 || D.dyn_icpt)) ord_icpt_move(D, P, S, W.EZ, g);
		refresh_eff(D, S);
	}
	if (D.fam == 3) {
		pois_var_move(D, P, S, W.EZ, W.F, g, threads);
		if (D.sym)
			pois_level_move_sym(D, P, S, W.EZ, W.F, g, threads);
		else
			pois_level_move(D, P, S, W.EZ, W.F, g, threads);
		pois_coef_move(D, P, S, W.EZ, W.F, g, threads);
		if (D.dyn_ab) {
			pois_dev_move(D, P, S, W.EZ, W.F, g, threads);
			pois_dsc_move(D, P, S, W.EZ, W.F, g, threads);
		}
		refresh_eff(D, S);
	}
}

} // namespace

// seconds on the monotonic clock (unaffected by system time changes); lame()'s max_seconds uses it
// [[Rcpp::export(name = ".lame_monotonic_seconds", rng = false)]]
double lame_monotonic_seconds() {
	return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}

// entry point of the core: data, priors and start in; stored draws, sums, GOF and last state out;
// runs in blocks of ctl$block_seconds, checking interrupts and calling ctl$progress (FALSE stops)
// [[Rcpp::export(name = ".ame_core_run")]]
Rcpp::List ame_core_run(Rcpp::List dat, Rcpp::List prior, Rcpp::List init, Rcpp::List ctl) {
	cdata D;
	parse_data(dat, D);
	cprior P;
	parse_prior(prior, P);
	setup_ridges(D, P.center, (D.dyn_ab ? P.iV0x : P.iVs).n_rows);
	// the scale orbits carry the moving coefficients only when every prior mean is zero
	for (int m = 0; m < D.nd; m++)
		if (D.gkind[D.dgrp[m]] == 1 && P.m0r(m) != 0.0) D.orbit_ok = false;
	if (D.dyn_b0 && P.b0_mean != 0.0) D.orbit_ok = false;
	cstate S;
	parse_init(init, D, S);
	const bool panel = list_or<bool>(ctl, "panel", false);
	if (!panel && (D.T != 1 || D.dyn_ab || D.dyn_uv)) Rcpp::stop("the stored output of ame() covers one period with fixed terms");
	const int burn = Rcpp::as<int>(ctl["burn"]), nscan = Rcpp::as<int>(ctl["nscan"]);
	const int threads = Rcpp::as<int>(ctl["threads"]);
	// the worker threads of this call (core_pool.h), joined when the call returns
	core_pool_scope pool_scope(threads);
	// ctl$geweke: 1 redraws the data after every sweep (joint-distribution test);
	// 2 also takes the joint step every sweep
	const int geweke_mode = list_or<int>(ctl, "geweke", 0);
	const bool geweke = geweke_mode > 0;
	const double block_seconds = Rcpp::as<double>(ctl["block_seconds"]);
	// seconds r spends on each stored draw after the run (lame()'s pointwise log-likelihood): a block ends
	// when its sweeps and that later work together reach block_seconds
	const double store_seconds = list_or<double>(ctl, "store_seconds", 0.0);
	int stored_in_block = 0;
	Rcpp::RObject progress = ctl["progress"];
	const bool progress_state = list_or<bool>(ctl, "progress_state", false);
	const int total = burn + nscan;
	cwork W;
	setup_cwork(D, W, Rcpp::as<int>(ctl["blocks"]));
	W.burn = burn;
	W.lean = list_or<bool>(ctl, "lean", false) && lean_on(D);
	W.hmc_each = geweke_mode == 2;
	if (D.fam == 2) {
		// explicit cutpoints: the ordinal orbit carries them; the affine and location moves are off
		if (D.ord_ex) W.F.ord_affine = W.F.ord_loc = false;
		ord_build(D, W.F);
		W.F.cat_count.assign(D.T, std::vector<int>());
		for (int t = 0; t < D.T; t++)
			for (const auto& cl : W.F.cat_cells[t]) W.F.cat_count[t].push_back((int) cl.size());
	}
	if (prior.containsElementNamed("ord_every")) W.F.ord_every = Rcpp::as<int>(prior["ord_every"]);
	if (D.fam == 3) {
		pois_ylogy_build(D, W.F);
		pois_cache_fill(D, S, W.F);
	}
	const int nr = D.nr, nc = D.nc, p = D.p, R1 = D.R1, R2 = D.R2;
	// storage
	cstore O;
	{
		Rcpp::IntegerVector at = ctl["store_at"];
		for (int s : at) if (s >= 1 && s <= total) O.at.push_back(s);
		std::sort(O.at.begin(), O.at.end());
		O.at.erase(std::unique(O.at.begin(), O.at.end()), O.at.end());
		O.nkeep = (int) O.at.size();
	}
	O.icpt = Rcpp::as<bool>(ctl["intercept"]);
	O.center_rep = Rcpp::as<bool>(ctl["center_rep"]);
	O.uv_mean = list_or<bool>(ctl, "uv_mean", false);
	O.gof = Rcpp::as<bool>(ctl["gof"]);
	O.sum_a = Rcpp::as<bool>(ctl["sum_a"]);
	O.sum_b = Rcpp::as<bool>(ctl["sum_b"]);
	O.chain_a = Rcpp::as<bool>(ctl["chain_a"]);
	O.chain_b = Rcpp::as<bool>(ctl["chain_b"]);
	O.chain_g = D.two;
	O.save_a = Rcpp::as<bool>(ctl["save_a"]);
	O.save_b = Rcpp::as<bool>(ctl["save_b"]);
	O.save_uv = Rcpp::as<bool>(ctl["save_uv"]);
	O.thin_ab = std::max(1, Rcpp::as<int>(ctl["thin_ab"]));
	O.thin_uv = std::max(1, Rcpp::as<int>(ctl["thin_uv"]));
	O.n_rep = std::max(1, Rcpp::as<int>(ctl["n_rep"]));
	if (D.ord_ex) {
		O.ex_levels = Rcpp::as<std::vector<double>>(ctl["ord_ex_levels"]);
		if (O.ex_levels.size() != S.alpha.n_elem + 1) Rcpp::stop("explicit cutpoints: one level per category");
	}
	if (D.fam == 2) {
		if (panel) {
			Rcpp::List lv = ctl["ord_levels"], cu = ctl["ord_cum"];
			for (int t = 0; t < D.T; t++) {
				O.ord_levels_t.push_back(Rcpp::as<std::vector<double>>(lv[t]));
				O.ord_cum_t.push_back(Rcpp::as<std::vector<double>>(cu[t]));
				if (O.ord_levels_t[t].empty() || O.ord_cum_t[t].size() != O.ord_levels_t[t].size())
					Rcpp::stop("ordinal replicate: a period carries no category levels");
			}
		} else {
			O.ord_levels = Rcpp::as<std::vector<double>>(ctl["ord_levels"]);
			O.ord_cum = Rcpp::as<std::vector<double>>(ctl["ord_cum"]);
			if (O.ord_levels.empty() || O.ord_cum.size() != O.ord_levels.size())
				Rcpp::stop("ordinal replicate: the network carries no category levels");
		}
	}
	if (ctl.containsElementNamed("tie_r")) {
		O.tie_r = Rcpp::as<std::vector<int>>(ctl["tie_r"]);
		O.tie_c = Rcpp::as<std::vector<int>>(ctl["tie_c"]);
	}
	if (panel) {
		O.gcache_t.assign(D.T, gof_cache());
		O.ys_t.assign(D.T, mat());
		O.YPS3.zeros(nr, nc, D.T);
	}
	const bool uv = D.two ? (R1 > 0 && R2 > 0) : R1 > 0;
	const int ncs = (Rcpp::as<bool>(ctl["chain"]) ? 1 : 0) * ((O.chain_a ? 2 : 0) + (O.chain_b ? 2 : 0) + (uv ? 2 + (O.chain_g ? 1 : 0) : 0));
	O.ll_aug = list_or<bool>(ctl, "ll_aug", false);
	size_t nobs = 0;
	if (O.ll_aug) {
		for (int t = 0; t < D.T; t++)
			for (int j = 0; j < D.nc; j++)
				for (int i = 0; i < D.nr; i++)
					if (D.yc[(size_t) t * D.ncell + (size_t) j * D.nr + i] >= 0 && (D.two || i != j) && !(D.sym && i > j)) nobs++;
	}
	if (O.gof && ctl.containsElementNamed("custom_gof") && !Rf_isNull(ctl["custom_gof"])) {
		O.cg = ctl["custom_gof"];
		O.ncg = Rcpp::as<int>(ctl["n_custom_gof"]);
	}
	// the per-draw stores start small and grow as draws arrive, holding memory only for stored draws
	auto size_store = [&](int nk) {
		O.cap = nk;
		O.DAL.resize(D.ord_ex ? nk : 0, D.ord_ex ? S.alpha.n_elem : 0);
		if (panel) {
			const int T = D.T;
			O.DBETA.resize(nk, p);
			O.DB0.resize(D.dyn_ab ? nk : 0, T);
			O.DH.resize(nk, 10);
			O.DRHO.resize(D.dyn_rho ? nk : 0, T);
			O.DS2.resize(D.dyn_rho ? nk : 0, T);
			O.DA.resize(nr, nk);
			O.DB.resize(nc, nk);
			if (D.dyn_ab) {
				O.DAt.resize(nr, T, nk);
				O.DBt.resize(nc, T, nk);
			}
			if (uv) {
				O.DU.resize(nr, D.dyn_uv ? R1 * T : R1, nk);
				O.DV.resize(nc, D.dyn_uv ? R2 * T : R2, nk);
				if (D.two) O.DG.resize(R1, R2, nk);
				if (D.sym) O.DL.resize(nk, R1);
			}
			O.GOF3.resize(O.gof ? nk : 0, D.two ? 3 : 5, T);
			if (D.nd > 0) {
				O.DBD.resize(nk, D.nd * T);
				O.DMU.resize(nk, D.nd);
				O.DRG.resize(nk, D.ng);
				O.DSG.resize(nk, D.ng);
				O.DPL.resize(nk, 3);
			}
			if (D.pa >= 0) {
				O.DTH.resize(D.npa, T, nk);
				O.DPA.resize(nk, 2);
			}
			if (D.dyn_uv && D.uvkind == 2) {
				O.DPI.resize(nk);
				O.DDU.resize(nr, T, nk);
				if (!D.sym) O.DDV.resize(nc, T, nk);
			}
		}
		O.BETA.resize(nk, p);
		if (O.uv_mean) O.UVM.resize(nk);
		O.VC.resize(nk, 5);
		O.GOF.resize(O.gof ? nk : 0, D.two ? 3 : 5);
		if (O.ll_aug) O.LLA.resize(nk, nobs);
		if (O.ncg > 0) O.CG.resize(nk, O.ncg);
		O.CH.resize(nk, ncs);
		if (O.save_a) O.Asamp.resize(nr, (int) std::ceil((double) nk / O.thin_ab));
		if (O.save_b) O.Bsamp.resize(nc, (int) std::ceil((double) nk / O.thin_ab));
		if (O.save_uv && uv) {
			const int m = (int) std::ceil((double) nk / O.thin_uv);
			O.Usamp.resize(nr, R1, m);
			O.Vsamp.resize(nc, R2, m);
			if (D.two) O.Gsamp.resize(R1, R2, m);
		}
	};
	size_store(std::min(O.nkeep, 64));
	O.APS.zeros(nr);
	O.APS2.zeros(nr);
	O.BPS.zeros(nc);
	O.BPS2.zeros(nc);
	O.UVPS.zeros(nr, nc);
	O.YPS.zeros(nr, nc);
	arma::cube UVPS0(nr, nc, 1, arma::fill::zeros);
	pass_pred(D, S, W, false, false, UVPS0, threads);
	xo_rng g;
	{
		uint64_t hi = (uint64_t) (unif_rand() * 4294967296.0), lo = (uint64_t) (unif_rand() * 4294967296.0);
		g.seed((hi << 32) ^ lo ^ 0x5851f42d4c957f2dULL);
	}
	clk::time_point t_block = clk::now();
	int done = 0;
	bool interrupted = false, stopped = false;
	double nonfinite = 0;
	// the current state as r reads it (the last state, and the state handed to progress)
	auto state_list = [&]() {
		vec bet = S.beta;
		tie_nodes(O, bet);
		Rcpp::List fin = Rcpp::List::create(Rcpp::Named("Z") = mat(S.Z.slice(0)), Rcpp::Named("beta") = bet,
			Rcpp::Named("a") = S.a, Rcpp::Named("b") = S.b, Rcpp::Named("U") = S.U, Rcpp::Named("V") = S.V,
			Rcpp::Named("G") = S.G, Rcpp::Named("rho") = S.rho, Rcpp::Named("s2") = S.s2, Rcpp::Named("Sab") = S.Sab);
		if (D.sym) fin["L"] = S.L;
		if (D.ord_ex) {
			fin["alpha"] = S.alpha;
			fin["tau_prop"] = S.tau_prop;
		}
		if (panel) {
			fin["Z"] = S.Z;
			fin["b0"] = S.b0;
			fin["da"] = S.da;
			fin["db"] = S.db;
			fin["Ud"] = D.dyn_uv ? S.Ud : arma::cube();
			fin["Vd"] = D.dyn_uv ? S.Vd : arma::cube();
			fin["rho_ab"] = S.rho_ab;
			fin["sig_ab"] = S.sig_ab;
			fin["sig_b"] = S.sig_b;
			fin["rho_uv"] = S.rho_uv;
			fin["w_uv"] = S.w_uv;
			if (D.dyn_rho) {
				fin["rho"] = S.rhot;
				fin["s2"] = S.s2t;
			}
			if (D.nd > 0) {
				fin["bd"] = S.bd;
				fin["mu"] = S.mu;
				fin["rho_g"] = S.rho_g;
				fin["sig_g"] = S.sig_g;
				fin["pool"] = Rcpp::NumericVector::create(S.pool_b, S.pool_m, S.pool_tau);
			}
			if (D.pa >= 0) {
				fin["th"] = S.th;
				fin["rho_a"] = S.rho_a;
				fin["sig_a2"] = S.sig_a2;
			}
			if (D.dyn_uv && D.uvkind == 1) {
				fin["lam_u"] = S.lam_u;
				fin["lam_v"] = S.lam_v;
			}
			if (D.dyn_uv && D.uvkind == 2) {
				fin["del_u"] = S.del_u;
				fin["del_v"] = S.del_v;
				fin["pi_snap"] = S.pi_snap;
			}
		}
		return fin;
	};
	// the stored output so far (at a save point) or at the end of the run
	auto make_out = [&]() {
		const int nk = O.k;
		Rcpp::List out = Rcpp::List::create(
			Rcpp::Named("BETA") = O.BETA.head_rows(nk), Rcpp::Named("VC") = O.VC.head_rows(nk),
			Rcpp::Named("GOF") = O.gof ? mat(O.GOF.head_rows(nk)) : mat(), Rcpp::Named("chain") = O.CH.head_rows(nk),
			Rcpp::Named("APS") = O.APS, Rcpp::Named("APS2") = O.APS2, Rcpp::Named("BPS") = O.BPS, Rcpp::Named("BPS2") = O.BPS2,
			Rcpp::Named("UVPS") = O.UVPS, Rcpp::Named("YPS") = O.YPS, Rcpp::Named("n_stored") = nk,
			Rcpp::Named("a_samples") = O.save_a ? Rcpp::wrap(mat(O.Asamp.head_cols(std::min(O.kab, (int) O.Asamp.n_cols)))) : R_NilValue,
			Rcpp::Named("b_samples") = O.save_b ? Rcpp::wrap(mat(O.Bsamp.head_cols(std::min(O.kab, (int) O.Bsamp.n_cols)))) : R_NilValue,
			Rcpp::Named("U_samples") = (O.save_uv && uv) ? Rcpp::wrap(arma::cube(O.Usamp.head_slices(O.kuv))) : R_NilValue,
			Rcpp::Named("V_samples") = (O.save_uv && uv) ? Rcpp::wrap(arma::cube(O.Vsamp.head_slices(O.kuv))) : R_NilValue,
			Rcpp::Named("G_samples") = (O.save_uv && uv && D.two) ? Rcpp::wrap(arma::cube(O.Gsamp.head_slices(O.kuv))) : R_NilValue,
			Rcpp::Named("sweeps") = done, Rcpp::Named("interrupted") = interrupted, Rcpp::Named("stopped") = stopped,
			Rcpp::Named("health") = Rcpp::NumericVector::create(Rcpp::Named("nonfinite_state") = nonfinite));
		if (O.ncg > 0) out["GOF_custom"] = mat(O.CG.head_rows(nk));
		if (D.ord_ex) out["ALPHA"] = mat(O.DAL.head_rows(nk));
		if (O.uv_mean) out["UV_MEAN"] = vec(O.UVM.head(nk));
		out["moves"] = Rcpp::NumericVector::create(Rcpp::Named("scale_visits") = W.sc_visits, Rcpp::Named("scale_evals") = W.sc_evals,
			Rcpp::Named("scale_moved") = W.sc_moved, Rcpp::Named("ord_visits") = W.F.ord_visits, Rcpp::Named("ord_moved") = W.F.ord_moved,
			Rcpp::Named("cap_draws") = S.cap_draws, Rcpp::Named("cap_hits") = S.cap_hits, Rcpp::Named("uv_rail") = S.uv_rail,
			Rcpp::Named("g_rail") = S.g_rail, Rcpp::Named("split_visits") = S.split_visits, Rcpp::Named("split_moved") = S.split_moved);
		out["final"] = state_list();
		out["lean"] = W.lean;
		if (panel) {
			const int nk2 = O.k;
			out["panel"] = Rcpp::List::create(Rcpp::Named("beta") = O.DBETA.head_rows(nk2),
				Rcpp::Named("b0") = D.dyn_ab ? mat(O.DB0.head_rows(nk2)) : mat(),
				Rcpp::Named("hyper") = O.DH.head_rows(nk2), Rcpp::Named("a") = O.DA.head_cols(nk2), Rcpp::Named("b") = O.DB.head_cols(nk2),
				Rcpp::Named("a_t") = D.dyn_ab ? arma::cube(O.DAt.head_slices(nk2)) : arma::cube(),
				Rcpp::Named("b_t") = D.dyn_ab ? arma::cube(O.DBt.head_slices(nk2)) : arma::cube(),
				Rcpp::Named("U") = O.DU.n_slices ? arma::cube(O.DU.head_slices(nk2)) : arma::cube(),
				Rcpp::Named("V") = O.DV.n_slices ? arma::cube(O.DV.head_slices(nk2)) : arma::cube(),
				Rcpp::Named("G") = O.DG.n_slices ? arma::cube(O.DG.head_slices(nk2)) : arma::cube(),
				Rcpp::Named("YPS") = O.YPS3, Rcpp::Named("GOF") = (O.gof && nk2 > 0) ? arma::cube(O.GOF3.rows(0, nk2 - 1)) : arma::cube());
			if (O.ll_aug || D.sym || D.has_off || (D.dyn_uv && D.uvkind == 2)) {
				Rcpp::List pn = out["panel"];
				if (O.ll_aug) pn["ll_aug"] = mat(O.LLA.head_rows(nk2));
				if (D.sym) pn["L"] = O.DL.n_rows ? mat(O.DL.head_rows(nk2)) : mat();
				if (D.nd > 0) {
					pn["bd"] = mat(O.DBD.head_rows(nk2));
					pn["mu"] = mat(O.DMU.head_rows(nk2));
					pn["rho_g"] = mat(O.DRG.head_rows(nk2));
					pn["sig_g"] = mat(O.DSG.head_rows(nk2));
					pn["pool"] = mat(O.DPL.head_rows(nk2));
				}
				if (D.pa >= 0) {
					pn["th"] = arma::cube(O.DTH.head_slices(nk2));
					pn["pa"] = mat(O.DPA.head_rows(nk2));
				}
				if (D.dyn_uv && D.uvkind == 2) {
					pn["pi_snap"] = vec(O.DPI.head(nk2));
					pn["del_u"] = arma::cube(O.DDU.head_slices(nk2));
					pn["del_v"] = D.sym ? arma::cube(O.DDU.head_slices(nk2)) : arma::cube(O.DDV.head_slices(nk2));
				}
				out["panel"] = pn;
			}
			if (D.dyn_rho) {
				Rcpp::List pn = out["panel"];
				pn["rhot"] = mat(O.DRHO.head_rows(nk2));
				pn["s2t"] = mat(O.DS2.head_rows(nk2));
				out["panel"] = pn;
			}
		}
		return out;
	};
	// ctl$save (a function of the stored output so far) is called after the sweeps in ctl$save_at
	Rcpp::RObject save_fn = ctl.containsElementNamed("save") ? Rcpp::RObject(ctl["save"]) : Rcpp::RObject(R_NilValue);
	std::vector<int> save_at;
	size_t save_next = 0;
	if (!Rf_isNull(save_fn) && ctl.containsElementNamed("save_at")) {
		Rcpp::IntegerVector sa = ctl["save_at"];
		for (int s : sa) if (s >= 1 && s <= total) save_at.push_back(s);
		std::sort(save_at.begin(), save_at.end());
	}
	for (int s = 1; s <= total; s++) {
		W.sweep = s;
		sweep(D, P, S, W, g, threads, UVPS0);
		if (geweke) {
			redraw_data(D, S, W, g);
			if (D.fam == 3) pois_cache_fill(D, S, W.F);
		}
		if (!(std::isfinite(S.s2) && std::isfinite(S.rho) && S.beta.is_finite() && S.a.is_finite() && S.b.is_finite() &&
				S.U.is_finite() && S.V.is_finite() && (!D.dyn_ab || (S.b0.is_finite() && S.Aeff.is_finite() && S.Beff.is_finite())) &&
				(!D.dyn_uv || (S.Ud.is_finite() && S.Vd.is_finite())) && (!D.sym || S.L.is_finite()) &&
				(D.nd == 0 || S.bd.is_finite()) && (D.pa < 0 || S.th.is_finite()))) nonfinite += 1.0;
		if (O.at_next < O.at.size() && O.at[O.at_next] == s) {
			O.at_next++;
			if (O.k >= O.cap) size_store(std::min(O.nkeep, std::max(64, 2 * O.cap)));
			if (panel)
				store_draw_panel(D, S, W, O, g, threads);
			else
				store_draw(D, S, W, O, g);
			stored_in_block++;
			if (O.interrupted) {
				interrupted = true;
				break;
			}
		}
		done = s;
		bool save_now = false;
		while (save_next < save_at.size() && save_at[save_next] <= s) { save_now = save_now || save_at[save_next] == s; save_next++; }
		if (save_now) {
			Rcpp::List o = make_out();
			Rcpp::Shield<SEXP> call(Rf_lang2(save_fn, o));
			lame_r::call_guarded(call, interrupted);
			if (interrupted) break;
		}
		if (secs(t_block, clk::now()) + store_seconds * stored_in_block >= block_seconds && s < total) {
			t_block = clk::now();
			stored_in_block = 0;
			if (lame_r::user_interrupt()) {
				interrupted = true;
				break;
			}
			if (!Rf_isNull(progress)) {
				Rcpp::RObject si = Rcpp::wrap(s);
				Rcpp::RObject st = progress_state ? Rcpp::RObject(state_list()) : Rcpp::RObject(R_NilValue);
				Rcpp::Shield<SEXP> call(progress_state ? Rf_lang3(progress, si, st) : Rf_lang2(progress, si));
				Rcpp::RObject r = lame_r::call_guarded(call, interrupted);
				if (interrupted) break;
				if (Rf_isLogical(r) && !Rcpp::as<bool>(r)) {
					stopped = true;
					break;
				}
			}
		}
	}
	return make_out();
}
