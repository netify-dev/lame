// ordinal and poisson latent layers, included inside the anonymous namespace of ame_core.cpp
// ordinal: rank likelihood per period (s2 = 1), each category truncated by its neighbours
// poisson: gaussian latent layer, observed cells by independence Metropolis-Hastings

#ifndef LAME_AME_CORE_FAMILIES_H
#define LAME_AME_CORE_FAMILIES_H

struct fwork {
	// ordinal: cells per period and category (index within the slice), upper triangle first
	std::vector<std::vector<std::vector<int>>> cat_cells;
	std::vector<std::vector<int>> miss_cells;
	std::vector<std::vector<int>> cat_count;          // cells per category in the data (joint-distribution test)
	std::vector<double> cmin, cmax;                   // per period and category, flattened with off
	std::vector<int> off;
	std::vector<int> perm;
	// ordinal added moves (ord_moves): every k sweeps (0: off), and which parts
	int ord_every = 0;
	bool ord_affine = true, ord_loc = true;
	double ord_visits = 0, ord_moved = 0;
	// explicit cutpoints: visits and acceptances of the cutpoint step in the current tuning window
	double al_win_n = 0, al_win_acc = 0;
	// directed fits with dcor: observed off-diagonal cells of each code (index t * ncell + cell)
	std::vector<std::vector<size_t>> ex_cells;
	// poisson level and intercept translations (pois_level_move): work space
	std::vector<double> ex;
	// exp(z + log exposure) of each observed cell (index t * ncell + cell), kept by every latent step,
	// and y log y of the counts (0.5 log 0.5 for a zero count) for the pois_imh proposal
	std::vector<double> exz;
	std::vector<double> ylogy;
};

// ordinal

// cell lists from the category codes in D.yv (0-based per period, -1 missing)
// the one-mode diagonal counts as missing; the number of categories per period from the codes
inline void ord_build(const cdata& D, fwork& F) {
	const int nr = D.nr;
	F.cat_cells.assign(D.T, std::vector<std::vector<int>>());
	F.miss_cells.assign(D.T, std::vector<int>());
	F.off.assign(D.T + 1, 0);
	for (int t = 0; t < D.T; t++) {
		const int* yv = D.yv.data() + (size_t) t * D.ncell;
		int K = 0;
		for (size_t c = 0; c < D.ncell; c++) K = std::max(K, yv[c] + 1);
		F.cat_cells[t].assign(K, std::vector<int>());
		if (D.sym) {
			// symmetric: one latent value per pair in its upper cell, mirrored; category from either cell
			const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
			for (int j = 0; j < nr; j++)
				for (int i = 0; i < j; i++) {
					const size_t c = (size_t) j * nr + i, ct = (size_t) i * nr + j;
					if (pair_y(yc, c, ct) < 0)
						F.miss_cells[t].push_back((int) c);
					else
						F.cat_cells[t][pair_v(yc, yv, c, ct)].push_back((int) c);
				}
			F.off[t + 1] = F.off[t] + K;
			continue;
		}
		for (int pass = 0; pass < 2; pass++)
			for (size_t c = 0; c < D.ncell; c++) {
				const int i = (int) (c % nr), j = (int) (c / nr);
				if (!D.two && i == j) continue;
				// one-mode: upper triangle (i < j) in the first pass, lower in the second; two-mode: one pass
				if (!D.two && ((pass == 0) != (i < j))) continue;
				if (D.two && pass == 1) continue;
				if (yv[c] < 0)
					F.miss_cells[t].push_back((int) c);
				else
					F.cat_cells[t][yv[c]].push_back((int) c);
			}
		F.off[t + 1] = F.off[t] + K;
	}
	F.cmin.assign(F.off[D.T], 0.0);
	F.cmax.assign(F.off[D.T], 0.0);
}

// one sweep over the observed and missing cells of every period
template <class RNG> void ord_draw(const cdata& D, cstate& S, const arma::cube& EZc, fwork& F, RNG& g) {
	const int nr = D.nr;
	const bool one = !D.two;
	const double rho = one ? S.rho : 0.0;
	const double sz = std::sqrt(1.0 - rho * rho);
	for (int t = 0; t < D.T; t++) {
		double* Z = S.Z.slice(t).memptr();
		const double* EZ = EZc.slice(t).memptr();
		const int K = (int) F.cat_cells[t].size();
		double* cmin = F.cmin.data() + F.off[t];
		double* cmax = F.cmax.data() + F.off[t];
		for (int k = 0; k < K; k++) {
			double lo = inf_d, hi = -inf_d;
			for (int c : F.cat_cells[t][k]) {
				lo = std::min(lo, Z[c]);
				hi = std::max(hi, Z[c]);
			}
			cmin[k] = lo;
			cmax[k] = hi;
		}
		// visit order: the missing group (code K) and the categories, a random permutation
		F.perm.resize(K + 1);
		for (int k = 0; k <= K; k++) F.perm[k] = k;
		for (int k = K; k > 0; k--) {
			int j = (int) std::floor(g.unif() * (k + 1));
			if (j > k) j = k;
			std::swap(F.perm[k], F.perm[j]);
		}
		for (int q = 0; q <= K; q++) {
			const int k = F.perm[q];
			const bool miss = k == K;
			const std::vector<int>& cells = miss ? F.miss_cells[t] : F.cat_cells[t][k];
			if (cells.empty()) continue;
			// empty categories have no cells (codes are consecutive within a period), so the neighbours bound
			const double lo = (miss || k == 0) ? -inf_d : cmax[k - 1];
			const double hi = (miss || k == K - 1) ? inf_d : cmin[k + 1];
			double nlo = inf_d, nhi = -inf_d;
			for (int c : cells) {
				double m = EZ[c];
				if (one && !D.sym) {
					const int i = c % nr, j = c / nr;
					const size_t ct = (size_t) i * nr + j;
					m += rho * (Z[ct] - EZ[ct]);
				}
				double z;
				if (miss)
					z = m + sz * g.norm();
				else
					z = m + sz * rtn_two(g, (lo - m) / sz, (hi - m) / sz);
				Z[c] = z;
				if (D.sym) Z[(size_t) (c % nr) * nr + c / nr] = z;
				nlo = std::min(nlo, z);
				nhi = std::max(nhi, z);
			}
			if (!miss) {
				cmin[k] = nlo;
				cmax[k] = nhi;
			}
		}
	}
}

// explicit cutpoints (ordinal_cutpoints = "explicit"): alpha(0) = 0 is the anchor, s2 = 1
// category k (0-based, shared by all periods) lies in (alpha(k - 1), alpha(k)), ends unbounded

inline double ex_lo(const cstate& S, int k) { return k == 0 ? -inf_d : S.alpha(k - 1); }
inline double ex_hi(const cstate& S, int k) { return k >= (int) S.alpha.n_elem ? inf_d : S.alpha(k); }

// latent draw of every cell given the cutpoints, missing cells from their gaussian conditional;
// directed cells given the partner through rho (dcor); the diagonal is left to the latent pass
template <class RNG> void ord_draw_ex(const cdata& D, cstate& S, const arma::cube& EZc, RNG& g) {
	const int nr = D.nr, nc = D.nc;
	const double rho = (!D.sym && D.dcor) ? S.rho : 0.0;
	const double sz = std::sqrt(1.0 - rho * rho);
	for (int t = 0; t < D.T; t++) {
		double* Z = S.Z.slice(t).memptr();
		const double* EZ = EZc.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		const int* yv = D.yv.data() + (size_t) t * D.ncell;
		if (D.sym) {
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < j; i++) {
					const size_t c = (size_t) j * nr + i, ct = (size_t) i * nr + j;
					const double m = EZ[c];
					double z;
					if (pair_y(yc, c, ct) < 0)
						z = m + g.norm();
					else {
						const int k = pair_v(yc, yv, c, ct);
						z = m + rtn_two(g, ex_lo(S, k) - m, ex_hi(S, k) - m);
					}
					Z[c] = Z[ct] = z;
				}
			continue;
		}
		for (int j = 0; j < nc; j++)
			for (int i = 0; i < nr; i++) {
				if (i == j) continue;
				const size_t c = (size_t) j * nr + i, ct = (size_t) i * nr + j;
				const double m = EZ[c] + rho * (Z[ct] - EZ[ct]);
				const int k = yv[c];
				Z[c] = k < 0 ? m + sz * g.norm() : m + sz * rtn_two(g, (ex_lo(S, k) - m) / sz, (ex_hi(S, k) - m) / sz);
			}
	}
}

// log(Phi(hi) - Phi(lo)) without cancellation; a short interval by its midpoint expansion
inline double log_phi_diff(double hi, double lo) {
	if (!(hi > lo)) return -inf_d;
	if (lo == -inf_d && hi == inf_d) return 0.0;
	if (lo == -inf_d) return R::pnorm(hi, 0.0, 1.0, 1, 1);
	if (hi == inf_d) return R::pnorm(lo, 0.0, 1.0, 0, 1);
	const double w = hi - lo, mid = 0.5 * hi + 0.5 * lo;
	if (w <= 1e-3 && std::fabs(mid * w) <= 1e-2)
		return -0.5 * mid * mid - 0.918938533204672742 + std::log(w) + std::log1p(w * w * (mid * mid - 1.0) / 24.0);
	if (mid <= 0.0) {
		const double a = R::pnorm(hi, 0.0, 1.0, 1, 1), b = R::pnorm(lo, 0.0, 1.0, 1, 1);
		return a + std::log(-std::expm1(b - a));
	}
	const double a = R::pnorm(hi, 0.0, 1.0, 0, 1), b = R::pnorm(lo, 0.0, 1.0, 0, 1);
	return b + std::log(-std::expm1(a - b));
}

// directed fits with dcor: each free cutpoint uniform given Z, then a joint move with the latent
// values of its two categories (log gap step, axis mapped piecewise linearly); otherwise
// random-walk Metropolis-Hastings on log(diff(alpha)) with Z integrated out (Cowles 1996)
template <class RNG> void ord_alpha_step(const cdata& D, cstate& S, const arma::cube& EZc, fwork& F, int sweep, int burn, RNG& g) {
	const int K1 = (int) S.alpha.n_elem;
	if (K1 < 2) return;
	const int nr = D.nr, nc = D.nc;
	const bool marg = D.sym || !D.dcor;
	bool moved = false;
	if (!marg) {
		std::vector<double> mx(K1 + 1, -inf_d), mn(K1 + 1, inf_d);
		auto& cells = F.ex_cells;
		cells.resize(K1 + 1);
		for (auto& v : cells) v.clear();
		for (int t = 0; t < D.T; t++) {
			const double* Z = S.Z.slice(t).memptr();
			const int* yv = D.yv.data() + (size_t) t * D.ncell;
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < nr; i++) {
					const size_t c = (size_t) j * nr + i;
					const int k = yv[c];
					if (i == j || k < 0) continue;
					mx[k] = std::max(mx[k], Z[c]);
					mn[k] = std::min(mn[k], Z[c]);
					cells[k].push_back((size_t) t * D.ncell + c);
				}
		}
		for (int k = 1; k < K1; k++) {
			const double lo = std::max(mx[k], S.alpha(k - 1));
			double hi = std::min(mn[k + 1], k + 1 < K1 ? S.alpha(k + 1) : inf_d);
			if (D.alpha_box > 0.0) hi = std::min(hi, D.alpha_box);
			// a tie at the bound leaves the cutpoint's conditional a single point
			if (!(hi > lo)) continue;
			S.alpha(k) = lo + (hi - lo) * g.unif();
		}
		// the joint move of each free cutpoint with the latent values of the two categories it bounds
		const double rho = S.rho, irr = 1.0 / (1.0 - rho * rho);
		for (int k = 1; k < K1; k++) {
			const bool top = k + 1 == K1;
			const double nk = (double) cells[k].size(), nk1 = (double) cells[k + 1].size();
			if (nk + nk1 == 0.0) continue;
			const double a0 = S.alpha(k - 1), ak = S.alpha(k);
			const double a1 = top ? (D.alpha_box > 0.0 ? D.alpha_box : inf_d) : S.alpha(k + 1);
			const double g0 = ak - a0, g1 = g0 * std::exp(2.0 / std::sqrt(nk + nk1) * g.norm()), akn = a0 + g1;
			if (!(akn < a1)) continue;
			const double r_lo = g1 / g0, r_hi = top ? 1.0 : (a1 - akn) / (a1 - ak), sh = akn - ak;
			auto mapz = [&](int kc, double z) { return kc == k ? a0 + (z - a0) * r_lo : (top ? z + sh : a1 - (a1 - z) * r_hi); };
			double dq = 0.0;
			for (int kc = k; kc <= k + 1; kc++)
				for (const size_t q : cells[kc]) {
					const int t = (int) (q / D.ncell);
					const size_t c = q % D.ncell, ct = (c % nr) * nr + c / nr;
					const double* Z = S.Z.slice(t).memptr();
					const double* EZ = EZc.slice(t).memptr();
					const int kp = D.yv[(size_t) t * D.ncell + ct];
					// a partner in either category moves too: two visits of the pair, each with half the cross term
					const bool pm = kp == k || kp == k + 1;
					const double e = Z[c] - EZ[c], en = mapz(kc, Z[c]) - EZ[c];
					const double ep = Z[ct] - EZ[ct], epn = pm ? mapz(kp, Z[ct]) - EZ[ct] : ep;
					dq += en * en - e * e - 2.0 * rho * (pm ? 0.5 : 1.0) * (en * epn - e * ep);
				}
			const double la = -0.5 * irr * dq + nk * std::log(r_lo) + nk1 * std::log(r_hi) + std::log(r_lo);
			if (!(std::isfinite(la) && std::log(g.unif()) < la)) continue;
			for (int kc = k; kc <= k + 1; kc++)
				for (const size_t q : cells[kc]) {
					double& z = S.Z.slice((int) (q / D.ncell)).memptr()[q % D.ncell];
					z = mapz(kc, z);
				}
			S.alpha(k) = akn;
		}
		moved = true;
	} else {
		vec dp(K1 - 1), ap(K1);
		double jac = 0.0;
		ap(0) = 0.0;
		for (int k = 0; k < K1 - 1; k++) {
			const double d0 = std::log(S.alpha(k + 1) - S.alpha(k));
			dp(k) = d0 + S.tau_prop * g.norm();
			jac += dp(k) - d0;
			ap(k + 1) = ap(k) + std::exp(dp(k));
		}
		const bool inside = D.alpha_box <= 0.0 || ap(K1 - 1) < D.alpha_box;
		if (inside) {
			double ll = 0.0;
			auto bnd = [&](const vec& al, int k, bool up) {
				const int q = up ? k : k - 1;
				return q < 0 ? -inf_d : (q >= K1 ? inf_d : al(q));
			};
			for (int t = 0; t < D.T; t++) {
				const double* EZ = EZc.slice(t).memptr();
				const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
				const int* yv = D.yv.data() + (size_t) t * D.ncell;
				for (int j = 0; j < nc; j++)
					for (int i = 0; i < (D.sym ? j : nr); i++) {
						if (i == j) continue;
						const size_t c = (size_t) j * nr + i, ct = (size_t) i * nr + j;
						int k;
						double eta;
						if (D.sym) {
							if (pair_y(yc, c, ct) < 0) continue;
							k = pair_v(yc, yv, c, ct);
							eta = 0.5 * EZ[c] + 0.5 * EZ[ct];
						} else {
							k = yv[c];
							if (k < 0) continue;
							eta = EZ[c];
						}
						ll += log_phi_diff(bnd(ap, k, true) - eta, bnd(ap, k, false) - eta) -
							log_phi_diff(bnd(S.alpha, k, true) - eta, bnd(S.alpha, k, false) - eta);
					}
			}
			const double la = ll + jac;
			if (std::isfinite(la) && std::log(g.unif()) < la) {
				S.alpha = ap;
				moved = true;
			}
		}
	}
	F.al_win_n += 1.0;
	F.al_win_acc += moved ? 1.0 : 0.0;
	if (marg && sweep <= burn && F.al_win_n >= 25.0) {
		const double lt = std::log(S.tau_prop) + (F.al_win_acc / F.al_win_n - 0.30) / std::sqrt((double) sweep);
		S.tau_prop = std::min(std::max(std::exp(lt), 0.01), 2.0);
		F.al_win_n = F.al_win_acc = 0.0;
	}
}

// joint-distribution test: categories by rank within each period, keeping the data's counts
// so the target is the rank-likelihood posterior
inline void ord_relabel(cdata& D, const cstate& S, fwork& F) {
	const int nr = D.nr;
	std::vector<std::pair<double, int>> v;
	for (int t = 0; t < D.T; t++) {
		const double* Z = S.Z.slice(t).memptr();
		int* yv = D.yv.data() + (size_t) t * D.ncell;
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		v.clear();
		for (size_t c = 0; c < D.ncell; c++) {
			if (!D.two && (int) (c % nr) == (int) (c / nr)) continue;
			// symmetric: each pair once (upper cell), its category written to both cells
			if (D.sym && (int) (c % nr) > (int) (c / nr)) continue;
			// missing cells stay missing
			if (D.sym ? pair_y(yc, c, (c % nr) * nr + c / nr) < 0 : yc[c] < 0) continue;
			v.push_back(std::make_pair(Z[c], (int) c));
		}
		std::sort(v.begin(), v.end());
		size_t pos = 0;
		for (int k = 0; k < (int) F.cat_count[t].size(); k++)
			for (int m = 0; m < F.cat_count[t][k] && pos < v.size(); m++) {
				const int c = v[pos++].second;
				yv[c] = k;
				if (D.sym) yv[(size_t) (c % nr) * nr + c / nr] = k;
			}
	}
	ord_build(D, F);
}

// draw c > 0 from c^(D - 1) exp(-A c^2 / 2 + B c), the current value being c = 1;
// exact gamma draw when B = 0, otherwise one independence step from the Laplace approximation
template <class RNG> inline double ord_draw_c(RNG& g, double D, double A, double B) {
	if (!(std::isfinite(D) && std::isfinite(A) && std::isfinite(B)) || A <= 0 || D <= 1) return 1.0;
	if (B == 0.0) return std::sqrt(rgamma1(g, D / 2.0) * 2.0 / A);
	const double cm = (B + std::sqrt(B * B + 4.0 * A * (D - 1.0))) / (2.0 * A);
	const double curv = (D - 1.0) / (cm * cm) + A;
	const double cp = cm + g.norm() / std::sqrt(curv);
	if (!(cp > 0)) return 1.0;
	auto lf = [&](double x) { return (D - 1.0) * std::log(x) - 0.5 * A * x * x + B * x; };
	auto lq = [&](double x) { return -0.5 * curv * (x - cm) * (x - cm); };
	return std::log(g.unif()) < lf(cp) - lf(1.0) + lq(1.0) - lq(cp) ? cp : 1.0;
}

// number and prior quadratic form of the coefficients whose prior variance scales with s2
// (two-mode panels): static slices, and under v0_s2 the ar1 means and rw2 / matern32 levels
inline void coef_s2_terms(const cdata& D, const cprior& P, const cstate& S, double& cnt, double& quad) {
	if (D.nd == 0) {
		// the moving intercept (held at 0 in beta) has its own prior, not scaled by s2
		cnt = D.p - (D.dyn_b0 ? 1 : 0);
		quad = arma::as_scalar(S.beta.t() * P.iV0 * S.beta);
		return;
	}
	const int ps = (int) D.sk.size();
	cnt = ps;
	quad = 0.0;
	for (int q = 0; q < ps; q++)
		for (int r = 0; r < ps; r++) quad += S.beta(D.sk[q]) * P.iVs(q, r) * S.beta(D.sk[r]);
	if (!P.v0_s2) return;
	for (int m = 0; m < D.nd; m++) {
		const int kind = D.gkind[D.dgrp[m]];
		if (kind == 1) continue;
		const double x = kind == 0 ? S.mu(m) : S.bd(m, 0);
		cnt += 1.0;
		quad += x * x / P.v0(m);
	}
}

// quadratic form and number of terms of the zero-mean prior of the moving coefficients,
// static slices and actor slopes, for scale orbits (D.orbit_ok: every prior mean is zero)
inline void dyn_prior_form(const cdata& D, const cprior& P, const cstate& S, double& A, double& d) {
	if (D.nd > 0) {
		const int ps = (int) D.sk.size();
		const double sc = P.beta_s2 ? 1.0 / S.s2 : 1.0;
		for (int q = 0; q < ps; q++)
			for (int r = 0; r < ps; r++) A += sc * S.beta(D.sk[q]) * P.iVs(q, r) * S.beta(D.sk[r]);
		d += ps;
		for (int m = 0; m < D.nd; m++) {
			const int gg = D.dgrp[m];
			const vec x = coef_dev(D, S, m);
			A += arma::as_scalar(x.t() * coef_path_prec(D, P, S, m, S.rho_g(gg), S.sig_g(gg) * S.sig_g(gg)) * x);
			d += D.T;
			if (D.gkind[gg] == 0) {
				A += S.mu(m) * S.mu(m) / coef_v0(P, S, m);
				d += 1.0;
			}
		}
	}
	if (D.pa >= 0) {
		// centred stationary ar(1) paths: (npa - 1) T free terms
		const double r = S.rho_a;
		double ss = 0.0;
		for (int i = 0; i < D.npa; i++) {
			ss += (1.0 - r * r) * S.th(i, 0) * S.th(i, 0);
			for (int t = 1; t < D.T; t++) {
				const double e = S.th(i, t) - r * S.th(i, t - 1);
				ss += e * e;
			}
		}
		A += ss / S.sig_a2;
		d += (D.npa - 1.0) * D.T;
	}
}

// the moving part of the predictor times c (scale orbits)
inline void scale_dyn(const cdata& D, cstate& S, double c) {
	if (!D.has_off) return;
	S.bd *= c;
	S.mu *= c;
	S.th *= c;
	S.OFF *= c;
}

// shift d of the whole intercept (poisson level moves): prior precision i00, linear term lin0
// a moving intercept shifts its whole path (ar1: its mean); finish() adds the shift to OFF
struct icpt_move {
	const cdata& D;
	const cprior& P;
	cstate& S;
	mat iV0;
	int ip; // slot of the moving intercept (-1: static)
	double pend = 0.0;
	icpt_move(const cdata& D_, const cprior& P_, cstate& S_, const mat& iV0_) : D(D_), P(P_), S(S_), iV0(iV0_),
		ip(D_.nd > 0 ? D_.dpos[0] : -1) {}
	double i00() const {
		if (D.dyn_b0) return 1.0 / P.b0_var;
		if (D.nd == 0) return iV0(0, 0);
		if (ip < 0) return P.iVs(0, 0) / (P.beta_s2 ? S.s2 : 1.0);
		return D.gkind[D.dgrp[ip]] == 1 ? 1.0 / P.b0r(ip) : 1.0 / coef_v0(P, S, ip);
	}
	double lin0() const {
		if (D.dyn_b0) return (S.b0(0) - P.b0_mean) / P.b0_var;
		if (D.nd == 0) return arma::dot(iV0.row(0), S.beta);
		if (ip < 0) {
			double v = 0.0;
			for (int q = 0; q < (int) D.sk.size(); q++) v += P.iVs(0, q) * S.beta(D.sk[q]);
			return v / (P.beta_s2 ? S.s2 : 1.0);
		}
		const int kind = D.gkind[D.dgrp[ip]];
		if (kind == 0) return S.mu(ip) / coef_v0(P, S, ip);
		if (kind == 1) return (S.bd(ip, 0) - P.m0r(ip)) / P.b0r(ip);
		return S.bd(ip, 0) / coef_v0(P, S, ip);
	}
	void shift(double d) {
		if (D.dyn_b0) S.b0 += d;
		else if (ip < 0) S.beta(0) += d;
		else {
			S.bd.row(ip) += d;
			if (D.gkind[D.dgrp[ip]] == 0) S.mu(ip) += d;
			pend += d;
		}
	}
	// the moving intercept's shift into the predictor (its slice is one everywhere)
	void finish() {
		if (pend != 0.0) S.OFF += pend;
		pend = 0.0;
	}
};

// prior quadratic form of the additive effects of the active margins and their count;
// one-mode with both margins under the joint Sab, otherwise each under its own variance
inline void ab_prior_form(const cdata& D, const cprior& P, const cstate& S, double& A, double& d) {
	const int nr = D.nr, nc = D.nc;
	const int cdrop = P.center ? 1 : 0;
	if (D.sym) {
		// one effect per actor, variance va
		if (D.rvar) {
			A += arma::dot(S.a, S.a) / S.Sab(0, 0);
			d += nr - cdrop;
		}
		return;
	}
	if (!D.two && D.rvar && D.cvar) {
		mat Si = inv_spd(S.Sab);
		for (int i = 0; i < nr; i++) A += Si(0, 0) * S.a(i) * S.a(i) + 2.0 * Si(0, 1) * S.a(i) * S.b(i) + Si(1, 1) * S.b(i) * S.b(i);
		d += 2.0 * (nr - cdrop);
		return;
	}
	if (D.rvar) {
		A += arma::dot(S.a, S.a) / S.Sab(0, 0);
		d += nr - cdrop;
	}
	if (D.cvar) {
		A += arma::dot(S.b, S.b) / S.Sab(1, 1);
		d += nc - cdrop;
	}
}

// prior quadratic form of the effect deviations under their stationary AR(1) law, and the number
// of free terms; a transition over gap d: coefficient r^d, variance q (1 - r^(2 d)) / (1 - r^2)
inline void dev_prior_form(const cdata& D, const cprior& P, const cstate& S, double& A, double& d) {
	if (!D.dyn_ab) return;
	const int T = D.T;
	const double r = S.rho_ab, q = S.sig_ab * S.sig_ab, cdrop = P.center ? 1.0 : 0.0;
	vec fv, qv;
	ab_trans(D, r, fv, qv);
	auto add = [&](const mat& dm) {
		double ss = 0.0;
		for (int i = 0; i < (int) dm.n_rows; i++) {
			ss += (1.0 - r * r) * dm(i, 0) * dm(i, 0);
			for (int t = 1; t < T; t++) {
				const double e = dm(i, t) - fv(t) * dm(i, t - 1);
				ss += e * e / qv(t);
			}
		}
		A += ss / q;
		d += (dm.n_rows - cdrop) * T;
	};
	if (D.rvar) add(S.da);
	if (!D.sym && D.cvar) add(S.db);
}

// ordinal moves within the rank regions: scale orbit of (Z, beta, a, b) with U, V, G held
// (group move, Liu and Wu 1999), a shift and scale of each Z_t, and without centring a shift of
// the effects with Z from their prior; called after the predictor pass, keeps EZc current
template <class RNG> void ord_moves(const cdata& D, const cprior& P, cstate& S, arma::cube& EZc, const arma::cube& UVm, RNG& g,
	bool orbit, bool affine, bool location, double& moved) {
	const int nr = D.nr, nc = D.nc, T = D.T;
	const bool one = !D.two;
	const double s2 = S.s2, rho = one ? S.rho : 0.0;
	// bilinear form of the latent law: one-mode pairs (x1 y1 + x2 y2 - rho (x1 y2 + x2 y1))
	// / (s2 (1 - rho^2)), diagonal x y / (s2 (1 + rho)), two-mode x y / s2
	// per-period sums: ZZ, ZE, EE, ZM, EM, MM, 1Z, 1E, 1M, 11
	const double kp = one ? 1.0 / (s2 * (1.0 - rho * rho)) : 1.0 / s2, kd = one ? 1.0 / (s2 * (1.0 + rho)) : 0.0;
	std::vector<double> Q((size_t) T * 10, 0.0);
	for (int t = 0; t < T; t++) {
		const double* M = UVm.slice(D.dyn_uv ? t : 0).memptr();
		const double* Z = S.Z.slice(t).memptr();
		const double* E = EZc.slice(t).memptr();
		double* q = Q.data() + (size_t) t * 10;
		if (D.sym) {
			// symmetric: one value per pair (upper cells), variance s2
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < j; i++) {
					const size_t c = (size_t) j * nr + i;
					const double z = Z[c], e = E[c], m = M[c];
					q[0] += z * z; q[1] += z * e; q[2] += e * e; q[3] += z * m; q[4] += e * m; q[5] += m * m;
					q[6] += z; q[7] += e; q[8] += m;
				}
			for (int k = 0; k < 9; k++) q[k] *= kp;
			q[9] = kp * D.npair;
		} else if (!one) {
			for (size_t c = 0; c < D.ncell; c++) {
				const double z = Z[c], e = E[c], m = M[c];
				q[0] += z * z; q[1] += z * e; q[2] += e * e; q[3] += z * m; q[4] += e * m; q[5] += m * m;
				q[6] += z; q[7] += e; q[8] += m;
			}
			for (int k = 0; k < 9; k++) q[k] *= kp;
			q[9] = kp * D.ncell;
		} else {
			// x' S^-1 y over pairs: kp (off-diagonal sum x y - rho sum x_ij y_ji) + kd (diagonal)
			double off[9] = {0}, cr[9] = {0}, dg[9] = {0};
			for (int j = 0; j < nc; j++)
				for (int i = 0; i < nr; i++) {
					const size_t ij = (size_t) j * nr + i, ji = (size_t) i * nr + j;
					const double z = Z[ij], e = E[ij], m = M[ij];
					if (i == j) {
						dg[0] += z * z; dg[1] += z * e; dg[2] += e * e; dg[3] += z * m; dg[4] += e * m; dg[5] += m * m;
						dg[6] += z; dg[7] += e; dg[8] += m;
						continue;
					}
					const double zt = Z[ji], et = E[ji], mt = M[ji];
					off[0] += z * z; off[1] += z * e; off[2] += e * e; off[3] += z * m; off[4] += e * m; off[5] += m * m;
					off[6] += z; off[7] += e; off[8] += m;
					cr[0] += z * zt; cr[1] += z * et; cr[2] += e * et; cr[3] += z * mt; cr[4] += e * mt; cr[5] += m * mt;
					cr[6] += zt; cr[7] += et; cr[8] += mt;
				}
			for (int k = 0; k < 9; k++) q[k] = kp * (off[k] - rho * cr[k]) + kd * dg[k];
			q[9] = kp * (1.0 - rho) * (double) nr * (nr - 1.0) + kd * nr;
		}
	}
	// scale orbit of the whole state
	double cc = 1.0;
	if (orbit) {
		double A = 0.0, B = 0.0, dth = D.nd > 0 ? 0.0 : D.p;
		if (D.dyn_b0) {
			// intercept path (held at 0 in beta) under its zero-mean random walk, the other slices under iV0x
			// (a non-zero first-state mean turns the orbit off through D.orbit_ok)
			const mat iVx = P.beta_s2 ? mat(P.iV0x / s2) : P.iV0x;
			const int nx = (int) D.xk.size();
			for (int q = 0; q < nx; q++)
				for (int r = 0; r < nx; r++) A += S.beta(D.xk[q]) * iVx(q, r) * S.beta(D.xk[r]);
			double ss = S.b0(0) * S.b0(0) / P.b0_var;
			for (int t = 1; t < T; t++) {
				const double e = S.b0(t) - S.b0(t - 1);
				ss += e * e / (S.sig_b * S.sig_b * D.gap[t - 1]);
			}
			A += ss;
			dth = nx + T;
		} else if (D.nd == 0) {
			mat iV0 = P.beta_s2 ? mat(P.iV0 / s2) : P.iV0;
			if (D.p > 0) A += arma::as_scalar(S.beta.t() * iV0 * S.beta);
		}
		dyn_prior_form(D, P, S, A, dth);
		ab_prior_form(D, P, S, A, dth);
		// moving effects: the deviations scale with the levels, under their ar(1) prior
		dev_prior_form(D, P, S, A, dth);
		for (int t = 0; t < T; t++) {
			const double* q = Q.data() + (size_t) t * 10;
			// u = Z - E + M: Q(u, u) and Q(u, M)
			A += q[0] + q[2] + q[5] - 2.0 * q[1] + 2.0 * q[3] - 2.0 * q[4];
			B += q[3] - q[4] + q[5];
		}
		// explicit cutpoints scale too (flat prior: their number enters the jacobian);
		// a scale taking the last one past the test prior's box is refused
		if (D.ord_ex) dth += (double) S.alpha.n_elem - 1.0;
		cc = ord_draw_c(g, (double) T * (D.sym ? D.npair : (double) D.ncell) + dth, A, B);
		if (D.ord_ex && D.alpha_box > 0.0 && S.alpha.n_elem > 1 && cc * S.alpha(S.alpha.n_elem - 1) >= D.alpha_box) cc = 1.0;
	}
	std::vector<double> at(T, cc), bt(T, 0.0);
	if (affine)
		for (int t = 0; t < T; t++) {
			const double* q = Q.data() + (size_t) t * 10;
			// after the orbit: Z' = c Z, E' = c E + (1 - c) M
			const double oz = cc * q[6], oe = cc * q[7] + (1.0 - cc) * q[8];
			const double d = -(oz - oe) / q[9] + g.norm() / std::sqrt(q[9]);
			const double zez = cc * (cc * q[1] + (1.0 - cc) * q[3]);
			const double A2 = cc * cc * q[0] + 2.0 * cc * d * q[6] + d * d * q[9];
			const double B2 = zez + d * oe;
			const double ct = ord_draw_c(g, D.sym ? D.npair : (double) D.ncell, A2, B2);
			at[t] = ct * cc;
			bt[t] = ct * d;
		}
	if (cc != 1.0) {
		moved += 1.0;
		if (D.ord_ex) S.alpha *= cc;
		S.beta *= cc;
		S.a *= cc;
		S.b *= cc;
		if (D.dyn_b0) S.b0 *= cc;
		scale_dyn(D, S, cc);
		if (D.dyn_ab) {
			S.da *= cc;
			S.db *= cc;
		}
	}
	// shift of the effects and the latent array from the effects' prior (no centring only)
	double c1 = 0.0, c2 = 0.0;
	if (location && !P.center) {
		if (D.sym) {
			// one effect per actor: a + c1 shifts every pair by 2 c1
			if (D.rvar) c1 = c2 = -arma::mean(S.a) + std::sqrt(S.Sab(0, 0) / nr) * g.norm();
		} else if (one && D.rvar && D.cvar) {
			mat Vl = S.Sab / nr, L;
			if (!chol_small(Vl, L)) L = arma::chol(Vl, "lower");
			const double z1 = g.norm(), z2 = g.norm();
			c1 = -arma::mean(S.a) + L(0, 0) * z1;
			c2 = -arma::mean(S.b) + L(1, 0) * z1 + L(1, 1) * z2;
		} else {
			// a margin switched off has no effects to move
			if (D.rvar) c1 = -arma::mean(S.a) + std::sqrt(S.Sab(0, 0) / nr) * g.norm();
			if (D.cvar) c2 = -arma::mean(S.b) + std::sqrt(S.Sab(1, 1) / nc) * g.norm();
		}
	}
	S.a += c1;
	S.b += c2;
	for (int t = 0; t < T; t++) {
		const double* M = UVm.slice(D.dyn_uv ? t : 0).memptr();
		double* Z = S.Z.slice(t).memptr();
		double* E = EZc.slice(t).memptr();
		const double a_t = at[t], b_t = bt[t];
		for (size_t c = 0; c < D.ncell; c++) {
			Z[c] = a_t * Z[c] + b_t + c1 + c2;
			E[c] = cc * (E[c] - M[c]) + M[c] + c1 + c2;
		}
	}
}

// poisson

// log exposure of period t (0 without exposure)
inline double pois_off(const cdata& D, int t) { return D.loff.empty() ? 0.0 : D.loff[t]; }

// log density of a latent cell up to a constant, N(m, v) times Poisson(y | exp(z)), ez = exp(z)
inline double pois_lf_e(double z, double ez, double m, double iv, double y) {
	const double d = z - m;
	return -0.5 * d * d * iv + y * z - ez;
}

// y log y of a count (a count of 0 counts as 0.5), from the table of the data's counts
inline double pois_ylogy(const fwork& F, double y) {
	if (y >= 0 && y < (double) F.ylogy.size()) return F.ylogy[(size_t) y];
	const double ye = y > 0 ? y : 0.5;
	return ye * std::log(ye);
}

inline void pois_ylogy_build(const cdata& D, fwork& F) {
	double ym = 0.0;
	for (double y : D.yn) ym = std::max(ym, y);
	const int ymax = (int) std::min(ym, (double) (1 << 20));
	F.ylogy.assign((size_t) ymax + 1, 0.0);
	for (int y = 0; y <= ymax; y++) {
		const double ye = y > 0 ? (double) y : 0.5;
		F.ylogy[y] = ye * std::log(ye);
	}
}

// exp(z + log exposure) of every observed cell (see fwork::exz)
inline void pois_cache_fill(const cdata& D, const cstate& S, fwork& F) {
	F.exz.assign((size_t) D.T * D.ncell, 0.0);
	for (int t = 0; t < D.T; t++) {
		const double lo = pois_off(D, t);
		if (!std::isfinite(lo)) continue;
		const double* Z = S.Z.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		double* ex = F.exz.data() + (size_t) t * D.ncell;
		for (size_t c = 0; c < D.ncell; c++)
			if (yc[c] >= 0 || (D.sym && yc[(c % D.nr) * D.nr + c / D.nr] >= 0)) ex[c] = std::exp(Z[c] + lo);
	}
}

// independence Metropolis-Hastings from the gaussian approximation at a deterministic point;
// exz holds exp(z) of the current value and returns that of the kept one
template <class RNG> inline double pois_imh(RNG& g, const fwork& F, double z, double m, double v, double y, double& exz) {
	const double iv = 1.0 / v;
	// start at the precision-weighted mean of the prior and the likelihood approximation at log y
	// (a zero count as 0.5), then two Newton steps on the log density
	const double ye = y > 0 ? y : 0.5;
	double x = (m * iv + pois_ylogy(F, y)) / (iv + ye);
	double ex = std::exp(x);
	x += (-(x - m) * iv + y - ex) / (iv + ex);
	ex = std::exp(x);
	const double h = iv + ex;
	const double mu = x + (-(x - m) * iv + y - ex) / h;
	const double sd = 1.0 / std::sqrt(h);
	const double zp = mu + sd * g.norm();
	const double ezp = std::exp(zp);
	const double dq0 = (z - mu) / sd, dq1 = (zp - mu) / sd;
	const double lr = pois_lf_e(zp, ezp, m, iv, y) - pois_lf_e(z, exz, m, iv, y) - 0.5 * dq0 * dq0 + 0.5 * dq1 * dq1;
	if (lr >= 0.0 || std::log(g.unif()) < lr) {
		exz = ezp;
		return zp;
	}
	return z;
}

// one cell given its conditional N(m, v): missing cells exactly, observed cells by pois_imh
// (exz: exp of the observed cell's value, in and out)
template <class RNG> inline double pois_cell(RNG& g, const fwork& F, double z, double m, double v, int yc, double y, double& exz) {
	if (yc < 0) return m + std::sqrt(v) * g.norm();
	return pois_imh(g, F, z, m, v, y, exz);
}

// one-mode dyad (z1 = z_ij, z2 = z_ji); ex1, ex2: exp of the observed cells' values, in and out
template <class RNG> inline void pois_pair(RNG& g, const fwork& F, double& z1, double& z2, double ez1, double ez2, int y1c, int y2c,
	double n1, double n2, double rho, double s2, double& ex1, double& ex2) {
	const double v = s2 * (1.0 - rho * rho);
	z1 = pois_cell(g, F, z1, ez1 + rho * (z2 - ez2), v, y1c, n1, ex1);
	z2 = pois_cell(g, F, z2, ez2 + rho * (z1 - ez1), v, y2c, n2, ex2);
}

// two-mode cell (exz as in pois_cell)
template <class RNG> inline double pois_one(RNG& g, const fwork& F, double z, double ez, int yc, double y, double s2, double& exz) {
	return pois_cell(g, F, z, ez, s2, yc, y, exz);
}

// Metropolis-Hastings on (s2, rho) with residuals Z - EZ carried along the gaussian approximation
// of their conditional law, e' = m' + L' L^-1 (e - m); exact acceptance with the jacobian
// sums per (period, column) unit are added in unit order, so results do not depend on threads
template <class RNG> void pois_var_move(const cdata& D, const cprior& P, cstate& S, const arma::cube& EZc, fwork& F, RNG& g,
	int threads) {
	const int nr = D.nr, nc = D.nc, T = D.T;
	// directed one-mode: correlated pairs; else independent entries (two-mode cells, symmetric pairs)
	const bool one = !D.two && !D.sym, sym = D.sym;
	const double steps[3] = {0.1, 0.3, 0.8};
	// prior of s2: IG(nu0 / 2, nu0 s20 / 2), plus the coefficient prior's s2 terms on two-mode panels
	double shape0 = P.nu0 / 2.0, rate0 = P.nu0 * P.s20 / 2.0;
	if (P.beta_s2) {
		double cnt, quad;
		coef_s2_terms(D, P, S, cnt, quad);
		shape0 += cnt / 2.0;
		rate0 += quad / 2.0;
	}
	auto lpi = [&](double s) { return -(shape0 + 1.0) * std::log(s) - rate0 / s; };
	const double s2c0 = S.s2, rc0 = one ? S.rho : 0.0;
	// units are (period, column): the pairs (i < j) of column j (two entries each when directed)
	// or the cells of the column (two-mode)
	const int nu = T * nc;
	std::vector<size_t> ubeg(nu + 1, 0);
	for (int t = 0; t < T; t++)
		for (int j = 0; j < nc; j++) {
			const int u = t * nc + j;
			ubeg[u + 1] = ubeg[u] + (one ? (size_t) 2 * j : (sym ? (size_t) j : (size_t) nr));
		}
	const size_t m = ubeg[nu];
	std::vector<double> e(m), en(m), w(m), yv(m), ex(m), exn(m);
	core_for(nu, threads, [&](int u) {
		const int t = u / nc, j = u % nc;
		const double* Z = S.Z.slice(t).memptr();
		const double* EZ = EZc.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		const double* yn = D.yn.data() + (size_t) t * D.ncell;
		const double* xz = F.exz.data() + (size_t) t * D.ncell;
		const double lo = pois_off(D, t);
		size_t q = ubeg[u];
		auto put = [&](size_t c) {
			e[q] = Z[c] - EZ[c];
			const bool obs = yc[c] >= 0;
			w[q] = obs ? std::exp(EZ[c] + lo) : 0.0;
			yv[q] = obs ? yn[c] : 0.0;
			ex[q] = obs ? xz[c] : 0.0;
			q++;
		};
		if (sym) {
			for (int i = 0; i < j; i++) {
				const size_t c = (size_t) j * nr + i, ct = (size_t) i * nr + j;
				e[q] = Z[c] - EZ[c];
				const bool obs = pair_y(yc, c, ct) >= 0;
				w[q] = obs ? std::exp(EZ[c] + lo) : 0.0;
				yv[q] = obs ? pair_v(yc, yn, c, ct) : 0.0;
				ex[q] = obs ? xz[c] : 0.0;
				q++;
			}
		} else if (one) {
			for (int i = 0; i < j; i++) {
				put((size_t) j * nr + i);
				put((size_t) i * nr + j);
			}
		} else
			for (int i = 0; i < nr; i++) put((size_t) j * nr + i);
	});
	std::vector<double> part(3 * (size_t) nu);
	// at (s2, rho): poisson terms + gaussian log density + half log det of the conditional covariance
	// xe holds w exp(x) (the poisson mean) of every entry; with fill, it is computed and written there
	auto eval = [&](const std::vector<double>& x, std::vector<double>& xe, bool fill, double s2, double r) {
		const double k = one ? 1.0 / (s2 * (1.0 - r * r)) : 1.0 / s2;
		core_for(nu, threads, [&](int u) {
			double ll = 0.0, quad = 0.0, ld = 0.0;
			if (one) {
				for (size_t q = ubeg[u]; q < ubeg[u + 1]; q += 2) {
					const double a = x[q], l = x[q + 1];
					if (fill) {
						xe[q] = w[q] > 0.0 ? w[q] * std::exp(a) : 0.0;
						xe[q + 1] = w[q + 1] > 0.0 ? w[q + 1] * std::exp(l) : 0.0;
					}
					ll += yv[q] * a - xe[q] + yv[q + 1] * l - xe[q + 1];
					quad += a * a - 2.0 * r * a * l + l * l;
					const double a11 = k + w[q], a22 = k + w[q + 1], a12 = -r * k;
					ld += -0.5 * std::log(a11 * a22 - a12 * a12);
				}
			} else {
				for (size_t q = ubeg[u]; q < ubeg[u + 1]; q++) {
					if (fill) xe[q] = w[q] > 0.0 ? w[q] * std::exp(x[q]) : 0.0;
					ll += yv[q] * x[q] - xe[q];
					quad += x[q] * x[q];
					ld += -0.5 * std::log(k + w[q]);
				}
			}
			part[3 * (size_t) u] = ll;
			part[3 * (size_t) u + 1] = quad;
			part[3 * (size_t) u + 2] = ld;
		});
		double ll = 0.0, quad = 0.0, ld = 0.0;
		for (int u = 0; u < nu; u++) {
			ll += part[3 * (size_t) u];
			quad += part[3 * (size_t) u + 1];
			ld += part[3 * (size_t) u + 2];
		}
		if (one) {
			const double np = (double) m / 2.0;
			return ll - np * (std::log(s2) + 0.5 * std::log1p(-r * r)) - quad * k / 2.0 + ld;
		}
		return ll - 0.5 * (double) m * std::log(s2) - quad * k / 2.0 + ld;
	};
	// the carry map from (s2c, rc) to (s2n, rn)
	auto carry = [&](double s2c, double rc, double s2n, double rn) {
		core_for(nu, threads, [&](int u) {
			if (one) {
				const double kc = 1.0 / (s2c * (1.0 - rc * rc)), kn = 1.0 / (s2n * (1.0 - rn * rn));
				for (size_t q = ubeg[u]; q < ubeg[u + 1]; q += 2) {
					const double b1 = yv[q] - w[q], b2 = yv[q + 1] - w[q + 1];
					// current law: precision A = k [1 -r; -r 1] + diag(w); mean A^-1 b; covariance factor L (lower)
					auto law = [&](double k, double r, double& m1, double& m2, double& l11, double& l21, double& l22) {
						const double a11 = k + w[q], a22 = k + w[q + 1], a12 = -r * k;
						const double dt = a11 * a22 - a12 * a12;
						m1 = (a22 * b1 - a12 * b2) / dt;
						m2 = (a11 * b2 - a12 * b1) / dt;
						// covariance [a22, -a12; -a12, a11] / dt
						l11 = std::sqrt(a22 / dt);
						l21 = (-a12 / dt) / l11;
						l22 = std::sqrt(a11 / dt - l21 * l21);
					};
					double mc1, mc2, c11, c21, c22, mn1, mn2, n11, n21, n22;
					law(kc, rc, mc1, mc2, c11, c21, c22);
					law(kn, rn, mn1, mn2, n11, n21, n22);
					const double z1 = (e[q] - mc1) / c11;
					const double z2 = (e[q + 1] - mc2 - c21 * z1) / c22;
					en[q] = mn1 + n11 * z1;
					en[q + 1] = mn2 + n21 * z1 + n22 * z2;
				}
			} else {
				for (size_t q = ubeg[u]; q < ubeg[u + 1]; q++) {
					const double b = yv[q] - w[q];
					const double ac = 1.0 / s2c + w[q], an = 1.0 / s2n + w[q];
					en[q] = b / an + std::sqrt(ac / an) * (e[q] - b / ac);
				}
			}
		});
	};
	double s2 = s2c0, r = rc0;
	double cur = eval(e, ex, false, s2, r);
	bool moved = false;
	for (int k = 0; k < 2; k++) {
		const double tau = steps[std::min(2, (int) std::floor(3.0 * g.unif()))];
		// without dyadic correlation (two-mode, or dcor off) only the variance moves
		const int type = (one && D.dcor) ? 1 + std::min(2, (int) std::floor(3.0 * g.unif())) : 2;
		const double s2n = type != 3 ? s2 * std::exp(tau * g.norm()) : s2;
		const double rn = type != 2 ? r + tau * g.norm() : r;
		if (std::fabs(rn) >= 1.0) continue;
		carry(s2, r, s2n, rn);
		const double nw = eval(en, exn, true, s2n, rn);
		const double la = nw - cur + lpi(s2n) - lpi(s2) + std::log(s2n / s2);
		if (std::isfinite(la) && std::log(g.unif()) < la) {
			e.swap(en);
			ex.swap(exn);
			cur = nw;
			s2 = s2n;
			r = rn;
			moved = true;
		}
	}
	if (!moved) return;
	// write back: residuals and their exp, and the diagonal scaled with its sd
	const double rd = one ? std::sqrt(s2 * (1.0 + r) / (s2c0 * (1.0 + rc0))) : 1.0;
	core_for(nu, threads, [&](int u) {
		const int t = u / nc, j = u % nc;
		double* Z = S.Z.slice(t).memptr();
		const double* EZ = EZc.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		double* xz = F.exz.data() + (size_t) t * D.ncell;
		size_t q = ubeg[u];
		auto back = [&](size_t c) {
			Z[c] = EZ[c] + e[q];
			if (yc[c] >= 0) xz[c] = ex[q];
			q++;
		};
		if (sym) {
			for (int i = 0; i < j; i++) {
				const size_t c = (size_t) j * nr + i, ct = (size_t) i * nr + j;
				Z[c] = Z[ct] = EZ[c] + e[q];
				if (pair_y(yc, c, ct) >= 0) xz[c] = xz[ct] = ex[q];
				q++;
			}
		} else if (one) {
			for (int i = 0; i < j; i++) {
				back((size_t) j * nr + i);
				back((size_t) i * nr + j);
			}
			const size_t jj = (size_t) j * nr + j;
			Z[jj] = EZ[jj] + rd * (Z[jj] - EZ[jj]);
			if (yc[jj] >= 0) xz[jj] = std::exp(Z[jj] + pois_off(D, t));
		} else
			for (int i = 0; i < nr; i++) back((size_t) j * nr + i);
	});
	S.s2 = s2;
	if (one) S.rho = r;
}

// translation draw for the poisson moves, target h(d) = -A d^2 / 2 + B d + Y d - S (e^d - 1)
// independence step from the gaussian at the exact mode, so the proposal depends only on the orbit
template <class RNG> inline double pois_trans_draw(RNG& g, double A, double B, double Y, double S) {
	auto h = [&](double d) { return -0.5 * A * d * d + B * d + Y * d - S * std::expm1(d); };
	double m = 0.0;
	for (int it = 0; it < 100; it++) {
		const double em = std::exp(m);
		const double step = (-A * m + B + Y - S * em) / (A + S * em);
		m += step;
		if (std::fabs(step) < 1e-12 * (1.0 + std::fabs(m))) break;
	}
	const double c = A + S * std::exp(m), sd = 1.0 / std::sqrt(c);
	const double dp = m + sd * g.norm();
	const double z0 = (0.0 - m) / sd, z1 = (dp - m) / sd;
	const double la = h(dp) - h(0.0) - 0.5 * z0 * z0 + 0.5 * z1 * z1;
	if (std::isfinite(la) && (la >= 0.0 || std::log(g.unif()) < la)) {
		return dp;
	}
	return 0.0;
}

// each sender effect with its latent row, each receiver effect with its column, then the intercept
// with the whole array; Z - EZ is unchanged, so only the priors and the poisson terms move
// centred effects: a_i + d (1 - 1/n), a_k - d / n, intercept + d / n, keeping the sum at zero
template <class RNG> void pois_level_move(const cdata& D, const cprior& P, cstate& S, arma::cube& EZc, fwork& F, RNG& g,
	int threads) {
	const int nr = D.nr, nc = D.nc, T = D.T;
	const bool one = !D.two, cen = P.center;
	const bool icpt = D.p > 0 && D.one[0];
	if (!icpt) return;
	// the intercept along a shift d (icpt_move)
	icpt_move im(D, P, S, P.beta_s2 ? mat(P.iV0 / S.s2) : P.iV0);
	auto i00 = [&]() { return im.i00(); };
	auto lin0 = [&]() { return im.lin0(); };
	auto shift0 = [&](double d) { im.shift(d); };
	double s00, s01, s11;
	if (one && D.rvar && D.cvar) {
		mat Si = inv_spd(S.Sab);
		s00 = Si(0, 0); s01 = Si(0, 1); s11 = Si(1, 1);
	} else {
		// one margin, or two-mode: independent effects (a margin switched off is not moved)
		s00 = 1.0 / S.Sab(0, 0); s01 = 0.0; s11 = 1.0 / S.Sab(1, 1);
	}
	// exp(z) of the observed cells (0 elsewhere), row and column totals of exp(z) and y
	F.ex.assign((size_t) T * D.ncell, 0.0);
	vec SR(nr, arma::fill::zeros), YR(nr, arma::fill::zeros), SC(nc, arma::fill::zeros), YC(nc, arma::fill::zeros);
	for (int t = 0; t < T; t++) {
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		const double* yn = D.yn.data() + (size_t) t * D.ncell;
		double* ex = F.ex.data() + (size_t) t * D.ncell;
		const double* xz = F.exz.data() + (size_t) t * D.ncell;
		const bool fin = std::isfinite(pois_off(D, t));
		for (int j = 0; j < nc; j++)
			for (int i = 0; i < nr; i++) {
				const size_t c = (size_t) j * nr + i;
				if (yc[c] < 0 || (one && i == j)) continue;
				ex[c] = fin ? xz[c] : 0.0;
				SR(i) += ex[c];
				YR(i) += yn[c];
				YC(j) += yn[c];
			}
	}
	vec dr(nr, arma::fill::zeros), dc(nc, arma::fill::zeros);
	// rows
	for (int i = 0; D.rvar && i < nr; i++) {
		double A = s00, B = -(s00 * S.a(i) + (one ? s01 * S.b(i) : 0.0));
		if (cen) {
			A = s00 * (1.0 - 1.0 / nr) + i00() / ((double) nr * nr);
			B -= lin0() / nr;
		}
		const double d = pois_trans_draw(g, A, B, YR(i), SR(i));
		if (d == 0.0) continue;
		dr(i) = d;
		if (cen) {
			S.a -= d / nr;
			S.a(i) += d;
			shift0(d / nr);
		} else
			S.a(i) += d;
	}
	// columns, with the totals after the row moves
	vec edr = arma::exp(dr);
	for (int t = 0; t < T; t++) {
		double* ex = F.ex.data() + (size_t) t * D.ncell;
		for (int j = 0; j < nc; j++)
			for (int i = 0; i < nr; i++) {
				const size_t c = (size_t) j * nr + i;
				if (ex[c] == 0.0) continue;
				if (dr(i) != 0.0) ex[c] *= edr(i);
				SC(j) += ex[c];
			}
	}
	for (int j = 0; D.cvar && j < nc; j++) {
		double A = s11, B = -(s11 * S.b(j) + (one ? s01 * S.a(j) : 0.0));
		if (cen) {
			A = s11 * (1.0 - 1.0 / nc) + i00() / ((double) nc * nc);
			B -= lin0() / nc;
		}
		const double d = pois_trans_draw(g, A, B, YC(j), SC(j));
		if (d == 0.0) continue;
		dc(j) = d;
		if (cen) {
			S.b -= d / nc;
			S.b(j) += d;
			shift0(d / nc);
		} else
			S.b(j) += d;
	}
	// intercept with the whole array
	double Stot = 0.0;
	for (int j = 0; j < nc; j++) Stot += SC(j) * std::exp(dc(j));
	const double A0 = i00(), B0 = -lin0();
	const double d0 = pois_trans_draw(g, A0, B0, arma::accu(YC), Stot);
	shift0(d0);
	im.finish();
	// Z and EZ move together by the row, column and overall shifts; exp(z) of the observed cells afresh
	core_for(T * nc, threads, [&](int u) {
		const int t = u / nc, j = u % nc;
		double* Z = S.Z.slice(t).memptr();
		double* E = EZc.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		double* xz = F.exz.data() + (size_t) t * D.ncell;
		const double lo = pois_off(D, t);
		const bool fin = std::isfinite(lo);
		const double cj = dc(j) + d0;
		for (int i = 0; i < nr; i++) {
			const size_t c = (size_t) j * nr + i;
			const double sh = dr(i) + cj;
			Z[c] += sh;
			E[c] += sh;
			if (fin && yc[c] >= 0) xz[c] = std::exp(Z[c] + lo);
		}
	});
}

// symmetric pois_level_move: each actor's effect with its pairs, then the intercept
// with every pair; centred effects: a_i + d, every effect - d / n, intercept + 2 d / n
template <class RNG> void pois_level_move_sym(const cdata& D, const cprior& P, cstate& S, arma::cube& EZc, fwork& F, RNG& g,
	int threads) {
	const int n = D.nr, T = D.T;
	const double nn = n;
	const bool cen = P.center;
	const bool icpt = D.p > 0 && D.one[0];
	if (!icpt) return;
	// the intercept along a shift d (icpt_move)
	icpt_move im(D, P, S, P.iV0);
	auto i00 = [&]() { return im.i00(); };
	auto lin0 = [&]() { return im.lin0(); };
	auto shift0 = [&](double d) { im.shift(d); };
	// exp(z) of the observed pairs (both cells; 0 elsewhere), actor totals of exp(z) and of the counts
	F.ex.assign((size_t) T * D.ncell, 0.0);
	vec SR(n, arma::fill::zeros), YR(n, arma::fill::zeros);
	double Ytot = 0.0;
	for (int t = 0; t < T; t++) {
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		const double* yn = D.yn.data() + (size_t) t * D.ncell;
		double* ex = F.ex.data() + (size_t) t * D.ncell;
		const double* xz = F.exz.data() + (size_t) t * D.ncell;
		const bool fin = std::isfinite(pois_off(D, t));
		for (int j = 0; j < n; j++)
			for (int i = 0; i < j; i++) {
				const size_t c = (size_t) j * n + i, ct = (size_t) i * n + j;
				if (pair_y(yc, c, ct) < 0) continue;
				const double v = fin ? xz[c] : 0.0;
				ex[c] = ex[ct] = v;
				SR(i) += v;
				SR(j) += v;
				const double y = pair_v(yc, yn, c, ct);
				YR(i) += y;
				YR(j) += y;
				Ytot += y;
			}
	}
	vec dr(n, arma::fill::zeros);
	if (D.rvar) {
		const double va = S.Sab(0, 0);
		for (int i = 0; i < n; i++) {
			double A = 1.0 / va, B = -S.a(i) / va;
			if (cen) {
				A = (1.0 - 1.0 / nn) / va + 4.0 * i00() / (nn * nn);
				B -= 2.0 * lin0() / nn;
			}
			const double d = pois_trans_draw(g, A, B, YR(i), SR(i));
			if (d == 0.0) continue;
			dr(i) = d;
			if (cen) {
				S.a -= d / nn;
				S.a(i) += d;
				shift0(2.0 * d / nn);
			} else
				S.a(i) += d;
			// the pairs of actor i: exp(z) times e^d; the other actors' totals follow
			const double ed = std::exp(d);
			for (int t = 0; t < T; t++) {
				double* ex = F.ex.data() + (size_t) t * D.ncell;
				for (int k = 0; k < n; k++) {
					if (k == i) continue;
					const size_t c = (size_t) k * n + i;
					const double v = ex[c];
					if (v == 0.0) continue;
					const double nv = v * ed;
					SR(k) += nv - v;
					ex[c] = ex[(size_t) i * n + k] = nv;
				}
			}
			SR(i) *= ed;
		}
	}
	// intercept with every pair
	double Stot = 0.0;
	for (int t = 0; t < T; t++) {
		const double* ex = F.ex.data() + (size_t) t * D.ncell;
		for (int j = 0; j < n; j++)
			for (int i = 0; i < j; i++) Stot += ex[(size_t) j * n + i];
	}
	const double A0 = i00(), B0 = -lin0();
	const double d0 = pois_trans_draw(g, A0, B0, Ytot, Stot);
	shift0(d0);
	im.finish();
	S.b = S.a;
	// Z and EZ move together: pair (i, j) by dr_i + dr_j + d0; exp(z) of the observed pairs afresh
	core_for(T * n, threads, [&](int u) {
		const int t = u / n, j = u % n;
		double* Z = S.Z.slice(t).memptr();
		double* E = EZc.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		double* xz = F.exz.data() + (size_t) t * D.ncell;
		const double lo = pois_off(D, t);
		const bool fin = std::isfinite(lo);
		for (int i = 0; i < n; i++) {
			const size_t c = (size_t) j * n + i;
			const double sh = dr(i) + dr(j) + d0;
			Z[c] += sh;
			E[c] += sh;
			if (fin && (yc[c] >= 0 || yc[(size_t) i * n + j] >= 0)) xz[c] = std::exp(Z[c] + lo);
		}
	});
}

// sums over the poisson terms by (period, column) unit: f(t, c, y, exp(z), acc) adds into the unit's
// nacc accumulators for each observed cell (symmetric: each observed pair at its upper cell, none
// at zero exposure); units are added in order, so the sums do not depend on threads
template <class Fn> inline std::vector<double> pois_sum(const cdata& D, const fwork& F, int threads, int nacc, Fn&& f) {
	const int nr = D.nr, nc = D.nc, T = D.T;
	const bool one = !D.two;
	std::vector<double> part((size_t) T * nc * nacc, 0.0);
	core_for(T * nc, threads, [&](int u) {
		const int t = u / nc, j = u % nc;
		if (!std::isfinite(pois_off(D, t))) return;
		double* acc = part.data() + (size_t) u * nacc;
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		const double* yn = D.yn.data() + (size_t) t * D.ncell;
		const double* xz = F.exz.data() + (size_t) t * D.ncell;
		if (D.sym) {
			for (int i = 0; i < j; i++) {
				const size_t c = (size_t) j * nr + i, ct = (size_t) i * nr + j;
				if (pair_y(yc, c, ct) < 0) continue;
				f(t, c, pair_v(yc, yn, c, ct), xz[c], acc);
			}
			return;
		}
		for (int i = 0; i < nr; i++) {
			const size_t c = (size_t) j * nr + i;
			if (yc[c] < 0 || (one && i == j)) continue;
			f(t, c, yn[c], xz[c], acc);
		}
	});
	std::vector<double> tot(nacc, 0.0);
	for (size_t u = 0; u < (size_t) T * nc; u++)
		for (int k = 0; k < nacc; k++) tot[k] += part[u * nacc + k];
	return tot;
}

// Z and EZ move together by u(t, i, j, c) on every cell; exp(z) of the observed cells afresh
template <class Fn> inline void pois_shift(const cdata& D, cstate& S, arma::cube& EZc, fwork& F, int threads, Fn&& u) {
	const int nr = D.nr, nc = D.nc;
	core_for(D.T * nc, threads, [&](int w) {
		const int t = w / nc, j = w % nc;
		double* Z = S.Z.slice(t).memptr();
		double* E = EZc.slice(t).memptr();
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		double* xz = F.exz.data() + (size_t) t * D.ncell;
		const double lo = pois_off(D, t);
		const bool fin = std::isfinite(lo);
		for (int i = 0; i < nr; i++) {
			const size_t c = (size_t) j * nr + i;
			const double sh = u(t, i, j, c);
			Z[c] += sh;
			E[c] += sh;
			if (fin && (yc[c] >= 0 || (D.sym && yc[(size_t) i * nr + j] >= 0))) xz[c] = std::exp(Z[c] + lo);
		}
	});
}

// log density of x under the gaussian with mean m and precision L L', up to a constant
inline double pois_lq(const vec& x, const vec& m, const mat& H, const mat& L) {
	const vec e = x - m;
	return -0.5 * arma::as_scalar(e.t() * H * e) + arma::accu(arma::log(L.diag()));
}

// static coefficients (and a moving intercept's whole path) with the latent array: beta + d and
// Z + X d, so Z - EZ is unchanged and only the coefficient prior and the poisson terms move;
// gaussian proposal at a newton step from the current state, the reverse one from the proposed
// state, exact metropolis-hastings acceptance
template <class RNG> void pois_coef_move(const cdata& D, const cprior& P, cstate& S, arma::cube& EZc, fwork& F, RNG& g,
	int threads) {
	const int p = D.p, T = D.T;
	if (p == 0 || D.nd > 0 || D.pa >= 0) return;
	std::vector<int> sl;
	if (D.dyn_ab) sl = D.xk;
	else
		for (int k = 0; k < p; k++) sl.push_back(k);
	const bool path = D.dyn_ab && D.dyn_b0;
	const int ns = (int) sl.size(), K = ns + (path ? 1 : 0);
	if (K == 0) return;
	// prior precision over the directions and the current value less the prior mean
	mat Pk(K, K, arma::fill::zeros);
	vec bc(K, arma::fill::zeros);
	if (ns > 0) {
		const mat& P0 = D.dyn_ab ? P.iV0x : P.iV0;
		if ((int) P0.n_rows != ns || (int) P0.n_cols != ns) return;
		Pk.submat(0, 0, ns - 1, ns - 1) = P.beta_s2 ? mat(P0 / S.s2) : P0;
		for (int q = 0; q < ns; q++) bc(q) = S.beta(sl[q]) - (D.dyn_ab ? 0.0 : P.m0(sl[q]));
	}
	if (path) {
		Pk(ns, ns) = 1.0 / P.b0_var;
		bc(ns) = S.b0(0) - P.b0_mean;
	}
	// the directions' values in each period (a constant-one slice and the intercept path: 1)
	std::vector<const double*> xs((size_t) T * K, nullptr);
	for (int t = 0; t < T; t++)
		for (int q = 0; q < ns; q++)
			if (!D.one[sl[q]]) xs[(size_t) t * K + q] = D.xp(t, sl[q]);
	auto xv = [&](int t, int q, size_t c) {
		const double* x = xs[(size_t) t * K + q];
		return x ? x[c] : 1.0;
	};
	// accumulators: gradient (K), lower triangle of the precision, log likelihood ratio
	const int nh = K * (K + 1) / 2, nacc = K + nh + 1;
	auto unpack = [&](const std::vector<double>& v, vec& gr, mat& H) {
		int h = K;
		for (int a = 0; a < K; a++) {
			gr(a) += v[a];
			for (int b = 0; b <= a; b++) {
				H(a, b) += v[h];
				if (b != a) H(b, a) += v[h];
				h++;
			}
		}
	};
	// gradient and precision of the log target at the current state
	vec g0 = -Pk * bc;
	mat H0 = Pk;
	unpack(pois_sum(D, F, threads, nacc, [&](int t, size_t c, double y, double ex, double* acc) {
		const double r = y - ex;
		int h = K;
		for (int a = 0; a < K; a++) {
			const double xa = xv(t, a, c);
			acc[a] += xa * r;
			for (int b = 0; b <= a; b++) acc[h++] += xa * xv(t, b, c) * ex;
		}
	}), g0, H0);
	mat L0;
	if (!chol_small(H0, L0)) return;
	const vec m0 = arma::solve(arma::trimatu(L0.t()), arma::solve(arma::trimatl(L0), g0));
	vec z(K);
	for (int q = 0; q < K; q++) z(q) = g.norm();
	const vec d = m0 + arma::solve(arma::trimatu(L0.t()), z);
	const double lq_f = pois_lq(d, m0, H0, L0);
	// log target ratio, gradient and precision at the proposed state
	const vec bn = bc + d;
	vec g1 = -Pk * bn;
	mat H1 = Pk;
	const std::vector<double> s1 = pois_sum(D, F, threads, nacc, [&](int t, size_t c, double y, double ex, double* acc) {
		double u = 0.0;
		for (int q = 0; q < K; q++) u += d(q) * xv(t, q, c);
		const double en = std::exp(S.Z.slice(t).memptr()[c] + u + pois_off(D, t));
		const double r = y - en;
		int h = K;
		for (int a = 0; a < K; a++) {
			const double xa = xv(t, a, c);
			acc[a] += xa * r;
			for (int b = 0; b <= a; b++) acc[h++] += xa * xv(t, b, c) * en;
		}
		acc[nacc - 1] += y * u - (en - ex);
	});
	unpack(s1, g1, H1);
	const double ll = s1[nacc - 1] - 0.5 * arma::as_scalar(bn.t() * Pk * bn) + 0.5 * arma::as_scalar(bc.t() * Pk * bc);
	mat L1;
	if (!std::isfinite(ll) || !chol_small(H1, L1)) return;
	const vec m1 = arma::solve(arma::trimatu(L1.t()), arma::solve(arma::trimatl(L1), g1));
	const double lq_r = pois_lq(vec(-d), m1, H1, L1);
	const double la = ll + lq_r - lq_f;
	if (!(la >= 0.0 || std::log(g.unif()) < la)) return;
	for (int q = 0; q < ns; q++) S.beta(sl[q]) += d(q);
	if (path) S.b0 += d(ns);
	const vec dd = d;
	pois_shift(D, S, EZc, F, threads, [&](int t, int i, int j, size_t c) {
		double u = path ? dd(ns) : 0.0;
		for (int q = 0; q < ns; q++) {
			const int k = sl[q];
			u += dd(q) * (D.one[k] ? 1.0 : D.xp(t, k)[c]);
		}
		return u;
	});
}

// moving effects with an intercept path: each deviation with its row (column) of the latent array
// in its period, the other deviations of the period and the intercept path keeping the sum at zero;
// exact draws along each translation (pois_trans_draw)
template <class RNG> void pois_dev_move(const cdata& D, const cprior& P, cstate& S, arma::cube& EZc, fwork& F, RNG& g,
	int threads) {
	if (!D.dyn_ab || !D.dyn_b0 || D.T < 2 || !(S.sig_ab > 0.0) || !(S.sig_b > 0.0)) return;
	const int nr = D.nr, nc = D.nc, T = D.T;
	const double v = S.sig_ab * S.sig_ab, r = S.rho_ab, sb2 = S.sig_b * S.sig_b;
	vec fv, qv;
	ab_trans(D, r, fv, qv);
	// deviations' path precision at unit variance: diagonal at t and row t times a path
	auto qtt = [&](int t) {
		double q = t == 0 ? 1.0 - r * r : 1.0 / qv(t);
		if (t + 1 < T) q += fv(t + 1) * fv(t + 1) / qv(t + 1);
		return q;
	};
	auto qx = [&](const mat& dm, int i, int t) {
		double s = t == 0 ? (1.0 - r * r) * dm(i, 0) : (dm(i, t) - fv(t) * dm(i, t - 1)) / qv(t);
		if (t + 1 < T) s -= fv(t + 1) * (dm(i, t + 1) - fv(t + 1) * dm(i, t)) / qv(t + 1);
		return s;
	};
	// intercept path's prior at t: precision and gradient of the log density
	auto btt = [&](int t) {
		double q = t == 0 ? 1.0 / P.b0_var : 0.0;
		if (t > 0) q += 1.0 / (sb2 * D.gap[t - 1]);
		if (t + 1 < T) q += 1.0 / (sb2 * D.gap[t]);
		return q;
	};
	auto bgr = [&](int t) {
		double s = t == 0 ? -(S.b0(0) - P.b0_mean) / P.b0_var : 0.0;
		if (t > 0) s -= (S.b0(t) - S.b0(t - 1)) / (sb2 * D.gap[t - 1]);
		if (t + 1 < T) s += (S.b0(t + 1) - S.b0(t)) / (sb2 * D.gap[t]);
		return s;
	};
	F.ex = F.exz;
	mat dr(nr, T, arma::fill::zeros), dc(nc, T, arma::fill::zeros);
	// one side: deviation m(i, t) + d, the others of period t - d / n, intercept path at t + c0 d
	auto side = [&](mat& dm, int n, double c0, int t, const vec& SS, const vec& YY, int i) {
		double cq = 0.0;
		for (int k = 0; k < n; k++) cq += qx(dm, k, t);
		const double A = qtt(t) * (1.0 - 1.0 / n) / v + c0 * c0 * btt(t);
		const double B = -(qx(dm, i, t) - cq / n) / v + c0 * bgr(t);
		const double d = pois_trans_draw(g, A, B, YY(i), SS(i));
		if (d == 0.0) return 0.0;
		dm.col(t) -= d / n;
		dm(i, t) += d;
		S.b0(t) += c0 * d;
		return d;
	};
	for (int t = 0; t < T; t++) {
		double* ex = F.ex.data() + (size_t) t * D.ncell;
		const signed char* yc = D.yc.data() + (size_t) t * D.ncell;
		const double* yn = D.yn.data() + (size_t) t * D.ncell;
		const bool fin = std::isfinite(pois_off(D, t));
		if (D.sym) {
			if (!D.rvar) continue;
			vec SR(nr, arma::fill::zeros), YR(nr, arma::fill::zeros);
			for (int j = 0; j < nr; j++)
				for (int i = 0; i < j; i++) {
					const size_t c = (size_t) j * nr + i, ct = (size_t) i * nr + j;
					if (!fin || pair_y(yc, c, ct) < 0) continue;
					SR(i) += ex[c];
					SR(j) += ex[c];
					const double y = pair_v(yc, yn, c, ct);
					YR(i) += y;
					YR(j) += y;
				}
			for (int i = 0; i < nr; i++) {
				const double d = side(S.da, nr, 2.0 / nr, t, SR, YR, i);
				if (d == 0.0) continue;
				dr(i, t) += d;
				const double ed = std::exp(d);
				for (int k = 0; k < nr; k++) {
					if (k == i) continue;
					const size_t c = (size_t) k * nr + i;
					const size_t cu = k > i ? c : (size_t) i * nr + k;
					const size_t cl = k > i ? (size_t) i * nr + k : c;
					if (!fin || pair_y(yc, cu, cl) < 0) continue;
					const double nv = ex[cu] * ed;
					SR(k) += nv - ex[cu];
					ex[cu] = nv;
				}
				SR(i) *= ed;
			}
			continue;
		}
		const bool one = !D.two;
		if (D.rvar) {
			vec SR(nr, arma::fill::zeros), YR(nr, arma::fill::zeros);
			for (int j = 0; fin && j < nc; j++)
				for (int i = 0; i < nr; i++) {
					const size_t c = (size_t) j * nr + i;
					if (yc[c] < 0 || (one && i == j)) continue;
					SR(i) += ex[c];
					YR(i) += yn[c];
				}
			for (int i = 0; i < nr; i++) {
				const double d = side(S.da, nr, 1.0 / nr, t, SR, YR, i);
				if (d == 0.0) continue;
				dr(i, t) += d;
				const double ed = std::exp(d);
				for (int j = 0; j < nc; j++) ex[(size_t) j * nr + i] *= ed;
			}
		}
		if (D.cvar) {
			vec SC(nc, arma::fill::zeros), YC(nc, arma::fill::zeros);
			for (int j = 0; fin && j < nc; j++)
				for (int i = 0; i < nr; i++) {
					const size_t c = (size_t) j * nr + i;
					if (yc[c] < 0 || (one && i == j)) continue;
					SC(j) += ex[c];
					YC(j) += yn[c];
				}
			for (int j = 0; j < nc; j++) {
				const double d = side(S.db, nc, 1.0 / nc, t, SC, YC, j);
				if (d == 0.0) continue;
				dc(j, t) += d;
				const double ed = std::exp(d);
				double* exj = ex + (size_t) j * nr;
				for (int i = 0; i < nr; i++) exj[i] *= ed;
			}
		}
	}
	if (D.sym) {
		S.db = S.da;
		pois_shift(D, S, EZc, F, threads, [&](int t, int i, int j, size_t) { return dr(i, t) + dr(j, t); });
	} else
		pois_shift(D, S, EZc, F, threads, [&](int t, int i, int j, size_t) { return dr(i, t) + dc(j, t); });
}

// moving effects with an intercept path: every deviation and sig_ab times e^s with the latent array
// carried along; the deviations' prior is invariant up to its scale, so the target in s is the
// prior of sig_ab^2 (with the cap), its jacobian and the poisson terms; proposals as in
// pois_coef_move, exact acceptance
template <class RNG> void pois_dsc_move(const cdata& D, const cprior& P, cstate& S, arma::cube& EZc, fwork& F, RNG& g,
	int threads) {
	if (!D.dyn_ab || !D.dyn_b0 || !(S.sig_ab > 0.0)) return;
	const int nr = D.nr;
	const double v = S.sig_ab * S.sig_ab, a = P.sab_shape, bv = P.sab_scale / v;
	const double cap = P.ab_cap * (P.cap_s2 ? S.s2 : 1.0);
	const double smax = cap < inf_d ? 0.5 * std::log(cap * (1.0 - S.rho_ab * S.rho_ab) / v) : inf_d;
	auto del = [&](int t, size_t c) { return S.da(c % nr, t) + S.db(c / nr, t); };
	// gradient and curvature of the log target in s at the current state (s = 0)
	const std::vector<double> s0 = pois_sum(D, F, threads, 2, [&](int t, size_t c, double y, double ex, double* acc) {
		const double dl = del(t, c), r = y - ex;
		acc[0] += r * dl;
		acc[1] += ex * dl * dl - r * dl;
	});
	const double G0 = -2.0 * a + 2.0 * bv + s0[0], H0 = 4.0 * bv + s0[1];
	if (!(H0 > 0.0)) return;
	const double m0 = G0 / H0, s = m0 + g.norm() / std::sqrt(H0);
	const double lq_f = -0.5 * (s - m0) * (s - m0) * H0 + 0.5 * std::log(H0);
	if (!(s < smax)) return;
	const double es = std::exp(s), e2 = std::exp(-2.0 * s);
	const std::vector<double> s1 = pois_sum(D, F, threads, 3, [&](int t, size_t c, double y, double ex, double* acc) {
		const double dl = del(t, c), u = (es - 1.0) * dl, du = es * dl;
		const double en = std::exp(S.Z.slice(t).memptr()[c] + u + pois_off(D, t)), r = y - en;
		acc[0] += y * u - (en - ex);
		acc[1] += r * du;
		acc[2] += en * du * du - r * du;
	});
	const double ll = -2.0 * a * s - bv * (e2 - 1.0) + s1[0];
	const double G1 = -2.0 * a + 2.0 * bv * e2 + s1[1], H1 = 4.0 * bv * e2 + s1[2];
	if (!std::isfinite(ll) || !(H1 > 0.0)) return;
	const double m1 = G1 / H1;
	const double lq_r = -0.5 * (-s - m1) * (-s - m1) * H1 + 0.5 * std::log(H1);
	const double la = ll + lq_r - lq_f;
	if (!(la >= 0.0 || std::log(g.unif()) < la)) return;
	pois_shift(D, S, EZc, F, threads, [&](int t, int i, int j, size_t) { return (es - 1.0) * (S.da(i, t) + S.db(j, t)); });
	S.da *= es;
	S.db *= es;
	S.sig_ab *= es;
}

#endif
