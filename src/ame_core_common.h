// numerical layer of the compiled core: random draws and small dense helpers
#ifndef LAME_AME_CORE_COMMON_H
#define LAME_AME_CORE_COMMON_H

#include <RcppArmadillo.h>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace amek {

using arma::mat;
using arma::vec;

const double inf_d = std::numeric_limits<double>::infinity();

typedef std::chrono::steady_clock clk;
inline double secs(clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); }

// random numbers

// ziggurat tables, 256 strips (marsaglia and tsang 2000), double precision
struct zig_tables {
	double x[257];
	double f[257];
	zig_tables() {
		const double r = 3.6541528853610088, v = 0.00492867323399;
		x[0] = v / std::exp(-0.5 * r * r);
		x[1] = r;
		for (int i = 1; i < 255; i++) x[i + 1] = std::sqrt(-2.0 * std::log(v / x[i] + std::exp(-0.5 * x[i] * x[i])));
		x[256] = 0.0;
		for (int i = 0; i <= 256; i++) f[i] = std::exp(-0.5 * x[i] * x[i]);
	}
};
const zig_tables zig;

// ziggurat tables for the standard exponential, 256 strips
struct zig_exp_tables {
	double x[257];
	double f[257];
	zig_exp_tables() {
		const double r = 7.69711747013104972, v = 0.0039496598225815571993;
		x[0] = v / std::exp(-r);
		x[1] = r;
		for (int i = 1; i < 255; i++) x[i + 1] = -std::log(v / x[i] + std::exp(-x[i]));
		x[256] = 0.0;
		for (int i = 0; i <= 256; i++) f[i] = std::exp(-x[i]);
	}
};
const zig_exp_tables zige;

// xoshiro256++ with ziggurat normals; one stream per column block of Z, cache-line aligned
struct alignas(64) xo_rng {
	uint64_t s[4];
	static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
	void seed(uint64_t x) {
		for (int i = 0; i < 4; i++) {
			uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
			z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
			z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
			s[i] = z ^ (z >> 31);
		}
	}
	inline uint64_t next() {
		const uint64_t result = rotl(s[0] + s[3], 23) + s[0];
		const uint64_t t = s[1] << 17;
		s[2] ^= s[0];
		s[3] ^= s[1];
		s[1] ^= s[2];
		s[0] ^= s[3];
		s[2] ^= t;
		s[3] = rotl(s[3], 45);
		return result;
	}
	// uniform on the open interval (0, 1)
	inline double unif() { return ((double) (next() >> 11) + 0.5) * 0x1.0p-53; }
	inline double expo() {
		for (;;) {
			const uint64_t u = next();
			const int i = (int) (u & 0xFF);
			const double x = (double) (u >> 11) * 0x1.0p-53 * zige.x[i];
			if (x < zige.x[i + 1]) return x;
			if (i == 0) return zige.x[1] + expo();
			if (zige.f[i] + unif() * (zige.f[i + 1] - zige.f[i]) < std::exp(-x)) return x;
		}
	}
	inline double norm() {
		for (;;) {
			const uint64_t u = next();
			const int i = (int) (u & 0xFF);
			const double sgn = (u & 0x100) ? -1.0 : 1.0;
			const double x = (double) (u >> 11) * 0x1.0p-53 * zig.x[i];
			if (x < zig.x[i + 1]) return sgn * x;
			if (i == 0) {
				double xx, yy;
				do {
					xx = -std::log(unif()) / zig.x[1];
					yy = -std::log(unif());
				} while (yy + yy < xx * xx);
				return sgn * (zig.x[1] + xx);
			}
			if (zig.f[i] + unif() * (zig.f[i + 1] - zig.f[i]) < std::exp(-0.5 * x * x)) return sgn * x;
		}
	}
};

// truncated standard normal draws (exact rejection samplers)

// gamma(shape, 1) (marsaglia and tsang 2000; shape below 1 by the power of a uniform)
template <class RNG> inline double rgamma1(RNG& g, double shape) {
	if (shape < 1.0) return rgamma1(g, shape + 1.0) * std::pow(g.unif(), 1.0 / shape);
	const double d = shape - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
	for (;;) {
		double x, v;
		do {
			x = g.norm();
			v = 1.0 + c * x;
		} while (v <= 0.0);
		v = v * v * v;
		const double u = g.unif();
		if (u < 1.0 - 0.0331 * x * x * x * x) return d * v;
		if (std::log(u) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v;
	}
}

// inverse gamma draw 1 / gamma(shape, rate)
template <class RNG> inline double rinvgamma(RNG& g, double shape, double rate) { return rate / rgamma1(g, shape); }

// poisson(lambda): inversion below 10, the transformed rejection of hormann (1993) above
template <class RNG> inline double rpois1(RNG& g, double lambda) {
	if (!(lambda > 0.0)) return lambda == 0.0 ? 0.0 : NAN;
	if (lambda < 10.0) {
		const double el = std::exp(-lambda);
		double k = 0.0, prod = g.unif();
		while (prod > el) {
			prod *= g.unif();
			k += 1.0;
		}
		return k;
	}
	const double slam = std::sqrt(lambda), loglam = std::log(lambda);
	const double b = 0.931 + 2.53 * slam, a = -0.059 + 0.02483 * b, invalpha = 1.1239 + 1.1328 / (b - 3.4);
	const double vr = 0.9277 - 3.6224 / (b - 2.0);
	for (;;) {
		const double u = g.unif() - 0.5, v = g.unif(), us = 0.5 - std::fabs(u);
		const double k = std::floor((2.0 * a / us + b) * u + lambda + 0.43);
		if (us >= 0.07 && v <= vr) return k;
		if (k < 0.0 || (us < 0.013 && v > us)) continue;
		if (std::log(v) + std::log(invalpha) - std::log(a / (us * us) + b) <= -lambda + k * loglam - std::lgamma(k + 1.0)) return k;
	}
}

// x ~ N(0, 1) given x > a: normal rejection for a <= 0, robert (1995) exponential proposal above
template <class RNG> inline double rtn_lower(RNG& g, double a) {
	if (a <= 0.0) {
		for (;;) {
			const double x = g.norm();
			if (x > a) return x;
		}
	}
	const double lam = 0.5 * (a + std::sqrt(a * a + 4.0));
	for (;;) {
		const double x = a + g.expo() / lam;
		const double d = x - lam;
		if (g.expo() >= 0.5 * d * d) return x;
	}
}

// x ~ N(0, 1) given a < x < b
template <class RNG> inline double rtn_two(RNG& g, double a, double b) {
	if (!(b < inf_d)) {
		if (!(a > -inf_d)) return g.norm();
		return rtn_lower(g, a);
	}
	if (!(a > -inf_d)) return -rtn_lower(g, -b);
	if (a <= 0.0 && b >= 0.0) {
		if (b - a >= 2.5066282746310002) {
			for (;;) {
				const double x = g.norm();
				if (x >= a && x <= b) return x;
			}
		}
		for (;;) {
			const double x = a + (b - a) * g.unif();
			if (g.unif() <= std::exp(-0.5 * x * x)) return x;
		}
	}
	if (b < 0.0) return -rtn_two(g, -b, -a);
	// 0 < a < b
	const double sq = std::sqrt(a * a + 4.0);
	const double thr = (2.0 / (a + sq)) * std::exp(0.5 + 0.25 * (a * a - a * sq));
	if (b - a < thr) {
		for (;;) {
			const double x = a + (b - a) * g.unif();
			if (g.unif() <= std::exp(0.5 * (a * a - x * x))) return x;
		}
	}
	const double lam = 0.5 * (a + sq);
	for (;;) {
		const double x = a + g.expo() / lam;
		if (x > b) continue;
		const double d = x - lam;
		if (g.unif() <= std::exp(-0.5 * d * d)) return x;
	}
}

// z ~ N(m, s^2) restricted by y: 1 -> z > 0, 0 -> z < 0, -1 (missing) -> no restriction
template <class RNG> inline double draw_z(RNG& g, int y, double m, double s, double is) {
	if (y == 1) return m + s * rtn_lower(g, -m * is);
	if (y == 0) return m - s * rtn_lower(g, m * is);
	return m + s * g.norm();
}

inline bool sign_ok(int y, double z) { return y == 1 ? z > 0.0 : (y == 0 ? z < 0.0 : true); }

// ord as a uniform random order of 0, ..., ord.size() - 1 (Fisher-Yates from the last position)
template <class RNG> inline void shuffle_order(RNG& g, std::vector<int>& ord) {
	const int n = (int) ord.size();
	for (int i = 0; i < n; i++) ord[i] = i;
	for (int i = n - 1; i > 0; i--) {
		int j = (int) std::floor(g.unif() * (i + 1));
		if (j > i) j = i;
		std::swap(ord[i], ord[j]);
	}
}

// small dense helpers

// lower cholesky factor of a small positive definite matrix; false if not positive definite
inline bool chol_small(const mat& A, mat& L) {
	const int d = A.n_rows;
	L.zeros(d, d);
	for (int j = 0; j < d; j++) {
		double s = A(j, j);
		for (int k = 0; k < j; k++) s -= L(j, k) * L(j, k);
		if (!(s > 0.0)) return false;
		const double ljj = std::sqrt(s);
		L(j, j) = ljj;
		for (int i = j + 1; i < d; i++) {
			double t = A(i, j);
			for (int k = 0; k < j; k++) t -= L(i, k) * L(j, k);
			L(i, j) = t / ljj;
		}
	}
	return true;
}

// inverse of a small symmetric positive definite matrix through its cholesky factor
inline mat inv_spd(const mat& A) {
	const int d = A.n_rows;
	mat L;
	if (!chol_small(A, L)) return arma::inv(A);
	// inverse of the lower cholesky factor
	mat Li(d, d, arma::fill::zeros);
	for (int j = 0; j < d; j++) {
		Li(j, j) = 1.0 / L(j, j);
		for (int i = j + 1; i < d; i++) {
			double t = 0.0;
			for (int k = j; k < i; k++) t -= L(i, k) * Li(k, j);
			Li(i, j) = t / L(i, i);
		}
	}
	mat out(d, d);
	for (int i = 0; i < d; i++)
		for (int j = 0; j <= i; j++) {
			double t = 0.0;
			for (int k = i; k < d; k++) t += Li(k, i) * Li(k, j);
			out(i, j) = t;
			out(j, i) = t;
		}
	return out;
}

// wishart(nu, S0) by the bartlett decomposition (same law as amen's rwish(S0, nu))
template <class RNG> inline mat rwish(RNG& g, const mat& S0, double nu) {
	const int p = S0.n_rows;
	mat L;
	if (!chol_small(S0, L)) L = arma::chol(S0, "lower");
	mat A(p, p, arma::fill::zeros);
	for (int i = 0; i < p; i++) {
		A(i, i) = std::sqrt(2.0 * rgamma1(g, 0.5 * (nu - i)));
		for (int j = 0; j < i; j++) A(i, j) = g.norm();
	}
	mat LA = L * A;
	return LA * LA.t();
}

// entries g (diagonal) and d (off-diagonal) of Se^{-1/2}, Se = s2 [1 rho; rho 1]
// the dyadic correlation stays inside |rho| < 1 - rho_edge. Nearer the edge the pair whitening
// (1 - rho^2)^(-1/2) is so large that the terms it multiplies cancel below double precision (a data
// set the model reproduces exactly, whose residual pairs are symmetric, drives rho there and the
// coefficient and effect draws then fail); a proposal there is outside the support, an exact
// restriction of the prior that no fit away from the edge meets (R113)
constexpr double rho_edge = 1e-8;
inline bool rho_inside(double r) { return std::fabs(r) < 1.0 - rho_edge; }

inline void ise2(double s2, double rho, double& gg, double& dd) {
	const double l1 = 1.0 / std::sqrt(1.0 + rho), l2 = 1.0 / std::sqrt(1.0 - rho), sc = 1.0 / std::sqrt(s2);
	gg = 0.5 * (l1 + l2) * sc;
	dd = 0.5 * (l1 - l2) * sc;
}

} // namespace amek

#endif
