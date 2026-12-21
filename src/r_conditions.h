// R code and R's interrupt check run from C++: a user interrupt is caught and reported to the caller
// in C++; any other condition that ends the evaluation (an error, a time limit) unwinds the C++ frames
// (Rcpp::unwindProtect over R_UnwindProtect) and then reaches the R caller as R raised it
#ifndef LAME_R_CONDITIONS_H
#define LAME_R_CONDITIONS_H

#include <RcppArmadillo.h>
#include <chrono>

// a forked process whose parent has ended (src/fork_guard.cpp)
bool lame_parent_gone();

namespace lame_r {

struct guarded_eval {
	SEXP (*body)(void*);
	void* data;
	SEXP conds;
	bool interrupted;
};

inline SEXP guarded_on_interrupt(SEXP, void* p) {
	static_cast<guarded_eval*>(p)->interrupted = true;
	return R_NilValue;
}

inline SEXP guarded_try(void* p) {
	guarded_eval* x = static_cast<guarded_eval*>(p);
	return R_tryCatch(x->body, x->data, x->conds, guarded_on_interrupt, x, nullptr, nullptr);
}

// body(data) with R's interrupt condition caught: its value (NULL when interrupted), `interrupted` set
// when the user interrupted
inline SEXP guarded(SEXP (*body)(void*), void* data, bool& interrupted) {
	Rcpp::Shield<SEXP> conds(Rf_mkString("interrupt"));
	guarded_eval x{body, data, conds, false};
	SEXP out = Rcpp::unwindProtect(guarded_try, &x);
	interrupted = x.interrupted;
	return out;
}

// R looks at its time limits at every sixth check only (R_CheckTimeLimits skips five), so six checks
// make one that reads the clock: a limit then ends the run at the next check, not up to five later
inline SEXP check_body(void*) {
	for (int i = 0; i < 6; i++) R_CheckUserInterrupt();
	return R_NilValue;
}

// R's interrupt check: TRUE when the user interrupted, or when this is a forked chain whose parent
// process has ended (its parent was killed: the chain stops at its next check)
inline bool user_interrupt() {
	if (lame_parent_gone()) return true;
	bool hit = false;
	guarded(check_body, nullptr, hit);
	return hit;
}

inline SEXP eval_body(void* call) { return Rf_eval(static_cast<SEXP>(call), R_GlobalEnv); }

// the call evaluated in the global environment (as Rcpp::Function evaluates it): its value, NULL with
// `interrupted` set when the user interrupted. R code reads and writes the random-number state in
// .Random.seed, so the state is written there before the call and read back after it
inline SEXP call_guarded(SEXP call, bool& interrupted) {
	PutRNGstate();
	Rcpp::Shield<SEXP> out(guarded(eval_body, call, interrupted));
	GetRNGstate();
	return out;
}

// R's interrupt check spaced in time, for loops whose steps are short: at most once per `seconds`;
// a user interrupt is raised as R's interrupt condition where the call returns to R (as
// Rcpp::checkUserInterrupt raises it)
class spaced_check {
	std::chrono::steady_clock::time_point last;
	double seconds;
public:
	explicit spaced_check(double seconds_ = 0.1) : last(std::chrono::steady_clock::now()), seconds(seconds_) {}
	void operator()() {
		const auto now = std::chrono::steady_clock::now();
		if (std::chrono::duration<double>(now - last).count() < seconds) return;
		last = now;
		if (user_interrupt()) throw Rcpp::internal::InterruptedException();
	}
};

} // namespace lame_r

#endif
