// no floating-point contraction in this file: the draws do not depend on the compiler's default
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
// marks a forked process (chains run in forked children); see resolve_threads() in ae_kernels.h
#include <Rcpp.h>
#if !defined(_WIN32)
#include <pthread.h>
#endif

namespace {

bool forked = false;

#if !defined(_WIN32)
void on_fork_child() { forked = true; }

struct fork_mark {
	fork_mark() { pthread_atfork(nullptr, nullptr, on_fork_child); }
};
fork_mark mark;
#endif

} // namespace

bool lame_forked_child() { return forked; }

// true in a process forked from another, for the workers of a fast fit (.ame_core_workers)
// [[Rcpp::export(rng = false)]]
bool ae_forked_child_cpp() { return forked; }
