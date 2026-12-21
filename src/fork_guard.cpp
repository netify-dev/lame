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
#include <unistd.h>
#endif

namespace {

bool forked = false;

#if !defined(_WIN32)
void on_fork_child() { forked = true; }

// the parent of a forked chain, taken when the chain starts (.lame_watch_parent); 0 when not watched
long watched_parent = 0;

struct fork_mark {
	fork_mark() { pthread_atfork(nullptr, nullptr, on_fork_child); }
};
fork_mark mark;
#endif

} // namespace

bool lame_forked_child() { return forked; }

// true in a forked chain whose parent has ended (killed, say): its work has no one to return to
bool lame_parent_gone() {
#if !defined(_WIN32)
	return watched_parent > 0 && static_cast<long>(getppid()) != watched_parent;
#else
	return false;
#endif
}

// a forked chain takes its parent's pid at its start; the core's interrupt check then ends the
// sampling once that parent is gone
// [[Rcpp::export(name = ".lame_watch_parent", rng = false)]]
void lame_watch_parent() {
#if !defined(_WIN32)
	if (forked) watched_parent = static_cast<long>(getppid());
#endif
}

// true in a forked chain whose parent is gone, for the chain to end itself (.lame_run_chains): the parent's
// return path, which waits for the parent's signal before it exits, would keep it asleep for ever
// [[Rcpp::export(name = ".lame_is_orphan", rng = false)]]
bool lame_is_orphan() { return lame_parent_gone(); }

// true in a process forked from another, for the workers of a fast fit (.ame_core_workers)
// [[Rcpp::export(rng = false)]]
bool ae_forked_child_cpp() { return forked; }
