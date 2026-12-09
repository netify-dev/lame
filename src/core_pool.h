// worker threads for the block loops of one core call; draws are the same at any number of threads
// plain threads, not OpenMP: libgomp cannot start a team in a forked chain
#ifndef LAME_CORE_POOL_H
#define LAME_CORE_POOL_H

#include <atomic>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>
#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

namespace amek {

inline void pool_pause() {
#if defined(__x86_64__) || defined(__i386__)
	_mm_pause();
#elif defined(__aarch64__)
	__asm__ __volatile__("yield");
#else
	std::this_thread::yield();
#endif
}

class block_pool {
public:
	explicit block_pool(int threads) {
		for (int k = 1; k < threads; k++) ws_.emplace_back([this] { work(); });
	}
	~block_pool() {
		stop_.store(true);
		{
			std::lock_guard<std::mutex> lk(m_);
		}
		cv_.notify_all();
		for (auto& w : ws_) w.join();
	}
	block_pool(const block_pool&) = delete;
	block_pool& operator=(const block_pool&) = delete;
	int size() const { return (int) ws_.size() + 1; }
	// f(b) for b = 0, ..., n - 1 over the calling thread and the workers; returns when all are done
	void run(int n, const std::function<void(int)>& f) {
		const int nw = (int) ws_.size();
		if (nw == 0 || n <= 1) {
			for (int b = 0; b < n; b++) f(b);
			return;
		}
		job_ = &f;
		n_ = n;
		next_.store(0);
		arrived_.store(0);
		gen_.fetch_add(1);
		if (sleepers_.load() > 0) {
			{
				std::lock_guard<std::mutex> lk(m_);
			}
			cv_.notify_all();
		}
		for (int b = next_.fetch_add(1); b < n; b = next_.fetch_add(1)) f(b);
		// every worker has left this job before the next one is set up
		while (arrived_.load() < nw) pool_pause();
	}

private:
	std::vector<std::thread> ws_;
	std::mutex m_;
	std::condition_variable cv_;
	std::atomic<unsigned> gen_{0};
	std::atomic<int> next_{0}, arrived_{0}, sleepers_{0};
	std::atomic<bool> stop_{false};
	const std::function<void(int)>* job_ = nullptr;
	int n_ = 0;
	void work() {
		unsigned seen = 0;
		for (;;) {
			// wait for the next job: spin a little, then sleep
			int spins = 0;
			while (gen_.load() == seen && !stop_.load()) {
				if (++spins < 20000) {
					pool_pause();
					continue;
				}
				std::unique_lock<std::mutex> lk(m_);
				sleepers_.fetch_add(1);
				cv_.wait(lk, [&] { return gen_.load() != seen || stop_.load(); });
				sleepers_.fetch_sub(1);
			}
			if (stop_.load()) return;
			seen = gen_.load();
			const std::function<void(int)>& f = *job_;
			const int n = n_;
			for (int b = next_.fetch_add(1); b < n; b = next_.fetch_add(1)) f(b);
			arrived_.fetch_add(1);
		}
	}
};

// the pool of the running core call (none outside one): the loops run serially without it
inline block_pool*& core_pool() {
	static block_pool* p = nullptr;
	return p;
}

template <class F> inline void core_for(int n, int threads, F&& f) {
	block_pool* p = core_pool();
	if (threads > 1 && p != nullptr && p->size() > 1) {
		const std::function<void(int)> g = std::forward<F>(f);
		p->run(n, g);
	} else {
		for (int b = 0; b < n; b++) f(b);
	}
}

// sets the pool of a core call for its lifetime
struct core_pool_scope {
	block_pool pool;
	explicit core_pool_scope(int threads) : pool(threads) { core_pool() = threads > 1 ? &pool : nullptr; }
	~core_pool_scope() { core_pool() = nullptr; }
};

} // namespace amek

#endif
