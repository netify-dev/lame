# seconds on a clock that is never set back: the system's uptime where it can be read (Linux), else R's
# elapsed time. The time budget of a fit (max_seconds) runs on such a clock. The wall clock that
# proc.time() reads is corrected in steps on some machines (a virtual machine kept in time by its host:
# steps of 1.3 s every half minute were measured on the machine of the release gate), and an interval
# that holds a step looks shorter by it
steady_seconds = function() {
	up = tryCatch(suppressWarnings(as.numeric(scan("/proc/uptime", what = "", n = 1L, quiet = TRUE))), error = function(e) NA_real_)
	if (length(up) == 1L && is.finite(up)) up else proc.time()[["elapsed"]]
}

# R arms an elapsed limit (setTimeLimit()) as its elapsed time, read on the wall clock since the session
# started, plus the limit, and reads a sum of zero or less as "no limit". In a young session whose wall
# clock was set back by more than its age the sum is below zero: a limit of a second is not armed, and
# the run it should stop goes to its end with no error (R alone does this, seen 2026-12-18 on the
# machine of the release gate, whose clock was set back 2.9 s every half minute: the first limit of a
# test file was lost in three gates). Waits until R's elapsed time is `above` seconds, more than one
# such step, so a limit set next is armed; TRUE when it is
elapsed_clock_ready = function(above = 4, wait = 30) {
	t0 = steady_seconds()
	while (proc.time()[["elapsed"]] < above && steady_seconds() - t0 < wait) Sys.sleep(0.1)
	invisible(proc.time()[["elapsed"]] >= above)
}

# skips the test when the limit of `secs` just set cannot have been armed (elapsed_clock_ready())
skip_if_limit_unarmed = function(secs) {
	if (proc.time()[["elapsed"]] + secs > 0) return(invisible(FALSE))
	setTimeLimit()
	testthat::skip("R's elapsed clock is below zero (the wall clock was set back): no time limit can be armed")
}
