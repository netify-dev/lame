#' Print methods for AME and LAME simulation objects
#'
#' @param x simulation object of class "ame.sim" or "lame.sim"
#' @param digits number of digits of the printed means (default 3).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return the simulation object invisibly
#' @author Shahryar Minhas
#' @method print ame.sim
#' @export
print.ame.sim <- function(x, digits = 3, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout({
		.sim_print_open("AME network simulations")
		cli::cli_li("{.field Networks simulated}: {.val {length(x$Y)}}")
		.sim_print_model(x)

		# dimensions
		if (length(x$Y) > 0) {
			# a simulated panel (a fast fit of several periods) holds one list of periods per network
			first <- x$Y[[1]]
			if (is.list(first)) first <- first[[1L]]
			.sim_print_dims(dim(first), x$mode)
		}

		if (!is.null(x$Z)) .sim_print_latent()
		cli::cli_end()

		cli::cli_alert_info("Access networks: {.code x$Y[[i]]}")

		# mean of the first few networks: the density of a binary family
		if (length(x$Y) > 0) {
			means <- vapply(x$Y[1:min(5, length(x$Y))], function(y) mean(unlist(y), na.rm = TRUE), numeric(1))
			cli::cli_text("")
			cli::cli_text("{.field {if (identical(x$family, 'binary')) 'Density' else 'Mean'}} (first {min(5, length(x$Y))} networks): {.val {round(means, digits)}}")
		}
	})
	invisible(x)
}


#' @rdname print.ame.sim
#' @method print lame.sim
#' @export
print.lame.sim <- function(x, digits = 3, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout({
		.sim_print_open("LAME longitudinal network simulations")
		cli::cli_li("{.field Trajectories simulated}: {.val {length(x$Y)}}")
		cli::cli_li("{.field Time periods}: {.val {x$n_time}} per trajectory")
		.sim_print_model(x)

		# dimensions
		if (length(x$Y) > 0 && length(x$Y[[1]]) > 0) {
			.sim_print_dims(dim(x$Y[[1]][[1]]), x$mode)
		}

		if (!is.null(x$Z)) .sim_print_latent()
		cli::cli_end()

		total_nets <- length(x$Y) * x$n_time
		cli::cli_text("")
		cli::cli_alert_success("Total networks generated: {.strong {total_nets}}")
		# mean of each period of the first trajectory: the density of a binary family
		if (length(x$Y) > 0 && length(x$Y[[1]]) > 0) {
			means <- vapply(x$Y[[1]], function(y) mean(unlist(y), na.rm = TRUE), numeric(1))
			cli::cli_text("{.field {if (identical(x$family, 'binary')) 'Density' else 'Mean'}} by period (first trajectory): {.val {round(means, digits)}}")
		}

		cli::cli_text("")
		cli::cli_alert_info("Access trajectories: {.code x$Y[[i]][[t]]}")
		cli::cli_text("  {cli::symbol$arrow_right} {.emph i} = trajectory index (1-{length(x$Y)})")
		cli::cli_text("  {cli::symbol$arrow_right} {.emph t} = time index (1-{x$n_time})")
	})
	invisible(x)
}


#' Summary method for AME simulations
#'
#' @param object simulation object of class "ame.sim"
#' @param digits number of digits of the printed statistics (default 4).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return summary statistics invisibly
#' @importFrom stats quantile
#' @method summary ame.sim
#' @export
summary.ame.sim <- function(object, digits = 4, ...) {
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_refuse_dots(list(...), "summary")
	x <- object
	.lame_cli_stdout({
		cli::cli_h2("Summary of AME network simulations")

		cli::cli_alert_info("Simulations: {.val {length(x$Y)}}, Family: {.emph {x$family}}, Mode: {.emph {x$mode}}")

		# density statistics
		if (x$family == "binary") {
			densities <- sapply(x$Y, function(y) {
				sum(y == 1, na.rm = TRUE) / sum(!is.na(y))
			})

			cli::cli_text("")
			cli::cli_text("{style_bold('Network density statistics:')}")

			q <- quantile(densities, c(0.025, 0.25, 0.5, 0.75, 0.975))

			cli::cli_ul()
			cli::cli_li("Mean: {.val {round(mean(densities), digits)}} (SD: {.val {round(sd(densities), digits)}})")
			cli::cli_li("Range: [{.val {round(min(densities), digits)}}, {.val {round(max(densities), digits)}}]")
			cli::cli_li("95% CI: [{.val {round(q[1], digits)}}, {.val {round(q[5], digits)}}]")
			cli::cli_li("IQR: [{.val {round(q[2], digits)}}, {.val {round(q[4], digits)}}]")
			cli::cli_end()

			cli::cli_text("")
			cli::cli_text("{style_bold('Density distribution:')}")

			# text histogram of densities
			hist_data <- cut(densities, breaks = 10)
			hist_table <- table(hist_data)
			max_count <- max(hist_table)

			for (i in 1:length(hist_table)) {
				bar_length <- round(30 * hist_table[i] / max_count)
				bar <- paste(rep("\u2588", bar_length), collapse = "")
				range_label <- names(hist_table)[i]
				cli::cli_text("  {.field {sprintf('%-15s', range_label)}} {bar} {.val {hist_table[i]}}")
			}
		}

		# continuous values
		if (x$family == "normal") {
			means <- sapply(x$Y, mean, na.rm = TRUE)
			# vectorise so each network's variance is a scalar, not a covariance matrix
			vars <- sapply(x$Y, function(m) stats::var(as.vector(m), na.rm = TRUE))

			cli::cli_text("")
			cli::cli_text("{style_bold('Network value statistics:')}")

			cli::cli_ul()
			cli::cli_li("Mean across networks: {.val {round(mean(means), digits)}} (SD: {.val {round(sd(means), digits)}})")
			cli::cli_li("Variance across networks: {.val {round(mean(vars), digits)}} (SD: {.val {round(sd(vars), digits)}})")
			cli::cli_end()
		}

		if (x$family == "poisson") {
			edge_counts <- sapply(x$Y, sum, na.rm = TRUE)
			cli::cli_text("")
			cli::cli_text("{style_bold('Edge count statistics:')}")
			cli::cli_ul()
			cli::cli_li("Mean edges: {.val {round(mean(edge_counts), 1)}}")
			cli::cli_li("SD: {.val {round(sd(edge_counts), 1)}}")
			cli::cli_li("Range: [{.val {min(edge_counts)}}, {.val {max(edge_counts)}}]")
			cli::cli_end()
		}
	})
	invisible(list(
		n_sims = length(x$Y),
		mode = x$mode,
		family = x$family,
		densities = if (x$family == "binary") densities else NULL
	))
}


#' Summary method for LAME simulations
#'
#' @param object simulation object of class "lame.sim"
#' @param digits number of digits of the printed statistics (default 4).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return summary statistics
#' @method summary lame.sim
#' @export
summary.lame.sim <- function(object, digits = 4, ...) {
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_refuse_dots(list(...), "summary")
	x <- object
	.lame_cli_stdout({
		cli::cli_h2("Summary of LAME longitudinal network simulations")

		n_sims <- length(x$Y)
		n_time <- x$n_time

		cli::cli_alert_info("Trajectories: {.val {n_sims}}, Time periods: {.val {n_time}}, Family: {.emph {x$family}}, Mode: {.emph {x$mode}}")

		# binary: density over time
		if (x$family == "binary") {
			# rows are simulations, columns are periods
			density_matrix <- matrix(NA, n_sims, n_time)

			for (i in 1:n_sims) {
				for (t in 1:n_time) {
					y <- x$Y[[i]][[t]]
					density_matrix[i, t] <- sum(y == 1, na.rm = TRUE) / sum(!is.na(y))
				}
			}

			mean_density <- colMeans(density_matrix)
			sd_density <- apply(density_matrix, 2, sd)

			cli::cli_text("")
			cli::cli_text("{style_bold('Network density over time:')}")

			cli::cli_ul()
			cli::cli_li("Time 1: {.val {round(mean_density[1], digits)}} (SD: {.val {round(sd_density[1], digits)}})")
			if (n_time > 2) {
				mid_t <- floor(n_time / 2)
				cli::cli_li("Time {mid_t}: {.val {round(mean_density[mid_t], digits)}} (SD: {.val {round(sd_density[mid_t], digits)}})")
			}
			cli::cli_li("Time {n_time}: {.val {round(mean_density[n_time], digits)}} (SD: {.val {round(sd_density[n_time], digits)}})")
			cli::cli_end()

			# correlation of each trajectory's density with time
			time_vec <- 1:n_time
			trends <- apply(density_matrix, 1, function(d) {
				if (any(is.na(d))) return(NA)
				cor(d, time_vec)
			})

			mean_trend <- mean(trends, na.rm = TRUE)
			prop_increasing <- mean(trends > 0.1, na.rm = TRUE)
			prop_decreasing <- mean(trends < -0.1, na.rm = TRUE)

			cli::cli_text("")
			cli::cli_text("{style_bold('Temporal trends:')}")

			cli::cli_ul()
			cli::cli_li("Mean correlation with time: {.val {round(mean_trend, digits)}}")
			cli::cli_li("Proportion increasing: {.val {round(prop_increasing, digits)}} {col_green(paste0('(', round(prop_increasing*100, 1), '%)'))}")
			cli::cli_li("Proportion decreasing: {.val {round(prop_decreasing, digits)}} {col_red(paste0('(', round(prop_decreasing*100, 1), '%)'))}")
			cli::cli_li("Proportion stable: {.val {round(1 - prop_increasing - prop_decreasing, digits)}}")
			cli::cli_end()

			# text bars of the mean density per period
			if (n_time <= 20) {
				cli::cli_text("")
				cli::cli_text("{style_bold('Density trajectory (mean):')}")

				for (t in 1:n_time) {
					bar_val <- round(mean_density[t] * 20) # scale to about 20 characters
					bar <- paste(rep("\u2593", bar_val), collapse = "")
					time_label <- sprintf("T%02d", t)
					density_label <- sprintf("%.3f", mean_density[t])
					cli::cli_text("  {.field {time_label}}: {bar} {.val {density_label}}")
				}
			}
		}

		# continuous values
		if (x$family == "normal") {
			cli::cli_text("")
			cli::cli_text("{style_bold('Network value statistics over time:')}")

			mean_matrix <- matrix(NA, n_sims, n_time)
			for (i in 1:n_sims) {
				for (t in 1:n_time) {
					mean_matrix[i, t] <- mean(x$Y[[i]][[t]], na.rm = TRUE)
				}
			}

			mean_by_time <- colMeans(mean_matrix, na.rm = TRUE)

			cli::cli_ul()
			cli::cli_li("Mean at T1: {.val {round(mean_by_time[1], digits)}}")
			cli::cli_li("Mean at T{n_time}: {.val {round(mean_by_time[n_time], digits)}}")
			cli::cli_li("Overall mean: {.val {round(mean(mean_matrix, na.rm = TRUE), digits)}}")
			cli::cli_end()
		}

		cli::cli_text("")
		cli::cli_alert_success("Total networks generated: {.strong {n_sims * n_time}}")
	})
	invisible(list(
		n_sims = n_sims,
		n_time = n_time,
		mode = x$mode,
		family = x$family,
		density_matrix = if (x$family == "binary") density_matrix else NULL
	))
}

# heading, field style and bullet list of a simulation print; the style and the list stay open in the
# frame `.envir` of the print method until its cli_end() or its exit
.sim_print_open <- function(title, .envir = parent.frame()) {
	cli::cli_h1(title)
	cli::cli_div(theme = list(span.field = list(color = "blue", "font-weight" = "bold")), .envir = .envir)
	cli::cli_ul(.envir = .envir)
}

# list items of a simulation's print: its network mode, family and method
.sim_print_model <- function(x) {
	cli::cli_li("{.field Network mode}: {.emph {x$mode}}")
	cli::cli_li("{.field Model family}: {.emph {x$family}}")
	if (!is.null(x$method)) cli::cli_li("{.field Simulation}: {.emph {x$method}}")
}

# the list item of a simulated network's dimensions
.sim_print_dims <- function(dims, mode) {
	if (mode == "bipartite") {
		cli::cli_li("{.field Dimensions}: {.val {dims[1]}} {cli::symbol$times} {.val {dims[2]}} (bipartite)")
	} else {
		cli::cli_li("{.field Dimensions}: {.val {dims[1]}} {cli::symbol$times} {.val {dims[2]}}")
	}
}

# the list item noting the latent Z matrices
.sim_print_latent <- function() {
	cli::cli_li("{.field Latent Z matrices}: {col_green(cli::symbol$tick)} included")
}
