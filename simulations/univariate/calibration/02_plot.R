# Run with Rscript or source(); settings can be overridden with BOOTEI_* variables.
local({
    script_path <- function() {
        paths <- Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
        if (length(paths)) return(normalizePath(tail(paths, 1L)[[1L]], mustWork = TRUE))
        arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
        if (length(arg)) return(normalizePath(sub("^--file=", "", arg[1L]), mustWork = TRUE))
        stop("Run this script with source() or Rscript.", call. = FALSE)
    }
    OUTPUT_DIR <- dirname(script_path())
    suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
    state <- readRDS(file.path(OUTPUT_DIR, "results.rds"))
    if (!isTRUE(state$complete)) stop("Run 01_simulate.R to completion first.")
    d <- state$results
    alpha <- state$config$alpha
    METHODS <- c("Classic", "Randomized", "BOOTEI")
    COLOURS <- c(Classic = "#666666", Randomized = "#0072B2", BOOTEI = "#D55E00")
    LINES <- c(Classic = "longdash", Randomized = "dotted", BOOTEI = "solid")
    SHAPES <- c(Classic = 1, Randomized = 5, BOOTEI = 16)
    theme_paper <- function() theme_classic(base_size = 10) + theme(
        axis.line = element_line(linewidth = .35), axis.ticks = element_line(linewidth = .35),
        axis.text = element_text(colour = "black", size = 9),
        plot.title = element_text(hjust = .5, size = 10.5),
        legend.position = "bottom", legend.title = element_blank(),
        legend.key.width = grid::unit(1.1, "cm"), plot.margin = margin(7, 7, 9, 7))
    METHODS <- c("Classic", "BOOTEI", "Randomized", "Mid-p", "Fisher", "Asymptotic")
    COLOURS <- c(COLOURS, `Mid-p` = "#009E73", Fisher = "#CC79A7", Asymptotic = "#000000")
    LINES <- c(LINES, `Mid-p` = "dotdash", Fisher = "twodash", Asymptotic = "dashed")
    SHAPES <- c(SHAPES, `Mid-p` = 17, Fisher = 18, Asymptotic = 8)
    columns <- c(Classic = "p_classic", BOOTEI = "p_bootei", Randomized = "p_randomized",
                 `Mid-p` = "p_midp", Fisher = "p_fisher", Asymptotic = "p_asymptotic")
    null <- d[d$scenario == "H0", ]
    # DKW envelope about the uniform CDF, identical interpretation to the old plot.
    eps <- sqrt(log(2 / .05) / (2 * nrow(null)))
    envelope <- data.frame(p = seq(0, 1, length.out = 1001))
    envelope$low <- pmax(0, envelope$p - eps)
    envelope$high <- pmin(1, envelope$p + eps)
    ecdf_panel <- function(method, index) {
        z <- data.frame(p = null[[columns[[method]]]])
        ggplot(z, aes(p)) +
            geom_ribbon(data = envelope, aes(x = p, ymin = low, ymax = high),
                inherit.aes = FALSE, fill = COLOURS[[method]], alpha = .13) +
            geom_abline(intercept = 0, slope = 1, colour = "grey45", linetype = "dashed", linewidth = .5) +
            stat_ecdf(geom = "step", colour = COLOURS[[method]],
                      linetype = LINES[[method]], linewidth = .8) +
            scale_x_continuous(breaks = seq(0, 1, .25)) +
            scale_y_continuous(breaks = seq(0, 1, .25)) + coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
            labs(title = method, x = if (index > 3L) "Nominal level" else NULL,
                 y = if (index %% 3L == 1L) "Empirical null CDF" else NULL) + theme_paper()
    }
    summary <- do.call(rbind, lapply(METHODS, function(method)
        do.call(rbind, lapply(c("H1", "H0"), function(scenario) {
            pv <- d[[columns[[method]]]][d$scenario == scenario]
            rejections <- sum(pv <= alpha)
            ci <- binom.test(rejections, length(pv), conf.level = .95)$conf.int
            data.frame(Method = method, Metric = if (scenario == "H1") "Power" else "Type I error",
                       estimate = rejections / length(pv), low = ci[1], high = ci[2],
                       n_reps = length(pv))
        }))))
    summary$Method <- factor(summary$Method, levels = METHODS)
    metric_panel <- function(metric) {
        z <- summary[summary$Metric == metric, ]
        p <- ggplot(z, aes(Method, estimate, colour = Method, shape = Method))
        if (metric == "Type I error") p <- p + geom_hline(yintercept = alpha,
            linetype = "dashed", linewidth = .45, colour = "grey35")
        p + geom_errorbar(aes(ymin = low, ymax = high), width = .15, linewidth = .6) +
            geom_point(size = 2.5, stroke = .75) +
            scale_colour_manual(values = COLOURS, limits = METHODS, guide = "none") +
            scale_shape_manual(values = SHAPES, limits = METHODS, guide = "none") +
            scale_y_continuous(limits = c(0, if (metric == "Power") 1 else
                min(1, max(.10, ceiling(max(z$high) * 100) / 100)))) +
            labs(x = NULL, y = metric) + theme_paper() +
            theme(axis.text.x = element_text(angle = 35, hjust = 1))
    }
    top <- wrap_plots(lapply(seq_along(METHODS), function(i) ecdf_panel(METHODS[i], i)), ncol = 3)
    bottom <- wrap_plots(metric_panel("Power"), metric_panel("Type I error"), ncol = 2)
    figure <- wrap_plots(top, bottom, ncol = 1, heights = c(2, 1))
    ggsave(file.path(OUTPUT_DIR, "calibration_n19.pdf"), figure, width = 10, height = 9.3)
    print(summary, row.names = FALSE)
    message("Saved ", file.path(OUTPUT_DIR, "calibration_n19.pdf"))
})
