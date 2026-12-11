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
    long <- rbind(
        transform(d, Method = "Classic", rejection = as.numeric(p_classic <= alpha)),
        transform(d, Method = "Randomized", rejection = randomized_probability),
        transform(d, Method = "BOOTEI", rejection = as.numeric(p_bootei <= alpha)))
    summary <- do.call(rbind, lapply(split(long, interaction(long$k, long$n,
        long$scenario, long$Method, drop = TRUE)), function(z) {
            estimate <- mean(z$rejection)
            se <- if (nrow(z) > 1L) sd(z$rejection) / sqrt(nrow(z)) else 0
            data.frame(k = z$k[1], n = z$n[1], scenario = z$scenario[1],
                Method = z$Method[1], estimate = estimate,
                low = max(0, estimate - qnorm(.975) * se),
                high = min(1, estimate + qnorm(.975) * se))
        }))
    summary$Method <- factor(summary$Method, levels = METHODS)
    error_max <- min(1, max(.10, ceiling(max(summary$high[summary$scenario == "H0"]) * 100) / 100))
    panel <- function(k, power, left) {
        scenario <- if (power) "H1" else "H0"
        z <- summary[summary$k == k & summary$scenario == scenario, ]
        p <- ggplot(z, aes(n, estimate, colour = Method, fill = Method,
                           linetype = Method, shape = Method, group = Method))
        if (!power) p <- p + geom_hline(yintercept = alpha, linetype = "dashed",
                                        colour = "grey35", linewidth = .45)
        p <- p + geom_ribbon(aes(ymin = low, ymax = high), alpha = .13,
                             colour = NA, show.legend = FALSE) +
            geom_line(linewidth = .75) + geom_point(size = 1.9, stroke = .65) +
            scale_colour_manual(values = COLOURS, limits = METHODS) +
            scale_fill_manual(values = COLOURS, limits = METHODS, guide = "none") +
            scale_linetype_manual(values = LINES, limits = METHODS, guide = "none") +
            scale_shape_manual(values = SHAPES, limits = METHODS, guide = "none") +
            guides(colour = guide_legend(nrow = 1, override.aes = list(
                linetype = unname(LINES[METHODS]), shape = unname(SHAPES[METHODS])))) +
            scale_x_log10(breaks = if (max(z$n) > 100) c(10,20,50,100,200,500,1000) else sort(unique(z$n)),
                          labels = function(x) format(x, trim = TRUE, scientific = FALSE)) +
            labs(title = if (power) paste0(k, " x ", k) else NULL,
                 x = if (power) NULL else "Total sample size, n",
                 y = if (power) "Power" else "Type I error") + theme_paper()
        if (power) p <- p + scale_y_continuous(breaks = seq(0, 1, .2)) +
            coord_cartesian(ylim = c(0, 1)) +
            theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
        else p <- p + scale_y_continuous(breaks = sort(unique(c(alpha, pretty(c(0, error_max), 4)))),
                                        labels = function(x) sprintf("%.2f", x)) +
            coord_cartesian(ylim = c(0, error_max))
        if (!left) p <- p + theme(axis.title.y = element_text(colour = "transparent"),
            axis.text.y = element_text(colour = "transparent"),
            axis.ticks.y = element_line(colour = "transparent"))
        p
    }
    ks <- sort(unique(summary$k))
    figure <- wrap_plots(c(lapply(seq_along(ks), function(i) panel(ks[i], TRUE, i == 1L)),
        lapply(seq_along(ks), function(i) panel(ks[i], FALSE, i == 1L))),
        ncol = 3, heights = c(1, .8), guides = "collect") & theme(legend.position = "bottom")
    ggsave(file.path(OUTPUT_DIR, "chi2_power_size.pdf"), figure, width = 10, height = 5.3)
    message("Saved ", file.path(OUTPUT_DIR, "chi2_power_size.pdf"))
})
