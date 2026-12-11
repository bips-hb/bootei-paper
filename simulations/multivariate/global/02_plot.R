# Global power and type I error with 95% Wilson Monte Carlo intervals.

local({
  script_path <- function() {
    paths <- Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
    if (length(paths)) return(normalizePath(tail(paths, 1L)[[1L]], mustWork = TRUE))
    arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(arg)) return(normalizePath(sub("^--file=", "", arg[1L]), mustWork = TRUE))
    stop("Run this script with source() or Rscript.", call. = FALSE)
  }
  SCRIPT_DIR <- dirname(script_path())
  OUTPUT_DIR <- SCRIPT_DIR
  suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
  METHODS <- c("CLASSIC", "RANDOMIZED", "BOOTEI", "MEAN_OF_MAX")
  LABELS <- c(CLASSIC = "Classic", RANDOMIZED = "Randomized",
              BOOTEI = "BOOTEI (max of means)", MEAN_OF_MAX = "BOOTEI (mean of maxima)")
  COLOURS <- c(CLASSIC = "#666666", RANDOMIZED = "#0072B2",
               BOOTEI = "#D55E00", MEAN_OF_MAX = "#009E73")
  LINETYPES <- c(CLASSIC = "longdash", RANDOMIZED = "dotted",
                 BOOTEI = "solid", MEAN_OF_MAX = "dotdash")
  SHAPES <- c(CLASSIC = 1, RANDOMIZED = 5, BOOTEI = 16, MEAN_OF_MAX = 15)
  state <- readRDS(file.path(OUTPUT_DIR, "results.rds"))
  if (!isTRUE(state$complete) || !identical(state$methods, METHODS))
    stop("Run the matching simulation script to completion first.", call. = FALSE)
  d <- state$summary
  d$procedure <- factor(d$procedure, levels = METHODS)
  cfg <- state$config
  n_values <- 2L * cfg$n_per_group_grid
  if (!all(c("H0", "H1") %in% d$truth))
    stop("Expected both global-null and alternative simulation results.")
  null <- d[d$truth == "H0", , drop = FALSE]
  error_max <- min(1, max(.10, ceiling(max(null$ci_high)*110)/100))
  error_breaks <- sort(unique(c(cfg$alpha, pretty(c(0, error_max), 4))))
  error_breaks <- error_breaks[error_breaks >= 0 & error_breaks <= error_max]
  
  theme_paper <- function() {
    theme_classic(base_size = 10) + theme(
      panel.grid = element_blank(),
      axis.line = element_line(colour = "black", linewidth = .35),
      axis.ticks = element_line(colour = "black", linewidth = .35),
      axis.ticks.length = grid::unit(.12, "cm"),
      axis.text = element_text(colour = "black", size = 10.5),
      axis.title = element_text(colour = "black", size = 12),
      plot.title = element_text(hjust = .5, face = "plain", size = 12.5,
                                margin = margin(b = 5)),
      legend.position = "bottom", legend.title = element_blank(),
      legend.text = element_text(colour = "black", size = 10.5),
      legend.key.width = grid::unit(1.1, "cm"),
      legend.key.height = grid::unit(.45, "cm"),
      legend.spacing.x = grid::unit(.15, "cm"),
      plot.margin = margin(7, 7, 9, 7))
  }
  method_scales <- function() list(
    scale_colour_manual(
      values = COLOURS,
      limits = METHODS,
      breaks = METHODS,
      labels = unname(LABELS[METHODS]),
      drop = FALSE,
      guide = guide_legend(
        nrow = 1,
        byrow = TRUE,
        override.aes = list(
          linetype = unname(LINETYPES[METHODS]),
          shape = unname(SHAPES[METHODS]),
          linewidth = .75,
          size = 2.2
        )
      )
    ),
    scale_fill_manual(values = COLOURS, limits = METHODS, guide = "none"),
    scale_linetype_manual(values = LINETYPES, limits = METHODS, guide = "none"),
    scale_shape_manual(values = SHAPES, limits = METHODS, guide = "none")
  )
  
  panel <- function(m, power, left) {
    truth <- if (power) "H1" else "H0"
    z <- d[d$n_features == m & d$truth == truth, , drop = FALSE]
    z$estimate <- z$rejection_rate
    z$low <- z$ci_low
    z$high <- z$ci_high
    p <- ggplot(z, aes(n_total, estimate, colour = procedure, linetype = procedure,
                       shape = procedure, group = procedure))
    if (!power) p <- p + geom_hline(yintercept = cfg$alpha, linewidth = .45,
                                    linetype = "dashed", colour = "grey35")
    p <- p + geom_ribbon(aes(ymin = low, ymax = high, fill = procedure),
                         alpha = .13, colour = NA, show.legend = FALSE) +
      geom_line(linewidth = .75, lineend = "round") +
      geom_point(size = 1.9, stroke = .65) +
      scale_x_continuous(breaks = n_values, expand = expansion(mult = c(.04, .04))) +
      method_scales() + theme_paper() +
      labs(title = if (power) paste0("m = ", m) else NULL,
           x = if (power) NULL else "Total sample size, n",
           y = if (power) "Global power" else "Type I error")
    if (power) p <- p + scale_y_continuous(breaks = seq(0, 1, .2),
                                           labels = function(x) sprintf("%.1f", x),
                                           expand = expansion(mult = c(0, .01))) + coord_cartesian(ylim = c(0, 1)) +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    else p <- p + scale_y_continuous(breaks = error_breaks,
                                     labels = function(x) sprintf("%.2f", x), expand = expansion(mult = c(0, 0))) +
      coord_cartesian(ylim = c(0, error_max))
    if (!left) p <- p + theme(axis.title.y = element_text(colour = "transparent"),
                              axis.text.y = element_text(colour = "transparent"),
                              axis.ticks.y = element_line(colour = "transparent"),
                              axis.line.y = element_line(colour = "transparent"))
    p
  }
  plots <- lapply(c(TRUE, FALSE), function(power)
    lapply(seq_along(cfg$n_features_grid), function(j)
      panel(cfg$n_features_grid[j], power, j == 1L)))
  figure <- wrap_plots(c(plots[[1L]], plots[[2L]]), ncol = 3, guides = "collect") +
    plot_annotation(subtitle = NULL,
                    theme = theme(plot.margin = margin(5, 5, 5, 5),
                                  plot.subtitle = element_text(hjust = .5)))
  figure <- figure & theme(legend.position = "bottom")
  ggsave(file.path(OUTPUT_DIR, "power_size.pdf"), plot = figure, device = "pdf",
         width = 12.8, height = 7.8, units = "in", useDingbats = FALSE, bg = "white")
  message("Saved: ", file.path(OUTPUT_DIR, "power_size.pdf"))
  invisible(figure)
})
