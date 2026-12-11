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
    source(file.path(OUTPUT_DIR, "..", "..", "..", "code", "bootei.R"))
    positive_integer <- function(name, default) {
        value <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
        if (length(value) != 1L || !is.finite(value) || value < 1 ||
            value != floor(value) || value > .Machine$integer.max)
            stop(name, " must be a positive integer.", call. = FALSE)
        as.integer(value)
    }
    CFG <- list(seed = 20261031L, n_reps = positive_integer("BOOTEI_REPS", 1000L),
        n_perm = positive_integer("BOOTEI_PERM", 1000L),
        B = positive_integer("BOOTEI_BOOT", 200L),
        n_cores = positive_integer("BOOTEI_CORES", 64L), alpha = .05)
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
    grid <- function(k) if (k == 3L) c(10L,20L,30L,50L,100L,200L,500L,1000L) else c(10L,20L,30L,50L,100L,200L,500L)
    design <- do.call(rbind, lapply(c(3L, 5L, 7L), function(k)
        expand.grid(k = k, n = grid(k),
                    scenario = c("H0", "H1"), stringsAsFactors = FALSE)))
    design$mu <- ifelse(design$scenario == "H0", 0,
                       c(`3` = 7/3, `5` = 8/3, `7` = 3)[as.character(design$k)] * design$n^(-.4))
    # DGP1 from sim_t_dgp1.R, including its common standard-normal cutpoints.
    simulate_likert <- function(n, k, mu) {
        as.numeric(cut(rnorm(n, mean = mu),
                       breaks = qnorm(seq(0, 1, length.out = k + 1L)),
                       labels = FALSE, include.lowest = TRUE))
    }
    run_one <- function(id) {
        cell <- (id - 1L) %/% CFG$n_reps + 1L
        d <- design[cell, ]
        set.seed(CFG$seed + id)
        x <- simulate_likert(d$n / 2L, d$k, 0)
        y <- simulate_likert(d$n / 2L, d$k, d$mu)
        fit <- bootei_test(x, y, test = "welch", inference = "univariate",
            method = c("classic", "randomized", "bootei"), alternative = "two.sided",
            n_perm = CFG$n_perm, B = CFG$B, bootstrap = "sobol",
            perm_seed = CFG$seed + 1000000L + id, u_seed = CFG$seed + 2000000L + id)
        randomized_probability <- max(0, min(1,
            (CFG$alpha * fit$n_assignments - fit$greater) / fit$equal))
        data.frame(k = d$k, n = d$n, scenario = d$scenario,
            replicate = (id - 1L) %% CFG$n_reps + 1L,
            p_classic = unname(fit$p_value["classic"]),
            p_randomized = unname(fit$p_value["randomized"]),
            p_bootei = unname(fit$p_value["bootei"]),
            randomized_probability = randomized_probability)
    }
    # Each dataset has separate deterministic data, permutation and auxiliary seeds.
    # Results are invariant to worker count; errors are never silently discarded.
    jobs <- seq_len(nrow(design) * CFG$n_reps)
    workers <- min(CFG$n_cores, length(jobs))
    if (.Platform$OS.type == "windows") workers <- 1L
    ans <- if (workers == 1L) lapply(jobs, run_one) else
        parallel::mclapply(jobs, run_one, mc.cores = workers, mc.set.seed = FALSE)
    bad <- vapply(ans, inherits, logical(1L), "try-error")
    if (any(bad)) stop("Simulation failed: ", as.character(ans[[which(bad)[1L]]]), call. = FALSE)
    results <- do.call(rbind, ans)
    stopifnot(nrow(results) == length(jobs), !anyNA(results))
    saveRDS(list(complete = TRUE, config = CFG, design = design, results = results),
            file.path(OUTPUT_DIR, "results.rds"), compress = "xz")
    message("Saved ", nrow(results), " datasets to ", file.path(OUTPUT_DIR, "results.rds"))
})
