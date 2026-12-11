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
    CFG <- list(seed = 20261030L, n_reps = positive_integer("BOOTEI_REPS", 1000L),
        n_perm = positive_integer("BOOTEI_PERM", 1000L),
        B = positive_integer("BOOTEI_BOOT", 200L),
        n_cores = positive_integer("BOOTEI_CORES", 64L), alpha = .05)
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
    # Exact probability generator from sim_chi2_dgp1.R: uniform BASE weights.
    # For k > 2 the alternative does not have exactly uniform resulting margins.
    simulate_rc1 <- function(n, k, theta) {
        scores <- as.numeric(scale(0:(k - 1L)))
        probability <- exp(theta * outer(scores, scores))
        probability <- probability / sum(probability)
        # Retain the original conditioning on at least two observed row/column levels.
        repeat {
            idx <- sample.int(k * k, n, replace = TRUE, prob = as.vector(probability))
            x <- (idx - 1L) %% k + 1L
            y <- (idx - 1L) %/% k + 1L
            if (length(unique(x)) > 1L && length(unique(y)) > 1L)
                return(list(x = factor(x, levels = seq_len(k)),
                            y = factor(y, levels = seq_len(k))))
        }
    }
    grid <- function(k) if (k == 2L) c(10L,20L,30L,50L,100L,200L,500L,1000L) else c(10L,20L,30L,50L)
    design <- do.call(rbind, lapply(2:4, function(k)
        expand.grid(k = k, n = grid(k),
                    scenario = c("H0", "H1"), stringsAsFactors = FALSE)))
    design$theta <- ifelse(design$scenario == "H0", 0,
                          c(`2` = 2.5, `3` = 3, `4` = 3.5)[as.character(design$k)] * design$n^(-.35))
    run_one <- function(id) {
        cell <- (id - 1L) %/% CFG$n_reps + 1L
        d <- design[cell, ]
        set.seed(CFG$seed + id)
        dat <- simulate_rc1(d$n, d$k, d$theta)
        fit <- bootei_test(dat$x, dat$y, test = "chi2", inference = "univariate",
            method = c("classic", "randomized", "bootei"), n_perm = CFG$n_perm,
            B = CFG$B, bootstrap = "sobol", perm_seed = CFG$seed + 1000000L + id,
            u_seed = CFG$seed + 2000000L + id)
        # Integrate U for size/power, as in the original univariate figures.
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
