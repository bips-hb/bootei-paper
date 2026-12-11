# Global maxT: classic, one-uniform randomization, BOOTEI max of means,
# and BOOTEI mean of maxima, all on the same data and permutation assignments.
# Independent Bernoulli endpoints in two equally sized groups (rho = 0).
# The baseline event probability is .003. Under H1, 30% of endpoints have
# an increased probability in group 1, with risk difference
# delta(n,m) = .085 * (10/n)^.25 * (10/m)^.25, where n is TOTAL sample size.
# This is an n-dependent alternative, not a fixed-effect sample-size comparison.
# DGP parameters were selected in exploratory simulations and then assessed
# using the unchanged production seed and 1,000 independent datasets per cell.
# Tests, seed, sample sizes, family sizes and computational settings are unchanged.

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
  CODE_DIR <- file.path(dirname(dirname(dirname(SCRIPT_DIR))), "code")
  CFG <- list(
    seed = 20281021L, n_reps = 1000L, n_cores = 64L, R_perm = 1000L, B = 200L,
    alpha = .05, conf_level = .95,
    n_per_group_grid = c(10L, 25L, 50L, 125L),
    n_features_grid = c(10L, 100L, 1000L),
    rho = 0, signal_frac = .30, base_prob_fixed = .003, probability_eps = 1e-6,
    separation_ref = .085, separation_ref_n = 10, signal_n_power = .25,
    m_effect_ref = 10, signal_m_power = .25,
    randomize_signal_positions = TRUE, progress_chunk_size = 64L
  )
  integer_option <- function(name, default, minimum) {
    value <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
    if (length(value) != 1L || !is.finite(value) || value != floor(value) ||
        value < minimum || value > .Machine$integer.max - 1L)
      stop(name, " must be an integer >= ", minimum, ".", call. = FALSE)
    as.integer(value)
  }
  CFG$n_cores <- integer_option("BOOTEI_CORES", CFG$n_cores, 1L)
  CFG$n_reps <- integer_option("BOOTEI_REPS", CFG$n_reps, 2L)
  CFG$R_perm <- integer_option("BOOTEI_PERM", CFG$R_perm, 1L)
  CFG$B <- integer_option("BOOTEI_BOOT", CFG$B, 1L)
  available <- parallel::detectCores(logical = TRUE)
  if (is.finite(available)) CFG$n_cores <- min(CFG$n_cores, available)
  if (.Platform$OS.type == "windows") CFG$n_cores <- 1L
  METHODS <- c("CLASSIC", "RANDOMIZED", "BOOTEI", "MEAN_OF_MAX")
  ENGINE_METHODS <- c("classic", "randomized", "bootei", "mean_of_max")
  ENGINE_FILES <- c("bootei.R", "bootei.cpp")
  
  # Identical Bernoulli mechanism to the closed-testing simulations.
  simulate_binary <- function(n_per_group, n_features, n_signal, separation, cfg, seed) {
    set.seed(seed)
    n0 <- as.integer(n_per_group); n1 <- n0; n <- n0+n1; m <- as.integer(n_features)
    group <- rep(0:1, each = n0)
    p0 <- rep(cfg$base_prob_fixed, m); is_alt <- rep(FALSE, m)
    if (n_signal > 0L) {
      ix <- if (cfg$randomize_signal_positions) sample.int(m, n_signal, replace = FALSE)
      else seq_len(n_signal)
      is_alt[ix] <- TRUE
    }
    clip <- function(x) pmin(1-cfg$probability_eps, pmax(cfg$probability_eps, x))
    p1 <- p0
    if (n_signal > 0L) p1[is_alt] <- clip(p0[is_alt] + separation)
    Z <- matrix(rnorm(n*m), nrow = n, ncol = m)
    if (cfg$rho > 0) Z <- sqrt(cfg$rho)*rnorm(n) + sqrt(1-cfg$rho)*Z
    prob <- matrix(rep(p0, each = n), nrow = n, ncol = m)
    prob[group == 1L, ] <- matrix(rep(p1, each = n1), nrow = n1, ncol = m)
    Y <- 1L*(Z <= qnorm(clip(prob))); storage.mode(Y) <- "integer"
    list(Y = Y, group = group)
  }
  
  make_scenarios <- function(cfg) {
    if (!is.numeric(cfg$signal_m_power) || length(cfg$signal_m_power) != 1L ||
        !is.finite(cfg$signal_m_power) || cfg$signal_m_power < 0)
      stop("signal_m_power must be a finite nonnegative number.", call. = FALSE)
    if (!is.numeric(cfg$m_effect_ref) || length(cfg$m_effect_ref) != 1L ||
        !is.finite(cfg$m_effect_ref) || cfg$m_effect_ref <= 0)
      stop("m_effect_ref must be a finite positive number.", call. = FALSE)
    rows <- list(); sid <- 0L
    for (npg in sort(unique(cfg$n_per_group_grid)))
      for (m in sort(unique(cfg$n_features_grid))) for (truth in c("H0", "H1")) {
        sid <- sid + 1L
        ns <- if (truth == "H0") 0L else as.integer(round(cfg$signal_frac*m))
        if (truth == "H1" && (ns < 1L || abs(ns-cfg$signal_frac*m) > 1e-8))
          stop("Each alternative must have exactly signal_frac*m signals.")
        sep <- if (truth == "H0") 0 else cfg$separation_ref *
          (cfg$separation_ref_n/(2*npg))^cfg$signal_n_power *
          (cfg$m_effect_ref/m)^cfg$signal_m_power
        if (cfg$base_prob_fixed + sep >= 1-cfg$probability_eps)
          stop("Signal probabilities are out of range.", call. = FALSE)
        rows[[sid]] <- data.frame(scenario_id = sid, truth = truth,
                                  n_per_group = npg, n_total = 2L*npg, n_features = m,
                                  n_signal = ns, signal_fraction = ns/m, latent_rho = cfg$rho,
                                  base_probability = cfg$base_prob_fixed,
                                  signal_probability = cfg$base_prob_fixed+sep,
                                  effective_separation = sep, stringsAsFactors = FALSE)
      }
    do.call(rbind, rows)
  }
  
  run_one_rep <- function(scenario, rep_id, cfg) {
    seed <- as.double(cfg$seed) + as.double(scenario$scenario_id)*100000 +
      as.double(rep_id)*97
    if (seed + 29 > .Machine$integer.max - 1L) stop("Dataset seed overflow.")
    seed <- as.integer(seed)
    sim <- simulate_binary(scenario$n_per_group, scenario$n_features,
                           scenario$n_signal, scenario$effective_separation, cfg, seed)
    fit <- bootei_test(sim$Y, group = sim$group, test = "binary", inference = "global",
                       method = ENGINE_METHODS, n_perm = cfg$R_perm, B = cfg$B, bootstrap = "sobol",
                       alternative = "greater", perm_seed = seed + 17L, u_seed = seed + 29L)
    p <- unname(fit$p_value[ENGINE_METHODS])
    if (length(p) != length(METHODS) || any(!is.finite(p)) || any(p < 0 | p > 1))
      stop("Invalid global p-values.", call. = FALSE)
    if (any(p[-1L] > p[1L] + 1e-12))
      stop("A tie refinement increased the classical p-value.", call. = FALSE)
    p
  }
  
  wilson_interval <- function(x, n, conf_level) {
    z <- qnorm(1-(1-conf_level)/2); estimate <- x/n
    denominator <- 1+z^2/n
    centre <- (estimate+z^2/(2*n))/denominator
    half <- z*sqrt(estimate*(1-estimate)/n+z^2/(4*n^2))/denominator
    c(low = max(0, centre-half), high = min(1, centre+half))
  }
  
  summarise_results <- function(state) {
    rows <- list()
    for (sid in seq_len(nrow(state$scenarios))) for (h in seq_along(METHODS)) {
      rejected <- state$p_values[, h, sid] <= state$config$alpha
      rate <- mean(rejected)
      ci <- wilson_interval(sum(rejected), length(rejected), state$config$conf_level)
      rows[[length(rows)+1L]] <- data.frame(state$scenarios[sid, , drop = FALSE],
                                            procedure = METHODS[h], n_reps = length(rejected),
                                            alpha = state$config$alpha, rejection_rate = rate,
                                            mcse = sqrt(rate*(1-rate)/length(rejected)),
                                            ci_low = unname(ci["low"]), ci_high = unname(ci["high"]), row.names = NULL)
    }
    do.call(rbind, rows)
  }
  
  save_results <- function(state, file) {
    temporary <- tempfile("writing_", tmpdir = dirname(file), fileext = ".rds")
    on.exit(unlink(temporary)); saveRDS(state, temporary, version = 3)
    if (.Platform$OS.type == "windows" && file.exists(file)) unlink(file)
    if (!file.rename(temporary, file)) stop("Could not save results: ", file)
  }
  
  main <- function() {
    dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
    RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    sources <- file.path(CODE_DIR, ENGINE_FILES)
    if (!all(file.exists(sources))) stop("Missing testing engine in: ", CODE_DIR)
    source(sources[1L], local = environment(run_one_rep))
    scenarios <- make_scenarios(CFG)
    file <- file.path(OUTPUT_DIR, "results.rds")
    state <- list(config = CFG, methods = METHODS,
                  scenarios = scenarios,
                  runtime = list(R = R.version.string, platform = R.version$platform,
                                 Rcpp = as.character(utils::packageVersion("Rcpp")), RNGkind = RNGkind(),
                                 engine_md5 = setNames(unname(tools::md5sum(sources)), basename(sources))),
                  seed_offsets = c(permutation = 17L, randomized_uniform = 29L),
                  p_values = array(NA_real_, c(CFG$n_reps, length(METHODS), nrow(scenarios)),
                                   list(rep_id = as.character(seq_len(CFG$n_reps)), method = METHODS,
                                        scenario_id = as.character(scenarios$scenario_id))),
                  complete = FALSE, summary = NULL)
    message(nrow(scenarios), " scenarios; ", CFG$n_reps, " datasets/cell; ",
            CFG$R_perm, " permutations + identity; ", CFG$n_cores, " workers.")
    for (sid in seq_len(nrow(scenarios))) {
      scenario <- scenarios[sid, , drop = FALSE]
      todo <- seq_len(CFG$n_reps)
      message(sprintf("%02d/%02d: %s, n = %d, m = %d (%d datasets).",
                      sid, nrow(scenarios), scenario$truth, scenario$n_total,
                      scenario$n_features, length(todo)))
      chunks <- split(todo, ceiling(seq_along(todo)/max(CFG$progress_chunk_size, CFG$n_cores)))
      worker <- function(i) run_one_rep(scenario, i, CFG)
      for (ids in chunks) {
        values <- if (CFG$n_cores > 1L)
          parallel::mclapply(ids, worker, mc.cores = min(CFG$n_cores, length(ids)),
                             mc.preschedule = TRUE, mc.set.seed = FALSE, mc.silent = TRUE)
        else lapply(ids, worker)
        good <- vapply(values, function(x) is.numeric(x) &&
                         length(x) == length(METHODS) && all(is.finite(x)), logical(1L))
        if (!all(good)) stop("Worker failed. ",
                             paste(as.character(values[[which(!good)[1L]]]), collapse = " "))
        state$p_values[ids, , sid] <- t(vapply(values, identity, numeric(length(METHODS))))
      }
    }
    if (anyNA(state$p_values)) stop("The simulation is incomplete.", call. = FALSE)
    state$summary <- summarise_results(state); state$complete <- TRUE
    save_results(state, file)
    message("Completed: ", file)
    invisible(state$summary)
  }
  if (identical(Sys.getenv("BOOTEI_NO_AUTORUN"), "1")) invisible(environment()) else main()
})