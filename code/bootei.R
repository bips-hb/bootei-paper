# BOOTEI permutation inference. Source this file once, before forking workers.
# Dependencies: Rcpp and qrng (preferred), or randtoolbox for Sobol points.
#
# bootei_test(x, y, test = "chi2")      paired categorical observations (any RxC)
# Count tables are accepted only for classic/randomized, which ignore positions.
# bootei_test(x, y, test = "welch")     separate samples; positive means x > y
# bootei_test(x, group=g, test="binary", inference="global" or "closed")
#                                    0/1 endpoints; positive means group 1 > 0
#
# method may contain classic, randomized, bootei, and (global only) mean_of_max.
# BOOTEI uses lexicographic endpoint pairs (T_j, bootstrap_mean_j); "max of
# means" means the largest mean among endpoints attaining the primary maximum.
# mean_of_max uses mean_b max_j T_j^(b), resampling whole rows jointly.
# Closed randomized inference shares ONE U across every intersection.
#
# The observed dataset is included, so n_assignments = n_perm + 1. Classic
# counts >=, randomized counts > plus U times ties, BOOTEI counts lexicographic >=.
# No further '+1' is applied. Both components use a fixed comparison grid 1e-10.
#
# Sobol: B nonscrambled points after omitting the origin; same fixed plan for all
# permutations. Efron: independent ordinary bootstrap instructions generated with
# boot_seed. The plan is never chosen from the resulting p-values.
#
# permutation="rows" (default) permutes complete outcomes across fixed design
# positions. Under exchangeability this includes within-group order, which matters
# for a finite asymmetric bootstrap plan. exact=TRUE enumerates n! row permutations.
# permutation="labels" is available ONLY for binary randomized-assignment designs;
# it keeps fixed unit profiles and enumerates choose(n,n1) assignments when exact.
# Stable unit_id must be outcome-independent; otherwise input row order defines
# the fixed design positions. Reordering with unit_id restores the same positions.
# Welch uses statistic=0 when its variance is exactly zero. Its finite
# permutation validity requires exchangeability, not merely equal means.
#
# bootstrap_plan is an optional list of 1-based integer matrices B x stratum size
# (chi2: one paired plan; Welch: x then y; binary: group 0 then group 1).
# It must be fixed independently of outcomes. Primarily useful for exact checks.
#
# Return: univariate/global $p_value named by method. Closed $p_adjusted and
# $p_marginal have endpoint rows and method columns; $p_global has all methods.
# $greater/$equal describe the primary global (or univariate) tail, including
# identity. Global endpoint tie scores not needed for inference are NA unless
# keep_permutations=TRUE; $global_tie_score reports the observed lexmax score. keep_permutations adds statistics, tie scores and 1-based row maps.
# No files or random-number state changes are made when all seeds are supplied.
bootei_test <- local({
    if (!requireNamespace("Rcpp", quietly = TRUE))
        stop("Install Rcpp with install.packages('Rcpp').", call. = FALSE)
    .files <- Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
    if (!length(.files)) stop("Load bootei.R with source().", call. = FALSE)
    .cpp <- file.path(dirname(normalizePath(tail(.files, 1L)[[1L]])), "bootei.cpp")
    Rcpp::sourceCpp(.cpp, env = environment(), showOutput = FALSE, verbose = FALSE)
    rm(.files, .cpp)

    .integer <- function(value, name, lower = 0L) {
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
            value != floor(value) || value < lower || value > .Machine$integer.max - 1)
            stop("'", name, "' must be one integer >= ", lower, ".", call. = FALSE)
        as.integer(value)
    }
    .logical <- function(value, name) {
        if (!is.logical(value) || length(value) != 1L || is.na(value))
            stop("'", name, "' must be TRUE or FALSE.", call. = FALSE)
    }
    .seed <- function(value, name) {
        if (is.null(value)) sample.int(.Machine$integer.max - 1L, 1L) else .integer(value, name)
    }
    .with_seed <- function(seed, fun) {
        had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had) old <- get(".Random.seed", envir = .GlobalEnv)
        on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv)
                else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
                    rm(".Random.seed", envir = .GlobalEnv))
        set.seed(seed); fun()
    }
    .sobol <- function(B, d) {
        if (requireNamespace("qrng", quietly = TRUE)) {
            generator <- paste0("qrng::sobol ", utils::packageVersion("qrng"))
            points <- matrix(qrng::sobol(B + 1L, d = d, randomize = "none", skip = 0L), B + 1L, d)
            if (any(points[1L, ] != 0)) stop("Sobol origin was not returned.", call. = FALSE)
            points <- points[-1L, , drop = FALSE]
        } else if (requireNamespace("randtoolbox", quietly = TRUE)) {
            generator <- paste0("randtoolbox::sobol ", utils::packageVersion("randtoolbox"))
            points <- matrix(randtoolbox::sobol(B, dim = d, init = TRUE,
                scrambling = 0, normal = FALSE, mixed = FALSE, start = 1), B, d)
        } else stop("Sobol bootstrap requires qrng or randtoolbox. Install qrng.", call. = FALSE)
        if (anyNA(points) || any(!is.finite(points)) || any(points < 0 | points >= 1))
            stop("Invalid Sobol points.", call. = FALSE)
        attr(points, "generator") <- generator
        points
    }
    .plan_cache <- new.env(parent = emptyenv())
    .plans <- function(sizes, B, bootstrap, boot_seed, supplied, needed) {
        if (!is.null(supplied)) {
            if (!is.list(supplied) || length(supplied) != length(sizes))
                stop("bootstrap_plan must be one matrix per bootstrap stratum.", call. = FALSE)
            result <- lapply(seq_along(sizes), function(i) {
                p <- supplied[[i]]
                if (!is.matrix(p) || !is.numeric(p) || !identical(dim(p), c(B, sizes[i])) ||
                    anyNA(p) || any(!is.finite(p)) || any(p != floor(p)) ||
                    any(p < 1L | p > sizes[i]))
                    stop("Invalid 1-based bootstrap_plan matrix.", call. = FALSE)
                matrix(as.integer(p - 1L), B, sizes[i])
            })
            return(result)
        }
        if (!needed) return(lapply(sizes, function(n) matrix(seq_len(n) - 1L, 1L, n)))
        # Cache only outcome-independent Sobol plans. Bound the cache for grids
        # with many sample sizes; worker processes inherit plans after forking.
        cache_key <- paste(B, paste(sizes, collapse = ":"), sep = "/")
        if (bootstrap == "sobol" && exists(cache_key, .plan_cache, inherits = FALSE))
            return(get(cache_key, .plan_cache, inherits = FALSE))
        make <- function() {
            d <- sum(sizes)
            u <- if (bootstrap == "sobol") .sobol(B, d) else matrix(runif(B * d), B, d)
            start <- 0L
            result <- lapply(sizes, function(n) {
                cols <- start + seq_len(n); start <<- start + n
                matrix(as.integer(floor(u[, cols, drop = FALSE] * n)), B, n)
            })
            attr(result, "generator") <- if (bootstrap == "sobol") attr(u, "generator") else
                paste("R::runif", paste(RNGkind(), collapse = "/"))
            result
        }
        result <- if (bootstrap == "efron") .with_seed(boot_seed, make) else make()
        if (bootstrap == "sobol") {
            if (length(ls(.plan_cache)) >= 8L) rm(list = ls(.plan_cache), envir = .plan_cache)
            assign(cache_key, result, .plan_cache)
        }
        result
    }
    .ids <- function(id, n) {
        if (is.null(id)) return(seq_len(n))
        if (!is.atomic(id) || length(id) != n || anyNA(id) || anyDuplicated(id))
            stop("unit_id must contain one unique, nonmissing identifier per observation.", call. = FALSE)
        order(id, method = "radix")
    }

    function(x, y = NULL, group = NULL, test = c("chi2", "welch", "binary"),
             inference = c("univariate", "global", "closed"),
             method = c("classic", "randomized", "bootei"),
             n_perm = 1000L, B = 200L, bootstrap = c("sobol", "efron"),
             perm_seed = NULL, boot_seed = 1L, u_seed = NULL, u = NULL,
             alternative = NULL, exact = FALSE, keep_permutations = FALSE,
             alpha = NULL, unit_id = NULL, permutation = c("rows", "labels"),
             bootstrap_plan = NULL) {
        inference_missing <- missing(inference)
        test <- match.arg(test); inference <- match.arg(inference)
        bootstrap <- match.arg(bootstrap); permutation <- match.arg(permutation)
        if (!is.character(method) || !length(method) || anyNA(method))
            stop("Supply at least one method.", call. = FALSE)
        method[method == "shared_u"] <- "randomized"
        method <- unique(method)
        if (any(!method %in% c("classic", "randomized", "bootei", "mean_of_max")))
            stop("Unknown method.", call. = FALSE)
        if (test == "binary" && inference_missing) inference <- "closed"
        if (test != "binary" && inference != "univariate")
            stop("chi2 and welch require inference='univariate'.", call. = FALSE)
        if (test == "binary" && inference == "univariate")
            stop("binary requires inference='global' or 'closed'.", call. = FALSE)
        if ("mean_of_max" %in% method && inference != "global")
            stop("mean_of_max is available only for the binary global test.", call. = FALSE)
        if (permutation == "labels" && test != "binary")
            stop("permutation='labels' is available only for binary randomization designs.", call. = FALSE)
        if (is.null(alternative)) alternative <- if (test == "welch") "two.sided" else "greater"
        alternative <- match.arg(alternative, c("greater", "less", "two.sided"))
        if (test == "chi2") alternative <- "greater"
        .logical(exact, "exact"); .logical(keep_permutations, "keep_permutations")
        n_perm <- if (exact) 0L else .integer(n_perm, "n_perm", 1L)
        B <- .integer(B, "B", 1L)
        boot_seed <- .integer(boot_seed, "boot_seed")
        if (!is.null(alpha) && (!is.numeric(alpha) || length(alpha) != 1L ||
            !is.finite(alpha) || alpha < 0 || alpha > 1)) stop("alpha must be in [0,1].", call. = FALSE)
        if (!is.null(u) && (!is.numeric(u) || length(u) != 1L || !is.finite(u) || u < 0 || u > 1))
            stop("u must be in [0,1].", call. = FALSE)
        perm_seed <- if (exact) 0L else .seed(perm_seed, "perm_seed")
        u_seed <- if (is.null(u) && "randomized" %in% method) .seed(u_seed, "u_seed") else 0L
        endpoint_names <- NULL
        if (test == "chi2") {
            if (!is.null(group)) stop("For chi2, supply x and y, or a count table x.", call. = FALSE)
            if (is.null(y) && is.matrix(x)) {
                if ("bootei" %in% method)
                    stop("BOOTEI requires original paired category vectors x and y: a count table does not retain outcome-independent observation positions.", call. = FALSE)
                if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) || any(x < 0 | x != floor(x)) ||
                    nrow(x) < 2L || ncol(x) < 2L || sum(x) < 2L)
                    stop("x must be a nonnegative integer contingency table.", call. = FALSE)
                if (!is.null(unit_id)) stop("Supply observation vectors when using unit_id.", call. = FALSE)
                # Count-table expansion uses fixed row/column positions. To retain
                # actual subject positions, pass the original paired observations.
                cells <- expand.grid(row = seq_len(nrow(x)), col = seq_len(ncol(x)))
                counts <- as.integer(x)
                y <- rep(cells$col, counts); x <- rep(cells$row, counts)
            }
            if (!is.atomic(x) || !is.atomic(y) || !is.null(dim(x)) || !is.null(dim(y)) ||
                length(x) != length(y) || length(x) < 2L || anyNA(x) || anyNA(y))
                stop("chi2 requires two nonmissing category vectors of equal length.", call. = FALSE)
            ord <- .ids(unit_id, length(x)); x <- x[ord]; y <- y[ord]
            xx <- as.integer(factor(x)) - 1L; yy <- as.integer(factor(y)) - 1L
            if (anyNA(xx) || anyNA(yy)) stop("Invalid categories.", call. = FALSE)
            input <- matrix(as.numeric(xx), ncol = 1L); response <- yy; sizes <- as.integer(length(xx))
        } else if (test == "welch") {
            if (!is.null(group) || !is.numeric(x) || !is.numeric(y) || !is.null(dim(x)) || !is.null(dim(y)) ||
                length(x) < 2L || length(y) < 2L || any(!is.finite(x)) || any(!is.finite(y)))
                stop("welch requires two finite numeric samples, each of size >=2.", call. = FALSE)
            sizes <- as.integer(c(length(x), length(y)))
            response <- c(rep.int(1L, sizes[1]), rep.int(0L, sizes[2]))
            input <- matrix(c(x, y), ncol = 1L)
            ord <- .ids(unit_id, nrow(input)); input <- input[ord, , drop = FALSE]; response <- response[ord]
        } else {
            if (!is.matrix(x) || !(is.numeric(x) || is.logical(x)) || ncol(x) < 1L || nrow(x) < 2L ||
                anyNA(x) || any(x != 0 & x != 1)) stop("binary requires a complete 0/1 matrix x.", call. = FALSE)
            if (!is.null(y)) stop("Use group= for binary data.", call. = FALSE)
            if (!(is.numeric(group) || is.logical(group)) || !is.null(dim(group)) ||
                length(group) != nrow(x) || anyNA(group) || any(!group %in% 0:1) ||
                !all(0:1 %in% group)) stop("group must contain both 0 and 1, one value per row.", call. = FALSE)
            endpoint_names <- colnames(x)
            ord <- .ids(unit_id, nrow(x)); input <- x[ord, , drop = FALSE]; response <- as.integer(group[ord])
            sizes <- as.integer(c(sum(response == 0L), sum(response == 1L)))
        }
        storage.mode(input) <- "double"
        needed <- any(method %in% c("bootei", "mean_of_max"))
        plans <- .plans(sizes, B, bootstrap, boot_seed, bootstrap_plan, needed)
        result <- bootei_cpp(input, response, test, inference, method, n_perm, B,
            exact, perm_seed, u_seed, if (is.null(u)) -1 else u,
            match(alternative, c("greater", "less", "two.sided")) - 1L,
            plans, keep_permutations, permutation, if (is.null(alpha)) -1 else alpha)
        if (test == "binary") {
            for (name in c("statistic", "tie_score", "strict_adjusted", "classic_adjusted"))
                if (!is.null(result[[name]])) names(result[[name]]) <- endpoint_names
            for (name in c("p_adjusted", "p_marginal", "reject"))
                if (is.matrix(result[[name]])) rownames(result[[name]]) <- endpoint_names
            if (keep_permutations) {
                colnames(result$permutation_statistics) <- endpoint_names
                if (!is.null(result$permutation_tie_scores)) colnames(result$permutation_tie_scores) <- endpoint_names
            }
        }
        result$settings <- list(test = test, inference = inference, method = method,
            alternative = alternative, n_perm = result$n_assignments - 1L, B = B,
            bootstrap = if (is.null(bootstrap_plan)) bootstrap else "supplied",
            bootstrap_generator = if (is.null(bootstrap_plan)) attr(plans, "generator") else "supplied",
            perm_seed = if (exact) NULL else perm_seed,
            boot_seed = if (bootstrap == "efron") boot_seed else NULL,
            u_seed = if (is.null(u) && "randomized" %in% method) u_seed else NULL,
            exact = exact, permutation = permutation, alpha = alpha, comparison_grid = 1e-10)
        result
    }
})
