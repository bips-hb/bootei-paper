// [[Rcpp::plugins(cpp17)]]
// BOOTEI: one fixed bootstrap plan, shared by the observed data and all permutations.
// Binary statistics, integer tie keys, RNG and attainable-score lookup are copied
// from tea_test.cpp. Endpoint-pair maxT has an exact linear suffix shortcut;
// TEA/KEA completion searches and their branch bounds do not apply to this statistic.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace bootei_detail {
using Key = std::int64_t;
constexpr double scale = 1e10;
constexpr Key missing = std::numeric_limits<Key>::lowest();
// Generates reproducible pseudo-random numbers from a seed.
// Provides random indices and uniform values for the test.
class Generator {
    std::mt19937 engine;
public:
    Generator(int seed, std::uint32_t domain) {
        std::seed_seq state{static_cast<std::uint32_t>(seed), domain};
        engine.seed(state);
    }

    std::uint32_t below(std::uint32_t bound) {
        const std::uint32_t threshold = (std::uint32_t(0) - bound) % bound;
        std::uint32_t value;
        do { value = engine(); } while (value < threshold);
        return value % bound;
    }

    double uniform() {
        double value;
        do {
            const std::uint32_t a = engine() >> 5;
            const std::uint32_t b = engine() >> 6;
            value = (a * 67108864.0 + b) / 9007199254740992.0;
        } while (value == 0.0);
        return value;
    }
};

// Use the observed assignment as row 0. Then sample with replacement
// or enumerate every other valid assignment exactly once.
class Permutations {
    int n, n1;
    bool exact, exhausted = false;
    std::vector<int> observed, enumeration;
    Generator rng;
public:
    int total;
    std::vector<int> labels;

    Permutations(const Rcpp::IntegerVector& group, int draws, bool enumerate,
                 int seed) : n(group.size()), n1(Rcpp::sum(group)),
        exact(enumerate), observed(group.begin(), group.end()),
        rng(seed, 0x5045524dU), total(draws + 1), labels(observed) {
        if (!exact) return;
        long double number = 1;
        const int k = std::min(n1, n - n1);
        for (int i = 1; i <= k; ++i) {
            number *= static_cast<long double>(n - k + i) / i;
            if (number > std::numeric_limits<int>::max() - 1.0L)
                Rcpp::stop("Too many assignments for exact enumeration.");
        }
        total = static_cast<int>(std::round(number));
        enumeration.assign(n, 0);
        std::fill_n(enumeration.begin(), n1, 1);
    }

    void next(int row) {
        if (row == 0) return;
        if (!exact) {
            labels = observed;
            for (int i = n - 1; i > 0; --i)
                std::swap(labels[i], labels[rng.below(i + 1)]);
            return;
        }
        do {
            if (exhausted) Rcpp::stop("Assignment enumeration failed.");
            labels = enumeration;

            exhausted = !std::prev_permutation(enumeration.begin(), enumeration.end());
        } while (labels == observed);
    }
};

// Pooled standardized differences in proportions. Endpoint totals remain
// fixed under permutation, so all attainable statistics can be computed first.
class Scores {
    int m;
    std::vector<int> lower;
    std::vector<std::vector<int>> events;
    std::vector<std::vector<Key>> lookup;
public:
    Scores(const Rcpp::NumericMatrix& x, int n1, int alternative) :
        m(x.ncol()), lower(m), events(m), lookup(m) {
        const int n = x.nrow(), n0 = n - n1;
        for (int j = 0; j < m; ++j) {
            if (j % 128 == 0) Rcpp::checkUserInterrupt();
            for (int i = 0; i < n; ++i) {
                const double value = x(i, j);
                if (value != 0.0 && value != 1.0)
                    Rcpp::stop("'x' must contain only 0 and 1, without missing values.");
                if (value == 1.0) events[j].push_back(i);
            }
            const int successes = events[j].size();
            lower[j] = std::max(0, successes - n0);
            const int upper = std::min(n1, successes);
            lookup[j].resize(upper - lower[j] + 1);
            const double pooled = static_cast<double>(successes) / n;
            const double se = std::sqrt(pooled * (1.0 - pooled) *
                                       (1.0 / n1 + 1.0 / n0));
            for (int k = lower[j]; k <= upper; ++k) {
                double z = se == 0.0 ? 0.0 :
                    (static_cast<double>(k) / n1 -
                     static_cast<double>(successes - k) / n0) / se;
                if (alternative == 1) z = -z;
                if (alternative == 2) z = std::fabs(z);
                lookup[j][k - lower[j]] = static_cast<Key>(std::llround(z * scale));
            }
        }
    }

    void evaluate(const std::vector<int>& labels, std::vector<Key>& values) const {
        for (int j = 0; j < m; ++j) {
            const int successes = std::accumulate(events[j].begin(), events[j].end(), 0,
                [&](int sum, int subject) { return sum + labels[subject]; });
            values[j] = lookup[j][successes - lower[j]];
        }
    }
};

// All comparisons use one transitive grid, including secondary scores.
Key key(double value) {
    if (!std::isfinite(value) || std::fabs(value) > 9e8)
        Rcpp::stop("A statistic is non-finite or exceeds the comparison grid range.");
    return static_cast<Key>(std::llround(value * scale));
}
double orient(double value, int alternative) {
    return alternative == 1 ? -value : alternative == 2 ? std::fabs(value) : value;
}
struct Pair {
    Key primary = missing, secondary = missing;
    bool operator<(const Pair& other) const {
        return primary < other.primary ||
            (primary == other.primary && secondary < other.secondary);
    }
    bool operator==(const Pair& other) const {
        return primary == other.primary && secondary == other.secondary;
    }
};
struct Count {
    int greater = 0, equal = 0;
    void add(Key value, Key observed) {
        greater += value > observed;
        equal += value == observed;
    }
    double p(int total, double u = 1.0) const {
        return (greater + u * equal) / total;
    }
};

// Complete outcome-row permutations preserve the exchangeability formulation.
// Positions remain fixed; unit indices move, including their within-group order.
class RowPermutations {
    int n;
    bool exact;
    Generator rng;
public:
    int total;
    std::vector<int> indices;
    RowPermutations(int size, int draws, bool enumerate, int seed) :
        n(size), exact(enumerate), rng(seed, 0x5045524dU), total(draws + 1), indices(n) {
        std::iota(indices.begin(), indices.end(), 0);
        if (exact) {
            long double number = 1;
            for (int i = 2; i <= n; ++i) {
                number *= i;
                if (number > 2000000)
                    Rcpp::stop("Exact row permutations exceed 2,000,000 (n!). Use Monte Carlo.");
            }
            total = static_cast<int>(number);
        }
    }
    void next(int row) {
        if (row == 0) return;
        if (exact) {
            if (!std::next_permutation(indices.begin(), indices.end()))
                Rcpp::stop("Row enumeration failed.");
        } else {
            std::iota(indices.begin(), indices.end(), 0);
            for (int i = n - 1; i > 0; --i)
                std::swap(indices[i], indices[rng.below(i + 1)]);
        }
    }
};

// Bootstrap multiplicities, laid out as [group position, resample].
class Plan {
public:
    int B, n;
    std::vector<int> weights;
    Plan(const Rcpp::IntegerMatrix& p, int size, int expected = -1) :
        B(p.nrow()), n(size), weights(static_cast<std::size_t>(B) * n, 0) {
        if (B < 1 || p.ncol() != n || (expected >= 0 && B != expected))
            Rcpp::stop("Bootstrap plan dimensions do not match the data.");
        for (int b = 0; b < B; ++b)
            for (int i = 0; i < n; ++i) {
                int v = p(b, i);
                if (v < 0 || v >= n) Rcpp::stop("Invalid bootstrap plan index.");
                ++weights[static_cast<std::size_t>(v) * B + b];
            }
    }
};

// Reuse one lookup of every attainable bootstrap statistic and compute means
// only when a primary tie can affect a comparison (or diagnostics request them).
class BinaryBootstrap {
    int n, m, n0, n1, alternative;
    Plan p0, p1;
    std::vector<std::vector<int>> events;
    std::vector<int> position, side, c0, c1;
    std::vector<double> lookup, mean_cache;
    std::vector<std::vector<double>> resamples;
    std::vector<bool> ready;
public:
    int B;
    BinaryBootstrap(const Rcpp::NumericMatrix& x, int size0, int size1,
                    const Rcpp::IntegerMatrix& a, const Rcpp::IntegerMatrix& b, int alt) :
        n(x.nrow()), m(x.ncol()), n0(size0), n1(size1), alternative(alt),
        p0(a, n0), p1(b, n1, p0.B), events(m), position(n), side(n),
        c0(p0.B), c1(p0.B), lookup((n0 + 1) * (n1 + 1)), mean_cache(m),
        resamples(m), ready(m, false), B(p0.B) {
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < n; ++i) if (x(i, j) == 1) events[j].push_back(i);
        for (int a0 = 0; a0 <= n0; ++a0) for (int a1 = 0; a1 <= n1; ++a1) {
            const double pooled = static_cast<double>(a0 + a1) / n;
            const double se = std::sqrt(pooled * (1.0 - pooled) * (1.0 / n1 + 1.0 / n0));
            double z = se == 0.0 ? 0.0 :
                (static_cast<double>(a1) / n1 - static_cast<double>(a0) / n0) / se;
            lookup[a0 * (n1 + 1) + a1] = orient(z, alternative);
        }
    }
    void reset(const std::vector<int>& group0, const std::vector<int>& group1) {
        std::fill(ready.begin(), ready.end(), false);
        for (int i = 0; i < n0; ++i) { position[group0[i]] = i; side[group0[i]] = 0; }
        for (int i = 0; i < n1; ++i) { position[group1[i]] = i; side[group1[i]] = 1; }
    }
    double mean(int j) {
        if (ready[j]) return mean_cache[j];
        ready[j] = true;
        std::fill(c0.begin(), c0.end(), 0);
        std::fill(c1.begin(), c1.end(), 0);
        for (int i : events[j]) {
            const auto& weights = side[i] == 0 ? p0.weights : p1.weights;
            auto& counts = side[i] == 0 ? c0 : c1;
            const std::size_t offset = static_cast<std::size_t>(position[i]) * B;
            for (int b = 0; b < B; ++b) counts[b] += weights[offset + b];
        }
        resamples[j].resize(B);
        double sum = 0;
        for (int b = 0; b < B; ++b) {
            resamples[j][b] = lookup[c0[b] * (n1 + 1) + c1[b]];
            sum += resamples[j][b];
        }
        mean_cache[j] = sum / B;
        return mean_cache[j];
    }
    Key score(int j) { return key(mean(j)); }
    Key mean_of_max() {
        std::vector<double> maxima(B, -std::numeric_limits<double>::infinity());
        for (int j = 0; j < m; ++j) {
            mean(j);
            for (int b = 0; b < B; ++b) maxima[b] = std::max(maxima[b], resamples[j][b]);
        }
        return key(std::accumulate(maxima.begin(), maxima.end(), 0.0) / B);
    }
};

bool has(const Rcpp::CharacterVector& methods, const std::string& value) {
    return std::find(methods.begin(), methods.end(), value) != methods.end();
}
Rcpp::NumericVector named(int n, const Rcpp::CharacterVector& names) {
    Rcpp::NumericVector result(n); result.attr("names") = names; return result;
}

Rcpp::List binary(const Rcpp::NumericMatrix& x, const Rcpp::IntegerVector& group,
                 const std::string& inference, const Rcpp::CharacterVector& methods,
                 int draws, int B, bool exact, int perm_seed, double u, int alt,
                 const Rcpp::List& plans, bool keep, const std::string& permutation,
                 double alpha) {
    const int n = x.nrow(), m = x.ncol(), n1 = Rcpp::sum(group), n0 = n - n1;
    const bool label_mode = permutation == "labels", closed = inference == "closed";
    const bool use_boot = has(methods, "bootei"), use_mom = has(methods, "mean_of_max");
    // The unused enumerator is Monte Carlo to avoid an irrelevant n! bound.
    RowPermutations rows(n, draws, exact && !label_mode, perm_seed);
    Permutations labels(group, draws, exact && label_mode, perm_seed);
    const int total = label_mode ? labels.total : rows.total;
    if (exact && total > 2000000) Rcpp::stop("Exact enumeration exceeds 2,000,000 assignments.");
    Scores scores(x, n1, alt);
    BinaryBootstrap boot(x, n0, n1, Rcpp::as<Rcpp::IntegerMatrix>(plans[0]),
                         Rcpp::as<Rcpp::IntegerMatrix>(plans[1]), alt);
    std::vector<int> g0, g1, assignment(n), order(m), boot_order(m);
    std::vector<Key> observed(m), current(m), observed_boot(m);
    std::vector<Count> singles(m), tails(m);
    std::vector<int> boot_singles(m, 0), boot_tails(m, 0);
    Count global;
    int bootei_global = 0, mom_global = 0;
    Key observed_global = missing, observed_global_boot = missing, observed_mom = missing;
    Rcpp::IntegerMatrix captured_labels(keep ? total : 0, keep ? n : 0);
    Rcpp::IntegerMatrix captured_indices(keep ? total : 0, keep ? n : 0);
    Rcpp::NumericMatrix captured(keep ? total : 0, keep ? m : 0);
    Rcpp::NumericMatrix captured_boot(keep && use_boot ? total : 0, keep && use_boot ? m : 0);
    Rcpp::NumericVector captured_mom(keep && use_mom ? total : 0);
    for (int row = 0; row < total; ++row) {
        if (row % 32 == 0) Rcpp::checkUserInterrupt();
        g0.clear(); g1.clear();
        if (label_mode) {
            labels.next(row); assignment = labels.labels;
            for (int i = 0; i < n; ++i)
                (assignment[i] == 0 ? g0 : g1).push_back(i);
        } else {
            rows.next(row);
            for (int i = 0; i < n; ++i) {
                int source = rows.indices[i]; assignment[source] = group[i];
                (group[i] == 0 ? g0 : g1).push_back(source);
            }
        }
        scores.evaluate(assignment, current);
        boot.reset(g0, g1);
        if (row == 0) {
            observed = current;
            std::iota(order.begin(), order.end(), 0);
            std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return observed[a] > observed[b]; });
            boot_order = order;
            observed_global = observed[order[0]];
            if (use_boot) {
                for (int j = 0; j < m; ++j)
                    if (closed || keep || observed[j] == observed_global) observed_boot[j] = boot.score(j);
                if (closed) std::stable_sort(boot_order.begin(), boot_order.end(), [&](int a, int b) {
                    return Pair{observed[b], observed_boot[b]} < Pair{observed[a], observed_boot[a]};
                });
                for (int j = 0; j < m; ++j) if (observed[j] == observed_global)
                    observed_global_boot = std::max(observed_global_boot, observed_boot[j]);
            }
            if (use_mom) observed_mom = boot.mean_of_max();
        }
        Key maximum = missing;
        for (int a = m - 1; a >= 0; --a) {
            int j = order[a]; maximum = std::max(maximum, current[j]);
            tails[a].add(maximum, observed[j]);
            singles[j].add(current[j], observed[j]);
        }
        global.add(maximum, observed_global);
        if (use_boot && !closed) {
            if (maximum > observed_global) ++bootei_global;
            else if (maximum == observed_global) {
                Key secondary = missing;
                for (int j = 0; j < m; ++j) if (current[j] == maximum)
                    secondary = std::max(secondary, boot.score(j));
                bootei_global += secondary >= observed_global_boot;
            }
        }
        if (use_boot && closed) {
            // Each suffix needs a secondary maximum only when its primary
            // maximum equals the observed threshold. Primary bounds prune all
            // other bootstrap work without modifying any local test.
            Key primary = missing, secondary = missing;
            std::vector<int> ties;
            for (int a = m - 1; a >= 0; --a) {
                int j = boot_order[a];
                if (current[j] > primary) {
                    primary = current[j]; secondary = missing; ties.clear(); ties.push_back(j);
                } else if (current[j] == primary) ties.push_back(j);
                if (primary > observed[j]) ++boot_tails[a];
                else if (primary == observed[j]) {
                    for (int k : ties) secondary = std::max(secondary, boot.score(k));
                    ties.clear();
                    boot_tails[a] += secondary >= observed_boot[j];
                }
                boot_singles[j] += current[j] > observed[j] ||
                    (current[j] == observed[j] && boot.score(j) >= observed_boot[j]);
            }
            bootei_global = boot_tails[0];
        }
        if (use_mom) {
            if (maximum > observed_global) ++mom_global;
            else if (maximum == observed_global) mom_global += boot.mean_of_max() >= observed_mom;
        }
        if (keep) {
            for (int i = 0; i < n; ++i) {
                captured_labels(row, i) = assignment[i];
                captured_indices(row, i) = label_mode ? i + 1 : rows.indices[i] + 1;
            }
            for (int j = 0; j < m; ++j) {
                captured(row, j) = current[j] / scale;
                if (use_boot) captured_boot(row, j) = boot.mean(j);
            }
            if (use_mom) captured_mom[row] = boot.mean_of_max() / scale;
        }
    }
    const int nm = methods.size();
    Rcpp::NumericVector p_global = named(nm, methods);
    Rcpp::NumericMatrix adjusted(m, nm), marginal(m, nm);
    Rcpp::NumericVector strict_adjusted(m), classic_adjusted(m);
    for (int h = 0; h < nm; ++h) {
        std::string method = Rcpp::as<std::string>(methods[h]);
        p_global[h] = method == "classic" ? global.p(total) : method == "randomized" ? global.p(total, u) :
            static_cast<double>(method == "bootei" ? bootei_global : mom_global) / total;
        double running = 0;
        const auto& ord = method == "bootei" ? boot_order : order;
        for (int a = 0; closed && a < m; ++a) {
            int j = ord[a];
            double local = method == "bootei" ? static_cast<double>(boot_tails[a]) / total :
                tails[a].p(total, method == "randomized" ? u : 1.0);
            running = std::max(running, local); adjusted(j, h) = running;
            marginal(j, h) = method == "bootei" ? static_cast<double>(boot_singles[j]) / total :
                singles[j].p(total, method == "randomized" ? u : 1.0);
        }
    }
    double strict_running = 0, classic_running = 0;
    for (int a = 0; a < m; ++a) {
        strict_running = std::max(strict_running, tails[a].p(total, 0));
        classic_running = std::max(classic_running, tails[a].p(total));
        strict_adjusted[order[a]] = strict_running; classic_adjusted[order[a]] = classic_running;
    }
    Rcpp::NumericVector statistic(m), secondary(m, NA_REAL);
    for (int j = 0; j < m; ++j) {
        statistic[j] = observed[j] / scale;
        if (use_boot && (closed || keep || observed[j] == observed_global))
            secondary[j] = observed_boot[j] / scale;
    }
    Rcpp::List out = Rcpp::List::create(
        Rcpp::_["statistic"] = statistic, Rcpp::_["tie_score"] = secondary,
        Rcpp::_["p_global"] = p_global, Rcpp::_["greater"] = global.greater,
        Rcpp::_["equal"] = global.equal, Rcpp::_["n_assignments"] = total,
        Rcpp::_["u"] = u);
    if (use_boot) out["global_tie_score"] = observed_global_boot / scale;
    if (use_mom) out["mean_of_max_score"] = observed_mom / scale;
    if (closed) {
        adjusted.attr("dimnames") = Rcpp::List::create(R_NilValue, methods);
        marginal.attr("dimnames") = Rcpp::List::create(R_NilValue, methods);
        out["p_adjusted"] = adjusted; out["p_marginal"] = marginal;
        out["strict_adjusted"] = strict_adjusted; out["classic_adjusted"] = classic_adjusted;
        if (alpha >= 0) {
            Rcpp::LogicalMatrix reject(m, nm);
            for (int j = 0; j < m; ++j) for (int h = 0; h < nm; ++h) reject(j, h) = adjusted(j, h) <= alpha;
            reject.attr("dimnames") = Rcpp::List::create(R_NilValue, methods); out["reject"] = reject;
        }
    } else {
        out["p_value"] = p_global;
        if (alpha >= 0) out["reject"] = p_global <= alpha;
    }
    if (keep) {
        out["permutations"] = captured_labels; out["permutation_indices"] = captured_indices;
        out["permutation_statistics"] = captured;
        if (use_boot) out["permutation_tie_scores"] = captured_boot;
        if (use_mom) out["permutation_mean_of_max"] = captured_mom;
    }
    return out;
}

// The Pearson and Welch formulas preserve the original BOOTEI implementation.
// With zero Welch variance, use the original finite-statistic convention 0.
double chi2(const std::vector<int>& x, const std::vector<int>& y, int nr, int nc,
            const std::vector<int>* weights = nullptr) {
    std::vector<double> cells(nr * nc, 0), rs(nr, 0), cs(nc, 0);
    double n = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        double w = weights ? (*weights)[i] : 1;
        cells[x[i] * nc + y[i]] += w; rs[x[i]] += w; cs[y[i]] += w; n += w;
    }
    double result = 0;
    for (int r = 0; r < nr; ++r) for (int c = 0; c < nc; ++c) {
        double expected = rs[r] * cs[c] / n;
        if (expected > 0) { double d = cells[r * nc + c] - expected; result += d * d / expected; }
    }
    return result;
}
double welch(const std::vector<double>& x, const std::vector<double>& y,
             const std::vector<int>* wx = nullptr, const std::vector<int>* wy = nullptr) {
    const int nx = x.size(), ny = y.size();
    // Center at an actually sampled value. Constant bootstrap samples then
    // have exactly zero variance even after rescaling decimal input values.
    int ix = 0, iy = 0;
    if (wx) while ((*wx)[ix] == 0) ++ix;
    if (wy) while ((*wy)[iy] == 0) ++iy;
    const double ox = x[ix], oy = y[iy];
    double mx = 0, my = 0, vx = 0, vy = 0;
    for (int i = 0; i < nx; ++i) mx += (x[i] - ox) * (wx ? (*wx)[i] : 1);
    for (int i = 0; i < ny; ++i) my += (y[i] - oy) * (wy ? (*wy)[i] : 1);
    mx /= nx; my /= ny;
    for (int i = 0; i < nx; ++i) {
        const double d = (x[i] - ox) - mx;
        vx += d * d * (wx ? (*wx)[i] : 1);
    }
    for (int i = 0; i < ny; ++i) {
        const double d = (y[i] - oy) - my;
        vy += d * d * (wy ? (*wy)[i] : 1);
    }
    vx /= nx - 1.0; vy /= ny - 1.0;
    const double se2 = vx / nx + vy / ny;
    return se2 > 0.0 ? ((ox - oy) + (mx - my)) / std::sqrt(se2) : 0.0;
}

Rcpp::List univariate(const Rcpp::NumericMatrix& input, const Rcpp::IntegerVector& response,
                     const std::string& test, const Rcpp::CharacterVector& methods,
                     int draws, bool exact, int perm_seed, double u, int alt,
                     const Rcpp::List& plans, bool keep, double alpha) {
    const int n = input.nrow();
    const bool categorical = test == "chi2", use_boot = has(methods, "bootei");
    RowPermutations permutations(n, draws, exact, perm_seed);
    const int total = permutations.total;
    std::vector<int> xv(n), yv(n), perm_y(n), weights(n), wx, wy;
    std::vector<double> values(n), x, y;
    for (int i = 0; i < n; ++i) { values[i] = input(i, 0); if (categorical) xv[i] = static_cast<int>(input(i, 0)); yv[i] = response[i]; }
    const int nx = categorical ? n : Rcpp::sum(response), ny = n - nx;
    const int nr = categorical ? *std::max_element(xv.begin(), xv.end()) + 1 : 0;
    const int nc = categorical ? *std::max_element(yv.begin(), yv.end()) + 1 : 0;
    Plan p0(Rcpp::as<Rcpp::IntegerMatrix>(plans[0]), nx);
    Plan p1(categorical ? Rcpp::IntegerMatrix(p0.B, 0) : Rcpp::as<Rcpp::IntegerMatrix>(plans[1]), categorical ? 0 : ny, p0.B);
    wx.resize(nx); wy.resize(ny);
    Count count;
    int refined = 0;
    Key observed = 0, observed_secondary = 0;
    double raw_observed = 0;
    Rcpp::NumericVector captured(keep ? total : 0), captured_secondary(keep && use_boot ? total : 0);
    Rcpp::IntegerMatrix captured_indices(keep ? total : 0, keep ? n : 0);
    for (int row = 0; row < total; ++row) {
        if (row % 32 == 0) Rcpp::checkUserInterrupt();
        permutations.next(row);
        x.clear(); y.clear();
        if (categorical) for (int i = 0; i < n; ++i) perm_y[i] = yv[permutations.indices[i]];
        else for (int i = 0; i < n; ++i)
            (response[i] == 1 ? x : y).push_back(values[permutations.indices[i]]);
        const double raw = categorical ? chi2(xv, perm_y, nr, nc) : welch(x, y);
        const Key current = key(categorical ? raw : orient(raw, alt));
        if (row == 0) { observed = current; raw_observed = raw; }
        count.add(current, observed);
        Key secondary = 0;
        if (use_boot && (row == 0 || current == observed || keep)) {
            double sum = 0;
            for (int b = 0; b < p0.B; ++b) {
                if (categorical) {
                    for (int i = 0; i < n; ++i) weights[i] = p0.weights[static_cast<std::size_t>(i) * p0.B + b];
                    sum += chi2(xv, perm_y, nr, nc, &weights);
                } else {
                    for (int i = 0; i < nx; ++i) wx[i] = p0.weights[static_cast<std::size_t>(i) * p0.B + b];
                    for (int i = 0; i < ny; ++i) wy[i] = p1.weights[static_cast<std::size_t>(i) * p0.B + b];
                    sum += orient(welch(x, y, &wx, &wy), alt);
                }
            }
            secondary = key(sum / p0.B);
            if (row == 0) observed_secondary = secondary;
        }
        refined += current > observed || (current == observed && secondary >= observed_secondary);
        if (keep) {
            captured[row] = current / scale;
            if (use_boot) captured_secondary[row] = secondary / scale;
            for (int i = 0; i < n; ++i) captured_indices(row, i) = permutations.indices[i] + 1;
        }
    }
    Rcpp::NumericVector p = named(methods.size(), methods);
    for (int h = 0; h < methods.size(); ++h) {
        std::string method = Rcpp::as<std::string>(methods[h]);
        p[h] = method == "classic" ? count.p(total) : method == "randomized" ? count.p(total, u) : static_cast<double>(refined) / total;
    }
    Rcpp::List out = Rcpp::List::create(Rcpp::_["p_value"] = p,
        Rcpp::_["statistic"] = raw_observed, Rcpp::_["extremeness"] = observed / scale,
        Rcpp::_["tie_score"] = use_boot ? observed_secondary / scale : NA_REAL,
        Rcpp::_["greater"] = count.greater, Rcpp::_["equal"] = count.equal,
        Rcpp::_["n_assignments"] = total, Rcpp::_["u"] = u);
    if (alpha >= 0) out["reject"] = p <= alpha;
    if (keep) {
        out["permutation_statistics"] = captured; out["permutation_indices"] = captured_indices;
        if (use_boot) out["permutation_tie_scores"] = captured_secondary;
    }
    return out;
}
} // namespace bootei_detail

// [[Rcpp::export(rng = false)]]
Rcpp::List bootei_cpp(Rcpp::NumericMatrix x, Rcpp::IntegerVector y, std::string test,
                     std::string inference, Rcpp::CharacterVector methods,
                     int n_perm, int B, bool exact, int perm_seed, int u_seed,
                     double supplied_u, int alternative, Rcpp::List plans,
                     bool keep, std::string permutation, double alpha) {
    bootei_detail::Generator rng(u_seed, 0x554e4946U);
    const double u = supplied_u < 0 ? rng.uniform() : supplied_u;
    if (test == "binary")
        return bootei_detail::binary(x, y, inference, methods, n_perm, B, exact,
            perm_seed, u, alternative, plans, keep, permutation, alpha);
    return bootei_detail::univariate(x, y, test, methods, n_perm, exact,
        perm_seed, u, alternative, plans, keep, alpha);
}
