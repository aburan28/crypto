// Offline rational check of the P-61 interval m=7 expectation ledger.
// Run from this directory. No curve arithmetic, queries, or timing.
#include <gmpxx.h>

#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

using Z = mpz_class;
using Q = mpq_class;

struct IntervalRow {
    Q exact;
    Z floor;
    Z ceiling;
};

static Z binom(unsigned long n, unsigned long k) {
    Z out;
    mpz_bin_uiui(out.get_mpz_t(), n, k);
    return out;
}

static Z power(const Z& x, unsigned long exponent) {
    Z out;
    mpz_pow_ui(out.get_mpz_t(), x.get_mpz_t(), exponent);
    return out;
}

static Z floor_q(const Q& x) {
    Z out;
    mpz_fdiv_q(out.get_mpz_t(), x.get_num().get_mpz_t(), x.get_den().get_mpz_t());
    return out;
}

static Z ceil_q(const Q& x) {
    Z out;
    mpz_cdiv_q(out.get_mpz_t(), x.get_num().get_mpz_t(), x.get_den().get_mpz_t());
    return out;
}

static Q rational(const Z& numerator, const Z& denominator) {
    if (denominator == 0) throw std::runtime_error("zero denominator");
    Q out(numerator, denominator);
    out.canonicalize();
    return out;
}

static std::map<std::string, IntervalRow> read_interval(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::string line;
    std::getline(in, line);
    if (line != "quantity,exact,floor,ceiling") throw std::runtime_error("interval header changed");
    std::map<std::string, IntervalRow> rows;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream fields(line);
        std::string key, exact, low, high;
        if (!std::getline(fields, key, ',') || !std::getline(fields, exact, ',') ||
            !std::getline(fields, low, ',') || !std::getline(fields, high, ','))
            throw std::runtime_error("bad interval row");
        Q value(exact);
        value.canonicalize();
        IntervalRow row{value, Z(low), Z(high)};
        if (row.floor != floor_q(value) || row.ceiling != ceil_q(value))
            throw std::runtime_error("incorrect outward rounding: " + key);
        if (!rows.emplace(key, row).second) throw std::runtime_error("duplicate interval row");
    }
    return rows;
}

static std::map<std::string, Z> read_dispatch(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::string line;
    std::getline(in, line);
    if (line != "quantity,integer") throw std::runtime_error("dispatch header changed");
    std::map<std::string, Z> rows;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const auto comma = line.find(',');
        if (comma == std::string::npos) throw std::runtime_error("bad dispatch row");
        const auto key = line.substr(0, comma);
        if (!rows.emplace(key, Z(line.substr(comma + 1))).second)
            throw std::runtime_error("duplicate dispatch row");
    }
    return rows;
}

static void emit(const std::string& phase, const std::string& quantity, const Q& value,
                 const std::string& unit, const std::map<std::string, IntervalRow>& pinned,
                 const std::string& pinned_key = "") {
    std::string check = "derived";
    if (!pinned_key.empty()) {
        if (value != pinned.at(pinned_key).exact)
            throw std::runtime_error("mismatch: " + pinned_key);
        check = "pinned_exact";
    }
    std::cout << phase << ',' << quantity << ',' << value.get_str() << ',' << unit << ','
              << check << '\n';
}

static void emit_int(const std::string& phase, const std::string& quantity, const Z& value,
                     const std::string& unit, const std::map<std::string, Z>& pinned,
                     const std::string& pinned_key = "") {
    std::string check = "derived";
    if (!pinned_key.empty()) {
        if (value != pinned.at(pinned_key)) throw std::runtime_error("mismatch: " + pinned_key);
        check = "pinned_integer";
    }
    std::cout << phase << ',' << quantity << ',' << value.get_str() << ',' << unit << ','
              << check << '\n';
}

int main(int argc, char** argv) {
    (void)argv;
    if (argc != 1) {
        std::cerr << "usage: ledger (run from research/p61_interval_expectation_20261215)\n";
        return 2;
    }
    try {
        const auto interval = read_interval("../p61_interval_m7_20261215/ledger.csv");
        const auto dispatch = read_dispatch("../p61_interval_cost_20261215/dispatch.csv");
        const Z p = (Z(1) << 61) - 1;
        const Z r("2305843010027268529");
        const Z h = 420, a = 409, z = 1;
        Z c;
        mpz_sqrt(c.get_mpz_t(), p.get_mpz_t());
        if (c * c < p) ++c;
        const Q retry = rational(r, r - 1);
        const Q affine = rational(r - 1, r);
        const auto J = [](const Z& x) {
            if (x <= 8) return Z(0);
            Z out = x * (x - 2);
            for (unsigned long i = 2; i <= 6; ++i) out *= x - 2 - i;
            return out;
        };
        const auto W = [&](const Z& x) { return rational(2 * power(J(x), 2), x + 2 * z + 2); };
        const Q V = h + rational(h * (h - 1) * (11 * c + 5), p - 1);
        const Q e = rational(h * (5 * c + 1), p - 1);
        const Q margin = 2 * (h - a) - e;
        if (margin <= 0 || margin * margin <= V)
            throw std::runtime_error("Jensen acceptance margin failed");
        const Q alpha = W(a) / W(h);
        // The lift at zero is invariant under scaling and is tested once.
        const Q lift = 1 + Q(h) / alpha;
        const Q R = rational(14 * power(Z(4), 7) * power(h, 14), p - 1);
        const Q energy = 5040 * power(h, 7) + R;
        const Q draws_one = Q(r) * energy / W(a);
        const Q draws_all_upper = draws_one * retry;
        const Z b_fixed = 202, n_fixed = b_fixed + 1;
        Z vectors = 0;
        for (unsigned long j : {1UL, 3UL, 5UL, 7UL})
            for (unsigned long i = 1; i <= j; ++i)
                vectors += power(Z(2), i) * binom(202, i) * binom(j - 1, i - 1);
        const Q fixed_draws = rational(n_fixed * r, vectors);
        const Q fixed_misses = fixed_draws - n_fixed;
        const Q fixed_prefix = affine * fixed_draws + 70 * n_fixed;
        const Z b_upper = 224;
        if (Q(b_upper - h / 2 - z) <= 0 ||
            4 * power(b_upper - h / 2 - z, 2) < V / alpha)
            throw std::runtime_error("mean-column Cauchy-Schwarz check failed");
        const Q rows_all_upper = Q(b_upper + 1) * retry;
        const Q draws_all_lower = rational(r * (b_upper + 1), binom(454, 7)) * retry;
        const Q misses_all_lower = draws_all_lower - rows_all_upper;
        const Q prefix_all_lower = affine * draws_all_lower;
        const Q prefix_all_upper = affine * draws_all_upper + 70 * rows_all_upper;
        const Z n_max = 422;
        if (r < 4 * n_max + 1) throw std::runtime_error("matrix size condition failed");
        const Q matrix_success = Q(1) - rational(n_max - 1, r - 1)
                                        - rational(n_max + 1, r);
        if (matrix_success <= Q(1, 2))
            throw std::runtime_error("matrix trial success not above one half");

        std::cout << "phase,quantity,exact,unit,check\n";
        emit("model", "zero_column", Q(z), "lifting_abscissae", interval,
             "zero_column");
        emit("model", "second_moment_upper", V, "signed_lifts_squared", interval,
             "size_second_moment_upper");
        emit("model", "mean_error_upper", e, "signed_lifts", interval, "mean_error_upper");
        emit("model", "acceptance_lower", alpha, "probability", interval, "acceptance_lower");
        emit("setup", "lift_tests_upper", lift, "tests", interval, "expected_lift_tests_upper");
        emit("query", "moving_energy_allowance", R, "ordered_pairs", interval);
        emit("query", "opposite_free_energy_upper", energy, "ordered_pairs", interval,
             "opposite_free_weighted_energy_upper");
        emit("query", "weighted_draws_one_block_upper", draws_one, "whole_group_draws", interval);
        emit("retry", "zero_denominator_block_multiplier", retry, "blocks", interval);
        emit("query", "weighted_draws_all_retries_upper", draws_all_upper, "whole_group_draws",
             interval, "expected_draws_upper_retries");
        emit("fixed", "net_vectors", Q(vectors), "signed_rows", interval,
             "fixed_net_vectors");
        emit("fixed", "columns", Q(b_fixed), "columns", interval,
             "fixed_columns");
        emit("fixed", "draws_first_block_lower", fixed_draws, "whole_group_draws", interval,
             "fixed_draws_lower_first_block");
        emit("fixed", "misses_first_block_lower", fixed_misses, "misses", interval,
             "fixed_misses_lower_first_block");
        emit("fixed", "prefix_first_block_lower", fixed_prefix, "count_calls", interval,
             "fixed_prefix_counts_lower_first_block");
        emit("retry", "mean_columns_upper", Q(b_upper), "columns", interval,
             "accepted_mean_columns_upper");
        emit("retry", "rows_all_retries_upper", rows_all_upper, "retained_rows", interval,
             "expected_rows_upper_retries");
        emit("query", "draws_all_retries_lower", draws_all_lower, "whole_group_draws", interval,
             "expected_draws_lower_retries");
        emit("query", "misses_all_retries_lower", misses_all_lower, "misses", interval,
             "expected_misses_lower_retries");
        emit("count", "prefix_all_retries_lower", prefix_all_lower, "count_calls", interval,
             "expected_prefix_counts_lower_retries");
        emit("count", "prefix_all_retries_upper", prefix_all_upper, "count_calls", interval,
             "expected_prefix_counts_upper_retries");
        emit("matrix", "trial_success_lower_n_le_422", matrix_success, "probability", interval);
        emit("matrix", "attempts_per_block_upper", Q(1) / matrix_success,
             "attempts_per_block", interval);
        emit("matrix", "attempts_all_retries_upper", retry / matrix_success,
             "attempts", interval);

        const Z short_lower = dispatch.at("source_short_per_count_lower");
        const Z short_upper = dispatch.at("source_short_per_count_upper");
        const Z compiled_lower = dispatch.at("compiled_dispatch_per_count_lower");
        const Z compiled_upper = dispatch.at("compiled_dispatch_per_count_upper");
        emit_int("dispatch", "fixed_short_mean_lower_rounded",
                 interval.at("fixed_prefix_counts_lower_first_block").floor * short_lower,
                 "source_steps", dispatch, "fixed_first_block_source_short_mean_lower");
        emit_int("dispatch", "weighted_short_mean_lower_rounded",
                 interval.at("expected_prefix_counts_lower_retries").floor * short_lower,
                 "source_steps", dispatch, "weighted_source_short_mean_lower");
        emit_int("dispatch", "weighted_short_mean_upper_rounded",
                 interval.at("expected_prefix_counts_upper_retries").ceiling * short_upper,
                 "source_steps", dispatch, "weighted_source_short_mean_upper");
        emit_int("dispatch", "weighted_compiled_mean_lower_rounded",
                 interval.at("expected_prefix_counts_lower_retries").floor * compiled_lower,
                 "dispatch_steps", dispatch, "weighted_compiled_dispatch_mean_lower");
        emit_int("dispatch", "weighted_compiled_mean_upper_rounded",
                 interval.at("expected_prefix_counts_upper_retries").ceiling * compiled_upper,
                 "dispatch_steps", dispatch, "weighted_compiled_dispatch_mean_upper");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
