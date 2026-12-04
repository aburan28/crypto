#define main cyclic_zero_test_original_main
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#include "../cyclic_zero_test.cpp"
#pragma GCC diagnostic pop
#undef main

struct TensorProfile {
    std::vector<std::size_t> ranks;
    std::vector<std::size_t> capacities;
    std::size_t max_rank = 0;
    std::size_t middle_rank = 0;
    std::size_t max_capacity = 0;
    std::size_t parameters = 0;
    bool rank_repeat = true;
};

std::size_t rectangular_rank(const Field& f, const std::vector<u64>& input,
                             std::size_t rows, std::size_t cols, bool reverse) {
    auto a = input;
    std::size_t rank = 0;
    for (std::size_t step = 0; step < cols; ++step) {
        std::size_t col = reverse ? cols - 1 - step : step;
        std::optional<std::size_t> pivot;
        if (reverse) {
            for (std::size_t r = rows; r-- > rank;) if (a[r * cols + col]) { pivot = r; break; }
        } else {
            for (std::size_t r = rank; r < rows; ++r) if (a[r * cols + col]) { pivot = r; break; }
        }
        if (!pivot) continue;
        if (*pivot != rank) {
            for (std::size_t c = 0; c < cols; ++c)
                std::swap(a[rank * cols + c], a[*pivot * cols + c]);
        }
        u64 scale = f.inv(a[rank * cols + col]);
        for (std::size_t c = 0; c < cols; ++c) a[rank * cols + c] = f.mul(a[rank * cols + c], scale);
        for (std::size_t r = rank + 1; r < rows; ++r) {
            u64 coeff = a[r * cols + col];
            if (!coeff) continue;
            for (std::size_t c = 0; c < cols; ++c)
                a[r * cols + c] = f.sub(a[r * cols + c], f.mul(coeff, a[rank * cols + c]));
        }
        if (++rank == std::min(rows, cols)) break;
    }
    return rank;
}

unsigned log2_exact(std::size_t d) {
    unsigned t = 0;
    std::size_t x = 1;
    while (x < d) { x <<= 1; ++t; }
    assert(x == d);
    return t;
}

TensorProfile tensor_profile(const Field& f, const std::vector<u64>& matrix,
                             std::size_t d, bool gray) {
    unsigned t = log2_exact(d);
    TensorProfile out;
    for (unsigned cut = 1; cut < t; ++cut) {
        std::size_t rows = std::size_t(1) << (2 * cut);
        std::size_t cols = std::size_t(1) << (2 * (t - cut));
        std::vector<u64> unfolding(rows * cols);
        for (std::size_t i = 0; i < d; ++i) for (std::size_t j = 0; j < d; ++j) {
            std::size_t ii = gray ? (i ^ (i >> 1)) : i;
            std::size_t jj = gray ? (j ^ (j >> 1)) : j;
            std::size_t row = 0, col = 0;
            for (unsigned pos = 0; pos < t; ++pos) {
                unsigned bit = t - 1 - pos;
                std::size_t q = 2 * ((ii >> bit) & 1) + ((jj >> bit) & 1);
                if (pos < cut) row = 4 * row + q;
                else col = 4 * col + q;
            }
            unfolding[row * cols + col] = matrix[i * d + j];
        }
        std::size_t rank = rectangular_rank(f, unfolding, rows, cols, false);
        std::size_t repeat = rectangular_rank(f, unfolding, rows, cols, true);
        out.rank_repeat = out.rank_repeat && rank == repeat;
        out.ranks.push_back(rank);
        out.capacities.push_back(std::min(rows, cols));
    }
    out.max_rank = *std::max_element(out.ranks.begin(), out.ranks.end());
    out.max_capacity = *std::max_element(out.capacities.begin(), out.capacities.end());
    out.middle_rank = out.ranks[(t - 2) / 2];
    std::vector<std::size_t> all_ranks = {1};
    all_ranks.insert(all_ranks.end(), out.ranks.begin(), out.ranks.end());
    all_ranks.push_back(1);
    for (unsigned k = 0; k < t; ++k) out.parameters += 4 * all_ranks[k] * all_ranks[k + 1];
    return out;
}

std::vector<u64> rank1_tensor(const Field& f, std::size_t d, u64 seed) {
    unsigned t = log2_exact(d);
    std::array<std::array<u64, 4>, 6> weights{};
    SplitMix64 rng(seed);
    for (unsigned pos = 0; pos < t; ++pos) for (unsigned q = 0; q < 4; ++q)
        weights[pos][q] = rng.next() % (f.p - 1) + 1;
    std::vector<u64> out(d * d);
    for (std::size_t i = 0; i < d; ++i) for (std::size_t j = 0; j < d; ++j) {
        u64 value = 1;
        for (unsigned pos = 0; pos < t; ++pos) {
            unsigned bit = t - 1 - pos;
            std::size_t q = 2 * ((i >> bit) & 1) + ((j >> bit) & 1);
            value = f.mul(value, weights[pos][q]);
        }
        out[i * d + j] = value;
    }
    return out;
}

std::string vector_json(const std::vector<std::size_t>& values) {
    std::ostringstream out;
    out << '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out << ',';
        out << values[i];
    }
    out << ']';
    return out.str();
}

std::string tensor_json(const TensorProfile& p) {
    std::ostringstream out;
    out << "\"ranks\":" << vector_json(p.ranks)
        << ",\"capacities\":" << vector_json(p.capacities)
        << ",\"max_rank\":" << p.max_rank
        << ",\"middle_rank\":" << p.middle_rank
        << ",\"max_capacity\":" << p.max_capacity
        << ",\"parameters\":" << p.parameters
        << ",\"rank_repeat\":" << (p.rank_repeat ? "true" : "false");
    return out.str();
}

int main() {
    struct Panel { const char* id; u64 p, a, b; };
    const std::array<Panel, 3> panels = {{{"F0", 65537, 5, 7}, {"F1", 786433, 11, 19},
                                          {"F2", 2013265921, 2, 7}}};
    const std::array<std::size_t, 4> ds = {8, 16, 32, 64};
    for (const auto& panel : panels) {
        Field f{panel.p};
        Curve curve{f, panel.a, panel.b};
        u64 disc = f.add(f.mul(4, f.mul(panel.a, f.mul(panel.a, panel.a))),
                         f.mul(27, f.mul(panel.b, panel.b)));
        assert(disc != 0);
        u64 primitive = primitive_root(f);
        for (std::size_t d : ds) {
            u64 seed = MASTER_SEED ^ std::rotl(panel.p, 7) ^ std::rotl(u64(d), 29);
            FactorBase fb = build_factor_base(curve, primitive, d, seed);
            PairSupport pairs = build_pair_support(curve, fb.signed_points);
            Point fresh = hash_to_curve(curve, seed ^ 0x46524553485f5447ULL);
            auto [planted, ignored_source] = planted_target(curve, fb.signed_points,
                                                            seed ^ 0x504c414e54454454ULL);
            (void)ignored_source;
            const std::array<std::pair<const char*, Point>, 2> targets = {{{"fresh", fresh},
                                                                           {"planted", planted}}};
            for (const auto& [target_name, target] : targets) for (int sign1 : {1, -1}) for (int sign2 : {1, -1}) {
                MatrixResult result = build_matrix(curve, fb, pairs, target, sign1, sign2);
                Metrics predecessor = metrics(f, result.matrix, d, fb.zeta);
                u64 control_seed = seed ^ (u64(target_name[0]) << 11)
                                   ^ (u64(std::int64_t(sign1)) << 1)
                                   ^ (u64(std::int64_t(sign2)) << 9);
                auto shuffled = shuffled_control(result.matrix, control_seed);
                auto rank1 = rank1_tensor(f, d, control_seed ^ 0x54545f52414e4b31ULL);
                const std::array<std::pair<const char*, std::vector<u64>>, 4> arms = {{
                    {"natural", result.matrix}, {"gray", result.matrix},
                    {"shuffled", shuffled}, {"rank1", rank1},
                }};
                for (const auto& [arm, values] : arms) {
                    bool gray = std::string(arm) == "gray";
                    TensorProfile profile = tensor_profile(f, values, d, gray);
                    std::cout << "{\"type\":\"tensor\",\"field\":\"" << panel.id
                              << "\",\"p\":" << panel.p << ",\"a\":" << panel.a
                              << ",\"b\":" << panel.b << ",\"d\":" << d
                              << ",\"target\":\"" << target_name << "\",\"sign1\":" << sign1
                              << ",\"sign2\":" << sign2 << ",\"arm\":\"" << arm << "\"," << tensor_json(profile);
                    if (std::string(arm) == "natural") {
                        std::cout << ",\"zeros\":" << result.zeros
                                  << ",\"baseline_hits\":" << result.baseline_hits
                                  << ",\"mismatches\":" << result.mismatches
                                  << ",\"replay_failures\":" << result.replay_failures
                                  << ",\"witness_count\":" << result.witnesses.size()
                                  << ",\"pre_rank\":" << predecessor.rank
                                  << ",\"pre_disp_h\":" << predecessor.disp_h
                                  << ",\"pre_disp_t\":" << predecessor.disp_t
                                  << ",\"pre_fourier_support\":" << predecessor.fourier_support
                                  << ",\"pre_roundtrip\":" << (predecessor.roundtrip ? "true" : "false")
                                  << ",\"pre_rank_repeat\":" << (predecessor.rank_repeat ? "true" : "false");
                    }
                    std::cout << "}\n";
                }
            }
        }
    }
}
