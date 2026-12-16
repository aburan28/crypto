// Exact arithmetic for the P-61 proofs in PROOF_NOTE.md. Input counts are
// the frozen pair_spectrum.json census. All probabilities below are rational.
#include <gmpxx.h>
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Z = mpz_class;
using Q = mpq_class;
constexpr int h = 1024, m = 7, B = 486, pairs = B*B, F = 960;
const Z p("2305843009213693951"), r("2305843010027268529");
Z powz(unsigned long a, unsigned long n) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(),a,n);
    return z;
}
Z binom(int a, int b) {
    Z z;
    mpz_bin_uiui(z.get_mpz_t(),a,b);
    return z;
}
Z ceiling(Q q) {
    q.canonicalize();
    Z result;
    mpz_cdiv_q(result.get_mpz_t(),q.get_num().get_mpz_t(),q.get_den().get_mpz_t());
    return result;
}
void fraction(const std::string& key, Q q) {
    q.canonicalize();
    std::cout << "    \"" << key << "\": {\"exact\": \"" << q
              << "\", \"approx\": " << q.get_d() << "},\n";
}
Z mass(int f) { return f * powz(std::max(0,f-2),m-1); }
Q weight(int f) { return Q(2*mass(f)*mass(f))/(f+2); }

void family(bool shift) {
    const Z params = shift ? p : Z(p-1);
    Z sqrt_upper;
    mpz_sqrt(sqrt_upper.get_mpz_t(),p.get_mpz_t());
    ++sqrt_upper;
    Z pairing = powz(2*h,m);
    for (int i=1; i<2*m; i+=2) pairing *= i;
    const Z degree = m*powz(4,m);
    const Q mu = pairing + Q((shift ? 1 : 2)*degree*powz(h,2*m))/params;
    const Z cross = shift ? Z(5*sqrt_upper) : Z(11*sqrt_upper+5);
    const Q variance = h + Q(h*(h-1)*cross)/params;
    // In either family the mean is at least h. In the scaling case even
    // the maximal possible two points at x=0 give this lower bound.
    const Q mean_lower = Q(h*(r-1-(shift ? 0 : 2)))/params;
    if (mean_lower < h || variance >= 34*34 || p%4 != 3 || r%2 != 1)
        throw std::logic_error("P-61 size inputs");
    const int clipped_floor = h-17;
    const Q good = Q(3,4) - variance/powz(h-(F-2),2);
    const Q support = Q(mass(F)*mass(F))/(4*mu);
    const Q delta = support/r;
    const Q accept = weight(clipped_floor)/weight(h);
    const Q calls = r*mu/weight(clipped_floor);
    const Q with_retries = calls*r/(r-1);
    std::cout << "  \"" << (shift ? "translation" : "scaling") << "\": {\n";
    fraction("energy_mean_upper",mu);
    fraction("squared_size_deviation_mean_upper",variance);
    fraction("good_fraction_lower",good);
    fraction("generic_fraction_on_good_lower",delta);
    std::cout << "    \"generic_target_count_lower\": " << ceiling(support) << ",\n"
              << "    \"good_model_round_cap\": " << ceiling(2*(h+1)/delta) << ",\n";
    fraction("weighted_acceptance_lower",accept);
    fraction("weighted_mean_parameters_upper",1/accept);
    fraction("weighted_mean_lift_tests_upper",h/accept);
    fraction("weighted_mean_queries_upper_with_retries",with_retries);
    std::cout << "    \"weighted_mean_queries_upper_rounded_up\": "
              << ceiling(with_retries) << "\n  },\n";
}

void fixed() {
    Z rows = 0;
    std::cout << "  \"fixed\": {\n    \"net_row_shells\": {";
    for (int w=1; w<=m; w+=2) {
        Z shell = 0;
        for (int j=1; j<=w; ++j)
            shell += powz(2,j)*binom(B,j)*binom(w-1,j-1);
        rows += shell;
        if (w>1) std::cout << ", ";
        std::cout << "\"" << w << "\": \"" << shell << "\"";
    }
    const Q yield = Q(rows)/(r-1);
    const Q calls = (B+1)/yield;
    const Q misses = calls-(B+1);
    const int a = 2*B, b = 3*(2*pairs+1)-2;
    if (a+b-3 >= r || b-1 == 6*(a-1)) throw std::logic_error("restricted grid");
    std::cout << "},\n    \"net_rows\": \"" << rows << "\",\n";
    fraction("mean_distinct_rows_per_nonidentity_query_upper",yield);
    fraction("mean_calls_for_487_rows_lower",calls);
    fraction("mean_misses_lower",misses);
    fraction("full_pair_inspections_lower",calls*pairs);
    fraction("empty_call_triple_inspections_lower",misses*binom(a+2,3));
    std::cout << "    \"generic_support_lower\": " << a+b-3 << "\n  }\n";
}
} // namespace

int main() {
    std::cout << std::setprecision(17)
              << "{\n  \"standing\": \"proposed bounds, no target timing\",\n"
              << "  \"curve\": \"icv1-fp61-tm813574577-a3b71255\",\n"
              << "  \"h\": " << h << ", \"m\": " << m << ", \"threshold\": " << F
              << ", \"kappa\": 4,\n";
    family(false);
    family(true);
    fixed();
    std::cout << "}\n";
}
