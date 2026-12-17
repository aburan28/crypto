// Finite accounting for the literal counter. Never instantiate its large table.
#include <gmpxx.h>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Z = mpz_class;
using U = std::uint64_t;
void check(bool ok) {
    if (!ok) throw std::logic_error("dispatch audit mismatch");
}
Z power(unsigned long base, unsigned long exponent) {
    Z n;
    mpz_ui_pow_ui(n.get_mpz_t(), base, exponent);
    return n;
}
void row(const std::string& name, const Z& v) {
    std::cout << name << ',' << v << '\n';
}

struct Counts { U leaves, constructors; };
// Count the two syntactic branches separately, including each decision's
// two sequence constructors, assignment, read and conditional.
Counts tree(int depth) {
    if (depth == 0) return {1,1};
    const Counts l = tree(depth-1), r = tree(depth-1);
    return {l.leaves+r.leaves, 5+l.constructors+r.constructors};
}
void controls() {
    for (int t=1; t<=3; ++t) {
        Counts total{0,1}; // dispatch zero = skip
        for (int j=0; j<t; ++j) {
            auto subtree = tree(7*j);
            total.leaves += subtree.leaves;
            total.constructors += 3+subtree.constructors;
        }
        const U leaves = ((U{1} << (7*t))-1)/127;
        check(total.leaves == leaves && total.constructors == 6*leaves-2*t+1);
    }
    int paths=0, loops=0;
    for (int t=1; t<=64; ++t) {
        for (int ell=0; ell<t; ++ell) {
            int source=0, compiled=0;
            for (int k=t-1; ; --k) {
                source += 3;
                compiled += 2 + 3; // seq and branch plus setK's zero and tail
                for (int i=0; i<k; ++i) compiled += 2;
                if (ell>=k) break;
            }
            for (int i=0; i<7*ell; ++i) source += 5;
            ++source;
            check(source == 3*t+32*ell+1);
            check(compiled == (t-ell)*(t+ell+4));
            ++paths;
        }
    }
    // Count lenC exactly. Bound each cset using L115_Bits:57-60.
    for (int w=1; w<=14; ++w) {
        for (int v=0; v<1<<w; ++v) {
            int x=v, scan=7, lower=3, upper=3, last=0;
            for (int i=0; i<w; ++i) {
                if (x%2) last=i+1;
                scan += x%2 ? 7 : 5;
                lower += 1 + 2 + 1 + 2;
                upper += 1 + 2 + 1 + 2*(7*x+18);
                x/=2;
            }
            const int ones=std::popcount(unsigned(v));
            check(x==0 && last==int(std::bit_width(unsigned(v))));
            check(scan==7+5*w+2*ones);
            check(4+scan+lower == 11*w+14+2*ones);
            check(4+scan+upper == 45*w+14+28*v-12*ones);
            ++loops;
        }
    }
    row("toy_unshared_thresholds",3);
    row("toy_dispatch_paths",paths);
    row("toy_output_cases",loops);
}
} // namespace

int main() {
    std::cout << "quantity,integer\n";
    controls();
    const Z p=power(2,61)-1;
    const int m=7, h=420, bound=h+1, prefix_bits=m*(std::bit_width(unsigned(bound))+1);
    check(power(h,m)<p && power(bound,m)>p && prefix_bits==70);
    const Z u=1544832*m, t0=18*m*m+3*m+1, t=4*u*u*u*u;
    check(t>t0);
    const Z w=(m-1)*t+1;
    const int limit=5*61+prefix_bits+1;
    const int gen=61+61+std::bit_width(0x54aa66b458b77ecULL)
                  +std::bit_width(0x112c917afe3d4fd3ULL)
                  +std::bit_width(0x0ef721929b08bfaaULL)+1;
    for (int n=0; n<=prefix_bits; ++n)
        check(gen+n<=limit && 5*61+n+1<t);
    const Z vmax=power(2*bound,m-1);
    const Z lookup_min=3*t+1, lookup_max=lookup_min+32*limit;
    const Z short_min=lookup_min+11*w+14;
    const Z short_max=lookup_max+45*w+14+28*vmax;
    const Z compiled_min=(t-limit)*(t+limit+4);
    check(gen==303 && limit==376 && mpz_sizeinbase(vmax.get_mpz_t(),2)==59);
    row("edge_length_upper",limit);
    row("generator_root_edge_length",gen);
    row("generator_root_tree_log2_leaves",7*gen);
    row("threshold_quadratic",t0);
    row("network_coefficient",u);
    row("dispatch_threshold",t);
    row("full_tree_geometric_sum_exponent",7*t);
    row("output_width",w);
    row("value_upper",vmax);
    row("generator_source_lookup",3*t+32*gen+1);
    row("source_short_per_count_lower",short_min);
    row("source_short_per_count_upper",short_max);
    row("compiled_dispatch_per_count_lower",compiled_min);
    row("compiled_dispatch_per_count_upper",t*(t+4));
    // Rounded outward from #8357 ledger.csv. replay.sh checks these inputs.
    const Z weighted_lower=689028, weighted_upper=82190812, fixed_lower=1356322;
    row("weighted_source_short_mean_lower",weighted_lower*short_min);
    row("weighted_source_short_mean_upper",weighted_upper*short_max);
    row("weighted_compiled_dispatch_mean_lower",weighted_lower*compiled_min);
    row("weighted_compiled_dispatch_mean_upper",weighted_upper*t*(t+4));
    row("fixed_first_block_source_short_mean_lower",fixed_lower*short_min);
    row("native_table_value_bytes",8*p);
    row("guarded_table_insertions_per_valid_count",2*p);
    row("standalone_y_tests_if_completed",bound*p);
    row("guarded_weighted_mean_insertions_if_completed_lower",weighted_lower*2*p);
}
