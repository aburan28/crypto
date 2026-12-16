// Public P-61 only. Count lifts and evaluate rational bounds, without sampling.
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Z = mpz_class;
using Q = mpq_class;
const Z p("2305843009213693951"), r("2305843010027268529");
const Z curve_b("54aa66b458b77ec", 16);
constexpr int h = 420, m = 7;

Z power(int x, int e) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(), x, e);
    return z;
}
Z choose(int n, int k) {
    Z z;
    mpz_bin_uiui(z.get_mpz_t(), n, k);
    return z;
}
Z mod_power(const Z& x, const Z& e) {
    Z z;
    mpz_powm(z.get_mpz_t(), x.get_mpz_t(), e.get_mpz_t(), p.get_mpz_t());
    return z;
}
Z ceil_sqrt(const Q& q) {
    Z z, whole = q.get_num() / q.get_den();
    mpz_sqrt(z.get_mpz_t(), whole.get_mpz_t());
    if (z*z < q) ++z;
    return z;
}
void require(bool ok) {
    if (!ok) throw std::logic_error("Failed P-61 ledger invariant");
}
int lift(int x) {
    const Z a = (curve_b + x*x*x - 3*x) % p;
    const Z euler = mod_power(a, (p-1)/2);
    const Z y = mod_power(a, (p+1)/4);
    require(a != 0 && (euler == 1 || euler == p-1));
    require((y*y % p == a) == (euler == 1));
    return euler == 1 ? 1 : 0;
}
Q weight(int f, int zero, bool restrict_pairs=false) {
    if (f <= (restrict_pairs ? 8 : 2)) return 0;
    Z legal = f*(f-2);
    for (int i=2; i<m; ++i) legal *= f-2-(restrict_pairs ? i : 0);
    return Q(2*legal*legal)/(f+2*zero+2);
}
void entry(const std::string& name, Q q) {
    q.canonicalize();
    const Z floor = q.get_num()/q.get_den();
    require(q >= 0);
    std::cout << name << ',' << q << ',' << floor << ',' << floor+(q>floor) << '\n';
}
} // namespace

int main() {
    require(power(h,m)<p && power(h+1,m)>p && p%4==3 && r%2==1);
    const int zero = lift(0);
    int fixed = zero;
    for (int x=1; x<=h; ++x) fixed += lift(x);
    std::cout << "quantity,exact,floor,ceiling\n";
    entry("zero_column", zero);
    entry("fixed_columns", fixed);
    Z vectors = 0;
    for (int w=1; w<=m; w+=2)
        for (int j=1; j<=w; ++j)
            vectors += power(2,j)*choose(fixed,j)*choose(w-1,j-1);
    const Q fixed_min = Q((fixed+1)*r)/vectors;
    entry("fixed_net_vectors", vectors);
    entry("fixed_draws_lower_first_block", fixed_min);
    entry("fixed_misses_lower_first_block", fixed_min-(fixed+1));
    entry("fixed_prefix_counts_lower_first_block", fixed_min*(r-1)/r+70*(fixed+1));

    const Z root = ceil_sqrt(Q(p));
    const Q V = h + Q(h*(h-1)*(11*root+5))/(p-1);
    const Q mean_error = Q(h*(5*root+1))/(p-1);
    const int clipped = 409;
    require(2*(h-clipped) > mean_error &&
            (2*(h-clipped)-mean_error)*(2*(h-clipped)-mean_error) > V);
    const Q alpha = weight(clipped,zero,true)/weight(h,zero,true);
    // For |d| <= h, (h+d)^7 <= h^7 + 7h^6 d + 120h^5 d^2.
    const Q seventh = power(h,7) + 7*power(h,6)*mean_error + 120*power(h,5)*V;
    Z matching = 1;
    for (int j=1; j<2*m; j+=2) matching *= j;
    const Q moving = Q(2*m*power(4,m)*power(h,2*m))/(p-1);
    const Q mu = matching*seventh + moving;
    // f^7 W(min(f,h))/W(f) <= h^7 on every accepted model.
    const Q effective = matching*power(h,m) + moving;
    const Q coarse = matching*power(2*h,m) + moving;
    require(effective < mu && mu < coarse);
    const Q blocks = Q(r)/(r-1);
    const Q restricted = 5040*power(h,7) + moving;
    const Q upper = r*restricted/weight(clipped,zero,true)*blocks;
    require(upper < r*effective/weight(clipped,zero)*blocks);
    // E[b | accepted] <= h/2+zero+sqrt(V/alpha)/2.
    const int bmax = h/2 + zero + static_cast<int>(ceil_sqrt(V/(4*alpha)).get_ui());
    require(bmax <= h+zero);
    const Q lower = Q(r*(bmax+1))/choose(2*bmax+6,7)*blocks;
    const Q rows_upper = (bmax+1)*blocks;
    require(lower<=upper && lower>rows_upper);
    entry("size_second_moment_upper", V);
    entry("mean_error_upper", mean_error);
    entry("acceptance_lower", alpha);
    entry("expected_lift_tests_upper", 1+h/alpha); // x=0 once, all scales
    entry("seventh_moment_upper", seventh);
    entry("coarse_expected_draws_upper_retries", r*coarse/weight(clipped,zero)*blocks);
    entry("energy_upper", mu);
    entry("moment_expected_draws_upper_retries", r*mu/weight(clipped,zero)*blocks);
    entry("weighted_energy_upper", effective);
    entry("unrestricted_weighted_draws_upper_retries", r*effective/weight(clipped,zero)*blocks);
    entry("opposite_free_weighted_energy_upper", restricted);
    entry("accepted_mean_columns_upper", bmax);
    entry("expected_rows_upper_retries", rows_upper);
    entry("expected_draws_lower_retries", lower);
    entry("expected_draws_upper_retries", upper);
    entry("expected_misses_lower_retries", lower-rows_upper);
    entry("expected_prefix_counts_lower_retries", lower*(r-1)/r);
    entry("expected_prefix_counts_upper_retries", upper*(r-1)/r+70*rows_upper);
}
