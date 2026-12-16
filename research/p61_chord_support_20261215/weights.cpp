// Exact rational bounds on draws, not measured costs. All sizes are public.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Z = mpz_class;
using Q = mpq_class;
const Z p("2305843009213693951"), r("2305843010027268529");
void require(bool ok) {
    if (!ok) throw std::logic_error("weight check failed");
}
Z power(int x, int k) {
    Z v;
    mpz_ui_pow_ui(v.get_mpz_t(), x, k);
    return v;
}
Z ceiling(Q x) {
    x.canonicalize();
    Z n;
    mpz_cdiv_q(n.get_mpz_t(), x.get_num().get_mpz_t(), x.get_den().get_mpz_t());
    return n;
}
// Count words with no pair of opposite signs of the same coordinate.
// From j occupied labels, reuse one of j or add one of f-2j new points.
Z words(int f, int n) {
    std::array<Z,8> counts{1};
    for (int k=0; k<n; ++k) {
        for (int j=k+1; j>0; --j)
            counts[j]=j*counts[j]+(f-2*(j-1))*counts[j-1];
        counts[0]=0;
    }
    Z total=0, distinct=1, independent=0;
    for (int i=1; i<=n; ++i) {
        total+=counts[i];
        // Signed label choice times onto maps, by inclusion-exclusion.
        distinct=distinct*(f-2*(i-1))/i;
        Z onto=0;
        for (int j=0; j<=i; ++j) {
            Z c;
            mpz_bin_uiui(c.get_mpz_t(),i,j);
            onto+=((i-j)%2 ? -1:1)*c*power(j,n);
        }
        independent+=distinct*onto;
    }
    require(total==independent);
    return total;
}
struct Family {
    const char *name;
    int h, extra;
    bool shift;
    int previous;
};
void ledger(const Family& data, bool curved) {
    const auto [name,h,z,shift,previous]=data;
    const Z params=shift ? p:Z(p-1);
    Z root;
    mpz_sqrt(root.get_mpz_t(),p.get_mpz_t());
    ++root;
    const Z cross=shift ? Z(5*root):Z(11*root+5);
    const Q variance=h+Q(h*(h-1)*cross)/params;
    // The Dickson means are >= h at P-61. Only a one-sided error is needed.
    require(r>p+2 && p%4==3 && r%2==1);
    const Q error=z ? Q(h*(5*root+1))/params:Q(0);
    Q mean=1-13*error/h;
    if (curved) mean-=169*variance/(4*h*h);
    require(mean>0);
    const int cap=curved ? 2:14;
    Q B=0,C=0;
    int atB=0,atC=0,eligible=0;
    for (int f=0; f<=2*h; f+=2) {
        const Q t=Q(13*(f-h))/h;
        Q q=1+t;
        if (curved) q-=t*t/4;
        require(q<=cap);
        if (q<=0) continue;
        ++eligible;
        const Z available=words(f,7)-words(f,6)-f;
        require(f>=4 && available>0);
        const Q ratio=q*(f/2+z+1)/available;
        if (ratio>B) { B=ratio; atB=f; }
        if (ratio/available>C) { C=ratio/available; atC=f; }
    }
    const Q moving=Q((shift?1:2)*7*power(4,7)*power(h,14))/params;
    const Q expected=r*(5040*B+C*moving)/mean*r/(r-1);
    const Q lifts=z+h*cap/mean;
    // Constant law in the relaxed moment problem. It need not be a curve.
    const Z jh=words(h,7)-words(h,6)-h;
    const Q proxy=r*(h/2+z+1)*(Q(5040)/jh+moving/(jh*jh))*r/(r-1);
    require(expected>=proxy);
    const Z possible_ppm=ceiling(1000000*(1-proxy/expected));
    require(B>0 && C>0 && expected>0 && eligible>0);
    std::cout << name << ',' << (curved?"quadratic":"linear") << ',' << h << ','
              << z << ',' << eligible << ',' << mean << ',' << cap << ',' << B << ','
              << atB << ',' << C << ',' << atC << ',' << ceiling(lifts) << ','
              << expected << ',' << ceiling(expected) << ',' << previous << ','
              << proxy << ',' << possible_ppm << '\n';
}
} // namespace

int main() {
    std::cout << "family,weight,h,z,eligible_even_sizes,weight_mean_lower,weight_cap,"
                 "B,first_max_B_at,C,first_max_C_at,expected_lifts_ceiling,"
                 "expected_draws_upper,expected_draws_ceiling,previous_ceiling,"
                 "constant_law_proxy,max_proxy_reduction_ppm\n";
    for (const Family& data: std::array<Family,3>{{
        {"interval_scaled",420,1,false,82175062},
        {"dickson_scaled",1024,0,false,171881188},
        {"dickson_shifted",1024,0,true,96973420}}}) {
        ledger(data,false);
        ledger(data,true);
    }
}
