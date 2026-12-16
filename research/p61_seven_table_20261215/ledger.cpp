// Static integer bounds. No target data, group implementation or large table.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <algorithm>
using Z = mpz_class;
using Q = mpq_class;
const Z r("2305843010027268529"), p("2305843009213693951");
const Q gamma_retry=Q(r)/(r-1);
void check(bool ok) {
    if (!ok) throw std::logic_error("seven-sum ledger invariant");
}
Z two(unsigned i) { return Z(1)<<i; }
Z choose(int n, int k) {
    Z z;
    mpz_bin_uiui(z.get_mpz_t(),n,k);
    return z;
}
Z down(Q x) {
    Z z;
    mpz_fdiv_q(z.get_mpz_t(),x.get_num_mpz_t(),x.get_den_mpz_t());
    return z;
}
Z up(Q x) { return -down(-x); }
Z norm(int b,int j) {
    Z z=0;
    for (int k=1;k<=j;++k) z+=two(k-1)*choose(b,k)*choose(j-1,k-1);
    return z;
}
Z capacity(int b) {
    Z sum=-b, alternative=0;
    const std::array<int,8> c{0,3,24,88,192,256,192,64};
    for (int j=1;j<=7;j+=2) sum+=norm(b,j);
    for (int j=1;j<=7;++j) alternative+=c[j]*choose(b,j);
    check(sum==alternative);
    // [x^7] (1+x)^(b-1)/(1-x)^(b+1), oriented.
    Z oriented=0;
    for (int j=0;j<=7;++j) oriented+=choose(b-1,j)*choose(b+7-j,7-j);
    check(oriented==2*(sum+b));
    return sum;
}
struct Opt {
    int b;
    Z m;
    Q draws, lower;
};
Opt minimum(int b, Q price, Z cap) {
    Q a=gamma_retry*(b+1)*r/2;
    Z m=sqrt(down(a/price));
    check(price*m*m<=a && a<price*(m+1)*(m+1));
    if (price*m*(m+1)<a) ++m;
    if (m>cap) m=cap;
    check(m>=1 && (m==1 || price*(m-1)*m<=a) && (m==cap || price*m*(m+1)>=a));
    return {b,m,a/m,price*m+a/m};
}
void scenario(Q price, Z cap) {
    Z limit=(r-1)/2;
    if (cap!=0) limit=std::min(limit,cap);
    Opt best=minimum(2,price,std::min(limit,capacity(2)));
    for (int b=3;b<=128;++b) {
        const Opt row=minimum(b,price,std::min(limit,capacity(b)));
        check(row.lower!=best.lower);
        if (row.lower<best.lower) best=row;
    }
    // Removing only the capacity constraint gives a nondecreasing lower envelope.
    const Q tail=minimum(129,price,limit).lower;
    check(tail>best.lower);
    const int b=best.b;
    const Z m=best.m, d=r-2*b+1;
    const Q loss=Q(m)/d;
    check(loss<1);
    const Q attempts=1/(1-loss);
    const Q setup=attempts*m, draws=attempts*best.draws;
    const Q upper=price*setup+draws;
    const Q lifts=attempts*b*p/((r-1)/2-b+1);
    const Q hits=gamma_retry*(b+1);
    check(upper>=best.lower && upper<tail);
    if (cap==0 && price==1) {
        check(b==47 && m==Z("6515057421"));
        check(down(best.lower)==Z("15009262255") && upper-best.lower<43);
        check(up(lifts)<=95);
        check(6*m<two(36));
    }
    std::cout<<price<<','<<cap<<','<<b<<','<<capacity(b)<<','<<m<<','
        <<down(best.lower)<<','<<up(upper)<<','<<up(1000*(upper-best.lower))<<','
        <<down(tail)<<','<<up(1000000000*loss)<<','<<up(lifts)<<','
        <<up(setup)<<','<<up(draws)<<','<<up(draws-hits)<<','
        <<up(draws*(r-1)/r)<<','<<up(6*setup)<<','<<16*m<<'\n';
}
int main() {
    std::cout<<"proposal_price,cap_zero_unlimited,b,capacity,proposals,lower_floor,upper_ceil,"
             <<"gap_thousandths_up,tail_lower_floor,loss_fraction_billionths_up,"
             <<"base_draws_up,setup_up,draws_up,misses_up,affine_lookups_up,"
             <<"setup_adds_up,bytes_at_16\n";
    scenario(1,0);
    for (int i : {20,22,24,26,28,30,32,33}) scenario(1,two(i));
    for (int i : {1,3,5}) {
        scenario(1/Q(two(i)),0);
        scenario(Q(two(i)),0);
    }
    Z hyperplanes=0;
    for (int j=2;j<=14;j+=2) hyperplanes+=norm(47,j);
    const Z d=r-93;
    check(hyperplanes<d);
    std::cerr<<"even_norm_classes="<<hyperplanes<<" denominator="<<d
             <<" failure_millionths_up="<<up(1000000*Q(hyperplanes)/d)<<'\n';
}
