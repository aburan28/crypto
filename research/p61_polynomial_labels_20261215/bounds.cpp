// Static rational bounds only. No sampled curve or target computations.
#include <gmpxx.h>
#include <array>
#include <bit>
#include <iostream>
#include <stdexcept>

using Q = mpq_class;
using Z = mpz_class;
const Z p("2305843009213693951"), r("2305843010027268529");
constexpr int m = 7;
void check(bool ok) {
    if (!ok) throw std::logic_error("bound mismatch");
}
Z choose(int n, int k) {
    check(n >= 0 && k >= 0);
    Z c;
    mpz_bin_uiui(c.get_mpz_t(), n, k);
    return c;
}
Q power(Q x, int k) {
    Q a = 1;
    while (k-- > 0) a *= x;
    return a;
}
Z up(Q x) {
    Z n;
    mpz_cdiv_q(n.get_mpz_t(), x.get_num_mpz_t(), x.get_den_mpz_t());
    return n;
}
const Q theta = Q(r-1)/(2*p);
const Q beta = theta*2;
const Q rho = Q(-1)/(r-1);

// E V where V = r times the centered sum of squared multiplicities.
// Also recompute via sign disagreements and a zero-walk recurrence.
Q centered(int h) {
    std::array<Q, 2*m+1> q;
    q[0]=1;
    for (int k=1; k<=2*m; ++k) q[k]=(1-q[k-1])/(r-1);
    Q total=0, independent=0, mass=0;
    Z integer=0, base=1;
    for (int j=0; j<=m; ++j) {
        const int a=m-j;
        integer += choose(m,j)*choose(h-m,a)*base;
        base *= p*(r-2);
        const Q pairs=choose(h,m)*choose(m,j)*choose(h-m,a)*power(beta,2*m-j);
        total += pairs*(r-1)*power(rho,2*a)*power(1+rho,j);
        for (int d=0; d<=j; ++d) {
            const Q count=pairs*choose(j,d);
            independent += count*q[2*a+d];
            mass += count;
        }
    }
    check(total == r*independent-mass && total>0);
    check(total*power(Q(p),2*m)==(r-1)*choose(h,m)*integer);
    return total;
}
Q lower(Q x) {
    if (x<=Q(13,2)) return 0;
    Q v=Q(128)*(x-Q(13,2))/5040;
    for (int i=0; i<6; ++i) v *= x-i;
    return v;
}
Q weight(Q x) { return power(lower(x),2)/(x+1); }
Q clip(Q x) { return x<0 ? Q(0) : (x>2 ? Q(2) : x); }

struct Result {
    int h, bits;
    Q accept, tests, rows, misses, draws, prefix, total;
};

Result bound(int h, bool enumerate) {
    const int bits=m*(std::bit_width(unsigned(h-1))+1);
    const Q mu=h*theta, var=mu*(1-theta);
    const Q delta=Q(choose(h,2))/p;
    Q slope=2/(mu-Q(13,2))-1/(mu+1);
    for (int i=0; i<6; ++i) slope+=2/(mu-i);
    const Q w=weight(mu);
    const Q accept=1-slope*slope*var/4-2*delta;
    check(w>0 && accept>0 && accept<=1 && slope>0);
    if (enumerate) {
        for (int b=0; b<=h; ++b) {
            const Q t=slope*(b-mu), c=clip(1+t);
            check(c*w<=weight(b) && c>=1+t-t*t/4);
            check((b-mu)*(c-1)<=slope*power(b-mu,2));
            if (c>0) {
                check(b>=m && lower(b)==128*choose(b,m)-Q(64)*choose(b,m-1)/m);
                check(4*(b+1)+1<=r);
            }
        }
    }
    const Q n=mu+1+(slope*var+2*mu*delta)/accept;
    const Q v=centered(h);
    const Q retry=Q(r)/(r-1);
    const Q lost=n/(r-1)+v/(w*accept);
    const Q rows=retry*n, misses=retry*lost, draws=rows+misses;
    const Q prefix=bits*rows;
    return {h,bits,accept,2*h/accept,rows,misses,draws,prefix,draws+prefix};
}

void emit(const char* tag, const Result& b) {
    std::cout << tag << ',' << b.h << ',' << b.bits << ','
              << up(2000000/b.accept) << ',' << up(b.tests) << ','
              << up(b.rows) << ',' << up(b.misses) << ',' << up(b.draws) << ','
              << up(b.prefix) << ',' << up(b.total) << ','
              << b.draws << ',' << b.total << '\n';
}

int main() {
    std::cout << "case,h,prefix_bits,seeds_millionths_up,label_tests_up,rows_up,"
              << "misses_up,draws_up,prefix_up,counts_up,draws_exact,counts_exact\n";
    for (int h : {420,1024,1536,1792,2048,2100,2304,4096})
        emit("grid",bound(h,true));
    Result best=bound(420,false), few=best;
    for (int h=421; h<=4096; ++h) {
        auto x=bound(h,false);
        if (x.draws<best.draws) best=x;
        if (x.total<few.total) few=x;
    }
    emit("min_draw_bound",bound(best.h,true));
    emit("min_count_bound",bound(few.h,true));
}
