// Exact integer and rational checks. Never constructs a full network or tuple list.
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
using Z = mpz_class;
using Q = mpq_class;
void check(bool ok) {
    if (!ok) throw std::logic_error("budget invariant");
}
Z two(unsigned i) { return Z(1) << i; }
Z power(Z x, unsigned e) {
    Z y;
    mpz_pow_ui(y.get_mpz_t(), x.get_mpz_t(), e);
    return y;
}
Z choose(int n, int k) {
    Z z;
    mpz_bin_uiui(z.get_mpz_t(), n, k);
    return z;
}
Z down(Q x) {
    Z n;
    mpz_fdiv_q(n.get_mpz_t(), x.get_num_mpz_t(), x.get_den_mpz_t());
    return n;
}
void output(const char* key, Z v) { std::cout << key << ',' << v << '\n'; }
int main() {
    std::cout << "metric,integer\n";
    // Cn bounds incident bits, K0 power of two, g=1024 K^6.
    const Z C=two(24), K0=two(33);
    check(C>=2*129*2048*16);
    check(64*7*C<=K0);
    check(Q(484,1024)+Q(2,1024*8)<1);
    check(Q(11,12)*Q(23,22)==Q(23,24));
    check(Q(13,6)*Q(23,22)<3);
    check(3*C*7<K0);
    output("incident_coefficient",C);
    output("bottom_clique",K0);
    unsigned d=0;
    Z scale=28*C, denominator=1, logK=33;
    while (scale>denominator) {
        logK=12*logK+20;
        scale*=23;
        denominator*=24;
        ++d;
    }
    check(power(23,d-1)*28*C>power(24,d-1));
    check(power(23,d)*28*C<=power(24,d));
    check(11*logK==(11*33+20)*power(12,d)-20);
    output("grid_levels",d);
    output("floor_log2_log2_top_clique",mpz_sizeinbase(logK.get_mpz_t(),2)-1);
    check(61*C<two(208)); // g(K_d) >= g(K0) = 2^208
    output("first_capacity_n61",61*C);
    // Axis load, mean of the two orientations and worst line width, in
    // units of lambda=3. Check the inequalities and the finite-size slack.
    for (long g=2;g<=4096;++g) {
        long a=g*g*(g-1), rect=power(Z(g)*(g-1)/2,2).get_si();
        check(4*(6*a+22*rect)<=22*g*g*g*g);
        check(6*g*(g-1)+7*g*(g-1)*(g-1)<=7*g*g*g);
    }
    output("grid_sizes_tested",4095);
    // Reproduce the #8366 ceilings directly from its signed-subset moment.
    const Z r("2305843010027268529");
    const int h=1003, rows=510, draws=6886, calls=46105, bits=77;
    const Z words=power(2*h,7);
    const Q affine=Q((r-1)*rows)/choose(2*(rows-1)+6,7);
    Q previous=0, difference=0;
    for(int b=7;b<=h;++b) {
        const Q f=Q((r-1)*(b+1))/choose(2*b+6,7);
        Q alternative=2520*Q(r-1);
        for(int j=0;j<=6;++j) if(j!=2) alternative/=2*b+j;
        check(f==alternative);
        if(b>7) {
            check(f<previous);
            if(b>8) check(f-previous>difference);
            difference=f-previous;
        }
        previous=f;
    }
    check(affine>1 && affine<draws);
    output("words_per_scan",words);
    output("mean_affine_lower_floor",down(affine));
    output("mean_affine_upper",draws);
    output("retained_mean_lower_floor",down(words*affine));
    output("retained_mean_upper",draws*words);
    // Repeating a full-domain scan for each bit, including nonmatching prefixes.
    const Z p=two(61)-1;
    const Q mu=Q((r-1)*h)/(2*p);
    Q slope=2/(mu-Q(13,2))-1/(mu+1);
    for (int i=0;i<6;++i) slope+=2/(mu-i);
    check(power(420,7)<=p && p<power(421,7));
    const Q theta=Q(r-1)/(2*p);
    const Q variance=mu*(1-theta), delta=Q(choose(h,2))/p;
    const Q normal=1-slope*slope*variance/4-2*delta;
    check(normal>0 && normal<=1 && r>=4*(h+1)+1);
    Q support=Q(128,5040)*(mu-Q(13,2));
    Z sum=0;
    for (int j=0;j<=7;++j) {
        if (j<6) support*=mu-j;
        sum+=choose(7,j)*choose(h-7,7-j)*power(p*(r-2),j);
    }
    const Q centered=Q((r-1)*choose(h,7)*sum)/power(p,14);
    const Q n=mu+1+(slope*variance+2*mu*delta)/normal;
    const Q misses=n/(r-1)+centered*(mu+1)/(support*support*normal);
    const Q retry=Q(r)/(r-1);
    check(-down(-retry*n)==rows);
    check(-down(-retry*(n+misses))==draws);
    check(-down(-retry*((1+bits)*n+misses))==calls);
    const Z first=down(mu-1/slope)+1;
    check(first>=7 && 1+slope*(first-mu)>0 && 1+slope*(first-1-mu)<=0);
    output("minimum_accepted_rows",first+1);
    check(affine+bits*(first+1)<calls);
    Q joint=calls;
    int minimizer=-1;
    for (int b=first.get_si();b<=h;++b) {
        const Q lower=Q((r-1)*(b+1))/choose(2*b+6,7)+bits*(b+1);
        if (lower<joint) {joint=lower; minimizer=b;}
    }
    check(minimizer==491 && joint>affine+bits*(first+1));
    output("joint_minimizing_b",minimizer);
    output("prefix_mean_lower_floor",down(words*joint));
    output("prefix_mean_upper",calls*words);
}
