// Static arithmetic on bit widths, exponents and exact moment bounds only.
#include <gmpxx.h>
#include <algorithm>
#include <bit>
#include <iostream>
#include <stdexcept>
#include <string>
using Q = mpq_class;
using Z = mpz_class;
void check(bool v) {
    if (!v) throw std::logic_error("schedule invariant");
}
Z two(int n) { return Z(1)<<n; }
Z ceiling_log(Z x) {
    check(x>1);
    --x;
    return mpz_sizeinbase(x.get_mpz_t(),2);
}
Z down(Q x) {
    Z z;
    mpz_fdiv_q(z.get_mpz_t(),x.get_num_mpz_t(),x.get_den_mpz_t());
    return z;
}
Z up(Q x) { return -down(-x); }
Q powq(Q v,int n) {
    Q z=1;
    for(int i=0;i<n;++i) z*=v;
    return z;
}
void finite() {
    const Z p=two(61)-1, r("2305843010027268529");
    const int m=7,h=421;
    check(powq(h-1,m)<p && powq(h,m)>=p);
    const Q beta=Q(r-1)/p, theta=beta/2, mu=h*theta, var=mu*(1-theta);
    const Q rho=-1/Q(r-1);
    const Q b0=up(Q(h)*(2*m-1)/(4*m));
    const Q d=mu-b0+1, pass=d*d/(d*d+var);
    const Q dup=Q(m*h)*(m*h-1)/(2*p), a=powq(pass,m)-dup;
    check(b0==196 && d>0 && a>0 && a<1);
    const Q ev=Q(r-1)*powq(h*Q(r-2)/p+Q(h)*(h-1)/(p*p),m);
    check(ev==(r-1)*powq(h*beta*(1+rho)+h*(h-1)*beta*beta*rho*rho,m));
    const Q n0=1+m*b0, l0=powq(2*b0,2)*powq(2*b0-2,m-2);
    const Q w0=powq(2*b0,m), ratio=powq(b0/(b0-1),2*(m-2));
    check(ratio==powq(w0/l0,2));
    const Q rows=(1+m*(mu+var/d))*(a+dup)/a;
    const Q misses=(ratio-1)*rows+n0*ev/(l0*l0*a);
    const Q gamma=Q(r)/(r-1);
    const int bits=m*(std::bit_width(unsigned(h-1))+1);
    const Q calls=gamma*((1+bits)*rows+misses);
    const Q nw=powq(h*beta,m)*(1+m*(mu+1-theta));
    // Affine draws cost W trials in the specified finite branch.
    const Q visits=gamma*(r-1)/r*(ratio*nw+n0*w0*ev/(l0*l0))/a;
    check(n0*(r-1)<visits && visits<=gamma*powq(2*h,m)*(rows+misses));
    check(up(calls)==157255 && up(gamma*rows)==1523 && up(gamma*(rows+misses))==50713);
    auto item=[](const char* name,Z value) { std::cout<<name<<",7,"<<value<<'\n'; };
    item("h",h);
    item("minimum_lifts_per_slot",down(b0));
    item("acceptance_millionths_down",down(1000000*a));
    item("setup_trials_up",up(1/a));
    item("setup_tests_up",up(m*h/a));
    item("identities",7*m-4);
    item("rows_up",up(gamma*rows));
    item("misses_up",up(gamma*misses));
    item("draws_up",up(gamma*(rows+misses)));
    item("child_calls_up",up(gamma*bits*rows));
    item("all_calls_up",up(calls));
    item("retained_visits_lower",down(n0*(r-1)));
    item("retained_visits_upper",up(visits));
}
void schedule() {
    Z ell=1;
    Q growth=1, slack=1;
    int first_eight=-1;
    check(2*7*2048*16<=524288);
    for(int j=0;j<=512;++j) {
        if(j>0) {
            const Z log_s=10+ceiling_log(1+ell)+4*ceiling_log(j+1);
            const Z s=two(log_s.get_si());
            const Z required=1024*(1+ell)*(j+1)*(j+1)*(j+1)*(j+1);
            check(required<=s && s<32*required);
            check(s-1>=2*(j+1)*(j+1));
            check(log_s<=17+5*j);
            ell=2*(ell+log_s);
            growth*=Q(12,11);
            slack*=1+1/Q((j+1)*(j+1));
        }
        check(two(j)<=ell && ell<55*two(j));
        check(slack<=3);
        Z arity=sqrt(down(growth));
        check(arity*arity<=growth && growth<(arity+1)*(arity+1));
        if(arity>=8 && first_eight<0) first_eight=j;
        if(arity<7) arity=7;
        if(j==0 || j==1 || j==2 || j==8 || j==16 || j==32 || j==48 ||
           j==64 || j==128 || j==256 || j==512) {
            std::cout<<"log2_K,"<<j<<','<<ell<<"\nlog2_minimum_n,"<<j<<','<<64*ell
                     <<"\narity,"<<j<<','<<arity<<'\n';
        }
    }
    check(first_eight==48);
}
int main() {
    std::cout<<"metric,index,value\n";
    finite();
    schedule();
}
