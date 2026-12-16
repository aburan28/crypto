// Outward-rounded binomial CDFs. Only the item count model is evaluated.
#include <gmpxx.h>
#include <array>
#include <stdexcept>
#include <iostream>
using Z = mpz_class;
using Q = mpq_class;
const Z r("2305843010027268529"), m("6515057421"), den=r-93;
void check(bool v) { if (!v) throw std::logic_error("CDF invariant"); }
Z divup(Z n, Z d) { return (n+d-1)/d; }
struct Interval { Z lo,hi; };
Interval multiply(Interval a,Interval b,const Z &scale) {
    return {(a.lo*b.lo)/scale,divup(a.hi*b.hi,scale)};
}
// Enclose P(Bin(d,x/y) < k) in units of 1/scale.
Interval misses(unsigned long d,const Z &x,const Z &y,unsigned k,const Z &scale) {
    check(x>0 && x<y && k>=1);
    if (d<k) return {scale,scale};
    const Z q=y-x;
    Interval base{scale*q/y,divup(scale*q,y)}, term{scale,scale};
    for(unsigned long j=d;j;j>>=1) {
        if (j&1) term=multiply(term,base,scale);
        base=multiply(base,base,scale);
    }
    Interval sum=term;
    for(unsigned i=1;i<k;++i) {
        const Z a=(d-i+1)*x,b=i*q;
        term={term.lo*a/b,divup(term.hi*a,b)};
        sum.lo+=term.lo;
        sum.hi+=term.hi;
    }
    check(sum.lo<=sum.hi && sum.lo<=scale);
    return sum;
}
void small() {
    const Z scale=Z(1)<<256;
    for (unsigned long d=0;d<=64;++d) {
        for (int x : {1,3,6}) {
            Z total, denom;
            mpz_ui_pow_ui(denom.get_mpz_t(),7,d);
            for(unsigned k=1;k<=8;++k) {
                if (k<=d+1) {
                    Z a,b,c;
                    mpz_bin_uiui(a.get_mpz_t(),d,k-1);
                    mpz_ui_pow_ui(b.get_mpz_t(),x,k-1);
                    mpz_ui_pow_ui(c.get_mpz_t(),7-x,d-k+1);
                    total+=a*b*c;
                }
                const Interval v=misses(d,x,7,k,scale);
                check(v.lo*denom<=total*scale && total*scale<=v.hi*denom);
            }
        }
    }
}
bool reaches(unsigned long d, int percentile, int method, const Z &scale) {
    const Interval v=misses(d,2*m,r,48,scale);
    const Q error=Q(m)/den+1/Q(r)+2*Q(d)*m*m/(r*den);
    Q multiplier=1-1/Q(r);
    for(int i=1;i<=49;++i) multiplier*=1-Q(m)/den;
    const Q target=Q(percentile)/100;
    const Q threshold=method==2 ? Q(1-target/multiplier)
        : Q(1-target-(method==1 ? error : Q(0)));
    if (v.hi<=threshold*scale) return true;
    check(v.lo>threshold*scale);
    return false;
}
unsigned long bound(int p,int method,unsigned prec) {
    const Z scale=Z(1)<<prec;
    unsigned long lo=0,hi=1UL<<34;
    check(!reaches(lo,p,method,scale) && reaches(hi,p,method,scale));
    while (hi-lo>1) {
        const auto mid=lo+(hi-lo)/2;
        if(reaches(mid,p,method,scale)) hi=mid;
        else lo=mid;
    }
    check(reaches(hi,p,method,scale) && !reaches(hi-1,p,method,scale));
    return hi;
}
int main() {
    small();
    std::cout<<"percentile,ideal_draws,total_lower,total_upper,width,union_upper\n";
    for(int p : {50,95,99}) {
        const auto a=bound(p,0,256),b=bound(p,2,256),c=bound(p,1,256);
        check(a==bound(p,0,512) && b==bound(p,2,512) && c==bound(p,1,512));
        check(a<=b && b<=c);
        std::cout<<p<<','<<a<<','<<m+a<<','<<m+b<<','<<b-a<<','<<m+c<<'\n';
    }
}
