// Binomial enclosure and small control from #8370 tails.cpp. Pure resource arithmetic.
#include <algorithm>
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
Z floorq(Q v) {
    Z z;
    mpz_fdiv_q(z.get_mpz_t(),v.get_num_mpz_t(),v.get_den_mpz_t());
    return z;
}
Z ceilq(Q v) { return -floorq(-v); }
Z pow2(int bits) { return Z(1)<<bits; }
Z paged(Z bits) { return 4096*divup(bits,32768); }
void space() {
    const Z run=pow2(28), groups=divup(m,run);
    check(groups==25);
    const Z slack=pow2(26); // page index arrays, heap, I/O state and small buffers
    const Z pool=paged(13*m)+4096*(2*groups+2);
    const Z oldhigh=paged(m+groups*run)+4096*groups;
    const Z newhigh=paged(m+pow2(32));
    const Z directory=paged(64*divup(m+pow2(32),512));
    const Z build=pool+oldhigh+8*run+slack;
    const Z merge=pool+oldhigh+newhigh+slack;
    const Z query=paged(9*m)+newhigh+directory+slack;
    // Up to 32 MiB for the indices of every page below 16 GiB.
    check(8*pow2(22)<=slack/2 && build<pow2(34) && merge<pow2(34));
    std::cout<<"cap,raw_scratch,low_pool,run_high,merged_high,directory,other,build,merge,online,peak\n";
    for (int bit : {26,27}) {
        const Z k=pow2(bit), online=query+32*k;
        check(online<pow2(34));
        std::cout<<k<<','<<8*run<<','<<pool<<','<<oldhigh<<','<<newhigh<<','<<directory
                 <<','<<slack<<','<<build<<','<<merge<<','<<online<<','
                 <<std::max({build,merge,online})<<'\n';
    }
}
using Row=std::array<Z,17>;
Row evaluate(unsigned long d,int bits,int prec) {
    Z k=pow2(bits), scale=pow2(prec), mil=1000000, unit=mil*mil;
    const Q p=Q(2*m)/r, loss=Q(m)/den, g=Q(r)/(r-1);
    const Q mean=d*p*pow2(20);
    check(mean*20<19*(k-1023));
    // Falling factorial moment of order 1024, rounded up.
    Q z=Q(19)/20;
    for(int i=0;i<10;++i) z*=z;
    check(z*pow2(75)<1);
    const auto v1=misses(d,2*m,r,48,scale),v2=misses(2*d,2*m,r,48,scale);
    const Q qlo=Q(v1.lo)/scale, q1=Q(v1.hi)/scale, q2=Q(v2.hi)/scale;
    check(q1<1 && qlo>0 && q2<=q1*q1+1/Q(scale));
    const Q extra=48*loss/(1-loss);
    const Q batches=(1+q1+q2/(1-q1)+extra*(1+1/(p*d)))/(1-z);
    const Q charged=batches*g;
    const Q first=1-loss-1/Q(r)-q1-extra-z;
    const Q second=1-loss-1/Q(r)-q2-extra-2*z;
    const Q below_second=1-qlo+2*z;
    const Q lower=m+(m+d)*(1+qlo)-2*d*z;
    const Q setup=m/(1-loss), upper=setup+(m+d)*charged;
    check(lower<=upper && upper-lower<2500 && second>Q(999999)/1000000);
    const Z w1=2*m+d, w2=3*m+2*d;
    auto quantile=[&](int num) -> Z {
        Q target=Q(num)/100;
        if (z<target && first>=target) return w1;
        check(below_second<target && second>=target);
        return w2;
    };
    check(quantile(95)==(d==10700000000UL?w1:w2) && quantile(99)==w2);
    return {Z(d),k,floorq(qlo*unit),ceilq(q1*unit),ceilq(q2*unit),
            floorq(first*unit),ceilq(below_second*unit),floorq(second*unit),
            ceilq(charged*unit),ceilq(setup),ceilq(d*charged),ceilq(m*charged),
            ceilq(mean*charged),floorq(lower),ceilq(upper),quantile(95),quantile(99)};
}
int main(int argc,char**) {
    check(sizeof(unsigned long)>=8);
    if(argc>1) {space();return 0;}
    small();
    std::cout<<"deadline,cap,q1_trillionths_down,q1_trillionths_up,q2_trillionths_up,"
                "cdf1_trillionths_down,below2_trillionths_up,cdf2_trillionths_down,"
                "batches_trillionths_up,build_up,draws_up,replay_up,positives_up,"
                "items_down,items_up,q95,q99\n";
    for(unsigned long d : {10500000000UL,10700000000UL}) {
        for(int bit : {26,27}) {
            const auto row=evaluate(d,bit,256);
            check(row==evaluate(d,bit,512));
            for(size_t i=0;i<row.size();++i)
                std::cout<<(i?",":"")<<row[i];
            std::cout<<'\n';
        }
    }
}
