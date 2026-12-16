// Static rank bounds for one synthetic ensemble. All arithmetic exact.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
using Q = mpq_class;
using Z = mpz_class;
const Z p("2305843009213693951"), r("2305843010027268529");
constexpr int h=1456;
const Q theta=Q(r-1)/(2*p), beta=2*theta, mu=h*theta;

void check(bool v) {
    if (!v) throw std::logic_error("rank ledger mismatch");
}
Z fall(int n, int k) {
    Z a=1;
    for (int i=0;i<k;++i) a*=n-i;
    return a;
}
Z choose(int n, int k) {
    return fall(n,k)/fall(k,k);
}
Q power(Q a, int n) {
    Q z=1;
    for (int i=0;i<n;++i) z*=a;
    return z;
}
Z down(Q x) {
    Z n;
    mpz_fdiv_q(n.get_mpz_t(),x.get_num_mpz_t(),x.get_den_mpz_t());
    return n;
}
Z up(Q x) { return -down(-x); }
Z two(int n) { return Z(1)<<n; }
Q slope() {
    Q z=2/(mu-Q(13,2))-1/(mu+1);
    for(int j=0;j<6;++j) z+=2/(mu-j);
    return z;
}
const Q lambda=slope();
Q clip(int b) {
    const Q t=1+lambda*(b-mu);
    return t<0 ? Q(0) : (t>2 ? Q(2) : t);
}

// E[(k+Bin(h-k,theta))^d] via factorial moments.
Q moment(int k, int d) {
    std::array<Z,8> poly{1};
    for(int l=0;l<d;++l) {
        for(int i=l+1;i>=1;--i) poly[i]=(k+i)*poly[i]+poly[i-1];
        poly[0]*=k;
    }
    Q m=0;
    for(int i=0;i<=d;++i) m+=poly[i]*fall(h-k,i)*power(theta,i);
    return m;
}
Q clip_error(int k) {
    Q sixth=0;
    for(int i=0;i<=6;++i) sixth+=choose(6,i)*power(-mu,6-i)*moment(k,i);
    check(sixth>0 && sixth<800000000);
    return Q(3125,46656)*power(lambda,6)*sixth;
}
const Q delta=Q(choose(h,2))/p;
const Q low=1-clip_error(0)-2*delta, high=1+clip_error(0);
const Q raw7=choose(h,7)*power(beta,7);
const Q middle=1+7*lambda*(1-theta);
const Q wmin=raw7*(middle-clip_error(7)-256*delta/power(beta,7))/high;
const Q wmax=raw7*(middle+clip_error(7))/low;
Q collisions(int j) {
    // Exact expectation over unordered distinct pairs of signed j-sets.
    Q total=0;
    const Q rho=Q(-1)/(r-1);
    for(int k=0;k<=j;++k) {
        const Q base=choose(h,j)*choose(j,k)*choose(h-j,j-k)*power(beta,2*j-k);
        for(int d=0;d<=k;++d) {
            const int n=2*(j-k)+d;
            if (!n) continue;
            const Q same=(1+(r-1)*power(rho,n))/r;
            total+=base*choose(k,d)*same/2;
        }
    }
    return 2*total/low;
}
Z signed_sets(int b,int j) { return two(j)*choose(b,j); }

// Mean raw nonpermutation pairs per possible target code on the varying side.
Q projection(int j) {
    Q extensions=-fall(j,j);
    for(int k=0;k<=j;++k)
        extensions+=choose(j,k)*fall(j,k)*two(k)*fall(h-7,j-k)*power(beta,j-k);
    return fall(h,7)*power(beta,7)*extensions/(r-1);
}
struct Envelope {
    Q a, b;
    explicit Envelope(int j) {
        Q ratio=0, t=0;
        for (int n=673;n<=h;++n) {
            const Q edges=Q(128)*fall(n,7)*(n-7)/(n-2);
            const Z cap=two(7-j)*fall(n,7-j);
            const Q z=edges/cap, v=clip(n)/edges;
            if (!ratio || z<ratio) ratio=z;
            if (v>t) t=v;
        }
        a=ratio;
        b=projection(j)*t/low;
        check(a>0 && b>0);
    }
    Q bound(int j,int bits,int inverse_risk) const {
        return a/(fall(j,j)+inverse_risk*two(bits)*b);
    }
};
Q extra_words() {
    // Partitions of seven positions by their unsigned labels.
    std::array<Z,8> stir{1};
    for (int d=1; d<=7; ++d) {
        for (int j=d; j>0; --j) stir[j]=j*stir[j]+stir[j-1];
        stir[0]=0;
    }
    Q total=0, raw=0;
    for (int j=1; j<=7; ++j) {
        const Q mass=128*stir[j]*fall(h,j)*power(theta,j);
        raw+=mass;
        if (j==7) check(mass==5040*raw7);
        else total+=mass*(1+j*lambda*(1-theta)+clip_error(j))/low;
    }
    check(raw==128*moment(0,7));
    return total/(r-1);
}
Q extra_sets() {
    std::array<Z,8> count{};
    Q total=0;
    for (int j=1; j<=7; ++j) {
        for (int i=0;i<=j;++i)
            count[j]+=((j-i)%2 ? -1 : 1)*choose(j,i)*choose(2*i+6,7);
        check(count[j]>0);
        if (j<7)
            total+=count[j]*choose(h,j)*power(theta,j)
                *(1+j*lambda*(1-theta)+clip_error(j))/low;
    }
    check(count[7]==128);
    for (int n=7;n<=h;++n) {
        Z sum=0;
        for(int j=1;j<=7;++j) sum+=count[j]*choose(n,j);
        check(sum==choose(2*n+6,7));
    }
    return 210*total/(r-1);
}
int main() {
    check(clip(672)==0 && clip(673)>0 && low>Q(99,100) && high>1);
    const Q c3=collisions(3), c4=collisions(4), bad=2*798*raw7/((r-1)*low);
    const Q dup=c3*signed_sets(h,4)+c4*signed_sets(h,3);
    const Q fixed_lo=(35*(wmin-bad)-dup)/(r-1);
    const Q fixed_hi=(35*wmax+5040*bad)/(r-1);
    const Q plain=fixed_hi+extra_words(), repeats=fixed_hi+extra_sets();
    check(repeats<plain && repeats<56);
    check(repeats<228);
    const Q whole=signed_sets(671,4)-1000*c4-1;
    check(c3>0 && c4>0 && fixed_lo<fixed_hi && fixed_lo>Q(87,2) && fixed_hi<44);
    check(whole>Z("133900000000"));
    std::cout<<"metric,index,lower_floor,upper_ceiling,scale\n";
    std::cout<<"normalizer,0,"<<down(1000000*low)<<','<<up(1000000*high)<<",1000000\n";
    std::cout<<"expected_collisions,3,0,"<<up(c3*1000)<<",1000\n"
             <<"expected_collisions,4,0,"<<up(c4*1000)<<",1000\n"
             <<"whole_999permille,0,"<<down(whole)<<",,1\n"
             <<"fixed_mean,0,"<<down(1000000*fixed_lo)<<','<<up(1000000*fixed_hi)<<",1000000\n"
             <<"fixed_repeat_by_word,0,0,"<<up(1000000*plain)<<",1000000\n"
             <<"fixed_repeat_mean,0,"<<down(1000000*fixed_lo)<<','<<up(1000000*repeats)<<",1000000\n";
    const Envelope left(3),right(4);
    for(int risk : {10,100,1000}) {
        Q smallest=0;
        int at=-1;
        for(int i=0;i<=62;++i) {
            const Q l=left.bound(3,i,risk), u=right.bound(4,62-i,risk);
            const Q better=l>u ? l : u;
            if (!smallest || better<smallest) { smallest=better; at=i; }
            if (risk==100)
                std::cout<<"split_99pct,"<<i<<','<<down(better)<<",,1\n";
        }
        std::cout<<"worst_risk_1_in_"<<risk<<','<<at<<','<<down(smallest)<<",,1\n";
    }
}
