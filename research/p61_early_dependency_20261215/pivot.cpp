// Lower relaxation for irrevocable choices in a static catalog. No curve data
// beyond the public order. The branch search certifies a floor, not attainability.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <gmpxx.h>
using Z=mpz_class;
using Q=mpq_class;
using U=unsigned long;
static_assert(sizeof(U)>=8);
void check(bool test) {if(!test) throw std::logic_error("lower bound");}
Z choose(U n, U k) {
    Z x;
    mpz_bin_uiui(x.get_mpz_t(),n,k);
    return x;
}
Z V(U d) {
    Z count=0;
    for (U i=1;i<=7;++i)
        count+=(1UL<<(i-1))*choose(d,i)*choose(7,i);
    return count-d;
}
struct Tangent {
    Z total=1, slope=0, scale=1;
    // H(z) is the sum of products (1-z V(i)/u)_+ at z=1.
    // Slope is the NEGATIVE of its right derivative, scaled by scale.
    explicit Tangent(U u) {
        Z term=1, change=0;
        for(U d=0;;++d) {
            Z v=V(d);
            if(v>=u) break;
            change=change*(u-v)+term*v;
            term*=u-v;
            total=total*u+term;
            slope=slope*u+change;
            scale*=u;
        }
    }
};
Z floorq(const Q &x) {
    Z z;
    mpz_fdiv_q(z.get_mpz_t(),x.get_num_mpz_t(),x.get_den_mpz_t());
    return z;
}
Q direct(U s) {
    Q h=1, term=1;
    for(U d=0;V(d)<s;++d){
        term*=1-Q(V(d))/s;
        h+=term;
    }
    return h;
}
struct Search {
    U w;
    Q rate;
    Z best;
    U witness=1, nodes=0;
    Search(U weight,Q charge,U end): w(weight),rate(charge),
        best(floorq(w*Q(end)+rate*direct(end)/end)) {
        witness=end;
    }
    Q lower(U s,U u,const Tangent& h) const {
        const Q z=Q(u)/s;
        return w*Q(u)*(2-z)+rate*(h.total+h.slope*(1-z))/h.scale/s;
    }
    Q value(U s) const {return w*Q(s)+rate*direct(s)/s;}
    void visit(U a,U b) {
        check(a>=1 && a<=b);
        ++nodes;
        const U u=a+(b-a)/2;
        const Tangent h(u);
        const Z price=floorq(lower(u,u,h));
        if(price<best) {best=price;witness=u;}
        if(a==b || (lower(a,u,h)>=best && lower(b,u,h)>=best)) return;
        if(a<u) visit(a,u-1);
        if(u<b) visit(u+1,b);
    }
};
void controls() {
    for(U s=1;s<=1000;++s) {
        const Tangent h(s);
        check(h.scale*direct(s)==h.total);
    }
    U comparisons=0;
    for(U n : {5,13,70,101,257,1024}) {
        for(U weight : {1,2,5}) {
            Search s(weight,Q(n*n)/7,n);
            Z best=floorq(s.value(1));
            for(U i=1;i<=n;++i) {
                const Z x=floorq(s.value(i));
                if(x<best) best=x;
            }
            s.visit(1,n);
            check(best==s.best);
            ++comparisons;
        }
    }
    check(comparisons==18);
    // Exhaust all interval lower bounds with endpoints through 96.
    Search test(1,Q(99999)/2,96);
    for(U lo=1;lo<=96;++lo) for(U hi=lo;hi<=96;++hi) {
        const U u=(lo+hi)/2;
        const Tangent h(u);
        const Q left=test.lower(lo,u,h), right=test.lower(hi,u,h);
        const Q bound=std::min(left,right);
        for(U i=lo;i<=hi;++i) check(test.value(i)>=bound);
    }
}
int main() {
    controls();
    const Z r("2305843010027268529");
    const U end=32'000'000'000UL;
    check(r>2*Z(end));
    std::cout<<"catalog_price,draw_price_numerator,draw_price_denominator,"
       "support_with_min_floor,hits_millionths_down,draws_down,lower_floor,nodes\n";
    for(U w:{1,2}) for(U x:{0,1,3,5,10,20}) {
        const Q price=1+Q(x)/20;
        Search f(w,r*price/2,end);
        f.visit(1,end);
        const U s=f.witness;
        check(f.best==floorq(f.value(s)));
        check(f.best<w*Z(end)); // For larger s the first term alone suffices.
        const Q hits=direct(s);
        std::cout<<w<<','<<price.get_num()<<','<<price.get_den()<<','<<s<<','
          <<floorq(hits*1000000)<<','<<floorq(hits*r/(2*s))<<','<<f.best<<','<<f.nodes<<'\n';
    }
}
