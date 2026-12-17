// Exact consequences of a lower support limit. No points or row witnesses.
// Binomial cutoff, online rank tails and bounds for retrospective choices.
#include <gmpxx.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using Z=mpz_class;
using U=unsigned long;
static_assert(sizeof(U)==8);
constexpr U b=486, rows=487, D=2305843010027268528UL, V=162661510119210228UL;
void check(bool ok) { if(!ok) throw std::logic_error("shape control"); }
Z choose(U n,U k){
    Z z;
    mpz_bin_uiui(z.get_mpz_t(),n,k);
    return z;
}
Z power(const Z& x,U k){
    Z z;
    mpz_pow_ui(z.get_mpz_t(),x.get_mpz_t(),k);
    return z;
}
// Count signed vectors of odd norm through 7, excluding the pure sevens.
Z vectors(U axes) {
    Z z=0;
    for(U k:{1,3,5,7}) for(U i=1;i<=k;++i)
        z+=(1UL<<i)*choose(axes,i)*choose(k-1,i-1);
    return z-2*axes;
}
// Twice V(d) in #8374. Projection need not preserve parity.
Z capacity(U d) {
    Z z=0;
    for(U i=1;i<=7;++i) z+=(1UL<<i)*choose(d,i)*choose(7,i);
    return z-2*d;
}
struct Rank {
    std::vector<Z> tails;
    Z scale;
    Rank(U n,U axes,const Z& h) : tails(axes+1),scale(1) {
        check(h>0);
        tails[0]=1;
        std::vector<Z> no(axes+1);
        for(U k=1;k<=axes;++k) no[k]=std::min(h,capacity(k-1));
        for(U t=1;t<=n;++t){
            for(U k=std::min(t,axes);k>0;--k)
                tails[k]=no[k]*tails[k]+(h-no[k])*tails[k-1];
            scale*=h;
            tails[0]=scale;
        }
        check(std::is_sorted(tails.rbegin(),tails.rend()));
    }
    U guaranteed(U denominator) const {
        U k=0;
        while(k+1<tails.size() && (scale-tails[k+1])*denominator<=scale) ++k;
        return k;
    }
    Z mean_floor_e6() const {
        Z sum=0;
        for(U k=1;k<tails.size();++k) sum+=tails[k];
        return 1000000*sum/scale;
    }
};
bool retrospective(U n,U d,U axes,const Z& h,U denominator){
    // Choose d spanning row positions, allowing redundant positions.
    return denominator*choose(n,d)*power(vectors(axes),d)*power(capacity(d),n-d)<=power(h,n);
}
bool missing(U n,U count,U axes,const Z& h,U denominator){
    return denominator*choose(axes,count)*power(vectors(axes-count),n)<=power(h,n);
}
bool qualifies(U m,U hits,U h,U domain,U den) {
    if(m<hits) return false;
    check(h>0 && h<domain && hits>0);
    Z a=h, c=domain-h, term=power(c,m), partial=term;
    for(U i=1;i<hits;++i){
        term*=a*(m-i+1);
        Z divisor=c*i;
        check(mpz_divisible_p(term.get_mpz_t(),divisor.get_mpz_t()));
        mpz_divexact(term.get_mpz_t(),term.get_mpz_t(),divisor.get_mpz_t());
        partial+=term;
    }
    return partial*den<=power(Z(domain),m);
}
U deadline(U h,U hi) {
    // No enormous integer allocation on synthetic low-support tables.
    if(hi>100000) return 0;
    U lo=rows-1;
    check(qualifies(hi,rows,h,D,20));
    while(hi-lo>1){
        U mid=lo+(hi-lo)/2;
        if(qualifies(mid,rows,h,D,20)) hi=mid;
        else lo=mid;
    }
    check(!qualifies(hi-1,rows,h,D,20) && qualifies(hi,rows,h,D,20));
    return hi;
}
void controls(){
    check(vectors(b)==V);
    check(capacity(0)==0 && capacity(1)==12 && vectors(1)==6);
    // Inspect all two-coordinate integer points directly, including projected even norms.
    U projected=0,odd=0;
    for(int a=-7;a<=7;++a) for(int c=-7;c<=7;++c){
        int norm=std::abs(a)+std::abs(c);
        if(norm==0||norm>7||std::abs(a)==7||std::abs(c)==7) continue;
        ++projected;
        odd+=norm%2;
    }
    check(projected==capacity(2) && odd==vectors(2));
    // Exact distribution of the lower chain on 3 axes with 18 draws per step.
    // Enumerate all 18^4 choices, stepping on votes outside the blocked prefix.
    Rank r(4,3,18);
    std::vector<Z> actual(4);
    for(U j=0;j<18*18*18*18;++j){
        U k=0,x=j;
        for(int q=0;q<4;++q,x/=18) if(x%18>=capacity(k)) ++k;
        for(U t=0;t<=k;++t) ++actual[t];
    }
    check(actual==r.tails);
    for(U m=1;m<=9;++m) for(U k=1;k<=m+1;++k) for(U den:{2,5,20}){
        U failures=0;
        for(U v=0;v<(1UL<<m);++v) failures+=U(__builtin_popcountl(v))<k;
        check((den*failures<=(1UL<<m))==qualifies(m,k,1,2,den));
    }
}
int main(){
    controls();
    std::ifstream in("ledger.csv");
    std::map<std::string,std::string> items;
    for(std::string line;std::getline(in,line);){
        auto cut=line.find(',');
        check(cut!=std::string::npos && items.emplace(line.substr(0,cut),line.substr(cut+1)).second);
    }
    check(in.eof() && std::stoul(items.at("vectors"))==V && std::stoul(items.at("domain"))==D);
    std::cout<<"interval,support,draws_95,mean_rank_lower_e6,online_rank_99,retrospective_rank_99,axes_99\n";
    for(std::string tag:{"central","strong"}){
        U h=std::stoul(items.at(tag+"_support_lower"));
        U hi=std::stoul(items.at(tag+"_tail_95_draw_limit"));
        check(h>0&&h<=V);
        Rank bounds(rows,b,h);
        U post=0,axes=0;
        for(U d=0;d<b;++d) if(retrospective(rows,d,b,h,100)) post=d+1;
        for(U k=1;k<=b;++k) if(missing(rows,k,b,h,100)){axes=b-k+1;break;}
        std::cout<<tag<<','<<h<<','<<deadline(h,hi)<<','<<bounds.mean_floor_e6()<<','
                 <<bounds.guaranteed(100)<<','<<post<<','<<axes<<'\n';
    }
    std::cout.flush();
    check(std::cout.good());
}
