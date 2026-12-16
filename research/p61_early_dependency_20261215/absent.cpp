// Entirely absent coordinates force early dependence. Check an exact
// inclusion-exclusion count against a separate support-union recurrence.
#include <algorithm>
#include <array>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>
using Q=mpq_class;
using Z=mpz_class;
void check(bool x) { if(!x) throw std::logic_error("missing column check"); }
Z choose(int n,int k){
    if (k<0 || k>n) return 0;
    Z x;
    mpz_bin_uiui(x.get_mpz_t(),n,k);
    return x;
}
Z ways(int d){
    if(d==0 || d>7) return 0;
    Z v=0;
    for(int j:{1,3,5,7}) v+=choose(j-1,d-1);
    return (v<<(d-1))-(d==1);
}
Z rows(int n){
    Z v=0;
    for(int d=1;d<=7;++d) v+=choose(n,d)*ways(d);
    return v;
}
Z power(Z x,int n) {
    mpz_pow_ui(x.get_mpz_t(),x.get_mpz_t(),n);
    return x;
}
Z floor12(Q x){
    check(x>=0);
    return (x.get_num()*Z("1000000000000"))/x.get_den();
}
void evaluate(int b,bool report){
    const Z r("2305843010027268529"), m=rows(b);
    const Q loss=Q(m)/(r-2*b+1);
    std::vector<Z> freq(b+1);
    freq[0]=1;
    Q save=0, by_b=0, raw=0;
    for(int k=1;k<=b;++k) {
        const int need=b+1-k;
        Z ie=0;
        for(int j=need;j<=b;++j) {
            const Z t=choose(j-1,need-1)*choose(b,j)*power(rows(b-j),k);
            if((j-need)%2==0) ie+=t; else ie-=t;
        }
        // Conditional on u previously seen coordinates, choose how many
        // of the d nonzero row entries land at new positions.
        std::vector<Z> next(b+1);
        for(int u=0;u<=b;++u) if(freq[u]!=0)
            for(int d=1;d<=7;++d)
                for(int a=0;a<=d && u+a<=b;++a)
                    next[u+a]+=freq[u]*choose(u,d-a)*choose(b-u,a)*ways(d);
        freq.swap(next);
        Z forced=0,total=0;
        for(int u=0;u<=b;++u) {
            total+=freq[u];
            if(u<k) forced+=freq[u];
        }
        check(ie==forced && total==power(m,k));
        raw=Q(ie)/total;
        by_b=raw-2*k*loss;
        if(by_b<0) by_b=0;
        save+=by_b;
    }
    if(report) {
        std::cout<<b<<','<<m<<','<<floor12(raw)<<','<<floor12(by_b)<<','
                 <<floor12(save)<<','<<floor12(Q(b+1)-save)+1<<'\n';
    }
}
int main() {
    for(int b=1;b<=12;++b) evaluate(b,false);
    std::cout<<"b,classes,raw_absent_by_b_down12,stop_by_b_down12,saved_down12,hits_up12\n";
    for(int b:{42,43,47}) evaluate(b,true);
}
