#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <gmpxx.h>
using namespace std;
using Z=mpz_class;
using Edge=array<int,3>;
struct Basis{
    int n,def=0;
    vector<vector<Z>> pivot;
    explicit Basis(int size):n(size),pivot(n){}
    void add(Edge e){
        vector<Z> row(n);
        for(int i:e) ++row[i];
        for(int i=0;i<n;++i) if(row[i]!=0){
            auto &p=pivot[i];
            if(p.empty()){p=move(row);return;}
            Z a=p[i], b=row[i], d=0;
            for(int j=i;j<n;++j){
                row[j]=a*row[j]-b*p[j];
                d=gcd(d,row[j]);
            }
            if(d>1) for(int j=i+1;j<n;++j) row[j]/=d;
        }
        ++def;
    }
};
long long choose(int n,int k){
    if(k<0 || k>n) return 0;
    long long v=1;
    for(int j=1;j<=k;++j) v=v*(n-j+1)/j;
    return v;
}
int bits(int mask){return __builtin_popcount(unsigned(mask));}

struct Fiber{
    array<int,3> profile{};
    int defect=0;
};
struct Row{Edge e; int mask,kind;};
constexpr int n=17, countSets=1<<n;
vector<Fiber> fibers(int t){
    vector<Row> rows;
    for(int i=0;i<n;++i) for(int j=i;j<n;++j) for(int h=j;h<n;++h)
        if((i+j+h)%n==t)
            rows.push_back({{i,j,h},(1<<i)|(1<<j)|(1<<h),(i==j)+(j==h)});
    vector<Fiber> f(countSets);
    for(int s=0;s<countSets;++s){
        Basis basis(n);
        for(auto r:rows) if((s&r.mask)==r.mask){
            basis.add(r.e);
            ++f[s].profile[r.kind];
        }
        f[s].defect=basis.def;
    }
    return f;
}
int main(){
    auto a=fibers(0), d=fibers(1);
    vector<int> tie(countSets),hit(countSets),single(n+1);
    vector<long long> ties(n+1),gaps(n+1),lost(n+1),both(n+1);
    for(int s=0;s<countSets;++s){
        int k=bits(s);
        single[k]+=a[s].defect>0;
        hit[s]=(a[s].defect || d[s].defect);
        tie[s]=a[s].profile==d[s].profile;
        if(tie[s]){
            ++ties[k];
            gaps[k]+=a[s].defect!=d[s].defect;
            lost[k]+=(a[s].defect==d[s].defect && hit[s]);
            both[k]+=hit[s];
        }
    }
    int m=0;
    while(2*single[m]<choose(n,m)) ++m;
    assert(ties[m]>0);
    // Subset and superset zeta transforms of the tie indicator at m.
    vector<long long> lo(countSets),hi(countSets);
    for(int s=0;s<countSets;++s) if(bits(s)==m) lo[s]=hi[s]=tie[s];
    for(int i=0;i<n;++i) for(int s=0;s<countSets;++s){
        int other=s^(1<<i);
        if(s&1<<i) lo[s]+=lo[other];
        else hi[s]+=hi[other];
    }
    vector<long long> weight(n+1),cdf(n+1),direct(n+1);
    for(int s=0;s<countSets;++s){
        int k=bits(s);
        long long w=k<m?hi[s]:lo[s];
        weight[k]+=w;
        cdf[k]+=w*hit[s];
        if(k==m && tie[s]){
            for(int u=s;u;u=(u-1)&s) direct[bits(u)]+=hit[u];
            int rest=countSets-1-s;
            for(int u=rest;u;u=(u-1)&rest) direct[bits(s|u)]+=hit[s|u];
        }
    }
    cout<<"N=17 targets=0,1 median="<<m<<"\n"
        <<"k ties gaps equal_positive hit_at_k_given_tie_at_m (numerator denominator)\n";
    for(int k=0;k<=n;++k){
        assert(both[k]==gaps[k]+lost[k]);
        assert(weight[k]==ties[m]*(k<m?choose(m,k):choose(n-m,k-m)));
        assert(direct[k]==cdf[k]);
        if(k) assert(cdf[k]*weight[k-1]>=cdf[k-1]*weight[k]);
        if(k==m) assert(cdf[k]==both[k]);
        cout<<k<<" "<<ties[k]<<" "<<gaps[k]<<" "<<lost[k]<<" "
            <<cdf[k]<<" "<<weight[k]<<"\n";
    }
    assert(cdf[n]==weight[n]);
}
