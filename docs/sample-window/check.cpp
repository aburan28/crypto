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
    // Translation by one rotates the mask and shifts the target by three.
    auto f=fibers(0);
    long long sums[n+1][5]={};
    vector<long long> boundary(200),score(200),level(200);
    for(int s=0;s<countSets;++s){
        int k=bits(s), d=f[s].defect;
        assert(d<int(score.size()));
        for(int r=1;r<=d;++r) score[r]+=2*k-n;
        for(int u=s;u;u&=u-1){
            int e=f[s^(u&-u)].defect;
            assert(e<=d);
            for(int r=e+1;r<=d;++r) ++boundary[r];
            if(e<d) ++level[d];
        }
        array<int,n> mask{};
        mask[0]=s;
        for(int i=1;i<n;++i)
            mask[i]=(mask[i-1]>>1)|((mask[i-1]&1)<<(n-1));
        int y=0,x=0,loss=0,hit=0;
        array<int,n> deg{};
        for(int i=0;i<n;++i) for(int j=0;j<i;++j){
            auto &a=f[mask[i]], &b=f[mask[j]];
            if(a.profile!=b.profile) continue;
            ++y;
            hit+=a.defect>0 || b.defect>0;
            if(a.defect!=b.defect) ++x;
            else if(a.defect){++loss;++deg[i];++deg[j];}
        }
        assert(hit==x+loss);
        long long disjoint=loss*(loss-1);
        for(int v:deg) disjoint-=v*(v-1);
        assert(disjoint>=0);
        auto &row=sums[k];
        row[0]+=y;row[1]+=x;row[2]+=loss;
        row[3]+=loss*loss;row[4]+=disjoint;
    }
    cout<<"N=17 all subsets, all targets\nk ties gaps positive_loss loss_squared ordered_disjoint_loss\n";
    for(int k=0;k<=n;++k){
        cout<<k;
        for(auto v:sums[k]) cout<<" "<<v;
        cout<<"\n";
    }
    assert(score==boundary);
    int active=0,strict=0;
    for(int r=1;r<int(score.size());++r){
        assert(level[r]<=boundary[r]);
        active+=boundary[r]>0;
        strict+=level[r]<boundary[r];
    }
    cout<<"thresholds with crossings "<<active<<", strict level bounds "<<strict<<"\n";
}
