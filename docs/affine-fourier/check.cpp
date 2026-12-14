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
    void add(vector<Z> row){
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
constexpr int n=13, total=1<<n;
struct Row{int mask; vector<Z> v;};
int main(){
    vector<Row> rows;
    for(int i=0;i<n;++i) for(int j=i;j<n;++j) for(int l=j;l<n;++l)
        if((i+j+l)%n==0){
            vector<Z> v(n);
            ++v[i]; ++v[j]; ++v[l];
            rows.push_back({(1<<i)|(1<<j)|(1<<l),v});
        }
    vector<int> d(total);
    for(int s=0;s<total;++s){
        Basis full(n);
        for(auto &r:rows) if(!(r.mask&~s)) full.add(r.v);
        d[s]=full.def;
    }
    cout<<"N=13 sum zero, residual rank losses\n"
        <<"k triples K_negative K_zero K_positive mixed_changes\n";
    for(int k=5;k<=9;++k){
        long count=0,neg=0,pos=0,changed=0;
        for(int s=0;s<total;++s) if(bits(s)==k){
            for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) for(int l=j+1;l<n;++l){
                int a=1<<i,b=1<<j,c=1<<l,t=a|b|c;
                if(s&t) continue;
                auto restricted=[&](int u,int allowed){
                    Basis basis(n);
                    for(auto &r:rows) if(!(r.mask&~(s|u))){
                        int w=r.mask&u;
                        if(bits(w)<2 || w==allowed) basis.add(r.v);
                    }
                    return basis.def;
                };
                int joint=restricted(t,0);
                int loss=joint+2*d[s]-d[s|a]-d[s|b]-d[s|c];
                int pairs=0;
                for(int v:{a,b,c}){
                    int u=t^v, two=restricted(u,0);
                    int pair=two+d[s];
                    for(int q:{a,b,c}) if(q!=v) pair-=d[s|q];
                    assert(0<=pair && pair<=loss);
                    pairs+=pair;
                    int before=d[s|u]-two, after=restricted(t,u)-joint;
                    assert(0<=before && before<=after);
                    changed+=after>before;
                }
                int K=loss-pairs;
                assert(K==joint-restricted(a|b,0)-restricted(a|c,0)-restricted(b|c,0)
                          +d[s|a]+d[s|b]+d[s|c]-d[s]);
                neg+=K<0;pos+=K>0;++count;
            }
        }
        cout<<k<<" "<<count<<" "<<neg<<" "<<count-neg-pos<<" "<<pos<<" "<<changed<<"\n";
    }
    // Integer Fourier bound via direct affine sums, all ratios including 0 and 1.
    mt19937 gen(8215);
    int tests=0;
    for(int trial=0;trial<500;++trial){
        array<long,n*n> H{};
        array<long,n> f{};
        long sumH=0,sumf=0,normH=0,normf=0;
        for(auto &v:H){v=int(gen()%11)-5;sumH+=v;normH+=v*v;}
        for(auto &v:f){v=int(gen()%11)-5;sumf+=v;normf+=v*v;}
        long lhs=0;
        for(int r=0;r<n;++r){
            long s=0;
            for(int x=0;x<n;++x) for(int y=0;y<n;++y)
                s+=H[x*n+y]*f[(x+r*(y-x)+n*n)%n];
            long centered=n*s-sumH*sumf;
            lhs+=centered*centered;
        }
        assert(lhs<=(n*n*normH-sumH*sumH)*(n*normf-sumf*sumf));
        ++tests;
    }
    cout<<"integer affine inequalities "<<tests<<"\n";
}
