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

long choose(int a,int j){
    long r=1;
    for(int i=1;i<=j;++i) r=r*(a-i+1)/i;
    return r;
}
int main(){
    auto f=fibers(0);
    vector<long> x(countSets);
    for(int s=0;s<countSets;++s){
        array<int,n> a{};
        a[0]=s;
        for(int i=1;i<n;++i) a[i]=(a[i-1]>>1)|((a[i-1]&1)<<(n-1));
        for(int i=0;i<n;++i) for(int j=0;j<i;++j){
            auto &u=f[a[i]], &v=f[a[j]];
            x[s]+=(u.profile==v.profile && u.defect!=v.defect);
        }
    }
    cout<<"N=17 raw X, exact squared projection norms\n";
    for(int k=6;k<=8;++k){
        vector<long> sum(countSets);
        long exchange=0;
        for(int s=0;s<countSets;++s) if(bits(s)==k){
            sum[s]=x[s];
            for(int r=s;r;r&=r-1) for(int q=countSets-1-s;q;q&=q-1){
                long z=x[s]-x[s^(r&-r)^(q&-q)];
                exchange+=z*z;
            }
        }
        for(int i=0;i<n;++i) for(int s=0;s<countSets;++s)
            if(!(s&(1<<i))) sum[s]+=sum[s|(1<<i)];
        vector<mpq_class> v(k+1);
        mpq_class energy=0;
        for(int j=0;j<=k;++j){
            long norm=0;
            for(int s=0;s<countSets;++s) if(bits(s)==j) norm+=sum[s]*sum[s];
            long copies=choose(n-j,k-j);
            mpq_class residual=mpq_class(norm)/copies/copies/choose(n,j);
            for(int l=0;l<=j;++l){
                mpq_class factor=mpq_class(choose(j,l))*choose(n-k,l)/choose(k,l)/choose(n-j,l);
                if(l==j) v[j]=residual/factor;
                else residual-=v[l]*factor;
            }
            assert(v[j]>=0);
            energy+=j*(n-j+1)*v[j];
        }
        assert(v[1]==0 && v[2]==0 && v[3]>0);
        assert(energy==mpq_class(exchange)/2/choose(n,k));
        // Direct inner product with the lift of the centered triple table.
        mpq_class mean=mpq_class(sum[0])/choose(n,k), cross=0;
        for(int s=0;s<countSets;++s) if(bits(s)==k){
            long z=0;
            for(int t=s;t;t=(t-1)&s) if(bits(t)==3) z+=sum[t];
            cross+=x[s]*(mpq_class(z)/choose(n-3,k-3)-choose(k,3)*mean);
        }
        assert(cross/choose(n,k)*choose(n-3,3)/choose(n-k,3)==v[3]);
        cout<<"k="<<k<<" energy="<<energy<<"\n";
        for(int j=1;j<=k;++j) cout<<"  "<<j<<" "<<v[j]<<"\n";
    }
}
