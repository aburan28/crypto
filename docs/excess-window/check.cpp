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

template<class F> double zero(double l,double h,F f){
    assert(f(l)<0 && f(h)>0);
    for(int i=0;i<70;++i){
        double m=(l+h)/2;
        if(f(m)>0) h=m; else l=m;
    }
    return h;
}
double density(double z){return sqrt(2*z)/(-expm1(-z));}
double excess(double z){return (z-3+(3+2*z)*exp(-z))/3;}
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

vector<Edge> triples(int n){
    vector<Edge> v;
    for(int i=0;i<n;++i) for(int j=i;j<n;++j) for(int l=j;l<n;++l)
        if((i+j+l)%n==0) v.push_back({i,j,l});
    return v;
}
long long choose(int n,int k){
    if(k<0 || k>n) return 0;
    long long v=1;
    for(int j=1;j<=k;++j) v=v*(n-j+1)/j;
    return v;
}
int bits(int mask){return __builtin_popcount(unsigned(mask));}
void exhaustive(){
    constexpr int n=17, L=11;
    auto rows=triples(n);
    vector<int> def(1<<n), used(1<<n);
    vector<long long> hit(n+1), via(n+1);
    for(int s=0;s<(1<<n);++s){
        Basis b(n);
        for(auto e:rows){
            int mask=(1<<e[0])|(1<<e[1])|(1<<e[2]);
            if((mask&s)==mask){b.add(e);used[s]|=mask;}
        }
        def[s]=b.def;
        hit[bits(s)]+=b.def>0;
        for(int sub=s;sub;sub&=sub-1){
            int t=s^(sub&-sub);
            assert(def[t]<=def[s]);
            if(used[s]==used[t]) assert(def[t]==def[s]);
        }
        if(bits(s)!=L) continue;
        int u=used[s], iso=L-bits(u);
        for(int a=u;a;a=(a-1)&u) if(def[a])
            for(int j=0;j<=iso;++j) via[bits(a)+j]+=choose(iso,j);
    }
    cout<<"N=17, L=11, any dependence at sum zero\nk hits samples weighted_hits\n";
    for(int k=0;k<=L;++k){
        assert(hit[k]*choose(n-k,L-k)==via[k]);
        cout<<k<<" "<<hit[k]<<" "<<choose(n,k)<<" "<<via[k]<<"\n";
    }
}
int main(){
    exhaustive();
    const double ce=density(zero(2,3,excess));
    mt19937 gen(8210);
    cout<<"First dependence, 201 nested samples per prime\n"
        <<"N rounded q10 median q90 width/N^0.25 offset/N^0.25\n";
    for(int N:{251,1009,4001}){
        vector<int> a(N),times;
        iota(a.begin(),a.end(),0);
        int center=lround(ce*sqrt(N)), cap=2*center;
        for(int r=0;r<201;++r){
            Basis b(cap);
            vector<int> index(N,-1);
            int stop=0;
            for(int i=0;i<cap && !stop;++i){
                unsigned m=N-i, x;
                do{x=gen();}while(x<(-m)%m);
                swap(a[i],a[i+x%m]);
                index[a[i]]=i;
                for(int j=0;j<=i;++j){
                    int h=index[(2*N-a[i]-a[j])%N];
                    if(h>=j) b.add({j,h,i});
                }
                if(b.def) stop=i+1;
            }
            assert(stop>0);
            times.push_back(stop);
        }
        sort(times.begin(),times.end());
        double scale=sqrt(sqrt(N));
        cout<<fixed<<setprecision(4)<<N<<" "<<center<<" "<<times[20]<<" "<<times[100]
            <<" "<<times[180]<<" "<<(times[180]-times[20])/scale<<" "
            <<(times[100]-center)/scale<<"\n";
    }
}
