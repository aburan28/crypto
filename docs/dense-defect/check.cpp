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
int core_bound(int n,vector<Edge> edges){
    int best=0;
    while(true){
        vector<int> degree(n);
        for(auto e:edges) for(int j=0;j<3;++j)
            if(!j || e[j]!=e[j-1]) ++degree[e[j]];
        int used=count_if(degree.begin(),degree.end(),[](int d){return d>0;});
        best=max(best,int(edges.size())-used);
        auto it=remove_if(edges.begin(),edges.end(),[&](Edge e){
            return any_of(e.begin(),e.end(),[&](int i){return degree[i]<2;});
        });
        if(it==edges.end()) return best;
        edges.erase(it,edges.end());
    }
}
int main(){
    double fold=zero(1,2,[](double z){return exp(z)-1-2*z;});
    double crit=zero(2,3,excess);
    cout<<fixed<<setprecision(12)<<"fold "<<density(fold)<<" excess "<<density(crit)<<"\n";
    mt19937 gen(8209);
    cout<<"N k c limit mean_def/k mean_bound/k positive_last trials\n"<<setprecision(6);
    for(int N:{1009,4001}) for(double c:{2.25,2.34,2.4,2.6}){
        int k=lround(c*sqrt(N)), reps=40, total=0, bound=0, pos=0;
        double predicted=c<density(crit)?0:excess(zero(crit,10,[&](double z){return density(z)-c;}));
        vector<int> a(N);
        iota(a.begin(),a.end(),0);
        for(int r=0;r<reps;++r){
            for(int i=0;i<k;++i){
                unsigned m=N-i, x;
                do{x=gen();}while(x<(-m)%m);
                swap(a[i],a[i+x%m]);
            }
            vector<Edge> edges;
            Basis small(k),large(k);
            for(int i=0;i<k;++i) for(int j=i;j<k;++j) for(int h=j;h<k;++h)
                if((a[i]+a[j]+a[h])%N==0){
                    edges.push_back({i,j,h});
                    if(h<k-1){
                        large.add(edges.back());
                        if(h<k-5) small.add(edges.back());
                    }
                }
            int s=small.def,l=large.def;
            for(auto e:edges) if(e[2]==k-1){
                large.add(e);
                if(e[1]<k-5 || (e[1]==k-1 && (e[0]<k-5 || e[0]==k-1))) small.add(e);
            }
            assert(large.def-l>=small.def-s);
            int b=core_bound(k,edges);
            assert(large.def>=b);
            total+=large.def; bound+=b; pos+=(large.def>l);
        }
        cout<<N<<" "<<k<<" "<<c<<" "<<predicted<<" "<<double(total)/(k*reps)
            <<" "<<double(bound)/(k*reps)<<" "<<pos<<" "<<reps<<"\n";
    }
}
