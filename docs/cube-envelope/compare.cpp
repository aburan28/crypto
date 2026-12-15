// Rank calculation adapted from #8194. Group all triples directly.
#include <cmath>
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <tuple>
#include <vector>
using namespace std;

constexpr int width=32;
using Row=array<long long,width>;
struct Triple { int i,j,k; };
int rank_mod(const vector<Triple>& rows,int p) {
    Row pivot[width]{};
    int r=0;
    for(auto [i,j,k]:rows) {
        Row a{}; a[i]++; a[j]++; a[k]++;
        for(int t=0;t<width;t++) if(a[t]) {
            auto& b=pivot[t];
            if(!b[t]) { b=a; r++; break; }
            long long scale=a[t];
            for(int u=t;u<width;u++) a[u]=(b[t]*a[u]-scale*b[u])%p;
        }
    }
    return r;
}
using Real=long double;
Real poisson_kernel(int h,Real t) {
    Real p=1.L/h/h,ans=0,prob=exp(-t);
    vector<Real> mass{1};
    for(int d=1;d<=45;d++) {
        prob*=t/d;
        vector<Real> next(d+1);
        for(int j=0;j<d;j++) {
            next[j]+=mass[j]*(1-p);
            next[j+1]+=mass[j]*p;
        }
        mass.swap(next);
        Real sum=0;
        for(int i=0;i<=d;i++) for(int j=0;j<i;j++) sum+=mass[i]*mass[j];
        ans+=prob*prob*sum/h;
    }
    auto I=[](Real x){return cyl_bessel_i(0.L,2*x);};
    Real closed=exp(-2*t)*(I(t)-I(p*t)*I((1-p)*t))/(2*h);
    if(abs(closed-ans)>1e-13L) throw logic_error("kernel mismatch");
    return ans;
}
Real tie(int h,int k) {
    vector<Real> p(2*k+1);
    p[k]=1;
    for(int j=0;j<k;j++) {
        vector<Real> q(2*k+1);
        for(int i=k-j;i<=k+j;i++) {
            q[i]+=p[i]*(h-2)/h;
            q[i-1]+=p[i]/h; q[i+1]+=p[i]/h;
        }
        p.swap(q);
    }
    return p[k];
}
void sample(int m,int r,int k,int trials) {
    const int N=m*(1<<r),h=m/(m%2 ? 1 : 2);
    auto add=[&](int a,int b){return (a/m^b/m)*m+(a%m+b%m)%m;};
    mt19937 rng(8196+m);
    int pure=0,other=0,base=0,tied=0,abserr=0;
    vector<vector<Triple>> fibers(N);
    for(int t=0;t<trials;t++) {
        vector<int> y;
        while(int(y.size())<k) {
            int a=rng()%N;
            if(find(y.begin(),y.end(),a)==y.end()) y.push_back(a);
        }
        vector<int> color(k),bins(m),degree(k),good(k),bad(k);
        vector<int> root(N,-1);
        for(int i=0;i<k;i++) {
            color[i]=add(y[i],y[i]);
            bins[color[i]]++;
            int z=add(y[i],color[i]);
            if(root[z]>=0) bad[i]=bad[root[z]]=1;
            root[z]=i;
        }
        vector<int> used;
        for(int i=0;i<k;i++) for(int j=i;j<k;j++) for(int l=j;l<k;l++) {
            int z=add(add(y[i],y[j]),y[l]);
            if(fibers[z].empty()) used.push_back(z);
            fibers[z].push_back({i,j,l});
        }
        map<tuple<int,int,int>,vector<int>> ranks;
        int actual=0;
        for(int z:used) {
            auto& rows=fibers[z];
            int d=0,c=0,u=root[z];
            unsigned mask=0;
            for(auto [i,j,l]:rows) {
                c+=i==l;
                if(i<j && j<l) {
                    d++;
                    if(u>=0) {
                        unsigned a=(1u<<i)|(1u<<j)|(1u<<l);
                        if((a&mask) || (a&(1u<<u))) bad[u]=1;
                        mask|=a;
                        degree[u]++;
                        good[u]+=color[i]==color[u] && color[j]==color[u] && color[l]==color[u];
                    }
                } else if(u>=0 && (i==j ? l : i)!=u) bad[u]=1;
            }
            if(d && (u>=0 || rows.size()>=4)) {
                int rank=max(rank_mod(rows,1000000007),rank_mod(rows,1000000009));
                if(u>=0 && !bad[u] && rank+good[u]!=int(rows.size()))
                    throw logic_error("root defect");
                auto& earlier=ranks[{d,c,int(rows.size())}];
                for(int j:earlier) if(rank!=j) (c ? actual : other)++;
                earlier.push_back(rank);
            }
            rows.clear();
        }
        int model=0,failures=0;
        for(int i=0;i<k;i++) {
            failures+=bad[i];
            for(int j=0;j<i;j++)
                if(degree[i]==degree[j] && good[i]!=good[j] && bins[color[i]]==bins[color[j]]) {
                    model++;
                    (color[i]==color[j] ? base : tied)++;
                }
        }
        if(abs(actual-model)>2*k*failures) throw logic_error("root comparison");
        pure+=actual;
        abserr+=abs(actual-model);
    }
    Real mu=(k-1.L)*(k-2)*(k-3)/(6*N);
    Real value=poisson_kernel(h,mu);
    Real correction=h==1 ? 0 : (h-1)*tie(h,k)*value;
    cout<<m<<" "<<r<<" "<<k<<" "<<trials<<" "<<h<<" "<<pure<<" "<<other<<" "<<base
        <<" "<<tied<<" "<<abserr<<" "<<lround(trials*k*k*(value+correction))<<endl;
}
int main() {
    for(Real t:{0.1L,1.L,3.L,6.L}) {
        Real last=1;
        for(int h=2;h<=64;h++) {
            Real v=h*poisson_kernel(h,t);
            if(v>=last) throw logic_error("monotonicity");
            last=v;
        }
    }
    cout<<"m r k trials h pure other model_same model_tie abs_error predicted\n";
    for(int m:{2,3,4,5,8,16,64,4096}) {
        int r=0;
        while(m*(1<<r)<4096) r++;
        sample(m,r,24,1000);
    }
}
