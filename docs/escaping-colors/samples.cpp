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
// Full profiles versus a four-set count computed from the subset alone.
void sample(int m,int r,int k,int trials) {
    const int N=m*(1<<r),h=m/(m%2 ? 1 : 2);
    auto add=[&](int a,int b){return (a/m^b/m)*m+(a%m+b%m)%m;};
    mt19937 rng(8197+m+r);
    int hits=0,blocks=0,common=0,total=0,block_total=0;
    vector<vector<Triple>> fibers(N);
    for(int t=0;t<trials;t++) {
        vector<int> y;
        while(int(y.size())<k) {
            int a=rng()%N;
            if(find(y.begin(),y.end(),a)==y.end()) y.push_back(a);
        }
        vector<int> used;
        for(int i=0;i<k;i++) for(int j=i;j<k;j++) for(int l=j;l<k;l++) {
            int z=add(add(y[i],y[j]),y[l]);
            if(fibers[z].empty()) used.push_back(z);
            fibers[z].push_back({i,j,l});
        }
        map<tuple<int,int,int>,map<int,int>> bins;
        int gaps=0;
        for(int z:used) {
            auto& rows=fibers[z];
            if(rows.size()>=4) {
                int d=0,c=0;
                for(auto [i,j,l]:rows) { d+=i<j && j<l; c+=i==l; }
                if(d) {
                    int rank=max(rank_mod(rows,1000000007),rank_mod(rows,1000000009));
                    auto& earlier=bins[{int(rows.size()),d,c}];
                    for(auto [s,count]:earlier) if(rank!=s) gaps+=count;
                    earlier[rank]++;
                }
            }
            rows.clear();
        }
        int good=0;
        vector<vector<int>> by_color(m);
        for(int a:y) by_color[add(a,a)].push_back(a);
        for(auto& b:by_color) {
            int n=b.size();
            for(int i=0;i<n;i++) for(int j=i+1;j<n;j++)
                for(int l=j+1;l<n;l++) for(int v=l+1;v<n;v++) {
                    int a=add(b[i],b[i]);
                    good+=add(add(b[i],b[j]),add(b[l],b[v]))==add(a,a);
                }
        }
        hits+=gaps>0; blocks+=good>0; common+=gaps && good;
        total+=gaps; block_total+=good;
    }
    Real lambda=Real(k)*(k-1)*(k-2)*(k-3)/(24*N*h*h);
    cout<<m<<" "<<r<<" "<<k<<" "<<h<<" "<<trials<<" "<<hits<<" "<<blocks<<" "
        <<common<<" "<<total<<" "<<block_total<<" "<<lround(-expm1(-lambda)*trials)<<endl;
}
int main() {
    cout<<"m r k h trials gap_hits block_hits both gaps blocks poisson_hits\n";
    for(int k:{16,24,32}) for(int m:{4,8,16,32}) {
        int r=0;
        while(6*m*(1<<r)<k*k*k) r++;
        sample(m,r,k,500);
    }
}
