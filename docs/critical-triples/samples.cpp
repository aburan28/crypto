// Deterministic finite comparison for C4 times an elementary binary group.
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
int gaps(const vector<int>& y,int N) {
    int n=y.size();
    auto add=[](int a,int b){ return ((a^b)&~3) | ((a+b)&3); };
    vector<vector<Triple>> fibers(N);
    for(int i=0;i<n;i++) for(int j=i;j<n;j++) for(int k=j;k<n;k++)
        fibers[add(y[i],add(y[j],y[k]))].push_back({i,j,k});
    map<tuple<int,int,int>,vector<int>> ranks;
    int result=0;
    for(auto& rows:fibers) if(rows.size()>=4) {
        int d=0,c=0;
        for(auto [i,j,k]:rows) { d+=i<j && j<k; c+=i==k; }
        if(!d) continue;
        int r=max(rank_mod(rows,1000000007),rank_mod(rows,1000000009));
        auto& earlier=ranks[{int(rows.size()),d,c}];
        for(int s:earlier) result+=s!=r;
        earlier.push_back(r);
    }
    return result;
}
int block_count(const vector<int>& y) {
    int n=y.size(),ones=0;
    for(int v:y) ones+=v&1;
    vector<unsigned> mono,mixed;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++)
        for(int k=j+1;k<n;k++) for(int l=k+1;l<n;l++) {
            int a=y[i],b=y[j],c=y[k],d=y[l];
            if((a^b^c^d)>>2 || (a+b+c+d)%4) continue;
            unsigned mask=(1u<<i)|(1u<<j)|(1u<<k)|(1u<<l);
            if(((a^b)|(a^c)|(a^d))&1) mixed.push_back(mask);
            else mono.push_back(mask);
        }
    int pairs=0;
    for(auto a:mono) for(auto b:mixed) pairs+=!(a&b);
    return (2*ones==n ? 16 : 8)*pairs;
}
int main() {
    mt19937 gen(8193);
    cout<<"k N trials actual_hits block_hits same_count same_positive law_hits actual_marks block_marks\n";
    for(auto [k,N]:vector<pair<int,int>>{{16,1024},{23,4096},{24,8192},{31,16384},{32,32768}}) {
        int trials=1500,hits=0,approx=0,same=0,positive=0,marks=0,block=0;
        for(int t=0;t<trials;t++) {
            vector<int> y;
            while(int(y.size())<k) {
                int a=gen()%N;
                if(find(y.begin(),y.end(),a)==y.end()) y.push_back(a);
            }
            int x=gaps(y,N),z=block_count(y);
            hits+=x>0; approx+=z>0; same+=x==z; positive+=x==z && x>0;
            marks+=x; block+=z;
        }
        double lambda=double(k)*(k-1)*(k-2)*(k-3)/(24*N);
        long predicted=lround(trials*expm1(-lambda/4)*expm1(-3*lambda/4));
        cout<<k<<" "<<N<<" "<<trials<<" "<<hits<<" "<<approx<<" "<<same<<" "<<positive<<" "<<predicted<<" "<<marks<<" "<<block<<endl;
    }
}
