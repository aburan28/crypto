// Direct count. No pattern table, group invariants or quotient tests.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using Row=array<long long,6>;
struct Triple {int i,j,k,shape;};
struct Fiber {
    int profile=0;
    vector<Triple> rows;
    int rank() const {
        Row basis[6]{};
        int r=0;
        for(auto [i,j,k,s]:rows) {
            Row x{};
            ++x[i];++x[j];++x[k];
            for(int b=0;b<6;++b) if(x[b]) {
                if(!basis[b][b]) {basis[b]=x;++r;break;}
                long long c=x[b],g=0;
                for(int h=b;h<6;++h) {
                    x[h]=x[h]*basis[b][b]-c*basis[b][h];
                    g=gcd(g,x[h]);
                }
                if(!g) break;
                for(int h=b;h<6;++h) x[h]/=g;
            }
        }
        return r;
    }
};
struct Census {
    int n;
    int a[6]{};
    vector<vector<int>> plus_table;
    vector<Fiber> bins;
    vector<Triple> triples;
    long long hits=0;
    void inspect() {
        int used[56],m=0;
        for(auto t:triples) {
            int s=plus_table[plus_table[a[t.i]][a[t.j]]][a[t.k]];
            auto& f=bins[s];
            if(!f.profile) used[m++]=s;
            f.profile+=t.shape;
            f.rows.push_back(t);
        }
        for(int i=0;i<m;++i) {
            auto& f=bins[used[i]];
            if(f.rows.size()<3) continue;
            int r=-1;
            for(int j=0;j<i;++j) {
                auto& g=bins[used[j]];
                if(g.profile!=f.profile) continue;
                if(r<0) r=f.rank();
                if(r!=g.rank()) ++hits;
            }
        }
        for(int i=0;i<m;++i) {
            auto& f=bins[used[i]];
            f.profile=0;
            f.rows.clear();
        }
    }
    void choose(int i) {
        if(i==6) {inspect();return;}
        for(int x=a[i-1]+1;x<=n-6+i;++x) {
            a[i]=x;
            choose(i+1);
        }
    }
    void run(const vector<int>& factors) {
        n=1;
        for(int d:factors) {cout<<"C"<<d;n*=d;}
        bins.resize(n);
        plus_table.assign(n,vector<int>(n));
        for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
            int w=1;
            for(int d:factors) {
                plus_table[i][j]+=w*((i/w+j/w)%d);
                w*=d;
            }
        }
        for(int i=0;i<6;++i) for(int j=i;j<6;++j) for(int k=j;k<6;++k)
            triples.push_back({i,j,k,i==k?4096:i==j||j==k?64:1});
        choose(1);
        if(hits*n%6) throw logic_error("translation count");
        cout<<" "<<hits*n/6<<"\n";
    }
};
int main() {
    for(int n=1;n<=24;++n) Census().run({n});
    for(auto f:vector<vector<int>>{
            {2,2},{2,2,2},{2,4},{3,3},{2,6},{2,2,2,2},{2,2,4},{2,8},{4,4},
            {3,6},{2,10},{2,2,6},{2,12},{3,9},{3,3,3},{7,7},{3,3,6}})
        Census().run(f);
}
