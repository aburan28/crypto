// Direct count. No pattern table, group invariants or quotient tests.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using Row=array<long long,7>;
struct Triple {int i,j,k,shape;};
struct Fiber {
    int profile=0;
    vector<Triple> rows;
    int rank() const {
        Row basis[7]{};
        int r=0;
        for(auto [i,j,k,s]:rows) {
            Row x{};
            ++x[i];++x[j];++x[k];
            for(int b=0;b<7;++b) if(x[b]) {
                if(!basis[b][b]) {basis[b]=x;++r;break;}
                long long c=x[b],g=0;
                for(int h=b;h<7;++h) {
                    x[h]=x[h]*basis[b][b]-c*basis[b][h];
                    g=gcd(g,x[h]);
                }
                if(!g) break;
                for(int h=b;h<7;++h) x[h]/=g;
            }
        }
        return r;
    }
};
struct Census {
    int n;
    int a[7]{};
    vector<vector<int>> plus_table;
    vector<Fiber> bins;
    vector<Triple> triples;
    long long bins_by_count[9]{};
    void inspect() {
        int hits=0;
        int used[84],m=0;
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
        if(hits>8) throw logic_error("more than eight pairs");
        if(n==13) {
            const int base[7]={0,1,2,3,4,6,10};
            if(equal(a,a+7,base) && hits!=5) throw logic_error("five-gap example");
        }
        ++bins_by_count[hits];
    }
    void choose(int i) {
        if(i==7) {inspect();return;}
        for(int x=a[i-1]+1;x<=n-7+i;++x) {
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
        for(int i=0;i<7;++i) for(int j=i;j<7;++j) for(int k=j;k<7;++k)
            triples.push_back({i,j,k,i==k?16384:i==j||j==k?128:1});
        choose(1);
        long long pairs=0;int j=0;
        for(auto h:bins_by_count) {
            if(h*n%7) throw logic_error("translation count");
            cout<<" "<<h*n/7;
            pairs+=j++*h*n/7;
        }
        cout<<" "<<pairs<<"\n";
    }
};
int main() {
    const int base[7]={0,1,2,3,4,6,10};
    for(int x=1;x<13;++x) for(int y:base) {
        bool fixed=true;
        for(int z:base) fixed &= binary_search(base,base+7,(x*z+y)%13);
        if(fixed && (x!=1 || y)) throw logic_error("nontrivial stabilizer");
    }
    for(int n=1;n<=24;++n) Census().run({n});
    for(auto f:vector<vector<int>>{
            {2,2},{2,2,2},{2,4},{3,3},{2,6},{2,2,2,2},{2,2,4},{2,8},{4,4},
            {3,6},{2,10},{2,2,6},{2,12},{3,9},{3,3,3},{32},{4,8},{2,16}})
        Census().run(f);
}
