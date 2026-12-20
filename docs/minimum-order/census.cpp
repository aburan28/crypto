// Weak compositions, modular elimination and direct automorphism testing.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using Row=array<long long,8>;
using Key=array<int,6>; // length, alphabet mask, low target, high target, ranks
constexpr long long prime=2147483647;

struct Fiber {
    vector<Row> shapes;
    Row pivots[8]{};
    int rank=0;
    void insert(Row r,int k) {
        Row shape=r;
        sort(shape.begin(),shape.end());
        shapes.push_back(shape);
        if(rank==k) return;
        for(int i=0;i<k;++i) if(r[i]) {
            Row& b=pivots[i];
            if(!b[i]) {b=r; ++rank; return;}
            long long v=r[i];
            for(int j=i;j<k;++j) r[j]=(r[j]*b[i]-v*b[j])%prime;
        }
    }
};

struct Census {
    vector<int> factors;
    int n=1, sum[8][8]{};
    vector<vector<int>> autos;
    set<Key> hits;
    long long rows=0;
    explicit Census(vector<int> f): factors(f) {
        for(int d:f) n*=d;
        for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
            int stride=1;
            for(int d:f) {
                sum[i][j]+=stride*((i/stride+j/stride)%d);
                stride*=d;
            }
        }
        vector<int> p(n);
        iota(p.begin(),p.end(),0);
        do {
            bool ok=true;
            for(int i=0;i<n;++i) for(int j=0;j<n;++j)
                if(p[sum[i][j]]!=sum[p[i]][p[j]]) ok=false;
            if(ok) autos.push_back(p);
        } while(next_permutation(p.begin()+1,p.end()));
    }
    void inspect(int mask,int m) {
        vector<int> letters;
        for(int i=0;i<n;++i) if(mask>>i&1) letters.push_back(i);
        int k=int(letters.size());
        Fiber fiber[8];
        Row r{};
        auto visit=[&](auto& self,int slot,int left,int target)->void {
            if(slot==k-1) {
                r[slot]=left;
                for(int j=0;j<left;++j) target=sum[target][letters[slot]];
                fiber[target].insert(r,k);
                ++rows;
                return;
            }
            for(int j=0;j<=left;++j) {
                r[slot]=j;
                self(self,slot+1,left-j,target);
                target=sum[target][letters[slot]];
            }
        };
        visit(visit,0,m,0);
        for(int i=0;i<n;++i) sort(fiber[i].shapes.begin(),fiber[i].shapes.end());
        for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            if(fiber[i].rank<fiber[j].rank && fiber[i].shapes==fiber[j].shapes)
                hits.insert({m,mask,i,j,fiber[i].rank,fiber[j].rank});
    }
    set<Key> orbit(Key x) const {
        set<Key> out;
        for(auto& p:autos) for(int t=0;t<n;++t) {
            int mask=0, delta=0;
            for(int i=0;i<n;++i) if(x[1]>>i&1) mask|=1<<sum[p[i]][t];
            for(int j=0;j<x[0];++j) delta=sum[delta][t];
            out.insert({x[0],mask,sum[p[x[2]]][delta],sum[p[x[3]]][delta],x[4],x[5]});
        }
        return out;
    }
    void run(bool raw) {
        for(int mask=1;mask<(1<<n);++mask)
            for(int m=1;m<=2*n-2;++m) inspect(mask,m);
        if(raw) {
            for(auto x:hits) {
                for(int d:factors) cout<<d;
                for(int v:x) cout<<" "<<v;
                cout<<'\n';
            }
            return;
        }
        cout<<"group ";
        for(int d:factors) cout<<"C"<<d;
        cout<<" automorphisms "<<autos.size()<<" rows "<<rows<<" gaps "<<hits.size()<<"\n";
        set<Key> todo=hits;
        while(!todo.empty()) {
            Key x=*todo.begin();
            auto group=orbit(x);
            for(auto y:group) if(!todo.erase(y)) throw logic_error("orbit mismatch");
            cout<<"  length "<<x[0]<<" letters ";
            for(int j=0;j<n;++j) if(x[1]>>j&1) cout<<j;
            cout<<" sums "<<x[2]<<","<<x[3]<<" ranks "<<x[4]<<","<<x[5]
                <<" orbit "<<group.size()<<"\n";
        }
    }
};
int main(int argc,char**) {
    for(auto f:vector<vector<int>>{{1},{2},{3},{4},{2,2},{5},{6},{7},{8},{2,4},{2,2,2}})
        Census(f).run(argc>1);
}
