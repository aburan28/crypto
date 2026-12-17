// Traverse sorted shapes and their distinct permutations on the entire
// group. Each row belongs to every alphabet containing its support.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using Row=array<long long,8>;
using Key=array<int,6>;

struct Basis {
    Row pivot[8]{};
    int rank=0;
    void include(Row r) {
        for(int j=0;j<8;++j) if(r[j]) {
            Row& p=pivot[j];
            if(!p[j]) {p=r; ++rank; return;}
            long long u=p[j], v=r[j], g=0;
            for(int i=j;i<8;++i) {
                r[i]=u*r[i]-v*p[i];
                g=gcd(g,r[i]);
            }
            if(g) for(int i=j;i<8;++i) r[i]/=g;
        }
    }
};

int plus_in(int tag,int a,int b) {
    if(tag==22 || tag==222) return a^b;
    if(tag==24) return ((a^b)&1)+2*((a/2+b/2)%4);
    return (a+b)%tag;
}

void audit(int tag,int n) {
    set<Key> gaps;
    for(int m=1;m<=2*n-2;++m) {
        const int all=(1<<n)-1;
        vector<array<Basis,8>> bases(all+1);
        vector<array<vector<int>,8>> histogram(all+1);
        Row partition{};
        auto visit=[&](auto& self,int slot,int remaining,int cap)->void {
            if(slot==n) {
                if(remaining) return;
                int counts[256][8]{};
                Row r=partition;
                do {
                    int target=0,support=0;
                    for(int j=0;j<n;++j) if(r[j]) {
                        support|=1<<j;
                        for(int t=0;t<r[j];++t) target=plus_in(tag,target,j);
                    }
                    int free_bits=all^support;
                    for(int b=free_bits;;b=(b-1)&free_bits) {
                        int mask=support|b;
                        ++counts[mask][target];
                        auto& basis=bases[mask][target];
                        if(basis.rank<__builtin_popcount(unsigned(mask))) basis.include(r);
                        if(!b) break;
                    }
                } while(prev_permutation(r.begin(),r.begin()+n));
                for(int mask=1;mask<=all;++mask) for(int t=0;t<n;++t)
                    histogram[mask][t].push_back(counts[mask][t]);
                return;
            }
            for(int x=min(cap,remaining);x>=0;--x) {
                if((n-slot)*x<remaining) break;
                partition[slot]=x;
                self(self,slot+1,remaining-x,x);
            }
        };
        visit(visit,0,m,m);
        for(int mask=1;mask<=all;++mask) for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
            int a=bases[mask][i].rank, b=bases[mask][j].rank;
            if(a<b && histogram[mask][i]==histogram[mask][j]) gaps.insert({m,mask,i,j,a,b});
        }
    }
    for(auto x:gaps) {
        cout<<tag;
        for(int v:x) cout<<" "<<v;
        cout<<'\n';
    }
}

int main() {
    for(int tag:{1,2,3,4,22,5,6,7,8,24,222})
        audit(tag,tag==22?4:tag>8?8:tag);
}
