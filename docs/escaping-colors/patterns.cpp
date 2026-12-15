// Exhaust the (1,2) stars on exactly six letters and check their
// affine cosets. Scope is the exceptional cases of the #8196 table.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using Row=array<int,6>;
Row abc{1,1,1};
int common(Row a,Row b) {
    int r=0;
    for(int i=0;i<6;i++) r+=min(a[i],b[i]);
    return r;
}
int code(Row a) {
    int v=0;
    for(int i=0;i<6;i++) v|=(a[i]&1)<<i;
    return v;
}
void require(bool ok){ if(!ok) throw logic_error("shape mismatch"); }
int forms[4]{};
void check(array<Row,3> rows) {
    int support=7;
    auto d=rows;
    for(auto& r:d) for(int i=0;i<6;i++) {
        if(r[i]) support|=1<<i;
        r[i]-=abc[i];
    }
    if(support!=63) return;
    int g=0;
    for(int i=0;i<6;i++) for(int j=0;j<i;j++) for(int l=0;l<j;l++) {
        int det=0;
        for(int a=0;a<3;a++) {
            int b=(a+1)%3,c=(a+2)%3;
            det+=d[a][i]*(d[b][j]*d[c][l]-d[b][l]*d[c][j]);
        }
        g=gcd(g,det);
    }
    if(g!=2) return;
    int binary[3],repeats=0;
    for(int i=0;i<3;i++) {
        binary[i]=code(rows[i]);
        repeats+=__builtin_popcount(binary[i])==1;
    }
    forms[repeats]++;
    set<int> coset{7};
    for(int v:binary) {
        auto old=coset;
        for(int x:old) coset.insert(x^7^v);
    }
    require(coset.size()==4);
    if(repeats==0) {
        for(int v:coset) require(__builtin_popcount(v)==3);
        for(int v:binary) require(coset.count(v));
    } else if(repeats==3) {
        require(coset==set<int>{7,1,2,4});
        for(int i=0;i<3;i++) require(rows[i][i]==1);
    } else {
        require(repeats==2);
        int odd=0,fresh=0;
        for(int i=0;i<3;i++) {
            if(rows[i][i]==2) {
                if(odd) require(odd==binary[i]);
                odd=binary[i];
            } else {
                require(__builtin_popcount(binary[i])==3);
                fresh=binary[i]&56;
            }
        }
        require(__builtin_popcount(fresh)==2 && (odd|fresh)==56);
        int singles=0,triples=0;
        for(int v:coset) {
            singles+=__builtin_popcount(v)==1;
            triples+=__builtin_popcount(v)==3;
        }
        require(singles==1 && triples==2);
    }
}
int main() {
    vector<Row> opts[3];
    for(int i=0;i<3;i++) for(int j=0;j<6;j++) for(int k=j;k<6;k++) {
        Row r{}; r[i]++; r[j]++; r[k]++;
        if(common(r,abc)==1) opts[i].push_back(r);
    }
    for(auto a:opts[0]) for(auto b:opts[1]) for(auto c:opts[2])
        if(common(a,b)<=1 && common(b,c)<=1 && common(a,c)<=1) check({a,b,c});
    for(int i=0;i<=3;i++) cout<<"repeats "<<i<<" patterns "<<forms[i]<<'\n';
}
