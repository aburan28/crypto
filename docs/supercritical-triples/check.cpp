// Direct rational-rank oracle adapted from #8193. Compare to rooted triples.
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
int add(int a,int b) { return ((a^b)&~3)|((a+b)&3); }
int sum3(int a,int b,int c) { return add(add(a,b),c); }
using V=vector<int>;

struct Result { int count; bool regular; };
Result direct(const V& y) {
    int n=y.size();
    map<int,vector<Triple>> fibers;
    for(int i=0;i<n;i++) for(int j=i;j<n;j++) for(int k=j;k<n;k++)
        fibers[sum3(y[i],y[j],y[k])].push_back({i,j,k});
    map<tuple<int,int,int>,V> bins;
    bool ok=true;
    for(int i=0;i<n;i++) for(int j=0;j<i;j++) if((y[i]^y[j])==2) ok=false;
    int count=0;
    for(auto& [target,rows]:fibers) if(rows.size()>=4) {
        int pure=0,d=0;
        unsigned used=0;
        bool disjoint=true;
        for(auto [a,b,c]:rows) {
            pure+=a==c;
            if(a<b && b<c) {
                unsigned mask=(1u<<a)|(1u<<b)|(1u<<c);
                if(used&mask) disjoint=false;
                used|=mask; d++;
            }
        }
        if(!d) continue;
        int r=max(rank_mod(rows,1000000007),rank_mod(rows,1000000009));
        if(d==int(rows.size())) {
            if(r!=d) ok=false;
        } else if(!disjoint) ok=false;
        auto& earlier=bins[{int(rows.size()),d,pure}];
        for(int s:earlier) count+=s!=r;
        earlier.push_back(r);
    }
    return {count,ok};
}
int rooted(const V& y,bool use_ties,int& multi) {
    int n=y.size(),result=0;
    int size[2]={};
    for(int a:y) size[a&1]++;
    map<pair<int,int>,V> bins;
    for(int z=0;z<n;z++) {
        int good=0,total=0;
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) for(int k=j+1;k<n;k++)
            if(z!=i && z!=j && z!=k && sum3(y[i],y[j],y[k])==sum3(y[z],y[z],y[z])) {
                total++;
                good+=!(((y[z]^y[i])|(y[z]^y[j])|(y[z]^y[k]))&1);
            }
        multi+=total>1;
        auto& earlier=bins[{total,use_ties ? size[y[z]&1] : y[z]&1}];
        for(int s:earlier) result+=s!=good;
        earlier.push_back(good);
    }
    return result;
}
// Each fresh coordinate is an independent binary basis element.
V fixture(int type) {
    V y={4,8,16,28}; // monochromatic
    if(type==0 || type==1) {
        y.insert(y.end(),{32,64,129,227}); // mixed
        if(type==1) y.insert(y.end(),{257,513,1025,2049});
    } else if(type==2) {
        y.insert(y.end(),{32,64,100}); // second good through root 4
        y.insert(y.end(),{128,256,513,899});
    } else if(type==3) {
        y.insert(y.end(),{33,35,64,128,256,512}); // projected collision
    }
    if(type==4) y.insert(y.end(),{32,34,65,129,257,513,1025,2049});
    return y;
}
int main() {
    for(int t=0;t<5;t++) {
        V y=fixture(t);
        auto [count,ok]=direct(y);
        int multi=0,hit=rooted(y,true,multi),dummy=0;
        int no_tie=rooted(y,false,dummy);
        if(count!=V{8,16,12,0,24}[t] || (t<3 && (!ok || hit!=count)))
            throw logic_error("fixture mismatch");
        cout<<"fixture "<<t<<" direct "<<count<<" rooted "<<hit<<" by_color "<<no_tie<<" multi "<<multi<<endl;
    }
    mt19937 rng(8194);
    cout<<"k N trials regular positive ties_changed multi_samples\n";
    for(auto [k,N]:vector<pair<int,int>>{{16,1024},{24,4096},{31,8192},{32,16384}}) {
        int regular=0,positive=0,changed=0,many=0,trials=1000;
        for(int t=0;t<trials;t++) {
            V y;
            while(int(y.size())<k) {
                int v=rng()%N;
                if(find(y.begin(),y.end(),v)==y.end()) y.push_back(v);
            }
            auto [count,ok]=direct(y);
            if(!ok) continue;
            int multi=0,dummy=0;
            int hit=rooted(y,true,multi);
            if(hit!=count) throw logic_error("rank mismatch");
            regular++; positive+=count>0; many+=multi>0;
            changed+=hit!=rooted(y,false,dummy);
        }
        cout<<k<<" "<<N<<" "<<trials<<" "<<regular<<" "<<positive<<" "<<changed<<" "<<many<<endl;
    }
}
