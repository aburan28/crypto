// Directly group triples in K x (F_p^k/R). K cyclic, first letter fixed at 0.
#include "limits.hpp"
#include <array>
#include <iostream>
#include <numeric>
#include <tuple>
using namespace limits;
using Row=std::array<long long,10>;
struct Fiber {
    int d=0,r=0,c=0,rank=0;
    std::vector<Row> basis;
    void insert(int i,int j,int z) {
        c+=i==z;
        if(i==j || j==z) r++;
        else d++;
        Row x{};
        x[i]++; x[j]++; x[z]++;
        for(auto& b:basis) {
            int a=0;
            while(!b[a]) ++a;
            long long u=x[a];
            for(int t=0;t<10;t++) x[t]=(b[a]*x[t]-u*b[t])%1000003;
        }
        if(x!=Row{}) { basis.push_back(x); rank++; }
    }
};
struct Triple { int i,j,z,code; };
void direct(int k,int p,int n,int type,const Hist& expected) {
    int a=p==3 ? 3 : type/100,b=p==3 ? 3 : type/10%10;
    int t=p==3 ? type : (a+b-type%10)/2,m=a+b-t;
    if(m>k) return;
    V first(k),second(k);
    for(int i=0;i<a;i++) first[i]=1;
    for(int i=a-t;i<m;i++) second[i]=1;
    auto code=[&](V x) {
        int best=1000000;
        for(int u=0;u<p;u++) for(int v=0;v<p;v++) {
            int val=0;
            for(int i=0;i<k;i++) val=p*val+(x[i]+u*first[i]+v*second[i])%p;
            best=std::min(best,val);
        }
        return best;
    };
    V letters, y(k);
    std::vector<Triple> triples;
    for(int i=0;i<k;i++) {
        V e(k);
        e[i]++;
        letters.push_back(code(e));
        for(int j=i;j<k;j++) for(int z=j;z<k;z++) {
            V x=e;
            x[j]++; x[z]++;
            triples.push_back({i,j,z,code(x)});
        }
    }
    Hist found;
    auto loop=[&](auto& self,int pos)->void {
        if(pos<k) {
            for(int u=0;u<n;u++) {
                bool ok=true;
                for(int i=0;i<pos;i++) if(letters[i]==letters[pos] && y[i]==u) ok=false;
                y[pos]=u;
                if(ok) self(self,pos+1);
            }
            return;
        }
        std::map<int,Fiber> fibers;
        for(auto [i,j,z,key]:triples)
            fibers[n*key+(y[i]+y[j]+y[z])%n].insert(i,j,z);
        int gaps=0;
        std::map<std::tuple<int,int,int>,std::map<int,int>> bins;
        for(auto& item:fibers) {
            auto& f=item.second;
            if(!f.d || !f.r || f.d+f.r<4) continue;
            auto& ranks=bins[{f.d,f.r,f.c}];
            for(auto [r,num]:ranks) if(r!=f.rank) gaps+=num;
            ranks[f.rank]++;
        }
        if(gaps) found[gaps]++;
    };
    loop(loop,1);
    Hist want=expected;
    for(auto& item:want) item.second*=(p==3 ? 2 : 1)*power(std::gcd(n,p),k-3);
    if(found!=want) throw std::logic_error("direct count mismatch");
}

// Independently enumerate all private color tuples for the block sum test.
// For each eligible S, derive exact pattern and sum over all S.
void audit(int n,int m) {
    int h=n*m;
    auto add=[&](int x,int y){ return (x%n+y%n)%n+n*((x/n+y/n)%m); };
    auto twice=[&](int x){ return add(x,x); };
    int B=0,C=0,T=0;
    for(int i=0;i<h;i++) {
        B+=!twice(i);
        C+=!add(i,twice(i));
        T+=!twice(twice(i));
    }
    Group g{h,B,C,T/B};
    for(int l:{3,4}) for(bool zero:{false,true}) {
        std::map<V,Z> got,want;
        V tuple(l);
        auto loop=[&](auto& self,int i,int sum)->void {
            if(i<l) {
                for(int x=0;x<h;x++) { tuple[i]=x; self(self,i+1,add(sum,x)); }
                return;
            }
            for(int S=0;S<h;S++) if((S==0)==zero && twice(S)==sum) {
                std::map<int,int> index;
                V a{0,0};
                for(int x:tuple) {
                    if(!x) a[1]++;
                    else if(twice(x)!=S) a[0]++;
                    else {
                        if(!index.count(x)) { index[x]=int(a.size()); a.push_back(0); }
                        a[index[x]]++;
                    }
                }
                if(a.size()>2 || (zero && a[1])) got[a]++;
            }
        };
        loop(loop,0,0);
        patterns(l,-1,{0,0},[&](const V& a) {
            if(a.size()==2 && (!zero || !a[1])) return;
            Z w=0;
            for(int i=0;i<=a[0];i++) patterns(i,0,a,[&](const V& b) {
                w+=(i%2 ? -1 : 1)*choose(a[0],i)*g.assignments(zero,b,a[0]-i);
            });
            if(w) want[a]+=w;
        });
        if(want!=got) throw std::logic_error("block pattern mismatch");
    }
}
int main() {
    for(int p:{2,3}) for(int n:{2,3,4}) {
        int h=n/std::gcd(n,p);
        Group g{h,std::gcd(h,2),std::gcd(h,3),std::gcd(h/std::gcd(h,2),2)};
        for(int k=6;k<=(n==2 ? 10 : 8);k++) {
            auto tables=g.calculate(k,p);
            for(int type:(p==2 ? V{244,246,444,446,448} : V{0,1,2}))
                direct(k,p,n,type,tables[type]);
        }
        std::cout<<"matched p="<<p<<" K=C"<<n<<" through k="<<(n==2 ? 10 : 8)<<std::endl;
    }
    for(int n=1;n<=16;n++) for(int m=1;m<=16/n;m++) audit(n,m);
    std::cout<<"matched block patterns for all C_n x C_m of order <= 16\n";
}
