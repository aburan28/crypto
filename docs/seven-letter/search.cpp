#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Mask=__uint128_t;
using Row=array<long long,6>;
using Action=array<int,84>;
Mask bit(int i){return Mask(1)<<i;}
int first(Mask f){return (unsigned long long)f?__builtin_ctzll(f):64+__builtin_ctzll(f>>64);}
bool before(Mask f,Mask g){return f!=g && (f&bit(first(f^g)));}
Mask transform(Mask f,const Action& p){
    Mask g=0;
    for(;f;f&=f-1) g|=bit(p[first(f)]);
    return g;
}
constexpr Mask all=(Mask(1)<<84)-1;
vector<Action> actions;
Row row[84],delta[84][84];
string word[84];
Mask conflict[84],shape[3];
int kind[84];
// Within a high family order pure rows first, then doubles, then distinct.
bool earlier(Mask a,Mask b){
    for(int i=2;i>=0;--i) if((a^b)&shape[i]) return before(a&shape[i],b&shape[i]);
    return false;
}
Row sub(Row x,const Row& y,long long q=1) {
    for(int i=0;i<6;++i) x[i]-=q*y[i];
    return x;
}
struct Basis {
    Row b[6]{};
    int rank=0;
    void insert(Row x) {
        for(int i=0;i<6;++i) if(x[i]) {
            if(!b[i][i]) {b[i]=x;++rank;return;}
            while(x[i]) {
                b[i]=sub(b[i],x,b[i][i]/x[i]);
                swap(b[i],x);
            }
        }
    }
    bool has(Row x) const {
        for(int i=0;i<6;++i) if(x[i]) {
            if(!b[i][i] || x[i]%b[i][i]) return false;
            x=sub(x,b[i],x[i]/b[i][i]);
        }
        return true;
    }
    bool distinct() const {
        if(rank==6) {
            long long n=1;
            for(int i=0;i<6;++i) n*=b[i][i];
            if(abs(n)<7) return false;
        }
        for(int i=0;i<6;++i) for(int j=i+1;j<7;++j) {
            Row r{};r[i]=1;if(j<6) r[j]=-1;
            if(has(r)) return false;
        }
        return true;
    }
    bool avoids(int a,Mask excluded) const {
        for(;excluded;excluded&=excluded-1)
            if(has(delta[a][first(excluded)])) return false;
        return true;
    }
    void impose(Mask f){
        int a=first(f);
        for(f&=f-1;f;f&=f-1) insert(delta[a][first(f)]);
    }
};
void init() {
    int ix[7][7][7]{},n=0;
    Mask pairs[49]{};
    for(int i=0;i<7;++i) for(int j=i;j<7;++j) for(int k=j;k<7;++k) {
        ix[i][j][k]=n;
        for(int x:{i,j,k}) if(x<6) ++row[n][x];
        word[n]=to_string(i)+to_string(j)+to_string(k);
        kind[n]=(i==j)+(j==k);
        shape[kind[n]]|=bit(n);
        for(int v:{i*7+j,i*7+k,j*7+k}) pairs[v]|=bit(n);
        ++n;
    }
    for(Mask p:pairs) for(Mask f=p;f;f&=f-1) conflict[first(f)]|=p;
    for(int i=0;i<84;++i) for(int j=0;j<84;++j) delta[i][j]=sub(row[i],row[j]);
    string p="0123456";
    do {
        Action act{};
        for(int i=0;i<84;++i) {
            string w=word[i];
            for(char& c:w) c=p[c-'0'];
            sort(w.begin(),w.end());
            act[i]=ix[w[0]-'0'][w[1]-'0'][w[2]-'0'];
        }
        actions.push_back(act);
    } while(next_permutation(p.begin(),p.end()));
}
void print(Mask f){
    for(;f;f&=f-1) cout<<" "<<word[first(f)];
}
using Profile=array<int,3>;
struct Candidate {Mask low;Basis l;Profile counts;};
vector<Candidate> lows;
long long nodes=0;
void lower(Mask f,Mask avail,Profile cnt,Basis l,int size) {
    if(f) {
        if(!l.distinct()) return;
        for(auto& p:actions) if(before(transform(f,p),f)) return;
        ++nodes;
        // Forced omissions may still be added only if present in avail.
        if(!l.avoids(first(f),all&~(f|avail))) return;
        if(size>l.rank+1 && l.rank<6 && cnt[2]<=3 && l.avoids(first(f),avail))
            lows.push_back({f,l,cnt});
    }
    while(avail) {
        int i=first(avail);
        avail&=avail-1;
        Basis next=l;
        if(f) next.insert(delta[first(f)][i]);
        auto c=cnt;++c[kind[i]];
        lower(f|bit(i),avail&~conflict[i],c,next,size+1);
    }
}
struct Search {
    Mask a;
    int lowrank;
    vector<const Action*> stab;
    long long attempts=0;
    void high(Mask h,Mask avail,Profile cnt,const Basis& l,int anchor) {
        int k=2;
        while(k>=0 && !cnt[k]) --k;
        if(k<0) {
            if(!l.avoids(anchor,all^h)) return;
            Basis u;u.impose(h);
            if(u.rank<=lowrank) return;
            for(auto p:stab) if(earlier(transform(h,*p),h)) return;
            cout<<lowrank+1<<" "<<u.rank+1;
            print(a);cout<<" |";print(h);cout<<"\n";
            return;
        }
        --cnt[k];
        Mask options=avail&shape[k];
        while(options) {
            int i=first(options);
            options&=options-1;
            avail^=bit(i);
            Mask next=avail&~conflict[i];
            // Start with the smallest possible anchor in its stabilizer orbit.
            if(!h) {
                bool ok=true;
                for(auto p:stab) if((*p)[i]<i) ok=false;
                if(!ok) continue;
                high(bit(i),next,cnt,l,i);
                continue;
            }
            ++attempts;
            Basis b=l;b.insert(delta[anchor][i]);
            if(!b.distinct() || !b.avoids(first(a),all^a)) continue;
            high(h|bit(i),next,cnt,b,anchor);
        }
    }
    void run(const Candidate& c){
        a=c.low;lowrank=c.l.rank;
        for(auto& p:actions) if(transform(a,p)==a) stab.push_back(&p);
        high(0,all^a,c.counts,c.l,0);
    }
};
#ifndef PARTITIONS
int main(){
    init();
    lower(0,all,{},Basis{},0);
    cerr<<nodes<<" prefixes "<<lows.size()<<" lower\n";
    long long total=0;
    for(size_t i=0;i<lows.size();++i) {
        Search s;s.run(lows[i]);
        total+=s.attempts;
    }
    cerr<<total<<" joint insertions\n";
}
#endif
