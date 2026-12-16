#define PARTITIONS
#include "search.cpp"
#include <map>
#include <numeric>
#include <set>
#include <sstream>
// Determinantal divisors of a triangular lattice basis.
long long minor_det(const Basis& l,int rows,int cols) {
    if(!rows) return 1;
    int i=__builtin_ctz(rows);
    long long d=0,sign=1;
    for(int m=cols;m;m&=m-1) {
        int j=__builtin_ctz(m);
        if(l.b[i][j]) d+=sign*l.b[i][j]*minor_det(l,rows^(1<<i),cols^(1<<j));
        sign=-sign;
    }
    return d;
}
string factors(const Basis& l) {
    long long g[7]={1};
    for(int r=1;r<64;++r) for(int c=1;c<64;++c) {
        int k=__builtin_popcount(r);
        if(k==__builtin_popcount(c)) g[k]=gcd(g[k],minor_det(l,r,c));
    }
    string type;
    for(int i=1;i<=6;++i) {
        long long d=i<=l.rank?g[i]/g[i-1]:0;
        if(d!=1) type+=(type.empty()?"":"x")+(d?"C"+to_string(d):"Z");
    }
    return type;
}
bool torsion_free(const Basis& l,Mask a,Mask b) {
    if(l.rank==6) return false;
    auto independent=[&](Row x) {
        Basis u=l;u.insert(x);return u.rank>l.rank;
    };
    for(int i=0;i<6;++i) for(int j=i+1;j<7;++j) {
        Row x{};x[i]=1;if(j<6) x[j]=-1;
        if(!independent(x)) return false;
    }
    for(auto f:{a,b}) for(Mask m=all^f;m;m&=m-1)
        if(!independent(delta[first(f)][first(m)])) return false;
    return true;
}
using Key=array<unsigned char,84>;
int dimension(Mask f){
    Basis b;b.impose(f);return 1+b.rank;
}
Profile profile(Mask f){
    Profile p{};
    for(;f;f&=f-1) ++p[kind[first(f)]];
    return p;
}
struct Explore {
    set<Key> seen;
    Mask a=0,b=0;
    int peak=0;
    void visit(const Basis& l){
        // Compute the whole partition from normal forms in the quotient.
        map<Row,int> bins;
        Key key{};
        Mask classes[84]{};
        for(int i=0;i<84;++i) {
            Row x=row[i];
            for(int j=0;j<6;++j) if(l.b[j][j]) {
                long long d=l.b[j][j],r=x[j]%abs(d);
                if(r<0) r+=abs(d);
                x=sub(x,l.b[j],(x[j]-r)/d);
            }
            int id=bins.emplace(x,i).first->second;
            key[i]=id;
            classes[id]|=bit(i);
        }
        if(!seen.insert(key).second) return;
        vector<int> reps;
        map<Profile,vector<int>> ranks;
        int count=0;
        for(int i=0;i<84;++i) if(classes[i]) {
            reps.push_back(i);
            auto& list=ranks[profile(classes[i])];
            int r=dimension(classes[i]);
            for(int s:list) count+=s!=r;
            list.push_back(r);
        }
        peak=max(peak,count);
        for(int i:reps) for(int j:reps) if(i<j) {
            Basis u=l;u.insert(delta[i][j]);
            if(u.distinct() && u.avoids(first(a),all^a) && u.avoids(first(b),all^b))
                visit(u);
        }
    }
};
int main(){
    init();
    string line;
    int id=0;
    while(getline(cin,line)){
        istringstream in(line);
        int x,y;in>>x>>y;
        Explore s;
        Mask* f=&s.a;
        for(string w;in>>w;) {
            if(w=="|") {f=&s.b;continue;}
            int i=find(word,word+84,w)-word;
            if(i==84) throw logic_error("unknown word");
            *f|=bit(i);
        }
        Basis l;l.impose(s.a);l.impose(s.b);
        s.visit(l);
        cout<<++id<<" "<<l.rank<<" "<<s.seen.size()<<" "<<s.peak<<" "<<factors(l)<<" "<<torsion_free(l,s.a,s.b)<<endl;
    }
}
