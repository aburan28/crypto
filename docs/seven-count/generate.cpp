#include <map>
#include <numeric>
#include <set>
#include <sstream>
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
Mask transform(Mask f,const Action& p){
    Mask g=0;
    for(;f;f&=f-1) g|=bit(p[first(f)]);
    return g;
}
vector<Action> actions;
Row row[84],delta[84][84];
string word[84];
int kind[84];
Row sub(Row x,const Row& y,long long q=1) {
    for(int i=0;i<6;++i) x[i]-=q*y[i];
    return x;
}
struct Basis {
    array<Row,6> b{};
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
    void impose(Mask f){
        int a=first(f);
        for(f&=f-1;f;f&=f-1) insert(delta[a][first(f)]);
    }
};
void init() {
    int ix[7][7][7]{},n=0;
    for(int i=0;i<7;++i) for(int j=i;j<7;++j) for(int k=j;k<7;++k) {
        ix[i][j][k]=n;
        for(int x:{i,j,k}) if(x<6) ++row[n][x];
        word[n]=to_string(i)+to_string(j)+to_string(k);
        kind[n]=(i==j)+(j==k);
        ++n;
    }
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
using Profile=array<int,3>;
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
    return type.empty()?"1":type;
}
int dimension(Mask f){
    Basis b;b.impose(f);return 1+b.rank;
}
Profile profile(Mask f){
    Profile p{};
    for(;f;f&=f-1) ++p[kind[first(f)]];
    return p;
}
Row reduce(Row x,const Basis& l,int first_col=0){
    for(int j=first_col;j<6;++j) if(l.b[j][j]){
        long long d=l.b[j][j],r=x[j]%abs(d);
        if(r<0) r+=abs(d);
        x=sub(x,l.b[j],(x[j]-r)/d);
    }
    return x;
}
void canonical(Basis& l){
    for(int j=5;j>=0;--j) if(l.b[j][j]) {
        if(l.b[j][j]<0) for(auto& x:l.b[j]) x=-x;
        l.b[j]=reduce(l.b[j],l,j+1);
    }
}
using Counts=array<long long,9>;
map<string,Counts> table;
struct Node {
    vector<int> children;
    Counts weight{};
    int mark=-1;
};
struct Inversion {
    Mask a=0,b=0;
    int valid=0,peak=0;
    map<array<Row,6>,int> index;
    vector<Node> nodes;
    vector<int> order;
    int visit(Basis l) {
        canonical(l);
        int id=int(nodes.size());
        auto it=index.emplace(l.b,id);
        if(!it.second) return it.first->second;
        nodes.emplace_back();
        map<Row,Mask> bins;
        for(int i=0;i<84;++i) bins[reduce(row[i],l)]|=bit(i);
        if(l.distinct() && bins.at(reduce(row[first(a)],l))==a &&
                           bins.at(reduce(row[first(b)],l))==b) {
            map<Profile,vector<int>> ranks;
            int count=0;
            for(auto& [p,f]:bins) {
                int r=dimension(f);
                auto& rs=ranks[profile(f)];
                for(int v:rs) count+=v!=r;
                rs.push_back(r);
            }
            if(count<1 || count>8) throw logic_error("multiplicity");
            ++valid;
            peak=max(peak,count);
            nodes[id].weight[count]=1;
        }
        // Include even those merges that invalidate the distinguished gap.
        set<Row> directions;
        for(auto i=bins.begin();i!=bins.end();++i) for(auto j=bins.begin();j!=i;++j) {
            Row x=reduce(sub(i->first,j->first),l);
            Row y=reduce(sub(j->first,i->first),l);
            if(!directions.insert(min(x,y)).second) continue;
            Basis child=l;child.insert(x);
            int to=visit(child);
            if(to==id) throw logic_error("loop");
            nodes[id].children.push_back(to);
        }
        order.push_back(id);
        return id;
    }
    void subtract(int i,int root) {
        auto& n=nodes[i];
        if(n.mark==root) return;
        n.mark=root;
        for(int j=1;j<=8;++j) n.weight[j]-=nodes[root].weight[j];
        for(int v:n.children) subtract(v,root);
    }
    void solve() {
        Basis l;l.impose(a);l.impose(b);
        visit(l);
        int stab=0;
        for(auto& p:actions) stab+=(transform(a,p)==a && transform(b,p)==b);
        for(auto it=order.rbegin();it!=order.rend();++it) {
            int i=*it;
            if(nodes[i].weight==Counts{}) continue;
            for(int v:nodes[i].children) subtract(v,i);
        }
        for(auto& [basis,i]:index) if(nodes[i].weight!=Counts{}) {
            Basis u;u.b=basis;
            for(int j=0;j<6;++j) u.rank+=basis[j][j]!=0;
            auto& c=table[factors(u)];
            for(int j=1;j<=8;++j) c[j]+=nodes[i].weight[j]*(5040/stab);
        }
    }
};
int main(){
    init();
    string line;
    int total=0,valid=0,patterns=0;
    while(getline(cin,line)){
        istringstream in(line);
        int id,rank,expected,peak,tf,x,y;
        string group;
        in>>id>>rank>>expected>>peak>>group>>tf>>x>>y;
        Inversion s;
        Mask* f=&s.a;
        for(string w;in>>w;) {
            if(w=="|") {f=&s.b;continue;}
            int i=find(word,word+84,w)-word;
            if(i==84) throw logic_error("word");
            *f|=bit(i);
        }
        s.solve();
        if(s.valid!=expected || s.peak!=peak || ++patterns!=id) throw logic_error("catalog");
        total+=s.nodes.size();
        valid+=s.valid;
    }
    cerr<<patterns<<" patterns "<<valid<<" valid "<<total<<" total\n";
    for(auto& [type,c]:table) if(c!=Counts{}) {
        cout<<type;
        for(int j=1;j<=8;++j) cout<<" "<<c[j];
        cout<<"\n";
    }
}
