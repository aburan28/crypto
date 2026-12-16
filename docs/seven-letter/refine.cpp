#define REFINE
#include "audit.cpp"
using Partition=vector<Family>;
int row_rank(const Family& f){
    array<array<long long,7>,7> basis{};
    int r=0;
    for(int i:f) {
        array<long long,7> x{};
        for(int v:words[i]) ++x[v];
        for(int j=0;j<7;++j) if(x[j]){
            auto& y=basis[j];
            if(!y[j]) {y=x;++r;break;}
            long long v=x[j];
            for(int k=j;k<7;++k) x[k]=(x[k]*y[j]-v*y[k])%2147483647;
        }
    }
    return r;
}
string group(const Point& mod) {
    string out;
    for(auto d:mod) if(d!=1) out+=(out.empty()?"":"x")+(d?"C"+to_string(d):"Z");
    return out;
}
void show(const Point& x,const Point& mod) {
    cerr<<" (";
    bool sep=false;
    for(int i=0;i<6;++i) if(mod[i]!=1) {
        if(sep) cerr<<",";
        cerr<<x[i];sep=true;
    }
    cerr<<")";
}
struct Check {
    Family a,b;
    int id=0,peak=0;
    int zpeak=0;
    array<long long,7> witness{};
    set<Partition> seen;
    vector<Point> extra;
    // Preserve all sum inequalities after projecting away torsion.
    void record(const Quotient& q,const map<Point,Family>& bins,int count) {
        set<Point> projected;
        for(auto& entry:bins) {
            auto p=entry.first;
            for(int i=0;i<q.rank;++i) p[i]=0;
            if(!projected.insert(p).second) return;
        }
        for(long long base=1;;++base) {
            for(int i=0;i<7;++i) {
                witness[i]=0;
                for(int j=q.rank;j<6;++j) witness[i]=witness[i]*base+q.letters[i][j];
            }
            set<long long> sums;
            for(auto [i,j,k]:words) sums.insert(witness[i]+witness[j]+witness[k]);
            if(sums.size()==bins.size()) break;
        }
        zpeak=count;
    }
    void visit(const Quotient& q){
        map<Point,Family> bins;
        for(int i=83;i>=0;--i) bins[q.sum(i)].push_back(i);
        Partition part;
        for(auto& [p,f]:bins) part.push_back(f);
        sort(part.begin(),part.end());
        if(!seen.insert(part).second) return;
        map<Profile,vector<pair<int,int>>> profiles;
        vector<pair<int,int>> gaps;
        for(auto& f:part){
            if(f.size()<3) continue;
            Profile pr{};
            for(int i:f) ++pr[kind[i]];
            int r=row_rank(f);
            for(auto [s,j]:profiles[pr]) if(r!=s)
                gaps.emplace_back(r<s?f[0]:j,r<s?j:f[0]);
            profiles[pr].emplace_back(r,f[0]);
        }
        peak=max(peak,int(gaps.size()));
        if(int(gaps.size())>zpeak && q.rank<6) record(q,bins,int(gaps.size()));
        if(gaps.size()>=8) {
            cerr<<"peak "<<id<<" "<<group(q.mod);
            for(auto x:q.letters) show(q.reduce(x),q.mod);
            cerr<<" targets";
            for(auto [x,y]:gaps) {show(q.sum(x),q.mod);show(q.sum(y),q.mod);}
            cerr<<"\n";
        }
        // Opposite or equal differences in the current quotient give the same child.
        set<Point> directions;
        for(auto i=bins.begin();i!=bins.end();++i) for(auto j=bins.begin();j!=i;++j) {
            Point d{},neg{};
            for(int k=0;k<6;++k) {
                d[k]=i->first[k]-j->first[k];neg[k]=-d[k];
            }
            if(!directions.insert(min(q.reduce(d),q.reduce(neg))).second) continue;
            extra.push_back(diff(i->second.front(),j->second.front()));
            Quotient u(a,b,extra);
            if(u.distinct() && u.full(a) && u.full(b)) visit(u);
            extra.pop_back();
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
        Check s;s.id=++id;
        Family* f=&s.a;
        for(string w;in>>w;) {
            if(w=="|") {f=&s.b;continue;}
            f->push_back(idx[w[0]-'0'][w[1]-'0'][w[2]-'0']);
        }
        Quotient q(s.a,s.b);
        if(!q.distinct() || !q.full(s.a) || !q.full(s.b) ||
           x!=row_rank(s.a) || y!=row_rank(s.b)) throw logic_error("input");
        auto free=q;
        for(auto& v:free.mod) if(v) v=1;
        bool tf=free.distinct() && free.full(s.a) && free.full(s.b);
        s.visit(q);
        if(tf!=(s.zpeak>0)) throw logic_error("projection");
        if(tf) {
            cerr<<"integer "<<id<<" "<<s.zpeak;
            for(auto x:s.witness) cerr<<" "<<x;
            cerr<<"\n";
        }
        cout<<id<<" "<<q.rank<<" "<<s.seen.size()<<" "<<s.peak<<" "<<group(q.mod)<<" "<<tf<<endl;
    }
}
