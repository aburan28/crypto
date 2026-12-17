// Six formal letters, last translated to zero. Exact integral operations.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using Row=array<long long,6>;
using Family=vector<int>;
using Profile=array<int,3>;
vector<Row> rows;
map<Row,int> index_of;

Row sub(Row x,Row y,long long q=1) {
    for(int i=0;i<6;++i) x[i]-=q*y[i];
    return x;
}

// Triangular basis for the exact integer span. Pivot columns may be skipped.
struct Lattice {
    array<Row,5> basis{};
    void insert(Row x) {
        for(int i=0;i<5;++i) {
            auto& b=basis[i];
            while(x[i]) {
                b=sub(b,x,b[i]/x[i]);
                swap(b,x);
            }
        }
    }
    void impose(const Family& f) {
        for(int i:f) insert(sub(rows[i],rows[f.front()]));
    }
    bool contains(Row x) const {
        for(int i=0;i<5;++i) if(x[i]) {
            auto b=basis[i];
            if(!b[i] || x[i]%b[i]) return false;
            x=sub(x,b,x[i]/b[i]);
        }
        return true;
    }
    bool complete(const Family& f) const {
        for(int i=0;i<56;++i)
            if(!binary_search(f.begin(),f.end(),i) &&
               contains(sub(rows[i],rows[f.front()]))) return false;
        return true;
    }
    bool distinct() const {
        for(int i=0;i<6;++i) for(int j=0;j<i;++j) {
            Row r{}; r[i]=1; r[j]=-1;
            if(contains(r)) return false;
        }
        return true;
    }
    int dimension() const {
        int n=0;
        for(int i=0;i<5;++i) n+=basis[i][i]!=0;
        return n;
    }
    long long index() const {
        long long n=1;
        for(int i=0;i<5;++i) n*=basis[i][i];
        return abs(n);
    }
};

vector<array<int,56>> actions;
Family transform(const Family& f,const array<int,56>& a) {
    Family g;
    for(int i:f) g.push_back(a[i]);
    sort(g.begin(),g.end());
    return g;
}
bool minimal(const Family& f) {
    for(auto& a:actions) if(transform(f,a)<f) return false;
    return true;
}
map<Profile,array<vector<Family>,7>> groups;
int families=0,closed=0;

void extend(Family& f,Profile profile,int start) {
    for(int i=start;i<56;++i) {
        bool ok=true;
        for(int j:f) {
            int shared=0;
            for(int k=0;k<6;++k) shared+=min(rows[i][k],rows[j][k]);
            if(shared>=2) ok=false;
        }
        if(!ok) continue;
        f.push_back(i);
        Profile next=profile;
        ++next[*max_element(rows[i].begin(),rows[i].end())-1];
        ++families;
        Lattice l;
        l.impose(f);
        if(l.distinct() && l.complete(f)) {
            ++closed;
            groups[next][1+l.dimension()].push_back(f);
        }
        // A missing forced row might appear later. Never prune extensions.
        extend(f,next,i+1);
        f.pop_back();
    }
}

void print(const Family& f) {
    for(int i:f) {
        for(int k=0;k<6;++k) for(int j=0;j<rows[i][k];++j) cout<<k;
        cout<<" ";
    }
}

int main() {
    for(int i=0;i<6;++i) for(int j=i;j<6;++j) for(int k=j;k<6;++k) {
        Row r{}; ++r[i]; ++r[j]; ++r[k];
        index_of[r]=int(rows.size());
        rows.push_back(r);
    }
    array<int,6> p{0,1,2,3,4,5};
    do {
        array<int,56> action{};
        for(int i=0;i<56;++i) {
            Row r{};
            for(int j=0;j<6;++j) r[p[j]]=rows[i][j];
            action[i]=index_of.at(r);
        }
        actions.push_back(action);
    } while(next_permutation(p.begin(),p.end()));
    Family f;
    extend(f,{},0);
    cout<<families<<" families, "<<closed<<" individually closed\n";
    int pairs=0,hits=0;
    for(auto& entry:groups) {
        auto& by_rank=entry.second;
        for(int lo=1;lo<6;++lo) for(auto& a:by_rank[lo]) if(minimal(a)) {
            vector<array<int,56>> stabilizer;
            for(auto& act:actions) if(transform(a,act)==a) stabilizer.push_back(act);
            for(int hi=lo+1;hi<=6;++hi) for(auto& b:by_rank[hi]) {
                bool ok=true;
                for(int i:a) if(binary_search(b.begin(),b.end(),i)) ok=false;
                if(!ok) continue;
                for(auto& act:stabilizer) if(transform(b,act)<b) {ok=false;break;}
                if(!ok) continue;
                ++pairs;
                Lattice l;
                l.impose(a); l.impose(b);
                if(!l.distinct() || !l.complete(a) || !l.complete(b)) continue;
                ++hits;
                cout<<lo<<" "<<hi<<"  "; print(a);cout<<"| ";print(b);
                cout<<" dim "<<l.dimension()<<" index "<<l.index()<<"\n";
            }
        }
    }
    cout<<pairs<<" pair orbits, "<<hits<<" survivors\n";
}
