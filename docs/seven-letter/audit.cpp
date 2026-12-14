// Independent generation by isomorphism types, Smith tests with letter 0 fixed.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>
using namespace std;
using Point=array<long long,6>;
using Family=vector<int>;
using Pair=pair<Family,Family>;
using Profile=array<int,3>;
using Perm=array<int,7>;
using Triple=array<int,3>;
vector<Triple> words;
int idx[7][7][7],kind[84];
bool clash[84][84];
vector<array<int,84>> perms;
Point diff(int i,int j) {
    Point p{};
    for(int a:words[i]) if(a) ++p[a-1];
    for(int a:words[j]) if(a) --p[a-1];
    return p;
}
struct Quotient {
    Point mod{};
    array<Point,7> letters{};
    int rank=0;
    Quotient(const Family& a,const Family& b={},const vector<Point>& extra={}) {
        vector<Point> m=extra;
        for(auto f:{&a,&b}) for(size_t i=1;i<f->size();++i) m.push_back(diff((*f)[i],f->front()));
        for(int i=1;i<7;++i) letters[i][i-1]=1;
        int n=int(m.size());
        for(int t=0;t<6 && t<n;++t) {
            // Clear one pivot. If it fails to divide a remaining entry,
            // expose that entry in its row and continue Euclidean reduction.
            while(true) {
                int r=-1,c=-1;
                for(int i=t;i<n;++i) for(int j=t;j<6;++j)
                    if(m[i][j] && (r<0 || abs(m[i][j])<abs(m[r][c]))) {r=i;c=j;}
                if(r<0) return;
                swap(m[t],m[r]);
                for(auto& row:m) swap(row[t],row[c]);
                for(auto& p:letters) swap(p[t],p[c]);
                long long d=m[t][t];
                bool retry=false;
                for(int i=t+1;i<n;++i) if(m[i][t]) {
                    auto q=m[i][t]/d;
                    for(int j=t;j<6;++j) m[i][j]-=q*m[t][j];
                    retry|=m[i][t]!=0;
                }
                for(int j=t+1;j<6;++j) if(m[t][j]) {
                    auto q=m[t][j]/d;
                    for(auto& row:m) row[j]-=q*row[t];
                    for(auto& p:letters) p[j]-=q*p[t];
                    retry|=m[t][j]!=0;
                }
                if(retry) continue;
                for(int i=t+1;i<n && !retry;++i) for(int j=t+1;j<6;++j)
                    if(m[i][j]%d) {
                        for(int h=t;h<6;++h) m[t][h]+=m[i][h];
                        retry=true;
                        break;
                    }
                if(!retry) {mod[t]=abs(d);++rank;break;}
            }
        }
    }
    Point reduce(Point p) const {
        for(int j=0;j<6;++j) if(mod[j]) p[j]=(p[j]%mod[j]+mod[j])%mod[j];
        return p;
    }
    Point sum(int i) const {
        auto [x,y,z]=words[i];
        Point p{};
        for(int j=0;j<6;++j) p[j]=letters[x][j]+letters[y][j]+letters[z][j];
        return reduce(p);
    }
    bool distinct() const {
        for(int i=0;i<7;++i) for(int j=0;j<i;++j)
            if(reduce(letters[i])==reduce(letters[j])) return false;
        return true;
    }
    bool full(const Family& f) const {
        auto s=sum(f.front());
        int count=0;
        for(int i=0;i<84;++i) count+=s==sum(i);
        return count==int(f.size());
    }
};
void init(){
    for(int i=0;i<7;++i) for(int j=i;j<7;++j) for(int k=j;k<7;++k) {
        int n=words.size();
        idx[i][j][k]=n;
        words.push_back({i,j,k});
        kind[n]=(i==j)+(j==k);
    }
    for(int i=0;i<84;++i) for(int j=0;j<84;++j) {
        vector<int> shared;
        set_intersection(words[i].begin(),words[i].end(),words[j].begin(),words[j].end(),back_inserter(shared));
        clash[i][j]=shared.size()>=2;
    }
    Perm p={0,1,2,3,4,5,6};
    do {
        array<int,84> action{};
        for(int i=0;i<84;++i) {
            Triple w=words[i];
            for(int& v:w) v=p[v];
            sort(w.begin(),w.end());
            action[i]=idx[w[0]][w[1]][w[2]];
        }
        perms.push_back(action);
    } while(next_permutation(p.begin(),p.end()));
}
Family image(const Family& f,const array<int,84>& p) {
    Family r;
    for(int i:f) r.push_back(p[i]);
    sort(r.begin(),r.end());
    return r;
}
// Sort vertices by their counts of simple, double and pure appearances.
// Try all orders among ties. The resulting minimum identifies the orbit.
Family normal(const Family& f) {
    Perm score{},p={0,1,2,3,4,5,6};
    for(int i:f) {
        Perm count{};
        for(int x:words[i]) ++count[x];
        for(int j=0;j<7;++j) if(count[j]) score[j]+=1<<(5*(count[j]-1));
    }
    sort(p.begin(),p.end(),[&](int i,int j){return make_pair(score[i],i)<make_pair(score[j],j);});
    Family best;
    auto order=[&](auto& self,int i)->void {
        if(i==7) {
            Perm inv{};
            for(int j=0;j<7;++j) inv[p[j]]=j;
            Family out;
            for(int v:f) {
                auto w=words[v];
                for(int& x:w) x=inv[x];
                sort(w.begin(),w.end());
                out.push_back(idx[w[0]][w[1]][w[2]]);
            }
            sort(out.begin(),out.end());
            if(best.empty() || out<best) best=out;
            return;
        }
        int j=i+1;
        while(j<7 && score[p[i]]==score[p[j]]) ++j;
        do self(self,j); while(next_permutation(p.begin()+i,p.begin()+j));
    };
    order(order,0);
    return best;
}
bool compatible(int x,const Family& f){
    for(int y:f) if(clash[x][y]) return false;
    return true;
}
set<Pair> hits;
Pair standard(const Family& a,const Family& b) {
    Pair best;
    for(auto& p:perms) {
        Family x=image(a,p);
        if(!best.first.empty() && x>best.first) continue;
        Family y=image(b,p);
        for(int& i:y) i+=84*(2-kind[i]);
        sort(y.begin(),y.end());
        if(best.first.empty() || make_pair(x,y)<best) best={x,y};
    }
    for(int& i:best.second) i%=84;
    sort(best.second.begin(),best.second.end());
    return best;
}
long long tests=0,lower=0,states=0;
void higher(const Family& a,int rank,Family& b,Profile left,int last) {
    if(b.size()==a.size()) {
        if(Quotient(b).rank>rank) hits.insert(standard(a,b));
        return;
    }
    int k=2;
    while(!left[k]) --k;
    --left[k];
    for(int i=last;i>=0;--i) if(kind[i]==k && compatible(i,b) &&
            !binary_search(a.begin(),a.end(),i)) {
        b.push_back(i);
        bool ok=true;
        if(b.size()>1) {
            ++tests;
            Quotient q(a,b);
            ok=q.distinct() && q.full(a) && (b.size()<a.size() || q.full(b));
        }
        if(ok) higher(a,rank,b,left,left[k]?i-1:83);
        b.pop_back();
    }
}
void enumerate(){
    set<Family> level{Family{}};
    while(!level.empty()) {
        set<Family> next;
        for(auto& a:level) {
            ++states;
            Quotient q(a);
            if(!q.distinct()) continue;
            Profile counts{};
            for(int x:a) ++counts[kind[x]];
            if(counts[2]>3) continue;
            if(int(a.size())>q.rank+1 && q.rank<6 && q.full(a)) {
                ++lower;
                Family b;higher(a,q.rank,b,counts,83);
            }
            for(int i=0;i<84;++i) if(compatible(i,a)) {
                Family f=a;f.push_back(i);
                next.insert(normal(f));
            }
        }
        level.swap(next);
        cerr<<states<<" "<<lower<<" "<<tests<<" "<<hits.size()<<"\n";
    }
}
void print(const Family& f){
    for(int i:f) {
        cout<<" ";
        for(int x:words[i]) cout<<x;
    }
}
#ifndef REFINE
int main(){
    init();enumerate();
    for(auto& [a,b]:hits) {
        cout<<Quotient(a).rank+1<<" "<<Quotient(b).rank+1;
        print(a);cout<<" |";print(b);cout<<"\n";
    }
}
#endif
