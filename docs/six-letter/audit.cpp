// Independent audit via conflict masks, entire family orbits and Smith form.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_set>
#include <vector>
using namespace std;
using Mask=unsigned long long;
using Point=array<long long,5>;
using Action=array<int,56>;
struct Triple {int a,b,c;};
Triple words[56];
Mask conflicts[56];
vector<Action> actions;
int first(Mask m) {return __builtin_ctzll(m);}
Mask bit(int i) {return 1ULL<<i;}
Mask move_set(Mask m,const Action& act) {
    Mask out=0;
    for(;m;m&=m-1) out|=bit(act[first(m)]);
    return out;
}
// Families of equal size are compared by the least triple in the difference.
bool before(Mask a,Mask b) {return a!=b && (a&bit(first(a^b)));}
struct Quotient {
    Point mod{};
    array<Point,6> letters{};
    int rank=0;
    Quotient(Mask a,Mask b=0) {
        // Translate the first letter to zero.
        vector<Point> m;
        for(Mask f:{a,b}) if(f) {
            auto [x,y,z]=words[first(f)];
            for(f&=f-1;f;f&=f-1) {
                auto [i,j,k]=words[first(f)];
                Point r{};
                for(int v:{i,j,k}) if(v) ++r[v-1];
                for(int v:{x,y,z}) if(v) --r[v-1];
                m.push_back(r);
            }
        }
        for(int i=1;i<6;++i) letters[i][i-1]=1;
        int n=int(m.size());
        for(int t=0;t<5 && t<n;++t) {
            // Clear one pivot. If it fails to divide a remaining entry,
            // expose that entry in its row and continue Euclidean reduction.
            while(true) {
                int r=-1,c=-1;
                for(int i=t;i<n;++i) for(int j=t;j<5;++j)
                    if(m[i][j] && (r<0 || abs(m[i][j])<abs(m[r][c]))) {r=i;c=j;}
                if(r<0) return;
                swap(m[t],m[r]);
                for(auto& row:m) swap(row[t],row[c]);
                for(auto& p:letters) swap(p[t],p[c]);
                long long d=m[t][t];
                bool retry=false;
                for(int i=t+1;i<n;++i) if(m[i][t]) {
                    auto q=m[i][t]/d;
                    for(int j=t;j<5;++j) m[i][j]-=q*m[t][j];
                    retry|=m[i][t]!=0;
                }
                for(int j=t+1;j<5;++j) if(m[t][j]) {
                    auto q=m[t][j]/d;
                    for(auto& row:m) row[j]-=q*row[t];
                    for(auto& p:letters) p[j]-=q*p[t];
                    retry|=m[t][j]!=0;
                }
                if(retry) continue;
                for(int i=t+1;i<n && !retry;++i) for(int j=t+1;j<5;++j)
                    if(m[i][j]%d) {
                        for(int h=t;h<5;++h) m[t][h]+=m[i][h];
                        retry=true;
                        break;
                    }
                if(!retry) {mod[t]=abs(d);++rank;break;}
            }
        }
    }
    Point reduce(Point p) const {
        for(int j=0;j<5;++j) if(mod[j]) p[j]=(p[j]%mod[j]+mod[j])%mod[j];
        return p;
    }
    Point sum(int i) const {
        auto [x,y,z]=words[i];
        Point p{};
        for(int j=0;j<5;++j) p[j]=letters[x][j]+letters[y][j]+letters[z][j];
        return reduce(p);
    }
    bool valid(Mask a,Mask b=0) const {
        for(int i=1;i<6;++i) for(int j=0;j<i;++j)
            if(reduce(letters[i])==reduce(letters[j])) return false;
        for(Mask f:{a,b}) if(f) {
            Point target=sum(first(f));
            for(int i=0;i<56;++i) if((sum(i)==target)!=bool(f&bit(i))) return false;
        }
        return true;
    }
};
struct Pool {
    vector<Mask> reps[7],all[7];
};
map<int,Pool> pools;
unordered_set<Mask> seen;
long long total=0,closed=0,tried=0;
void visit(Mask f,Mask available,int profile) {
    if(f) {
        ++total;
        if(!seen.count(f)) {
            vector<Mask> orbit;
            Mask rep=f;
            for(const auto& act:actions) {
                Mask g=move_set(f,act);
                if(seen.insert(g).second) orbit.push_back(g);
                if(before(g,rep)) rep=g;
            }
            Quotient q(f);
            if(q.valid(f)) {
                closed+=orbit.size();
                int r=q.rank+1;
                auto& group=pools[profile];
                group.reps[r].push_back(rep);
                group.all[r].insert(group.all[r].end(),orbit.begin(),orbit.end());
            }
        }
    }
    while(available) {
        int i=first(available);
        available&=available-1;
        auto [a,b,c]=words[i];
        visit(f|bit(i),available&~conflicts[i],profile+(a==c?10000:a==b||b==c?100:1));
    }
}
void print(Mask f) {
    for(;f;f&=f-1) {
        auto [i,j,k]=words[first(f)];
        cout<<i<<j<<k<<" ";
    }
}
void show(Point p,Point mod) {
    cout<<"(";
    bool start=true;
    for(int i=0;i<5;++i) if(mod[i]!=1) {
        if(!start) cout<<",";
        cout<<p[i];
        start=false;
    }
    cout<<") ";
}
void conditions(const Quotient& u,Mask a,Mask b) {
    vector<Point> forbidden;
    auto forbid=[&](Point x,Point y) {
        for(int i=0;i<5;++i) x[i]-=y[i];
        forbidden.push_back(u.reduce(x));
    };
    for(int i=0;i<6;++i) for(int j=0;j<i;++j) forbid(u.letters[i],u.letters[j]);
    for(Mask f:{a,b}) for(int i=0;i<56;++i)
        if(!(bit(i)&f)) forbid(u.sum(i),u.sum(first(f)));
    if(u.rank==4) {
        if(u.mod[2]!=1) throw logic_error("unexpected torsion");
        bool essential=false;
        long long bound=0;
        for(auto v:forbidden) {
            if(!v[4] && !v[3]) throw logic_error("zero forbidden");
            if(!v[4] && v[3]) essential=true;
            bound=max(bound,abs(v[4]));
        }
        if(u.mod[3]>1 && !essential) throw logic_error("torsion test");
        cout<<" bound "<<bound<<" allowed";
        for(int m=1;m<=bound;++m) for(int t=0;t<u.mod[3];++t) {
            bool good=true;
            for(auto v:forbidden) if(v[4]%m==0 && (v[3]+v[4]/m*t)%u.mod[3]==0) good=false;
            if(good) cout<<" ("<<m<<","<<t<<")";
        }
    } else {
        // Test every cyclic kernel, as every nonzero kernel contains one.
        int order=1;
        for(auto d:u.mod) order*=d;
        for(int code=1;code<order;++code) {
            Point x{};
            int z=code;
            for(int i=0;i<5;++i) {x[i]=z%u.mod[i];z/=u.mod[i];}
            bool good=true;
            Point y=x;
            while(y!=Point{}) {
                if(find(forbidden.begin(),forbidden.end(),y)!=forbidden.end()) good=false;
                for(int j=0;j<5;++j) y[j]=(y[j]+x[j])%u.mod[j];
            }
            if(good) cout<<" kernel ("<<x[2]<<","<<x[3]<<","<<x[4]<<")";
        }
    }
}
int main() {
    int index[6][6][6]{},n=0;
    Mask pairs[36]{};
    for(int i=0;i<6;++i) for(int j=i;j<6;++j) for(int k=j;k<6;++k) {
        words[n]={i,j,k};
        index[i][j][k]=n;
        for(int p:{6*i+j,6*j+k,6*i+k}) pairs[p]|=bit(n);
        ++n;
    }
    for(Mask m:pairs) for(Mask f=m;f;f&=f-1) conflicts[first(f)]|=m;
    array<int,6> p={0,1,2,3,4,5};
    do {
        Action act{};
        for(int i=0;i<56;++i) {
            auto [a,b,c]=words[i];
            array<int,3> w={p[a],p[b],p[c]};
            sort(w.begin(),w.end());
            act[i]=index[w[0]][w[1]][w[2]];
        }
        actions.push_back(act);
    } while(next_permutation(p.begin(),p.end()));
    visit(0,bit(56)-1,0);
    cout<<total<<" families, "<<closed<<" individually closed\n";
    int id=0;
    for(auto& [profile,pool]:pools) for(int lo=1;lo<6;++lo) for(Mask a:pool.reps[lo]) {
        set<Mask> found;
        for(int hi=lo+1;hi<=6;++hi) for(Mask b:pool.all[hi]) if(!(a&b)) {
            ++tried;
            Quotient q(a,b);
            if(!q.valid(a,b)) continue;
            Mask best=b;
            for(auto& act:actions) if(move_set(a,act)==a) {
                Mask g=move_set(b,act);
                if(before(g,best)) best=g;
            }
            if(!found.insert(best).second) continue;
            Quotient u(a,best);
            if(!u.valid(a,best)) throw logic_error("bad representative");
            cout<<lo<<" "<<hi<<"  "; print(a);cout<<"| ";print(best);
            long long order=1;
            for(auto x:u.mod) order*=x;
            cout<<" dim "<<u.rank<<" index "<<order<<"\n";
            cout<<"case "<<++id<<" group ";
            show(u.mod,u.mod);
            cout<<"letters ";
            for(auto x:u.letters) show(u.reduce(x),u.mod);
            cout<<"targets ";
            show(u.sum(first(a)),u.mod);show(u.sum(first(best)),u.mod);
            auto free_only=u;
            for(auto& x:free_only.mod) if(x) x=1;
            int stabilizer=0;
            for(auto& act:actions) if(move_set(a,act)==a && move_set(best,act)==best) ++stabilizer;
            cout<<"stabilizer "<<stabilizer<<" ";
            cout<<"integer "<<free_only.valid(a,best);
            conditions(u,a,best);
            if(!order) {
                if(u.rank!=4) throw logic_error("free rank");
                int d=2;
                u.mod[4]=d;
                while(!u.valid(a,best)) u.mod[4]=++d;
                cout<<" reduce "<<d;
            }
            cout<<"\n";
        }
    }
    cout<<tried<<" pairs before stabilizers, "<<id<<" survivors\n";
}
