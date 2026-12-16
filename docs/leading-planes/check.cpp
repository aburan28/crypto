// Independent oracle and local rules for leading triple gaps.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <tuple>
#include <vector>
using namespace std;

using V = vector<int>;
constexpr int width = 16;
constexpr long long prime = 2147483647; // 3^16 < prime
using Row = array<long long,width>;

struct Fiber {
    Row basis[width]{};
    int distinct=0, repeated=0, pure=0, rank=0;

    void add(int i,int j,int l) {
        pure += i==l;
        if (i==j || j==l) repeated++;
        else distinct++;
        Row x{};
        x[i]++; x[j]++; x[l]++;
        for (int a=0; a<width; a++) if (x[a]) {
            auto& b=basis[a];
            if (!b[a]) { b=x; rank++; return; }
            long long v=x[a];
            for (int t=a; t<width; t++)
                x[t]=(x[t]*b[a]-b[t]*v)%prime;
        }
    }
};

// K = C_n x C_q. Row reduction modulo R uses two private pivots.
struct Case {
    int type,n,q;
    V y;
    int size() const { return n*q; }
    int sum(int x,int z) const { return (x%n+z%n)%n+n*((x/n+z/n)%q); }
    int mul(int a,int x) const {
        return (a*(x%n)%n+n)%n+n*((a*(x/n)%q+q)%q);
    }
    int sub(int x,int z) const { return sum(x,mul(-1,z)); }

    int oracle() const {
        int p=type<3 ? 3 : 2;
        int a=p==3 ? 3 : type/100, b=p==3 ? 3 : type/10%10;
        int t=p==3 ? type : (a+b-type%10)/2;
        int m=a+b-t, k=y.size();
        if (k>width || k<m) throw logic_error("size");
        V col;
        for (int i=0; i<k; i++) {
            int code=0;
            for (int j=0; j<k; j++)
                code=code*p+(p+(i==j)-(i==0 && j<a)-(i==m-1 && a-t<=j && j<m))%p;
            for (int j=0; j<i; j++) if (col[j]==code && y[j]==y[i]) return -1;
            col.push_back(code);
        }
        map<pair<int,int>,Fiber> fibers;
        for (int i=0; i<k; i++) for (int j=i; j<k; j++) for (int l=j; l<k; l++) {
            int code=col[i]^col[j]^col[l];
            if (p==3) {
                code=0;
                for (int u=1; u<=col[i] || u<=col[j] || u<=col[l]; u*=3)
                    code+=u*((col[i]/u+col[j]/u+col[l]/u)%3);
            }
            fibers[{code,sum(y[i],sum(y[j],y[l]))}].add(i,j,l);
        }
        map<tuple<int,int,int>,map<int,int>> bins;
        int gaps=0;
        for (auto& entry:fibers) {
            auto& f=entry.second;
            auto& ranks=bins[{f.distinct,f.repeated,f.pure}];
            for (auto [r,count]:ranks) if (r!=f.rank) gaps+=count;
            ranks[f.rank]++;
        }
        return gaps;
    }

    int predict() const {
        V c, N(size());
        for (int v:y) { c.push_back(mul(type<3 ? 3 : 2,v)); N[c.back()]++; }
        auto total=[&](int start,int len) {
            int s=0;
            for (int i=start; i<start+len; i++) s=sum(s,y[i]);
            return s;
        };
        auto mono=[&](int start,int len,int color) {
            return count(c.begin()+start,c.begin()+start+len,color)==len;
        };
        if (type<3) {
            int b=3-type;
            if (type==2 && y[0]==y[3]) return -1;
            for (int i:{0,b}) {
                int u=total(i,3),v=total(b-i,3);
                if (u!=v && mono(i,3,u) && !mono(b-i,3,v) && N[u]==N[v]
                    && (type!=2 || mul(2,sub(u,v))==0)) return 1;
            }
            return 0;
        }
        if (type==222 || type==224) {
            if (y[0]==y[1] || (type==222 ? y[2]==y[0] || y[2]==y[1] : y[2]==y[3]))
                return -1;
            return 0;
        }
        if (type==244) {
            if (y[0]==y[1]) return -1;
            for (int a:{0,1}) {
                int t=sub(y[1-a],y[a]), u=sub(total(2,3),mul(3,y[a]));
                auto num=[&](int v){ return N[sum(c[a],v)]; };
                int s=sum(c[a],t);
                if (!u && mono(2,3,c[a]))
                    return num(t)*(3*(num(t)==num(0))+
                        (mul(3,t)!=0 && num(t)==num(0)+num(mul(-1,t))));
                if (u==t && count(c.begin()+2,c.begin()+5,c[a])==1 &&
                    count(c.begin()+2,c.begin()+5,s)==2)
                    return num(mul(2,t))==num(0)+num(t);
            }
            return 0;
        }
        if (type==246) {
            if (y[0]==y[1]) return -1;
            int s=total(0,2),v=c[2];
            return mono(2,4,v) && total(2,4)==mul(2,v) && s!=v && N[s]==N[v] ? 4*N[s] : 0;
        }
        if (type==444) {
            for (int i:{0,2,4}) if (c[i]!=c[i+1] || total(i,2)!=total(0,2)) return 0;
            for (int i:{0,2,4}) {
                int v=c[(i+2)%6];
                if (v==c[(i+4)%6] && c[i]!=v && N[v]==N[c[i]]) return 8;
            }
            return 0;
        }
        int b=type==446 ? 3 : 4;
        auto good=[&](int i){ return mono(i,4,c[i]) && total(i,4)==mul(2,c[i]); };
        if (good(0)==good(b)) return 0;
        int i=good(0) ? 0 : b, hits=0;
        bool collide=b==3 && total(i,4)==total(b-i,4);
        for (int j=b-i; j<b-i+4; j++) if (b==4 || j!=3)
            hits+=mul(2,c[j])==total(b-i,4) && N[c[j]]==N[c[i]];
        return (4-collide)*hits;
    }
};

map<int,map<int,int>> checks;
void test(Case x,int expected=-2) {
    int a=x.oracle(),b=x.predict();
    if (a!=b || (expected!=-2 && a!=expected)) {
        cerr<<x.type<<" C"<<x.n<<" x C"<<x.q<<" oracle "<<a<<" predicted "<<b<<" at";
        for (int v:x.y) cerr<<" "<<v;
        cerr<<endl;
        throw logic_error("disagreement");
    }
    checks[x.type][a]++;
}
long long power(int n,int e) { long long v=1; while (e--) v*=n; return v; }

int main() {
    test({0,5,1,{0,0,0,2,1,3,2,2}},1);
    test({1,3,3,{0,0,0,1,2,1,1}},0);
    test({1,4,1,{0,0,0,3,2,3,3}},1);
    test({2,2,1,{0,0,0,1,1,1}},1);
    test({244,3,1,{0,1,0,0,0,2,2,2,2}},12);
    test({244,5,1,{0,1,0,0,0,3,3,3,3}},16);
    test({446,4,1,{0,0,0,0,0,1,3,1,1,1}},9);
    test({448,4,1,{0,0,0,0,0,0,1,3,1,1,1,1}},16);
    test({244,5,1,{0,1,0,3,3,1,1,1}},1);
    test({246,5,1,{0,1,2,2,2,2,3,3,3,3}},16);
    test({444,4,1,{0,0,0,0,1,3,1,1}},8);
    test({446,4,1,{0,0,0,0,0,1,3}},3);
    test({448,5,1,{0,0,0,0,0,1,1,3}},4);
    for (int j=5;j<=7;j++) {
        V y={0,1,0,0,0};
        y.insert(y.end(),j,3);
        y.insert(y.end(),j-4,2);
        test({244,5,1,y},j);
    }
    mt19937 rng(8189);
    for (int type:{0,1,2,222,224,244,246,444,446,448}) {
        int m=type<3 ? 6-type : (type/100+type/10%10+type%10)/2;
        for (auto [n,q]:vector<pair<int,int>>{{2,1},{3,1},{4,1},{2,2},{5,1},{6,2},{4,4}}) {
            Case x{type,n,q,{}};
            for (int k=max(6,m); k<=max(7,m) && n*q<=4; k++) {
                x.y.resize(k);
                long long hits=0;
                auto loop=[&](auto& self,int i)->void {
                    if (i==k) { test(x); hits+=x.predict()>0; return; }
                    for (int v=0;v<n*q;v++) { x.y[i]=v; self(self,i+1); }
                };
                loop(loop,1);
                if (k<=7) {
                    int p=type<3 ? 3 : 2, ker=0,B=0;
                    for (int i=0;i<n*q;i++) {
                        ker+=!x.mul(p,i);
                        B+=!x.mul(2*p,i);
                    }
                    B/=ker;
                    int h=n*q/ker;
                    long long expected=0;
                    if (type==446 && k==7) expected=6*(h-1)*power(ker,4);
                    if (type==1 && k==7) expected=4*(h-B)*power(ker,5);
                    if (type==2)
                        expected=2*(B-1)*power(ker,k-2)*(k==6 ? 1 : 3*(h-2));
                    if (hits!=expected) throw logic_error("small alphabet formula");
                }
            }
            for (int i=0;i<250;i++) {
                x.y.resize(max(m,6)+rng()%6);
                for (int& v:x.y) v=rng()%(n*q);
                test(x);
            }
        }
    }
    for (auto& [type,hist]:checks) {
        cout<<"type "<<type;
        for (auto [j,c]:hist) cout<<"  "<<j<<"="<<c;
        cout<<'\n';
    }
}
