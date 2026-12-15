#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using R=long double;
using V=vector<R>;
using Slots=array<V,4>;
using Tuple=array<int,4>;
R dot(const V& a,const V& b){
    R v=0;for(size_t i=0;i<a.size();i++)v+=a[i]*b[i];return v;
}
void unit(V& a){R n=sqrtl(dot(a,a));assert(n>0);for(R& x:a)x/=n;}
int main(){
    for(int p:{13,19,31,43,61,73,97}){
        vector<int> inv(p);
        for(int x=1;x<p;x++)for(int y=1;y<p;y++)if(x*y%p==1)inv[x]=y;
        auto bar=[&](int x){return p+1-x;};
        vector<Tuple> edges;
        for(int x=2;x<p;x++)for(int y=2;y<p;y++)if(x!=y)
            edges.push_back({x,y,y*inv[x]%p,bar(y)*inv[bar(x)]%p});
        int graphs=0,groups=0,proper=0;
        for(int seed=0;seed<10;seed++){
            vector<vector<int>> nbr(p);
            set<int> row,col;
            int count=0;
            for(auto e:edges)if((e[2]+seed)%4<3&&(e[3]+seed)%5<4){
                nbr[e[0]].push_back(e[1]);
                row.insert(e[2]);col.insert(e[3]);count++;
            }
            int M=p-2;
            R alpha=R(count)/(M*M),beta=alpha*alpha/1024;
            vector<V> common(p,V(p));
            for(int x=2;x<p;x++)for(int z=2;z<p;z++)
                for(int y:nbr[x])common[x][z]+=std::count(nbr[z].begin(),nbr[z].end(),y);
            bool found=false;
            for(int y=2;y<p&&!found;y++){
                vector<int> D,S;
                for(int x=2;x<p;x++)if(std::count(nbr[x].begin(),nbr[x].end(),y))D.push_back(x);
                int L=D.size(),bad=0;
                for(int x:D){
                    int b=0;
                    for(int z:D)b+=common[x][z]<beta*M;
                    if(4*b<=L)S.push_back(x);
                    bad+=b;
                }
                if(L*L-256*bad<0.75L*alpha*alpha*M*M)continue;
                found=true;assert(S.size()>=alpha*M/4);
                for(int side:{0,1}){
                    const auto& labels=side?col:row;
                    vector<int> pairs(p);
                    for(int a:labels)for(int b:labels)pairs[a*inv[b]%p]++;
                    for(int x:S)for(int z:S){
                        int q=side?bar(z)*inv[bar(x)]%p:z*inv[x]%p;
                        long long words=0,walks=0;
                        for(int i=1;i<p;i++)words+=pairs[i]*pairs[q*inv[i]%p];
                        for(int j:D)walks+=common[x][j]*common[j][z];
                        assert(words>=walks&&walks>=alpha*M*beta*M*beta*M/4);
                    }
                }
            }
            assert(found);graphs++;
        }
        // Two-point heads and one-point heads with both ratio heads at -1.
        for(int x=2;x<p-1;x++)for(int mode:{0,1}){
            int y=p-x,t=bar(y)*inv[bar(x)]%p;
            array<set<int>,4> head={set<int>{x,y},{x,y},{p-1},{t,inv[t]}};
            if(mode)head={set<int>{x},{x},{p-1},{p-1}};
            set<int> group{1};
            for(int i=0;i<4;i++)for(int z:head[i]){
                group.insert(z);if(i<2)group.insert(bar(z));
            }
            for(auto e:edges){
                int hits=0;
                for(int i=0;i<4;i++)hits+=head[i].count(e[i]);
                if(hits>=2)for(int i=0;i<2;i++){
                    group.insert(e[i]);group.insert(bar(e[i]));
                }
            }
            auto gens=group;
            for(int z:gens){auto old=group;
                for(int w:old)for(int v=w*z%p;v!=w;v=v*z%p)group.insert(v);
            }
            groups++;proper+=group.size()<size_t(p-1);
            auto out=[&](int i,int z){return !group.count(z)||(i<2&&!group.count(bar(z)));};
            Slots u{V(p),V(p),V(p),V(p)};
            R tail=0,bad=0;
            for(int i=0;i<4;i++){
                for(int z=2;z<p;z++)u[i][z]=head[i].count(z)?1:0.003L;
                unit(u[i]);R a=0,b=0;
                for(int z=2;z<p;z++){
                    if(!head[i].count(z))a+=u[i][z]*u[i][z];
                    if(out(i,z))b+=u[i][z]*u[i][z];
                }
                tail=max(tail,sqrtl(a));bad=max(bad,sqrtl(b));
            }
            Slots g{V(p),V(p),V(p),V(p)};
            for(auto e:edges){
                int h=0,b=0;
                for(int i=0;i<4;i++){h+=head[i].count(e[i]);b+=out(i,e[i]);}
                assert(b!=1&&(!b||h<=1));
                for(int i=0;i<4;i++)if(out(i,e[i])){
                    R a=1;
                    for(int j=0;j<4;j++)if(j!=i)a*=u[j][e[j]];
                    g[i][e[i]]+=a;
                }
            }
            for(auto& v:g)assert(sqrtl(dot(v,v))<=6*bad*tail+1e-12L);
        }
        cout<<"prime "<<p<<" graphs "<<graphs<<" groups "<<groups<<" proper "<<proper<<"\n";
    }
}
