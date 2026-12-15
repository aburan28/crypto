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
    R v=0;for(size_t i=0;i<a.size();i++)v+=a[i]*b[i];
    return v;
}
void unit(V& a){
    R n=sqrtl(dot(a,a));
    assert(n>0);
    for(R& x:a)x/=n;
}
void equal(R x,R y){assert(abs(x-y)<1e-10L);}
int main(){
    for(int p:{7,11,17,29,43}){
        V zero(p);
        vector<int> inv(p);
        for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
        vector<Tuple> edges;
        for(int x=2;x<p;x++)for(int y=2;y<p;y++)if(x!=y)
            edges.push_back({x,y,y*inv[x]%p,(p+1-y)*inv[p+1-x]%p});
        for(int i=0;i<4;i++)for(int j=0;j<i;j++){
            set<pair<int,int>> seen;
            for(auto e:edges)assert(seen.emplace(e[i],e[j]).second);
        }
        auto gradient=[&](const Slots& u){
            Slots g{zero,zero,zero,zero};
            for(auto e:edges)for(int i=0;i<4;i++){
                R val=1;
                for(int j=0;j<4;j++)if(i!=j)val*=u[j][e[j]];
                g[i][e[i]]+=val;
            }
            return g;
        };
        int tests=0;
        for(int seed=0;seed<10;seed++){
            Slots u{zero,zero,zero,zero};
            for(int i=2;i<p;i++){
                u[0][i]=u[1][i]=(i*i+seed+1)%13;
                for(int j=2;j<=3;j++)u[j][i]=(min(i,inv[i])+seed*j)%11+1;
            }
            if(seed==0){
                for(auto& v:u)v=zero;
                u[0][2]=u[0][p-2]=1;u[1]=u[0];u[2][p-1]=1;
                int t=(p-1)*3%p;
                u[3][t]=u[3][inv[t]]=1;
            }
            for(auto& v:u)unit(v);
            auto g=gradient(u);
            R score=dot(g[0],u[0]);
            for(int i=0;i<4;i++){
                equal(dot(g[i],u[i]),score);
                assert(dot(g[i],g[i])<=1+1e-10L);
                for(int z=2;z<p;z++)if(!seed)equal(g[i][z],u[i][z]/sqrtl(2));
            }
            for(int x=2;x<p;x++)equal(g[0][x],g[1][x]);
            for(int n:{1,2,4}){
                Slots tail=u;
                for(auto& v:tail){
                    vector<int> order;
                    for(int z=2;z<p;z++)order.push_back(z);
                    stable_sort(order.begin(),order.end(),[&](int i,int j){return v[i]>v[j];});
                    for(int i=0;i<n;i++)v[order[i]]=0;
                }
                for(int out=0;out<4;out++){
                    set<int> forced;
                    V major=zero;
                    for(auto e:edges){
                        int heads=0;
                        for(int i=0;i<4;i++)if(i!=out&&u[i][e[i]]>tail[i][e[i]])heads++;
                        if(heads>=2)forced.insert(e[out]);
                        for(int i=0;i<4;i++)if(i!=out)for(int j=0;j<i;j++)if(j!=out){
                            int k=6-out-i-j;
                            major[e[out]]+=tail[i][e[i]]*tail[j][e[j]]*u[k][e[k]];
                        }
                    }
                    assert(int(forced.size())<=3*n*n);
                    for(int z=2;z<p;z++)if(!forced.count(z))
                        assert(g[out][z]<=major[z]+1e-10L);
                    tests++;
                }
            }
            V head=u[0],rest=u[0];
            for(int x=2;x<p;x++)(x%2?head:rest)[x]=0;
            R a=dot(head,head),b=dot(rest,rest);
            R hh=dot(head,gradient({head,head,u[2],u[3]})[0]);
            R tt=dot(rest,gradient({rest,rest,u[2],u[3]})[0]);
            R ht=dot(head,gradient({head,rest,u[2],u[3]})[0]);
            equal(score,hh+2*ht+tt);
            equal(hh,score*(1-2*b)+tt+2*(score*b-dot(rest,g[0])));
            assert(ht*ht<=a*b+1e-10L);
        }
        cout<<"prime "<<p<<" tuples "<<edges.size()<<" tail checks "<<tests<<"\n";
    }
}
