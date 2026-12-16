#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using I=long long;
using V=std::vector<I>;
using Pair=std::array<int,2>;
using Cells=std::array<Pair,6>;
const int ends[6][2]={{0,1},{2,3},{0,2},{1,3},{0,3},{1,2}};
bool linked(Pair a,Pair b){return a[0]==b[0]||a[1]==b[1];}
bool certify(const Cells& cells,const std::array<int,4>& a,int p,const std::vector<int>& inv){
    // Form the directed matrix without orbit compression.
    std::vector<int> rows,cols;
    auto id=[](std::vector<int>& v,int i){
        auto it=std::find(v.begin(),v.end(),i);
        if(it==v.end()){v.push_back(i);return int(v.size())-1;}
        return int(it-v.begin());
    };
    I d[12][12]={},mass=0;
    for(int x:a)mass+=x*x;
    for(int e=0;e<6;e++){
        auto [r,t]=cells[e];
        for(int k=0;k<2;k++){
            I& entry=d[id(rows,r)][id(cols,t)];
            assert(!entry);
            entry=a[ends[e][0]]*a[ends[e][1]];
            r=inv[r];t=inv[t];
        }
    }
    assert(inv.size()==size_t(p));
    V v(rows.size(),1);
    for(int k=0;k<100;k++){
        V y(cols.size()),w(rows.size());
        for(size_t i=0;i<v.size();i++)for(size_t j=0;j<y.size();j++)y[j]+=d[i][j]*v[i];
        for(size_t i=0;i<v.size();i++)for(size_t j=0;j<y.size();j++)w[i]+=d[i][j]*y[j];
        bool ok=true;
        for(size_t i=0;i<v.size();i++)if(2*w[i]>mass*mass*v[i])ok=false;
        if(ok)return true;
        I scale=1+*std::max_element(w.begin(),w.end())/10000000;
        for(size_t i=0;i<v.size();i++)v[i]=1+w[i]/scale;
    }
    return false;
}
int main(){
    for(int p:{37,61,73}){
        std::vector<int> inv(p);
        for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
        int count=0,collisions=0,mixed=0,links=0,cert=0;
        for(int a=2;a<p;a++)for(int b=a+1;b<p;b++)for(int c=b+1;c<p;c++)for(int d=c+1;d<p;d++){
            int x[]={a,b,c,d};
            Cells raw{},orbit{};
            int special=0,hit=0;
            for(int e=0;e<6;e++){
                int z=x[ends[e][0]],w=x[ends[e][1]];
                int r=w*inv[z]%p,t=(p+1-w)*inv[p+1-z]%p;
                raw[e]={r,t};
                orbit[e]={std::min(r,inv[r]),std::min(t,inv[t])};
                special+=(r==p-1||t==p-1);
                for(int f=0;f<e;f++)if(orbit[f]==orbit[e]){
                    assert(e/2==f/2 && r!=p-1 && t!=p-1);
                    hit++;
                }
            }
            count++;
            assert(hit<=1);
            collisions+=hit;
            if(hit&&special){
                mixed++;
                int pairs=0;
                for(int i=0;i<3;i++)for(int j=0;j<i;j++){
                    bool join=false;
                    for(int u:{2*i,2*i+1})for(int v:{2*j,2*j+1})join|=linked(orbit[u],orbit[v]);
                    pairs+=join;
                }
                assert(pairs<=1);
                if(special>1)assert(pairs==0);
                links+=pairs;
            }
            if(hit||special>=2){
                for(int mask=0;mask<16;mask++){
                    std::array<int,4> amps{};
                    for(int i=0;i<4;i++)amps[i]=1+((mask>>i)&1);
                    assert(certify(raw,amps,p,inv));
                    cert++;
                }
            }
        }
        std::cout<<"prime "<<p<<" supports "<<count<<" collisions "<<collisions
                 <<" mixed "<<mixed<<" links "<<links<<" certificates "<<cert<<"\n";
    }
}
