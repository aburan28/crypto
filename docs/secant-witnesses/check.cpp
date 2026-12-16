#include <numeric>
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using V=array<long long,4>;
using Space=vector<V>;
int rankOf(Space a){
    int r=0;
    for(int i=0;i<4;++i){
        int h=r;
        while(h<int(a.size()) && !a[h][i]) ++h;
        if(h==int(a.size())) continue;
        swap(a[r],a[h]);
        for(int j=r+1;j<int(a.size());++j){
            long long d=a[j][i];
            for(int l=i;l<4;++l) a[j][l]=a[j][l]*a[r][i]-a[r][l]*d;
        }
        ++r;
    }
    return r;
}
Space join(Space a,const Space &b){a.insert(a.end(),b.begin(),b.end());return a;}
bool inside(const Space &x,const Space &y){return rankOf(join(x,y))==rankOf(y);}
int meet(const Space &x,const Space &y){return int(x.size()+y.size())-rankOf(join(x,y));}
int main(){
    Space points;
    for(int i=1;i<16;++i) points.push_back({i&1,(i>>1)&1,(i>>2)&1,(i>>3)&1});
    vector<Space> lines;
    for(auto x:points) for(auto y:points) if(x<y){
        Space L{x,y};
        if(none_of(lines.begin(),lines.end(),[&](auto &q){return inside(L,q);})) lines.push_back(L);
    }
    int n=points.size(),m=lines.size();
    vector<vector<vector<int>>> witnesses(n,vector<vector<int>>(n));
    long edges=0,concurrent=0,separate=0,skew=0;
    long mass=0,routed=0,loops=0,unit=1;
    for(int y=0;y<n;++y) for(int z=y+1;z<n;++z){
        Space sec{points[y],points[z]};
        for(int i=0;i<m;++i) if(!inside({points[y]},lines[i])
             && !inside({points[z]},lines[i]) && meet(lines[i],sec)==1)
            witnesses[y][z].push_back(i);
        int d=witnesses[y][z].size();
        edges+=d;
        if(d) unit=lcm(unit,long(d));
    }
    vector<vector<long>> load(m,vector<long>(m));
    vector<vector<long>> marg(m,vector<long>(n));
    for(int y=0;y<n;++y) for(int z=y+1;z<n;++z){
        const auto &w=witnesses[y][z];
        for(int i:w){
            mass+=unit;
            for(int j:w){
                long weight=unit/long(w.size());
                if(i==j){loops+=weight;continue;}
                load[i][j]+=weight;routed+=weight;
                marg[i][y]+=weight;marg[i][z]+=weight;
                auto sum=join(lines[i],lines[j]);
                bool same=false;
                // Obtain the first meeting point on the secant from small minors.
                bool found=false;
                for(int a=-3;a<=3 && !found;++a) for(int b=-3;b<=3 && !found;++b) if(a && b){
                    V v{};
                    for(int l=0;l<4;++l) v[l]=a*points[y][l]+b*points[z][l];
                    if(inside({v},lines[i])){found=true;same=inside({v},lines[j]);}
                }
                assert(found);
                if(same){assert(meet(lines[i],lines[j])==1);++concurrent;}
                else{
                    assert(inside({points[y]},sum) && inside({points[z]},sum));
                    if(rankOf(sum)==4) ++skew;
                    ++separate;
                }
            }
        }
    }
    assert(mass==routed+loops && concurrent && separate && skew);
    long check=0,classes=0,quartets=0;
    for(int i=0;i<m;++i){
        for(int j=0;j<m;++j){assert(load[i][j]==load[j][i]);check+=load[i][j];}
        for(int y=0;y<n;++y) if(!inside({points[y]},lines[i])){
            vector<int> group;
            auto plane=join(lines[i],{points[y]});
            for(int z=0;z<n;++z)
                if(!inside({points[z]},lines[i]) && inside({points[z]},plane)) group.push_back(z);
            assert(marg[i][y]<=unit*(long(group.size())-1));
            if(y!=group.front()) continue;
            ++classes;
            for(int a:group) for(int b:group) if(a<b)
            for(int c:group) if(b<c) for(int d:group) if(c<d){
                assert(rankOf({points[a],points[b],points[c],points[d]})<4);
                ++quartets;
            }
        }
    }
    assert(check==routed && quartets);
    cout<<"points "<<n<<" planes "<<m<<" primitive "<<edges<<"\n"
        <<"ordered distinct witnesses: concurrent "<<concurrent
        <<" separate "<<separate<<" skew "<<skew<<"\n"
        <<"unit "<<unit<<" input "<<mass<<" diagonal "<<loops<<" routed "<<routed<<"\n"
        <<"projected classes "<<classes<<" dependent quartets "<<quartets<<"\n";
}
