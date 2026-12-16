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
    vector<vector<int>> size(m,vector<int>(n));
    for(int i=0;i<m;++i) for(int y=0;y<n;++y) if(!inside({points[y]},lines[i])){
        auto flat=join(lines[i],{points[y]});
        for(auto pt:points) if(!inside({pt},lines[i]) && inside({pt},flat)) ++size[i][y];
    }
    long sweeps=0, mixed=0, corrections=0, minority=0, separate=0;
    for(int y=0;y<n;++y) for(int z=y+1;z<n;++z){
        Space sec{points[y],points[z]};
        vector<int> hit(m,-1);
        Space dirs;
        for(int i=0;i<m;++i) if(size[i][y] && size[i][z] && meet(sec,lines[i])==1){
            assert(size[i][y]==size[i][z]);
            for(int a=1;a<=3 && hit[i]<0;++a) for(int b=-3;b<=3 && hit[i]<0;++b) if(b && gcd(a,b)==1){
                V v{};
                for(int h=0;h<4;++h) v[h]=a*points[y][h]+b*points[z][h];
                if(inside({v},lines[i])){
                    auto it=find(dirs.begin(),dirs.end(),v);
                    hit[i]=it-dirs.begin();
                    if(it==dirs.end()) dirs.push_back(v);
                }
            }
            assert(hit[i]>=0);
        }
        for(int cut=3;cut<=n+1;++cut){
            int total=0;
            vector<int> count(dirs.size());
            for(int i=0;i<m;++i) if(hit[i]>=0 && size[i][y]<cut){
                ++total;++count[hit[i]];
            }
            if(!total) continue;
            ++sweeps;
            int p=max_element(count.begin(),count.end())-count.begin();
            int loss=total-count[p], sep=total*total;
            for(int c:count) sep-=c*c;
            assert(loss*total<=sep);
            minority+=loss;separate+=sep;
            int full=0,heavyRemain=0,global=0;
            for(int i=0;i<m;++i){
                int contained=inside(sec,lines[i]);
                int selected=inside({dirs[p]},lines[i])-contained;
                assert(selected==(hit[i]==p));
                corrections+=contained;
                full+=hit[i]>=0;global+=selected;
                if(hit[i]>=0 && size[i][y]>=cut){
                    mixed+=selected;
                    heavyRemain+=!selected;
                }
            }
            assert(full==global+heavyRemain+loss);
        }
    }
    assert(mixed && corrections && minority && separate);
    cout<<"points "<<n<<" planes "<<m<<" nonempty tests "<<sweeps<<"\n"
        <<"selected heavy hits "<<mixed<<" contained corrections "<<corrections<<"\n"
        <<"minority "<<minority<<" ordered separate pairs "<<separate<<"\n";
}
