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
bool inside(const Space &x,const Space &y){return rankOf(join(x,y))==int(y.size());}
int meet(const Space &x,const Space &y){return int(x.size()+y.size())-rankOf(join(x,y));}
int main(){
    Space points;
    for(int i=1;i<16;++i) points.push_back({i&1,(i>>1)&1,(i>>2)&1,(i>>3)&1});
    vector<Space> lines;
    for(auto x:points) for(auto y:points) if(x<y){
        Space L{x,y};
        if(none_of(lines.begin(),lines.end(),[&](auto &q){return inside(L,q);})) lines.push_back(L);
    }
    long primitive=0,listed=0,contained=0;
    for(auto &L:lines) for(auto y:points) for(auto z:points){
        int P=4-rankOf(join(L,{y,z}))-inside({y},L)-inside({z},L)-(y==z)
               +(y==z && inside({y},L));
        int test=y!=z && !inside({y},L) && !inside({z},L) && meet(L,{y,z})==1;
        assert(P==test);
        primitive+=P;
        for(auto x:L){
            bool col=x!=y && x!=z && y!=z && rankOf({x,y,z})==2;
            bool sub=col && inside({y},L) && inside({z},L);
            assert(int(col)-sub==(test && inside({x},{y,z})));
            listed+=int(col)-sub;contained+=sub;
        }
    }
    // Check concurrency directly against the span test.
    long pencils=0,concurrent=0,skew=0,repeated=0;
    for(auto &a:lines) for(auto &b:lines) for(auto &c:lines){
        int ab=meet(a,b),ac=meet(a,c),bc=meet(b,c);
        int T=0;
        if(ab==2) T=ac;
        else if(ab && ac){
            // With distinct a,b the meet is a line of vectors. Check membership
            // in c using an independent enumeration for these binary generators.
            for(int i=-4;i<=4 && !T;++i) for(int j=-4;j<=4 && !T;++j) if(i || j){
                V v{};
                for(int l=0;l<4;++l) v[l]=i*a[0][l]+j*a[1][l];
                if(inside({v},b) && inside({v},c)) T=1;
            }
        }
        int r=rankOf(join(join(a,b),c));
        int P=6-r-ab-ac-bc+T;
        assert(P>=0 && P<=2);
        if(ab==2 || ac==2 || bc==2){++repeated;assert(!P);}
        else if(ab && ac && bc){concurrent+=T;assert(r!=4 || T);if(T && r==3) ++pencils;}
        else ++skew;
    }
    assert(primitive>listed && listed && contained && concurrent);
    cout<<"points "<<points.size()<<" lines "<<lines.size()<<"\n"
        <<"primitive_211 "<<primitive<<" listed "<<listed<<" contained_corrections "<<contained<<"\n"
        <<"distinct_concurrent "<<concurrent<<" planar_pencils "<<pencils<<" some_skew_no_repeat "<<skew<<" repeated "<<repeated<<"\n";
}
