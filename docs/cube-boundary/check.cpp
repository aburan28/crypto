#include <iostream>
#include <array>
#include <cassert>
#include <set>
#include <algorithm>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using V=array<int,3>;
V point(int i){return {i&1,i>>1&1,i>>2};}
V operator-(V a,V b){for(int i=0;i<3;i++)a[i]-=b[i];return a;}
V cross(V a,V b){
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
int dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
const int all=127;
bool has(int s,int i){return (s>>i)&1;}
int first(int m){assert(m);return __builtin_ctz(m);}
bool inSpan(int m,V x){
    V o=point(first(m)),u{},n{};
    for(int i=0;i<7;i++)if(has(m,i)){
        V y=point(i)-o;
        if(u==V{})u=y;
        else if(n==V{})n=cross(u,y);
        else if(dot(n,y))return true;
    }
    if(n!=V{})return !dot(n,x);
    return u==V{}?x==V{}:cross(u,x)==V{};
}
bool full(int m){
    for(int i:{1,2,4})if(!inSpan(m,point(i)))return false;
    return true;
}
int outside(int b){
    int m=0;
    for(int i=0;i<7;i++)if(!inSpan(b,point(i)-point(first(b))))m|=1<<i;
    return m;
}
bool linked(int h,int i,int j,bool coarse){
    if(coarse){
        V o=point(first(h)),u=point(i)-o,v=point(j)-o;
        return inSpan(h,u-v)||inSpan(h,u-(V{}-v));
    }
    for(int a=0;a<7;a++)if(has(h,a))
        for(int b=0;b<7;b++)if(has(h,b)){
            V u=point(i)-point(a),v=point(j)-point(b);
            if(u==v||u==V{}-v)return true;
        }
    return false;
}
using Cases=set<pair<int,int>>;
Cases census(bool coarse){
    Cases result;
    for(int b=1;b<all;b++)if(!full(b)){
        int l=outside(b);
        if((b|l)!=all)continue;
        for(int h=b;h;h=(h-1)&b){
            if(h!=b&&full(h|l))continue;
            bool ok=true;
            for(int k=l;k;k=(k-1)&l)if(k!=l&&full(b|k)){
                bool split=false;
                for(int i=0;i<7;i++)if(has(k,i))
                    for(int j=0;j<7;j++)if(has(l-k,j)&&linked(h,i,j,coarse))split=true;
                if(!split)ok=false;
            }
            if(ok)result.emplace(h,b);
        }
    }
    return result;
}
using Q=mpq_class;
Q sq(Q x){return x*x;}
Q poly(Q a,Q b,Q c){
    Q r(13,20),t(7,4);
    Q tangent=t*t*t*(4*(1+a)-3*t)/(27*sq(Q(3,4)));
    return 2*r*(1+a)-3*r*r+r*r*(sq(2-a)+tangent)/8+c*c/4
        -2*(a+b-1)+a*a/2+b*b+sq(c-b)/3-1;
}
void triangle(){
    Q aa=(poly(1,0,0)+poly(-1,0,0))/2-poly(0,0,0);
    Q a0=(poly(-1,0,0)-poly(1,0,0))/(4*aa);
    Q low=poly(a0,Q(7,8),Q(1,2));
    assert(aa>0&&low>Q(28,1000));
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){
        Q y=b-Q(7,8),z=c-Q(1,2);
        assert(poly(a,b,c)==low+aa*sq(a-a0)+sq(y)+sq(z-y)/3+sq(z)/4);
    }
    cout<<"triangle polynomial minimum "<<low<<"\n";
}
void geometry(int h){
    // Each unoriented cross label meets a light site at most once.
    for(int i=0;i<7;i++)if(!has(h,i)){
        set<V> seen;
        for(int j=0;j<7;j++)if(has(h,j)){
            V u=point(i)-point(j);
            assert(!inSpan(h,u));
            assert(seen.insert(max(u,V{}-u)).second);
        }
    }
    if(__builtin_popcount(h)==4){
        // Check the affine square and count possible light pairs.
        int pairs=0,parallel=0;
        for(int i=0;i<7;i++)for(int j=0;j<i;j++){
            V w=point(i)-point(j);
            int copies=0;
            for(int a=0;a<7;a++)if(has(h,a))
                for(int b=0;b<7;b++)if(has(h,b)&&point(a)-point(b)==w)copies++;
            if(has(h,i)&&has(h,j)&&copies==2)parallel++;
            if(!has(h,i)&&!has(h,j)&&copies)pairs++;
        }
        assert(parallel==4);
        assert(pairs==((h==15||h==51||h==85)?3:1));
    }
}
int main(){
    auto s=census(true);
    assert(s==census(false));
    Cases expected;
    for(int h:{15,22,25,37,42,51,60,67,76,85,90,102,112})expected.emplace(h,h);
    assert(s==expected);
    cout<<"survivor masks";
    for(auto [h,b]:s){assert(h==b);geometry(h);cout<<" "<<h;}
    cout<<"\n";
    triangle();
    cout<<"four-site masks";
    for(auto [h,b]:s)if(__builtin_popcount(h)==4)cout<<" "<<h;
    cout<<"\n";
}
