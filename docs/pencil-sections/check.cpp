#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>

// Exhaust the incidence implications in a small projective space.
// Vector flats are bit sets of all vectors, including zero.
using Flat=unsigned;
int size(Flat a) {return __builtin_popcount(a);}
Flat pt(int i) {return 1u|(1u<<i);}
Flat add(Flat a,int x) {
    Flat b=a;
    for(int i=0;i<16;i++) if(a>>i&1) b|=1u<<(i^x);
    return b;
}
Flat span(Flat a,Flat b) {
    for(int i=1;i<16;i++) if(b>>i&1) a=add(a,i);
    return a;
}
bool in(Flat a,Flat b) {return (a&b)==a;}
int main() {
    std::set<Flat> lines,planes;
    for(int i=1;i<16;i++) for(int j=1;j<i;j++)
        lines.insert(add(pt(i),j));
    for(auto a:lines) for(int i=1;i<16;i++)
        if(!in(pt(i),a)) planes.insert(add(a,i));
    assert(lines.size()==35 && planes.size()==15);
    int sections=0,pencils=0,inside=0;
    for(auto a:lines) {
        int multiplicity=0;
        for(auto p:planes) multiplicity+=in(a,p);
        assert(multiplicity==3);
        for(auto d:planes) if(in(a,d)) for(auto p:planes) if(p!=d) {
            Flat l=d&p;
            assert(size(l)==4);
            if(l==a) {assert(in(a,p));inside++;continue;}
            assert(size(a&p)==2 && !in(a,p) && span(a,l)==d);
            for(int y=1;y<16;y++) if(in(pt(y),d))
                assert(in(pt(y),span(a,p)));
            sections++;
        }
        for(auto b:lines) if(size(a&b)==2)
        for(int y=1;y<16;y++) if(in(pt(y),a) && !in(pt(y),b))
        for(int z=1;z<16;z++) if(!in(pt(z),a)) {
            if(size(add(pt(y),z)&b)==1) continue;
            assert(size(span(a,b))==8 && in(pt(z),span(a,b)));
            pencils++;
        }
    }
    // Universal tests by direct enumeration over the actual objects.
    // Test both full plane and full point assignments at an endpoint defect.
    using List=std::vector<Flat>;
    List allA(lines.begin(),lines.end()),allY;
    for(int y=1;y<16;y++) allY.push_back(pt(y));
    int nonzero[2]={},cancel[2]={};
    for(int mode=0;mode<2;mode++) for(auto a:lines)
    for(auto y:allY) if(in(y,a)) for(auto z:allY) if(!in(z,a)) {
        int center=__builtin_ctz((a&~y));
        List star,ys{y},zs{z};
        for(auto b:lines) if(in(pt(center),b) && in(b,span(a,z))) star.push_back(b);
        for(auto w:allY) if(!in(w,a)) {
            ys.resize(1);ys.push_back(w);
            for(int t=0;t<2;t++) {
                zs.resize(1);zs.push_back(t?pt(__builtin_ctz(65535u & ~span(a,z))):y);
                const List& ap=mode?star:allA;
                const List& yp=mode?allY:ys;
                int result=0;
                for(int mask=0;mask<8;mask++) {
                    bool ok=true;
                    for(auto b:(mask&1?ap:List{a})) {
                        for(auto u:(mask&2?yp:List{y})) {
                            for(auto v:(mask&4?zs:List{z}))
                                if(size(span(b,span(u,v)))==16) {ok=false;break;}
                            if(!ok) break;
                        }
                        if(!ok) break;
                    }
                    result+=(__builtin_popcount(mask)%2?-1:1)*ok;
                }
                if(!result) {cancel[mode]++;continue;}
                nonzero[mode]++;
                if(!mode) assert(in(z,span(a,w)));
                else for(auto b:star) if(!in(y,b)) assert(in(z,span(a,b)));
            }
        }
    }
    // A pencil in the plane through z exercises nonzero full-point cases.
    assert(nonzero[0] && cancel[0] && nonzero[1] && cancel[1]);
    for(int r=1;r<=1024;r*=2) {
        long double total=0;
        for(int i=1;i<=r;i++) total+=1.L/i;
        long double d=1;
        while(d*d*d*d<1.L*r*r*r) d++;
        long double point=0,star=0;
        for(int i=1;i<=r;i++) {
            long double local=r/(i*total);
            point+=(local+d)*(local+d);
            star+=(local+1)*(local+1);
        }
        assert(point<=2*r*(r+d*d)+1e-7L && star<=2*r*(r+1)+1e-7L);
    }
    std::cout<<"sections "<<sections<<" contained "<<inside<<" pencil cases "<<pencils
             <<"\nfull plane active "<<nonzero[0]<<" cancelled "<<cancel[0]
             <<"\nfull point active "<<nonzero[1]<<" cancelled "<<cancel[1]<<"\n";
}
