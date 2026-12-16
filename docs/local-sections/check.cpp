#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using Point = std::array<int,5>;
using Set = std::set<Point>;

// H(i,j) has last coordinate i*(x1+x2)+j*x3.
// Its quadric is x0*x3=x1*x2, with anchor (1,0,0,0,0).
struct Flat {
    int i,j;
    Set support;
    bool contains(Point p) const {
        return p[4]==i*(p[1]+p[2])+j*p[3];
    }
    void insert(Point p) {
        assert(contains(p) && p[0]*p[3]==p[1]*p[2]);
        if(p[3]) support.insert(p); // delete x3=0, both generators
    }
};

int main() {
    std::vector<Flat> family;
    std::map<Point,int> degree;
    constexpr int L=10, A=(2*L+1)*(2*L+1);
    for(int i=-3;i<=3;i++) for(int j=-12;j<=12;j+=4) {
        Flat f{i,j,{}};
        f.insert({1,0,0,0,0});
        for(int u=-L;u<=L;u++) {
            f.insert({u,1,0,0,i});
            f.insert({u,0,1,0,i});
            for(int v=-L;v<=L;v++) f.insert({u*v,u,v,1,i*(u+v)+j});
        }
        assert(f.support.size()==A);
        for(auto p:f.support) degree[p]++;
        family.push_back(f);
    }
    int r=family.size(), eta=degree.size(), maxMultiplicity=0;
    long long energy=0, cross=0, light=0, heavy=0;
    for(auto entry:degree) energy+=entry.second*entry.second;
    // Each affine plane cuts the grid in at most 2*(2L+1)
    // points by the bilinear equation, including reducible sections.
    assert(6*(2*L+1)<=A);
    for(auto& f:family) {
        std::map<int,int> count;
        Set used;
        int local=0, sum=0;
        for(auto& g:family) if(&f!=&g) {
            Set shared;
            for(auto p:f.support) {
                assert(g.contains(p)==bool(g.support.count(p)));
                if(g.contains(p)) shared.insert(p);
            }
            int m=shared.size();
            cross+=m;
            if(4*m*eta<A*A) {light+=m; continue;}
            heavy+=m;
            local+=m;
            int d=(*shared.begin())[1]+(*shared.begin())[2];
            for(auto p:shared) assert(p[1]+p[2]==d);
            if(++count[d]==1) {
                sum+=m;
                used.insert(shared.begin(),shared.end());
            }
            assert(2*A*count[d]<=3*eta);
            maxMultiplicity=std::max(maxMultiplicity,count[d]);
        }
        assert(sum==int(used.size()) && sum<=2*A && local<=3*eta);
    }
    assert(maxMultiplicity>=3 && heavy>0 && light>0);
    assert(energy==cross+r*A && cross==light+heavy);
    assert(energy*eta>=1LL*r*r*A*A);
    std::cout<<"flats "<<r<<" local points "<<A<<" union "<<eta
             <<" max other flats per heavy section "<<maxMultiplicity
             <<"\nenergy "<<energy<<" light "<<light<<" heavy "<<heavy<<"\n";

    // Exponents in units 1/B with delta=d/B.
    constexpr int B=1000000;
    for(int d:{1,100,999}) for(int n:{7*B/2-20*d,4*B-80*d}) {
        int a=2*B-14*d-n, e=-B+2*d, t=-2*B+6*d;
        int h=d-n, w=n-2*B+10*d;
        assert(n+2*a>=52*d && n+3*a-2*e>=114*d);
        assert(n+h+a+w==-3*d && d+t+2*(e-a)<=-121*d);
        assert(d+t-a<=-59*d && n+2*h+w-a<=-54*d);
    }
    std::cout<<"exponent endpoints checked 6\n";
}
