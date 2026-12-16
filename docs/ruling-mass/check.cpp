#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
#include <algorithm>
using Point = std::array<int,4>;
using Mask = unsigned;
int size(Mask x) { return __builtin_popcount(x); }
int det(Point a, Point b, Point c, Point d) {
    Point order{0,1,2,3};
    int sum=0;
    do {
        int sign=1;
        for(int i=0;i<4;i++) for(int j=0;j<i;j++)
            if(order[i]<order[j]) sign=-sign;
        sum+=sign*a[order[0]]*b[order[1]]*c[order[2]]*d[order[3]];
    } while(std::next_permutation(order.begin(),order.end()));
    return sum;
}
int main() {
    constexpr int n=25;
    std::vector<Point> p;
    Mask rows[5]={}, cols[5]={};
    for(int i=0;i<5;i++) for(int j=0;j<5;j++) {
        Mask bit=1u<<p.size();
        rows[i]|=bit;
        cols[j]|=bit;
        p.push_back({1,i,j,i*j});
    }
    std::set<Mask> lines, sections, conics;
    for(int i=0;i<n;i++) for(int j=0;j<i;j++) for(int k=0;k<j;k++) {
        Mask s=0;
        for(int l=0;l<n;l++)
            if(!det(p[i],p[j],p[k],p[l])) s|=1u<<l;
        if(size(s)==n) {
            Mask line=0;
            for(Mask r:rows) if((r>>i&1)&&(r>>j&1)) line=r;
            for(Mask c:cols) if((c>>i&1)&&(c>>j&1)) line=c;
            assert(line && (line>>k&1));
            lines.insert(line);
        } else sections.insert(s);
    }
    assert(lines.size()==10);
    for(Mask s:sections) {
        int a=0,b=0;
        for(Mask r:rows) a+=((r&s)==r);
        for(Mask c:cols) b+=((c&s)==c);
        assert(a<=1 && b<=1);
        if(!a && !b) conics.insert(s);
        else assert(a==1 && b==1 && size(s)==9);
    }
    for(Mask a:conics) for(Mask b:conics) if(a!=b) assert(size(a&b)<=2);
    assert(!conics.empty());
    // Equal capacities. A maximal packing of edge-disjoint five-sets.
    Mask marked[n]={};
    for(int i=0;i<n;i++) marked[i]=1u<<i;
    int packed=0,tests=0;
    for(int pass=0;pass<2;pass++)
    for(int i=0;i<n;i++) for(int j=0;j<i;j++) for(int k=0;k<j;k++)
    for(int l=0;l<k;l++) for(int m=0;m<l;m++) {
        Mask s=(1u<<i)|(1u<<j)|(1u<<k)|(1u<<l)|(1u<<m);
        bool hit=false;
        for(int u:{i,j,k,l,m}) hit|=size(marked[u]&s)>1;
        if(pass) { assert(hit); tests++; }
        else if(!hit) {
            for(int u:{i,j,k,l,m}) marked[u]|=s;
            packed++;
        }
    }
    int edges=0,stars=0,bound=0;
    for(int i=0;i<n;i++) {
        int d=size(marked[i]);
        edges+=d-1;
        bound+=d*d*d;
        for(int j=0;j<n;j++) if(marked[i]>>j&1)
        for(int k=0;k<n;k++) if(marked[i]>>k&1)
        for(int l=0;l<n;l++) if(marked[i]>>l&1)
            stars+=det(p[i],p[j],p[k],p[l])!=0;
    }
    assert(edges==20*packed && stars>0 && stars<=bound);
    // Six pencils of scalar multiples of distinct invertible maps,
    // augmented by both coordinate planes. Only those two are shared.
    std::array<std::set<Point>,6> families;
    std::set<Point> all, unique;
    for(int i=0;i<6;i++) {
        auto& f=families[i];
        f.insert({0,0,0,0});
        f.insert({0,0,0,-1}); // infinity sentinel
        for(int j=1;j<=128;j++) f.insert({j,i*j,0,j});
        all.insert(f.begin(),f.end());
    }
    for(auto& f:families) {
        int kept=0;
        for(auto x:f) {
            int count=0;
            for(auto& g:families) count+=g.count(x);
            if(count==1) { assert(unique.insert(x).second); kept++; }
        }
        assert(kept==128);
    }
    assert(6*130<=2*int(all.size()));
    std::cout<<"lines "<<lines.size()<<" sections "<<sections.size()
             <<" conics "<<conics.size()<<"\nfive-sets "<<tests<<" packed "<<packed
             <<" independent stars "<<stars<<" upper "<<bound
             <<"\nlist "<<all.size()<<" exclusive "<<unique.size()<<"\n";
}
