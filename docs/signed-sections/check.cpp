#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <vector>

using P=std::array<int,4>;
using W=std::array<int,6>;
using I=std::array<int,3>;
using Groups=std::array<std::vector<int>,3>;
W wedge(P x,P y) {
    W p{};
    int t=0;
    for(int i=0;i<4;i++) for(int j=i+1;j<4;j++)
        p[t++]=x[i]*y[j]-x[j]*y[i];
    return p;
}
int Q(W p) {return p[0]*p[5]-p[1]*p[4]+p[2]*p[3];}
int form(W a,W b) {
    W c=a;
    for(int i=0;i<6;i++) c[i]+=b[i];
    return Q(c)-Q(a)-Q(b);
}
int id(I x) {return 225*x[0]+15*x[1]+x[2];}
int main() {
    // Coordinate restrictions of Q. With one surviving monomial
    // the two coordinate kernels are totally isotropic.
    int ordinary=0,binary=0;
    auto bits=[](int s){return __builtin_popcount(unsigned(s));};
    auto terms=[](int s) {
        int k=0;
        for(int i=0;i<3;i++) k+=((s>>i)&1) && ((s>>(5-i))&1);
        return k;
    };
    auto index=[&](int s){return bits(s)-1-(terms(s)>0);};
    for(int s=1;s<64;s++) {
        if(!terms(s)) assert(bits(s)<=3);
        if(bits(s)<6) assert(index(s)<=3);
        for(int t=(s-1)&s;t;t=(t-1)&s) {
            if(terms(s)==1) {
                if(!terms(t) && bits(t)+1==bits(s)) {
                    assert(index(t)==index(s));
                    binary++;
                }
            } else {
                assert(index(t)<index(s));
                ordinary++;
            }
        }
    }
    std::vector<P> points;
    for(int m=1;m<16;m++) points.push_back({m&1,(m>>1)&1,(m>>2)&1,(m>>3)&1});
    std::set<W> planes;
    for(auto x:points) for(auto y:points) if(x!=y) {
        W a=wedge(x,y);
        assert(!Q(a));
        if(*std::find_if(a.begin(),a.end(),[](int v){return v!=0;})<0)
            for(int& v:a) v=-v;
        planes.insert(a);
    }
    assert(planes.size()==55);
    std::vector<I> triples;
    std::vector<int> z;
    int l=0;
    for(auto a:planes) {
        for(int j=0;j<15;j++) for(int k=0;k<15;k++) {
            triples.push_back({l,j,k});
            z.push_back(!form(a,wedge(points[j],points[k])));
        }
        l++;
    }
    I n{l,15,15};
    Groups g,w;
    for(int i=0;i<3;i++) for(int j=0;j<n[i];j++) {
        g[i].push_back(0);
        w[i].push_back(1+(j*7+i)%5);
    }
    int changed=0,cancelled=0;
    std::vector<int> last;
    for(int step=0;step<=18;step++) {
        int r=(step+2)%3;
        if(step) for(int j=0;j<n[r];j++)
            g[r][j]=(j*13)%n[r] % (2<<(step-1)/3);
        std::array<std::vector<int>,8> u;
        std::vector<int> residual(z.size());
        for(int mask=0;mask<8;mask++) {
            auto key=[&](I x) {
                for(int i=0;i<3;i++) if(mask>>i&1) x[i]=g[i][x[i]];
                return id(x);
            };
            std::vector<int> all(z.size(),1);
            for(I x:triples) all[key(x)]&=z[id(x)];
            for(I x:triples) {
                int v=all[key(x)];
                u[mask].push_back(v);
                residual[id(x)]+=(bits(mask)%2?-v:v);
            }
        }
        std::vector<int> delta(z.size(),99);
        for(I x:triples) {
            int a=id(x);
            if(residual[a]) assert(z[a]);
            if(step) {
                int d=residual[a]-last[a];
                I key=x;
                key[r]=g[r][x[r]];
                int& value=delta[id(key)];
                assert(value==99 || value==d);
                value=d;
                changed+=d!=0;
            }
        }
        for(int i=0;i<3;i++) {
            std::vector<int> mass(z.size()),partial(z.size());
            for(I x:triples) {
                I key=x;
                key[i]=0;
                int a=id(x),b=id(key);
                if(z[a]&&!u[1<<i][a]) partial[b]+=w[i][x[i]];
                bool witness=false;
                for(int m=0;m<8;m++) if(!(m>>i&1))
                    witness|=u[m][a]&&!u[m|(1<<i)][a];
                if(residual[a]) {
                    assert(witness);
                    mass[b]+=w[i][x[i]];
                } else if(witness) cancelled++;
            }
            int q=*std::max_element(partial.begin(),partial.end());
            assert(*std::max_element(mass.begin(),mass.end())<=49*q);
        }
        last=residual;
    }
    for(int v:last) assert(!v);
    assert(changed && cancelled);
    std::cout<<"coordinate drops "<<ordinary<<" binary children "<<binary
             <<"\nplanes "<<planes.size()<<" triples "<<z.size()
             <<" stages 19 changes "<<changed<<" cancellations "<<cancelled<<"\n";
}
