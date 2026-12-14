#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <iostream>
#include <set>
#include <vector>
using Z=std::complex<long double>;
using Mat=std::vector<std::vector<Z>>;
using Groups=std::vector<std::vector<int>>;
int main(){
    for(int p:{7,13,19,31,43}){
        auto mod=[&](int x){return (x%p+p)%p;};
        auto inv=[&](int x){
            for(int i=1;i<p;i++) if(mod(i*x)==1)return i;
            assert(false);return 0;
        };
        std::vector<Z> chi;
        Groups u(3),s(4);
        std::set<int> D;
        for(int x=0;x<p;x++){
            chi.push_back(std::polar(1.L,2*acosl(-1.L)*x/p));
            u[(x*x+x+2)%3].push_back(x);
            s[(x*x+3*x+1)%4].push_back(x);
            if(x>1 && (x*x%p)%2)D.insert(x);
        }
        int m=D.size();
        assert(m);
        auto project=[&](const Groups& g){
            Mat P(p,std::vector<Z>(p));
            for(auto& part:g) if(!part.empty()){
                std::vector<Z> f(p);
                for(int a=0;a<p;a++)for(int x:part)f[a]+=chi[mod(-a*x)];
                for(int a=0;a<p;a++)for(int b=0;b<p;b++)
                    P[a][b]+=f[a]*std::conj(f[b])/(p*(long double)part.size());
            }
            return P;
        };
        Mat P=project(u),Q=project(s);
        // Trace by explicit conditional means in physical coordinates.
        long double direct=0;
        for(auto& part:s) if(!part.empty()){
            std::set<int> S(part.begin(),part.end());
            for(auto& U:u) if(!U.empty())for(int v=0;v<p;v++){
                long double sum=0;
                for(int a:U)for(int r:D)
                    sum+=int(S.count(mod(r*a+(1-r)*v)))-(long double)S.size()/p;
                direct+=sum*sum/(m*U.size()*p*S.size());
            }
        }
        Z diag=0,off=0;
        for(int d=0;d<p;d++)for(int a=0;a<p;a++)for(int x=0;x<p;x++){
            int y=mod(x+d),b=mod(a+d);
            if(!x || !y)continue;
            if(!D.count(mod(a*inv(x))) || !D.count(mod(b*inv(y))))continue;
            (d?off:diag)+=P[b][a]*Q[x][y]/(long double)m;
        }
        assert(std::abs(diag+off-direct)<1e-11L);
        // Count all paths in K_1 and recover their middle vertices.
        std::vector<std::vector<int>> rows(p);
        int edges=0,paths=0;
        for(int x=1;x<p-1;x++)for(int a=0;a<p;a++)
            if(D.count(mod(a*inv(x))) && D.count(mod((a+1)*inv(x+1)))) {
                rows[a].push_back(x);edges++;
            }
        assert(edges==m*(m-1));
        std::set<std::vector<int>> seen;
        for(int a=0;a<p;a++)for(int x:rows[a])for(int y:rows[a]){
            int r=mod(a*inv(x)),t=mod((a+1)*inv(y+1));
            int k=mod(r*inv(t)),c=mod(inv(t)-1);
            assert(mod(k*x+c)==y && mod(r*x)==a);
            assert(seen.insert({x,y,k,c}).second);
            paths++;
        }
        // Fourier diagonal and popular-difference incidence injection.
        std::vector<int> A;
        for(int a=1;a<p;a++){
            Z coeff=0;
            for(auto& part:u) if(!part.empty())for(int i:part)for(int j:part)
                coeff+=chi[mod(-a*(i-j))]/(long double)(p*part.size());
            assert(std::abs(coeff-P[a][a])<1e-12L);
            if(coeff.real()>0.5L/p) A.push_back(a);
        }
        seen.clear();
        for(int a:A)for(int b:A)for(int r:D){
            int x=mod(a*inv(r)),t=mod(a-b);
            assert(mod(r*x-t)==b && seen.insert({x,b,r,t}).second);
        }
        std::cout<<"prime "<<p<<" ratios "<<m<<" trace "<<direct
                 <<" paths "<<paths<<" difference incidences "<<seen.size()<<"\n";
    }
}
