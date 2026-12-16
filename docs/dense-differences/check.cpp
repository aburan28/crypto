#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>
using C=std::complex<long double>;
using Vec=std::vector<C>;
using Real=long double;
Real err=0;
void same(C x,C y) {
    err=std::max(err,std::abs(x-y));
    assert(std::abs(x-y)<1e-10L);
}
int main(){
    for(int p:{7,13,19,31,43}){
        auto mod=[&](int a){return (a%p+p)%p;};
        auto phase=[](int a,int n){return std::polar(1.L,2*acosl(-1.L)*a/n);};
        std::vector<int> log(p),inv(p);
        for(int g=2;g<p;g++){
            int x=1,k=0;
            do {log[x]=k++;x=x*g%p;} while(x!=1);
            if(k==p-1)break;
        }
        std::vector<Vec> ch(p-1,Vec(p));
        for(int x=1;x<p;x++){
            for(int j=1;j<p;j++)if(x*j%p==1)inv[x]=j;
            for(int k=0;k<p-1;k++)ch[k][x]=phase(k*log[x],p-1);
        }
        std::vector<std::vector<int>> blocks(4);
        for(int x=0;x<p;x++)blocks[(x*x+2*x+3)%4].push_back(x);
        std::vector<Vec> R(p,Vec(p));
        for(auto& B:blocks)if(!B.empty()){
            Vec f(p);
            for(int s=0;s<p;s++)for(int x:B)f[s]+=phase(-s*x,p);
            for(int a=0;a<p;a++)for(int b=0;b<p;b++)
                R[a][b]+=f[a]*std::conj(f[b])/(p*Real(B.size()));
        }
        int tests=0;

        for(int k=0;k<p-1;k++){
            auto& chi=ch[k];
            Real energy=0;
            for(int d=1;d<p;d++){
                C sum=0;
                for(int a=1;a<p-1;a++)
                    sum+=std::conj(R[d*a%p][d*(a+1)%p])*chi[a]*std::conj(chi[a+1]);
                energy+=std::norm(sum)/p;
            }
            std::vector<Real> F(p);
            Real total=0,ss=0;
            for(int x=0;x<p;x++){
                C diag=0;
                for(int a=0;a<p;a++)for(int b=0;b<p;b++)
                    diag+=std::conj(chi[a])*R[a][b]*chi[b]*phase((a-b)*x,p)/Real(p);
                for(auto& B:blocks)if(!B.empty()){
                    C sum=0;
                    for(int t:B)sum+=k?chi[mod(x-t)]:C((x==t)-1.L/p);
                    F[x]+=std::norm(sum)/(B.size()*(k?Real(p):1.L));
                }
                same(diag,F[x]);
                total+=F[x];ss+=F[x]*F[x];
            }
            same(energy,ss-total*total/p);
            if(k){
                std::vector<int> order;
                for(int x=0;x<p;x++)order.push_back(x);
                std::sort(order.begin(),order.end(),[&](int i,int j){return F[i]>F[j];});
                order.resize(int(std::ceil(std::sqrt(p))));
                Real lhs=0,rhs=0;
                for(int x:order){
                    lhs+=F[x];
                    for(int y:order)for(auto& B:blocks)if(!B.empty()){
                        C sum=0;
                        for(int t:B)sum+=chi[mod(x-t)]*std::conj(chi[mod(y-t)]);
                        rhs+=std::norm(sum)/(p*Real(B.size()));
                    }
                }
                assert(lhs*lhs<=rhs+1e-10L);
            }
            for(int j=0;j<p-1;j++){
                Vec atom(p);
                for(int x=0;x<p;x++)atom[x]=chi[x]*ch[j][mod(1-x)]/std::sqrt(Real(p));
                auto& prod=ch[(k+j)%(p-1)];
                for(int a=1;a<p-1;a++)for(int s=1;s<p-1;s++){
                    C value=atom[a*inv[s]%p]*std::conj(atom[(a+1)*inv[s+1]%p]);
                    C fact=chi[a]*std::conj(chi[a+1]*prod[s])*prod[s+1]/Real(p);
                    same(value,a==s?C(0):fact);
                }
                tests++;
            }
        }
        std::cout<<"prime "<<p<<" characters "<<p-1<<" products "<<tests
                 <<" block inequality checked"<<"\n";
    }
    std::cout<<"all absolute errors below 1e-10\n";
}
