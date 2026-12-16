#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>
using R=long double;
using Z=std::complex<R>;
using Vec=std::vector<Z>;
using Mat=std::vector<Vec>;
R maxerr=0;
void check(Z a,Z b){
    R e=std::abs(a-b)/(1+std::abs(b));
    maxerr=std::max(maxerr,e);
    assert(e<1e-9L);
}
int main(){
    for(int p:{7,11,17,29,43}){
        int q=p-1;
        auto at=[&](int i){return (i%q+q)%q;};
        auto phase=[](int a,int m){return std::polar(1.L,2*acosl(-1.L)*a/m);};
        std::vector<int> log(p),inv(p);
        for(int g=2;g<p;g++){
            int x=1,i=0;
            do{log[x]=i++;x=x*g%p;}while(x!=1);
            if(i==q)break;
        }
        for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
        Mat c(q,Vec(p));
        Vec g(q);
        for(int a=0;a<q;a++)for(int z=1;z<p;z++){
            c[a][z]=phase(a*log[z],q);
            g[a]+=c[a][z]*phase(z,p)/R(q);
        }
        int cases=0;
        for(int seed=0;seed<8;seed++){
            std::vector<int> A,B;
            for(int i=0;i<q;i++){
                if(seed==0 || (seed==1 ? i==1 : (i*i+i+seed)%7<4))A.push_back(i);
                if(seed==0 || (seed==1 ? i==3 : (i*i+3*i+seed)%11<6))B.push_back(i);
            }
            if(A.empty()||B.empty())continue;
            auto sums=[&](const std::vector<int>& S){
                Vec a(p);
                for(int i:S)for(int z=1;z<p;z++)a[z]+=c[i][z];
                return a;
            };
            Vec a=sums(A),b=sums(B);
            R x=A.size(),y=B.size();
            auto returns=[&](const std::vector<int>& S,const Vec& w){
                std::vector<R> m(q);
                for(int j=0;j<q;j++)for(int i:S){
                    Z z=0;
                    for(int r=2;r<p;r++)z+=w[r]*std::conj(c[i][r])*c[j][p+1-r];
                    m[j]+=std::norm(z)/(q*q*S.size());
                }
                R total=0;
                for(R v:m){assert(v<=1+1e-9L);total+=v;}
                check(total,R(S.size())*(1-R(S.size())/q));
                return m;
            };
            auto m=returns(A,a),n=returns(B,b);
            R overlap=0;
            for(int i=0;i<q;i++)overlap+=(m[i]-x*(1-x/q)/q)*(n[at(-i)]-y*(1-y/q)/q);
            auto cross=[&](const Vec& w){
                Vec C(p);
                for(int r=2;r<p;r++)for(int s=2;s<p;s++)if(r!=s)
                    C[(p+1-s)*inv[p+1-r]%p]+=w[r]*std::conj(w[s])*w[s*inv[r]%p];
                return C;
            };
            Vec u=cross(a),v=cross(b);
            Z corr=0;
            for(int i=2;i<p;i++)corr+=u[i]*v[i];
            check(corr/R(q*q*q)/x/y,overlap);
            Z avg=0;
            for(int t=0;t<q;t++){
                Mat H(q,Vec(q));
                for(int i:B)for(int j:B)for(int k:A)
                    H[i][j]+=std::conj(g[at(t+i-k)])*g[at(t+j-k)];
                for(int i:B)for(int j:B)for(int k:B)
                    avg+=H[i][j]*H[j][k]*H[k][i]/R(q);
            }
            R D=x*x*x*q*q*y+y*y*y*q*q*x-x*x*x*y*y*y+3*x*x*(q-x)*y*y*(q-y);
            R predicted=R(p)/std::pow(R(q),6)*(D+corr.real())-x*y/q/q;
            check(avg,predicted);
            cases++;
        }
        std::cout<<"prime "<<p<<" pairs "<<cases<<" shifts "<<cases*q<<"\n";
    }
    std::cout<<"normalized error below 1e-9\n";
}
