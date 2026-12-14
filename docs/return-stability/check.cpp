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
        auto phase=[](int a,int m){return std::polar(1.L,2*acosl(-1.L)*a/m);};
        std::vector<int> log(p),inv(p);
        for(int g=2;g<p;g++){
            int x=1,i=0;
            do{log[x]=i++;x=x*g%p;}while(x!=1);
            if(i==q)break;
        }
        for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
        Mat c(q,Vec(p));
        for(int i=0;i<q;i++)for(int z=1;z<p;z++)c[i][z]=phase(i*log[z],q);
        using W=std::vector<R>;
        auto moment=[](const W& a,int k){
            R z=0;
            for(R v:a)z+=std::pow(v,k);
            return z;
        };
        auto fourier=[&](const W& a){
            Vec P(p);
            for(int i=0;i<q;i++)for(int z=1;z<p;z++)P[z]+=a[i]*c[i][z];
            return P;
        };
        auto ret=[&](const W& a){
            Vec P=fourier(a);
            R x=moment(a,1),mx=0;
            W m(q);
            for(int j=0;j<q;j++)for(int i=0;i<q;i++){
                Z z=0;
                for(int r=2;r<p;r++)z+=P[r]*std::conj(c[i][r])*c[j][p+1-r];
                m[j]+=a[i]*std::norm(z)/(q*q*x);
            }
            check(moment(m,1),moment(a,2)-x*x/q);
            Vec M=fourier(m);
            for(int z=2;z<p;z++)mx=std::max(mx,std::abs(P[z]));
            for(int t=2;t<p;t++){
                Z z=0;
                for(int r=2;r<p;r++){
                    int s=(1+t*(r-1))%p;
                    if(s)z+=P[r]*std::conj(P[s])*P[s*inv[r]%p]/(q*x);
                }
                check(M[t],z);
                assert(std::abs(M[t])<=mx+1e-9L);
            }
            return m;
        };
        int cases=0,affine=0;
        auto test=[&](const W& a){
            R x=moment(a,1);
            if(x<2)return;
            W m=ret(a);
            R k=moment(m,1)>1e-15L?moment(ret(m),1)/x:0;
            assert(k<=0.9999L);
            Vec f=fourier(a),G=fourier(m);
            W mu(p);
            f[1]=G[1]=0;
            for(int i=2;i<p;i++){
                f[i]/=sqrtl(q*x);
                G[i]/=sqrtl(q*x);
                mu[i]=std::norm(f[i]);
            }
            Mat D(p,Vec(p));
            for(int z=2;z<p;z++)for(int w=2;w<p;w++)if(z!=w){
                int r=w*inv[z]%p,t=(p+1-w)*inv[p+1-z]%p;
                D[r][t]=f[z]*std::conj(f[w]);
            }
            R err=0,g2=0,defect=0,sym=0;
            for(int t=1;t<p;t++){
                Z v=0;
                for(int r=1;r<p;r++)v+=D[r][t]*f[r];
                check(v,G[t]);
                g2+=std::norm(G[t]);
            }
            check(g2,k);
            for(int r=1;r<p;r++){
                R corr=0;
                for(int z=1;z<p;z++)corr+=mu[z]*mu[r*z%p];
                defect+=std::abs(corr-mu[r]);
                for(int t=1;t<p;t++){
                    int u=t*inv[r]%p;
                    check(D[r][t],std::conj(D[inv[r]][u]));
                    err+=std::norm(D[r][t]-std::conj(f[r])*G[t]);
                    sym+=mu[r]*std::norm(G[t]-std::conj(G[u]));
                }
            }
            R h=moment(mu,1);
            check(err,h*h-moment(mu,2)-(2-h)*k);
            assert(sym<=4*err+1e-9L);
            assert(defect<=2*sqrtl(1-k)+2*(1-k)+1e-9L);
            cases++;
        };
        if(q<=10)for(int mask=0;mask<(1<<q);mask++){
            W a(q);
            for(int i=0;i<q;i++)a[i]=(mask>>i)&1;
            test(a);
        }
        for(int seed=0;seed<12;seed++){
            W a(q);
            for(int i=0;i<q;i++)a[i]=((i*i+3*i+seed)%13)/12.L;
            test(a);
        }
        for(int h=1;h<q;h++)if(q%h==0){
            W H(p),a(q);
            for(int i=1;i<p;i++)H[i]=(log[i]%(q/h)==0);
            for(int i=0;i<q;i++)a[i]=(i%h==0);
            test(a);
            for(int t=2;t<p;t++){
                int n=0;
                for(int z=1;z<p;z++)if(H[z]&&H[(1+t*(z-1))%p])n++;
                assert((2*n-h)*(2*h-1)<=h*h);
                affine++;
            }
        }
        std::cout<<"prime "<<p<<" weights "<<cases<<" affine tests "<<affine<<"\n";
    }
    std::cout<<"normalized error below 1e-9\n";
}
