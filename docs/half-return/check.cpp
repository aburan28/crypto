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
        int cases=0,twists=0;
        auto test=[&](const W& a){
            R x=moment(a,1);
            if(x<2)return;
            W m=ret(a);
            R k=moment(m,1)>1e-15L?moment(ret(m),1)/x:0;
            Vec f=fourier(a),G=fourier(m);
            W mu(p);
            f[1]=G[1]=0;
            R d=0;
            for(int i=2;i<p;i++){
                d=std::max(d,std::abs(f[i])/x);
                f[i]/=sqrtl(q*x);
                G[i]/=sqrtl(q*x);
                mu[i]=std::norm(f[i]);
            }
            Mat D(p,Vec(p));
            for(int z=2;z<p;z++)for(int w=2;w<p;w++)if(z!=w){
                int r=w*inv[z]%p,t=(p+1-w)*inv[p+1-z]%p;
                D[r][t]=f[z]*std::conj(f[w]);
            }
            R err=0,l1=0,bound=0,dual=0,full=0,mean=moment(m,1)/q;
            R h=moment(mu,1);
            for(int r=1;r<p;r++){
                Z C=0,F=0;
                for(int t=1;t<p;t++){
                    int s=t*inv[r]%p;
                    Z L=G[t]+std::conj(G[s]),M=std::conj(f[r])*L;
                    err+=std::norm(D[r][t]-M);
                    l1+=std::abs(std::norm(D[r][t])-std::norm(M));
                    full+=std::abs(R(q)*std::norm(L)-1)/(q*q);
                    C+=G[t]*G[s];
                }
                for(int j=0;j<q;j++)F+=c[j][r]*(m[j]-mean)*(m[(q-j)%q]-mean)/x;
                check(C,F);
                bound+=mu[r]*std::abs(C);
                dual+=mu[r]*C.real();
            }
            check(err,h*h-moment(mu,2)+2*h*k+2*dual-4*k);
            assert(bound<=d+1e-9L && k<=0.5L+d+1e-9L);
            assert(l1<=(1+sqrtl(2*h*k+2*dual+1e-15L))*sqrtl(err)+1e-9L);
            assert(1-full<=2*(1/sqrtl(x)+sqrtl(2*full)+sqrtl(full/2))+1e-9L);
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
        for(int n=1;n<q;n++)if(q%n==0){
            W a(q);
            for(int i=0;i<q;i++)a[i]=(i%n==0);
            test(a);
            W m=ret(a);
            R x=moment(a,1);
            Vec g=fourier(m);
            g[1]=0;
            for(Z& v:g)v/=sqrtl(q*x);
            for(int t=2;t<p;t++){
                int hits=0;
                for(int z=1;z<p;z++)if(log[z]%(q/n)==0){
                    int w=(1+t*(z-1))%p;
                    if(w && log[w]%(q/n)==0)hits++;
                }
                assert(hits<=R(n*n)/q+sqrtl(p));
            }
            for(int j=0;j<q;j+=n){
                Z direct=0,factored=0;
                for(int r=1;r<p;r++)if(log[r]%(q/n)==0)
                    for(int t=2;t<p;t++)if(r!=t){
                        int z=(p+1-t)*inv[(r+p-t)%p]%p;
                        direct+=c[j][z]*g[t]*g[t*inv[r]%p]/R(n);
                    }
                for(int l=0;l<q;l+=n){
                    Z u=0,v=0;
                    for(int t=2;t<p;t++){
                        Z phase1=c[l][t]*c[j][p+1-t];
                        u+=phase1*g[t];
                        v+=std::conj(phase1)*g[t];
                    }
                    factored+=u*v/R(q);
                    if(j)assert(std::abs(u)<=sqrtl(p*x/q)+1e-9L);
                }
                check(direct,factored);
                if(j)assert(std::abs(direct)<=p*x/q/n+1e-9L);
                twists++;
            }
        }
        std::cout<<"prime "<<p<<" weights "<<cases<<" twists "<<twists<<"\n";
    }
    std::cout<<"normalized error below 1e-9\n";
}
