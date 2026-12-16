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
        int grids=0,weights=0;
        for(int seed=0;seed<32;seed++){
            std::vector<int> A,B,C,D;
            for(int z=2;z<p;z++){
                if(!seed||(z*z+seed)%7<4)A.push_back(z);
                if(!seed||(3*z+seed)%11<6)B.push_back(z);
                if(!seed||(z*z+z+seed)%9<6)C.push_back(z);
                if(!seed||(z+seed)%5<3)D.push_back(z);
            }
            int edges=0,paths=0,hits=0;
            for(int z:A){
                int count=0;
                for(int w:B)if(w!=z){
                    int r=w*inv[z]%p,t=(p+1-w)*inv[p+1-z]%p;
                    if(std::count(C.begin(),C.end(),r)&&std::count(D.begin(),D.end(),t))count++;
                }
                edges+=count;
                paths+=count*count;
            }
            for(int r:C)for(int t:D)for(int w:B)for(int v:B)
                if((w*inv[r]+(p+1-v)*inv[t])%p==1)hits++;
            assert(edges*edges<=int(A.size())*paths && paths<=hits);
            assert(hits<=R(C.size()*D.size()*B.size()*B.size())/p
                         +sqrtl(R(p*C.size()*D.size()*B.size()*B.size()))+1e-9L);
            grids++;
        }
        auto test=[&](const W& a){
            R x=moment(a,1);
            if(x<2)return;
            W m=ret(a);
            R k=moment(m,1)>1e-15L?moment(ret(m),1)/x:0;
            Vec f=fourier(a),g=fourier(m);
            f[1]=g[1]=0;
            for(int i=2;i<p;i++){
                f[i]/=sqrtl(q*x);
                g[i]/=sqrtl(q*x);
            }
            R K=std::min(x,q/x);
            Vec b=f;
            for(Z& v:b)if(std::norm(v)>sqrtl(K)/q)v=0;
            Vec proj(p),tail(p);
            Mat M(p,Vec(p));
            R h=0,fourth=0;
            for(int z=2;z<p;z++){
                h+=std::norm(b[z]);
                fourth+=std::norm(b[z])*std::norm(b[z]);
                for(int w=2;w<p;w++)if(w!=z){
                    int r=w*inv[z]%p,t=(p+1-w)*inv[p+1-z]%p;
                    M[r][t]=b[z]*std::conj(b[w]);
                    proj[t]+=M[r][t]*b[r];
                    tail[t]+=(f[z]-b[z])*std::conj(f[w])*f[r]
                            +b[z]*std::conj(f[w]-b[w])*f[r]
                            +b[z]*std::conj(b[w])*(f[r]-b[r]);
                }
            }
            R err=0,cross=0,absCross=0;
            Z inner=0;
            for(int r=1;r<p;r++){
                check(proj[r]+tail[r],g[r]);
                inner+=proj[r]*std::conj(g[r]);
                Z C=0;
                for(int t=1;t<p;t++){
                    int s=t*inv[r]%p;
                    C+=g[t]*g[s];
                    err+=std::norm(M[r][t]-std::conj(b[r])*(g[t]+std::conj(g[s])));
                }
                cross+=std::norm(b[r])*C.real();
                absCross+=std::norm(b[r])*std::abs(C);
            }
            check(err,h*h-fourth+2*h*k+2*cross-4*inner.real());
            assert(absCross<=std::pow(K,-0.25L)+1e-9L);
            weights++;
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
        }
        std::cout<<"prime "<<p<<" grids "<<grids<<" weights "<<weights<<"\n";
    }
    std::cout<<"normalized error below 1e-9\n";
}
