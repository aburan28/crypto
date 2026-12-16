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
        for(int i=0;i<q;i++)for(int j=0;j<q;j++){
            Z actual=0;
            for(int z=2;z<p;z++)actual+=c[i][z]*c[j][p+1-z]/R(q);
            Z model=g[i]*g[j]*std::conj(g[at(i+j)])*(R(q)*q/p);
            check(actual,model+(i==0&&j==0?R(q)/p:0));
        }
        int cases=0,removed=0;
        for(int seed=0;seed<8;seed++){
            W u(q),v(q),A(q),B(q);
            for(int i=0;i<q;i++){
                u[i]=seed==0?1:((i*i+3*i+seed)%7)/6.L;
                v[i]=seed==0?1:((i*i+i+seed)%11)/10.L;
            }
            R x=moment(u,1),y=moment(v,1);
            Vec f(p),b(p),P=fourier(u),Q=fourier(v);
            R K=seed%2?std::pow(R(p),0.25L):1;
            R total=0;
            for(int z=2;z<p;z++){
                f[z]=phase(z*z+seed*z,p)*R(1+(z+seed)%5);
                total+=std::norm(f[z]);
            }
            for(int z=2;z<p;z++){
                f[z]/=sqrtl(total);
                if(std::norm(f[z])<=sqrtl(K)/q)b[z]=f[z];
                else removed++;
            }
            R mass=0,orig=0;
            for(int i=0;i<q;i++)for(int j=0;j<q;j++){
                Z full=0,cut=0;
                for(int z=2;z<p;z++){
                    Z e=c[i][z]*c[j][p+1-z];
                    full+=f[z]*e;
                    cut+=b[z]*e;
                }
                orig+=u[i]*v[j]*std::norm(full)/q;
                mass+=u[i]*v[j]*std::norm(cut)/q;
                A[i]+=v[j]*std::norm(cut)/q;
                B[j]+=u[i]*std::norm(cut)/q;
            }
            Z loss=0;
            for(int z=2;z<p;z++)for(int w=2;w<p;w++){
                int r=z*inv[w]%p,t=(p+1-z)*inv[p+1-w]%p;
                loss+=(f[z]*std::conj(f[w])-b[z]*std::conj(b[w]))*P[r]*Q[t]/R(q);
            }
            check(loss,orig-mass);
            Vec PA=fourier(A),PB=fourier(B);
            for(int z=2;z<p;z++){
                assert(std::norm(PA[z])<=K*y+1e-9L);
                assert(std::norm(PB[z])<=K*x+1e-9L);
            }
            R r1=0,r2=0,eu=0,ev=0;
            W r(q);
            for(int t=0;t<q;t++){
                R s=0,d=0;
                for(int j=0;j<q;j++){
                    int i=at(t+j);
                    r[t]+=u[i]*v[j]*sqrtl(A[i]*B[j]);
                    s+=u[i]*B[j];
                    d+=A[i]*v[j];
                }
                assert(r[t]*r[t]<=s*d+1e-9L);
                eu+=s*s;
                ev+=d*d;
                r1+=r[t];
                r2+=r[t]*r[t];
            }
            assert(r1<=mass*sqrtl(x*y)+1e-9L);
            assert(r2<=sqrtl(eu*ev)+1e-9L);
            assert(eu<=x*x*(x*x/q+K)+1e-9L);
            assert(ev<=y*y*(y*y/q+K)+1e-9L);
            W m=ret(u),n=ret(v);
            R overlap=0;
            for(int j=0;j<q;j++)
                overlap+=(m[j]-moment(m,1)/q)*(n[at(-j)]-moment(n,1)/q);
            R x2=moment(u,2),y2=moment(v,2),x3=moment(u,3),y3=moment(v,3);
            R D=q*q*(x*x*x*y3+y*y*y*x3)-x*x*x*y*y*y+3*x*(q*x2-x*x)*y*(q*y2-y*y);
            R H=R(p)/std::pow(R(q),6)*(D+q*q*q*x*y*overlap)-x3*y3/q/q;
            Z avg=0;
            R upper=0;
            for(int t=0;t<q;t++){
                Mat U(q,Vec(q)),G(q,Vec(q));
                for(int i=0;i<q;i++)for(int j=0;j<q;j++)
                    U[i][j]=sqrtl(v[i]*u[j])*std::conj(g[at(t+i-j)]);
                for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++)
                    G[i][j]+=U[i][k]*std::conj(U[j][k]);
                Z trace=0;
                for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++)
                    trace+=G[i][j]*G[j][k]*G[k][i];
                avg+=trace/R(q);
                upper+=r[t]*std::pow(std::abs(trace),1.L/6);
            }
            check(avg,H);
            assert(mass*(mass-R(q)/p)<=upper+1e-9L);
            assert(std::pow(std::max(0.L,mass-R(q)/p)/sqrtl(x*y),8)
                   <=H*sqrtl((1+q*K/x/x)*(1+q*K/y/y))+1e-9L);
            cases++;
        }
        std::cout<<"prime "<<p<<" pairs "<<cases<<" shifts "<<cases*q<<" removed "<<removed<<"\n";
    }
    std::cout<<"normalized error below 1e-9\n";
}
