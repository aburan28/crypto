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
        auto inverse=[&](W a){
            std::reverse(a.begin()+1,a.end());
            return a;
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
        for(int seed=0;seed<6;seed++){
            W a(q);
            for(int i=0;i<q;i++)a[i]=seed==0?(i%2==0):((i*i+3*i+seed)%7)/6.L;
            R x=moment(a,1);
            W m=ret(a),u=inverse(a),v(q);
            Vec P=fourier(a),f(p),b(p);
            R K=seed%2?std::pow(R(p),0.3L):1;
            for(int z=2;z<p;z++){
                f[z]=P[z]/sqrtl(q*x);
                if(std::norm(f[z])<=sqrtl(K)/q)b[z]=f[z];
                else removed++;
            }
            R mass=0;
            for(int i=0;i<q;i++)for(int j=0;j<q;j++){
                Z B=0;
                for(int z=2;z<p;z++){
                    Z phase1=c[i][z]*c[j][p+1-z];
                    B+=b[z]*phase1;
                }
                v[j]+=u[i]*std::norm(B)/q;
            }
            if(moment(v,1)<1e-14L)continue;
            Vec V=fourier(v),M=fourier(m);
            R diff=0,center=0,energy=0,delta=0;
            for(int t=2;t<p;t++){
                Z exact=0;
                for(int z=2;z<p;z++){
                    int w=(1+t*(z-1))%p;
                    if(w)exact+=b[z]*std::conj(b[w])*P[w*inv[z]%p];
                }
                check(V[t],exact);
                delta=std::max(delta,std::norm(V[t]));
                center+=std::norm(V[t]-M[t])/q;
            }
            assert(delta<=K*x+1e-9L);
            for(int t=0;t<q;t++){
                R r=0;
                for(int j=0;j<q;j++)r+=u[at(t+j)]*v[j];
                energy+=r*r;
                diff+=(v[t]-m[t])*(v[t]-m[t]);
                mass+=v[t]*m[t];
            }
            check(diff,center+std::norm(V[1]-M[1])/q);
            R y=moment(v,1);
            assert(energy<=x*x*y*y/q+K*x*x+1e-9L);
            R x2=moment(u,2),y2=moment(v,2),x3=moment(u,3),y3=moment(v,3);
            W n=ret(v),l=ret(m);
            R overlap=0,dist=0;
            for(int j=0;j<q;j++){
                overlap+=(m[j]-moment(m,1)/q)*(n[j]-moment(n,1)/q);
                R d=y*n[j]-moment(m,1)*l[j];
                dist+=d*d;
            }
            assert(sqrtl(dist)<=4*x*sqrtl(diff)+1e-9L);
            R D=q*q*(x*x*x*y3+y*y*y*x3)-x*x*x*y*y*y+3*x*(q*x2-x*x)*y*(q*y2-y*y);
            R H=R(p)/std::pow(R(q),6)*(D+q*q*q*x*y*overlap)-x3*y3/q/q;
            Z avg=0;
            for(int t=0;t<q;t++){
                Mat U(q,Vec(q)),B(q,Vec(q));
                for(int i=0;i<q;i++)for(int j=0;j<q;j++)
                    U[i][j]=sqrtl(v[i]*u[j])*std::conj(g[at(t+i-j)]);
                for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++)
                    B[i][j]+=U[i][k]*std::conj(U[j][k]);
                for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++)
                    avg+=B[i][j]*B[j][k]*B[k][i]/R(q);
            }
            check(avg,H);
            assert(std::pow(std::max(0.L,mass-R(q)/p),6)<=q*H*energy*x*y+1e-8L);
            cases++;
        }
        std::cout<<"prime "<<p<<" pairs "<<cases<<" shifts "<<cases*q<<" removed "<<removed<<"\n";
    }
    std::cout<<"normalized error below 1e-9\n";
}
