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
        int cases=0;
        for(int seed=0;seed<4;seed++){
            W a(q),b(q);
            for(int i=0;i<q;i++){
                a[i]=((i*i+3*i+seed)%7)/6.L;
                b[i]=((i*i+i+seed)%11)/10.L;
            }
            for(int level=0;level<3;level++){
                W m=ret(a),n=ret(b),rev=ret(inverse(a));
                R x=moment(a,1),y=moment(b,1);
                R x2=moment(a,2),y2=moment(b,2),x3=moment(a,3),y3=moment(b,3);
                R overlap=0,energy=0;
                for(int i=0;i<q;i++){
                    check(rev[i],m[at(-i)]);
                    overlap+=(m[i]-moment(m,1)/q)*(n[at(-i)]-moment(n,1)/q);
                    R r=0;
                    for(int j=0;j<q;j++)r+=a[at(i+j)]*b[j];
                    energy+=r*r;
                }
                Vec A=fourier(a),B=fourier(b);
                R dual=0;
                for(int z=1;z<p;z++)dual+=std::norm(A[z]*B[z])/q;
                check(energy,dual);
                Z avg=0;
                for(int t=0;t<q;t++){
                    Mat U(q,Vec(q)),H(q,Vec(q));
                    for(int i=0;i<q;i++)for(int k=0;k<q;k++)
                        U[i][k]=std::sqrt(b[i]*a[k])*std::conj(g[at(t+i-k)]);
                    for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++)
                        H[i][j]+=U[i][k]*std::conj(U[j][k]);
                    for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++)
                        avg+=H[i][j]*H[j][k]*H[k][i]/R(q);
                }
                R D=q*q*(x*x*x*y3+y*y*y*x3)-x*x*x*y*y*y+3*x*(q*x2-x*x)*y*(q*y2-y*y);
                R predicted=R(p)/std::pow(R(q),6)*(D+q*q*q*x*y*overlap)-x3*y3/q/q;
                check(avg,predicted);
                if(level==0)a=inverse(a);
                else a=m;
                b=inverse(n);
                cases++;
            }
        }
        std::cout<<"prime "<<p<<" weighted pairs "<<cases<<" shifts "<<cases*q<<"\n";
    }
    std::cout<<"normalized error below 1e-9\n";
}
