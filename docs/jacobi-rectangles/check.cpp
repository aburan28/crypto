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
R gram(const Mat& m,bool off=false){
    R v=0;
    for(size_t i=0;i<m.size();i++)for(size_t j=0;j<m.size();j++)if(!off||i!=j){
        Z z=0;
        for(size_t k=0;k<m[i].size();k++)z+=m[i][k]*std::conj(m[j][k]);
        v+=std::norm(z);
    }
    return v;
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
        Vec gauss(q),f(p);
        R h=0,fourth=0;
        for(int a=0;a<q;a++)for(int x=1;x<p;x++){
            c[a][x]=phase(a*log[x],q);
            gauss[a]+=c[a][x]*phase(x,p)/sqrtl(p);
        }
        for(int x=2;x<p;x++){
            f[x]=phase(x*x+5*x,p)*R(1+x%4)/(4*sqrtl(p));
            h+=std::norm(f[x]);
            fourth+=std::norm(f[x])*std::norm(f[x]);
        }
        Mat D(q,Vec(q)),K(q,Vec(q)),E(q,Vec(q)),T(q,Vec(q)),alt(q,Vec(q));
        for(int x=2;x<p;x++)for(int y=2;y<p;y++)if(x!=y){
            int r=y*inv[x]%p,t=(p+1-x)*inv[p+1-y]%p;
            assert(D[r-1][t-1]==Z(0));
            D[r-1][t-1]=f[x]*std::conj(f[y]);
        }
        for(int a=1;a<q;a++)for(int s=1;s<q;s++)
            K[a][s]=f[a*inv[s]%p]*std::conj(f[(a+1)*inv[s+1]%p]);
        R hs=0;
        for(int i=0;i<q;i++)for(int j=0;j<q;j++){
            Z z=0,t=0;
            for(int x=2;x<p;x++){
                z+=f[x]*c[i][x]*c[j][p+1-x];
                t+=c[i][x]*c[j][p+1-x];
            }
            if(at(i+j))check(t,sqrtl(p)*gauss[i]*gauss[j]*std::conj(gauss[at(i+j)]));
            T[i][j]=std::norm(z)/q;
            E[i][j]=T[i][j]-h/q;
            hs+=std::norm(E[i][j]);
            alt[i][at(-i-j)]=E[i][j];
        }
        check(hs,h*h-fourth);
        check(gram(E),gram(D));
        check(gram(alt),gram(K));
        check(gram(D,true),gram(K,true));
        for(int l=1;l<q;l++)for(int v=1;v<p;v++){
            Z a=0,b=0;
            for(int j=0;j<q;j++)a+=std::conj(gauss[j])*gauss[at(j+l)]*c[j][v];
            for(int z=1;z<p;z++)b+=c[l][z]*phase((1-v)*z,p)*R(q)/R(p);
            check(a,b);
        }
        int runs=0;
        for(int u=1;u<=5;u++){
            std::vector<int> X,Y,r(q),W(q);
            for(int i=0;i<q;i++){
                if((i*i+i+u)%7<4)X.push_back(i);
                if((i*i+3*i+u)%11<6)Y.push_back(i);
            }
            if(X.empty()||Y.empty())continue;
            for(int i:X)for(int j:Y)r[at(i-j)]++;
            for(int i=0;i<q;i++)for(int j:Y)W[i]+=r[at(i-j)];
            int energy=0,mass=0;
            for(int v:r)energy+=v*v;
            for(int i:X)mass+=W[i];
            assert(mass==energy);
            R total=0;
            for(int t=0;t<q;t++){
                Mat B(Y.size(),Vec(X.size()));
                for(size_t i=0;i<Y.size();i++)for(size_t j=0;j<X.size();j++)
                    B[i][j]=std::conj(gauss[at(t+Y[i]-X[j])]);
                total+=gram(B);
            }
            R x=X.size(),y=Y.size();
            assert(total<=p*(y*x*x+y*y*x)+1e-8L);
            for(int v=1;v<p;v++){
                Z a=0,b=0,w=0;
                for(int i:X)a+=c[i][v];
                for(int j:Y)b+=c[j][v];
                for(int i=0;i<q;i++)w+=R(W[i])*c[i][v];
                check(w,a*std::norm(b));
            }
            runs++;
        }
        std::cout<<"prime "<<p<<" shifts "<<runs*q<<" Jacobi entries "<<q*q<<"\n";
    }
    assert(maxerr<1e-9L);
    std::cout<<"normalized error below 1e-9\n";
}
