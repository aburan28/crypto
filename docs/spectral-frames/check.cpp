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
        Mat third(q,Vec(q)),sum(q,Vec(q));
        R cap=0,peak=0;
        for(int i=0;i<q;i++)for(int j=0;j<q;j++){
            third[j][at(-i-j)]=E[i][j];
            cap=std::max(cap,T[i][j].real());
        }
        for(Z z:f)peak=std::max(peak,std::abs(z));
        auto square=[](const Mat& X){
            int n=X.size();
            Mat Y(n,Vec(n));
            for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)
                Y[i][j]+=X[i][k]*std::conj(X[j][k]);
            return Y;
        };
        auto inner=[](const Mat& X,const Mat& Y){
            Z s=0;
            for(size_t i=0;i<X.size();i++)for(size_t j=0;j<X.size();j++)
                s+=X[i][j]*std::conj(Y[i][j]);
            return s;
        };
        auto apply=[&](const Mat& X,const Vec& a,bool transpose){
            Vec b(q);
            for(int i=0;i<q;i++)for(int j=0;j<q;j++)
                b[i]+=(transpose?X[j][i]:X[i][j])*a[j];
            return b;
        };
        auto normalize=[](Vec& v){
            R n=0;
            for(Z z:v)n+=std::norm(z);
            n=sqrtl(n);
            assert(n>0);
            for(Z& z:v)z/=n;
            return n;
        };
        R total=0,sixth=0;
        std::vector<Mat> cubes;
        for(int frame=0;frame<3;frame++){
            const Mat& X=frame==0?E:(frame==1?alt:third);
            R L=gram(X);
            assert(std::abs(L-gram(E))<=peak*peak+1e-9L);
            Mat Y=square(X),Z3(q,Vec(q)),pull(q,Vec(q));
            for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++)
                Z3[i][j]+=Y[i][k]*X[k][j];
            for(int i=0;i<q;i++)for(int j=0;j<q;j++){
                pull[i][j]=Z3[frame==2?j:i][frame?at(-i-j):j];
                sum[i][j]+=pull[i][j];
            }
            check(inner(E,pull),L);
            check(inner(pull,pull),inner(Y,square(Y)));
            total+=L;
            sixth+=inner(pull,pull).real();
            cubes.push_back(pull);
            Vec a(q),b(q);
            for(int i=0;i<q;i++)a[i]=R(i*i+1);
            for(int step=0;step<500;step++){
                a=apply(Y,a,false);
                normalize(a);
            }
            b=apply(X,a,true);
            R sigma=normalize(b);
            Vec res=apply(X,b,false);
            R eps=0,ma=0,mb=0;
            for(int i=0;i<q;i++){
                eps+=std::norm(res[i]-sigma*a[i]);
                ma=std::max(ma,std::abs(a[i]));
                mb=std::max(mb,std::abs(b[i]));
            }
            for(int z=1;z<p;z++){
                Z fa=0,fb=0;
                for(int i=0;i<q;i++){fa+=a[i]*c[i][z];fb+=b[i]*c[i][z];}
                assert(sigma*std::abs(fa)/sqrtl(q)<=peak+sqrtl(eps)+1e-9L);
                assert(sigma*std::abs(fb)/sqrtl(q)<=peak+1e-9L);
                assert(sigma*ma<=sqrtl(cap)+sqrtl(eps)+1e-9L);
                assert(sigma*mb<=sqrtl(cap)+1e-9L);
                Vec test(q);
                for(int i=0;i<q;i++)for(int j=0;j<q;j++)
                    test[i]+=a[i]*b[at(-i-j)]*c[j][z];
                R n=0;
                for(Z v:test)n+=std::norm(v);
                check(n,std::norm(fb));
            }
        }
        R cross=0;
        for(int i=0;i<3;i++)for(int j=0;j<i;j++)cross+=2*inner(cubes[i],cubes[j]).real();
        check(inner(sum,sum),sixth+cross);
        check(inner(E,sum),total);
        assert(total*total<=hs*(sixth+cross)+1e-9L);
        std::cout<<"prime "<<p<<" frames 3 shear modes "<<3*q<<"\n";
    }
    std::cout<<"normalized error below 1e-9\n";
}
