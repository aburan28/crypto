#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>
using Real=long double;
using Z=std::complex<Real>;
using Vec=std::vector<Z>;
using Mat=std::vector<Vec>;
int main(){
    for(int p:{17,31,53,97}){
        auto mod=[p](int x){return (x%p+p)%p;};
        auto phase=[](int x,int n){return std::polar(1.L,2*acosl(-1.L)*x/n);};
        std::vector<int> inv(p),log(p);
        for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
        for(int g=2;g<p;g++){
            int x=1,k=0;
            do{log[x]=k++; x=x*g%p;}while(x!=1);
            if(k==p-1)break;
        }
        auto chi=[&](int k,int x){return x?phase(k*log[x],p-1):Z(0);};
        auto div=[&](int x,int y){return mod(x*inv[mod(y)]);};
        Real root=std::sqrt(Real(p));
        auto kernel=[&](const Vec& f,const Vec& g){
            Mat K(p,Vec(p));
            for(int a=1;a<p-1;a++)for(int s=1;s<p-1;s++)
                K[a][s]=f[div(a,s)]*std::conj(g[div(a+1,s+1)]);
            return K;
        };
        auto dot=[](const Vec& f,const Vec& g){
            Z z=0;
            for(size_t i=0;i<f.size();i++)z+=std::conj(f[i])*g[i];
            return z;
        };
        // Detect proportional rows on the common nondeleted entries.
        // Compare G=t^2 and G=1/t against their symbolic coefficients.
        int polynomial=0,reciprocal=0,privatePole=0;
        for(int mode=0;mode<5;mode++){
            Vec f(p),g(p);
            for(int x=2;x<p;x++){
                if(mode==0){f[x]=phase(x*x,p)/root;g[x]=1/root;}
                if(mode==1)f[x]=g[x]=phase(inv[x],p)/root;
                if(mode==2){f[x]=chi(1,mod(x-2))/root;g[x]=1/root;}
                if(mode>=3){
                    f[x]=chi(1,x)*chi(3,mod(1-x))/root;
                    g[x]=chi(2,x)*chi(mode==3?3:4,mod(1-x))/root;
                }
            }
            auto K=kernel(f,g);
            for(int a=1;a<p-1;a++)for(int b=1;b<p-1;b++){
                bool flat=true;
                Z ref=0;
                for(int s=1;s<p-1;s++){
                    Z v=K[a][s]*std::conj(K[b][s])*Real(p*p);
                    if(std::abs(v)<0.5L)continue;
                    if(std::abs(ref)<0.5L)ref=v;
                    if(std::abs(v-ref)>1e-9L)flat=false;
                }
                assert(std::abs(ref)>0.5L);
                if(mode==0){assert(flat==(mod(a*a-b*b)==0));polynomial+=flat;}
                if(mode==1){assert(flat==(mod(a*(a+1)-b*(b+1))==0));reciprocal+=flat;}
                if(mode==2){assert(flat==(a==b));privatePole+=flat;}
                if(mode==3)assert(flat);
                if(mode==4)assert(flat==(a==b));
            }
        }
        // Use a nonconstant amplitude so conjugation and factors matter.
        Vec f(p);
        for(int x=2;x<p;x++)f[x]=phase(x*x+3*x,p)*Real(1+x%4)/(4*root);
        auto K=kernel(f,f);
        Mat D(p,Vec(p));
        for(int r=2;r<p;r++)for(int z=2;z<p;z++){
            int x=div(1,1+(r-1)*z);
            D[r][z]=Real(p)*f[x]*std::conj(f[mod(r*x)]);
        }
        int pairs=0;
        for(int a=1;a<p-1;a++)for(int b=1;b<p-1;b++)if(a!=b){
            int r=div(b,a),t=div(b+1,a+1);
            assert(r!=t && a==div(1-t,t-r));
            assert(std::abs(dot(K[b],K[a])*Real(p*p)-dot(D[t],D[r]))<1e-9L);
            pairs++;
        }
        for(int j=0;j<p-1;j++){
            Vec g(p),w(p);
            for(int x=2;x<p;x++){
                g[x]=f[x]*std::conj(chi(j,mod(1-x)));
                w[x]=chi(j,div(x,x-1));
            }
            Real correlations=0,fourth=0;
            Vec transformed(p);
            for(int r=1;r<p;r++){
                Z v=0;
                for(int x=1;x<p;x++)v+=g[x]*std::conj(g[mod(r*x)]);
                if(r!=1)assert(std::abs(v-dot(w,D[r])/Real(p))<1e-10L);
                transformed[r]=(r==1?dot(f,f):dot(w,D[r])/Real(p));
                correlations+=std::norm(v)/(p-1);
            }
            for(int k=0;k<p-1;k++){
                Z c=0;
                for(int x=1;x<p;x++)c+=g[x]*std::conj(chi(k,x));
                Z entry=0;
                for(int r=1;r<p;r++)entry+=transformed[r]*chi(k,r);
                // Fourier entry at the conjugates of characters k,j.
                assert(std::abs(entry-Z(std::norm(c)))<1e-9L);
                fourth+=std::pow(std::norm(c)/(p-1),2);
            }
            assert(std::abs(fourth-correlations)<1e-10L);
        }
        std::cout<<"prime "<<p<<" proportional rows "<<polynomial<<" "
                 <<reciprocal<<" "<<privatePole<<" derivative pairs "<<pairs
                 <<" characters "<<p-1<<"\n";
    }
}
