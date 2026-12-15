#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>
using I=long long;
using Z=std::complex<I>;
using R=long double;
using C=std::complex<R>;
using V=std::vector<I>;
struct Ratio{Z a,b;};
int index(std::vector<Ratio>& list,Ratio t){
    for(int i=0;i<(int)list.size();i++)
        if(list[i].a*t.b==t.a*list[i].b)return i;
    list.push_back(t);
    return int(list.size())-1;
}
struct Edge {int i,j,r,t;};
struct Frame{
    int h,w;
    std::vector<Edge> edges;
    Frame(const std::vector<Z>& z,int mode){
        std::vector<Ratio> rows,cols;
        for(int i=0;i<(int)z.size();i++)for(int j=0;j<(int)z.size();j++)if(i!=j){
            Ratio r{z[j],z[i]},t{1LL-z[j],1LL-z[i]},s{r.a*t.b,r.b*t.a};
            int a=index(rows,mode==2?t:r),b=index(cols,mode?s:t);
            for(auto e:edges)assert(e.r!=a||e.t!=b);
            edges.push_back({i,j,a,b});
        }
        h=rows.size();w=cols.size();
    }
    V gram(const V& a)const{
        V g(h*h);
        for(auto e:edges)for(auto f:edges)if(e.t==f.t)
            g[e.r*h+f.r]+=a[e.i]*a[e.j]*a[f.i]*a[f.j];
        return g;
    }
};
I dot(const V& a){I s=0;for(I x:a)s+=x*x;return s;}
bool certify(const V& g,int h,I mass){
    V v(h,1);
    for(int k=0;k<80;k++){
        V w(h);
        for(int i=0;i<h;i++)for(int j=0;j<h;j++)w[i]+=g[i*h+j]*v[j];
        bool ok=true;
        for(int i=0;i<h;i++)if(2*w[i]>mass*mass*v[i])ok=false;
        if(ok)return true;
        I scale=1+*std::max_element(w.begin(),w.end())/100000000;
        for(int i=0;i<h;i++)v[i]=1+w[i]/scale;
    }
    return false;
}
int main(){
    std::vector<Z> pool={-3,-2,-1,2,3,4,Z(0,1),Z(0,-1),Z(1,1),Z(1,-1),
                         Z(-1,1),Z(-1,-1),Z(2,1),Z(2,-1)};
    for(int n=2;n<=5;n++){
        int cases=0,cert=0;
        for(int mask=1;mask<(1<<pool.size());mask++){
            std::vector<Z> z;
            for(int i=0;i<(int)pool.size();i++)if(mask>>i&1)z.push_back(pool[i]);
            if(int(z.size())!=n)continue;
            Frame F(z,0),G(z,1),H(z,2);
            for(int bits=0;bits<(1<<n);bits++){
                V a(n);
                for(int i=0;i<n;i++)a[i]=1+((bits>>i)&1);
                I m=dot(a);
                V g=F.gram(a);
                I L=dot(g),d=0;
                for(I v:a)d+=v*v*v*v;
                for(const Frame* J:{&G,&H})
                    assert(std::abs(dot(J->gram(a))-L)<=d*(m*m-d));
                if(certify(g,F.h,m))cert++;
                cases++;
                if(bits==0){
                    R freq=1.73L;
                    C r=0,t=0,s=0;
                    for(auto e:F.edges){
                        C x=std::polar(1.L,freq*logl(R(std::norm(z[e.j]))/std::norm(z[e.i]))/2);
                        C y=std::polar(1.L,freq*logl(R(std::norm(1LL-z[e.j]))/std::norm(1LL-z[e.i]))/2);
                        r+=x;t+=y;s+=x*std::conj(y);
                    }
                    r=(r+R(n))/R(n*n);t=(t+R(n))/R(n*n);s=(s+R(n))/R(n*n);
                    R purity=R(L+d*d)/(m*m*m*m);
                    assert(std::norm(s-r*t)<=4*(1-purity)*(1-std::norm(r))+1e-10L);
                }
            }
        }
        std::cout<<"support "<<n<<" cases "<<cases<<" certified "<<cert<<"\n";
        assert(cases==cert);
    }
}
