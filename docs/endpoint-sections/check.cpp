#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
using Int=long long;
int main(){
    for(int p:{7,13,29,53,101}){
        std::vector<int> h(p),f(p),c(p);
        for(int i=0;i<p;i++) {
            h[i]=(i*i+2*i)%7-3;
            f[i]=(i*i+5*i)%9-4;
            c[i]=(i*i%p < p/3);
        }
        int m=0,s=0;
        Int sum=0,sq=0,hs=0,hq=0;
        for(int i=0;i<p;i++){
            m+=c[i]; s+=f[i]>1;
            sum+=f[i];sq+=f[i]*f[i];hs+=h[i];
        }
        for(int& x:h) {x=int(x*p-hs);hq+=Int(x)*x;}
        Int var=0,energy=0;
        int above=0;
        for(int u=0;u<p;u++)for(int a=1;a<p;a++) {
            int count=0;
            Int dot=0;
            for(int r=0;r<p;r++) {
                int val=f[(u+a*r)%p];
                dot+=h[r]*val;
                count+=c[r] && val>1;
            }
            energy+=dot*dot;
            Int dev=count*p-m*s;
            var+=dev*dev;
            above+=dev*dev*(p-1)>=4LL*(p-m)*m*s*(p-s);
            // Sum centered level indicators in both signs.
            Int reconstructed=0;
            for(int sign:{-1,1})for(int t=1;t<=4;t++){
                Int selected=0,level=0;
                for(int r=0;r<p;r++){
                    if(sign*f[(u+a*r)%p]>=t) {
                        selected+=c[r];level++;
                    }
                }
                reconstructed+=sign*(p*selected-m*level);
            }
            Int direct=0;
            for(int r=0;r<p;r++)direct+=(p*c[r]-m)*f[(u+a*r)%p];
            assert(reconstructed==direct);
        }
        assert(energy==(p*sq-sum*sum)*hq);
        assert(var==Int(p)*(p-m)*m*s*(p-s));
        assert(4*above<=p*(p-1));
        std::cout<<"prime "<<p<<" maps "<<p*(p-1)<<" two-sigma "<<above
                 <<" squared deviation sum "<<var<<"\n";
    }
}
