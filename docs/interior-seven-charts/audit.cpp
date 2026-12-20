// Independent rational tests of the price bound and chart indexing.
#include <array>
#include <cassert>
#include <algorithm>
#include <iostream>
#include <gmpxx.h>
#ifdef NDEBUG
#error assertions required
#endif
using Q=mpq_class;
using Four=std::array<Q,4>;
using Three=std::array<Q,3>;
Q f(long n,long d=1){return Q(n)/d;}
Q sq(Q a){return a*a;}
const Q alpha=f(100001,1000000000000L),gap=f(19,1000000000);
const Q c=f(1998056000,1998055962);
Four raw(Q p,Q y,Q z,int flip){
    Four n{p,p*y,1-p,(1-p)*y*z};
    if(flip)std::swap(n[2],n[3]);
    return n;
}
Q total(Four n){return n[0]+n[1]+n[2]+n[3];}
const Three ends[]={{f(6,16),f(5,16),f(5,16)},
                    {f(6,16),f(7,16),f(3,16)},
                    {f(10,16),f(3,16),f(3,16)}};
void audit(int chart,int k){
    int shift=chart%4,flip=chart/4;
    Q U=f(k,1280000000),a=U/(1-U);
    Four price;Three light;
    for(int i=0;i<4;i++)price[i]=f(((i^shift)+3)*k%37,37);
    for(int i=0;i<3;i++)light[i]=f(((i+1)*k+chart)%19,19);
    Q P=total(price),top=0;
    for(Q p:{f(31,64),f(33,64)})for(Q y:{sq(f(31,32)),Q(1)})
        for(Q z:{sq(f(15,16)),Q(1)})for(auto x:ends){
            Four n=raw(p,y,z,flip);
            Q S=total(n),L=0;
            for(int i=0;i<3;i++)L+=x[i]*light[i];
            for(int i=0;i<4;i++){
                assert(n[i]>f(39,100));
                Q q=S*(f(100000002,100000000)*alpha*((1+alpha)*S*price[i]/n[i]-P+L)-gap*(P+L));
                if(q>top)top=q;
            }
        }
    Four n=raw(f(31,64)+f(k,4096),1-f(k%16,256),1-f(k%31,256),flip);
    Q S=total(n);
    Three x{};
    for(int j=0;j<3;j++)for(auto end:ends)x[j]+=end[j]/3;
    // Build actual scaled residuals from extremal nonnegative losses.
    // Put the entire heavy allowance on each site in turn.
    for(int site=0;site<4;site++){
        Q value=0;
        for(int i=0;i<4;i++){
            Q m=(1-U)*n[i]/S,loss=(i==site?U:Q(0));
            Q F=(m-loss)/sq(1-U);
            value+=price[i]*S*(1-c*F*S/n[i]);
        }
        for(int j=0;j<3;j++){
            Q ell=sq(x[j])/(sq(x[0])+sq(x[1])+sq(x[2]));
            Q F=(U*ell-2*U*U*ell)/(U*(1-U));
            value+=light[j]*S*x[j]*(1-c*F/ell);
        }
        assert(value<=top);
    }
    if(chart==7){
        Four h;
        for(int i=0;i<4;i++)h[i^shift]=n[i]/S;
        assert(h[3]>=h[2]&&h[0]>=h[1]);
        assert(h[2]*h[0]>=h[1]*h[3]);
    }
    assert(a<alpha);
}
int main(){
    assert(c-1>gap&&c<f(100000002,100000000));
    for(int chart=0;chart<8;chart++)for(int k=1;k<=128;k++)audit(chart,k);
    std::cout<<"4096 exact extremal price tests passed\n";
}
