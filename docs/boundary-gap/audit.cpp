#include <gmpxx.h>
#include <array>
#include <cassert>
#include <iostream>
#ifdef NDEBUG
#error assertions required
#endif
using Q=mpq_class;
Q f(long a,long b=1){return Q(a)/b;}
Q sq(Q x){return x*x;}
int main(){
    Q H=f(1998056,1000000),L=f(199805,100000);
    assert(H/L==f(1998056,1998050));
    for(Q p:{f(31,64),f(33,64)})for(Q t:{f(31,32),f(1)})
        for(Q w:{f(15,16),f(1)}){
            std::array<Q,4> n{p,p*t*t,1-p,(1-p)*sq(t*w)};
            Q S=0;
            for(auto z:n)S+=z;
            for(auto z:n)assert(z>f(212,1000)*S&&z<f(275,1000)*S);
        }
    std::cout<<"heavy mass bounds verified\n";
    // Enumerate the vertices in units of 1/32 using x6=32-x4-x5.
    struct Line{int a,b,c;};
    Line edges[]={{-1,0,-12},{1,0,14},{0,1,13},{1,1,26},{-1,-2,-32}};
    Q lower[]={f(38,100),f(21,100),f(95,1000)};
    int count=0;
    for(auto u:edges)for(auto v:edges){
        int d=u.a*v.b-v.a*u.b;
        if(d<=0)continue;
        Q a=f(u.c*v.b-v.c*u.b,d),b=f(u.a*v.c-v.a*u.c,d);
        bool ok=true;
        for(auto e:edges)if(e.a*a+e.b*b>e.c)ok=false;
        if(!ok)continue;
        Q x[]={a,b,32-a-b};
        Q sum=sq(a)+sq(b)+sq(x[2]);
        for(int j=0;j<3;j++)assert(sq(x[j])>lower[j]*sum);
        count++;
    }
    assert(count>=3);
    std::cout<<"light polygon bounds verified\n";
}
