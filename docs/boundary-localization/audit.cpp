#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <array>
#ifdef NDEBUG
#error assertions required
#endif
using Q=mpq_class;
Q f(long a,long b=1){return Q(a)/b;}
Q sq(Q x){return x*x;}
int main(){
    Q H=f(1998056,1000000),L=f(1998,1000);
    assert(H/L==f(1998056,1998000));
    Q s=H/L;
    // Circle, product and mixed-mean homogeneity at rational samples.
    for(int i=1;i<128;i++){
        Q a=L*i/128,b=L-a;
        Q e=sq(a)+sq(b);
        assert(s*a/(1-s*s*e/(2*H*H))==s*(a/(1-e/(2*L*L))));
        assert((s*a)*(s*b)==s*s*a*b);
    }
    std::cout<<"rational scaling checks passed\n";
    for(Q p:{f(7,16),f(9,16)})for(Q t:{f(7,8),f(1)})
        for(Q w:{f(13,16),f(1)}){
            std::array<Q,4> n{p,p*t*t,1-p,(1-p)*sq(t*w)};
            Q S=0;
            for(auto z:n)S+=z;
            for(auto z:n)assert(z>f(133,1000)*S&&z<f(348,1000)*S);
        }
    Q cap=sq(f(1,2))+sq(f(3,8))+sq(f(1,8));
    assert(sq(f(5,16))>f(24,100)*cap);
    assert(sq(f(1,4))>f(15,100)*cap);
    assert(sq(f(1,8))>f(38,1000)*cap);
    std::cout<<"rational mass bounds verified\n";
}
