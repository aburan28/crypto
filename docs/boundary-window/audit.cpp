// Independent exact arithmetic for the contrast example and mass conversions.
#include <array>
#include <cassert>
#include <iostream>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions required
#endif
using Q=mpq_class;
using Vec=std::array<Q,7>;
const Vec v{1,1,-1,-1,0,0,0};
Q dot(const Vec &a,const Vec &b){
    Q r;
    for(int i=0;i<7;i++)r+=a[i]*b[i];
    return r;
}
Q form(const Vec &a,const Vec &b){
    Vec ones{1,1,1,1,1,1,1};
    return dot(a,ones)*dot(b,ones)+dot(a,b)-dot(a,v)*dot(b,v)/3;
}
int main(){
    Vec ones{1,1,1,1,1,1,1};
    assert(form(v,v)==Q(-4,3));
    for(int i=0;i<7;i++){
        Vec a{};
        a[i]=1;
        Q t=form(a,ones)/form(ones,ones);
        Vec y=a;
        for(auto &z:y)z-=t;
        assert(form(y,ones)==0 && form(y,y)>0);
        for(int j=0;j<7;j++){
            Vec b{};
            b[j]=1;
            Q z=form(a,b);
            assert(z>=0 && z*z<=form(a,a)*form(b,b));
        }
    }
    std::cout<<"exact contrast obstruction verified\n";
    assert(Q(209,1000)>Q(13,64));
    // Square root shares at the three vertices have sum one.
    for(auto a:std::array<std::array<int,3>,3>{{{26,51,51},{26,92,10},{108,10,10}}})
        assert(a[0]+a[1]+a[2]==128 && a[0]>=26 && a[1]>=a[2] && a[2]>=10);
    Q ratio(256,257),r(255,256);
    assert(ratio>=r && 1/ratio==Q(257,256));
    assert(ratio/(1+ratio)>Q(127,256));
    assert(1/(1+ratio)<Q(129,256));
    std::cout<<"rational window conversions verified\n";
}
