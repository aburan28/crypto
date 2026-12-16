// Verify every inequality in the binary certificate using integer products.
// GMP checks the source recurrence, tail weight, integration and rounded output.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <string>
using Z = mpz_class;
using Q = mpq_class;
using U = uint64_t;
using Wide = __uint128_t;
constexpr U b = 486, A = 153056304, S = 1000000000000UL;
constexpr size_t n = 2127;
const Z D("2305843010027268528");
using Row = std::array<U, b+1>;
U ball(U d) {
    if (!d) return 0;
    // Supports of size zero, one, two and three.
    return std::min(A,1+6*d+6*d*(d-1)+4*d*(d-1)*(d<2?0:d-2)/3);
}
U read_word(std::istream &in) {
    U word = 0;
    for (unsigned k=0;k<64;k+=8) {
        int byte=in.get();
        assert(byte>=0);
        word |= U(byte)<<k;
    }
    return word;
}
Q lower_tail() {
    Q pi=0; // pi/4 = atan(1/2)+atan(1/3), alternate through a negative term.
    for (U x : {2UL,3UL}) {
        Z power=x;
        for (U j=0;j<12;j++,power*=x*x) {
            pi+=Q(j%2?-1:1,power*(2*j+1));
        }
    }
    Q root(4431,5000);
    assert(pi>root*root);
    Q partial=0,ex=0;
    Z fact=1;
    for (U j=0;j<=8;j++){
        if(j)fact*=j;
        ex+=Q(1,fact);
        partial+=Q(j%2?-1:1,fact*(2*j+1));
    }
    assert(root>partial && ex*(root-partial)>Q(189,500));
    return Q(189,500);
}
int main(){
    std::ifstream in("grid.bin",std::ios::binary);
    std::array<U,n+1> upper{};
    Row back{},current{},after{};
    U jumps=0;
    for(size_t j=1;j<=n;++j){
        for(U& value:after){value=read_word(in);assert(value<=S+S/16);}
        for(U d=0;d<=b;d++){
            assert(after[d]>=current[d]);
            U a=ball(d), base=std::min(back[d],S);
            Wide lhs=Wide(16)*A*(after[d]-current[d]);
            Wide hit=Wide(a)*(S-base);
            if(current[d]<S)assert(lhs>=hit);
            for(U k=1;k<=b-d;++k) {
                ++jumps;
                U extra=std::max(std::min(after[d+k],S),base)-base;
                if(current[d]<S)assert(lhs*k>=hit*k+Wide(A-a)*extra);
                else assert(std::min(after[d+k],S)<=current[d]);
            }
        }
        upper[j]=std::min(after[0],S);
        back=current;current=after;
    }
    assert(in.get()==EOF && jumps==n*b*(b+1)/2);
    Q g=1;
    for(U i=b;i>0;--i)g=1+g*(A-ball(i-1))/A;
    assert(g>Q(132891847285UL,1000000000) && g<Q(33223,250));
    Q tail=lower_tail(), total=tail;
    for(U i=1;i<=1000;i++){
        Q x=Q(i)/1000,y=Q(i-1)/1000;
        Q index=Q(33223,250)*16*x*x;
        Z j;
        mpz_cdiv_q(j.get_mpz_t(),index.get_num_mpz_t(),index.get_den_mpz_t());
        assert(j<=n);
        total+=(x-y-tail*(x*x-y*y))*(1-Q(upper[j.get_ui()])/S);
    }
    Z ratio=Z(total*S);
    std::cout<<"f,cap_index,cap_upper_e12,mean_ratio_e12,fixed_floor,peak_floor\n";
    Z c=1321122,p=(Z(1)<<61)-1;
    assert(c*c*c<=p && p<(c+1)*(c+1)*(c+1));
    for(U f:{1,2,4}){
        Q square=4*D*g/(A*f);
        Z floor;
        mpz_sqrt(floor.get_mpz_t(),Z(square).get_mpz_t());
        Z j=(4*c*c*A*f+D-1)/D;
        assert(j<=n && f*A*c*16<D && Z(16)*16*A*A*f*f*square<D*D);
        std::cout<<f<<','<<j<<','<<upper[j.get_ui()]<<','<<ratio<<','<<floor<<','<<Z(ratio*floor/S)<<'\n';
    }
}
