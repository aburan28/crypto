// Capacity and branch arithmetic only. No table of the indicated sizes is built.
#include <algorithm>
#include <bit>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using Z=mpz_class;
void check(bool ok){ if(!ok) throw std::logic_error("schedule invariant"); }
Z two(unsigned n){ return Z(1)<<n; }
Z up(Z x,Z y){ return (x+y-1)/y; }
unsigned logup(Z x){
    check(x>=1);
    if(x==1) return 0;
    --x;
    return mpz_sizeinbase(x.get_mpz_t(),2);
}
Z fourth(const Z& t) { Z x=t*t; return x*x; }
std::map<unsigned,std::vector<unsigned>> data(){
    std::ifstream file("width.csv");
    std::string line;
    check(bool(std::getline(file,line)));
    std::map<unsigned,std::vector<unsigned>> out;
    while(std::getline(file,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::vector<unsigned> v(13);
        for(auto& x:v) check(bool(row>>x));
        check(v[0]>0 && 4*v[1]+1==v[2] && v[5]+v[6]==v[3] && v[7]<=v[3]);
        check(out.emplace(v[0],v).second);
    }
    check(out.size()==258);
    return out;
}
int main(){
    auto widths=data();
    std::vector<Z> ell{Z(1)},arity{Z(7)};
    int first=-1;
    for(int j=1;j<=512;++j) {
        unsigned e=10+logup(1+ell.back())+4*logup(j+1);
        Z s=two(e);
        check(s>=1024*(1+ell.back())*fourth(j+1));
        check(s-1>=2*Z(j+1)*(j+1));
        Z next=2*(ell.back()+e);
        check(next>=two(j) && next<55*two(j));
        ell.push_back(next);
        Z a; mpz_root(a.get_mpz_t(),two(j).get_mpz_t(),4);
        check(fourth(a)<=two(j) && fourth(a+1)>two(j));
        if(first<0 && a>7) first=j;
        arity.push_back(std::max(Z(7),a));
    }
    check(first==12 && ell[1]==32 && 61<64*ell[1]);
    std::cout<<"D,log2_minimum_n,arity,L,pieces_per_block,combined_bits,"
                 "bottom_capacity_ratio_up6,branch_bits_ratio_up6,first_arity_8\n";
    for(int d=1;d<=4;++d) {
        const unsigned e=64*ell[d].get_ui(), l=std::bit_floor(e/32);
        const Z n=two(e),top=two(19)*arity[d]*n;
        const auto w=widths.at(l);
        const unsigned b=std::max(2*l,w[3]);
        Z h=top,branch=0;
        for(int j=d;j>0;--j){
            const Z g=two(ell[j].get_ui()/2), k=g*g;
            const Z a=j==d?22:(j+2)*(j+2);
            const Z blocks=up((a+1)*h,a*l*k*k),lambda=l*blocks,W=b*blocks;
            check((a+1)*h<=a*k*k*lambda && (a+1)*h>a*k*k*(lambda-l));
            const Z pairs=g*(g-1)/2, cap=k*k*W/4;
            check(4*cap==k*k*W);
            check(k*(g-1)*lambda+pairs*pairs*W<=cap);
            check((g*lambda+pairs*W)*k<=2*cap);
            branch+=pairs*pairs*blocks*logup(w[2]);
            h=cap;
        }
        std::cout<<d<<','<<e<<','<<arity[d]<<','<<l<<','<<w[2]<<','<<b<<','
                 <<up(1000000*h,top)<<','<<up(1000000*branch,top)<<','<<first<<'\n';
    }
}
