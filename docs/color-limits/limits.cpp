#include "limits.hpp"
#include <iostream>
using namespace limits;
int main(int argc,char** argv) try {
    if(argc!=7) {
        std::cerr<<"Usage: limits k p h B C D\n";
        return 1;
    }
    int k=std::stoi(argv[1]), p=std::stoi(argv[2]);
    Group g{Z(argv[3],10),Z(argv[4],10),Z(argv[5],10),Z(argv[6],10)};
    auto bins=combine(k,g.calculate(k,p));
    Z den=denominator(k,g.h), A=0,W=0;
    auto show=[&](Z v) { mpq_class r(v,den); r.canonicalize(); std::cout<<r<<'\n'; };
    for(auto& [j,w]:bins) {
        A+=w; W+=j*w;
        std::cout<<"bin "<<j<<" ";
        show(w);
    }
    std::cout<<"A "; show(A);
    std::cout<<"W "; show(W);
}
catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
