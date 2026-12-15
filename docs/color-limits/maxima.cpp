#include "limits.hpp"
#include <iostream>
using namespace limits;
using Q=mpq_class;

// Upper bound times k!, valid for all larger h as well.
Q tail(int k,int p,int h,bool weighted) {
    Q u=Q(1,h), answer=0;
    auto add=[&](int type,int maxgap,Q mass) {
        answer+=planes(k,type)*(weighted ? maxgap : 1)*mass;
    };
    if(p==3) {
        for(int t:{0,1}) add(t,1,choose(k-3,3)*u*u*u);
        add(2,1,choose(k-4,2)*u*u);
    } else {
        add(244,4*k,2*choose(k-5,4)*u*u*u*u*u);
        add(244,1,6*choose(k-5,3)*u*u*u*u);
        add(246,4*k,choose(k-6,4)*u*u*u*u*u);
        add(444,8,3*choose(k-6,2)*u*u*u*u);
        for(int l:{3,4}) if(k>=4+l)
            add(l==3 ? 446 : 448,4*l,2*u*u+2*l*choose(k-5,3)*u*u*u*u);
    }
    return answer;
}
struct Best {
    Q value=0;
    std::string groups;
    void update(Q x,int h,int B,int C,int D) {
        if(x<value) return;
        if(x>value) { groups.clear(); value=x; }
        groups+=" "+std::to_string(h)+","+std::to_string(B)+","+std::to_string(C)+","+std::to_string(D);
    }
    void print(int k) const {
        Q v=value/fall(k,k);
        std::cout<<v<<" at"<<groups;
    }
};
int main() {
    Q binaryA,binaryW;
    for(int k=8;k<=32;k++) for(int p:{2,3}) {
        Best a,w;
        int h=2;
        for(;tail(k,p,h,false)>=a.value || tail(k,p,h,true)>=w.value;h++) {
            for(int b=h%2 ? 1 : 2;h%b==0;b*=2)
                for(int c=h%3 ? 1 : 3;h%c==0;c*=3)
                    for(int d=(h/b)%2 ? 1 : 2; d<=b && (h/b)%d==0; d*=2) {
                        Group g{h,b,c,d};
                        auto bins=combine(k,g.calculate(k,p));
                        Z A=0,W=0,den=power(h,k-3);
                        for(auto& [j,x]:bins) { A+=x; W+=j*x; }
                        Q av(A,den),wv(W,den);
                        av.canonicalize(); wv.canonicalize();
                        a.update(av,h,b,c,d);
                        w.update(wv,h,b,c,d);
                    }
        }
        if(p==2) { binaryA=a.value; binaryW=w.value; }
        else if(binaryA<=a.value || binaryW<=w.value)
            throw std::logic_error("global comparison failed");
        std::cout<<"k "<<k<<" p "<<p<<" cutoff "<<h<<" A ";
        a.print(k);
        std::cout<<" W ";
        w.print(k);
        std::cout<<std::endl;
    }
}
