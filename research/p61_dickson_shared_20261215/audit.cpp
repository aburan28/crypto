// Check price certificates using exact rational values. No optimization
// assumptions about the cache grid or a particular table are needed.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <sstream>
#include <source_location>
#include <stdexcept>
#include <string>
using Z=mpz_class;
using Q=mpq_class;
const Z A=153056304, D("2305843010027268528"), S=1000000000, C=1321122;
void check(bool ok,std::source_location at=std::source_location::current()){
    if(!ok)throw std::runtime_error("audit failed at line "+std::to_string(at.line()));
}
template<size_t N>
std::array<Z,N> read(std::ifstream& stream){
    std::string line;
    check(bool(std::getline(stream,line)));
    check(std::count(line.begin(),line.end(),',')==N-1);
    std::replace(line.begin(),line.end(),',',' ');
    std::istringstream row(line);
    std::array<Z,N> data;
    for(auto& x:data)check(bool(row>>x)&&x>=0);
    check((row>>std::ws).eof());
    return data;
}
void tight(const Z& printed,const Q& value){
    check(printed<=value&&printed+1>value);
}
void minimum(const Z& m,const Z& price,const Q& c,const Z& lo){
    check(m>=lo);
    Q val=m+c/m;
    tight(price,val);
    check(val<=m+1+c/(m+1));
    if(m>lo)check(val<=m-1+c/(m-1));
}
int main(){
    std::ifstream chain("chain.csv"),prices("price.csv");
    std::string line;
    check(bool(std::getline(chain,line))&&bool(std::getline(prices,line)));
    std::array<Q,488> pre{},cdf{};
    for(size_t i=1;i<=487;++i){
        auto row=read<4>(chain);
        check(row[0]==i);
        cdf[i]=Q(row[2])/(S*S);
        check(cdf[i]>=cdf[i-1]&&cdf[i]<=1);
        pre[i]=pre[i-1]+1-cdf[i-1];
    }
    check(cdf.back()==1);
    const Z p=(Z(1)<<61)-1;
    check(C*C*C<=p && (C+1)*(C+1)*(C+1)>p);
    std::cout<<"f,draw_lower,cache_lower,cap_upper_e12\n";
    for(Z f:{1,2,4,8,16}){
        auto [fan,mu,m,raw,n,l,k,clip,eps,budget,cut,small,index,large,cost,mean,prob]=read<17>(prices);
        check(f==fan && k<l && k>0 && l<=340 && n>0);
        tight(mu,pre.back()*S);
        minimum(m,raw,Q(D*mu)/(S*A*f),1);
        tight(clip,pre.at(k.get_ui())*S);
        Q q=Q(2*A*n)/D;
        Q error=A*q*q*q/6;
        check(error*S<=eps && eps<=S);
        Q gain=pre.at(k.get_ui())-Q(l)/(4*(l-k))-(l+1)*error;
        check(budget>0 && budget<=gain*S);
        check(n>l && l*D<=cut*n*f*A && (cut-1)*n*f*A<l*D);
        tight(small,1+Q(budget*n)/(3*l*S));
        minimum(index,large,Q(budget*D)/(3*f*A*S),cut);
        check(cost==std::min(large,small) && std::max(raw,cost)*A*f<=D);
        // Complementary check by summing a probability distribution with
        // successive ratios min(1, mu_max/k) in its survival sequence.
        Q u=Q(f*A*C*C)/(4*D);
        check(u*S<=mean && mean-1<u*S);
        Q prev=1,up=0;
        for(unsigned j=1;j<=487;++j){
            Q w=prev*u/j;
            if(w>1)w=1;
            up+=(prev-w)*cdf[j-1];
            prev=w;
        }
        up+=prev;
        check(up*S*S<=prob && prob<=S*S && prob-up*S*S<=1000000000);
        std::cout<<f<<','<<raw<<','<<cost<<','<<(prob+999999)/1000000<<'\n';
    }
    check(prices.peek()==std::char_traits<char>::eof());
    check(chain.peek()==std::char_traits<char>::eof());
    std::cout.flush();check(std::cout.good());
}
