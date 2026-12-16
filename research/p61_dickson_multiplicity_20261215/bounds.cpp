// Integer certificates from the two finite controls. No group queries.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using Z=mpz_class;
using Q=mpq_class;
Q ratio(Z n,Z d){ Q x(n,d); x.canonicalize(); return x; }
using S=std::string;
using Data=std::vector<Z>;
void check(bool b){ if(!b) throw std::logic_error("bound invariant"); }
Z C(unsigned n,unsigned k) {
    Z x;
    mpz_bin_uiui(x.get_mpz_t(),n,k);
    return x;
}
int norm(const S& a) {
    int n=0;
    for(char c:a) n+=c-'0';
    return n;
}
S shape(S a){
    std::sort(a.begin(),a.end(),std::greater<char>());
    while(!a.empty() && a.back()=='0') a.pop_back();
    if(a.empty()) return "0";
    return a;
}
Z floorq(Q x){ return x.get_num()/x.get_den(); }
Z ceilq(Q x){ return (x.get_num()+x.get_den()-1)/x.get_den(); }
void emit(const S& label,const Z& n){ std::cout<<label<<','<<n<<'\n'; }
int main(){
    constexpr int d=486,q=972;
    const Z r("2305843010027268529");
    std::ifstream file("shapes.csv");
    S line;
    std::array<std::map<S,Data>,8> layer;
    check(bool(std::getline(file,line)));
    while(std::getline(file,line)){
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        int i; S a;
        check(bool(row>>i>>a));
        Data v(14);
        for(int j=2;j<14;++j) check(bool(row>>v[j]));
        check(shape(a)==a && norm(a)==v[2] && layer.at(i).emplace(a,v).second);
    }
    const Z s=layer[3].at("1")[10];
    check(s==2*(2*C(d,1)+2*d*(d-1)+4*C(d,3)));
    check((s+2*d*d)/2==76764348);
    std::cout<<"item,value\n";
    emit("three_sum_size",s);
    const std::map<S,std::pair<int,int>> charge={
        {"1111",{144,4}},{"211",{24,8}},{"22",{132,24}},{"31",{0,25}},{"4",{2,115}}};
    Z words=0,classes=0;
    for(const auto& [a,w]:charge){
        const Z n=layer[4].at(a)[3];
        words+=n*w.first;
        classes+=n*w.second;
    }
    check(words==2304*C(d,4)+576*C(d,3)+528*C(d,2)+4*d);
    check(classes==64*C(d,4)+192*C(d,3)+296*C(d,2)+230*d);
    Z vectors=0,legal=0,count=0;
    int checks=0;
    for(const auto& [a,v]:layer[7]){
        if(norm(a)==7) {
            int paid=0,pack=0;
            // Enumerate distinct signed size-four submultisets coordinate by
            // coordinate. Identical units inside a coordinate have no order.
            std::function<void(size_t,S)> visit=[&](size_t i,S b){
                if(i==a.size()){
                    if(norm(b)==4){
                        auto w=charge.at(shape(b));
                        paid+=w.first;pack+=w.second;
                    }
                    return;
                }
                for(char c='0';c<=a[i];++c) visit(i+1,b+c);
            };
            visit(0,"");
            check(paid>=v[6] && (a=="7" || pack>=140));
            ++checks;
        }
        // Possible exceptional last unit: either sign on a used axis or
        // an unused one. A nonzero norm at most six cannot evaluate to zero.
        Z loss=0;
        const S t=a+"0";
        for(size_t j=0;j<t.size();++j) for(int sign:{-1,1}) {
            int x=t[j]-'0';
            if(norm(a)-x+std::abs(x-2*sign)!=7) continue;
            S b=t;
            b[j]=char('0'+std::abs(x-sign));
            if(norm(b)<=6) loss=std::max(loss,layer[6].at(shape(b))[6]);
        }
        check((a=="7" && v[6]==0) || (a!="7" && v[6]>loss));
        if(a!="7") vectors+=v[3];
        legal+=v[9];
        count+=v[3];
        emit("max_double_loss_"+a,loss);
    }
    check(checks==15 && layer[7].size()==26 && count-vectors==q);
    check(legal==q*layer[6].at("0")[13] && legal==layer[7].at("7")[13]);
    const Z z=2*(classes/280), total_min=legal-2*words;
    emit("zero_vectors_up",z);emit("zero_candidates_up",words);
    emit("nonzero_vectors_down",vectors-z);emit("nonzero_vectors_up",vectors);
    emit("legal_words_down",total_min);emit("legal_words_up",legal);
    const Z scale("1000000000000");
    emit("rows_down12",floorq(ratio((vectors-z)*scale,r-1)));
    emit("rows_up12",ceilq(ratio(vectors*scale,r-1)));
    emit("words_down12",floorq(ratio(total_min*scale,r-1)));
    emit("words_up12",ceilq(ratio(legal*scale,r-1)));
    emit("draws_for_487_down6",floorq(ratio(487*(r-1)*1000000,vectors)));
    // Fourier and integer progression contradiction, all decimal tests exact.
    const Q c(51,20), threshold(313,500),cut(7001,10000),u(447,500);
    check((1/c-ratio(s,r))/(1-ratio(s,r))>threshold*threshold);
    const Q common=ratio(8*C(d,3),s);
    check(common<=ratio((q-2)*(q-4),q*q) && 2*(1-common)<Q(13,1000));
    check(u*u*u>cut+Q(13,1000) && cut*u<threshold);
    const Z bmin=floorq((1+cut)*s/2)+1;
    check(3*bmin-4>=c*s);
    const Z L=floorq(c*s)-bmin+1;
    check(28*L<r && 3*s-4>=c*s);
    const Z M=q+2*C(d,2)+4*C(d,3)-1;
    const Z contradiction=s+3*M+ceilq(ratio(s-1,3));
    check(contradiction==432952395 && contradiction>c*s);
    emit("semicircle_down",bmin);
    emit("progression_length_up",L);
    emit("diameter_down",M);
    emit("unrestricted_support_down",floorq(c*s)+1);
    // Negation pairs all nonzero outputs. Round the legal lower bound up to even.
    Z lower=floorq(c*s)+1-q-1;
    lower+=lower%2;
    emit("legal_support_down",lower);
    emit("mean_draws_487_one_credit_up",ceilq(ratio(487*(r-1),lower)));
}
