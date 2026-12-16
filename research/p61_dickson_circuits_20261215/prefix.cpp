// Read the exact bounds on circuit counts. For each prefix, union over all
// possible subtuple sizes. No independence between competing choices is used.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using Z=mpz_class;
using U=unsigned long;
constexpr U K=487;
constexpr U D=2305843010027268528UL,V=162661510119210228UL;
constexpr U L=144810047316184140UL,Ls=120878726103283166UL;
using Vec=std::vector<Z>;
const Z scale=Z(1)<<4096, tenth=1000000UL;
void check(bool b){if(!b)throw std::logic_error("prefix bound failed");}
Z up(const Z&a,const Z&b){check(a>=0 && b>0);return (a+b-1)/b;}
std::map<std::string,Z> ledger(){
    std::ifstream f("ledger.csv");
    std::map<std::string,Z> result;
    std::string s;
    check(bool(std::getline(f,s))&&s=="quantity,value");
    while(std::getline(f,s)){
        auto t=s.find(',');
        check(t!=std::string::npos&&result.emplace(s.substr(0,t),Z(s.substr(t+1))).second);
    }
    check(result.at("domain")==D&&result.at("vectors")==V);
    check(result.at("central_support_lower")==L&&result.at("strong_support_lower")==Ls);
    return result;
}
struct Trace {
    std::string name;
    U domain,last=0,one=0,median=0;
    Vec diff,curve;
    Z mean=0;
    Trace(const std::string& label,const Vec& coeff,U size):name(label),domain(size),diff(K+1){
        Z power=1;
        for(U i=1;i<=K;++i){
            power*=size;
            diff[i]=up(coeff[i]*scale,power);
        }
        for(U m=0;m<=(size==D?10000:K);++m){
            if(m==K&&size!=D){curve.push_back(scale);break;}
            curve.push_back(std::min(scale,diff[0]));
            mean+=scale-curve.back();
            if(curve.back()*100<=scale)one=m;
            if(curve.back()*2<scale)median=m;
            if(curve.back()<scale)last=m;
            for(U j=0;j<K;++j){
                diff[j]+=diff[j+1];
                if(diff[j]>scale)diff[j]=scale;
            }
            if(m>=K&&curve.back()>=scale)break;
        }
        // Compare the clipped recurrence to direct binomial sums.
        for(U m:{one,one+1,median,median+1,last,last+1}){
            Z sum=0,x=1,bin=1;
            for(U k=1;k<=std::min(m,K);++k){
                x*=size;
                bin=bin*(m+1-k)/k;
                sum+=bin*up(coeff[k]*scale,x);
            }
            if(m<K || size==D)check(std::min(sum,scale)==curve[m]);
        }
        check(curve.back()==scale && std::is_sorted(curve.begin(),curve.end()));
    }
    Z prob(U m)const{return m<curve.size()?curve[m]:scale;}
    void emit(std::ostream& calls,std::ostream& panel)const{
        calls<<name<<','<<domain<<','<<one<<','<<median<<','<<last<<','<<mean*tenth/scale
             <<','<<mean*D*tenth/(scale*(domain==D?D:V))
             <<','<<mean*(D-V)*tenth/(scale*(domain==D?D:V))<<','
             <<up(prob(150)*1000000000000UL,scale)<<'\n';
        U stride=domain==D?200:20;
        for(U m=0;m<curve.size();++m)if(m%stride==0||m==150||m==one||m==one+1||m==median||m==median+1||m==last||m==last+1)
            panel<<name<<','<<m<<','<<up(prob(m)*1000000000000UL,scale)<<'\n';
    }
};
int main(){
    auto base=ledger();
    std::ifstream input("integers.csv");
    std::ofstream tail("tails.csv"),work("work.csv");
    std::string s;
    check(bool(std::getline(input,s)) && s=="method,k,upper");
    Vec best(K+1),raw(K+1);
    std::vector<std::string> methods={"support","half","quarter","eighth"};
    std::vector<std::string> opt(K+1);
    for(const auto& name:methods){
        Z bound=V;
        for(U k=2;k<=K;++k){
            check(bool(std::getline(input,s)));
            std::string prefix=name+","+std::to_string(k)+",";
            check(s.starts_with(prefix));
            Z n(s.substr(prefix.size()));
            bound*=V;
            check(n>0&&n<=bound);
            if(name=="support")raw[k]=n;
            if(!best[k]||n<best[k]){best[k]=n;opt[k]=name;}
        }
    }
    check(!std::getline(input,s));
    std::cout<<"policy,domain,prefix_1pct,prefix_below_half,last_nontrivial,mean_floor_e6,draws_floor_e6,miss_floor_e6,by_150_upper_e12\n";
    tail<<"policy,prefix,cdf_upper_e12\n";
    work<<"method,policy,probes,mean_miss_probes_floor\n";
    Trace original("hit_grid",best,L);
    original.emit(std::cout,tail);
    check(original.prob(150)*100<=scale);
    Z pairs=2*V+24*(K-1);
    check(best[2]>=pairs);
    best[2]=pairs;
    opt[2]="exact";
    for(U h:{D,V,L,Ls}){
        std::string tag=h==D?"draw":h==V?"virtual":h==L?"hit":"strong";
        Trace x(tag+"_support",raw,h),y(tag+"_sign",best,h);
        check(y.mean>=x.mean);
        x.emit(std::cout,tail); y.emit(std::cout,tail);
        if(h==V){
            std::ofstream cdf("virtual.csv");
            cdf<<"m,cdf_upper_e18\n";
            for(U m=0;m<=K;++m)
                cdf<<m<<','<<up(y.prob(m)*1000000000000000000UL,scale)<<'\n';
            cdf.close();check(cdf.good());
        }
        if(h==D||h==V){
            std::ifstream costs("cost.csv");
            check(bool(std::getline(costs,s)));
            while(std::getline(costs,s)){
                auto i=s.find(','),j=s.find(',',i+1);
                check(j!=std::string::npos);
                U price=std::stoul(s.substr(i+1,j-i-1));
                work<<tag<<','<<s.substr(0,i)<<','<<price<<','<<y.mean*(D-V)*price/(scale*h)<<'\n';
            }
            check(costs.eof());
        }
    }
    std::ofstream parts("sizes.csv");
    parts<<"k,rule,decimal_digits,leading_12\n";
    for(U k=2;k<=K;++k){
        auto val=best[k].get_str();
        parts<<k<<','<<opt[k]<<','<<val.size()<<','<<val.substr(0,12)<<'\n';
    }
    std::cout.flush();tail.close();work.close();parts.close();
    check(std::cout.good()&&tail.good()&&work.good()&&parts.good());
}
