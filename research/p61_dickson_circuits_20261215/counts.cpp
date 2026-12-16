// Integer upper bounds on dependent subtuples in a fixed abstract row alphabet.
// No point arithmetic or external data beyond the public signed-row counts.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <source_location>
using U=unsigned long;
using Z=mpz_class;
using Vec=std::vector<Z>;
static_assert(sizeof(U)==8);
constexpr U axes=486,K=axes+1,columns=7*K;
constexpr U V=162661510119210228UL,D=2305843010027268528UL;
void check(bool b,std::source_location l=std::source_location::current()){
    if(!b) throw std::logic_error("bound failed at line "+std::to_string(l.line()));
}
Z choose(U n,U k){Z a; mpz_bin_uiui(a.get_mpz_t(),n,k);return a;}
Z powz(const Z& x,U n){Z a;mpz_pow_ui(a.get_mpz_t(),x.get_mpz_t(),n);return a;}
Z ceil_ratio(const Z& a,const Z& b){check(a>=0&&b>0);return (a+b-1)/b;}
Z exact(const Z& a,const Z& b){
    check(b>0 && mpz_divisible_p(a.get_mpz_t(),b.get_mpz_t()));
    Z q;mpz_divexact(q.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return q;
}
U row(U d){
    U n=0;
    for(U j:{1,3,5,7}) n+=choose(j-1,d-1).get_ui();
    return (n-(d==1))<<d;
}
struct Rule {
    std::string name;
    U a,b; // tilt z=a/b
    U f,g; // weight of a degree-two column
    bool skip;
    Vec weights()const{
        // q3,q5,q7 by the odd concentration argument. q8 for d>=8.
        constexpr U q[9]={0,0,0,32,48,32,40,30,35};
        const U base=128*b*g;
        Vec w(9);
        w[0]=base;
        w[1]=0;
        w[2]=base/g*f;
        for(U j=3;j<=8;++j) w[j]=skip?base:(q[j]*(b-a)+128*a)*g;
        Z gcd=w[0];
        for(const auto& x:w) mpz_gcd(gcd.get_mpz_t(),gcd.get_mpz_t(),x.get_mpz_t());
        for(auto& x:w)x/=gcd;
        check(a<=b && 2*f<=2*g);
        if(2*a>=b)check(f*b>=a*g);
        else check(powz(2*f,7)*b>=powz(g,7)*2*a);
        return w;
    }
};
const std::array<Rule,4> rules={{
    {"support",1,1,1,1,true},
    {"half",1,2,1,2,false},
    {"quarter",1,4,29,64,false},
    {"eighth",1,8,27,64,false}
}};
// For F(y)=sum w[j] y^j/j!, F'-F is a polynomial of degree at most 7.
// table[d] is d! [y^d] F(y)^n. All weights have denominator w[0].
Vec columns_for(const Vec& w,U n,U bound){
    std::vector<std::array<Z,8>> diff(bound);
    for(U d=0;d<bound;++d)for(U j=0;j<=std::min<U>(d,7);++j)
        diff[d][j]=(w[j+1]-w[j])*choose(d,j);
    Vec prev(bound+1),next(bound+1);
    prev[0]=1;
    for(U i=1;i<=n;++i){
        next[0]=prev[0]*w[0];
        for(U d=0;d<bound;++d){
            Z x=next[d];
            for(U j=0;j<=std::min<U>(d,7);++j)
                mpz_addmul(x.get_mpz_t(),prev[d-j].get_mpz_t(),diff[d][j].get_mpz_t());
            check(x>=0);
            next[d+1]=i*x;
        }
        std::swap(next,prev);
    }
    return prev;
}
Vec direct_columns(const Vec& w,U n,U bound){
    Vec prev(bound+1),next(bound+1);prev[0]=1;
    for(U i=0;i<n;++i){
        for(U d=0;d<=bound;++d){
            next[d]=0;
            for(U j=0;j<=d;++j) next[d]+=choose(d,j)*w[std::min<U>(j,8)]*prev[d-j];
        }
        std::swap(prev,next);
    }
    return prev;
}
Vec count(const Rule& rule,U b,U kmax,std::ostream& residues){
    auto w=rule.weights();
    check(columns_for(w,6,50)==direct_columns(w,6,50));
    Vec cols=columns_for(w,b,7*kmax);
    Vec A(8);
    U fac=1;
    Z total=0;
    for(U j=1;j<=7;++j){
        fac*=j;
        A[j]=row(j)*(5040/fac);
        total+=row(j)*choose(b,j);
    }
    if(b==axes)check(total==V);
    Vec rows(1,1),ans(kmax+1);
    Z den=powz(w[0],b),num=1,cap=1;
    for(U k=1;k<=kmax;++k){
        Vec cur(7*k+1);
        for(U d=k-1;d<rows.size();++d)for(U j=1;j<=7;++j)
            mpz_addmul(cur[d+j].get_mpz_t(),rows[d].get_mpz_t(),A[j].get_mpz_t());
        rows.swap(cur);
        den*=5040;
        cap*=total;
        if(k>1){den*=rule.a;num*=rule.b;}
        Z value=0;
        for(U d=k;d<=7*k;++d)
            mpz_addmul(value.get_mpz_t(),rows[d].get_mpz_t(),cols[d].get_mpz_t());
        if(k>1){
            residues<<rule.name<<','<<k;
            for(Z p:{1000000007,1000000009}){
                Z inv;
                check(mpz_invert(inv.get_mpz_t(),den.get_mpz_t(),p.get_mpz_t())!=0);
                residues<<','<<(value*num*inv)%p;
            }
            residues<<'\n';
        }
        Z rounded=(value*num)/den;
        if(k>1)ans[k]=std::min(cap,rounded);
    }
    return ans;
}
// Serialize exact big integers only in the temporary replay directory.
int main(){
    std::cout<<"method,k,upper\n";
    std::ofstream residues("residues.csv");
    residues<<"method,k,p1,p2\n";
    for(const auto& r:rules){
        auto x=count(r,axes,K,residues);
        for(U k=2;k<=K;++k)std::cout<<r.name<<','<<k<<','<<x[k]<<'\n';
        std::cout.flush();check(std::cout.good());
        std::cerr<<r.name<<" complete\n";
    }
    residues.close();check(residues.good());
}
