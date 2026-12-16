// Independent integer verifier. Reconstruct every charge from intervals
// between budgets and verify upward ceilings by the defining inequalities.
#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using Z=mpz_class;
void require(bool ok) { if (!ok) throw std::logic_error("cost check"); }
Z ceiling(const Z& n,const Z& d){
    Z z; mpz_cdiv_q(z.get_mpz_t(),n.get_mpz_t(),d.get_mpz_t());
    require((z-1)*d<n && n<=z*d);
    return z;
}
void out(const char* name,const Z& z){std::cout<<name<<','<<z<<'\n';}
int main(){
    std::ifstream f("ledger.csv"),g("charge.csv");
    std::string line;
    std::map<std::string,Z> cells;
    std::getline(f,line);
    while(std::getline(f,line)){
        auto sep=line.find(',');
        require(cells.emplace(line.substr(0,sep),Z(line.substr(sep+1))).second);
    }
    int last=0,b=1,jumps=0,k=0,cap=0;
    Z a=0,d=1;
    std::getline(g,line);
    for(;;){
        for(k=last+1;k<=b;k++){
            require(bool(std::getline(g,line)));
            std::istringstream s(line);
            std::vector<Z> nums;
            std::string token;
            while(std::getline(s,token,',')) nums.emplace_back(token);
            require(nums.size()==9 && nums[0]==k && nums[1]==b && nums[2]==jumps);
            int total=1;
            for(int m=7;m>=4;--m){
                int z=(m==5?1:0);
                if(k!=1||m==7) z+=m+2*m*(b-1);
                if(m<7) z+=2*jumps;
                require(nums[10-m]==z);
                total+=z-(m==5);
            }
            require(nums[7]==total && nums[8]==ceiling(Z(total)*1000000,k));
            if(total*d>a*k){a=total;d=k;}
            cap=total;
        }
        if(b==486) break;
        last=b;b+=1+(b-1)/32;if(b>486)b=486;++jumps;
    }
    require(!std::getline(g,line));
    require(cells.at("worst_extra")==a && cells.at("worst_k")==d && cells.at("max_extra")==cap);
    const Z D("2305843010027268528"),V("162661510119210228"),M=1000000;
    Z den=D*d,extra=V*a;
    require(cells.at("calls_draw_up_e6")==ceiling((den+extra)*M,den));
    require(cells.at("return_bits_draw_up_e6")==ceiling(61*(den+extra)*M,den));
    require(cells.at("selector_bits_draw_up_e6")==ceiling(61*extra*M,den));
    require(cells.at("with_40bit_count_up_e6")==ceiling((40*den+61*extra)*M,den));
    for(std::string label:{"census","conditional"}){
        Z H=label=="census"?Z(390292604):Z("3000000000001");
        Z top=487*(D+cap*H);
        require(cells.at(label+"_draws_up")==ceiling(487*D,H));
        require(cells.at(label+"_calls_up")==ceiling(top,H));
        require(cells.at(label+"_calls_with_retries_up")==ceiling(top*(D+1),H*D));
    }
    const Z p=(Z(1)<<61)-1;
    Z root;
    mpz_root(root.get_mpz_t(),p.get_mpz_t(),3);
    const Z N=14*486-6,words=N*486;
    require(N>4096 && N<=8192 && N==cells.at("nonzero_nodes_needed")+1);
    require(root*root*root<=p && (root+1)*(root+1)*(root+1)>p);
    std::cout<<"quantity,value\n";
    out("verified_budget_rows",b);
    out("floor_cube_root",root);
    out("eager_weights",words);
    out("eager_u64_bytes",8*words);
    out("prefix_eight_weights",8*486);
    out("index_bits_draw_up_e6",ceiling(13*M*extra,den));
    out("arity_bits_draw_up_e6",ceiling(2*M*extra,den));
    out("uniform_15bit_header_up_e6",ceiling(15*M*(den+extra),den));
}
