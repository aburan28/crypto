// Native evidence/transport checker. No research arithmetic is delegated.
#include <nlohmann/json.hpp>
#include <gmpxx.h>
#include <openssl/evp.h>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <set>
#include <map>
#include <iostream>
using J=nlohmann::json;
using Z=mpz_class;
void need(bool b,const std::string&m){if(!b)throw std::runtime_error(m);}
std::string bytes(const std::string&p){std::ifstream f(p,std::ios::binary);need(bool(f),"read "+p);std::string s((std::istreambuf_iterator<char>(f)),{});need(s.size()<64*1024*1024,"evidence size cap");return s;}
J read(const std::string&p){return J::parse(bytes(p));}
void write(const std::string&p,const J&j,int indent=-1){std::ofstream f(p);need(bool(f),"write "+p);f<<j.dump(indent)<<'\n';need(bool(f),"write completion");}
std::string digest(const std::string&s){unsigned char out[EVP_MAX_MD_SIZE];unsigned n=0;need(EVP_Digest(s.data(),s.size(),out,&n,EVP_sha256(),nullptr)==1,"hash");std::ostringstream x;for(unsigned i=0;i<n;++i)x<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(out[i]);return x.str();}
Z z(const J&j){return Z(j.get<std::string>());}
Z mod(Z n,const Z&r){mpz_mod(n.get_mpz_t(),n.get_mpz_t(),r.get_mpz_t());return n;}
Z inv(const Z&n,const Z&r){Z i;need(mpz_invert(i.get_mpz_t(),n.get_mpz_t(),r.get_mpz_t())!=0,"invert");return i;}
unsigned wid(unsigned r,bool cubic){unsigned b=1;if(cubic){while(b*b*b<r*r)++b;}else{unsigned s=1;while((s+1)*(s+1)<=r)++s;b=std::max(1u,s/2);}return std::min(b,(r-1)/2);}
uint64_t journal(const std::string&path,const J&j){
    std::ifstream f(path);need(bool(f),"journal open");size_t rows=0,controls=0;std::string line;
    while(std::getline(f,line)){J r=J::parse(line);if(r.at("kind")=="row"){need(rows<j.at("rows").size()&&r.at("row")==j.at("rows")[rows++],"journal row");}else{need(r.at("kind")=="control","journal kind");need(controls<j.at("controls").size()&&r.at("row")==j.at("controls")[controls++],"journal control");}}
    need(rows==j.at("rows").size()&&controls==(j.contains("controls")?j.at("controls").size():0),"journal completeness");return rows+controls;
}
void output_scalar(const J&res,const Z&k){need(!res.at("scalar").is_null()&&z(res.at("scalar"))==k,"output scalar");}
void witness(const J&row,unsigned j,bool zero,const Z&r,const Z&alpha,const Z&beta){
    need(row.at("reference_indices")==J::array({j}),"reference index");auto&res=row.at("result");need(res.at("witnesses").size()==1,"witness count");auto&w=res.at("witnesses")[0];need(w.at("j")==j,"witness index");
    Z den=mod(Z(j)+beta,r),num=mod(Z(j)-alpha,r);need(w.at("denominator")==den.get_str()&&w.at("numerator")==num.get_str(),"equation fields");
    need((den==0)==zero,"denominator expectation");if(zero){need(res.at("status")=="zero_denominator"&&w.at("status")=="zero_denominator"&&res.at("scalar").is_null(),"zero denominator output");}
    else{need(res.at("status")=="recovered"&&w.at("status")=="recovered","recovery status");Z k=mod(num*inv(den,r),r);output_scalar(res,k);need(z(w.at("scalar"))==k,"witness scalar");}
}
J audit(const std::string&dir) {
    J small=read(dir+"/small.json"),big=read(dir+"/p192.json"),out;
    std::map<unsigned,unsigned> orders{{11,7},{17,19},{211,199}};
    std::set<std::tuple<unsigned,unsigned,std::string>> seen;
    std::set<std::tuple<unsigned,unsigned,std::string,unsigned>> controls;
    unsigned complete=0,partial=0,cm_same_cost=0,cm_same_witness=0;uint64_t transport_mul=0;
    J arms=J::object();
    auto total=[&](const std::string&name,const J&r){
        J&a=arms[name];if(a.is_null())a={{"queries",0},{"statuses",J::object()},{"operation_totals",J::object()}};
        a["queries"]=a["queries"].get<uint64_t>()+1;auto&s=a["statuses"][r.at("status").get<std::string>()];s=(s.is_null()?0:s.get<uint64_t>())+1;
        for(auto&[stage,counts]:r.at("costs").items())for(auto&[op,n]:counts.items()){need(n.is_number_unsigned(),"counter type");auto&v=a["operation_totals"][op];v=(v.is_null()?0:v.get<uint64_t>())+n.get<uint64_t>();}
    };
    for(auto&row:small.at("rows")){
        unsigned p=row.at("p"),k=row.at("k_fixture_only");std::string layout=row.at("layout_name");need(orders.count(p)&&k<orders[p],"small coverage member");need(layout=="sqrt"||layout=="cubic","layout name");need(seen.emplace(p,k,layout).second,"duplicate small case");
        unsigned r=orders[p];auto&res=row.at("result");need(res.at("layout").at("coverage")==r&&res.at("layout").at("width")==wid(r,layout=="cubic"),"small layout");output_scalar(res,Z(k));
        need(row.at("changed_scalar_rejected")==true&&row.at("rational_shift_rejected")==true,"negative controls missing");
        if(k>1){Z j=inv(mod(1-Z(k),Z(r)),Z(r));witness(row,j.get_ui(),false,Z(r),1,0);need(row.at("wrong_j_sign_rejected")==true,"sign control");}
        else{need(res.at("status")=="trivial","coordinate shortcut");need(row.at("reference_indices")== (k==0?J::array({1}):J::array()),"trivial reference");}
        std::string name="F"+std::to_string(p)+"_"+layout;total(name,res);
        if(p==211){
            auto&c=row.at("cm_complete_transport");auto&t=row.at("cm_target_only");++complete;++partial;
            output_scalar(c.at("result"),Z(k));output_scalar(t.at("result"),mod(z(small.at("cm").at("lambda"))*Z(k),Z(r)));
            need(c.at("reference_indices")==row.at("reference_indices"),"CM indices");++cm_same_witness;
            need(c.at("result").at("costs")==res.at("costs"),"CM count mismatch");++cm_same_cost;
            need(t.at("same_scalar_rejected")==bool(k!=0),"CM partial control");if(k)need(t.at("result").at("scalar")!=res.at("scalar"),"CM partial scalar invariant");
            transport_mul+=c.at("transport_costs").at("cm_transport").at("extension_mul_outside_group").get<uint64_t>();
            total(name+"_cm_complete",c.at("result"));total(name+"_cm_target_only",t.at("result"));
        }
    }
    need(seen.size()==450&&complete==398&&partial==398,"complete small scope");
    for(auto&row:small.at("controls")){
        unsigned p=row.at("p"),k=row.at("k_fixture_only"),s=row.at("s");std::string layout=row.at("layout_name");
        need(orders.count(p)&&k>1&&k<orders[p]&&(s==0||s==2)&&seen.count({p,k,layout}),"control member");need(controls.emplace(p,k,layout,s).second,"duplicate control");
        witness(row,s,true,Z(orders[p]),Z(s),-Z(s));total("zero_denominator_controls",row.at("result"));
    }
    need(controls.size()==876,"control scope");need(arms==small.at("summary").at("arms"),"native summary counters");
    need(small.at("summary").at("cm_complete_same_cost_ledgers")==cm_same_cost&&small.at("summary").at("cm_complete_same_witness_sets")==cm_same_witness,"CM native summary");
    need(small.at("cm").at("zeta")=="14"&&small.at("cm").at("lambda")=="106","CM calibration");
    out["small"]={{"standard_rows",seen.size()},{"zero_denominator_controls",controls.size()},{"cm_complete_rows",complete},{"cm_target_only_rows",partial},{"cm_identical_cost_ledgers",cm_same_cost},{"cm_identical_witness_sets",cm_same_witness},{"complete_transport_extra_multiplications",transport_mul},{"incremental_rows",journal(dir+"/small.json.progress.jsonl",small)},{"sha256",digest(bytes(dir+"/small.json"))}};
    arms=J::object();std::set<std::string> names;unsigned zero=0,synthetic=0,actual=0;Z r=z(big.at("r"));std::set<unsigned> wanted_s{2,3,4,5,8,13,17,22,26};std::set<unsigned> wanted_j{0,1,4,8,9,13,17,26};std::set<std::string> targets{"public_Q","mu_G","relation_lambda_G"};
    std::set<std::pair<std::string,unsigned>> historical;
    for(auto&row:big.at("rows")){
        std::string name=row.at("name");need(names.insert(name).second,"duplicate P192 row");auto&res=row.at("result");need(res.at("layout").at("coverage")==27&&res.at("layout").at("width")==4,"P192 prefix");total("p192_prefix",res);
        if(name.rfind("round63_",0)==0){unsigned j=z(row.at("alpha")).get_ui();need(wanted_j.count(j)&&z(row.at("beta"))==-Z(j),"historical labels");std::string target=name.substr(8,name.size()-8-1-std::to_string(j).size());need(targets.count(target)&&historical.emplace(target,j).second,"historical target");witness(row,j,true,r,Z(j),-Z(j));need(row.at("changed_witness_rejected")==true,"changed P192 index control");++zero;}
        else if(name.rfind("synthetic_s",0)==0){unsigned s=std::stoul(name.substr(11));need(wanted_s.erase(s)==1,"synthetic index");witness(row,s,false,r,1,0);Z k=mod(1-inv(Z(s),r),r);output_scalar(res,k);need(z(row.at("fixture_scalar_outside_solver"))==k,"synthetic fixture");++synthetic;}
        else{need(targets.count(name)&&res.at("status")=="no_hit"&&res.at("scalar").is_null()&&row.at("reference_indices").empty(),"actual prefix outcome");++actual;}
    }
    need(zero==24&&synthetic==9&&actual==3&&historical.size()==24&&wanted_s.empty(),"P192 scope");need(arms==big.at("summary").at("arms"),"P192 native summary");
    out["p192"]={{"rows",big.at("rows").size()},{"zero_denominator_controls",zero},{"synthetic_recovered",synthetic},{"actual_prefix_no_hit",actual},{"incremental_rows",journal(dir+"/p192.json.progress.jsonl",big)},{"sha256",digest(bytes(dir+"/p192.json"))}};
    out["all_checks_pass"]=true;out["scope"]="Native structure, exhaustive coverage, recovery equations, counter and journal audit; arithmetic replay is a separate recorded command.";
    return out;
}
int main(int argc,char**argv){try{
    need(argc==4,"usage: evidence --audit RUN_DIR OUT | --transport INPUT OUT | --mutate-small INPUT OUT | --mutate-p192 INPUT OUT");std::string mode=argv[1];
    if(mode=="--audit")write(argv[3],audit(argv[2]),2);
    else{J j=read(argv[2]);if(mode=="--transport"){need(j.dump(2)+"\n"==bytes(argv[2]),"canonical byte round trip");}
        else if(mode=="--mutate-small")j["rows"][0]["result"]["scalar"]="1";
        else if(mode=="--mutate-p192")j["rows"][0]["result"]["witnesses"][0]["j"]=1;
        else { throw std::runtime_error("unknown mode"); }
        write(argv[3],j);
    }
    std::cout<<"evidence operation passed\n";return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
