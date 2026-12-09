#include "../../photo_volcano_restart_20261017/source/json.hpp"
#include "../independent.hpp"
#include <openssl/sha.h>
#include <array>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <sys/stat.h>
using J=nlohmann::json;using U=std::uint64_t;
static void need(bool ok,const char* s){if(!ok)throw std::runtime_error(s);}
static J load(const char* p){std::ifstream f(p);need(bool(f),"open input");J x;f>>x;return x;}
static U number(const J& v){if(v.is_number_unsigned())return v.get<U>();if(v.is_number_integer()){auto n=v.get<std::int64_t>();need(n>=0,"negative integer");return U(n);}need(v.is_string(),"integer type");auto s=v.get<std::string>();std::size_t at=0;U n=std::stoull(s,&at);need(at==s.size()&&std::to_string(n)==s,"integer syntax");return n;}
static independent::Point point(const J& v){need(v.is_array()&&v.size()==2,"point shape");return {number(v[0]),number(v[1]),false};}
static std::string digest(const std::string& data){std::array<unsigned char,SHA256_DIGEST_LENGTH> d{};SHA256(reinterpret_cast<const unsigned char*>(data.data()),data.size(),d.data());std::ostringstream s;s<<std::hex<<std::setfill('0');for(auto b:d)s<<std::setw(2)<<unsigned(b);return s.str();}
int main(int argc,char** argv){try{
    need(argc==6,"usage: prepare FAMILY FIXTURES BASES PILOT NEW_OUTPUT");auto family=load(argv[1]),fixtures=load(argv[2]),bases=load(argv[3]),pilot=load(argv[4]);
    need(family.at("nodes").size()==46&&fixtures.size()==46&&bases.size()==46,"original curve count");U p=number(family.at("p")),r=number(family.at("subgroup_order"));
    need(number(pilot.at("p"))==p&&number(pilot.at("r"))==r,"pilot modulus binding");
    umask(0077);std::string out=argv[5];need(std::filesystem::create_directory(out),"output exists");
    J groups=J::array();U checks=0,cases=0,base_checks=0;std::set<U> curve_ids;
    for(const auto& node:family.at("nodes")){
        U id=number(node.at("id"));need(id<46&&curve_ids.insert(id).second,"curve index");auto key=std::to_string(id);need(fixtures.at(key).size()==100&&bases.at(key).size()==10,"case/base count");
        independent::Curve curve(p,number(node.at("a")),number(node.at("b")));std::map<U,std::map<U,J>> rows;
        for(const auto& row:fixtures.at(key)){
            std::set<std::string> names;for(auto i=row.begin();i!=row.end();++i)names.insert(i.key());
            need(names==std::set<std::string>({"P","Q","generator","id","key_index","point_order","rho_seed","target_order"}),"unexpected fixture field");
            U g=number(row.at("generator")),k=number(row.at("key_index"));need(g<10&&k<10&&rows[g].emplace(k,row).second,"generator/key index");
            auto P=point(row.at("P")),Q=point(row.at("Q"));need(curve.on(P)&&curve.on(Q)&&curve.times(r,P).infinity&&curve.times(r,Q).infinity,"P/Q membership/r-torsion");
            need(number(row.at("point_order"))==r&&number(row.at("target_order"))==r,"order metadata");checks+=2;++cases;
        }
        for(U g=0;g<10;++g){need(rows[g].size()==10&&bases.at(key).at(g).size()==12,"group shape");const auto& base=bases.at(key).at(g);auto P=rows[g].at(0).at("P");std::set<U> xs;
            for(const auto& encoded:base){auto B=point(encoded);need(curve.on(B)&&curve.times(r,B).infinity&&xs.insert(B.x).second,"base membership/r-torsion or sign orbit");++base_checks;}
            J targets=J::array();for(U k=0;k<10;++k){need(rows[g].at(k).at("P")==P,"changing generator");targets.push_back({{"instance_id","photo-volcano:C"+key+":G"+std::to_string(g)+":K"+std::to_string(k)},{"key_index",std::to_string(k)},{"Q",rows[g].at(k).at("Q")}});}
            if(id==0&&g==0){need(P==pilot.at("P")&&targets[0].at("Q")==pilot.at("Q")&&base==pilot.at("factor_base"),"exact pilot input binding");need(number(node.at("a"))==number(pilot.at("a"))&&number(node.at("b"))==number(pilot.at("b")),"pilot curve binding");}
            J group={{"schema","volcano.ic.public-group/v1"},{"curve_id",key},{"generator_index",std::to_string(g)},{"p",std::to_string(p)},{"a",std::to_string(number(node.at("a")))},{"b",std::to_string(number(node.at("b")))},{"r",std::to_string(r)},{"P",P},{"factor_base",base},{"targets",targets}};
            auto name="C"+key+"-G"+std::to_string(g)+".json",bytes=group.dump(2)+"\n";std::ofstream f(out+"/"+name);f<<bytes;need(bool(f),"group write");groups.push_back({{"curve",id},{"generator",g},{"level",node.at("level")},{"file",name},{"sha256",digest(bytes)},{"targets",10}});
        }
    }
    need(cases==4600&&checks==9200&&base_checks==5520&&groups.size()==460,"complete original workload");
    J result={{"schema","volcano.ic.group-input-manifest/v1"},{"curves",46},{"groups",groups},{"targets",cases},{"P_Q_checks",checks},{"factor_base_checks",base_checks},{"pilot_exact_match",true},{"check_method","separate affine/Euclidean membership and r-torsion equations; original hash-bound parameter provenance"},{"parameter_primality_or_cardinality_reproved",false}};
    std::ofstream manifest(out+"/manifest.json");manifest<<result.dump(2)<<'\n';need(bool(manifest),"manifest write");std::cout<<J({{"curves",46},{"groups",460},{"targets",cases},{"P_Q_checks",checks},{"base_checks",base_checks},{"pilot_exact_match",true}}).dump()<<'\n';return 0;
}catch(const std::exception& ex){std::cerr<<"GROUP_INPUT_ERROR "<<ex.what()<<'\n';return 1;}}
