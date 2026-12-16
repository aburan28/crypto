#include "../../photo_volcano_restart_20261017/source/json.hpp"
#include "../independent.hpp"
#include <openssl/hmac.h>
#include <array>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <sys/stat.h>
using J=nlohmann::json;using U=std::uint64_t;
static void need(bool ok,const char* s){if(!ok)throw std::runtime_error(s);}
static J load(const std::string& p){std::ifstream f(p);need(bool(f),"open input");J x;f>>x;return x;}
static U n(const J& x){return x.is_string()?std::stoull(x.get<std::string>()):x.get<U>();}
static independent::Point point(const J& x){return {n(x[0]),n(x[1]),false};}
static J wire(independent::Point P){need(!P.infinity,"control infinity");return J::array({std::to_string(P.x),std::to_string(P.y)});}
static J semantic(const std::string& p){std::ifstream f(p);need(bool(f),"journal open");std::string s;J rows=J::array();while(std::getline(f,s)){auto x=J::parse(s);std::string kind=x.at("kind");if(kind=="setup"||kind=="factor_base_logs_private"||kind=="target_probe_private"||kind=="target_recovery_private")rows.push_back(x);}return rows;}
int main(int argc,char** argv){try{
    need(argc>=2,"mode required");std::string mode=argv[1];
    if(mode=="prepare"){
        need(argc==5,"prepare BASE_CONTROL_INPUT BASE_CONFIG NEW_DIRECTORY");auto input=load(argv[2]),config=load(argv[3]);std::string out=argv[4];umask(0077);need(std::filesystem::create_directory(out),"control output exists");
        independent::Curve curve(n(input.at("p")),n(input.at("a")),n(input.at("b")));auto P=point(input.at("P"));U r=n(input.at("r"));need(r==139,"original finite control");
        J targets=J::array();for(U k=1;k<r;++k)targets.push_back({{"instance_id","finite-control:K"+std::to_string(k-1)},{"key_index",std::to_string(k-1)},{"Q",wire(curve.times(k,P))}});
        J group={{"schema","volcano.ic.public-group/v1"},{"curve_id","999"},{"generator_index","0"},{"p",input.at("p")},{"a",input.at("a")},{"b",input.at("b")},{"r",input.at("r")},{"P",input.at("P")},{"factor_base",input.at("factor_base")},{"targets",targets}};
        std::ofstream g(out+"/group.json");g<<group.dump(2)<<'\n';need(bool(g),"write group");std::ofstream seed(out+"/seed.hex");seed<<std::string(64,'0')<<'\n';need(bool(seed),"write control seed");
        config["schema"]="volcano.ic.bounded-group-config/v1";config["target_probe_limit"]="8";config["target_first_probe"]="direct";std::ofstream direct(out+"/direct-config.json");direct<<config.dump(2)<<'\n';need(bool(direct),"direct config write");config["target_first_probe"]="blind";std::ofstream blind(out+"/blind-config.json");blind<<config.dump(2)<<'\n';need(bool(blind),"blind config write");
        std::array<unsigned char,20> key{};key.fill(0x0b);const std::string message="Hi There";std::array<unsigned char,32> d{};unsigned size=0;
        need(HMAC(EVP_sha256(),key.data(),int(key.size()),reinterpret_cast<const unsigned char*>(message.data()),message.size(),d.data(),&size)&&size==32,"HMAC vector call");std::ostringstream hex;hex<<std::hex<<std::setfill('0');for(auto b:d)hex<<std::setw(2)<<unsigned(b);
        need(hex.str()=="b0344c61d8db38535ca8afceaf0bf12b881dc200c9833da726e9376c2e32cff7","RFC4231 HMAC-SHA256 test case 1");
        std::cout<<J({{"prepared_targets",138},{"RFC4231_test_case_1",true}}).dump()<<'\n';return 0;
    }
    if(mode=="check"){
        need(argc==4,"check RUN_ONE RUN_TWO");std::string a=argv[2],b=argv[3];need(semantic(a+"/setup.private.jsonl")==semantic(b+"/setup.private.jsonl"),"seeded setup replay mismatch");
        U checked=0;for(U k=0;k<138;++k){auto suffix="/K"+std::to_string(k);auto x=semantic(a+suffix+"/records.private.jsonl"),y=semantic(b+suffix+"/records.private.jsonl");need(x==y,"semantic target replay mismatch");need(x.back().at("kind")=="target_recovery_private"&&n(x.back().at("k"))==k+1,"finite-control recovered scalar");auto input=load(a+suffix+"/input.json");independent::Curve curve(n(input.at("p")),n(input.at("a")),n(input.at("b")));need(curve.times(k+1,point(input.at("P")))==point(input.at("Q")),"independent finite-control equation");++checked;}
        std::cout<<J({{"finite_nonzero_targets_checked",checked},{"seeded_semantic_replay_equal",true}}).dump()<<'\n';return 0;
    }
    if(mode=="corrupt"){
        need(argc==5,"corrupt JOURNAL NEW_JOURNAL probe|recovery");std::string kind=std::string(argv[4])=="probe"?"target_probe_private":"target_recovery_private";
        need(!std::filesystem::exists(argv[3]),"negative output exists");std::ifstream f(argv[2]);need(bool(f),"negative input open");std::ofstream out(argv[3]);std::string s;bool changed=false;
        while(std::getline(f,s)){auto row=J::parse(s);if(!changed&&row.at("kind")==kind){row["offset"]=n(row.at("offset"))?"0":"1";changed=true;}out<<row.dump()<<'\n';}
        need(changed&&bool(out),"negative journal write");std::cout<<"Corrupted one recorded offset for rejection control.\n";return 0;
    }
    throw std::runtime_error("unknown control mode");
}catch(const std::exception& ex){std::cerr<<"BATCH_CONTROL_ERROR "<<ex.what()<<'\n';return 1;}}
