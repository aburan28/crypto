// Native result qualification: compare every semantic field, excluding only
// explicitly named descriptive resource observations. No curve arithmetic.
#include <nlohmann/json.hpp>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
using J=nlohmann::json;
void need(bool b,const char*s){if(!b)throw std::runtime_error(s);}
J read(const char*p){std::ifstream f(p);need(bool(f),"input open");J j;f>>j;return j;}
void strip(J&j){
    if(j.is_object()) {
        for(const char*k:{"evaluation_duration","setup_duration","qualification_duration","total_duration","max_rss_kib"})j.erase(k);
        for(auto&v:j.items())strip(v.value());
    } else if(j.is_array())for(auto&v:j)strip(v);
}
void scope(const J&j){
    need(j.at("schema")=="p192-degree311-quadratic-bridge/v1"&&j.at("status")=="passed","record schema/status");
    need(j.at("checks").is_object()&&!j.at("checks").empty(),"missing checks");
    for(const auto&v:j.at("checks").items())need(v.value().is_boolean()&&v.value().get<bool>(),"failed/nonboolean check");
    if(j.at("mode")=="--toy")need(j.at("point_count")==48&&j.at("finite_kernel_poles")==2&&j.at("points").size()==48,"complete toy scope");
    else if(j.at("mode")=="--p192")need(j.at("rational_fixtures").size()==28&&j.at("shift_translation_panel").size()==6,"complete P192 scope");
    else throw std::runtime_error("unsupported scientific mode");
}
int main(int argc,char**argv){try{
    need(argc==4||argc==5,"usage: check_results --compare EXPECTED FRESH; --mutate INPUT OUTPUT MODE");
    std::string mode=argv[1];J a=read(argv[2]);
    if(mode=="--compare"){
        need(argc==4,"compare args");J b=read(argv[3]);scope(a);scope(b);strip(a);strip(b);
        need(a==b,"semantic native replay differs");std::cout<<"All semantic fields and full fixed scope match.\n";
    } else {
        need(mode=="--mutate"&&argc==5,"mutation args");std::string mutation=argv[4];
        need(a.at("mode")=="--toy","toy mutation input");
        if(mutation=="remove-point")a["points"].erase(a["points"].begin());
        else if(mutation=="false-check")a["checks"]["toy_known_map"]=false;
        else if(mutation=="changed-cost")a["points"][0]["operations"]["curve_checks"]=999;
        else if(mutation=="changed-y"){
            bool changed=false;
            for(auto&row:a["points"])if(!row.at("point").is_null()){
                row["point"][1][0]=row["point"][1][0]=="0"?"1":"0";changed=true;break;
            }
            need(changed,"no finite output for mutation");
        } else throw std::runtime_error("unknown mutation");
        std::ifstream existing(argv[3]);need(!existing.good(),"mutation output exists");
        std::ofstream out(argv[3]);need(bool(out),"mutation output open");out<<a.dump(2)<<'\n';
    }
    return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
