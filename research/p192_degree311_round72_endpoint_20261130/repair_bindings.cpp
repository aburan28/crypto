// Supplementary native metadata qualification. No field/group arithmetic,
// scientific subprocess, mutation of original evidence, or producer-source patch.
#include <nlohmann/json.hpp>
#include <openssl/evp.h>
#include <array>
#include <cerrno>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <unistd.h>

namespace repair311 {
using J=nlohmann::json;
namespace fs=std::filesystem;
const fs::path study="research/p192_degree311_round72_endpoint_20261130";
const std::string p192="6277101735386680763835789423207666416083908700390324961279";
const std::string r192="6277101735386680763835789423176059013767194773182842284081";
struct Case {std::string id;unsigned t;int beta;};
const std::vector<Case> cases={{"ug_t16",16,0},{"ug_t17",17,0},{"ug_t256",256,0},{"ug_t257",257,0},
    {"us2_t16",16,1},{"us2_t17",17,1},{"us2_t256",256,1},{"us2_t257",257,1},{"zero_s0",1,-1}};
void need(bool ok,const std::string &why){if(!ok)throw std::runtime_error(why);}
fs::path full_path(const fs::path &p){return fs::absolute(p).lexically_normal();}
std::string bytes(const fs::path &p){std::ifstream f(p,std::ios::binary);need(bool(f),"open: "+p.string());std::ostringstream out;out<<f.rdbuf();need(!f.bad(),"read: "+p.string());return out.str();}
std::string hash_file(const fs::path &p){
    std::ifstream f(p,std::ios::binary);need(bool(f),"hash open: "+p.string());
    EVP_MD_CTX *ctx=EVP_MD_CTX_new();need(ctx!=nullptr,"hash allocation");
    try {need(EVP_DigestInit_ex(ctx,EVP_sha256(),nullptr)==1,"hash init");std::array<char,65536> buf{};
        while(f){f.read(buf.data(),buf.size());auto n=f.gcount();if(n)need(EVP_DigestUpdate(ctx,buf.data(),size_t(n))==1,"hash update");}
        need(!f.bad(),"hash read");unsigned char d[EVP_MAX_MD_SIZE];unsigned n=0;need(EVP_DigestFinal_ex(ctx,d,&n)==1,"hash finish");
        std::ostringstream out;for(unsigned i=0;i<n;++i)out<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(d[i]);std::string result=out.str();EVP_MD_CTX_free(ctx);return result;
    }catch(...){EVP_MD_CTX_free(ctx);throw;}
}
std::string text(const J &j){need(j.is_string(),"JSON string required");return j.get<std::string>();}
void integer_json(const J &j){need(!j.is_number_float(),"float in native result");if(j.is_structured())for(const auto &v:j)integer_json(v);}
J load_json(const fs::path &p){J j=J::parse(bytes(p));integer_json(j);return j;}
uint64_t count(const J &j){need(j.is_number_unsigned()||(j.is_number_integer()&&j.get<int64_t>()>=0),"nonnegative counter required");return j.get<uint64_t>();}
void add(uint64_t &a,uint64_t b){need(UINT64_MAX-a>=b,"counter overflow");a+=b;}
void sum_counts(J &total,const J &v){need(v.is_object(),"counter map");if(total.is_null())total=J::object();for(auto it=v.begin();it!=v.end();++it){uint64_t n=total.contains(it.key())?count(total[it.key()]):0;add(n,count(it.value()));total[it.key()]=n;}}
void sum_ledger(J &total,const J &v){need(v.is_object(),"stage map");if(total.is_null())total=J::object();for(auto it=v.begin();it!=v.end();++it)sum_counts(total[it.key()],it.value());}
void bind_file(J &report,const fs::path &path){
    std::string name=full_path(path).string(),hash=hash_file(path);
    if(report["files"].contains(name))need(text(report["files"][name])==hash,"file changed during qualification: "+name);
    report["files"][name]=hash;
}
void verify_bindings(const J &bindings){need(bindings.is_object()&&!bindings.empty(),"empty complete bindings");for(auto it=bindings.begin();it!=bindings.end();++it)need(hash_file(it.key())==text(it.value()),"bound bytes changed: "+it.key());}
J bound_json(J &report,const fs::path &p){repair311::bind_file(report,p);return load_json(p);}
void save_new(const fs::path &p,const J &j){
    int fd=::open(p.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);need(fd>=0,"exclusive output: "+p.string());
    try {std::string s=j.dump(2)+"\n";size_t off=0;while(off<s.size()){ssize_t n=::write(fd,s.data()+off,s.size()-off);if(n<0&&errno==EINTR)continue;need(n>0,"output write");off+=size_t(n);}need(::fsync(fd)==0,"output sync");::close(fd);}
    catch(...){::close(fd);throw;}
}
J initial_report(const std::string &mode){
    J out={{"schema","p192-endpoint-binding-supplement/v1"},{"mode",mode},{"status","failed"},{"files",J::object()},
        {"scope","Native JSON, integer-count and byte-binding qualification of retained outputs. No field/group arithmetic or scientific rerun. Producer mathematical checks and shared arithmetic remain separately identified."},
        {"first_attempt_status","INVALID: incomplete qualification; original mathematical outputs and failed O2 aggregate are retained"}};
    for(const auto &name:{"repair_bindings.cpp","build-repair.sh"}){fs::path p=study/name;out["supplementary_source_sha256"][p.string()]=hash_file(p);repair311::bind_file(out,p);}
    out["supplementary_executable_sha256"]=hash_file("/proc/self/exe");
    out["executable_custody"]="Runtime executable digest; the separately published external freeze binds it to supplementary sources. Producer source pins below remain unchanged.";
    return out;
}
void check_hash_manifest(J &report,const fs::path &manifest){
    repair311::bind_file(report,manifest);std::istringstream in(bytes(manifest));std::string line;std::set<std::string> seen;
    while(std::getline(in,line)){need(line.size()>=67&&line[64]==' '&&(line[65]==' '||line[65]=='*'),"sha256 manifest format");std::string hash=line.substr(0,64),name=line.substr(66);
        need(hash.find_first_not_of("0123456789abcdef")==std::string::npos&&!name.empty(),"sha256 manifest entry");need(seen.insert(full_path(name).string()).second,"duplicate hash manifest path");need(hash_file(name)==hash,"manifest digest changed: "+name);repair311::bind_file(report,name);}
    need(!seen.empty(),"empty hash manifest");
}
struct Arg {std::string value;bool path;};
Arg literal(const std::string &s){return {s,false};}
Arg path_arg(const fs::path &p){return {p.string(),true};}
void command(J &report,const fs::path &root,const std::string &label,const std::vector<Arg> &tail,int exit){
    fs::path stem=root/label;auto f=[&](const std::string &suffix){return fs::path(stem.string()+suffix);};
    for(const auto &suffix:{".exit",".resource.json",".stdout",".stderr"})repair311::bind_file(report,f(suffix));
    need(bytes(f(".exit"))==std::to_string(exit)+"\n","exit receipt: "+label);J r=load_json(f(".resource.json"));
    need(r.at("schema")=="endpoint-command-resource/v1"&&r.at("exit")==exit&&r.at("raw_wait_status")==exit*256,"wait4 status: "+label);
    for(const auto &key:{"system_cpu_us","user_cpu_us","wall_ns","max_rss_kib"})count(r.at(key));
    const std::vector<std::string> prefix{"timeout","--signal=TERM","--kill-after=5s","120s","taskset","-c","0"};
    const auto &argv=r.at("argv");need(argv.is_array()&&argv.size()==prefix.size()+tail.size(),"argv length: "+label);
    for(size_t i=0;i<prefix.size();++i)need(text(argv[i])==prefix[i],"wrapper argv: "+label);
    for(size_t i=0;i<tail.size();++i){std::string got=text(argv[prefix.size()+i]);need(tail[i].path?full_path(got)==full_path(tail[i].value):got==tail[i].value,"command argv: "+label);}
    report["command_exits"][full_path(f(".exit")).string()]=exit;
}
void exit_roster(const fs::path &root,size_t expected){size_t n=0;for(const auto &entry:fs::directory_iterator(root))if(entry.is_regular_file()&&entry.path().extension()==".exit")++n;need(n==expected,"complete exit-file roster: "+root.string());}
std::string status(const Case &c){return c.beta<0?"zero_denominator":c.t<257?"recovered":"no_hit";}
J indices(const Case &c){return c.t<257?J::array({c.t}):J::array();}
J semantics(const J &r){return {{"status",r.at("status")},{"scalar",r.at("scalar")},{"witnesses",r.at("witnesses")}};}
void decimal_string(const J &j){std::string s=text(j);need(!s.empty()&&s.size()<100&&(s.size()==1||s[0]!='0')&&s.find_first_not_of("0123456789")==std::string::npos,"canonical decimal string");}
void public_input(const J &j,const Case &c){
    const std::set<std::string> keys{"p","D","a","b","r","G","Q","P","U","alpha","beta","coverage","width"};
    need(j.is_object()&&j.size()==13,"public 13-field schema");for(auto it=j.begin();it!=j.end();++it)need(keys.count(it.key())==1,"private/unexpected public-input key");
    need(j.at("p")==p192&&j.at("r")==r192&&j.at("coverage")=="257"&&j.at("width")=="16"&&j.at("alpha")=="1"&&j.at("beta")==std::to_string(c.beta),"public layout/labels");
    for(const auto &k:{"p","D","a","b","r"})decimal_string(j.at(k));
    for(const auto &k:{"G","Q","P","U"}){const auto &point=j.at(k);need(point.is_array()&&point.size()==2,"finite point shape");for(const auto &coord:point){need(coord.is_array()&&coord.size()<=2,"quadratic coordinate shape");for(const auto &v:coord){decimal_string(v);std::string s=text(v);need(s.size()<p192.size()||(s.size()==p192.size()&&s<p192),"coordinate range");}}}
}
J differences(const J &a,const J &b){
    J result=J::array();std::set<std::string> stages;for(auto it=a.begin();it!=a.end();++it)stages.insert(it.key());for(auto it=b.begin();it!=b.end();++it)stages.insert(it.key());
    for(const auto &stage:stages){J x=a.value(stage,J::object()),y=b.value(stage,J::object());std::set<std::string> ops;for(auto it=x.begin();it!=x.end();++it)ops.insert(it.key());for(auto it=y.begin();it!=y.end();++it)ops.insert(it.key());
        for(const auto &op:ops){uint64_t u=x.contains(op)?count(x[op]):0,v=y.contains(op)?count(y[op]):0;if(u!=v)result.push_back({{"stage",stage},{"operation",op},{"source",u},{"target",v},{"target_minus_source",v>=u?std::to_string(v-u):"-"+std::to_string(u-v)}});}}
    return result;
}
void duration(const J &j){need(j.is_object()&&j.size()==2,"duration shape");count(j.at("process_cpu_ns"));count(j.at("wall_ns"));}
J without_resource_observations(J j){
    need(j.at("setup_duration").size()==5,"setup observation roster");for(const auto &key:{"import","field_and_source_checks","kernel_and_map_reconstruction","coefficient_certificates_and_bridge","total"})duration(j["setup_duration"].at(key));
    for(const auto &key:{"transport_input_import_duration","transport_guards_and_field_setup_duration","transport_coordinate_conversion_duration","transport_target_verification_duration","total_duration"}){duration(j.at(key));}
    count(j.at("max_rss_kib"));
    for(const auto &key:{"setup_duration","transport_input_import_duration","transport_guards_and_field_setup_duration","transport_coordinate_conversion_duration","transport_target_verification_duration","total_duration","max_rss_kib"})need(j.erase(key)==1,"missing excluded observation");
    need(j.at("transport_points").size()==4,"four-point transport roster");for(const auto &key:{"G","Q","P","U"}){duration(j["transport_points"].at(key).at("evaluation_duration"));need(j["transport_points"][key].erase("evaluation_duration")==1,"missing per-point observation");}
    return j;
}
void transported_point_binding(const J &row,const J &source,const J &target){
    auto padded=[](J p){for(auto &coord:p)while(coord.size()<2)coord.push_back("0");return p;};
    need(row.at("input")==padded(source)&&row.at("point")==padded(target)&&row.at("denominator_zero")==false,"transport point input/output binding");
    const auto &den=row.at("denominator");need(den.is_array()&&!den.empty()&&den.size()<=2,"nonzero denominator receipt");for(const auto &x:den)decimal_string(x);need(text(den.back())!="0","noncanonical zero denominator");
}
void solver_scope(const J &r,const Case &c,unsigned arm,const std::string &expected_k){
    need(r.at("arm")==arm&&r.at("status")==status(c)&&r.at("layout").at("coverage")==257&&r.at("layout").at("width")==16,"solver scope/status");
    J js=J::array();for(const auto &w:r.at("witnesses"))js.push_back(w.at("j"));need(js==indices(c),"exact witness set");
    if(status(c)=="recovered"){need(r.at("scalar")==expected_k,"recovered scalar differs from retained fixture answer");const auto &w=r["witnesses"].at(0);need(w.at("numerator")==std::to_string(c.t-1)&&w.at("denominator")==std::to_string(c.t+unsigned(c.beta))&&w.at("status")=="recovered"&&w.at("scalar")==r.at("scalar"),"recovered witness fields");}
    else{need(r.at("scalar").is_null(),"scalar returned on nonrecovery");if(c.beta<0){const auto &w=r["witnesses"].at(0);need(w.at("numerator")=="0"&&w.at("denominator")=="0"&&w.at("status")=="zero_denominator","zero denominator control");}}
    J ignored;sum_ledger(ignored,r.at("costs"));
}
void original_command_roster(J &report,const fs::path &original,const fs::path &replay){
    fs::path frozen=study/"build",fresh=replay/"build";
    command(report,original,"prepare",{path_arg(frozen/"frozen-driver-v2"),literal("--prepare"),path_arg(original)},0);
    for(const auto &c:cases){fs::path a=original/"cases"/c.id,b=replay/"cases"/c.id;
        command(report,original,c.id+"-transport",{path_arg(frozen/"frozen-bridge"),literal("--transport"),path_arg(a/"source.json"),path_arg(a/"target.json")},0);
        command(report,replay,c.id+"-transport",{path_arg(fresh/"bridge"),literal("--transport"),path_arg(a/"source.json"),path_arg(b/"target.json")},0);
        for(const std::string ep:{"source","target"})for(unsigned arm=0;arm<4;++arm){std::string label=c.id+"-"+ep+"-arm"+std::to_string(arm),file=ep+"-arm"+std::to_string(arm)+".json";
            command(report,original,label,{path_arg(frozen/"frozen-extractor"),literal("--solve"),path_arg(a/(ep+".json")),path_arg(a/file),literal(std::to_string(arm))},0);
            command(report,replay,label,{path_arg(fresh/"extractor"),literal("--solve"),path_arg((ep=="source"?a:b)/(ep+".json")),path_arg(b/file),literal(std::to_string(arm))},0);}
        command(report,original,c.id+"-check",{path_arg(frozen/"frozen-driver-v2"),literal("--check-case"),path_arg(original),literal(c.id),path_arg(original/"checks"/(c.id+".json"))},0);
        command(report,replay,c.id+"-replay",{path_arg(fresh/"driver"),literal("--replay-case"),path_arg(original),path_arg(replay),literal(c.id),path_arg(replay/"checks"/(c.id+".json"))},0);
    }
    command(report,original,"aggregate",{path_arg(frozen/"frozen-driver-v2"),literal("--aggregate-check"),path_arg(original),path_arg(original/"summary.json")},0);
    command(report,replay,"aggregate-replay",{path_arg(fresh/"driver"),literal("--aggregate-replay"),path_arg(original),path_arg(replay),path_arg(replay/"summary.json")},1);
    need(bytes(replay/"aggregate-replay.stderr")=="missing file bindings\n"&&!fs::exists(replay/"summary.json"),"retained aggregate failure differs");exit_roster(original,92);exit_roster(replay,91);
}
void check(J &report,const fs::path &original,const fs::path &replay){
    report["original_run"]=full_path(original).string();report["retained_O2_replay"]=full_path(replay).string();
    J manifest=bound_json(report,original/"manifest.json"),answers=bound_json(report,original/"fixture_answers.json"),summary=bound_json(report,original/"summary.json");
    J ids=J::array();for(const auto &c:cases)ids.push_back(c.id);
    need(manifest.at("schema")=="p192-endpoint-inputs/v1"&&manifest.at("fixture_ids")==ids&&manifest.at("coverage")==257&&manifest.at("width")==16&&manifest.at("source_inputs").size()==9,"original exact manifest scope");
    need(manifest.at("fixture_answers_sha256")==hash_file(original/"fixture_answers.json")&&answers.at("schema")=="p192-endpoint-fixture-answers/v1"&&answers.at("fixtures").size()==9,"retained fixture answers");
    const J producer=manifest.at("source_sha256");need(producer.is_object()&&producer.size()==11,"producer pin roster");
    for(auto it=producer.begin();it!=producer.end();++it){need(hash_file(it.key())==text(it.value()),"producer source changed");repair311::bind_file(report,it.key());}report["original_producer_source_sha256"]=producer;
    check_hash_manifest(report,study/"FROZEN_INPUTS.v2.sha256");need(bytes(original/"pre-call.sha256")==bytes(study/"FROZEN_INPUTS.v2.sha256")&&bytes(replay/"pre-replay.sha256")==bytes(study/"FROZEN_INPUTS.v2.sha256"),"v2 pre-call/replay manifests differ");
    check_hash_manifest(report,original/"output-sha256.txt");check_hash_manifest(report,replay/"replay-executables.sha256");
    for(const auto &name:{"pre-replay.sha256","start-utc.txt","commands.sh","driver-build.stdout","driver-build.stderr","bridge-build.stdout","bridge-build.stderr","extractor-build.stdout","extractor-build.stderr"})repair311::bind_file(report,replay/name);
    J stage_totals=J::object(),status_counts=J::object(),transport_totals=J::object(),comparisons=J::array();uint64_t verified=0,verification_additions=0,reference_additions=0,solver_rows=0;
    report["case_ids"]=ids;report["original_binding_gaps"]=J::object();
    for(size_t ci=0;ci<cases.size();++ci){const auto &c=cases[ci];fs::path a=original/"cases"/c.id,b=replay/"cases"/c.id;
        J source=bound_json(report,a/"source.json"),target=bound_json(report,a/"target.json"),fresh_target=bound_json(report,b/"target.json");public_input(source,c);public_input(target,c);public_input(fresh_target,c);
        need(manifest["source_inputs"].at(c.id)==hash_file(a/"source.json")&&target==fresh_target,"source digest/target replay");
        for(const auto &name:{"p","D","r","alpha","beta","coverage","width"})need(source.at(name)==target.at(name),"transport changed public setting");
        const J &answer=answers["fixtures"][ci];need(answer.at("id")==c.id&&answer.at("t")==c.t&&answer.at("expected_status")==status(c)&&answer.at("expected_witness_indices")==indices(c),"fixture answer scope");decimal_string(answer.at("fixture_scalar_outside_solver"));
        J old_case=bound_json(report,original/"checks"/(c.id+".json")),new_case=bound_json(report,replay/"checks"/(c.id+".json"));
        need(old_case.at("schema")=="p192-endpoint-case-check/v1"&&old_case.at("id")==c.id&&old_case.at("status")=="passed"&&old_case.at("solver_results_checked")==8&&old_case.at("source_sha256")==producer,"original mathematical case proof");
        need(new_case.at("schema")=="p192-endpoint-replay-case/v1"&&new_case.at("id")==c.id&&new_case.at("status")=="passed"&&new_case.at("solver_results_compared")==8&&new_case.at("source_sha256")==producer,"stored fresh case proof");
        std::set<std::string> expected_old;for(const auto &p:std::vector<fs::path>{original/"manifest.json",original/"fixture_answers.json",a/"source.json",a/"target.json",a/"target.json.receipt.json"})expected_old.insert(full_path(p).string());
        need(old_case.at("files").size()==5&&new_case.at("files")==J::object(),"retained binding defect differs");verify_bindings(old_case.at("files"));for(auto it=old_case["files"].begin();it!=old_case["files"].end();++it)need(expected_old.erase(it.key())==1,"unexpected old binding");need(expected_old.empty(),"old binding roster");
        report["original_binding_gaps"][c.id]={{"original_case_bindings",5},{"omitted_solver_bindings",8},{"fresh_case_bindings",0}};
        J transport=bound_json(report,a/"target.json.receipt.json"),fresh_transport=bound_json(report,b/"target.json.receipt.json");
        need(transport.at("schema")=="p192-degree311-quadratic-bridge/v1"&&transport.at("mode")=="--transport"&&transport.at("status")=="passed"&&fresh_transport.at("status")=="passed","transport status");
        need(old_case.at("transport").at("receipt")==transport&&without_resource_observations(transport)==without_resource_observations(fresh_transport),"all transport semantics/counters retained");
        need(transport.at("transport_output_sha256")==hash_file(a/"target.json")&&fresh_transport.at("transport_output_sha256")==hash_file(b/"target.json"),"transport output digest");
        need(transport.at("checks").size()==14,"transport check count");for(const auto &ok:transport["checks"])need(ok==true,"transport check false");
        need(transport.at("input_sha256").size()==3&&transport.at("source_sha256").size()==2,"transport hash scope");bool input_bound=false;
        for(auto it=transport["input_sha256"].begin();it!=transport["input_sha256"].end();++it){need(hash_file(it.key())==text(it.value()),"transport input bytes");repair311::bind_file(report,it.key());if(full_path(it.key())==full_path(a/"source.json"))input_bound=true;else need(producer.contains(it.key()),"unknown transport map input");}need(input_bound,"original source not bound by transport");
        for(auto it=transport["source_sha256"].begin();it!=transport["source_sha256"].end();++it)need(producer.contains(it.key())&&producer[it.key()]==it.value(),"transport producer pin mismatch");
        need(transport.at("codomain")==J{{"a",target.at("a")},{"b",target.at("b")}},"codomain receipt");J one_transport=J::object();
        for(const auto &name:{"G","Q","P","U"}){const auto &row=transport["transport_points"].at(name);transported_point_binding(row,source.at(name),target.at(name));sum_counts(one_transport,row.at("operations"));}
        need(old_case["transport"].at("operations")==one_transport,"case transport total");sum_counts(transport_totals,one_transport);
        need(old_case.at("results").size()==8&&old_case.at("ledger_comparisons").size()==4,"eight checked solver results");std::array<std::array<J,4>,2> raw;
        for(unsigned ep=0;ep<2;++ep){std::string endpoint=ep?"target":"source";const auto &ref=old_case.at("references").at(endpoint);need(ref.at("indices")==indices(c)&&ref.at("operations")==J{{"opaque_group_add_calls",513},{"point_negation_calls",0},{"scalar_multiplication_calls",0}},"complete recurrence witness reference");duration(ref.at("duration"));add(reference_additions,count(ref["operations"]["opaque_group_add_calls"]));
            for(unsigned arm=0;arm<4;++arm){std::string file=endpoint+"-arm"+std::to_string(arm)+".json";J actual=bound_json(report,a/file),fresh=bound_json(report,b/file);const auto &row=old_case["results"][ep*4+arm];
                need(actual==fresh&&row.at("result")==actual&&row.at("endpoint")==endpoint&&row.at("arm")==arm,"raw/embedded/O2 complete result differs");solver_scope(actual,c,arm,text(answer.at("fixture_scalar_outside_solver")));raw[ep][arm]=actual;++solver_rows;duration(row.at("checker_recomputation_duration"));
                auto &n=status_counts[endpoint][std::to_string(arm)][status(c)];n=(n.is_null()?0:count(n))+1;sum_ledger(stage_totals[endpoint][std::to_string(arm)],actual.at("costs"));
                const auto &v=row.at("original_verification");uint64_t ga=count(v.at("operations").at("opaque_group_add_calls"));add(verification_additions,ga);
                if(status(c)=="recovered"){need(v.at("status")=="verified_on_original_G_Q"&&v["operations"].at("scalar_multiplication_calls")==1&&ga>0,"retained original-point verification absent");duration(v.at("duration"));++verified;}
                else need(v.at("status")=="not_applicable_no_scalar"&&v.at("operations")==J{{"opaque_group_add_calls",0},{"point_negation_calls",0},{"scalar_multiplication_calls",0}},"nonrecovery verification scope");
            }
        }
        for(unsigned arm=0;arm<4;++arm){need(semantics(raw[0][arm])==semantics(raw[1][arm]),"endpoint semantic mismatch");J cmp={{"arm",arm},{"identical",raw[0][arm]["costs"]==raw[1][arm]["costs"]},{"differences",differences(raw[0][arm]["costs"],raw[1][arm]["costs"])}};need(old_case["ledger_comparisons"][arm]==cmp,"case ledger comparison");cmp["id"]=c.id;comparisons.push_back(cmp);}
        for(unsigned ep=0;ep<2;++ep){for(unsigned arm=1;arm<4;++arm)need(semantics(raw[ep][0])==semantics(raw[ep][arm]),"four-arm semantics");for(unsigned arm:{0u,1u})need(raw[ep][arm]["surface_sha256"]==raw[ep][arm+2]["surface_sha256"]&&raw[ep][arm]["zero_baby_chunks"]==raw[ep][arm+2]["zero_baby_chunks"],"within-endpoint same-tail transcript");}
    }
    need(summary.at("schema")=="p192-endpoint-summary/v1"&&summary.at("status")=="passed"&&summary.at("case_ids")==ids&&summary.at("source_sha256")==producer&&summary.at("files")==J::object(),"retained original summary scope/defect");
    need(summary.at("solver_stage_totals")==stage_totals&&summary.at("status_counts")==status_counts&&summary.at("ledger_comparisons")==comparisons&&summary.at("transport_operation_totals")==transport_totals,"recomputed summary differs");
    need(solver_rows==72&&verified==48&&reference_additions==9234&&summary.at("solver_results_checked")==solver_rows&&summary.at("original_scalar_verifications")==verified&&summary.at("original_verification_group_add_calls")==verification_additions&&summary.at("reference_group_add_calls")==reference_additions&&summary.at("map_setups_retained")==9,"complete count summary");
    for(const std::string ep:{"source","target"})for(unsigned a=0;a<4;++a)need(status_counts[ep][std::to_string(a)]==J{{"recovered",6},{"no_hit",2},{"zero_denominator",1}},"complete statuses per arm/endpoint");
    original_command_roster(report,original,replay);
    report["recomputed"]={{"solver_results",solver_rows},{"fresh_solver_results_compared",solver_rows},{"retained_original_scalar_verifications",verified},{"distinct_recovered_planted_targets",6},{"map_setups",9},{"point_maps",36},{"solver_stage_totals",stage_totals},{"status_counts",status_counts},{"ledger_comparisons",comparisons},{"transport_operation_totals",transport_totals},{"retained_original_verification_group_add_calls",verification_additions},{"reference_group_add_calls",reference_additions}};
    report["command_scope"]={{"original_successes",92},{"fresh_successes",90},{"fresh_expected_failed_aggregate",1}};
    report["remaining_obligation"]="Four previously unreached prospective mutation controls; this binding report does not claim they ran.";
    report["status"]="passed";verify_bindings(report.at("files"));report["bound_files"]=report["files"].size();
}
void check_mutations(J &report,const fs::path &root){
    J bindings=bound_json(report,root/"bindings.json");need(bindings.at("schema")=="p192-endpoint-binding-supplement/v1"&&bindings.at("mode")=="--check"&&bindings.at("status")=="passed","binding supplement incomplete");verify_bindings(bindings.at("files"));
    for(auto it=bindings["files"].begin();it!=bindings["files"].end();++it)repair311::bind_file(report,it.key());
    need(bindings.at("supplementary_source_sha256")==report.at("supplementary_source_sha256")&&bindings.at("supplementary_executable_sha256")==report.at("supplementary_executable_sha256"),"supplementary qualifier changed between phases");
    fs::path original=text(bindings.at("original_run")),fresh=text(bindings.at("retained_O2_replay")),driver=fresh/"build/driver";report["original_producer_source_sha256"]=bindings.at("original_producer_source_sha256");report["mutations"]=J::array();
    command(report,root,"bindings",{path_arg(study/"build/frozen-repair-bindings"),literal("--check"),path_arg(original),path_arg(fresh),path_arg(root/"bindings.json")},0);
    for(const std::string type:{"y","cost","scalar","removed"}){
        fs::path mutant=root/("mutant-"+type+".json");command(report,root,type+"-make",{path_arg(driver),literal("--mutate"),literal(type),path_arg(original),path_arg(mutant)},0);
        command(report,root,type+"-reject",{path_arg(driver),literal("--check-mutant"),literal(type),path_arg(original),path_arg(mutant)},1);
        std::string expected=type=="y"?"transport target off curve: Q\n":type=="removed"?"exact nine-fixture roster required\n":"native solver result/cost replay mismatch: ug_t16/target/3\n";
        need(bytes(root/(type+"-reject.stderr"))==expected,"mutation rejected for unexpected reason: "+type);
        J receipt=J::parse(bytes(root/(type+"-make.stdout")));integer_json(receipt);need(receipt.at("mutation")==type,"mutator type");
        fs::path source=type=="removed"?original/"manifest.json":original/"cases/ug_t16"/(type=="y"?"target.json":"target-arm3.json");
        need(full_path(text(receipt.at("original_file")))==full_path(source)&&full_path(text(receipt.at("mutant_file")))==full_path(mutant),"mutator original/output paths");
        need(receipt.at("original_sha256")==hash_file(source)&&receipt.at("mutant_sha256")==hash_file(mutant)&&hash_file(source)!=hash_file(mutant),"mutation byte receipt");repair311::bind_file(report,source);repair311::bind_file(report,mutant);
        report["mutations"].push_back({{"type",type},{"make_exit",0},{"reject_exit",1},{"expected_stderr",expected},{"receipt",receipt}});
    }
    exit_roster(root,9); // Current mutation-summary.exit is written only after this process exits.
    report["binding_report_sha256"]=hash_file(root/"bindings.json");report["mutation_controls_rejected"]=4;report["recomputed"]=bindings.at("recomputed");report["status"]="passed";
    report["qualification_boundary"]="Complete retained-output bindings plus four scheduled negative controls passed. Original first record stays INVALID; this is a separate requalification of preserved outputs, not a repeated positive benchmark or independent curve-arithmetic implementation.";
    verify_bindings(report.at("files"));report["bound_files"]=report["files"].size();
}
} // namespace repair311

int main(int argc,char **argv){
    using namespace repair311;J report;fs::path output;
    try {
        need(argc>=2,"usage: repair_bindings --check ORIGINAL REPLAY OUT | --check-mutations REQUAL_DIR OUT");std::string mode=argv[1];
        need((mode=="--check"&&argc==5)||(mode=="--check-mutations"&&argc==4),"repair arguments");output=argv[argc-1];need(!fs::exists(output),"repair output exists");report=initial_report(mode);
        if(mode=="--check")repair311::check(report,argv[2],argv[3]);else repair311::check_mutations(report,argv[2]);
        save_new(output,report);std::cout<<"supplementary qualification passed\n";return 0;
    }catch(const std::exception &e){std::cerr<<e.what()<<'\n';if(!output.empty()&&!fs::exists(output)){try{report["status"]="failed";report["error"]=e.what();save_new(output,report);}catch(...){}}return 1;}
}
