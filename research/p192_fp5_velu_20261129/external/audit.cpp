// Replay timing arithmetic and frozen admission rules; no curve benchmark rerun.
#include <nlohmann/json.hpp>
#include <openssl/sha.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
using J = nlohmann::json;
using V = std::vector<double>;
void require(bool ok, const std::string& s) { if (!ok) throw std::runtime_error(s); }
std::string read(const char* path) { std::ifstream f(path); require(bool(f),path); return {std::istreambuf_iterator<char>(f),{}}; }
std::string digest(const std::string& s) {
  unsigned char d[SHA256_DIGEST_LENGTH]; SHA256(reinterpret_cast<const unsigned char*>(s.data()),s.size(),d);
  std::ostringstream o; for (auto b:d) o<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(b); return o.str();
}
bool near(double a,double b) {return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=1e-12*std::max({1.0,std::abs(a),std::abs(b)});}
J stats(V v) { require(v.size()==9,"nine rounds"); std::sort(v.begin(),v.end());return {{"n",9},{"min",v.front()},{"median",v[4]},{"max",v.back()}}; }
void same_stats(const J& s,const V& v) {auto t=stats(v);require(s.at("n")==9,"n");for(auto k:{"min","median","max"})require(near(s.at(k),t.at(k)),std::string("summary ")+k);}
void same_vector(const J& a,const V& b) {require(a.size()==b.size(),"vector size");for(size_t i=0;i<b.size();++i)require(near(a[i],b[i]),"paired vector");}
int main(int argc,char** argv) {try {
  require(argc==4,"usage: audit RESULT SAMPLES ISOLATION");
  auto raw=read(argv[1]), sample_bytes=read(argv[2]), isolation_bytes=read(argv[3]);
  J r=J::parse(raw),iso=J::parse(isolation_bytes);
  require(r.at("schema")=="p192-degree311-external-matrix/v1"&&r.at("status")=="completed_output_checks_passed","result schema/status");
  require(r.at("rounds").size()==594&&r.at("warmups").size()==66,"batch count");
  require(r.at("qualification").at("fixtures").size()==40&&r.at("qualification").at("full_output_bytes_equal")==true,"qualification");
  require(r.at("qualification").at("map_families_checked")==7&&r.at("qualification").at("addition_families_checked")==4,"family coverage");
  std::vector<std::string> families=r.at("families"), clocks={"thread_cpu_ns_per_call","wall_ns_per_call"};
  require(families==std::vector<std::string>{"rust_direct","rust_paired","rust_trace","rust_polynomial","gmp_direct","gmp_rational","pari","rust_affine","gmp_affine","pari_affine","openssl_affine"},"families");
  std::map<std::string,size_t> sizes{{"single",1},{"legacy6",6},{"signed40",40}};
  std::map<std::string,V> values; std::set<std::string> observed;
  size_t total_calls=0;
  for (const auto* set:{&r.at("warmups"),&r.at("rounds")}) for(const auto& row:*set) {
    bool warm=row.at("warmup"); require(warm==(set==&r.at("warmups")),"warm-up tag");
    std::string w=row.at("workload"),f=row.at("family"),a=row.at("arm");
    size_t round=row.at("round"),calls=row.at("calls"),count=row.at("input_count"),sweeps=row.at("sweeps");
    auto fi=std::find(families.begin(),families.end(),f);require(fi!=families.end(),"family");
    require(sizes.count(w)&&count==sizes.at(w)&&calls==count*sweeps&&calls>0,"calls");
    size_t min=r.at("minimum_calls_per_batch").at(fi-families.begin()); require(sweeps==(min+count-1)/count,"batch size");
    require(round<9&&(!warm||round==0)&&(a==f+"_a"||a==f+"_b"),"arm/round");
    require(observed.insert(w+"/"+a+"/"+std::to_string(round)+"/"+(warm?"w":"m")).second,"duplicate batch");
    require(row.at("all_last_outputs_checked")==true,"output failure");
    for (auto clock:clocks) {
      std::string elapsed=clock==clocks[0]?"thread_cpu_ns":"wall_ns";
      double v=double(row.at(elapsed).get<uint64_t>())/calls; require(v>0&&near(v,row.at(clock)),"per-call timing");
      if(!warm) {auto& dest=values[w+"/"+a+"/"+clock]; if(dest.empty())dest.resize(9,-1);require(dest[round]==-1,"round duplicate");dest[round]=v;}
    }
    if(!warm)total_calls+=calls;
  }
  require(values.size()==132,"full cell/clock coverage");
  std::istringstream lines(sample_bytes); std::string line;size_t ns=0;
  while(std::getline(lines,line)) {J s=J::parse(line); if(ns==0)require(s.at("setup")==r.at("setup"),"incremental setup");else if(ns<=66)require(s==r.at("warmups").at(ns-1),"incremental warm-up");else require(s==r.at("rounds").at(ns-67),"incremental measured batch"); ++ns;}
  require(ns==661,"incremental sample count");
  require(r.at("summary").size()==132,"summaries");observed.clear();
  for(const auto& s:r.at("summary")) {std::string k=s.at("workload").get<std::string>()+"/"+s.at("arm").get<std::string>()+"/"+s.at("clock").get<std::string>();require(observed.insert(k).second,"duplicate summary");same_stats(s.at("summary"),values.at(k));}
  auto ratios=[&](const std::string& w,const std::string& a,const std::string& b,const std::string& c){V v;for(size_t i=0;i<9;++i)v.push_back(values.at(w+"/"+a+"/"+c)[i]/values.at(w+"/"+b+"/"+c)[i]);return v;};
  std::map<std::string,bool> aa;J failures=J::array();require(r.at("aa_controls").size()==66,"AA count");
  for(const auto& a:r.at("aa_controls")) {
    std::string w=a.at("workload"),f=a.at("family"),c=a.at("clock"),k=w+"/"+f+"/"+c;
    auto v=ratios(w,f+"_a",f+"_b",c);same_vector(a.at("paired_ratios"),v);same_stats(a.at("summary"),v);double med=stats(v).at("median");
    bool pass=med>=.9&&med<=1.1&&std::all_of(v.begin(),v.end(),[](double x){return x>=.75&&x<=1.25;});
    require(a.at("accepted")==pass&&aa.emplace(k,pass).second,"AA decision");if(!pass)failures.push_back(a);
  }
  require(iso.at("run").at("exit_status")==0,"isolation exit");bool wall=iso.at("run").at("contended")==false;
  auto admitted=[&](std::string w,std::string a,std::string b,std::string c){return aa.at(w+"/"+a+"/"+c)&&aa.at(w+"/"+b+"/"+c)&&(c==clocks[0]||wall);};
  J comparisons=J::array(),models=J::array(),rows=J::array();require(r.at("paired_comparisons").size()==36&&r.at("conditional_models").size()==168,"comparison count");
  observed.clear();
  for(auto p:r.at("paired_comparisons")) {
    std::string w=p.at("workload"),f=p.at("family"),c=p.at("clock");require(observed.insert(w+"/"+f+"/"+c).second,"duplicate comparison");
    auto v=ratios(w,f+"_a","pari_a",c);same_vector(p.at("paired_ratios"),v);same_stats(p.at("summary"),v);
    p["admitted"]=admitted(w,f,"pari",c);comparisons.push_back(p);
  }
  observed.clear();
  for(auto p:r.at("conditional_models")) {
    std::string w=p.at("workload"),f=p.at("family"),a=p.at("addition"),c=p.at("clock");require(observed.insert(w+"/"+f+"/"+a+"/"+c).second,"duplicate model");
    auto v=ratios(w,f+"_a",a+"_a",c);same_vector(p.at("paired_ratios"),v);same_stats(p.at("summary"),v);double k=stats(v).at("median");
    require(p.at("aa_controls_pass")==bool(aa.at(w+"/"+f+"/"+c)&&aa.at(w+"/"+a+"/"+c)),"model AA");
    require(p.at("m_for_at_most_10_percent_extra")==std::ceil(k/.1)&&p.at("m_for_at_most_1_percent_extra")==std::ceil(k/.01),"model arithmetic");
    p["admitted"]=admitted(w,f,a,c);models.push_back(p);
  }
  for(auto s:r.at("summary")) {std::string w=s.at("workload"),a=s.at("arm"),c=s.at("clock");s["admitted"]=aa.at(w+"/"+a.substr(0,a.size()-2)+"/"+c)&&(c==clocks[0]||wall);rows.push_back(s);}
  J out={{"schema","p192-degree311-external-audit/v1"},{"status","native_replay_passed"},{"result_sha256",digest(raw)},{"samples_sha256",digest(sample_bytes)},{"isolation_sha256",digest(isolation_bytes)},
    {"measured_batches",594},{"warmup_batches",66},{"measured_calls",total_calls},{"incremental_records",ns},{"aa_passed",66-failures.size()},{"aa_failed",failures.size()},{"failed_controls",failures},{"wall_isolation_uncontended",wall},{"rows",rows},{"comparisons",comparisons},{"conditional_models",models},
    {"scope","recomputes stored timing arithmetic, coverage, incremental equality and frozen controls; no new curve execution or independent measurement; host visibility remains partial"}};
  std::cout<<out.dump(2)<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
