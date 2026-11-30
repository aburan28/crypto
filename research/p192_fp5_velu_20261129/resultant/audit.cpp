// SPDX-License-Identifier: GPL-3.0-or-later
// Separate native replay of stored timings and frozen admission criteria.
#define main external_audit_saved_main
#include "../external/audit.cpp"
#undef main
int main(int argc,char** argv){try{
  require(argc==4,"usage: audit RESULT SAMPLES ISOLATION");auto raw=read(argv[1]),sample_bytes=read(argv[2]),isolation_bytes=read(argv[3]);
  J r=J::parse(raw),iso=J::parse(isolation_bytes);require(r.at("schema")=="degree311-resultant-matrix/v1","schema");
  require(r.at("rounds").size()==432&&r.at("warmups").size()==48,"batch count");
  const auto& q=r.at("qualification");require(q.at("passed")==true&&q.at("exact_quadratic_pairs")==72&&q.at("jet_abscissas")==382&&q.at("kernel_points")==310&&q.at("full_signed_fixtures")==40&&q.at("map_families")==5&&q.at("addition_families")==3,"qualification coverage");
  const std::vector<std::string> families={"flint_resultant_fp5","flint_horner_fp5","flint_horner_fp","gmp_rational","pari","gmp_affine","pari_affine","openssl_affine"},clocks={"thread_cpu_ns_per_call","wall_ns_per_call"},workloads={"single","legacy6","signed40"};
  const std::vector<size_t> minimum={32,128,256,512,512,4096,4096,4096};
  const std::map<std::string,size_t> sizes={{"single",1},{"legacy6",6},{"signed40",40}};
  std::map<std::string,V> values;std::set<std::string> seen;size_t total=0,warm_total=0;
  for(const auto* set:{&r.at("warmups"),&r.at("rounds")}){size_t position=0;for(const auto& row:*set){
    bool warm=row.at("warmup");require(warm==(set==&r.at("warmups")),"warmup tag");std::string w=row.at("workload"),f=row.at("family"),a=row.at("arm");
    size_t round=row.at("round"),count=row.at("input_count"),sweeps=row.at("sweeps"),calls=row.at("calls");
    auto fit=std::find(families.begin(),families.end(),f);require(fit!=families.end(),"family");size_t fi=fit-families.begin();
    require(sizes.count(w)&&sizes.at(w)==count&&sweeps==(minimum[fi]+count-1)/count&&calls==sweeps*count,"batch sizing");
    require(round<9&&(!warm||round==0)&&(a==f+"_a"||a==f+"_b"),"round/arm");
    require(seen.insert(w+"/"+a+"/"+std::to_string(round)+"/"+(warm?"w":"m")).second,"duplicate batch");
    // Independently enumerate the prescribed rotation, including reverse order.
    size_t wi,arm;if(warm){wi=position/16;arm=position%16;}else{size_t rr=position/48,slot=(position%48)/16,pos=position%16;require(round==rr,"round order");wi=(slot+rr)%3;arm=(pos+rr*3+slot)%16;if((rr+slot)%2)arm=15-arm;}
    require(w==workloads.at(wi)&&f==families.at(arm/2)&&a==f+(arm%2?"_b":"_a"),"frozen schedule");++position;
    for(const auto& clock:clocks){double v=double(row.at(clock==clocks[0]?"thread_cpu_ns":"wall_ns").get<uint64_t>())/calls;require(v>0&&near(v,row.at(clock)),"per-call arithmetic");if(!warm){auto& out=values[w+"/"+a+"/"+clock];if(out.empty())out.resize(9,-1);require(out[round]==-1,"duplicate value");out[round]=v;}}
    if(warm)warm_total+=calls;else total+=calls;
  }}
  require(values.size()==96,"cell coverage");
  J initial=r;for(const auto* key:{"warmups","rounds","summary","aa_controls","paired_comparisons"})initial.erase(key);
  std::istringstream lines(sample_bytes);std::string line;size_t ns=0;while(std::getline(lines,line)){J s=J::parse(line);if(ns==0)require(s.at("setup")==initial,"incremental setup");else if(ns<=48)require(s==r.at("warmups").at(ns-1),"incremental warmup");else require(s==r.at("rounds").at(ns-49),"incremental sample");++ns;}require(ns==481,"incremental count");
  require(r.at("summary").size()==96,"summary count");seen.clear();for(const auto& s:r.at("summary")){std::string k=s.at("workload").get<std::string>()+"/"+s.at("arm").get<std::string>()+"/"+s.at("clock").get<std::string>();require(seen.insert(k).second,"summary duplicate");same_stats(s.at("summary"),values.at(k));}
  auto ratios=[&](const std::string& w,const std::string& a,const std::string& b,const std::string& c){V v;for(size_t i=0;i<9;++i)v.push_back(values.at(w+"/"+a+"_a/"+c)[i]/values.at(w+"/"+b+"_a/"+c)[i]);return v;};
  std::map<std::string,bool> aa;J failures=J::array();require(r.at("aa_controls").size()==48,"AA count");
  for(const auto& row:r.at("aa_controls")){std::string w=row.at("workload"),f=row.at("family"),c=row.at("clock");V v;for(size_t i=0;i<9;++i)v.push_back(values.at(w+"/"+f+"_a/"+c)[i]/values.at(w+"/"+f+"_b/"+c)[i]);same_vector(row.at("paired_ratios"),v);same_stats(row.at("summary"),v);double med=stats(v).at("median");bool ok=med>=.9&&med<=1.1&&std::all_of(v.begin(),v.end(),[](double x){return x>=.75&&x<=1.25;});require(row.at("accepted")==ok&&aa.emplace(w+"/"+f+"/"+c,ok).second,"AA decision");if(!ok)failures.push_back(row);}
  require(iso.at("run").at("exit_status")==0,"run exit");bool wall=iso.at("run").at("contended")==false;
  auto admitted=[&](const std::string& w,const std::string& a,const std::string& b,const std::string& c){return aa.at(w+"/"+a+"/"+c)&&aa.at(w+"/"+b+"/"+c)&&(c==clocks[0]||wall);};
  J comparisons=J::array(),rows=J::array();require(r.at("paired_comparisons").size()==96,"comparison count");seen.clear();
  for(auto p:r.at("paired_comparisons")){std::string w=p.at("workload"),f=p.at("family"),ref=p.at("reference"),c=p.at("clock");require(seen.insert(w+"/"+f+"/"+ref+"/"+c).second,"comparison duplicate");auto v=ratios(w,f,ref,c);same_vector(p.at("paired_ratios"),v);same_stats(p.at("summary"),v);require(p.at("aa_controls_pass")==bool(aa.at(w+"/"+f+"/"+c)&&aa.at(w+"/"+ref+"/"+c)),"comparison AA");p["admitted"]=admitted(w,f,ref,c);comparisons.push_back(p);}
  for(auto s:r.at("summary")){std::string w=s.at("workload"),f=s.at("family"),c=s.at("clock");s["admitted"]=admitted(w,f,f,c);rows.push_back(s);}
  J out={{"schema","p192-degree311-resultant-audit/v1"},{"status","native_replay_passed"},{"result_sha256",digest(raw)},{"samples_sha256",digest(sample_bytes)},{"isolation_sha256",digest(isolation_bytes)},{"measured_batches",432},{"warmup_batches",48},{"measured_calls",total},{"warmup_calls",warm_total},{"incremental_records",ns},{"aa_passed",48-failures.size()},{"aa_failed",failures.size()},{"failed_controls",failures},{"wall_isolation_uncontended",wall},{"rows",rows},{"comparisons",comparisons},{"scope","Native replay of stored arithmetic, schedule, completeness, incremental equality and frozen controls; no new curve execution or independent measurement; host visibility partial."}};
  out["record_metrics"]=J::array();
  for(const auto& row:rows)if(row.at("workload")=="legacy6"&&row.at("arm").get<std::string>().find("_a")==row.at("arm").get<std::string>().size()-2&&row.at("admitted")==true){
    std::string family=row.at("family"),clock=row.at("clock");if(std::find(families.begin(),families.begin()+5,family)==families.begin()+5)continue;
    auto s=row.at("summary");out["record_metrics"].push_back({{"name",family+"_legacy6_"+(clock==clocks[0]?"cpu":"wall")+"_s_per_call"},{"value",s.at("median").get<double>()*1e-9},{"min",s.at("min").get<double>()*1e-9},{"max",s.at("max").get<double>()*1e-9},{"n",9},{"unit",clock==clocks[0]?"cpu_s":"wall_s"},{"better","neutral"},{"note","Native arm-A median and ns-to-s conversion; six-point workload; A/A passes. Setup separate; no L2/walk claim."}});
  }
  for(const auto& row:comparisons)if(row.at("workload")=="legacy6"&&row.at("family")=="flint_resultant_fp5"&&row.at("admitted")==true){
    std::string ref=row.at("reference"),clock=row.at("clock");auto s=row.at("summary");out["record_metrics"].push_back({{"name","resultant_over_"+ref+"_legacy6_"+(clock==clocks[0]?"cpu":"wall")},{"value",s.at("median")},{"min",s.at("min")},{"max",s.at("max")},{"n",9},{"unit","ratio"},{"better","neutral"},{"note","Native paired time ratio; above one means resultant slower; both A/A controls pass. Observed range, no significance claim."}});
  }
  std::cout<<out.dump(2)<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
