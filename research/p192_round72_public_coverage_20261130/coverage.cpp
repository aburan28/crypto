// Public historical coordinates only. No target is synthesized from a scalar.
// The generated adapter renames exactly the frozen extractor's outer main.
#include "build/frozen-extractor.inc"
#include <filesystem>
#include <cerrno>
#include <fcntl.h>
#include <regex>
#include <sys/resource.h>
#include <unistd.h>

namespace coverage72 {
namespace fs=std::filesystem;
using U64=uint64_t;
const std::string study="research/p192_round72_public_coverage_20261130";
const std::string prior="research/p192_round72_tail_multipoint_20261130";
const std::string historical="research/cm-isogeny-attack-20261107/";
const std::array<std::string,3> target_ids{"public_Q","mu_G","relation_lambda_G"};
const std::map<std::string,std::string> input_pins{
 {historical+"round52-p192/input.json","25dd564a3bbe97139e8bc2e2a57a63191ed173e74493937eeda7c0a5f7d9e88f"},
 {historical+"round54-p192/P192-shift.json","ebec6a4832b33307d855d248fb25434e77bdd111299481d512aa6fb628385268"},
 {historical+"round57-p192/P192-degrees.json","4949cdc06b4d72372bb4691876722571cd725069ae75373565c13fb9fb1fdd72"}};
const std::map<std::string,std::string> prior_pins{
 {prior+"/extractor.cpp","9f7b0f302b4dfd26e1e235d8784156371acec33870fb2fa696ec7505f7fec91e"},
 {prior+"/row_evaluator.inc","ef43198bb5f566d5b468d3b9d9a5c9d7ad5f6d3c3f9c303858ecbd0cfa176eef"},
 {prior+"/experiments.inc","d54dbb9c44a451a0ab481b276f69fd0d92dba909ad5a01c7d9de4ee2f986090c"},
 {"research/p192_fp5_velu_20261129/replay/replay.cpp","f25065903f7cf3ade39ee91d4048418eae2ea45c3087a4905ff0428a1e03f80d"}};
const Z p192("6277101735386680763835789423207666416083908700390324961279");
const Z r192("6277101735386680763835789423176059013767194773182842284081");
const std::string boundary="Coordinate-only bounded coverage, not a full-order extractor or timing admission. Historical mu_G and relation_lambda_G are scalar-named fixtures; no target is generated here. Solver group calls are opaque; Field/FLINT internals, uninstrumented conversions/negations, allocation, hashing and serialization are not zero-cost. Separate references, setup, construction, rejected work and qualification are retained. Shared arithmetic is not independent arithmetic verification.";
const std::string rejected_boundary="One actual frozen-solver invocation rejects at invalid public U labels after its guards/subgroup/shift/label work. Its internal Meter is lost on exception; all pre-exception arithmetic and conversions are explicitly opaque, not zero or deducted from the retained duration/resource receipt.";
const std::set<std::string> observations{"input_import_duration","setup_duration","solver_duration","reference_duration","qualification_duration","control_construction_duration","invalid_label_duration","total_duration","max_rss_kib"};
J failure_context=J::object();

U64 cpu_ns(){timespec t{};require(clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t)==0,"CPU clock");return U64(t.tv_sec)*1000000000ULL+U64(t.tv_nsec);}
struct Timer{U64 start=cpu_ns();std::chrono::steady_clock::time_point wall=std::chrono::steady_clock::now();J elapsed()const{return {{"process_cpu_ns",cpu_ns()-start},{"wall_ns",std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-wall).count()}};}};
U64 natural(const J&j){require(j.is_number_unsigned()||(j.is_number_integer()&&j.get<int64_t>()>=0),"nonnegative integer required");return j.get<U64>();}
unsigned small_natural(const J&j){U64 n=natural(j);require(n<=UINT32_MAX,"small integer overflow");return unsigned(n);}
Z integer_string(const J&j){require(j.is_string(),"integer string required");auto s=j.get<std::string>();require(!s.empty()&&s.size()<100,"integer string size");Z n;require(mpz_set_str(n.get_mpz_t(),s.c_str(),10)==0&&n.get_str()==s,"canonical integer string required");return n;}
void no_floats(const J&j){require(!j.is_number_float(),"floating input forbidden");if(j.is_structured())for(const auto&x:j)no_floats(x);}
J read_json(const fs::path&p){J j=J::parse(read_bytes(p.string()));no_floats(j);return j;}
std::string digest(const fs::path&p){return sha256(read_bytes(p.string()));}
fs::path absolute_path(const fs::path&p){return fs::absolute(p).lexically_normal();}
void keys(const J&j,const std::set<std::string>&expected,const std::string&where){require(j.is_object(),where+": object required");std::set<std::string>actual;for(auto it=j.begin();it!=j.end();++it)actual.insert(it.key());require(actual==expected,where+": exact key roster required");}
void duration(const J&j){keys(j,{"process_cpu_ns","wall_ns"},"duration");for(const auto&v:j)natural(v);}
void hash_shape(const J&j){require(j.is_string(),"hash string required");auto s=j.get<std::string>();require(s.size()==64&&s.find_first_not_of("0123456789abcdef")==std::string::npos,"canonical SHA256 required");}
void write_new(const fs::path&p,const J&j){int fd=::open(p.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);require(fd>=0,"exclusive output: "+p.string());try{std::string s=j.dump(2)+"\n";size_t off=0;while(off<s.size()){ssize_t n=::write(fd,s.data()+off,s.size()-off);if(n<0&&errno==EINTR)continue;require(n>0,"output write");off+=size_t(n);}require(::fsync(fd)==0,"output sync");::close(fd);}catch(...){::close(fd);throw;}}
void bind_file(J&map,const fs::path&p){map[absolute_path(p).string()]=digest(p);}
void add_counts(J&sum,const J&j){if(sum.is_null())sum=J::object();require(j.is_object(),"counter object required");for(auto it=j.begin();it!=j.end();++it){U64 n=natural(it.value()),v=sum.contains(it.key())?natural(sum[it.key()]):0;require(UINT64_MAX-v>=n,"counter overflow");sum[it.key()]=v+n;}}
void add_stages(J&sum,const J&j){if(sum.is_null())sum=J::object();for(auto it=j.begin();it!=j.end();++it)add_counts(sum[it.key()],it.value());}
J pinned_inputs(){J j=J::object();for(const auto&[p,h]:input_pins){require(digest(p)==h,"historical input pin changed: "+p);j[p]=h;}return j;}
J pinned_sources(){J j=J::object();for(const auto&[p,h]:prior_pins){require(digest(p)==h,"frozen predecessor changed: "+p);j[p]=h;}for(const auto&p:std::vector<std::string>{study+"/coverage.cpp",study+"/build.sh",study+"/build/frozen-extractor.inc"})j[p]=digest(p);return j;}
J metadata(const std::string&mode){return {{"schema","p192-round72-public-coverage/v1"},{"mode",mode},{"status","passed"},{"source_sha256",pinned_sources()},{"input_sha256",pinned_inputs()},{"boundary",boundary},{"excluded_observations",observations}};}
J without_observations(J j){if(j.is_object()){for(const auto&k:observations)j.erase(k);for(auto&x:j)x=without_observations(x);}else if(j.is_array())for(auto&x:j)x=without_observations(x);return j;}
unsigned target_index(const std::string&id){for(unsigned i=0;i<target_ids.size();++i)if(id==target_ids[i])return i+4;throw std::runtime_error("unknown public target ID");}
unsigned fixed_width(unsigned c){require(c==1024||c==4096,"coverage must be 1024 or 4096");return c==1024?32:64;}
std::string case_id(const std::string&id,unsigned c,unsigned arm){target_index(id);fixed_width(c);require(arm<4,"arm must be 0..3");return id+"-c"+std::to_string(c)+"-arm"+std::to_string(arm);}

struct GroupCalls{
 const Curve&e;U64 adds=0,scalars=0,negs=0,memberships=0,canonical_checks=0,equalities=0;
 Point add(const Point&a,const Point&b){++adds;return e.add(a,b);}
 Point neg(const Point&a){++negs;return e.neg(a);}
 Point times(Point q,Z n){++scalars;if(n<0){q=neg(q);n=-n;}Point out;while(n>0){if(mpz_odd_p(n.get_mpz_t()))out=add(out,q);n>>=1;if(n>0)q=add(q,q);}return out;}
 bool on(const Point&q){++memberships;return e.on(q);}
 bool canonical(const Point&q){++canonical_checks;return r72::canonical(e.f,q);}
 bool equal(const Point&a,const Point&b){++equalities;return a==b;}
 J json()const{return {{"group_add_calls",adds},{"scalar_multiplication_calls",scalars},{"point_negation_calls",negs},{"curve_membership_calls",memberships},{"canonical_point_checks",canonical_checks},{"point_equality_checks",equalities}};}
};
void group_schema(const J&j){keys(j,{"group_add_calls","scalar_multiplication_calls","point_negation_calls","curve_membership_calls","canonical_point_checks","point_equality_checks"},"group ledger");for(const auto&n:j)natural(n);}
struct Context{
 Field f{{p192},P{1,0,1}};Curve e{f,p192-3,Z("2455155546008943817740293915197451784769108058161191238065")};
 Point G,Q,Pshift;J setup,import_duration;std::string id;
 explicit Context(const std::string&target):id(target){
  Timer importing;unsigned index=target_index(id);pinned_inputs();
  J source=r72::read_exact(historical+"round52-p192/input.json"),shift=r72::read_exact(historical+"round54-p192/P192-shift.json"),targets=r72::read_exact(historical+"round57-p192/P192-degrees.json");
  for(const auto&j:{source,shift,targets})require(integer_string(j.at("p"))==p192&&integer_string(j.at("r"))==r192&&integer_string(j.at("a"))==e.a&&integer_string(j.at("b"))==e.b,"fixed P192 source identity");
  require(targets.at("targets").size()==7&&source.at("G")==targets.at("G")&&source.at("Q")==targets.at("targets")[4].at("Q"),"historical source/target coordinate binding");
  for(unsigned i=0;i<3;++i)require(targets["targets"][i+4].at("name")==target_ids[i],"historical target index/name roster");
  G=r72::parse_point(source.at("G"),f);Q=r72::parse_point(targets["targets"][index].at("Q"),f);Pshift=r72::parse_point(shift.at("R_6S"),f);import_duration=importing.elapsed();
  Timer checking;GroupCalls o{e};J checks=J::object();auto check=[&](const std::string&k,bool v){require(v,"setup check failed: "+k);checks[k]=v;};
  check("p_prime",mpz_probab_prime_p(p192.get_mpz_t(),30)>0);check("r_prime",mpz_probab_prime_p(r192.get_mpz_t(),30)>0);check("quadratic_irreducible",f.irreducible_prime_degree());check("nonsingular",e.nonsingular());
  check("three_canonical",o.canonical(G)&&o.canonical(Q)&&o.canonical(Pshift));check("three_on_curve",o.on(G)&&o.on(Q)&&o.on(Pshift));
  check("finite_distinct_rational_G_Q",!G.infinity&&!Q.infinity&&!o.equal(G,Q)&&r72::basepoint(G)&&r72::basepoint(Q));
  check("G_in_r_subgroup",o.times(G,r192).infinity);check("Q_in_r_subgroup",o.times(Q,r192).infinity);check("nonrational_double_shift",!r72::basepoint(o.times(Pshift,2)));
  setup={{"checks",checks},{"group_operations",o.json()},{"opaque_calls",{{"historical_json_imports",3},{"point_parses",3},{"probable_prime_calls",2},{"irreducibility_calls",1},{"nonsingular_calls",1}}},{"setup_duration",checking.elapsed()}};
 }
 r72::Input input(unsigned c,const Point&u,const Z&a,const Z&b)const{return {G,Q,Pshift,u,r192,a,b,c,fixed_width(c)};}
};
J public_input(const Context&x,const r72::Input&in){return {{"p",p192.get_str()},{"D",Z(p192-1).get_str()},{"a",x.e.a.get_str()},{"b",x.e.b.get_str()},{"r",r192.get_str()},{"G",r72::encode(in.G)},{"Q",r72::encode(in.Q)},{"P",r72::encode(in.shift)},{"U",r72::encode(in.U)},{"alpha",in.alpha.get_str()},{"beta",in.beta.get_str()},{"coverage",std::to_string(in.coverage)},{"width",std::to_string(in.width)}};}
void public_schema(const J&j){keys(j,{"p","D","a","b","r","G","Q","P","U","alpha","beta","coverage","width"},"public coordinate input");}
Point control_U(const Context&x,J&receipt){Timer t;GroupCalls o{x.e};Point u=o.times(o.add(x.G,o.neg(x.Q)),17);require(!u.infinity&&r72::basepoint(u)&&o.canonical(u)&&o.on(u),"zero-denominator control construction");receipt={{"group_operations",o.json()},{"formula","U=[17](G-Q), constructed solely from supplied coordinates"},{"control_construction_duration",t.elapsed()}};return u;}
J reference_walk(const Context&x,const r72::Input&in){Timer t;GroupCalls o{x.e};Point a=in.shift,b=o.add(in.shift,in.U);J indices=J::array();for(unsigned j=0;j<in.coverage;++j){if(o.equal(a,b))indices.push_back(j);if(j+1<in.coverage){a=o.add(a,in.G);b=o.add(b,in.Q);}}require(o.adds==2*U64(in.coverage)-1&&o.equalities==in.coverage,"reference recurrence count");return {{"indices",indices},{"covered_indices",in.coverage},{"group_operations",o.json()},{"reference_duration",t.elapsed()}};}

// Exact result shape and permitted sparse counter schemas. Every nonzero
// conditional counter is retained; full values must match fresh replay. This
// does not independently recompute the inherited polynomial/FLINT arithmetic.
void counter_stage(const J&j,const std::set<std::string>&required,const std::set<std::string>&optional,const std::string&name){require(j.is_object(),"solver stage object: "+name);std::set<std::string>actual;for(auto it=j.begin();it!=j.end();++it){require(natural(it.value())>0,"zero sparse counter: "+name);actual.insert(it.key());require(required.count(it.key())||optional.count(it.key()),"unexpected solver counter: "+name+"/"+it.key());}for(const auto&k:required)require(actual.count(k),"missing solver counter: "+name+"/"+k);}
void solver_schema(const J&j,unsigned coverage,unsigned arm){
 keys(j,{"status","scalar","witnesses","zero_baby_chunks","layout","arm","surface_sha256","costs"},"solver result");require(natural(j.at("arm"))==arm,"solver arm mismatch");hash_shape(j.at("surface_sha256"));
 unsigned b=fixed_width(coverage),m=2*b+1,full=coverage/m,n=(arm&1)?(coverage+m-1)/m:full,chunk=1;while(chunk*chunk<b)++chunk;
 const J&l=j.at("layout");keys(l,{"coverage","width","full_blocks","paired_blocks","chunk_size","tail_indices","stored_point_slots","max_individual_degree","max_product_coefficient_slots","dense_product_slot_bound"},"solver layout");
 J expected={{"coverage",coverage},{"width",b},{"full_blocks",full},{"paired_blocks",n},{"chunk_size",chunk},{"tail_indices",(arm&1)?0:coverage-full*m},{"stored_point_slots",2*(b+1)+2*n+5},{"dense_product_slot_bound",2*(2*chunk+1)*(2*chunk+1)}};
 for(auto it=expected.begin();it!=expected.end();++it)require(l.at(it.key())==it.value(),"solver layout formula: "+it.key());
 require(natural(l.at("max_individual_degree"))<=2*chunk&&natural(l.at("max_product_coefficient_slots"))>0&&natural(l.at("max_product_coefficient_slots"))<=natural(l.at("dense_product_slot_bound")),"solver logical storage/degree bounds");
 require(j.at("witnesses").is_array()&&j.at("witnesses").size()<=1&&j.at("zero_baby_chunks").is_array(),"witness/zero array scope");
 unsigned previous=0;bool first=true;for(const auto&w:j["witnesses"]){bool recovered=w.at("status")=="recovered";keys(w,recovered?std::set<std::string>{"j","numerator","denominator","status","scalar"}:std::set<std::string>{"j","numerator","denominator","status"},"signed witness");unsigned index=small_natural(w.at("j"));require(index<coverage&&(first||previous<index),"witness ordering/range");previous=index;first=false;integer_string(w.at("numerator"));integer_string(w.at("denominator"));require(recovered||w.at("status")=="zero_denominator","witness status");if(recovered)integer_string(w.at("scalar"));}
 std::set<std::pair<unsigned,unsigned>> zero_ids;std::pair<unsigned,unsigned> last{0,0};first=true;
 for(const auto&z:j["zero_baby_chunks"]){keys(z,{"baby","first_block","block_end"},"zero baby chunk");unsigned baby=small_natural(z.at("baby")),start=small_natural(z.at("first_block")),end=small_natural(z.at("block_end"));std::pair<unsigned,unsigned>id{start,baby};require(baby>=1&&baby<=b&&start<n&&start%chunk==0&&end==std::min(start+chunk,n)&&zero_ids.insert(id).second&&(first||last<id),"zero baby chunk identity/order");last=id;first=false;}
 const J&c=j.at("costs");require(c.is_object(),"solver costs: exact ledger required");std::set<std::string>stages{"guards","labels","layout","centres","surface_formation","surface_evaluation","transcript"};
 if(!(arm&1))stages.insert("tail");
 if(arm&2){stages.insert("evaluation_setup");stages.insert("evaluation_teardown");}
 if(!zero_ids.empty())stages.insert("leaf_scan");
 if(c.contains("witness_checks")){require(!zero_ids.empty(),"witness work without zero surface");stages.insert("witness_checks");}
 if(j.at("status")=="recovered"){stages.insert("scalar_recovery");stages.insert("final_verification");}
 keys(c,stages,"solver costs");
 counter_stage(c.at("guards"),{"group_add_calls","curve_membership_calls"},{},"guards");require(c["guards"]["curve_membership_calls"]==4,"solver guard membership count");
 for(const std::string s:{"labels","layout"})counter_stage(c.at(s),{"group_add_calls"},{},s);
 counter_stage(c.at("centres"),{"signed_point_pair_checks"},{"clipped_candidates"},"centres");require(c["centres"]["signed_point_pair_checks"]==n&&!c["centres"].contains("clipped_candidates"),"fixed centres count");
 counter_stage(c.at("surface_formation"),{"extension_add_outside_group","extension_mul_outside_group"},{},"surface_formation");
 std::set<std::string>eval{"extension_add_outside_group","extension_mul_outside_group","baby_chunk_evaluations"};if(arm&2)for(const std::string s:{"flint_dense_coefficient_slots","flint_coefficient_conversions","flint_row_calls","flint_row_point_outputs","flint_output_conversions"})eval.insert(s);
 counter_stage(c.at("surface_evaluation"),eval,(arm&2)?std::set<std::string>{"zero_coefficient_rows"}:std::set<std::string>{},"surface_evaluation");
 U64 records=U64(b)*((n+chunk-1)/chunk);require(c["surface_evaluation"]["baby_chunk_evaluations"]==records,"surface evaluation scope");counter_stage(c.at("transcript"),{"surface_records"},{},"transcript");require(c["transcript"]["surface_records"]==records,"surface transcript scope");
 if(!(arm&1)){counter_stage(c.at("tail"),{"group_add_calls","signed_point_pair_checks"},{},"tail");require(c["tail"]["signed_point_pair_checks"]==coverage-full*m,"explicit tail scope");}
 if(arm&2){counter_stage(c.at("evaluation_setup"),{"flint_context_init","flint_root_conversions","flint_tree_builds","flint_root_slots"},{},"evaluation_setup");require(c["evaluation_setup"]==J{{"flint_context_init",1},{"flint_root_conversions",b},{"flint_tree_builds",1},{"flint_root_slots",b}},"FLINT setup count");counter_stage(c.at("evaluation_teardown"),{"flint_tree_frees","flint_context_clear"},{},"evaluation_teardown");require(c["evaluation_teardown"]==J{{"flint_tree_frees",1},{"flint_context_clear",1}},"FLINT teardown count");require(natural(c["surface_evaluation"]["flint_output_conversions"])==natural(c["surface_evaluation"]["flint_row_point_outputs"])&&natural(c["surface_evaluation"]["flint_row_point_outputs"])==U64(b)*natural(c["surface_evaluation"]["flint_row_calls"]),"FLINT output count");}
 if(!zero_ids.empty())counter_stage(c.at("leaf_scan"),{"leaf_factor_evaluations","extension_add_outside_group","extension_mul_outside_group"},{},"leaf_scan");
 if(c.contains("witness_checks")){const auto&w=c.at("witness_checks");counter_stage(w,{"group_add_calls","signed_point_pair_checks"},{"clipped_candidates"},"witness_checks");U64 adds=natural(w.at("group_add_calls")),clipped=w.contains("clipped_candidates")?natural(w["clipped_candidates"]):0;require(adds%4==0&&natural(w["signed_point_pair_checks"])+clipped==adds/2,"signed/clipped leaf count");}
 if(j.at("status")=="recovered"){counter_stage(c.at("scalar_recovery"),{"scalar_inverse_calls"},{},"scalar_recovery");require(c["scalar_recovery"]["scalar_inverse_calls"]==1,"scalar inverse count");counter_stage(c.at("final_verification"),{"group_add_calls"},{},"final_verification");}
}
J qualify_result(const Context&x,const r72::Input&in,const J&result,const J&reference,unsigned arm,bool zero){
 Timer t;solver_schema(result,in.coverage,arm);GroupCalls o{x.e};J indices=J::array(),witnesses=J::array();U64 reductions=0,mulreduce=0,scalar_checks=0;
 require(reference.at("indices").is_array()&&reference.at("indices").size()<=1,"reference unique index");
 // Verify any supplied scalar on the original public points before consulting
 // its witness copy. This also makes scalar=1 a nonvacuous negative control.
 if(!result.at("scalar").is_null()){Z k=integer_string(result.at("scalar"));require(k>=0&&k<r192&&o.equal(o.times(x.G,k),x.Q),"original-point scalar verification failed");++scalar_checks;}
 Point difference=o.add(in.G,o.neg(in.Q));
 for(const auto&w:result.at("witnesses")){unsigned j=small_natural(w.at("j"));indices.push_back(j);Z num=r72::modulo(Z(j)-in.alpha,in.r),den=r72::modulo(Z(j)+in.beta,in.r);reductions+=2;
  require(w.at("numerator")==num.get_str()&&w.at("denominator")==den.get_str(),"witness numerator/denominator mismatch");
  Point left=o.add(in.shift,o.times(in.G,j)),right=o.add(o.add(in.shift,in.U),o.times(in.Q,j));require(!left.infinity&&!right.infinity&&o.canonical(left)&&o.canonical(right)&&o.on(left)&&o.on(right)&&o.equal(left,right),"signed witness point mismatch");require(o.equal(o.times(difference,j),in.U),"witness coordinate relation mismatch");
  if(den==0){require(w.at("status")=="zero_denominator"&&num==0,"zero-denominator witness mismatch");}else{require(w.at("status")=="recovered"&&w.at("scalar")==result.at("scalar"),"witness scalar/status mismatch");Z k=integer_string(w.at("scalar"));require(k>=0&&k<in.r&&r72::modulo(den*k,in.r)==num,"recovered scalar equation mismatch");++mulreduce;}
  witnesses.push_back({{"j",j},{"left",r72::encode(left)},{"right",r72::encode(right)},{"signed_equality",true},{"coordinate_relation",true},{"scalar_equation",true}});
 }
 require(indices==reference.at("indices"),"complete sequential witness set mismatch");
 if(zero){require(indices==J::array({17})&&result.at("status")=="zero_denominator"&&result.at("scalar").is_null(),"zero control requires exact witness17 and null scalar");}
 else if(indices.empty()){require(result.at("status")=="no_hit"&&result.at("scalar").is_null(),"no-hit scalar/status inconsistency");}
 else{require(result.at("status")=="recovered"&&!result.at("scalar").is_null()&&scalar_checks==1,"main recovery status inconsistency");}
 return {{"witnesses",witnesses},{"group_operations",o.json()},{"scalar_ring_calls",{{"witness_modular_reductions",reductions},{"equation_multiply_reduce_calls",mulreduce}}},{"original_scalar_verifications",scalar_checks},{"qualification_duration",t.elapsed()}};
}
const std::set<std::string> case_checks{"cold_historical_coordinates_only","main_matches_complete_reference","main_signed_qualification","zero_control_exact17","zero_control_null_scalar","zero_matches_complete_reference","invalid_public_label_rejected","full_solver_ledgers_retained"};
J passed_checks(){J j=J::object();for(const auto&s:case_checks)j[s]=true;return j;}
J run_case(const std::string&id,unsigned coverage,unsigned arm){
 Timer total;std::string cid=case_id(id,coverage,arm);failure_context={{"case_id",cid},{"phase","metadata_and_cold_import"}};J out=metadata("--case");Context x(id);out["case_id"]=cid;out["target_id"]=id;out["target_index"]=target_index(id);out["coverage"]=coverage;out["width"]=fixed_width(coverage);out["arm"]=arm;out["input_import_duration"]=x.import_duration;out["setup"]=x.setup;
 r72::arm=arm;r72::Input main=x.input(coverage,x.G,1,0);out["main"]["input"]=public_input(x,main);failure_context["phase"]="main_solver";Timer main_timer;out["main"]["result"]=r72::solve(x.e,main);out["main"]["solver_duration"]=main_timer.elapsed();failure_context["main_result"]=out["main"]["result"];
 failure_context["phase"]="main_reference_and_signed_qualification";out["main"]["reference"]=reference_walk(x,main);out["main"]["qualification"]=qualify_result(x,main,out["main"]["result"],out["main"]["reference"],arm,false);
 failure_context["phase"]="zero_control_construction";Point u=control_U(x,out["zero_control_construction"]);r72::Input zero=x.input(coverage,u,17,-17);out["zero_control"]["input"]=public_input(x,zero);failure_context["phase"]="zero_control_solver";Timer zero_timer;out["zero_control"]["result"]=r72::solve(x.e,zero);out["zero_control"]["solver_duration"]=zero_timer.elapsed();failure_context["zero_result"]=out["zero_control"]["result"];
 failure_context["phase"]="zero_reference_and_signed_qualification";out["zero_control"]["reference"]=reference_walk(x,zero);out["zero_control"]["qualification"]=qualify_result(x,zero,out["zero_control"]["result"],out["zero_control"]["reference"],arm,true);
 failure_context["phase"]="invalid_label_solver";r72::Input bad=main;bad.alpha=2;std::string error;Timer bad_timer;try{r72::solve(x.e,bad);}catch(const std::exception&e){error=e.what();}require(error=="invalid public U labels","invalid-label solver did not reject at required guard");
 out["invalid_label_control"]={{"input",public_input(x,bad)},{"rejected",true},{"error",error},{"opaque_solver_invocations",1},{"preexception_boundary",rejected_boundary},{"invalid_label_duration",bad_timer.elapsed()}};
 out["checks"]=passed_checks();rusage usage{};require(getrusage(RUSAGE_SELF,&usage)==0,"getrusage");out["max_rss_kib"]=usage.ru_maxrss;out["total_duration"]=total.elapsed();failure_context["phase"]="exclusive_result_write";return out;
}

void metadata_check(const J&j,const std::string&mode){require(j.at("schema")=="p192-round72-public-coverage/v1"&&j.at("mode")==mode&&j.at("status")=="passed","record identity/status");require(j.at("source_sha256")==pinned_sources(),"exact source hash map required");require(j.at("input_sha256")==pinned_inputs(),"exact input hash map required");require(j.at("boundary")==boundary&&j.at("excluded_observations")==J(observations),"scope/exclusion boundary changed");}
void reference_schema(const J&j){keys(j,{"indices","covered_indices","group_operations","reference_duration"},"reference");group_schema(j.at("group_operations"));duration(j.at("reference_duration"));}
void qualification_schema(const J&j){keys(j,{"witnesses","group_operations","scalar_ring_calls","original_scalar_verifications","qualification_duration"},"qualification");group_schema(j.at("group_operations"));keys(j.at("scalar_ring_calls"),{"witness_modular_reductions","equation_multiply_reduce_calls"},"scalar ring calls");for(const auto&n:j["scalar_ring_calls"])natural(n);natural(j.at("original_scalar_verifications"));duration(j.at("qualification_duration"));}
J validate_case(const J&j){
 keys(j,{"schema","mode","status","source_sha256","input_sha256","boundary","excluded_observations","case_id","target_id","target_index","coverage","width","arm","input_import_duration","setup","main","zero_control_construction","zero_control","invalid_label_control","checks","max_rss_kib","total_duration"},"case record");metadata_check(j,"--case");
 std::string id=j.at("target_id").get<std::string>();unsigned c=small_natural(j.at("coverage")),arm=small_natural(j.at("arm"));require(j.at("case_id")==case_id(id,c,arm)&&j.at("width")==fixed_width(c)&&j.at("target_index")==target_index(id),"case tuple identity");keys(j.at("checks"),case_checks,"mandatory checks");for(const auto&v:j["checks"])require(v.is_boolean()&&v==true,"false/nonboolean mandatory check");duration(j.at("input_import_duration"));duration(j.at("total_duration"));natural(j.at("max_rss_kib"));
 Context x(id);keys(j.at("setup"),{"checks","group_operations","opaque_calls","setup_duration"},"setup");duration(j["setup"]["setup_duration"]);group_schema(j["setup"]["group_operations"]);require(without_observations(j["setup"])==without_observations(x.setup),"setup checks/counters mismatch");
 J work={{"setup",x.setup.at("group_operations")}},scalar_work=J::object();J construction;Point u=control_U(x,construction);keys(j.at("zero_control_construction"),{"group_operations","formula","control_construction_duration"},"control construction");duration(j["zero_control_construction"]["control_construction_duration"]);require(without_observations(j["zero_control_construction"])==without_observations(construction),"control construction ledger mismatch");work["control_construction"]=construction.at("group_operations");
 for(const std::string name:{"main","zero_control"}){
  const J&row=j.at(name);keys(row,{"input","result","reference","qualification","solver_duration"},name);public_schema(row.at("input"));duration(row.at("solver_duration"));r72::Input in=name=="main"?x.input(c,x.G,1,0):x.input(c,u,17,-17);require(row["input"]==public_input(x,in),"historical public input mismatch: "+name);
  reference_schema(row.at("reference"));J reference=reference_walk(x,in);require(without_observations(row["reference"])==without_observations(reference),"complete reference/cost mismatch: "+name);qualification_schema(row.at("qualification"));J qualified=qualify_result(x,in,row.at("result"),reference,arm,name=="zero_control");require(without_observations(row["qualification"])==without_observations(qualified),"signed qualification/cost mismatch: "+name);work[name+"_reference"]=reference["group_operations"];work[name+"_qualification"]=qualified["group_operations"];scalar_work[name]=qualified["scalar_ring_calls"];
 }
 const J&bad=j.at("invalid_label_control");keys(bad,{"input","rejected","error","opaque_solver_invocations","preexception_boundary","invalid_label_duration"},"invalid label control");public_schema(bad.at("input"));require(bad.at("input")==public_input(x,x.input(c,x.G,2,0))&&bad.at("rejected")==true&&bad.at("error")=="invalid public U labels"&&bad.at("opaque_solver_invocations")==1&&bad.at("preexception_boundary")==rejected_boundary,"invalid-label receipt mismatch");duration(bad.at("invalid_label_duration"));GroupCalls label{x.e};require(!label.equal(label.times(x.G,2),x.G),"invalid-label coordinate condition");work["invalid_label_coordinate_check"]=label.json();return {{"group_stages",work},{"scalar_ring_stages",scalar_work},{"setup_opaque_calls",x.setup.at("opaque_calls")}};
}
J semantic_result(const J&j){return {{"status",j.at("status")},{"scalar",j.at("scalar")},{"witnesses",j.at("witnesses")}};}
std::vector<fs::path> fixed_paths(const fs::path&dir){std::vector<fs::path>out;for(const auto&t:target_ids)for(unsigned c:{1024u,4096u})for(unsigned a=0;a<4;++a)out.push_back(dir/(case_id(t,c,a)+".json"));return out;}
J audit_paths(const std::vector<fs::path>&paths){
 Timer total;require(paths.size()==24,"exact 24-case roster required");J out=metadata("--audit");out["files"]=J::object();out["case_ids"]=J::array();out["solver_stage_totals"]=J::object();out["status_counts"]=J::object();out["checker_group_stage_totals"]=J::object();out["retained_group_stage_totals"]=J::object();out["checker_scalar_ring_stage_totals"]=J::object();out["retained_scalar_ring_stage_totals"]=J::object();out["checker_setup_opaque_call_totals"]=J::object();out["retained_setup_opaque_call_totals"]=J::object();out["cases"]=J::array();std::map<std::string,J>records;std::set<std::string>unique_paths;U64 verified=0;
 for(const auto&p:paths){require(unique_paths.insert(absolute_path(p).string()).second,"duplicate case path in audit");J j=read_json(p);std::string id=j.at("case_id").get<std::string>();require(p.filename()==id+".json","audit filename/case identity mismatch");require(!records.count(id),"duplicate case identity in audit");J checking=validate_case(j);add_stages(out["checker_group_stage_totals"],checking.at("group_stages"));add_stages(out["checker_scalar_ring_stage_totals"],checking.at("scalar_ring_stages"));add_counts(out["checker_setup_opaque_call_totals"],checking.at("setup_opaque_calls"));coverage72::bind_file(out["files"],p);records[id]=j;out["case_ids"].push_back(id);
  for(const std::string name:{"main","zero_control"}){const J&r=j[name]["result"];std::string a=std::to_string(natural(j["arm"])),s=r.at("status").get<std::string>();add_stages(out["solver_stage_totals"][name][a],r.at("costs"));auto&n=out["status_counts"][name][s];n=(n.is_null()?0:natural(n))+1;add_counts(out["retained_group_stage_totals"][name+"_reference"],j[name]["reference"]["group_operations"]);add_counts(out["retained_group_stage_totals"][name+"_qualification"],j[name]["qualification"]["group_operations"]);add_counts(out["retained_scalar_ring_stage_totals"][name],j[name]["qualification"]["scalar_ring_calls"]);verified+=natural(j[name]["qualification"]["original_scalar_verifications"]);}
  add_counts(out["retained_group_stage_totals"]["setup"],j["setup"]["group_operations"]);add_counts(out["retained_group_stage_totals"]["control_construction"],j["zero_control_construction"]["group_operations"]);add_counts(out["retained_setup_opaque_call_totals"],j["setup"]["opaque_calls"]);out["cases"].push_back({{"case_id",id},{"sha256",digest(p)},{"main_status",j["main"]["result"]["status"]},{"main_scalar",j["main"]["result"]["scalar"]},{"main_witnesses",j["main"]["result"]["witnesses"]}});
 }
 U64 semantic_comparisons=0,transcript_comparisons=0;for(const auto&t:target_ids)for(unsigned c:{1024u,4096u})for(unsigned a=0;a<4;++a){std::string id=case_id(t,c,a);require(records.count(id)==1,"missing fixed case: "+id);if(!a)continue;for(const std::string name:{"main","zero_control"}){const J&base=records.at(case_id(t,c,0)).at(name).at("result"),&now=records.at(id).at(name).at("result");require(semantic_result(base)==semantic_result(now),"cross-arm signed result mismatch");++semantic_comparisons;if(a>=2){const J&same=records.at(case_id(t,c,a-2)).at(name).at("result");require(same.at("surface_sha256")==now.at("surface_sha256")&&same.at("zero_baby_chunks")==now.at("zero_baby_chunks"),"same-tail backend transcript mismatch");++transcript_comparisons;}}}
 require(records.size()==24&&out["status_counts"]["zero_control"]==J{{"zero_denominator",24}},"complete audit scope");out["case_count"]=24;out["main_solver_outputs"]=24;out["zero_control_solver_outputs"]=24;out["rejected_label_solver_invocations"]=24;out["original_scalar_verifications"]=verified;out["checks"]={{"exact_24_unique_cases",true},{"cross_arm_signed_results",true},{"same_tail_backend_transcripts",true},{"zero17_controls",true}};out["cross_arm_semantic_comparisons"]=semantic_comparisons;out["same_tail_transcript_comparisons"]=transcript_comparisons;out["checker_boundary"]="Each case is re-imported and its complete recurrence/signed qualification recomputed with counted group calls. No solver is rerun; inherited solver counter values are checked for schema/invariants and retained for exact fresh comparison, not independently regenerated.";out["total_duration"]=total.elapsed();return out;
}
J audit_directory(const fs::path&dir){auto paths=fixed_paths(dir);std::set<std::string>expected;for(const auto&p:paths)expected.insert(p.filename().string());const std::regex pattern("^.+-c[0-9]+-arm[0-9]+\\.json$");for(const auto&entry:fs::directory_iterator(dir)){auto s=entry.path().filename().string();if(std::regex_match(s,pattern))require(expected.count(s),"unexpected case file in audit directory: "+s);}return audit_paths(paths);}
J compare_files(const fs::path&a,const fs::path&b){Timer t;J left=read_json(a),right=read_json(b),out=metadata("--compare");out["checker_group_stage_totals"]=J::object();out["checker_scalar_ring_stage_totals"]=J::object();out["checker_setup_opaque_call_totals"]=J::object();for(const J*record:{&left,&right}){J checking=validate_case(*record);add_stages(out["checker_group_stage_totals"],checking.at("group_stages"));add_stages(out["checker_scalar_ring_stage_totals"],checking.at("scalar_ring_stages"));add_counts(out["checker_setup_opaque_call_totals"],checking.at("setup_opaque_calls"));}require(without_observations(left)==without_observations(right),"strict case semantic/cost mismatch");out["files"]=J::object();coverage72::bind_file(out["files"],a);coverage72::bind_file(out["files"],b);out["case_id"]=left.at("case_id");out["checks"]={{"strict_full_case_semantic_match",true},{"both_complete_case_records_qualified",true}};out["total_duration"]=t.elapsed();return out;}
void mutate(const std::string&kind,const fs::path&in,const fs::path&out){J j=read_json(in);require(j.at("mode")=="--case","case mutation input");if(kind=="scalar")j["main"]["result"]["scalar"]="1";else if(kind=="witness"){require(j["zero_control"]["result"]["witnesses"].size()==1,"zero witness mutation scope");j["zero_control"]["result"]["witnesses"][0]["j"]=18;}else if(kind=="cost"){auto&n=j["main"]["result"]["costs"]["guards"]["group_add_calls"];n=natural(n)+1;}else if(kind=="missing-ledger")require(j["main"]["result"].erase("costs")==1,"missing ledger mutation");else if(kind=="omitted-check")require(j["checks"].erase("main_signed_qualification")==1,"omitted check mutation");else if(kind=="omitted-hash")require(j["input_sha256"].erase(historical+"round57-p192/P192-degrees.json")==1,"omitted hash mutation");else throw std::runtime_error("unknown case mutation");write_new(out,j);std::cout<<J{{"kind",kind},{"original_file",in.string()},{"original_sha256",digest(in)},{"mutant_file",out.string()},{"mutant_sha256",digest(out)}}.dump()<<'\n';}
void mutate_audit(const std::string&kind,const fs::path&dir,const fs::path&out){auto paths=fixed_paths(dir);J roster=J::array(),hashes=J::object();for(const auto&p:paths){roster.push_back(absolute_path(p).string());coverage72::bind_file(hashes,p);}if(kind=="missing")roster.erase(roster.size()-1);else if(kind=="duplicate")roster[roster.size()-1]=roster[0];else throw std::runtime_error("unknown audit mutation");J j={{"schema","p192-public-coverage-audit-manifest/v1"},{"case_files",roster},{"files",hashes},{"source_sha256",pinned_sources()},{"input_sha256",pinned_inputs()}};write_new(out,j);std::cout<<J{{"kind",kind},{"mutant_file",out.string()},{"mutant_sha256",digest(out)}}.dump()<<'\n';}
J check_audit_manifest(const fs::path&path){J j=read_json(path);keys(j,{"schema","case_files","files","source_sha256","input_sha256"},"audit manifest");require(j.at("schema")=="p192-public-coverage-audit-manifest/v1"&&j.at("source_sha256")==pinned_sources()&&j.at("input_sha256")==pinned_inputs(),"audit manifest identity/pins");require(j.at("case_files").is_array()&&j["case_files"].size()==24,"exact 24-case roster required");std::set<std::string>unique;std::vector<fs::path>paths;for(const auto&v:j["case_files"]){require(v.is_string(),"case path string required");fs::path p=v.get<std::string>();require(p.is_absolute()&&unique.insert(absolute_path(p).string()).second,"duplicate case path in audit");paths.push_back(p);}std::set<std::string>bound;for(auto it=j.at("files").begin();it!=j.at("files").end();++it){bound.insert(it.key());hash_shape(it.value());require(digest(it.key())==it.value().get<std::string>(),"audit manifest file changed");}require(bound==unique,"exact case file bindings required");J out=audit_paths(paths);coverage72::bind_file(out["files"],path);return out;}
} // namespace coverage72

int main(int argc,char**argv){using namespace coverage72;fs::path output;bool is_case=false;try{
 require(argc>=2,"usage: coverage --case TARGET COVERAGE ARM OUT | --audit DIR OUT | --compare ORIGINAL FRESH OUT | --mutate KIND IN OUT | --mutate-audit missing|duplicate DIR OUT | --check-audit MANIFEST OUT");std::string mode=argv[1];J result;
 auto small=[](const char*s){J j=std::string(s);Z n=integer_string(j);require(n>=0&&n<=4096,"small argument range");return unsigned(n.get_ui());};
 if(mode=="--case"){require(argc==6,"case arguments");output=argv[5];is_case=true;require(!fs::exists(output)&&!fs::exists(output.string()+".failure.json"),"case output already exists");result=run_case(argv[2],small(argv[3]),small(argv[4]));}
 else if(mode=="--audit"){require(argc==4,"audit arguments");output=argv[3];require(!fs::exists(output),"output exists");result=audit_directory(argv[2]);}
 else if(mode=="--compare"){require(argc==5,"compare arguments");output=argv[4];require(!fs::exists(output),"output exists");result=compare_files(argv[2],argv[3]);}
 else if(mode=="--mutate"){require(argc==5,"mutation arguments");mutate(argv[2],argv[3],argv[4]);return 0;}
 else if(mode=="--mutate-audit"){require(argc==5,"audit mutation arguments");mutate_audit(argv[2],argv[3],argv[4]);return 0;}
 else if(mode=="--check-audit"){require(argc==4,"audit manifest arguments");output=argv[3];require(!fs::exists(output),"output exists");result=check_audit_manifest(argv[2]);}
 else throw std::runtime_error("unknown mode");
 write_new(output,result);std::cout<<"completed "<<mode<<'\n';return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';if(is_case&&!output.empty()&&!fs::exists(output)){try{failure_context["schema"]="p192-public-coverage-failure/v1";failure_context["status"]="failed";failure_context["error"]=e.what();failure_context["boundary"]="Partial checkpoint only. Work lost inside a throwing inherited solver has no complete counter ledger; native command resource/stderr/exit receipts remain required.";write_new(output.string()+".failure.json",failure_context);}catch(const std::exception&receipt_error){std::cerr<<"failure receipt: "<<receipt_error.what()<<'\n';}}return 1;}
}
