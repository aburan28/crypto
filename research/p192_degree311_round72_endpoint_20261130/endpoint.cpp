// Native public-fixture generator and same-source endpoint qualification.
// build.sh changes only the frozen extractor's outer main name in this adapter.
#include "build/frozen-extractor.inc"
#include <filesystem>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <unistd.h>

namespace endpoint311 {
namespace fs=std::filesystem;
const std::string study="research/p192_degree311_round72_endpoint_20261130";
const std::string bridge_study="research/p192_degree311_quadratic_bridge_20261130";
const std::string old_study="research/p192_fp5_velu_20261129";
const std::string reference_file=old_study+"/runs/local-20261129T1954Z/result.json";
const std::string polynomial_file=old_study+"/basefield/local-20261129-a/result.json";
const std::string shift_file="research/cm-isogeny-attack-20261107/round54-p192/P192-shift.json";
struct Case {std::string id,family;unsigned t;int beta;};
const std::vector<Case> cases={
    {"ug_t16","U=G",16,0},{"ug_t17","U=G",17,0},{"ug_t256","U=G",256,0},{"ug_t257","U=G",257,0},
    {"us2_t16","U=G+Q",16,1},{"us2_t17","U=G+Q",17,1},{"us2_t256","U=G+Q",256,1},{"us2_t257","U=G+Q",257,1},
    {"zero_s0","U=G-Q",1,-1}};
const Case &find_case(const std::string &id){for(const auto &c:cases)if(c.id==id)return c;throw std::runtime_error("unknown fixture ID: "+id);}
uint64_t cpu(){timespec t{};require(clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t)==0,"CPU clock");return uint64_t(t.tv_sec)*1000000000ULL+uint64_t(t.tv_nsec);}
struct Timer {uint64_t start=cpu();std::chrono::steady_clock::time_point wall=std::chrono::steady_clock::now();
    J elapsed()const{return {{"process_cpu_ns",cpu()-start},{"wall_ns",std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-wall).count()}};}};
void no_floats(const J &j){require(!j.is_number_float(),"floating input forbidden");if(j.is_structured())for(const auto &v:j)no_floats(v);}
J read(const fs::path &p){J j=J::parse(read_bytes(p.string()));no_floats(j);return j;}
std::string digest(const fs::path &p){return sha256(read_bytes(p.string()));}
fs::path abs_path(const fs::path &p){return fs::absolute(p).lexically_normal();}
void write_new(const fs::path &path,const J &j){
    int fd=::open(path.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);require(fd>=0,"exclusive output: "+path.string());
    try {std::string bytes=j.dump(2)+"\n";size_t off=0;while(off<bytes.size()){ssize_t n=::write(fd,bytes.data()+off,bytes.size()-off);if(n<0&&errno==EINTR)continue;require(n>0,"output write");off+=size_t(n);}require(::fsync(fd)==0,"output sync");::close(fd);}
    catch(...){::close(fd);throw;}
}
J pins(){J out=J::object();for(const auto &p:std::vector<std::string>{
    study+"/endpoint.cpp",study+"/build.sh",study+"/build/frozen-extractor.inc",
    "research/p192_round72_tail_multipoint_20261130/extractor.cpp",
    "research/p192_round72_tail_multipoint_20261130/row_evaluator.inc",
    "research/p192_round72_tail_multipoint_20261130/experiments.inc",
    bridge_study+"/bridge.cpp",old_study+"/replay/replay.cpp",reference_file,polynomial_file,shift_file}){out[p]=digest(p);}
    return out;
}
uint64_t natural(const J &j){require(j.is_number_unsigned()||(j.is_number_integer()&&j.get<int64_t>()>=0),"nonnegative native integer required");return j.get<uint64_t>();}
void add_counts(J &sum,const J &counts){require(counts.is_object(),"counter object");if(sum.is_null())sum=J::object();for(auto it=counts.begin();it!=counts.end();++it){uint64_t n=natural(it.value()),old=sum.contains(it.key())?natural(sum[it.key()]):0;require(UINT64_MAX-old>=n,"counter overflow");sum[it.key()]=old+n;}}
void add_ledger(J &sum,const J &ledger){require(ledger.is_object(),"stage ledger object");if(sum.is_null())sum=J::object();for(auto it=ledger.begin();it!=ledger.end();++it)add_counts(sum[it.key()],it.value());}
J ledger_differences(const J &a,const J &b){
    J out=J::array();std::set<std::string> stages;for(auto it=a.begin();it!=a.end();++it)stages.insert(it.key());for(auto it=b.begin();it!=b.end();++it)stages.insert(it.key());
    for(const auto &stage:stages){J x=a.value(stage,J::object()),y=b.value(stage,J::object());std::set<std::string> ops;for(auto it=x.begin();it!=x.end();++it)ops.insert(it.key());for(auto it=y.begin();it!=y.end();++it)ops.insert(it.key());
        for(const auto &op:ops){uint64_t u=x.contains(op)?natural(x[op]):0,v=y.contains(op)?natural(y[op]):0;if(u!=v){Z delta(std::to_string(v));delta-=Z(std::to_string(u));out.push_back({{"stage",stage},{"operation",op},{"source",u},{"target",v},{"target_minus_source",delta.get_str()}});}}}
    return out;
}
struct Counted {
    const Curve &e;uint64_t additions=0,scalar_calls=0,negations=0;
    Point add(const Point &a,const Point &b){++additions;return e.add(a,b);}
    Point neg(Point q){++negations;return e.neg(q);}
    Point times(Point q,Z n){++scalar_calls;if(n<0){q=neg(q);n=-n;}Point r;while(n>0){if(mpz_odd_p(n.get_mpz_t()))r=add(r,q);n>>=1;if(n>0)q=add(q,q);}return r;}
    J json()const{return {{"opaque_group_add_calls",additions},{"scalar_multiplication_calls",scalar_calls},{"point_negation_calls",negations}};}
};
struct Base {
    const Z p=Z("6277101735386680763835789423207666416083908700390324961279"),r=Z("6277101735386680763835789423176059013767194773182842284081");
    Field f{{p},P{1,0,1}};Curve e{f,p-3,Z("2455155546008943817740293915197451784769108058161191238065")};
    Point g{false,P{Z("602046282375688656758213480587526111916698976636884684818")},P{Z("174050332293622031404857552280219410364023488927386650641")}},shift;
    Base(){J old=r72::read_exact(shift_file);require(r72::zz(old.at("p"))==p&&r72::zz(old.at("r"))==r,"shift identity");shift=r72::parse_point(old.at("R_6S"),f);require(e.on(g)&&e.on(shift)&&!r72::basepoint(e.times(shift,2)),"base fixture guards");}
};
Z answer(const Case &c,const Z &r){if(c.beta<0)return Z(2);Ring rr{r};Z denominator=Z(c.t)+c.beta;return rr.mod((Z(c.t)-1)*rr.inv(denominator));}
std::string expected_status(const Case &c){return c.beta<0?"zero_denominator":c.t<257?"recovered":"no_hit";}
J expected_indices(const Case &c){return c.t<257?J::array({c.t}):J::array();}
J make_input(const Base &base,const Case &c,J &receipt){
    Timer timer;Counted o{base.e};Z k=answer(c,base.r);Point q=o.times(base.g,k),u=c.beta<0?o.add(base.g,o.neg(q)):c.beta>0?o.add(base.g,q):base.g;
    require(!q.infinity&&q!=base.g&&!u.infinity,"nontrivial fixture required");
    receipt={{"id",c.id},{"family",c.family},{"t",c.t},{"fixture_scalar_outside_solver",k.get_str()},{"expected_status",expected_status(c)},
             {"expected_witness_indices",expected_indices(c)},{"construction_operations",o.json()},{"construction_duration",timer.elapsed()}};
    return {{"p",base.p.get_str()},{"D",Z(base.p-1).get_str()},{"a",base.e.a.get_str()},{"b",base.e.b.get_str()},{"r",base.r.get_str()},
            {"G",r72::encode(base.g)},{"Q",r72::encode(q)},{"P",r72::encode(base.shift)},{"U",r72::encode(u)},
            {"alpha","1"},{"beta",std::to_string(c.beta)},{"coverage","257"},{"width","16"}};
}
const std::set<std::string> public_keys{"p","D","a","b","r","G","Q","P","U","alpha","beta","coverage","width"};
void public_schema(const J &j){require(j.is_object()&&j.size()==public_keys.size(),"exact 13-field public input required");for(auto it=j.begin();it!=j.end();++it)require(public_keys.count(it.key())==1,"private/unexpected solver input field");}
fs::path case_dir(const fs::path &run,const Case &c){return run/"cases"/c.id;}
void prepare(const fs::path &run){
    require(!fs::exists(run/"manifest.json")&&!fs::exists(run/"fixture_answers.json"),"prepared run already exists");
    for(const auto &c:cases)require(!fs::exists(case_dir(run,c)/"source.json"),"source input already exists");
    fs::create_directories(run/"checks");Timer total;Base base;require(base.f.irreducible_prime_degree(),"quadratic field");
    J manifest={{"schema","p192-endpoint-inputs/v1"},{"coverage",257},{"width",16},{"fixture_ids",J::array()},{"source_inputs",J::object()},{"source_sha256",pins()}},answers={{"schema","p192-endpoint-fixture-answers/v1"},{"fixtures",J::array()}};
    for(const auto &c:cases){fs::create_directories(case_dir(run,c));J receipt,input=make_input(base,c,receipt);public_schema(input);write_new(case_dir(run,c)/"source.json",input);answers["fixtures"].push_back(receipt);manifest["fixture_ids"].push_back(c.id);manifest["source_inputs"][c.id]=digest(case_dir(run,c)/"source.json");}
    answers["boundary"]="Known-answer fixture synthesis outside the coordinate-only solver. These scalars are never copied into public input files.";
    answers["total_duration"]=total.elapsed();write_new(run/"fixture_answers.json",answers);manifest["fixture_answers_sha256"]=digest(run/"fixture_answers.json");write_new(run/"manifest.json",manifest);
    std::cout<<"prepared exactly nine public inputs and separate fixture answers\n";
}
J validate_manifest(const fs::path &run,const fs::path &override_manifest={}){
    J m=read(override_manifest.empty()?run/"manifest.json":override_manifest);J ids=J::array();for(const auto &c:cases)ids.push_back(c.id);
    require(m.at("schema")=="p192-endpoint-inputs/v1"&&m.at("fixture_ids")==ids,"exact nine-fixture roster required");
    require(m.at("coverage")==257&&m.at("width")==16&&m.at("source_inputs").size()==9,"frozen layout/scope");
    require(m.at("source_sha256")==pins(),"source pins changed");require(m.at("fixture_answers_sha256")==digest(run/"fixture_answers.json"),"fixture answers hash changed");
    J answers=read(run/"fixture_answers.json");require(answers.at("schema")=="p192-endpoint-fixture-answers/v1"&&answers.at("fixtures").size()==9,"fixture answer scope");
    for(size_t i=0;i<cases.size();++i){require(answers["fixtures"][i]["id"]==cases[i].id,"answer ordering/uniqueness");require(m["source_inputs"][cases[i].id]==digest(case_dir(run,cases[i])/"source.json"),"source input digest changed");}
    return m;
}
void bind(J &report,const fs::path &path){report["files"][abs_path(path).string()]=digest(path);}
void verify_bound_files(const J &report){require(report.at("files").is_object()&&!report.at("files").empty(),"missing file bindings");for(auto it=report["files"].begin();it!=report["files"].end();++it)require(digest(it.key())==it.value().get<std::string>(),"bound file changed: "+it.key());}
struct MapData {
    P d,n,m;Z a,b;
    explicit MapData(const Base &base){
        require(digest(reference_file)=="d805fd0a3622d05bcb5a661f01fff412eefbf1a8d266b0680b6daac3438d1183"&&digest(polynomial_file)=="b58aef592d824ad512826d7e0b79240869fad180bd16c4dd237f6d613d6f5b60","frozen map input changed");
        // These two hash-pinned legacy records also contain descriptive timing
        // floats. Only their canonical integer-string map fields are consumed;
        // all new inputs/results still pass the strict no_floats reader.
        J ref=J::parse(read_bytes(reference_file)),saved=J::parse(read_bytes(polynomial_file));const auto &cert=saved.at("rational_certificate");d=poly(cert.at("D"),base.p,156);n=poly(cert.at("N"),base.p,312);m=poly(cert.at("M"),base.p,466);
        P ca=poly(ref.at("codomain").at("a"),base.p,5),cb=poly(ref.at("codomain").at("b"),base.p,5);a=base.f.base(ca);b=base.f.base(cb);
        const auto &r=base.f.r;require(m==r.sub(r.mul(r.derivative(n),d),r.scale(r.mul(n,r.derivative(d)),2)),"normalized map certificate");
    }
    P eval(const Field &f,const P &coeff,const P &x)const{P value;for(auto i=coeff.rbegin();i!=coeff.rend();++i)value=f.add(f.mul(value,x),f.scalar(*i));return value;}
    Point apply(const Field &f,const Point &q,P &den)const{require(!q.infinity,"fixed endpoint panel is finite");den=eval(f,d,q.x);require(!den.empty(),"bridge denominator zero");P inv=f.inv(den),i2=f.mul(inv,inv),i3=f.mul(i2,inv);return {false,f.mul(eval(f,n,q.x),i2),f.mul(f.mul(q.y,eval(f,m,q.x)),i3)};}
    J finite_counts()const{uint64_t h=d.size()+n.size()+m.size();return {{"extension_add_calls",h+4},{"extension_mul_calls",h+13},{"extension_inverse_calls",1},{"horner_steps",h},{"polynomial_evaluations",3},{"curve_checks",2},{"canonical_point_checks",2},{"infinity_inputs",0},{"denominator_zero_inputs",0}};}
};
void duration(const J &j){require(j.is_object()&&j.size()==2&&j.contains("process_cpu_ns")&&j.contains("wall_ns"),"duration shape");natural(j["process_cpu_ns"]);natural(j["wall_ns"]);}
J validate_transport(const Base &base,const MapData &map,const fs::path &source_path,const J &source,
                     const fs::path &target_path,const J &target,const fs::path &receipt_path){
    public_schema(source);public_schema(target);Curve destination{base.f,map.a,map.b};
    require(target.at("a")==map.a.get_str()&&target.at("b")==map.b.get_str(),"transport codomain coefficients");
    for(const auto &name:public_keys)if(name!="a"&&name!="b"&&name!="G"&&name!="Q"&&name!="P"&&name!="U")require(source.at(name)==target.at(name),"transport changed public setting");
    // Check coordinates before byte bindings, so a y mutant reaches this guard.
    for(const std::string name:{"G","Q","P","U"})require(destination.on(r72::parse_point(target.at(name),base.f)),"transport target off curve: "+name);
    J receipt=read(receipt_path);require(receipt.at("schema")=="p192-degree311-quadratic-bridge/v1"&&receipt.at("mode")=="--transport"&&receipt.at("status")=="passed","transport receipt status/schema");
    require(receipt.at("transport_output_sha256")==digest(target_path),"transport output digest mismatch");
    const std::set<std::string> names{"fixed_P192_source","Fp5_irreducible","Fp2_irreducible","kernel_order_311","all_kernel_points_match","kernel_Frobenius_6","all_descended_coefficients_match","codomain_coefficients_match","normalized_map","exact_curve_polynomial_identity","negative_M_still_satisfies_equation","negative_M_normalization_rejected","negative_M_constructor_rejected","all_public_labels_and_layout_preserved"};
    require(receipt.at("checks").size()==names.size(),"complete transport check roster");for(const auto &name:names)require(receipt["checks"].at(name)==true,"transport check failed: "+name);
    require(receipt.at("input_sha256").size()==3,"transport input hash roster");bool source_bound=false;
    for(auto it=receipt["input_sha256"].begin();it!=receipt["input_sha256"].end();++it){require(digest(it.key())==it.value().get<std::string>(),"transport input hash");if(abs_path(it.key())==abs_path(source_path))source_bound=true;else require(it.key()==reference_file||it.key()==polynomial_file,"unexpected transport input binding");}require(source_bound,"transport source binding absent");
    require(receipt.at("source_sha256").size()==2,"bridge source hash scope");for(const auto &name:std::vector<std::string>{bridge_study+"/bridge.cpp",old_study+"/replay/replay.cpp"})require(receipt["source_sha256"].at(name)==digest(name),"bridge source hash changed");
    require(receipt.at("codomain")==J{{"a",map.a.get_str()},{"b",map.b.get_str()}},"receipt codomain mismatch");
    require(receipt.at("transport_points").size()==4,"four transported points required");J totals=J::object();
    for(const std::string name:{"G","Q","P","U"}){
        Point q=r72::parse_point(source.at(name),base.f),actual=r72::parse_point(target.at(name),base.f);P den;Point expected=map.apply(base.f,q,den);require(actual==expected,"signed coordinate transport mismatch: "+name);
        const J &row=receipt["transport_points"].at(name);require(row.size()==6&&row.at("input")==json_point(q,base.f)&&row.at("point")==json_point(actual,base.f),"transport point receipt binding");
        require(row.at("denominator_zero")==false&&row.at("denominator")==json_poly(den),"transport denominator receipt");require(row.at("operations")==map.finite_counts(),"transport operation ledger mismatch");duration(row.at("evaluation_duration"));add_counts(totals,row.at("operations"));
    }
    require(receipt.at("setup_duration").size()==5,"complete map setup timing roster");for(const std::string name:{"import","field_and_source_checks","kernel_and_map_reconstruction","coefficient_certificates_and_bridge","total"})duration(receipt["setup_duration"].at(name));
    for(const std::string name:{"transport_input_import_duration","transport_guards_and_field_setup_duration","transport_coordinate_conversion_duration","transport_target_verification_duration","total_duration"}){duration(receipt.at(name));}
    natural(receipt.at("max_rss_kib"));
    Point g=r72::parse_point(target.at("G"),base.f),q=r72::parse_point(target.at("Q"),base.f),p=r72::parse_point(target.at("P"),base.f),u=r72::parse_point(target.at("U"),base.f);
    require(!g.infinity&&r72::basepoint(g)&&r72::basepoint(q)&&r72::basepoint(u)&&!r72::basepoint(destination.times(p,2)),"transport target point guards");
    require(destination.times(g,base.r).infinity&&destination.times(q,base.r).infinity,"transport target subgroup guards");Ring rr{base.r};require(destination.add(destination.times(g,rr.mod(r72::zz(target.at("alpha")))),destination.times(q,rr.mod(r72::zz(target.at("beta")))))==u,"transport labels");
    return {{"operations",totals},{"receipt",receipt},{"count_check_boundary","Recorded finite-map counters checked against the frozen degree/guard call contract; shared arithmetic and not independent field verification."}};
}
J reference_walk(const Curve &e,const J &input){
    Timer timer;Counted o{e};Point g=r72::parse_point(input.at("G"),e.f),q=r72::parse_point(input.at("Q"),e.f),a=r72::parse_point(input.at("P"),e.f),b=o.add(a,r72::parse_point(input.at("U"),e.f));J indices=J::array();
    for(unsigned j=0;j<257;++j){if(a==b)indices.push_back(j);if(j+1<257){a=o.add(a,g);b=o.add(b,q);}}
    require(o.additions==513,"reference recurrence count");return {{"indices",indices},{"operations",o.json()},{"duration",timer.elapsed()}};
}
J semantics(const J &result){return {{"status",result.at("status")},{"scalar",result.at("scalar")},{"witnesses",result.at("witnesses")}};}
J witness_indices(const J &result){J js=J::array();for(const auto &w:result.at("witnesses"))js.push_back(w.at("j"));return js;}
struct Override {std::string type;fs::path file;};
J check_case(const fs::path &run,const Case &c,const Override &replacement={}){
    Timer total;validate_manifest(run);Base base;MapData map(base);J synthesis,expected=make_input(base,c,synthesis);
    fs::path dir=case_dir(run,c),src=dir/"source.json",dst=replacement.type=="y"?replacement.file:dir/"target.json",transport_file=dir/"target.json.receipt.json";
    J source=read(src),target=read(dst);public_schema(source);require(source==expected,"fixture public input mismatch");
    J answers=read(run/"fixture_answers.json");for(const auto &a:answers.at("fixtures"))if(a.at("id")==c.id)require(a.at("fixture_scalar_outside_solver")==answer(c,base.r).get_str()&&a.at("expected_status")==expected_status(c)&&a.at("expected_witness_indices")==expected_indices(c),"fixture answer mismatch");
    J report={{"schema","p192-endpoint-case-check/v1"},{"id",c.id},{"source_sha256",pins()},{"files",J::object()},{"results",J::array()},{"ledger_comparisons",J::array()}};
    for(const auto &p:std::vector<fs::path>{run/"manifest.json",run/"fixture_answers.json",src,dst,transport_file})bind(report,p);
    report["transport"]=validate_transport(base,map,src,source,dst,target,transport_file);
    Curve destination{base.f,map.a,map.b};report["references"]["source"]=reference_walk(base.e,source);report["references"]["target"]=reference_walk(destination,target);
    for(const std::string endpoint:{"source","target"})require(report["references"][endpoint]["indices"]==expected_indices(c),"complete reference witness set mismatch");
    std::array<std::array<J,4>,2> raw;
    for(unsigned ep=0;ep<2;++ep)for(unsigned arm=0;arm<4;++arm){
        std::string name=ep?"target":"source";fs::path input=ep?dst:src,result=dir/(name+"-arm"+std::to_string(arm)+".json");
        if(ep==1&&arm==3&&(replacement.type=="cost"||replacement.type=="scalar"))result=replacement.file;
        J actual=read(result);r72::arm=arm;Timer replay_timer;J recomputed=r72::solve_file(input.string());J replay_duration=replay_timer.elapsed();
        require(actual==recomputed,"native solver result/cost replay mismatch: "+c.id+"/"+name+"/"+std::to_string(arm));
        require(actual.at("arm")==arm&&actual.at("status")==expected_status(c)&&witness_indices(actual)==expected_indices(c),"result status/indices mismatch");
        J original_verification;
        if(expected_status(c)=="recovered"){
            Z k=r72::zz(actual.at("scalar"));require(k>=0&&k<base.r&&k==answer(c,base.r),"fixture scalar differs");Timer vt;Counted o{base.e};Point q=r72::parse_point(source.at("Q"),base.f);require(o.times(base.g,k)==q,"original source scalar verification failed");
            original_verification={{"status","verified_on_original_G_Q"},{"operations",o.json()},{"duration",vt.elapsed()}};
        }else{require(actual.at("scalar").is_null(),"unexpected scalar on rejection/no-hit");original_verification={{"status","not_applicable_no_scalar"},{"operations",Counted{base.e}.json()}};}
        if(c.beta<0){const J &w=actual["witnesses"].at(0);require(w.at("numerator")=="0"&&w.at("denominator")=="0"&&w.at("status")=="zero_denominator","zero denominator control");}
        raw[ep][arm]=actual;bind(report,result);report["results"].push_back({{"endpoint",name},{"arm",arm},{"result",actual},{"original_verification",original_verification},{"checker_recomputation_duration",replay_duration}});
        std::cout<<"checked "<<c.id<<' '<<name<<" arm "<<arm<<'\n'<<std::flush;
    }
    for(unsigned arm=0;arm<4;++arm){require(semantics(raw[0][arm])==semantics(raw[1][arm]),"cross-endpoint semantic mismatch");report["ledger_comparisons"].push_back({{"arm",arm},{"identical",raw[0][arm]["costs"]==raw[1][arm]["costs"]},{"differences",ledger_differences(raw[0][arm]["costs"],raw[1][arm]["costs"])}});}
    for(unsigned ep=0;ep<2;++ep){for(unsigned arm=1;arm<4;++arm)require(semantics(raw[ep][0])==semantics(raw[ep][arm]),"cross-arm semantic mismatch");for(unsigned arm:{0u,1u})require(raw[ep][arm]["surface_sha256"]==raw[ep][arm+2]["surface_sha256"]&&raw[ep][arm]["zero_baby_chunks"]==raw[ep][arm+2]["zero_baby_chunks"],"same-tail backend transcript mismatch");}
    report["solver_results_checked"]=8;report["status"]="passed";report["total_duration"]=total.elapsed();
    report["boundary"]="Eight same-source solver recomputations and two complete recurrence references are qualifier work, separate from measured solver calls and fresh O2 CLI replay. All returned scalars are checked on original G,Q. Arithmetic is shared. Different endpoint ledgers are reported, not normalized away; surface hashes are compared only within an endpoint.";
    return report;
}
J aggregate(const fs::path &run){
    validate_manifest(run);J report={{"schema","p192-endpoint-summary/v1"},{"status","passed"},{"files",J::object()},{"source_sha256",pins()},{"case_ids",J::array()},{"solver_stage_totals",J::object()},{"status_counts",J::object()},{"ledger_comparisons",J::array()}};
    unsigned count=0,verified=0;uint64_t verification_additions=0,reference_additions=0;J transport_totals=J::object();
    for(const auto &c:cases){fs::path path=run/"checks"/(c.id+".json");J checked=read(path);require(checked.at("schema")=="p192-endpoint-case-check/v1"&&checked.at("id")==c.id&&checked.at("status")=="passed"&&checked.at("solver_results_checked")==8&&checked.at("source_sha256")==pins(),"case proof scope/status");verify_bound_files(checked);bind(report,path);report["case_ids"].push_back(c.id);
        require(checked.at("results").size()==8&&checked.at("ledger_comparisons").size()==4,"complete checked result roster");
        for(unsigned i=0;i<8;++i){const J &row=checked["results"][i];std::string ep=i<4?"source":"target",arm=std::to_string(i%4);require(row.at("endpoint")==ep&&row.at("arm")==i%4,"result unique endpoint/arm roster");J raw=read(case_dir(run,c)/(ep+"-arm"+arm+".json"));require(row.at("result")==raw,"checked raw result changed");require(raw.at("status")==expected_status(c)&&witness_indices(raw)==expected_indices(c),"aggregate expected outcome");++count;
            auto &n=report["status_counts"][ep][arm][expected_status(c)];n=(n.is_null()?0:n.get<unsigned>())+1;add_ledger(report["solver_stage_totals"][ep][arm],raw.at("costs"));
            const auto &v=row.at("original_verification");verification_additions+=natural(v.at("operations").at("opaque_group_add_calls"));if(!raw.at("scalar").is_null()){require(v.at("status")=="verified_on_original_G_Q","original verification absent");++verified;}}
        for(const std::string ep:{"source","target"}){require(checked["references"][ep]["indices"]==expected_indices(c),"reference scope changed");reference_additions+=natural(checked["references"][ep]["operations"]["opaque_group_add_calls"]);}
        add_counts(transport_totals,checked["transport"]["operations"]);
        for(unsigned arm=0;arm<4;++arm){const auto &left=checked["results"][arm]["result"]["costs"],&right=checked["results"][arm+4]["result"]["costs"];J cmp={{"arm",arm},{"identical",left==right},{"differences",ledger_differences(left,right)}};require(checked["ledger_comparisons"][arm]==cmp,"ledger comparison changed");cmp["id"]=c.id;report["ledger_comparisons"].push_back(cmp);}
    }
    for(const std::string ep:{"source","target"})for(unsigned a=0;a<4;++a)require(report["status_counts"][ep][std::to_string(a)]==J{{"recovered",6},{"no_hit",2},{"zero_denominator",1}},"complete expected status totals");
    require(count==72&&verified==48&&reference_additions==9234,"aggregate complete scope");report["solver_results_checked"]=count;report["original_scalar_verifications"]=verified;report["original_verification_group_add_calls"]=verification_additions;report["reference_group_add_calls"]=reference_additions;report["transport_operation_totals"]=transport_totals;report["map_setups_retained"]=9;
    report["boundary"]="Native aggregation of nine hash-bound case qualifiers. Stage units remain separate; transport counters are not combined with solver outside-group counters. Nine map setup receipts remain in case reports and are not amortized to one build. No timing comparison admission.";return report;
}
J without_observations(J j){
    for(const std::string name:{"setup_duration","transport_input_import_duration","transport_guards_and_field_setup_duration","transport_coordinate_conversion_duration","transport_target_verification_duration","total_duration","max_rss_kib"})require(j.erase(name)==1,"missing expected transport observation");
    for(const std::string name:{"G","Q","P","U"}){require(j["transport_points"][name].erase("evaluation_duration")==1,"missing evaluation observation");}
    return j;
}
J replay_case(const fs::path &original,const fs::path &fresh,const Case &c){
    validate_manifest(original);J checked=read(original/"checks"/(c.id+".json"));require(checked.at("schema")=="p192-endpoint-case-check/v1"&&checked.at("status")=="passed"&&checked.at("id")==c.id&&checked.at("solver_results_checked")==8&&checked.at("source_sha256")==pins(),"original case proof");verify_bound_files(checked);
    J report={{"schema","p192-endpoint-replay-case/v1"},{"id",c.id},{"status","passed"},{"files",J::object()},{"source_sha256",pins()},{"solver_results_compared",8}};
    bind(report,original/"checks"/(c.id+".json"));fs::path a=case_dir(original,c),b=case_dir(fresh,c);
    require(read(a/"target.json")==read(b/"target.json"),"replayed public transport differs");
    J old=read(a/"target.json.receipt.json"),now=read(b/"target.json.receipt.json");require(old.at("status")=="passed"&&now.at("status")=="passed"&&without_observations(old)==without_observations(now),"transport semantic/counter replay differs");
    for(const auto &name:std::vector<std::string>{"target.json","target.json.receipt.json"}){bind(report,a/name);bind(report,b/name);}
    for(const std::string ep:{"source","target"})for(unsigned arm=0;arm<4;++arm){std::string name=ep+"-arm"+std::to_string(arm)+".json";require(read(a/name)==read(b/name),"complete O2 solver result/counter replay differs");bind(report,a/name);bind(report,b/name);}
    report["boundary"]="Fresh CLI replay compared with qualified originals. Only enumerated transport duration/RSS fields excluded; all solver fields, hashes, points, checks and counters compared exactly. Replay transport receives the original source-input path.";return report;
}
J aggregate_replay(const fs::path &original,const fs::path &fresh){
    validate_manifest(original);J report={{"schema","p192-endpoint-replay-summary/v1"},{"status","passed"},{"files",J::object()},{"case_ids",J::array()},{"source_sha256",pins()}};unsigned count=0;
    for(const auto &c:cases){fs::path path=fresh/"checks"/(c.id+".json");J j=read(path);require(j.at("schema")=="p192-endpoint-replay-case/v1"&&j.at("status")=="passed"&&j.at("id")==c.id&&j.at("solver_results_compared")==8&&j.at("source_sha256")==pins(),"fresh replay scope");verify_bound_files(j);bind(report,path);report["case_ids"].push_back(c.id);count+=8;}
    require(count==72,"fresh full matrix scope");report["solver_results_compared"]=count;report["transports_compared"]=9;return report;
}
void mutate(const std::string &type,const fs::path &run,const fs::path &out){
    fs::path dir=case_dir(run,cases.front()),input=type=="removed"?run/"manifest.json":type=="y"?dir/"target.json":dir/"target-arm3.json";J j=read(input);
    if(type=="removed")j["fixture_ids"].erase(j["fixture_ids"].size()-1);
    else if(type=="cost"){auto &n=j["costs"]["guards"]["group_add_calls"];n=natural(n)+1;}
    else if(type=="scalar"){require(j.at("status")=="recovered","scalar mutation fixture");Base base;Ring scalars{base.r};Z k=scalars.mod(r72::zz(j.at("scalar"))+1);j["scalar"]=k.get_str();}
    else if(type=="y"){
        Base base;Curve e{base.f,r72::zz(j.at("a")),r72::zz(j.at("b"))};Point q=r72::parse_point(j.at("Q"),base.f);do{q.y=base.f.add(q.y,P{1});}while(e.on(q));j["Q"]=r72::encode(q);
    }else throw std::runtime_error("unknown mutation type");
    write_new(out,j);std::cout<<J{{"mutation",type},{"original_file",input.string()},{"original_sha256",digest(input)},{"mutant_file",out.string()},{"mutant_sha256",digest(out)}}.dump()<<'\n';
}
} // namespace endpoint311

int main(int argc,char **argv){
    using namespace endpoint311;
    try{
        require(argc>=2,"usage: endpoint --prepare RUN | --check-case RUN ID OUT | --aggregate-check RUN OUT | --replay-case ORIGINAL REPLAY ID OUT | --aggregate-replay ORIGINAL REPLAY OUT | --mutate TYPE RUN OUT | --check-mutant TYPE RUN MUTANT");
        std::string mode=argv[1];J result;fs::path out;
        if(mode=="--prepare"){require(argc==3,"prepare arguments");prepare(argv[2]);return 0;}
        if(mode=="--mutate"){require(argc==5,"mutation arguments");mutate(argv[2],argv[3],argv[4]);return 0;}
        if(mode=="--check-mutant"){
            require(argc==5,"mutant checker arguments");std::string type=argv[2];if(type=="removed")validate_manifest(argv[3],argv[4]);
            else{require(type=="y"||type=="cost"||type=="scalar","mutant type");check_case(argv[3],cases.front(),Override{type,argv[4]});}
            std::cout<<"replacement accepted\n";return 0; // Success here means a negative control failed to reject.
        }
        if(mode=="--check-case"){require(argc==5,"check-case arguments");out=argv[4];require(!fs::exists(out),"output exists");result=check_case(argv[2],find_case(argv[3]));}
        else if(mode=="--aggregate-check"){require(argc==4,"aggregate arguments");out=argv[3];require(!fs::exists(out),"output exists");result=aggregate(argv[2]);}
        else if(mode=="--replay-case"){require(argc==6,"replay-case arguments");out=argv[5];require(!fs::exists(out),"output exists");result=replay_case(argv[2],argv[3],find_case(argv[4]));}
        else if(mode=="--aggregate-replay"){require(argc==5,"aggregate-replay arguments");out=argv[4];require(!fs::exists(out),"output exists");result=aggregate_replay(argv[2],argv[3]);}
        else throw std::runtime_error("unknown mode");
        write_new(out,result);std::cout<<"completed "<<mode<<'\n';return 0;
    }catch(const std::exception &e){std::cerr<<e.what()<<'\n';return 1;}
}
