// Frozen evaluator adapter; full Fp5 kernel poles and fixed signed cosets.
// No predecessor changes and no branch-policy optimization.
#include "build/frozen-dispatch.inc"
#include <filesystem>
namespace poles311 {
  namespace fs=std::filesystem;
  using Keys=std::set<std::string>;
  using extjet311::exact_keys;
  using extjet311::counter;
  using extjet311::counters;
  using extjet311::duration;
  using extjet311::GroupCalls;
  const std::string study="research/p192_degree311_fp5_poles_20261130";
  const Z modulus("6277101735386680763835789423207666416083908700390324961279");
  const Keys observations{"setup_duration","attachment_duration","jet_setup_duration","construction_duration","evaluation_duration","qualification_duration","controls_duration","total_duration","max_rss_kib"};
  const std::map<std::string,std::string> predecessor_pins{
    {"research/p192_degree311_signed_extension_jet_20261130/dispatch.cpp","453b9a0f2375d86d56b1f6165b53996659d0b344a0581de5aba79e558e2cbd21"},
    {quad311::bridge_source,"e231cdb8948afb60ed1c7b2914818a311c21df9a334c4a55ac66e0e12f8cb8b3"},
    {quad311::replay_source,"f25065903f7cf3ade39ee91d4048418eae2ea45c3087a4905ff0428a1e03f80d"}};
  const std::map<std::string,std::string> input_pins{
    {quad311::reference_path,"d805fd0a3622d05bcb5a661f01fff412eefbf1a8d266b0680b6daac3438d1183"},
    {quad311::polynomial_path,"b58aef592d824ad512826d7e0b79240869fad180bd16c4dd237f6d613d6f5b60"}};
  const std::string boundary="Fixed Fp5 coordinate/pole qualification, not a scalar-extraction, novelty or timing claim. Direct Velu source/target memberships and group calls have opaque field internals; its outside-group adds/subtracts are counted separately. Candidate core/guards/conversions, generic reference, direct reference, setup, construction, signed checks and controls are additive workloads, never free or amortized. Source-derived generic conversions and fixed setup invocations are distinct from instrumented candidate counters. Preflight parsing/hashing/comparisons and exception-lost work remain opaque and in resource receipts. Shared field/group primitives are not independent arithmetic replication.";
  const Keys setup_checks{"fixed_P192_source","Fp5_irreducible","Fp2_irreducible","kernel_order_311","all_kernel_points_match","kernel_Frobenius_6","all_descended_coefficients_match","codomain_coefficients_match","normalized_map","exact_curve_polynomial_identity","negative_M_still_satisfies_equation","negative_M_normalization_rejected","negative_M_constructor_rejected"};
  const Keys main_checks{"exact_323_unique_inputs","all_310_nonrational_kernel_poles","all_signed_candidate_generic_direct_outputs","signed_kernel_pairs","signed_generator_and_coset_pairs","all_cosets_map_to_signed_generator_image","generator_in_r_subgroup","infinity_explicit","all_four_rejections","wrong_derivative_oncurve_signed_rejection"};
  const std::array<unsigned,5> cosets{1,2,17,155,310};
  std::string hash_file(const fs::path&p){return sha256(read_bytes(p.string()));
  }
  void bind_file(J&j,const fs::path&p){j[fs::absolute(p).lexically_normal().string()]=hash_file(p);
  }
  J source_hashes(){J j=J::object();
    for(const auto&[p,h]:predecessor_pins){require(hash_file(p)==h,"frozen source pin changed: "+p);
      j[p]=h;
    }for(const auto&p:{study+"/poles.cpp",study+"/build.sh",study+"/build/frozen-dispatch.inc"})j[p]=hash_file(p);
    return j;
  }
  J input_hashes(){J j=J::object();
    for(const auto&[p,h]:input_pins){require(hash_file(p)==h,"frozen input pin changed: "+p);
      j[p]=h;
    }return j;
  }
  J metadata(const std::string&mode){return {{"schema","p192-degree311-fp5-poles/v1"},{"mode",mode},{"status","failed"},{"source_sha256",source_hashes()},{"input_sha256",input_hashes()},{"boundary",boundary},{"excluded_observations",observations}};
  }
  J read_record(const fs::path&p){J j=J::parse(read_bytes(p.string()));
    extjet311::reject_floats(j);
    return j;
  }
  void add_counts(J&sum,const J&values){if(sum.is_null())sum=J::object();
    require(values.is_object(),"counter object");
    for(auto it=values.begin();it!=values.end();++it){uint64_t n=counter(it.value()),old=sum.contains(it.key())?counter(sum.at(it.key())):0;
      require(UINT64_MAX-old>=n,"counter overflow");
      sum[it.key()]=old+n;
    }}
  void eq(J&calls,const std::string&key,const Point&a,const Point&b){auto&n=calls[key];
    n=(n.is_null()?0:counter(n))+1;
    require(a==b,"coordinate equality failed: "+key);
  }
  J raw_point(const Point&q){return {{"infinity",q.infinity},{"x",json_poly(q.x)},{"y",json_poly(q.y)}};
  }
  void checks(const J&j,const Keys&names){exact_keys(j,names,"mandatory checks");
    for(const auto&v:j)require(v.is_boolean()&&v==true,"false/nonboolean check");
  }
  J true_checks(const Keys&names){J j=J::object();
    for(const auto&s:names)j[s]=true;
    return j;
  }
  void shape5(const J&j){if(j.is_null())return;
    extjet311::array_size(j,2,"point");
    for(const auto&v:j)poly(v,modulus,5);
  }
  void denominator_shape(const J&j){require(j.is_array()&&j.size()<=5,"Fp5 denominator shape");
    for(const auto&v:j)decimal(v,modulus);
    require(j.empty()||j.back()!="0","trimmed denominator required");
  }
  J negative_json(J j){shape5(j);
    if(!j.is_null())for(auto&v:j[1])v=Ring{modulus}.mod(-quad311::signed_integer(v)).get_str();
    return j;
  }
  bool nonrational_x(const J&j){shape5(j);
    if(j.is_null())return false;
    for(size_t i=1;i<5;++i)if(j[0][i]!="0")return true;
    return false;
  }
  struct DirectCalls{
    uint64_t canonical_point_checks=0,source_membership_calls=0,target_membership_calls=0,kernel_equality_checks=0,group_add_calls=0,field_add_calls=0,field_subtract_calls=0;
    J json()const{return {{"canonical_point_checks",canonical_point_checks},{"source_membership_calls",source_membership_calls},{"target_membership_calls",target_membership_calls},{"kernel_equality_checks",kernel_equality_checks},{"group_add_calls",group_add_calls},{"field_add_calls",field_add_calls},{"field_subtract_calls",field_subtract_calls}};
    }
  };
  struct DirectEvaluation{Point point;
    DirectCalls calls;
    J json(const Field&f)const{return {{"point",json_point(point,f)},{"operations",calls.json()}};
    }};
  DirectEvaluation direct_velu(const Map&map,const Point&q){
    DirectEvaluation out;
    auto&c=out.calls;
    const auto&f=map.source.f;
    ++c.canonical_point_checks;
    require(quad311::canonical(f,q),"noncanonical direct input");
    ++c.source_membership_calls;
    require(map.source.on(q),"off-curve direct input");
    if(q.infinity)return out;
    for(const auto&k:map.kernel){++c.kernel_equality_checks;
      if(q==k)return out;
    }
    out.point=q;
    for(const auto&k:map.kernel){++c.group_add_calls;
      Point sum=map.source.add(q,k);
      require(!sum.infinity,"unexpected direct pole");
      ++c.field_subtract_calls;
      P dx=f.sub(sum.x,k.x);
      ++c.field_add_calls;
      out.point.x=f.add(out.point.x,dx);
      ++c.field_subtract_calls;
      P dy=f.sub(sum.y,k.y);
      ++c.field_add_calls;
      out.point.y=f.add(out.point.y,dy);
    }
    ++c.canonical_point_checks;
    require(quad311::canonical(f,out.point),"noncanonical direct output");
    ++c.target_membership_calls;
    require((Curve{f,map.target_a,map.target_b}).on(out.point),"direct output off target");
    return out;
  }
  struct Fixture{std::string id,kind;
    unsigned kernel_index;
    int sign;
    Point point;
  };
  std::vector<Fixture> construct(quad311::P192Setup&setup,J&out){
    quad311::Stamp timer;
    GroupCalls calls;
    J comparisons=J::object();
    const Curve&e=setup.source5;
    const Field&f=setup.fp5;
    Point G{false,f.scalar(Z("602046282375688656758213480587526111916698976636884684818")),f.scalar(Z("174050332293622031404857552280219410364023488927386650641"))};
    require(calls.on(e,G)&&calls.times(e,G,setup.r).infinity,"fixed generator subgroup");
    const Point k=setup.reconstructed->kernel.at(0);
    Point q=k;
    std::vector<Fixture> rows;
    for(unsigned j=1;j<=310;++j){require(!q.infinity&&q.x.size()>1,"kernel requires nonrational x");
      eq(comparisons,"reconstructed_kernel_equalities",q,setup.reconstructed->kernel.at(j-1));
      rows.push_back({"K_"+std::to_string(j),"kernel",j,1,q});
      q=calls.add(e,q,k);
    }require(q.infinity,"kernel recurrence closes at311");
    rows.push_back({"infinity","infinity",0,0,{}});
    rows.push_back({"G_positive","generator",0,1,G});
    rows.push_back({"G_negative","generator",0,-1,calls.neg(e,G)});
    for(unsigned j:cosets){Point positive=calls.add(e,G,rows[j-1].point);
      require(!positive.infinity&&positive.x.size()>1,"coset requires nonrational x");
      rows.push_back({"G_plus_K_"+std::to_string(j)+"_positive","coset",j,1,positive});
      rows.push_back({"G_plus_K_"+std::to_string(j)+"_negative","coset",j,-1,calls.neg(e,positive)});
    }
    std::set<std::string>unique;
    for(const auto&row:rows)require(unique.insert(json_point(row.point,f).dump()).second,"duplicate constructed input");
    require(rows.size()==323,"fixed input scope");
    out["construction_group_operations"]=calls.json();
    out["construction_comparisons"]=comparisons;
    out["construction_duration"]=timer.elapsed();
    return rows;
  }
  Fixture identity(size_t i){if(i<310)return {"K_"+std::to_string(i+1),"kernel",unsigned(i+1),1,{}};
    if(i==310)return {"infinity","infinity",0,0,{}};
    if(i<313)return {i==311?"G_positive":"G_negative","generator",0,i==311?1:-1,{}};
    size_t n=(i-313)/2;
    require(n<cosets.size(),"row index overflow");
    int sign=(i-313)%2?-1:1;
    return {"G_plus_K_"+std::to_string(cosets[n])+(sign==1?"_positive":"_negative"),"coset",cosets[n],sign,{}};
  }
  void record_row(const Fixture&fixture,const quad311::RationalMap&map,const extjet311::GuardedDispatch&dispatch,const Map&direct,J&out){
    quad311::Stamp timer;
    const Field&f=map.source.f;
    out["rows"].push_back({{"id",fixture.id},{"kind",fixture.kind},{"kernel_index",fixture.kernel_index},{"sign",fixture.sign},{"input",json_point(fixture.point,f)}});
    J&row=out["rows"].back();
    out["phase"]=fixture.id+":candidate";
    auto candidate=dispatch.evaluate(fixture.point);
    row["candidate"]=candidate.json(f);
    out["phase"]=fixture.id+":generic_reference";
    auto generic=map.evaluate(fixture.point);
    row["generic_reference"]=extjet311::encoded_reference(generic,fixture.point,f);
    out["phase"]=fixture.id+":direct_reference";
    auto exact=direct_velu(direct,fixture.point);
    row["direct_reference"]=exact.json(f);
    J calls=J::object();
    eq(calls,"candidate_generic_point_equalities",candidate.point,generic.point);
    eq(calls,"candidate_direct_point_equalities",candidate.point,exact.point);
    calls["denominator_equalities"]=1;
    require(candidate.denominator==generic.denominator,"generic denominator mismatch");
    calls["pole_flag_equalities"]=1;
    require(candidate.denominator_zero==generic.denominator_zero,"generic pole flag mismatch");
    bool pole=fixture.kind=="kernel",infinity=fixture.kind=="infinity";
    require(candidate.denominator_zero==pole&&candidate.point.infinity==(pole||infinity),"fixed pole/output classification");
    row["comparison_calls"]=calls;
    row["evaluation_duration"]=timer.elapsed();
    auto&tot=out["row_totals"];
    auto&n=tot["candidate_calls"];
    n=(n.is_null()?0:counter(n))+1;
    for(const std::string key:{"generic_reference_calls","direct_reference_calls"}){auto&v=tot[key];
      v=(v.is_null()?0:counter(v))+1;
    }
    auto&arms=tot["arm_totals"][candidate.arm];
    arms=(arms.is_null()?0:counter(arms))+1;
    for(const std::string stage:{"base_core","extension_core","extension_scale","source_guard","target_guard","generic_counts"})add_counts(tot["candidate_stages"][candidate.arm][stage],row["candidate"][stage]);
    auto&boxing=tot["base_output_conversion_calls"];
    boxing=(boxing.is_null()?0:counter(boxing))+candidate.base_output_conversion_calls;
    add_counts(tot["generic_operations"],row["generic_reference"]["operations"]);
    auto&conversions=tot["generic_conversions_source_derived"];
    conversions=(conversions.is_null()?0:counter(conversions))+counter(row["generic_reference"]["base_to_extension_calls_source_derived"]);
    add_counts(tot["direct_operations"],exact.calls.json());
    add_counts(tot["comparison_calls"],calls);
  }
  void signed_checks(const std::vector<Fixture>&fixtures,const quad311::RationalMap&map,J&out){
    quad311::Stamp timer;
    GroupCalls calls;
    J comparisons=J::object();
    const Curve target=map.target_curve();
    const auto&f=map.source.f;
    auto image=[&](size_t i){return point(out.at("rows")[i].at("candidate").at("point"),f);
    };
    for(size_t i=0;i<155;++i){eq(comparisons,"kernel_input_sign_equalities",calls.neg(map.source,fixtures[i].point),fixtures[309-i].point);
      eq(comparisons,"kernel_output_sign_equalities",calls.neg(target,image(i)),image(309-i));
    }
    const Point gimage=image(311),negative=calls.neg(target,gimage);
    require(!gimage.infinity,"generator image must be finite");
    eq(comparisons,"generator_output_sign_equalities",negative,image(312));
    for(size_t i=313;i<323;i+=2){eq(comparisons,"coset_image_equalities",image(i),gimage);
      eq(comparisons,"coset_image_equalities",image(i+1),negative);
      eq(comparisons,"coset_output_sign_equalities",calls.neg(target,image(i)),image(i+1));
    }
    out["qualification_group_operations"]=calls.json();
    out["qualification_comparisons"]=comparisons;
    out["qualification_duration"]=timer.elapsed();
  }
  template<class F>void rejection(J&out,const std::string&name,const Point&input,const std::string&expected,F fn){quad311::Stamp t;
    std::string error;
    try{fn();
    }catch(const std::exception&e){error=e.what();
    }J row={{"name",name},{"raw_input",raw_point(input)},{"error",error},{"expected_error",expected},{"rejected",error==expected},{"opaque_candidate_invocations",1},{"controls_duration",t.elapsed()}};
    out["controls"]["rejections"].push_back(row);
    require(error==expected,"required control rejection: "+name);
  }
  void controls(const std::vector<Fixture>&fixtures,const quad311::RationalMap&map,const extjet311::GuardedDispatch&dispatch,J&out){
    quad311::Stamp timer;
    const Field&f=map.source.f;
    GroupCalls calls;
    J comparisons=J::object();
    out["controls"]["rejections"]=J::array();
    const Point q=fixtures.at(313).point;
    Point high=fixtures.at(0).point;
    high.x.resize(5);
    high.x[4]+=f.r.p;
    rejection(out,"noncanonical_coefficient4",high,"noncanonical dispatch point",[&]{dispatch.evaluate(high);});
    Point malformed;
    malformed.x=P{1};
    rejection(out,"malformed_infinity",malformed,"noncanonical dispatch point",[&]{dispatch.evaluate(malformed);});
    Point off=q;
    off.y=f.add(off.y,f.scalar(1));
    require(!calls.on(map.source,off),"offcurve control must leave source");
    rejection(out,"offcurve",off,"extension input off source",[&]{dispatch.evaluate(off);});
    rejection(out,"derivative_at_pole",fixtures[0].point,"derivative control requires nonpole input",[&]{dispatch.derivative_sign_control(fixtures[0].point);});
    auto wrong=dispatch.derivative_sign_control(q);
    const J&reference=out.at("rows")[313].at("generic_reference");
    Point correct=point(reference.at("point"),f);
    const Curve target=map.target_curve();
    Point negative=calls.neg(target,correct);
    require(calls.on(target,wrong.point),"wrong derivative still on target");
    eq(comparisons,"wrong_derivative_negative_equalities",wrong.point,negative);
    comparisons["rejected_signed_equalities"]=1;
    require(wrong.point!=correct,"wrong derivative must reject signed reference");
    comparisons["denominator_equalities"]=1;
    require(json_poly(wrong.denominator)==reference.at("denominator"),"wrong derivative denominator changed");
    out["controls"]["wrong_derivative"]={{"input",json_point(q,f)},{"candidate",wrong.json(f)},{"generic_reference",reference},{"reference_reused_from_row","G_plus_K_1_positive"},{"candidate_calls",1},{"generic_reference_calls",0},{"direct_reference_calls",0},{"checks",{{"still_on_target",true},{"exact_signed_reference_rejected",true},{"nontrivial_signed_negative",true},{"denominator_preserved",true}}}};
    out["controls"]["group_operations"]=calls.json();
    out["controls"]["comparison_calls"]=comparisons;
    out["controls"]["opaque_calls"]={{"rejected_candidate_invocations",4},{"offcurve_field_add_calls",1},{"offcurve_base_to_extension_calls",1},{"noncanonical_coefficient_integer_additions",1},{"malformed_infinity_constructions",1}};
    out["controls"]["boundary"]="Four throwing candidate invocations have no returned counters; pre-exception work, including the pole-control jet evaluation, is opaque and retained in durations/resource receipts. Wrong derivative has its own returned ledger; its generic reference is an explicit reuse of the main positive G+K1 row, with zero new generic/direct calls. Fixed control-construction counts are source-derived; group/comparison calls are incremented at their actual calls.";
    out["controls"]["controls_duration"]=timer.elapsed();
  }
  void suite(J&out){
    quad311::Stamp total;
    out["phase"]="P192Setup";
    out["setup"]=J::object();
    quad311::P192Setup setup(out["setup"]);
    require(out.at("setup").at("input_sha256")==out.at("input_sha256"),"setup input hash roster");
    out["phase"]="Fp5_map_attachment";
    quad311::Stamp attachment;
    quad311::RationalMap map(setup.source5,*setup.reconstructed);
    out["attachment_duration"]=attachment.elapsed();
    extjet311::GuardedDispatch dispatch(map);
    out["jet_setup"]=dispatch.setup();
    out["jet_setup_duration"]=dispatch.duration();
    out["field_modulus"]=setup.p.get_str();
    out["field_polynomial"]=json_poly(setup.fp5.modulus);
    out["setup_opaque_calls"]={{"P192Setup_invocations",1},{"Fp5_RationalMap_constructor_invocations",1},{"GuardedDispatch_constructor_invocations",1},{"generator_base_to_extension_calls",2}};
    out["phase"]="fixture_construction";
    auto fixtures=construct(setup,out);
    out["rows"]=J::array();
    out["row_totals"]=J::object();
    for(const auto&fixture:fixtures)record_row(fixture,map,dispatch,*setup.reconstructed,out);
    out["phase"]="signed_qualification";
    signed_checks(fixtures,map,out);
    out["phase"]="controls";
    controls(fixtures,map,dispatch,out);
    out["checks"]=true_checks(main_checks);
    out["phase"]="complete";
    out["status"]="passed";
    out["total_duration"]=total.elapsed();
    rusage usage{};
    require(getrusage(RUSAGE_SELF,&usage)==0,"getrusage");
    out["max_rss_kib"]=usage.ru_maxrss;
  }
  // Field-degree-specific schema and source-derived counter predictions. These
  // are checked before any full comparator replay; exact coordinates subsequently
  // come from one separately retained complete suite, not from saved booleans.
  void pair_schema(const J&candidate,const J&reference,const J&input,const std::string&kind,bool wrong=false){
    exact_keys(candidate,{"arm","point","denominator","denominator_zero","base_core","extension_core","base_output_conversion_calls","extension_scale","source_guard","target_guard","generic_counts"},"candidate ledger");
    exact_keys(reference,{"point","denominator","denominator_zero","operations","base_to_extension_calls_source_derived"},"generic ledger");
    shape5(input);
    shape5(candidate.at("point"));
    shape5(reference.at("point"));
    denominator_shape(candidate.at("denominator"));
    denominator_shape(reference.at("denominator"));
    bool infinity=kind=="infinity",pole=kind=="kernel",extension=kind=="kernel"||kind=="coset";
    require(candidate.at("denominator_zero")==pole&&reference.at("denominator_zero")==pole,"fixed pole flag mismatch");
    require(candidate.at("point").is_null()==(pole||infinity)&&reference.at("point").is_null()==(pole||infinity),"fixed pole/output mismatch");
    require(input.is_null()==infinity&&nonrational_x(input)==extension,"fixed input branch mismatch");
    require(candidate.at("arm")== (extension?"extension_jet":"base_x"),"candidate branch mismatch");
    require(candidate.at("point")== (wrong?negative_json(reference.at("point")):reference.at("point")),"signed generic output mismatch");
    require(candidate.at("denominator")==reference.at("denominator")&&candidate.at("denominator").empty()==(infinity||pole),"denominator classification mismatch");
    extjet311::BaseCoreCalls base;
    extjet311::ExtensionCoreCalls ext;
    extjet311::ScaleCalls scale;
    extjet311::GuardCalls source,target;
    quad311::Counts empty,old;
    uint64_t boxing=0;
    source.canonical_point_checks=source.curve_checks=target.canonical_point_checks=target.curve_checks=1;
    if(!infinity){source.extension_mul_calls=4;
      source.extension_add_calls=2;
      source.base_to_extension_calls=2;
    }if(!infinity&&!pole){target.extension_mul_calls=4;
      target.extension_add_calls=2;
      target.base_to_extension_calls=2;
    }
    if(extension){ext.horner_steps=620;
      ext.polynomial_evaluations=1;
      ext.multiply_calls=pole?620:646;
      ext.add_calls=(pole?620:632)+(wrong?1:0);
      ext.inverse_calls=!pole;
      ext.constant_multiply_calls=pole?0:12;
      ext.base_to_extension_calls=pole?156:171;
    }else if(!infinity){base.horner_steps=620;
      base.polynomial_evaluations=1;
      base.multiply_calls=645;
      base.add_calls=632;
      base.inverse_calls=1;
      scale.extension_by_base_scale_calls=1;
      P y=poly(input[1],modulus,5);
      scale.coefficient_products=y.size();
      boxing=2;
    }
    require(candidate.at("base_core")==base.json()&&candidate.at("extension_core")==ext.json()&&candidate.at("extension_scale")==scale.json()&&candidate.at("source_guard")==source.json()&&candidate.at("target_guard")==target.json()&&candidate.at("generic_counts")==empty.json()&&counter(candidate.at("base_output_conversion_calls"))==boxing,"candidate counter formula mismatch");
    uint64_t h=infinity?0:(pole?156:934);
    old.horner_steps=h;
    old.polynomial_evaluations=infinity?0:(pole?1:3);
    old.curve_checks=old.canonical_point_checks=2;
    old.infinity_inputs=infinity;
    old.denominator_zero_inputs=pole;
    old.extension_add=infinity?0:h+(pole?2:4);
    old.extension_mul=infinity?0:h+(pole?4:13);
    old.extension_inverse=!infinity&&!pole;
    require(reference.at("operations")==old.json(),"generic counter formula mismatch");
    require(counter(reference.at("base_to_extension_calls_source_derived"))==h+(infinity?0:2)+(infinity||pole?0:2),"generic source-derived conversion mismatch");
    if(wrong)require(!infinity&&!pole&&candidate.at("point")!=reference.at("point"),"nonvacuous wrong derivative required");
  }
  void preflight(const J&out){
    extjet311::reject_floats(out);
    exact_keys(out,{"schema","mode","status","source_sha256","input_sha256","boundary","excluded_observations","phase","setup","attachment_duration","jet_setup","jet_setup_duration","field_modulus","field_polynomial","setup_opaque_calls","construction_group_operations","construction_comparisons","construction_duration","rows","row_totals","qualification_group_operations","qualification_comparisons","qualification_duration","controls","checks","total_duration","max_rss_kib"},"suite root");
    require(out.at("schema")=="p192-degree311-fp5-poles/v1"&&out.at("mode")=="--p192"&&out.at("status")=="passed"&&out.at("phase")=="complete","suite status/identity");
    require(out.at("source_sha256")==source_hashes(),"exact source hash map required");
    require(out.at("input_sha256")==input_hashes(),"exact input hash map required");
    require(out.at("boundary")==boundary&&out.at("excluded_observations")==J(observations),"suite boundary/exclusions");
    checks(out.at("checks"),main_checks);
    require(out.at("field_modulus")==modulus.get_str()&&out.at("field_polynomial")==json_poly(P{modulus-8,modulus-1,0,0,0,1}),"fixed Fp5 field");
    exact_keys(out.at("setup"),{"input_sha256","setup_duration","checks","codomain","setup_boundary"},"setup roster");
    checks(out.at("setup").at("checks"),setup_checks);
    require(out["setup"]["input_sha256"]==out["input_sha256"],"setup input bindings");
    extjet311::array_size(out.at("rows"),323,"main row roster");
    std::set<std::string>unique;
    for(size_t i=0;i<323;++i){const J&row=out["rows"][i];
      exact_keys(row,{"id","kind","kernel_index","sign","input","candidate","generic_reference","direct_reference","comparison_calls","evaluation_duration"},"main row");
      Fixture id=identity(i);
      require(row.at("id")==id.id&&row.at("kind")==id.kind&&row.at("kernel_index")==id.kernel_index&&row.at("sign")==id.sign,"exact ordered row identity required");
      require(unique.insert(row.at("input").dump()).second,"duplicate input row");
      pair_schema(row.at("candidate"),row.at("generic_reference"),row.at("input"),id.kind);
      exact_keys(row.at("direct_reference"),{"point","operations"},"direct ledger");
      require(row["direct_reference"]["point"]==row["candidate"]["point"],"direct signed output mismatch");
      DirectCalls dc;
      dc.canonical_point_checks=1;
      dc.source_membership_calls=1;
      if(id.kind=="kernel")dc.kernel_equality_checks=id.kernel_index;
      else if(id.kind!="infinity"){dc.canonical_point_checks=2;
        dc.target_membership_calls=1;
        dc.kernel_equality_checks=310;
        dc.group_add_calls=310;
        dc.field_add_calls=dc.field_subtract_calls=620;
      }require(row["direct_reference"]["operations"]==dc.json(),"direct schedule counter formula mismatch");
      require(row.at("comparison_calls")==J{{"candidate_generic_point_equalities",1},{"candidate_direct_point_equalities",1},{"denominator_equalities",1},{"pole_flag_equalities",1}},"row comparison counter roster");
      duration(row.at("evaluation_duration"));
    }
    const J&control=out.at("controls");
    exact_keys(control,{"rejections","wrong_derivative","group_operations","comparison_calls","opaque_calls","boundary","controls_duration"},"controls roster");
    extjet311::array_size(control.at("rejections"),4,"rejection roster");
    const std::array<std::string,4>names{"noncanonical_coefficient4","malformed_infinity","offcurve","derivative_at_pole"};
    const std::array<std::string,4>errors{"noncanonical dispatch point","noncanonical dispatch point","extension input off source","derivative control requires nonpole input"};
    for(size_t i=0;i<4;++i){const auto&r=control["rejections"][i];
      exact_keys(r,{"name","raw_input","error","expected_error","rejected","opaque_candidate_invocations","controls_duration"},"rejection record");
      require(r.at("name")==names[i]&&r.at("error")==errors[i]&&r.at("expected_error")==errors[i]&&r.at("rejected")==true&&r.at("opaque_candidate_invocations")==1,"fixed rejection identity");
      exact_keys(r.at("raw_input"),{"infinity","x","y"},"raw malformed point");
      duration(r.at("controls_duration"));
    }
    const J&w=control.at("wrong_derivative"),&main=out.at("rows")[313];
    exact_keys(w,{"input","candidate","generic_reference","reference_reused_from_row","candidate_calls","generic_reference_calls","direct_reference_calls","checks"},"derivative control");
    require(w.at("input")==main.at("input")&&w.at("generic_reference")==main.at("generic_reference")&&w.at("reference_reused_from_row")==main.at("id")&&w.at("candidate_calls")==1&&w.at("generic_reference_calls")==0&&w.at("direct_reference_calls")==0,"derivative reference binding");
    checks(w.at("checks"),{"still_on_target","exact_signed_reference_rejected","nontrivial_signed_negative","denominator_preserved"});
    pair_schema(w.at("candidate"),w.at("generic_reference"),w.at("input"),"coset",true);
  }
  void compare_structure(const J&value,const J&expected,const std::string&path="root",bool excluded=false){
    if(expected.is_object()){require(value.is_object(),"object required: "+path);
      Keys roster;
      for(auto it=expected.begin();it!=expected.end();++it)roster.insert(it.key());
      exact_keys(value,roster,path);
      for(auto it=expected.begin();it!=expected.end();++it)compare_structure(value.at(it.key()),it.value(),path+"/"+it.key(),excluded||observations.count(it.key()));
    }
    else if(expected.is_array()){require(value.is_array()&&value.size()==expected.size(),"array scope mismatch: "+path);
      for(size_t i=0;i<expected.size();++i)compare_structure(value[i],expected[i],path+"/"+std::to_string(i),excluded);
    }
    else if(excluded){require(expected.is_number_integer()||expected.is_number_unsigned(),"unexpected excluded field type");
      counter(value);
    }
    else require(value==expected,"strict mathematical/counter mismatch: "+path);
  }
  void compare(const fs::path&old,const fs::path&fresh,J&out){
    quad311::Stamp timer;
    out["phase"]="read_and_preflight";
    J a=read_record(old),b=read_record(fresh);
    out["files"]=J::object();
    poles311::bind_file(out["files"],old);
    poles311::bind_file(out["files"],fresh);
    preflight(a);
    preflight(b);
    out["phase"]="one_full_checker_recomputation";
    out["checker_recomputation"]=metadata("--p192");
    suite(out["checker_recomputation"]);
    out["phase"]="strict_original_comparison";
    compare_structure(a,out.at("checker_recomputation"));
    out["phase"]="strict_fresh_comparison";
    compare_structure(b,out.at("checker_recomputation"));
    out["checks"]={{"original_matches_complete_recomputation",true},{"fresh_matches_complete_recomputation",true},{"strict_full_scope_semantic_match",true}};
    out["checker_boundary"]="Exactly one extra complete suite retained under checker_recomputation, including all setup,323 candidate/generic/direct rows, signed checks and controls. Both artifacts are compared against it. Preflight parsing, hashes and schema comparisons are opaque; failed preflight does not run a full suite. Exception-lost work is never counted as zero.";
    out["status"]="passed";
    out["phase"]="complete";
    out["total_duration"]=timer.elapsed();
    rusage usage{};
    require(getrusage(RUSAGE_SELF,&usage)==0,"getrusage");
    out["max_rss_kib"]=usage.ru_maxrss;
  }
  void mutate(const std::string&kind,J&j){preflight(j);
    if(kind=="pole-output")j["rows"][0]["candidate"]["point"]=j["rows"][311]["candidate"]["point"];
    else if(kind=="pole-flag"){j["rows"][0]["candidate"]["denominator_zero"]=false;
      j["rows"][0]["generic_reference"]["denominator_zero"]=false;
    }else if(kind=="pole-cost")j["rows"][0]["candidate"]["extension_core"]["multiply_calls"]=621;
    else if(kind=="missing-ledger")j["rows"][0]["candidate"].erase("extension_core");
    else if(kind=="omitted-check")j["checks"].erase("all_310_nonrational_kernel_poles");
    else if(kind=="omitted-hash")j["input_sha256"].erase(quad311::reference_path);
    else if(kind=="omitted-row")j["rows"].erase(j["rows"].size()-1);
    else if(kind=="duplicate-row")j["rows"][1]=j["rows"][0];
    else if(kind=="signed-output")j["rows"][313]["candidate"]["point"]=negative_json(j["rows"][313]["candidate"]["point"]);
    else throw std::runtime_error("unknown mutation kind");
  }
} // namespace poles311
int main(int argc,char**argv){using namespace poles311;
  J out;
  std::unique_ptr<quad311::ExclusiveOutput>output;
  int code=0;
  bool mutated=false;
  quad311::Stamp total;
  try{require(argc>=2,"usage: poles --p192 OUT | --compare OLD NEW OUT | --mutate KIND IN OUT");
    std::string mode=argv[1];
    require((mode=="--p192"&&argc==3)||((mode=="--compare"||mode=="--mutate")&&argc==5),"mode/arguments");
    output=std::make_unique<quad311::ExclusiveOutput>(mode=="--p192"?argv[2]:argv[4]);
    if(mode=="--mutate"){out=read_record(argv[3]);
      mutate(argv[2],out);
      mutated=true;
    }else{out=metadata(mode);
      if(mode=="--p192")suite(out);
      else compare(argv[2],argv[3],out);
    }}
  catch(const std::exception&e){if(!out.is_object())out=J::object();
    out["schema"]="p192-degree311-fp5-poles/v1";
    out["status"]="failed";
    out["error"]=e.what();
    out["failure_boundary"]="Partial native record retained; any throwing operation without a returned ledger and preflight work are opaque, not free. Complete external command resource/stdout/stderr/exit receipts remain required.";
    out["total_duration"]=total.elapsed();
    std::cerr<<e.what()<<'\n';
    code=1;
    mutated=false;
  }
  try{extjet311::reject_floats(out);
    if(output)output->write_json(out);
    if(!code&&mutated)std::cout<<J{{"mutation",argv[2]},{"input_sha256",hash_file(argv[3])},{"mutant_sha256",hash_file(argv[4])}}.dump()<<'\n';
  }catch(const std::exception&e){std::cerr<<e.what()<<'\n';
    return 2;
  }return code;
}
