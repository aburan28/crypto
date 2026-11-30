// Public-fixture, variable-time qualification code. This is not a production API.
// The frozen bridge is included without changing any predecessor source.
#define QUAD311_NO_MAIN
#include "../p192_degree311_quadratic_bridge_20261130/bridge.cpp"

#include <array>
#include <map>

namespace extjet311 {

const std::string study = "research/p192_degree311_signed_extension_jet_20261130";
const std::string dispatch_source = study + "/dispatch.cpp";
const std::string build_source = study + "/build.sh";
const std::string predecessor_source = "research/p192_degree311_basex_carrier_20261130/dispatch.cpp";
const std::string guarded_predecessor_source = "research/p192_degree311_guarded_jet_20261130/dispatch.cpp";
const std::string rust_jet_source = "research/p192_fp5_velu_20261129/native/src/base_polynomial.rs";
const std::string flint_jet_source = "research/p192_fp5_velu_20261129/resultant/flint_jet.hpp";
const std::string flint_runner_source = "research/p192_fp5_velu_20261129/resultant/runner.cpp";
const std::string carrier_certificate =
    "research/cm-isogeny-attack-20261107/round44-p192/certificate.json";
const std::string carrier_dimension =
    "research/cm-isogeny-attack-20261107/round44-p192/carrier-dimension.json";
const std::string carrier_source =
    "research/cm-isogeny-attack-20261107/round44-p192/carrier_dimension.py";
const std::string carrier_assessment =
    "research/p192_degree311_carrier_assessment_20261128/DEGREE311-FOLLOWUP.md";

const std::string certificate_sha =
    "f40c2801cbb984629f6bdec5c64f4d88a7bcb0f6ff36818eb89377b98f36ba6f";
const std::string dimension_sha =
    "89d7fa5352447021344b20f02c316c78c541f44b51a0ea40dee5527d1da79534";
const std::string shift_sha =
    "ebec6a4832b33307d855d248fb25434e77bdd111299481d512aa6fb628385268";

void reject_floats(const J &value) {
    require(!value.is_number_float(), "floating JSON value rejected");
    if (value.is_array()) for (const auto &item : value) reject_floats(item);
    if (value.is_object()) for (auto it=value.begin(); it!=value.end(); ++it) reject_floats(it.value());
}

J exact_pinned(const std::string &path, const std::string &expected, J &out) {
    const std::string bytes = read_bytes(path);
    const std::string digest = sha256(bytes);
    require(digest == expected, "pinned legacy input changed: " + path);
    out["input_sha256"][path] = digest;
    return quad311::exact_json(bytes);
}

void checked(J &out, const std::string &name, bool value) {
    out["checks"][name] = value;
    require(value,name);
}

struct GuardCalls {
    uint64_t canonical_point_checks=0;
    uint64_t curve_checks=0;
    uint64_t extension_mul_calls=0;
    uint64_t extension_add_calls=0;
    uint64_t base_to_extension_calls=0;
    J json() const {
        return {{"canonical_point_checks",canonical_point_checks},
                {"curve_checks",curve_checks},
                {"extension_mul_calls",extension_mul_calls},
                {"extension_add_calls",extension_add_calls},{"base_to_extension_calls",base_to_extension_calls}};
    }
};

bool guarded_on(const Field &f, const Point &q, const Z &a, const Z &b, GuardCalls &calls) {
    ++calls.canonical_point_checks;
    require(quad311::canonical(f,q),"noncanonical dispatch point");
    ++calls.curve_checks;
    if (q.infinity) return true;
    auto mul = [&](const P &u,const P &v) {++calls.extension_mul_calls;return f.mul(u,v);};
    auto add = [&](const P &u,const P &v) {++calls.extension_add_calls;return f.add(u,v);};
    auto embed = [&](const Z &z) {++calls.base_to_extension_calls;return f.scalar(z);};
    return mul(q.y,q.y) == add(add(mul(mul(q.x,q.x),q.x),mul(embed(a),q.x)),embed(b));
}

struct ExtensionCoreCalls {
    uint64_t multiply_calls=0,add_calls=0,inverse_calls=0,horner_steps=0,polynomial_evaluations=0;
    uint64_t constant_multiply_calls=0,base_to_extension_calls=0;
    J json() const {return {{"multiply_calls",multiply_calls},{"add_calls",add_calls},{"inverse_calls",inverse_calls},
        {"horner_steps",horner_steps},{"polynomial_evaluations",polynomial_evaluations},
        {"constant_multiply_calls",constant_multiply_calls},{"base_to_extension_calls",base_to_extension_calls}};}
};

struct BaseCoreCalls {
    uint64_t multiply_calls=0;
    uint64_t add_calls=0;
    uint64_t inverse_calls=0;
    uint64_t horner_steps=0;
    uint64_t polynomial_evaluations=0;
    J json() const {
        return {{"multiply_calls",multiply_calls},{"add_calls",add_calls},
                {"inverse_calls",inverse_calls},{"horner_steps",horner_steps},
                {"polynomial_evaluations",polynomial_evaluations}};
    }
};

struct ScaleCalls {
    uint64_t extension_by_base_scale_calls=0;
    uint64_t coefficient_products=0;
    J json() const {
        return {{"extension_by_base_scale_calls",extension_by_base_scale_calls},
                {"coefficient_products",coefficient_products}};
    }
};

struct DispatchEvaluation {
    Point point;
    P denominator;
    bool denominator_zero=false;
    std::string arm;
    BaseCoreCalls base;
    ExtensionCoreCalls extension;
    uint64_t base_output_conversion_calls=0;
    ScaleCalls scale;
    GuardCalls source_guard,target_guard;
    quad311::Counts generic;

    J json(const Field &f) const {
        return {{"arm",arm},{"point",json_point(point,f)},
                {"denominator",json_poly(denominator)},
                {"denominator_zero",denominator_zero},
                {"base_core",base.json()},{"extension_core",extension.json()},
                {"base_output_conversion_calls",base_output_conversion_calls},{"extension_scale",scale.json()},
                {"source_guard",source_guard.json()},{"target_guard",target_guard.json()},
                {"generic_counts",generic.json()}};
    }
};

class GuardedDispatch {
    const quad311::RationalMap &map;
    Z sum_roots,map_degree;
    J setup_duration;
public:
    explicit GuardedDispatch(const quad311::RationalMap &map) : map(map) {
        quad311::Stamp stamp;
        require(map.d.size()>=2&&map.d.back()==1,"jet requires nonconstant monic kernel polynomial");
        sum_roots=map.source.f.r.mod(-map.d[map.d.size()-2]);
        map_degree=Z(2*(map.d.size()-1)+1);
        setup_duration=stamp.elapsed();
    }
    J setup() const {
        return {{"degree_D",map.d.size()-1},{"degree_map",map_degree.get_str()},
            {"sum_roots",sum_roots.get_str()},{"base_negate_reduce_calls",1},
            {"integer_degree_formula_calls",1}};
    }
    const J &duration() const {return setup_duration;}
    DispatchEvaluation evaluate(const Point &q) const {return evaluate_impl(q,false);}
    // Deliberately wrong signed derivative, exposed only for the fixed research control.
    DispatchEvaluation derivative_sign_control(const Point &q) const {return evaluate_impl(q,true);}

private:
    DispatchEvaluation evaluate_extension(const Point &q,bool wrong_derivative) const {
        DispatchEvaluation result;result.arm="extension_jet";const Field &f=map.source.f;
        require(guarded_on(f,q,map.source.a,map.source.b,result.source_guard),"extension input off source");
        require(!q.infinity&&q.x.size()>1,"extension branch requires finite nonrational x");
        auto &c=result.extension;
        auto embed=[&](const Z &z) {++c.base_to_extension_calls;return f.scalar(z);};
        auto add=[&](const P &a,const P &b) {++c.add_calls;return f.add(a,b);};
        auto sub=[&](const P &a,const P &b) {++c.add_calls;return f.sub(a,b);};
        auto mul=[&](const P &a,const P &b) {++c.multiply_calls;return f.mul(a,b);};
        auto by_cached=[&](const P &a,const P &constant) {++c.constant_multiply_calls;return mul(a,constant);};
        auto by_literal=[&](const P &a,const Z &z) {return by_cached(a,embed(z));};
        const P &x=q.x;std::array<P,4> j{{embed(1),P{},P{},P{}}};++c.polynomial_evaluations;
        for(size_t i=map.d.size()-1;i>0;--i) {
            for(size_t k=3;k>0;--k) {++c.horner_steps;j[k]=add(mul(j[k],x),j[k-1]);}
            ++c.horner_steps;j[0]=add(mul(j[0],x),embed(map.d[i-1]));
        }
        result.denominator=j[0];
        if(j[0].empty()) {
            require(!wrong_derivative,"derivative control requires nonpole input");result.denominator_zero=true;
            require(guarded_on(f,result.point,map.target_a,map.target_b,result.target_guard),"extension pole output guard");
            return result;
        }
        ++c.inverse_calls;const P inverse=f.inv(j[0]);
        const P a=embed(map.source.a),b=embed(map.source.b),degree=embed(map_degree),roots=embed(sum_roots);
        const P l=mul(j[1],inverse),j2d=mul(j[2],inverse),j3d=mul(j[3],inverse);
        const P l2=mul(l,l),s2=sub(l2,by_literal(j2d,2));
        const P s3=add(sub(mul(l2,l),by_literal(mul(l,j2d),3)),by_literal(j3d,3));
        const P x2=mul(x,x),fx=add(mul(add(x2,a),x),b);
        const P fp=add(by_literal(x2,3),a),fpp=by_literal(x,6);
        const P X=add(sub(sub(by_cached(x,degree),by_literal(roots,2)),by_literal(mul(fp,l),2)),by_literal(mul(fx,s2),4));
        P derivative=sub(add(sub(degree,by_literal(mul(fpp,l),2)),by_literal(mul(fp,s2),6)),by_literal(mul(fx,s3),8));
        if(wrong_derivative)derivative=sub(P{},derivative);
        result.point={false,X,mul(q.y,derivative)};
        require(guarded_on(f,result.point,map.target_a,map.target_b,result.target_guard),"extension output off target");
        return result;
    }

    DispatchEvaluation evaluate_impl(const Point &q,bool wrong_derivative) const {
        // Inspecting representation size does not perform arithmetic or accept the point.
        // The selected arm performs its own complete canonical and curve guard.
        if (!q.infinity && q.x.size()>1) {
            return evaluate_extension(q,wrong_derivative);
        }

        DispatchEvaluation result;result.arm="base_x";
        const Field &f=map.source.f;const Ring &r=f.r;
        require(guarded_on(f,q,map.source.a,map.source.b,result.source_guard),
                "dispatch input off source");
        if(q.infinity) {
            require(!wrong_derivative,"derivative control requires finite input");
            require(guarded_on(f,result.point,map.target_a,map.target_b,result.target_guard),
                    "dispatch infinity output guard");
            return result;
        }
        const Z x=f.base(q.x);
        auto add=[&](const Z &a,const Z &b) {++result.base.add_calls;return r.mod(a+b);};
        auto sub=[&](const Z &a,const Z &b) {++result.base.add_calls;return r.mod(a-b);};
        auto mul=[&](const Z &a,const Z &b) {++result.base.multiply_calls;return r.mod(a*b);};
        // Monic four-jet Horner: j[k] is the coefficient of h^k in D(x+h).
        std::array<Z,4> j{{1,0,0,0}};++result.base.polynomial_evaluations;
        for(size_t i=map.d.size()-1;i>0;--i) {
            for(size_t k=3;k>0;--k) {++result.base.horner_steps;j[k]=add(mul(j[k],x),j[k-1]);}
            ++result.base.horner_steps;j[0]=add(mul(j[0],x),map.d[i-1]);
        }
        const Z &d=j[0];++result.base_output_conversion_calls;result.denominator=f.scalar(d);
        if(d==0) {
            require(!wrong_derivative,"derivative control requires nonpole input");
            result.denominator_zero=true;
            require(guarded_on(f,result.point,map.target_a,map.target_b,result.target_guard),
                    "dispatch pole output guard");
            return result;
        }
        ++result.base.inverse_calls;
        const Z inverse=r.inv(d);
        const Z l=mul(j[1],inverse),j2d=mul(j[2],inverse),j3d=mul(j[3],inverse);
        const Z l2=mul(l,l),s2=sub(l2,mul(j2d,2));
        const Z s3=add(sub(mul(l2,l),mul(mul(l,j2d),3)),mul(j3d,3));
        const Z x2=mul(x,x); // Shared by f(x) and f'(x).
        const Z fx=add(mul(add(x2,map.source.a),x),map.source.b);
        const Z fp=add(mul(x2,3),map.source.a),fpp=mul(x,6);
        const Z X=add(sub(sub(mul(map_degree,x),mul(sum_roots,2)),mul(mul(fp,l),2)),mul(mul(fx,s2),4));
        Z derivative=sub(add(sub(r.mod(map_degree),mul(mul(fpp,l),2)),mul(mul(fp,s2),6)),mul(mul(fx,s3),8));
        if(wrong_derivative)derivative=sub(0,derivative); // One additional counted base subtraction.
        ++result.scale.extension_by_base_scale_calls;
        result.scale.coefficient_products=q.y.size();
        ++result.base_output_conversion_calls;result.point={false,f.scalar(X),f.scale(q.y,derivative)};
        require(guarded_on(f,result.point,map.target_a,map.target_b,result.target_guard),
                "dispatch output off target");
        return result;
    }
};

J encoded_reference(const quad311::Evaluation &value,const Point &input,const Field &field) {
    J out=quad311::encoded(value,field);
    // SOURCE-DERIVED frozen implementation boundary; this is not a measured conversion counter.
    out["base_to_extension_calls_source_derived"]=value.counts.horner_steps
        +(input.infinity?0:2)+(value.point.infinity?0:2);
    return out;
}

J same_as_generic(const quad311::RationalMap &map, const DispatchEvaluation &value,
                  const Point &input) {
    const quad311::Evaluation old=map.evaluate(input);
    require(value.point==old.point,"dispatch/generic point mismatch");
    require(value.denominator==old.denominator,"dispatch/generic denominator mismatch");
    require(value.denominator_zero==old.denominator_zero,"dispatch/generic pole mismatch");
    return encoded_reference(old,input,map.source.f);
}

struct ArmTotals {
    uint64_t base_x=0,extension_jet=0;
    void add(const DispatchEvaluation &value) {
        if(value.arm=="base_x")++base_x;
        else if(value.arm=="extension_jet")++extension_jet;
        else require(false,"unknown dispatch arm");
    }
    J json() const {return {{"base_x",base_x},{"extension_jet",extension_jet}};}
};

J metadata(const std::string &mode) {
    J out{{"schema","p192-degree311-signed-extension-jet/v1"},{"mode",mode},
          {"compiler",__VERSION__},{"gmp_version",gmp_version},
          {"field_modulus",mode=="--toy"?"7":"6277101735386680763835789423207666416083908700390324961279"},
          {"accounting","Rational x preserves the base jet core and signed-y scale. Nonrational x uses Field four-jets and full Field y multiplication. Extension constant_multiply_calls is a subset of multiply_calls, using the same Field::mul. Four a/b/degree/root embeddings are cached within each evaluation, never amortized across calls; monic/coefficient/literal embeddings are also counted. Guard conversions and base-output boxing are separate. Generic reference conversions are SOURCE-DERIVED from frozen Horner steps plus two conversions per finite guard, not instrumented counters. No equal-cost or timing conversion is made."},
          {"setup_boundary","P192Setup reconstructs and certifies the supplied degree-311 map for every P192/carrier invocation. Kernel discovery is not performed or priced. Setup, qualification, guard, scalar-construction, matrix-control and serialization boundaries remain distinct."},
          {"scope","Coordinate qualification only; no speed, quotient-walk, class-cycle, same-curve return, full scalar-extraction or novelty claim."},
          {"source_hash_scope","Runtime source bytes and pinned raw input bytes; external freeze and custody must bind the executable."},
          {"timing_exclusions",J::array({"setup_duration","jet_setup_duration","evaluation_duration","qualification_duration","total_duration","max_rss_kib"})}};
    for(const std::string &path:{dispatch_source,build_source,quad311::bridge_source,
            quad311::replay_source,carrier_source,carrier_assessment,predecessor_source,guarded_predecessor_source,
            rust_jet_source,flint_jet_source,flint_runner_source})
        out["source_sha256"][path]=sha256(read_bytes(path));
    return out;
}

void toy_mode(J &out) {
    quad311::Stamp setup_stamp;
    Field field{{Z(7)},P{1,0,1}};Curve source{field,0,1};
    checked(out,"toy_field_irreducible",field.irreducible_prime_degree());
    Point kernel{false,{},P{1}};Map direct(source,kernel,3);
    quad311::RationalMap map(source,direct);GuardedDispatch dispatch(map);
    out["jet_setup"]=dispatch.setup();out["jet_setup_duration"]=dispatch.duration();
    checked(out,"toy_known_normalized_map",map.d==P{0,1}&&map.n==P{4,0,0,1}&&map.m==P{6,0,0,1});
    out["setup_duration"]=setup_stamp.elapsed();
    quad311::Stamp qualification;
    std::vector<Point> points{{}};uint64_t census_calls=0,direct_calls=0;
    for(unsigned x0=0;x0<7;++x0)for(unsigned x1=0;x1<7;++x1)
        for(unsigned y0=0;y0<7;++y0)for(unsigned y1=0;y1<7;++y1) {
            P x{Z(x0),Z(x1)},y{Z(y0),Z(y1)};trim(x);trim(y);
            Point q{false,x,y};++census_calls;if(source.on(q))points.push_back(q);
        }
    checked(out,"complete_F49_point_count",points.size()==48);
    out["points"]=J::array();ArmTotals arms;uint64_t poles=0;
    for(const Point &q:points) {
        DispatchEvaluation value=dispatch.evaluate(q);J reference=same_as_generic(map,value,q);
        ++direct_calls;const Point direct_output=direct.direct(q);
        require(value.point==direct_output,"toy direct Velu mismatch");
        Point neg=source.neg(q);DispatchEvaluation negative=dispatch.evaluate(neg);
        J negative_reference=same_as_generic(map,negative,neg);
        ++direct_calls;const Point negative_direct_output=direct.direct(neg);
        require(negative.point==negative_direct_output,"toy signed direct Velu mismatch");
        require(negative.point==map.target_curve().neg(value.point),"toy signed output mismatch");
        const bool pole=std::find(direct.kernel.begin(),direct.kernel.end(),q)!=direct.kernel.end();
        require(value.denominator_zero==pole,"toy pole classification");
        poles+=value.denominator_zero;arms.add(value);arms.add(negative);
        out["points"].push_back({{"input",json_point(q,field)},
            {"dispatch",value.json(field)},{"negative",negative.json(field)},
            {"generic_reference",reference},{"negative_generic_reference",negative_reference},
            {"direct_output",json_point(direct_output,field)},
            {"negative_direct_output",json_point(negative_direct_output,field)},
            {"direct_reference_calls",2}});
    }
    out["point_count"]=points.size();out["finite_kernel_poles"]=poles;out["arm_totals"]=arms.json();
    checked(out,"all_points_and_signed_direct_outputs_match",true);
    checked(out,"exactly_two_finite_kernel_poles",poles==2);
    checked(out,"both_dispatch_arms_exercised",arms.base_x>0&&arms.extension_jet>0);
    Point off{false,{},{}},noncanonical{false,P{7},P{1}};
    checked(out,"off_curve_rejected",rejects([&]{dispatch.evaluate(off);}));
    checked(out,"noncanonical_rejected",rejects([&]{dispatch.evaluate(noncanonical);}));
    out["opaque_qualification_work"]={{"calls",{{"source_curve_census",census_calls},
        {"direct_velu_reference",direct_calls},{"source_negation",points.size()},
        {"target_negation",points.size()},{"rejected_dispatch_controls",2}}},
        {"internals","Direct Velu and census invocations are incremented at each call. Negation and rejected-control invocation counts are source-derived from the complete fixed row/control roster. Their field/group internals, rejected work before exceptions, setup, comparisons, serialization and allocation are opaque. Candidate and generic-reference evaluations have separate saved per-call ledgers."}};
    out["qualification_duration"]=qualification.elapsed();
    out["qualification_boundary"]="Complete 48-point F49 source, signed evaluation, direct Velu comparison, both finite poles, branch classification and malformed-input guards; no timing comparison.";
}

Point standard_generator() {
    return {false,P{Z("602046282375688656758213480587526111916698976636884684818")},
                  P{Z("174050332293622031404857552280219410364023488927386650641")}};
}

J derivative_control(const GuardedDispatch &dispatch,const quad311::RationalMap &map,const Point &input) {
    const Field &f=map.source.f;const Curve target=map.target_curve();
    const DispatchEvaluation wrong=dispatch.derivative_sign_control(input);
    const quad311::Evaluation reference=map.evaluate(input);
    require(!reference.point.infinity&&!reference.point.y.empty(),"derivative control needs nonzero output ordinate");
    const bool on_target=target.on(wrong.point); // One separately declared opaque membership invocation.
    const Point negative=target.neg(reference.point); // One separately declared opaque negation invocation.
    const bool rejected=rejects([&]{require(wrong.point==reference.point,"wrong derivative changed signed image");});
    const bool denominator_preserved=wrong.denominator==reference.denominator
        &&wrong.denominator_zero==reference.denominator_zero&&!wrong.denominator_zero;
    require(on_target&&wrong.point==negative&&wrong.point!=reference.point&&denominator_preserved&&rejected,
        "nonvacuous signed derivative control");
    return {{"input",json_point(input,f)},{"dispatch",wrong.json(f)},
        {"generic_reference",encoded_reference(reference,input,f)},{"candidate_calls",1},{"generic_reference_calls",1},
        {"corruption",wrong.arm=="base_x"
            ?"Replace the computed normalized derivative R' by -R' immediately before full-y scaling; one extra counted base subtraction."
            :"Replace the computed normalized derivative R' by -R' immediately before full-y multiplication; one extra counted extension subtraction."},
        {"checks",{{"still_on_target",on_target},{"exact_signed_reference_rejected",rejected},
            {"nontrivial_signed_negative",wrong.point==negative&&wrong.point!=reference.point},
            {"denominator_preserved",denominator_preserved}}},
        {"opaque_qualification_calls",{{"target_membership",1},{"target_negation",1},{"rejected_exact_comparison",1}}}};
}

void p192_mode(J &out) {
    quad311::P192Setup setup(out);const auto &map=setup.bridge();
    const Field &field=setup.fp2;const Curve &source=setup.source2;
    const Curve target=map.target_curve();GuardedDispatch dispatch(map);
    out["jet_setup"]=dispatch.setup();out["jet_setup_duration"]=dispatch.duration();
    const Point g=standard_generator();ArmTotals arms;quad311::Stamp qualification;
    uint64_t frozen_base_calls=0,source_scalar_calls=0,target_scalar_calls=0;
    uint64_t source_add_calls=0,target_add_calls=0,source_neg_calls=0,target_neg_calls=0;
    const auto &fixtures=setup.saved.at("qualification").at("fixtures");
    require(fixtures.size()==28,"saved rational fixture count");
    out["rational_fixtures"]=J::array();std::set<std::pair<unsigned,int>> labels;
    for(const auto &fixture:fixtures) {
        const unsigned scalar=fixture.at("public_fixture_scalar").get<unsigned>();
        const int sign=fixture.at("sign").get<int>();
        require((sign==1||sign==-1)&&labels.emplace(scalar,sign).second,"fixture label");
        const Point q=point(fixture.at("input"),setup.fp5);
        const Point expected=point(fixture.at("output"),setup.fp5);
        require(quad311::rational(q)&&quad311::rational(expected),"rational fixture boundary");
        DispatchEvaluation value=dispatch.evaluate(q);J reference=same_as_generic(map,value,q);arms.add(value);
        require(value.arm=="base_x"&&value.point==expected,"rational dispatch output");
        ++frozen_base_calls;const Point frozen_base=setup.reconstructed->evaluate(q);
        require(value.point==frozen_base,"frozen base evaluator mismatch");
        out["rational_fixtures"].push_back({{"public_fixture_scalar",scalar},{"sign",sign},
            {"input",json_point(q,field)},{"dispatch",value.json(field)},
            {"generic_reference",reference},{"frozen_base_reference",json_point(frozen_base,field)},
            {"frozen_base_reference_calls",1}});
    }
    checked(out,"all_28_saved_signed_rational_fixtures_match",labels.size()==28);

    J shift=exact_pinned(quad311::shift_path,shift_sha,out);
    require(quad311::signed_integer(shift.at("p"))==setup.p&&quad311::signed_integer(shift.at("r"))==setup.r,
            "shift identity");
    const Point r6=quad311::parse_public_point(shift.at("R_6S"),field);
    ++source_neg_calls;const Point negative_r6=source.neg(r6);
    out["actual_R_6S"]=J::object();
    for(const std::pair<std::string,Point> &entry:{std::pair<std::string,Point>{"positive",r6},
                                                   {"negative",negative_r6}}) {
        DispatchEvaluation value=dispatch.evaluate(entry.second);J reference=same_as_generic(map,value,entry.second);arms.add(value);
        require(value.arm=="base_x"&&!value.denominator_zero,"R6 base-x finite branch");
        out["actual_R_6S"][entry.first]={{"input",json_point(entry.second,field)},
                                          {"dispatch",value.json(field)},
                                          {"generic_reference",reference}};
    }

    DispatchEvaluation gimage=dispatch.evaluate(g);J greference=same_as_generic(map,gimage,g);arms.add(gimage);
    out["generator"]={{"dispatch",gimage.json(field)},{"generic_reference",greference}};
    out["shift_translation_panel"]=J::array();
    DispatchEvaluation r6image=dispatch.evaluate(r6);J r6reference=same_as_generic(map,r6image,r6);arms.add(r6image);
    out["translation_shift_reference"]={{"dispatch",r6image.json(field)},{"generic_reference",r6reference}};
    for(int j:{-3,-1,0,1,2,5}) {
        ++source_scalar_calls;++source_add_calls;
        const Point q=source.add(r6,source.times(g,j));
        DispatchEvaluation value=dispatch.evaluate(q);J reference=same_as_generic(map,value,q);arms.add(value);
        require(value.arm==(j==0?"base_x":"extension_jet"),"translation dispatch arm");
        require(!value.denominator_zero&&!value.point.infinity,"translation pole");
        ++target_scalar_calls;++target_add_calls;
        require(value.point==target.add(r6image.point,target.times(gimage.point,j)),"translation homomorphism");
        ++source_neg_calls;const Point neg=source.neg(q);DispatchEvaluation negative=dispatch.evaluate(neg);
        J negative_reference=same_as_generic(map,negative,neg);arms.add(negative);
        require(negative.arm==value.arm,"signed translation dispatch arm");
        ++target_neg_calls;require(negative.point==target.neg(value.point),"translation sign");
        out["shift_translation_panel"].push_back({{"j",j},{"input",json_point(q,field)},
            {"dispatch",value.json(field)},{"generic_reference",reference},
            {"negative",negative.json(field)},{"negative_generic_reference",negative_reference}});
    }
    checked(out,"six_signed_translations_match",out["shift_translation_panel"].size()==6);
    DispatchEvaluation infinity=dispatch.evaluate({});J infinity_reference=same_as_generic(map,infinity,{});arms.add(infinity);
    require(infinity.point.infinity,"infinity not preserved");
    out["infinity"]={{"dispatch",infinity.json(field)},{"generic_reference",infinity_reference}};

    Point mixed=r6;mixed.y=field.add(mixed.y,field.scalar(1));
    Point off=g;off.y=field.add(off.y,field.scalar(1));
    Point noncanonical=g;noncanonical.x=P{setup.p};
    checked(out,"mixed_y_offcurve_rejected",rejects([&]{dispatch.evaluate(mixed);}));
    checked(out,"offcurve_base_x_rejected",rejects([&]{dispatch.evaluate(off);}));
    checked(out,"noncanonical_base_x_rejected",rejects([&]{dispatch.evaluate(noncanonical);}));
    P negative_m=field.r.scale(map.m,-1);
    checked(out,"negative_M_normalization_rejected",!quad311::normalized(field.r,map.d,map.n,negative_m));
    checked(out,"negative_M_constructor_rejected",rejects([&]{
        quad311::RationalMap bad(source,map.d,map.n,negative_m,map.target_a,map.target_b);(void)bad;}));
    const Z changed_b=field.r.mod(map.target_b+1);
    checked(out,"target_coefficient_mutation_rejected",rejects([&]{
        quad311::RationalMap bad(source,map.d,map.n,map.m,map.target_a,changed_b);(void)bad;}));
    checked(out,"full_curve_and_field_guards_retained",source.nonsingular()&&target.nonsingular()
            &&field.irreducible_prime_degree());
    out["derivative_control"]=derivative_control(dispatch,map,r6);
    checked(out,"derivative_signed_reference_control_rejected",true);
    const auto &j1_row=out.at("shift_translation_panel").at(3);
    require(j1_row.at("j")==1,"fixed extension control translation index");
    const Point j1=quad311::parse_public_point(j1_row.at("input"),field);
    require(j1.x.size()>1,"extension control requires nonrational x");
    out["extension_derivative_control"]=derivative_control(dispatch,map,j1);
    checked(out,"extension_derivative_signed_reference_control_rejected",true);
    Point extension_off=j1;extension_off.y=field.add(extension_off.y,field.scalar(1));
    checked(out,"offcurve_extension_rejected",!source.on(extension_off)&&rejects([&]{dispatch.evaluate(extension_off);}));
    Point extension_noncanonical=j1;extension_noncanonical.x[1]+=setup.p;
    checked(out,"noncanonical_extension_rejected",rejects([&]{dispatch.evaluate(extension_noncanonical);}));
    out["arm_totals"]=arms.json();out["qualification_duration"]=qualification.elapsed();
    out["opaque_qualification_work"]={{"calls",{{"frozen_base_reference",frozen_base_calls},
        {"source_scalar_multiplication",source_scalar_calls},{"target_scalar_multiplication",target_scalar_calls},
        {"source_addition",source_add_calls},{"target_addition",target_add_calls},
        {"source_negation",source_neg_calls},{"target_negation",target_neg_calls},
        {"malformed_input_field_addition",2},{"negative_M_ring_scale",1},
        {"changed_target_ring_reduction",1},{"rejected_dispatch_controls",3},
        {"explicit_normalization_control",1},{"rejected_map_constructor_controls",2},
        {"source_nonsingular_control",1},{"target_nonsingular_control",1},
        {"field_irreducibility_control",1},{"rejected_extension_dispatch_controls",2},
        {"extension_offcurve_field_addition",1},{"extension_offcurve_base_to_extension",1},
        {"extension_noncanonical_integer_addition",1},{"extension_control_membership",1},
        {"extension_control_point_parse",1}}},
        {"internals","Saved frozen-base evaluator invocations, raw Curve scalar/add/negation calls and named controls have opaque field/group/constructor internals. Fixed straight-line control counts are source-derived invocation counts, not measured arithmetic. P192Setup and jet constants retain separate setup durations. Each of the base and extension derivative controls has an extra candidate/reference pair and separately declared membership/negation/comparison calls outside the fixed main arm totals. Rejected extension input work is retained as two opaque invocations; malformed-input construction calls are listed separately. Comparisons, serialization, allocation and reductions remain opaque."}};
    out["qualification_boundary"]="Exact coordinate comparison against the frozen generic evaluator: 28 rational signed fixtures, actual R6 and its negative, six signed translations, infinity and malformed/certificate controls. Base and extension jet cores, guards, conversions and generic references retain separate ledgers. Fixed panels exercise no nonrational-x kernel pole; that extension-pole branch remains unexercised.";
}

struct GroupCalls {
    uint64_t scalar_multiplication_calls=0,group_add_calls=0,point_negation_calls=0,curve_membership_calls=0;
    Point add(const Curve &curve,const Point &a,const Point &b) {++group_add_calls;return curve.add(a,b);}
    Point neg(const Curve &curve,const Point &a) {++point_negation_calls;return curve.neg(a);}
    bool on(const Curve &curve,const Point &a) {++curve_membership_calls;return curve.on(a);}
    Point times(const Curve &curve,Point q,Z n) {
        ++scalar_multiplication_calls;
        if(n<0){q=neg(curve,q);n=-n;}
        Point value;
        while(n>0) {
            if(mpz_odd_p(n.get_mpz_t()))value=add(curve,value,q);
            n>>=1;if(n>0)q=add(curve,q,q);
        }
        return value;
    }
    J json() const {return {{"scalar_multiplication_calls",scalar_multiplication_calls},
        {"group_add_calls",group_add_calls},{"point_negation_calls",point_negation_calls},
        {"curve_membership_calls",curve_membership_calls}};}
};

std::array<Point,4> companion_action(const Curve &curve,const std::array<Point,4> &v,GroupCalls &calls) {
    Point sum=calls.add(curve,v[0],v[1]);sum=calls.add(curve,sum,v[2]);sum=calls.add(curve,sum,v[3]);
    return {v[1],v[2],v[3],calls.neg(curve,sum)};
}

bool signed_distinct(const Curve &curve,const std::array<Point,5> &points,GroupCalls &calls) {
    std::vector<Point> signed_points;
    for(const Point &p:points){signed_points.push_back(p);signed_points.push_back(calls.neg(curve,p));}
    for(size_t i=0;i<signed_points.size();++i)for(size_t j=0;j<i;++j)
        if(signed_points[i]==signed_points[j])return false;
    return true;
}

J points_json(const std::array<Point,5> &points,const Field &field) {
    J out=J::array();for(const Point &p:points)out.push_back(json_point(p,field));return out;
}

void carrier_mode(J &out) {
    quad311::P192Setup setup(out);const auto &map=setup.bridge();GuardedDispatch dispatch(map);
    out["jet_setup"]=dispatch.setup();out["jet_setup_duration"]=dispatch.duration();
    const Curve &source=setup.source2;const Curve target=map.target_curve();const Field &field=setup.fp2;
    J certificate=exact_pinned(carrier_certificate,certificate_sha,out);
    J dimension=exact_pinned(carrier_dimension,dimension_sha,out);
    require(certificate.at("all_checks_pass").get<bool>()&&dimension.at("all_checks_pass").get<bool>(),"carrier source status");
    const Z mu=quad311::signed_integer(certificate.at("mu"));
    require(quad311::signed_integer(certificate.at("r"))==setup.r,"carrier subgroup identity");
    require(quad311::signed_integer(dimension.at("marked_eigenvector").at(1))==mu,"carrier mu mismatch");
    const J &matrix=dimension.at("companion_matrix");
    const std::array<std::array<int,4>,4> expected{{{{0,1,0,0}},{{0,0,1,0}},{{0,0,0,1}},{{-1,-1,-1,-1}}}};
    require(matrix.size()==4,"carrier matrix rows");
    for(size_t i=0;i<4;++i){require(matrix[i].size()==4,"carrier matrix columns");for(size_t j=0;j<4;++j)
        require(quad311::signed_integer(matrix[i][j])==expected[i][j],"carrier matrix mismatch");}
    const Point g=quad311::parse_public_point(certificate.at("G"),field);
    require(g==standard_generator(),"carrier generator mismatch");
    Ring scalars{setup.r};std::array<Z,5> powers{{1,0,0,0,0}};
    for(size_t i=1;i<5;++i)powers[i]=scalars.mod(powers[i-1]*mu);
    checked(out,"mu_exact_order_five",powers[4]!=1&&scalars.mod(powers[4]*mu)==1);

    quad311::Stamp qualification;GroupCalls source_construct,target_construct,source_guards,target_guards;
    GroupCalls source_matrix,target_matrix,signed_controls,mutation_controls,subgroup_rejection;
    std::array<Point,5> source_points,target_from_map,target_from_scalar;
    source_points[0]=g;
    for(size_t i=1;i<5;++i)source_points[i]=source_construct.times(source,g,powers[i]);
    for(const Point &p:source_points) {
        require(source_guards.on(source,p),"source carrier point off curve");
        require(source_guards.times(source,p,setup.r).infinity,"source carrier point outside subgroup");
    }
    out["carrier_points"]=J::array();ArmTotals arms;
    for(size_t i=0;i<5;++i) {
        DispatchEvaluation value=dispatch.evaluate(source_points[i]);
        J reference=same_as_generic(map,value,source_points[i]);
        require(value.arm=="base_x"&&!value.denominator_zero,"carrier dispatch branch");
        target_from_map[i]=value.point;arms.add(value);
        out["carrier_points"].push_back({{"index",i},{"scalar",powers[i].get_str()},
            {"source",json_point(source_points[i],field)},{"dispatch",value.json(field)},
            {"generic_reference",reference}});
    }
    target_from_scalar[0]=target_from_map[0];
    for(size_t i=1;i<5;++i)target_from_scalar[i]=target_construct.times(target,target_from_map[0],powers[i]);
    for(size_t i=0;i<5;++i) {
        require(target_guards.on(target,target_from_map[i]),"mapped carrier point off target");
        require(target_guards.times(target,target_from_map[i],setup.r).infinity,"mapped carrier point outside subgroup");
        require(target_from_map[i]==target_from_scalar[i],"coordinate carrier scalar square mismatch");
    }
    std::array<Point,4> source4{{source_points[0],source_points[1],source_points[2],source_points[3]}};
    std::array<Point,4> target4{{target_from_map[0],target_from_map[1],target_from_map[2],target_from_map[3]}};
    const auto source_rotated=companion_action(source,source4,source_matrix);
    const auto target_rotated=companion_action(target,target4,target_matrix);
    const std::array<Point,4> source_expected{{source_points[1],source_points[2],source_points[3],source_points[4]}};
    const std::array<Point,4> target_expected{{target_from_map[1],target_from_map[2],target_from_map[3],target_from_map[4]}};
    checked(out,"source_companion_action_exact",source_rotated==source_expected);
    checked(out,"target_companion_action_exact",target_rotated==target_expected);
    checked(out,"five_coordinate_map_scalar_square_exact",target_from_map==target_from_scalar);
    checked(out,"source_ten_signed_points_distinct",signed_distinct(source,source_points,signed_controls));
    checked(out,"target_ten_signed_points_distinct",signed_distinct(target,target_from_map,signed_controls));

    Point changed_y=mutation_controls.neg(target,target_from_map[2]);
    const bool y_mutation_rejected=mutation_controls.on(target,changed_y)
        && changed_y!=target_from_scalar[2];
    Point wrong_last=mutation_controls.add(target,target_from_map[0],target_from_map[1]);
    wrong_last=mutation_controls.add(target,wrong_last,target_from_map[2]);
    wrong_last=mutation_controls.add(target,wrong_last,target_from_map[3]);
    const bool matrix_mutation_rejected=mutation_controls.on(target,wrong_last)
        && wrong_last!=target_from_map[4];
    J shift=exact_pinned(quad311::shift_path,shift_sha,out);
    Point r6=quad311::parse_public_point(shift.at("R_6S"),field);
    require(subgroup_rejection.on(source,r6),"R6 source control off curve");
    Point r_times_r6=subgroup_rejection.times(source,r6,setup.r);
    const bool r6_rejected=!r_times_r6.infinity;
    checked(out,"oncurve_y_sign_mutation_rejected",y_mutation_rejected);
    checked(out,"matrix_last_sign_mutation_rejected",matrix_mutation_rejected);
    checked(out,"actual_R6_subgroup_rejected_by_computation",r6_rejected);
    out["controls"]={{"changed_y",json_point(changed_y,field)},
                     {"wrong_matrix_last",json_point(wrong_last,field)},
                     {"r_times_R6",json_point(r_times_r6,field)}};
    out["source_scalar_points"]=points_json(source_points,field);
    out["target_map_points"]=points_json(target_from_map,field);
    out["target_scalar_points"]=points_json(target_from_scalar,field);
    out["arm_totals"]=arms.json();
    out["group_call_ledgers"]={{"source_scalar_construction",source_construct.json()},
        {"target_scalar_construction",target_construct.json()},{"source_subgroup_guards",source_guards.json()},
        {"target_subgroup_guards",target_guards.json()},{"source_matrix_action",source_matrix.json()},
        {"target_matrix_action",target_matrix.json()},{"signed_distinct_controls",signed_controls.json()},
        {"mutation_controls",mutation_controls.json()},{"R6_subgroup_control",subgroup_rejection.json()}};
    out["qualification_duration"]=qualification.elapsed();
    out["opaque_qualification_work"]={{"calls",{{"scalar_power_ring_multiply_reduce",4},
        {"scalar_order_ring_multiply_reduce",1}}},
        {"internals","The two fixed scalar-ring invocation counts are source-derived. Group-call ledgers count scalar/add/negation/membership invocations, while their field arithmetic, P192Setup, exact comparisons, serialization, allocation and reductions remain opaque; no cheap scalar action is inferred."}};
    out["qualification_boundary"]="Five actual source and codomain carrier coordinates, coordinatewise degree-311 transport, independent scalar construction, companion action, signed distinctness and computed mutations. Scalar multiplication and group-add calls are qualification costs, not a proposed cheap CM action.";
}

const std::set<std::string> observational_keys{
    "setup_duration","jet_setup_duration","evaluation_duration","qualification_duration","total_duration","max_rss_kib"
};

J semantic_copy(const J &value) {
    if(value.is_array()){J out=J::array();for(const auto &v:value)out.push_back(semantic_copy(v));return out;}
    if(value.is_object()){
        J out=J::object();for(auto it=value.begin();it!=value.end();++it)
            if(!observational_keys.count(it.key()))out[it.key()]=semantic_copy(it.value());
        return out;
    }
    return value;
}

J strict_artifact(const std::string &path, J &receipt) {
    const std::string bytes=read_bytes(path);receipt["input_sha256"][path]=sha256(bytes);
    J value=J::parse(bytes);reject_floats(value);return value;
}

using Keys=std::set<std::string>;
void exact_keys(const J &v,const Keys &keys,const std::string &where) {
    require(v.is_object(),where+": object required");Keys actual;
    for(auto it=v.begin();it!=v.end();++it)actual.insert(it.key());
    require(actual==keys,where+": exact key roster required");
}
uint64_t counter(const J &v) {
    require(v.is_number_unsigned()||(v.is_number_integer()&&v.get<int64_t>()>=0),"nonnegative integer counter required");
    return v.get<uint64_t>();
}
void counters(const J &v,const Keys &keys,const std::string &where) {
    exact_keys(v,keys,where);for(auto it=v.begin();it!=v.end();++it)(void)counter(it.value());
}
void duration(const J &v) {counters(v,{"process_cpu_ns","wall_ns"},"duration");}
void array_size(const J &v,size_t n,const std::string &where) {
    require(v.is_array()&&v.size()==n,where+": exact array scope required");
}
void hash_map(const J &v,const Keys &paths) {
    exact_keys(v,paths,"hash map");
    for(const auto &path:paths) {
        require(v.at(path).is_string(),"hash string required");
        const std::string hash=v.at(path).get<std::string>();
        require(hash.size()==64&&std::all_of(hash.begin(),hash.end(),[](char c){
            return (c>='0'&&c<='9')||(c>='a'&&c<='f');}),"canonical SHA256 required");
        require(hash==sha256(read_bytes(path)),"bound source/input bytes changed: "+path);
    }
}
void point_shape(const J &v,const Z &p) {
    if(v.is_null())return;
    array_size(v,2,"point");
    for(const auto &coordinate:v) {
        array_size(coordinate,2,"quadratic coordinate");
        for(const auto &coefficient:coordinate) {
            const Z x=quad311::signed_integer(coefficient);require(x>=0&&x<p,"coordinate range");
        }
    }
}
J negative_point(J v,const Z &p) {
    point_shape(v,p);if(v.is_null())return v;
    for(auto &c:v[1])c=Ring{p}.mod(-quad311::signed_integer(c)).get_str();
    return v;
}
void denominator_shape(const J &v,const Z &p) {
    require(v.is_array()&&v.size()<=2,"denominator shape");
    for(const auto &c:v){const Z x=quad311::signed_integer(c);require(x>=0&&x<p,"denominator range");}
    require(v.empty()||v.back()!="0","trimmed denominator required");
}

void evaluation_record(const J &v,const J &reference,const J &input,const Z &p,bool toy,ArmTotals &arms,
                       bool wrong_derivative=false) {
    exact_keys(v,{"arm","point","denominator","denominator_zero","base_core","extension_core","base_output_conversion_calls","extension_scale",
        "source_guard","target_guard","generic_counts"},"dispatch ledger");
    exact_keys(reference,{"point","denominator","denominator_zero","operations","base_to_extension_calls_source_derived"},"generic reference");
    point_shape(input,p);point_shape(v.at("point"),p);point_shape(reference.at("point"),p);
    denominator_shape(v.at("denominator"),p);denominator_shape(reference.at("denominator"),p);
    require(v.at("denominator_zero").is_boolean()&&reference.at("denominator_zero").is_boolean(),"pole boolean");
    const bool infinity=input.is_null(),pole=v.at("denominator_zero").get<bool>();
    require(!infinity||!pole,"infinity is not a finite kernel pole");
    const J expected_point=wrong_derivative?negative_point(reference.at("point"),p):reference.at("point");
    require(v.at("point")==expected_point&&v.at("denominator")==reference.at("denominator")
        &&v.at("denominator_zero")==reference.at("denominator_zero"),"signed generic reference mismatch");
    require((infinity||pole)==v.at("point").is_null(),"finite/pole output mismatch");
    require((infinity||pole)==v.at("denominator").empty(),"denominator classification mismatch");
    const Keys core{"multiply_calls","add_calls","inverse_calls","horner_steps","polynomial_evaluations"};
    const Keys scale{"extension_by_base_scale_calls","coefficient_products"};
    const Keys guards{"canonical_point_checks","curve_checks","extension_mul_calls","extension_add_calls","base_to_extension_calls"};
    const Keys extension_keys{"multiply_calls","add_calls","inverse_calls","horner_steps","polynomial_evaluations",
        "constant_multiply_calls","base_to_extension_calls"};
    const Keys generic{"extension_add_calls","extension_mul_calls","extension_inverse_calls","horner_steps",
        "polynomial_evaluations","curve_checks","canonical_point_checks","infinity_inputs","denominator_zero_inputs"};
    counters(v.at("base_core"),core,"base core");counters(v.at("extension_scale"),scale,"scale");
    counters(v.at("extension_core"),extension_keys,"extension core");(void)counter(v.at("base_output_conversion_calls"));
    counters(v.at("source_guard"),guards,"source guard");counters(v.at("target_guard"),guards,"target guard");
    counters(v.at("generic_counts"),generic,"generic branch");counters(reference.at("operations"),generic,"generic reference counts");
    const uint64_t h=infinity?0:(pole?(toy?2:156):(toy?10:934));
    quad311::Counts expected;
    expected.curve_checks=2;expected.canonical_point_checks=2;expected.infinity_inputs=infinity;
    expected.denominator_zero_inputs=pole;expected.horner_steps=h;
    expected.polynomial_evaluations=infinity?0:(pole?1:3);
    expected.extension_add=infinity?0:h+(pole?2:4);
    expected.extension_mul=infinity?0:h+(pole?4:13);expected.extension_inverse=!infinity&&!pole;
    require(reference.at("operations")==expected.json(),"generic reference count formula");
    require(counter(reference.at("base_to_extension_calls_source_derived"))==h+(infinity?0:2)+(infinity||pole?0:2),
        "source-derived generic reference conversion formula");
    const std::string arm=infinity||input[0][1]=="0"?"base_x":"extension_jet";
    require(v.at("arm")==arm,"dispatch branch identity");
    require(!wrong_derivative||(!infinity&&!pole&&v.at("point")!=reference.at("point")),
        "derivative control must be a nontrivial finite sign change");
    BaseCoreCalls base;ScaleCalls scaling;GuardCalls source_guard,target_guard;quad311::Counts generic_branch;
    ExtensionCoreCalls extension;uint64_t boxing=0;
    source_guard.canonical_point_checks=source_guard.curve_checks=1;
    target_guard.canonical_point_checks=target_guard.curve_checks=1;
    if(!infinity){source_guard.extension_mul_calls=4;source_guard.extension_add_calls=2;source_guard.base_to_extension_calls=2;}
    if(!infinity&&!pole){target_guard.extension_mul_calls=4;target_guard.extension_add_calls=2;target_guard.base_to_extension_calls=2;}
    if(arm=="base_x") {
        ++arms.base_x;const uint64_t jet_steps=infinity?0:4*(toy?1:155);
        base.horner_steps=jet_steps;base.polynomial_evaluations=infinity?0:1;
        base.add_calls=jet_steps+(!infinity&&!pole?12:0)+(wrong_derivative?1:0);
        base.multiply_calls=jet_steps+(!infinity&&!pole?25:0);base.inverse_calls=!infinity&&!pole;
        scaling.extension_by_base_scale_calls=!infinity&&!pole;
        if(scaling.extension_by_base_scale_calls)scaling.coefficient_products=input[1][1]!="0"?2:(input[1][0]!="0"?1:0);
        boxing=infinity?0:(pole?1:2);
    } else {
        ++arms.extension_jet;const uint64_t n=toy?1:155;
        extension.horner_steps=4*n;extension.polynomial_evaluations=1;
        extension.multiply_calls=4*n+(pole?0:26);extension.add_calls=4*n+(pole?0:12)+(wrong_derivative?1:0);
        extension.inverse_calls=!pole;extension.constant_multiply_calls=pole?0:12;
        extension.base_to_extension_calls=n+(pole?1:16);
    }
    require(v.at("base_core")==base.json()&&v.at("extension_scale")==scaling.json()
        &&v.at("source_guard")==source_guard.json()&&v.at("target_guard")==target_guard.json()
        &&v.at("generic_counts")==generic_branch.json()&&v.at("extension_core")==extension.json()
        &&counter(v.at("base_output_conversion_calls"))==boxing,"dispatch counter formula");
}

void validate_artifact(const J &value) {
    reject_floats(value);
    require(value.at("schema")=="p192-degree311-signed-extension-jet/v1","artifact schema");
    require(value.at("status")=="passed","artifact status");
    const std::string mode=value.at("mode").get<std::string>();
    const bool toy=mode=="--toy",p192=mode=="--p192",carrier=mode=="--carrier";
    require(toy||p192||carrier,"unsupported artifact mode");
    Keys root{"schema","mode","compiler","gmp_version","field_modulus","accounting","setup_boundary","scope",
        "source_hash_scope","timing_exclusions","source_sha256","checks","setup_duration","jet_setup","jet_setup_duration","qualification_duration",
        "qualification_boundary","opaque_qualification_work","arm_totals","status","total_duration","max_rss_kib"};
    Keys check_keys;
    if(toy) {
        root.insert({"points","point_count","finite_kernel_poles"});
        check_keys={"toy_field_irreducible","toy_known_normalized_map","complete_F49_point_count",
            "all_points_and_signed_direct_outputs_match","exactly_two_finite_kernel_poles","both_dispatch_arms_exercised",
            "off_curve_rejected","noncanonical_rejected"};
    } else {
        root.insert({"input_sha256","codomain"});
        check_keys={"fixed_P192_source","Fp5_irreducible","Fp2_irreducible","kernel_order_311","all_kernel_points_match",
            "kernel_Frobenius_6","all_descended_coefficients_match","codomain_coefficients_match","normalized_map",
            "exact_curve_polynomial_identity","negative_M_still_satisfies_equation","negative_M_normalization_rejected",
            "negative_M_constructor_rejected"};
        if(p192) {
            root.insert({"rational_fixtures","actual_R_6S","generator","translation_shift_reference","shift_translation_panel","infinity","derivative_control","extension_derivative_control"});
            check_keys.insert({"all_28_saved_signed_rational_fixtures_match","six_signed_translations_match",
                "mixed_y_offcurve_rejected","offcurve_base_x_rejected","noncanonical_base_x_rejected",
                "target_coefficient_mutation_rejected","full_curve_and_field_guards_retained","derivative_signed_reference_control_rejected",
                "extension_derivative_signed_reference_control_rejected","offcurve_extension_rejected","noncanonical_extension_rejected"});
        } else {
            root.insert({"carrier_points","source_scalar_points","target_map_points","target_scalar_points","controls","group_call_ledgers"});
            check_keys.insert({"mu_exact_order_five","source_companion_action_exact","target_companion_action_exact",
                "five_coordinate_map_scalar_square_exact","source_ten_signed_points_distinct","target_ten_signed_points_distinct",
                "oncurve_y_sign_mutation_rejected","matrix_last_sign_mutation_rejected","actual_R6_subgroup_rejected_by_computation"});
        }
    }
    exact_keys(value,root,"artifact");exact_keys(value.at("checks"),check_keys,"mandatory checks");
    for(const auto &name:check_keys)require(value.at("checks").at(name).is_boolean()
        &&value.at("checks").at(name).get<bool>(),"false/nonboolean check: "+name);
    const Z p(toy?"7":"6277101735386680763835789423207666416083908700390324961279");
    require(value.at("field_modulus")==p.get_str(),"field identity");
    const J current=metadata(mode);
    for(const auto &key:{"compiler","gmp_version","accounting","scope","source_hash_scope","timing_exclusions"})
        require(value.at(key)==current.at(key),std::string("metadata mismatch: ")+key);
    for(const auto &key:{"setup_boundary","qualification_boundary"})require(value.at(key).is_string()&&!value.at(key).get<std::string>().empty(),"boundary text required");
    hash_map(value.at("source_sha256"),{dispatch_source,build_source,quad311::bridge_source,quad311::replay_source,
        carrier_source,carrier_assessment,predecessor_source,guarded_predecessor_source,rust_jet_source,flint_jet_source,flint_runner_source});
    duration(value.at("qualification_duration"));duration(value.at("total_duration"));duration(value.at("jet_setup_duration"));
    (void)counter(value.at("max_rss_kib"));
    exact_keys(value.at("jet_setup"),{"degree_D","degree_map","sum_roots","base_negate_reduce_calls","integer_degree_formula_calls"},"jet setup");
    require(counter(value.at("jet_setup").at("degree_D"))==(toy?1:155)
        &&value.at("jet_setup").at("degree_map")== (toy?"3":"311")
        &&counter(value.at("jet_setup").at("base_negate_reduce_calls"))==1
        &&counter(value.at("jet_setup").at("integer_degree_formula_calls"))==1,"jet setup scope/counts");
    const Z sum_roots=quad311::signed_integer(value.at("jet_setup").at("sum_roots"));
    require(sum_roots>=0&&sum_roots<p,"jet root sum range");
    if(toy)require(sum_roots==0,"toy root sum");
    if(toy)duration(value.at("setup_duration"));
    else {
        exact_keys(value.at("setup_duration"),{"import","field_and_source_checks","kernel_and_map_reconstruction","coefficient_certificates_and_bridge","total"},"setup duration");
        for(auto it=value.at("setup_duration").begin();it!=value.at("setup_duration").end();++it)duration(it.value());
        Keys inputs{quad311::reference_path,quad311::polynomial_path,quad311::shift_path};
        if(carrier)inputs.insert({carrier_certificate,carrier_dimension});
        hash_map(value.at("input_sha256"),inputs);
        require(value.at("input_sha256").at(quad311::reference_path)=="d805fd0a3622d05bcb5a661f01fff412eefbf1a8d266b0680b6daac3438d1183"
            &&value.at("input_sha256").at(quad311::polynomial_path)=="b58aef592d824ad512826d7e0b79240869fad180bd16c4dd237f6d613d6f5b60"
            &&value.at("input_sha256").at(quad311::shift_path)==shift_sha,"legacy input pin mismatch");
        if(carrier)require(value.at("input_sha256").at(carrier_certificate)==certificate_sha
            &&value.at("input_sha256").at(carrier_dimension)==dimension_sha,"carrier input pin mismatch");
        exact_keys(value.at("codomain"),{"a","b"},"codomain");
        for(const auto &key:{"a","b"}){const Z c=quad311::signed_integer(value.at("codomain").at(key));require(c>=0&&c<p,"codomain range");}
        const J legacy_reference=J::parse(read_bytes(quad311::reference_path));
        for(const auto &key:{"a","b"})require(value.at("codomain").at(key)==legacy_reference.at("codomain").at(key).at(0),"pinned codomain coefficient");
        const J legacy_polynomial=J::parse(read_bytes(quad311::polynomial_path));
        const auto &d=legacy_polynomial.at("rational_certificate").at("D");array_size(d,156,"pinned D");
        require(sum_roots==Ring{p}.mod(-quad311::signed_integer(d.at(154))),"jet pinned root sum");
    }
    ArmTotals arms;std::set<std::string> identities;
    auto pair=[&](const J &row,const J &input) {evaluation_record(row.at("dispatch"),row.at("generic_reference"),input,p,toy,arms);};
    if(toy) {
        array_size(value.at("points"),48,"toy point roster");require(counter(value.at("point_count"))==48&&counter(value.at("finite_kernel_poles"))==2,"toy count scope");
        uint64_t poles=0;Field field{{p},P{1,0,1}};Curve curve{field,0,1};
        for(const auto &row:value.at("points")) {
            exact_keys(row,{"input","dispatch","negative","generic_reference","negative_generic_reference","direct_output","negative_direct_output","direct_reference_calls"},"toy row");
            const J &input=row.at("input");point_shape(input,p);
            require(identities.insert(input.dump()).second,"duplicate toy input");
            require(curve.on(quad311::parse_public_point(input,field)),"toy input off curve");
            pair(row,input);evaluation_record(row.at("negative"),row.at("negative_generic_reference"),negative_point(input,p),p,true,arms);
            require(row.at("negative").at("point")==negative_point(row.at("dispatch").at("point"),p),"toy signed output");
            require(row.at("direct_output")==row.at("dispatch").at("point")
                &&row.at("negative_direct_output")==row.at("negative").at("point"),"toy direct references");
            require(counter(row.at("direct_reference_calls"))==2,"toy direct reference calls");
            const bool pole=!input.is_null()&&input[0][0]=="0"&&input[0][1]=="0";
            require(row.at("dispatch").at("denominator_zero")==pole,"toy kernel classification");poles+=pole;
        }
        require(identities.count("null")==1&&poles==2,"complete toy poles/infinity");
    } else if(p192) {
        Field field{{p},P{1,0,1}};
        const J saved=J::parse(read_bytes(quad311::polynomial_path));
        const auto &fixtures=saved.at("qualification").at("fixtures");array_size(fixtures,28,"pinned rational fixtures");
        array_size(value.at("rational_fixtures"),28,"rational fixture roster");
        for(size_t i=0;i<28;++i) {
            const auto &row=value.at("rational_fixtures")[i];const auto &fixture=fixtures[i];
            exact_keys(row,{"public_fixture_scalar","sign","input","dispatch","generic_reference","frozen_base_reference","frozen_base_reference_calls"},"rational row");
            require(row.at("public_fixture_scalar")==fixture.at("public_fixture_scalar")&&row.at("sign")==fixture.at("sign"),"rational fixture identity");
            require(identities.insert(row.at("public_fixture_scalar").dump()+":"+row.at("sign").dump()).second,"duplicate rational fixture");
            const J input=json_point(quad311::parse_public_point(fixture.at("input"),Field{{p},P{p-8,p-1,0,0,0,1}}),field);
            const J expected=json_point(quad311::parse_public_point(fixture.at("output"),Field{{p},P{p-8,p-1,0,0,0,1}}),field);
            require(row.at("input")==input&&row.at("frozen_base_reference")==expected
                &&row.at("dispatch").at("point")==expected&&counter(row.at("frozen_base_reference_calls"))==1,"frozen rational reference");pair(row,input);
        }
        const J shift=quad311::exact_json(read_bytes(quad311::shift_path));
        const J r6=json_point(quad311::parse_public_point(shift.at("R_6S"),field),field);
        exact_keys(value.at("actual_R_6S"),{"positive","negative"},"signed R6 roster");
        for(const auto &sign:{"positive","negative"}) {
            const auto &row=value.at("actual_R_6S").at(sign);exact_keys(row,{"input","dispatch","generic_reference"},"R6 row");
            const J input=std::string(sign)=="positive"?r6:negative_point(r6,p);require(row.at("input")==input,"R6 input identity");pair(row,input);
        }
        for(const auto &name:{"generator","translation_shift_reference","infinity"})exact_keys(value.at(name),{"dispatch","generic_reference"},name);
        pair(value.at("generator"),json_point(standard_generator(),field));pair(value.at("translation_shift_reference"),r6);pair(value.at("infinity"),nullptr);
        array_size(value.at("shift_translation_panel"),6,"translation roster");const std::array<int,6> js{{-3,-1,0,1,2,5}};
        std::set<std::string> translation_inputs;
        for(size_t i=0;i<js.size();++i) {
            const auto &row=value.at("shift_translation_panel")[i];
            exact_keys(row,{"j","input","dispatch","generic_reference","negative","negative_generic_reference"},"translation row");
            require(row.at("j")==js[i],"translation identity");const J &input=row.at("input");pair(row,input);
            require(translation_inputs.insert(input.dump()).second,"duplicate translation input");
            evaluation_record(row.at("negative"),row.at("negative_generic_reference"),negative_point(input,p),p,false,arms);
            require(row.at("negative").at("point")==negative_point(row.at("dispatch").at("point"),p),"translation signed output");
            require(row.at("dispatch").at("arm")== (js[i]==0?"base_x":"extension_jet"),"translation branch");
            if(js[i]==0)require(input==r6,"zero translation input");
        }
        require(arms.base_x==35&&arms.extension_jet==10,"P192 exact call scope");
        for(bool extension_control:{false,true}) {
            const auto &control=value.at(extension_control?"extension_derivative_control":"derivative_control");
            const auto &main_row=extension_control?value.at("shift_translation_panel").at(3):value.at("actual_R_6S").at("positive");
            exact_keys(control,{"input","dispatch","generic_reference","candidate_calls","generic_reference_calls",
                "corruption","checks","opaque_qualification_calls"},"derivative control");
            require(control.at("input")==main_row.at("input")&&counter(control.at("candidate_calls"))==1
                &&counter(control.at("generic_reference_calls"))==1,"derivative control fixture/call scope");
            if(extension_control)require(main_row.at("j")==1&&main_row.at("dispatch").at("arm")=="extension_jet","extension control j=1 binding");
            else require(control.at("input")==r6,"base derivative control R6 binding");
            require(control.at("generic_reference")==main_row.at("generic_reference"),"derivative control binds main reference");
            J expected_wrong=main_row.at("dispatch");expected_wrong["point"]=negative_point(expected_wrong.at("point"),p);
            const std::string core_name=extension_control?"extension_core":"base_core";
            expected_wrong[core_name]["add_calls"]=counter(expected_wrong.at(core_name).at("add_calls"))+1;
            require(control.at("dispatch")==expected_wrong,"derivative control changes only signed image and one subtraction");
            require(control.at("corruption")== (extension_control
                ?"Replace the computed normalized derivative R' by -R' immediately before full-y multiplication; one extra counted extension subtraction."
                :"Replace the computed normalized derivative R' by -R' immediately before full-y scaling; one extra counted base subtraction."),"derivative corruption identity");
            ArmTotals control_arms;evaluation_record(control.at("dispatch"),control.at("generic_reference"),main_row.at("input"),p,false,control_arms,true);
            require(control_arms.base_x==uint64_t(!extension_control)&&control_arms.extension_jet==uint64_t(extension_control),"derivative control branch scope");
            const Keys control_checks{"still_on_target","exact_signed_reference_rejected","nontrivial_signed_negative","denominator_preserved"};
            exact_keys(control.at("checks"),control_checks,"derivative control checks");
            for(const auto &name:control_checks)require(control.at("checks").at(name).is_boolean()
                &&control.at("checks").at(name).get<bool>(),"derivative control check false");
            const J control_calls{{"target_membership",1},{"target_negation",1},{"rejected_exact_comparison",1}};
            require(control.at("opaque_qualification_calls")==control_calls,"derivative opaque control calls");
        }
    } else {
        array_size(value.at("carrier_points"),5,"carrier row roster");
        for(const auto &name:{"source_scalar_points","target_map_points","target_scalar_points"})array_size(value.at(name),5,name);
        const Z r("6277101735386680763835789423176059013767194773182842284081");
        const Z mu("4072180873419819102403428347769737935154921989474241554654");Z power=1;
        const Field field{{p},P{1,0,1}};
        require(value.at("source_scalar_points")[0]==json_point(standard_generator(),field),"carrier fixed generator");
        std::set<std::string> signed_inputs,signed_outputs;
        for(size_t i=0;i<5;++i) {
            const auto &row=value.at("carrier_points")[i];exact_keys(row,{"index","scalar","source","dispatch","generic_reference"},"carrier row");
            require(counter(row.at("index"))==i&&quad311::signed_integer(row.at("scalar"))==power,"carrier index/scalar identity");power=Ring{r}.mod(power*mu);
            const J &input=row.at("source");pair(row,input);const J &output=row.at("dispatch").at("point");
            require(!input.is_null()&&!output.is_null()&&row.at("dispatch").at("arm")=="base_x","finite base-x carrier");
            require(input==value.at("source_scalar_points")[i]&&output==value.at("target_map_points")[i]
                &&output==value.at("target_scalar_points")[i],"carrier source/codomain coordinates");
            require(signed_inputs.insert(input.dump()).second&&signed_inputs.insert(negative_point(input,p).dump()).second
                &&signed_outputs.insert(output.dump()).second&&signed_outputs.insert(negative_point(output,p).dump()).second,"carrier signed distinctness");
        }
        exact_keys(value.at("controls"),{"changed_y","wrong_matrix_last","r_times_R6"},"carrier controls");
        for(const auto &name:{"changed_y","wrong_matrix_last","r_times_R6"})point_shape(value.at("controls").at(name),p);
        require(value.at("controls").at("changed_y")==negative_point(value.at("target_map_points")[2],p)
            &&value.at("controls").at("changed_y")!=value.at("target_map_points")[2],"carrier ordinate control");
        require(value.at("controls").at("wrong_matrix_last")==negative_point(value.at("target_map_points")[4],p)
            &&value.at("controls").at("wrong_matrix_last")!=value.at("target_map_points")[4],"carrier matrix sign control");
        require(!value.at("controls").at("r_times_R6").is_null(),"R6 subgroup rejection retained");
        const Keys ledgers{"source_scalar_construction","target_scalar_construction","source_subgroup_guards","target_subgroup_guards",
            "source_matrix_action","target_matrix_action","signed_distinct_controls","mutation_controls","R6_subgroup_control"};
        exact_keys(value.at("group_call_ledgers"),ledgers,"group ledger roster");
        for(const auto &name:ledgers)counters(value.at("group_call_ledgers").at(name),
            {"scalar_multiplication_calls","group_add_calls","point_negation_calls","curve_membership_calls"},"group calls");
        require(arms.base_x==5&&arms.extension_jet==0,"carrier exact call scope");
    }
    counters(value.at("arm_totals"),{"base_x","extension_jet"},"arm totals");require(value.at("arm_totals")==arms.json(),"recomputed arm totals");
    const J &opaque=value.at("opaque_qualification_work");exact_keys(opaque,{"calls","internals"},"opaque work");
    require(opaque.at("internals").is_string()&&!opaque.at("internals").get<std::string>().empty(),"opaque internal boundary required");
    J expected_opaque;
    if(toy)expected_opaque={{"source_curve_census",2401},{"direct_velu_reference",96},{"source_negation",48},{"target_negation",48},{"rejected_dispatch_controls",2}};
    else if(p192)expected_opaque={{"frozen_base_reference",28},{"source_scalar_multiplication",6},{"target_scalar_multiplication",6},
        {"source_addition",6},{"target_addition",6},{"source_negation",7},{"target_negation",6},{"malformed_input_field_addition",2},
        {"negative_M_ring_scale",1},{"changed_target_ring_reduction",1},{"rejected_dispatch_controls",3},{"explicit_normalization_control",1},
        {"rejected_map_constructor_controls",2},{"source_nonsingular_control",1},{"target_nonsingular_control",1},{"field_irreducibility_control",1},
        {"rejected_extension_dispatch_controls",2},{"extension_offcurve_field_addition",1},{"extension_offcurve_base_to_extension",1},
        {"extension_noncanonical_integer_addition",1},{"extension_control_membership",1},{"extension_control_point_parse",1}};
    else expected_opaque={{"scalar_power_ring_multiply_reduce",4},{"scalar_order_ring_multiply_reduce",1}};
    require(opaque.at("calls")==expected_opaque,"opaque invocation roster/counts");
}

void compare_mode(const std::string &old_path,const std::string &new_path,J &out) {
    J old_value=strict_artifact(old_path,out),new_value=strict_artifact(new_path,out);
    validate_artifact(old_value);validate_artifact(new_value);
    require(old_value.at("mode")==new_value.at("mode"),"comparison mode mismatch");
    const J a=semantic_copy(old_value),b=semantic_copy(new_value);
    require(a==b,"semantic replay mismatch");
    out["compared_mode"]=old_value.at("mode");
    out["excluded_observations"]=J::array();for(const auto &key:observational_keys)out["excluded_observations"].push_back(key);
    checked(out,"strict_full_scope_semantic_match",true);
}

bool mutate_first_y(J &value,const Z &p) {
    if(value.is_object()) {
        auto it=value.find("point");
        if(it!=value.end()&&it->is_array()&&it->size()==2&&(*it)[1].is_array()&&!(*it)[1].empty()
                &&(*it)[1][0].is_string()) {
            Z y=quad311::signed_integer((*it)[1][0]);(*it)[1][0]=Ring{p}.mod(y+1).get_str();return true;
        }
        for(auto child=value.begin();child!=value.end();++child)if(mutate_first_y(child.value(),p))return true;
    } else if(value.is_array()) for(auto &child:value)if(mutate_first_y(child,p))return true;
    return false;
}

bool mutate_first_cost(J &value) {
    if(value.is_object()) {
        auto core=value.find("base_core");
        if(core!=value.end()&&core->is_object()&&core->contains("multiply_calls")) {
            (*core)["multiply_calls"]=core->at("multiply_calls").get<uint64_t>()+1;return true;
        }
        for(auto child=value.begin();child!=value.end();++child)if(mutate_first_cost(child.value()))return true;
    } else if(value.is_array()) for(auto &child:value)if(mutate_first_cost(child))return true;
    return false;
}

void mutate_artifact(const std::string &kind,J &value) {
    validate_artifact(value);const Z p(value.at("field_modulus").get<std::string>());
    if(kind=="y")require(mutate_first_y(value,p),"no finite output y for mutation");
    else if(kind=="cost")require(mutate_first_cost(value),"no cost for mutation");
    else if(kind=="check") {
        auto it=value.at("checks").begin();require(it!=value.at("checks").end(),"no check for mutation");it.value()=false;
    } else if(kind=="omitted-check") {
        value.at("checks").erase(value.at("checks").begin());
    } else if(kind=="omitted-hash") {
        value.at("source_sha256").erase(value.at("source_sha256").begin());
    } else if(kind=="duplicate") {
        require(value.at("mode")=="--toy","duplicate control requires toy");value.at("points")[1]=value.at("points")[0];
    } else if(kind=="missing-ledger") {
        require(value.at("mode")=="--toy","missing-ledger control requires toy");value.at("points")[0].erase("negative_generic_reference");
    } else if(kind=="extension-cost"||kind=="missing-extension-ledger") {
        require(value.at("mode")=="--p192","extension ledger control requires P192");
        auto &row=value.at("shift_translation_panel").at(3);
        require(row.at("j")==1&&row.at("dispatch").at("arm")=="extension_jet","extension mutation fixed j=1 row");
        if(kind=="extension-cost") {
            auto &core=row.at("dispatch").at("extension_core");core["multiply_calls"]=counter(core.at("multiply_calls"))+1;
        } else row.at("dispatch").erase("extension_core");
    } else if(kind=="removed") {
        const std::string mode=value.at("mode");
        if(mode=="--toy")value.at("points").erase(value.at("points").begin());
        else if(mode=="--p192")value.at("rational_fixtures").erase(value.at("rational_fixtures").begin());
        else if(mode=="--carrier")value.at("carrier_points").erase(value.at("carrier_points").begin());
        else require(false,"unsupported removal mode");
    } else require(false,"unknown mutation kind");
    reject_floats(value);
}

} // namespace extjet311

int main(int argc,char **argv) {
    using namespace extjet311;
    J out{{"schema","p192-degree311-signed-extension-jet/v1"},{"status","failed"}};
    std::unique_ptr<quad311::ExclusiveOutput> output;int code=0;bool preserve_mutant=false;
    quad311::Stamp total;
    try {
        require(argc>=2,"usage: dispatch --toy|--p192|--carrier OUT; --compare OLD NEW OUT; --mutate KIND IN OUT");
        const std::string mode=argv[1];
        const bool scientific=mode=="--toy"||mode=="--p192"||mode=="--carrier";
        require((scientific&&argc==3)||(mode=="--compare"&&argc==5)||(mode=="--mutate"&&argc==5),
                "invalid dispatch mode/arguments");
        const char *output_path=scientific?argv[2]:argv[4];
        output=std::make_unique<quad311::ExclusiveOutput>(output_path);
        if(mode=="--mutate") {
            J receipt=J::object();out=strict_artifact(argv[3],receipt);mutate_artifact(argv[2],out);preserve_mutant=true;
        } else {
            out=metadata(mode);
            if(mode=="--toy")toy_mode(out);
            else if(mode=="--p192")p192_mode(out);
            else if(mode=="--carrier")carrier_mode(out);
            else compare_mode(argv[2],argv[3],out);
            out["status"]="passed";
        }
    } catch(const std::exception &error) {
        if(!out.is_object())out=J::object();
        out["schema"]="p192-degree311-signed-extension-jet/v1";
        out["status"]="failed";out["error"]=error.what();
        std::cerr<<error.what()<<'\n';code=1;preserve_mutant=false;
    }
    try {
        if(!preserve_mutant) {
            out["total_duration"]=total.elapsed();rusage usage{};
            require(getrusage(RUSAGE_SELF,&usage)==0,"resource receipt");out["max_rss_kib"]=usage.ru_maxrss;
        }
        reject_floats(out);if(output)output->write_json(out);
    } catch(const std::exception &error) {std::cerr<<error.what()<<'\n';return 2;}
    return code;
}
