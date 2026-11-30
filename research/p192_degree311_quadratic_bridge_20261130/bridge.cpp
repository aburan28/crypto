// Public-fixture, variable-time coordinate compatibility and accounting only.
// The frozen base-field evaluator and its extension-input rejection stay intact.
#define main degree311_frozen_replay_unused_main
#include "../p192_fp5_velu_20261129/replay/replay.cpp"
#undef main
#include <array>
#include <cerrno>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <memory>
#include <time.h>
#include <unistd.h>

namespace quad311 {
const std::string reference_path = "research/p192_fp5_velu_20261129/runs/local-20261129T1954Z/result.json";
const std::string polynomial_path = "research/p192_fp5_velu_20261129/basefield/local-20261129-a/result.json";
const std::string shift_path = "research/cm-isogeny-attack-20261107/round54-p192/P192-shift.json";
const std::string replay_source = "research/p192_fp5_velu_20261129/replay/replay.cpp";
const std::string bridge_source = "research/p192_degree311_quadratic_bridge_20261130/bridge.cpp";

uint64_t cpu_ns() {
    timespec t{};
    require(clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t) == 0, "process CPU clock");
    return uint64_t(t.tv_sec) * 1000000000ULL + uint64_t(t.tv_nsec);
}
struct Stamp {
    uint64_t cpu = cpu_ns();
    std::chrono::steady_clock::time_point wall = std::chrono::steady_clock::now();
    J elapsed() const {
        return {{"process_cpu_ns", cpu_ns() - cpu},
                {"wall_ns", std::chrono::duration_cast<std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - wall).count()}};
    }
};
struct Counts {
    uint64_t extension_add = 0, extension_mul = 0, extension_inverse = 0;
    uint64_t horner_steps = 0, polynomial_evaluations = 0;
    uint64_t curve_checks = 0, canonical_point_checks = 0;
    uint64_t infinity_inputs = 0, denominator_zero_inputs = 0;
    J json() const {
        return {{"extension_add_calls", extension_add}, {"extension_mul_calls", extension_mul},
                {"extension_inverse_calls", extension_inverse}, {"horner_steps", horner_steps},
                {"polynomial_evaluations", polynomial_evaluations}, {"curve_checks", curve_checks},
                {"canonical_point_checks", canonical_point_checks}, {"infinity_inputs", infinity_inputs},
                {"denominator_zero_inputs", denominator_zero_inputs}};
    }
};
struct Evaluation {
    Point point;
    Counts counts;
    P denominator;
    bool denominator_zero = false;
};
bool canonical(const Field &f, const Point &q) {
    if (q.infinity) return q.x.empty() && q.y.empty();
    for (const P *a : {&q.x, &q.y}) {
        if (a->size() >= f.modulus.size() || (!a->empty() && a->back() == 0)) return false;
        for (const Z &v : *a) if (v < 0 || v >= f.r.p) return false;
    }
    return true;
}
bool rational(const Point &q) { return q.infinity || (q.x.size() <= 1 && q.y.size() <= 1); }
bool equation_identity(const Curve &source, const P &d, const P &n, const P &m,
                       const Z &target_a, const Z &target_b) {
    const auto &r = source.f.r;
    P d2 = r.mul(d,d), d4 = r.mul(d2,d2), d6 = r.mul(d4,d2);
    P left = r.mul(P{source.b,source.a,0,1},r.mul(m,m));
    P right = r.add(r.add(r.mul(r.mul(n,n),n),r.scale(r.mul(n,d4),target_a)),
                    r.scale(d6,target_b));
    return r.sub(left,right).empty();
}
bool normalized(const Ring &r, const P &d, const P &n, const P &m) {
    return m == r.sub(r.mul(r.derivative(n),d),r.scale(r.mul(n,r.derivative(d)),2));
}

// Coefficient validation and polynomial certificates are setup, never hidden in
// per-point counts. Those counts include both curve-equation guards. Every call
// uses the extension-capable Field API even when its operands happen to be in Fp.
struct RationalMap {
    const Curve &source;
    const P d, n, m;
    const Z target_a, target_b;
    RationalMap(const Curve &source, const P &d, const P &n, const P &m,
                const Z &target_a, const Z &target_b)
        : source(source), d(d), n(n), m(m), target_a(target_a), target_b(target_b) {
        for (const P *v : {&this->d,&this->n,&this->m}) {
            require(!v->empty() && v->back() != 0, "empty/noncanonical map polynomial");
            for (const Z &c : *v) require(c >= 0 && c < source.f.r.p, "map coefficient range");
        }
        require(target_a >= 0 && target_a < source.f.r.p && target_b >= 0 && target_b < source.f.r.p,
                "codomain coefficient range");
        require(source.nonsingular() && target_curve().nonsingular(), "singular map curve");
        require(this->d.back() == 1, "kernel polynomial must be monic");
        require(source.f.r.gcd(this->d,source.f.r.derivative(this->d)) == P{1}, "kernel not squarefree");
        require(source.f.r.gcd(this->d,this->n) == P{1}, "x-map cancellation");
        require(normalized(), "map normalization");
        require(equation_identity(), "map target polynomial identity");
    }
    RationalMap(const Curve &source, const Map &map)
        : RationalMap(source,map.d,map.n,map.m,map.target_a,map.target_b) {
        require(source.f.r.p == map.source.f.r.p && source.a == map.source.a && source.b == map.source.b,
                "map source mismatch");
    }
    Curve target_curve() const { return Curve{source.f,target_a,target_b}; }
    bool normalized() const { return quad311::normalized(source.f.r,d,n,m); }
    bool equation_identity() const { return quad311::equation_identity(source,d,n,m,target_a,target_b); }
    Evaluation evaluate(const Point &q) const {
        Evaluation result;
        auto &c = result.counts;
        const auto &f = source.f;
        auto add = [&](const P &a,const P &b) { ++c.extension_add; return f.add(a,b); };
        auto mul = [&](const P &a,const P &b) { ++c.extension_mul; return f.mul(a,b); };
        auto on = [&](const Point &p,const Z &a,const Z &b) {
            ++c.canonical_point_checks;
            require(canonical(f,p), "noncanonical map point");
            ++c.curve_checks;
            if (p.infinity) return true;
            return mul(p.y,p.y) == add(add(mul(mul(p.x,p.x),p.x),mul(f.scalar(a),p.x)),f.scalar(b));
        };
        require(on(q,source.a,source.b), "map input off source");
        if (q.infinity) {
            ++c.infinity_inputs;
            require(on(result.point,target_a,target_b), "infinity output guard");
            return result;
        }
        auto horner = [&](const P &coeff) {
            ++c.polynomial_evaluations;
            P v;
            for (auto i = coeff.rbegin(); i != coeff.rend(); ++i) {
                ++c.horner_steps;
                v = add(mul(v,q.x),f.scalar(*i));
            }
            return v;
        };
        result.denominator = horner(d);
        if (result.denominator.empty()) {
            result.denominator_zero = true;
            ++c.denominator_zero_inputs;
            require(on(result.point,target_a,target_b), "kernel infinity output guard");
            return result;
        }
        ++c.extension_inverse;
        P inv = f.inv(result.denominator), inv2 = mul(inv,inv), inv3 = mul(inv2,inv);
        P numerator_x = horner(n), numerator_y = horner(m);
        result.point = {false,mul(numerator_x,inv2),mul(mul(q.y,numerator_y),inv3)};
        require(on(result.point,target_a,target_b), "map output off target");
        return result;
    }
};

J encoded(const Evaluation &value, const Field &f) {
    return {{"point",json_point(value.point,f)}, {"denominator",json_poly(value.denominator)},
            {"denominator_zero",value.denominator_zero}, {"operations",value.counts.json()}};
}
Evaluation recorded_eval(const RationalMap &map, const Point &input, J &row) {
    Stamp start;
    Evaluation value = map.evaluate(input);
    J duration = start.elapsed();
    row = encoded(value,map.source.f);
    row["input"] = json_point(input,map.source.f);
    row["evaluation_duration"] = duration;
    return value;
}
void check(J &out, const std::string &name, bool ok) {
    out["checks"][name] = ok;
    require(ok,name);
}
std::string read_hashed(const std::string &path, J &out, const std::string &expected = "") {
    std::string bytes = read_bytes(path), hash = sha256(bytes);
    out["input_sha256"][path] = hash;
    require(expected.empty() || hash == expected, "frozen input hash mismatch: " + path);
    return bytes;
}
// Historical fixtures contain bare integer tokens larger than 64 bits. Quote
// their exact lexemes before JSON parsing. No arithmetic or floating conversion.
J exact_json(const std::string &bytes) {
    std::string result;
    bool quoted = false, escape = false;
    for (size_t i = 0; i < bytes.size();) {
        char c = bytes[i];
        if (quoted) {
            result += c; ++i;
            if (escape) escape = false;
            else if (c == '\\') escape = true;
            else if (c == '"') quoted = false;
        } else if (c == '"') { result += c; ++i; quoted = true; }
        else if (c == '-' || std::isdigit(static_cast<unsigned char>(c))) {
            size_t first = i;
            if (c == '-') ++i;
            size_t digits = i;
            while (i < bytes.size() && std::isdigit(static_cast<unsigned char>(bytes[i]))) ++i;
            require(i > digits && (i == bytes.size() || (bytes[i] != '.' && bytes[i] != 'e' && bytes[i] != 'E')),
                    "noninteger JSON number");
            result += '"'; result += bytes.substr(first,i-first); result += '"';
        } else { result += c; ++i; }
    }
    return J::parse(result);
}
Z signed_integer(const J &v) {
    require(v.is_string(), "exact integer string required");
    std::string s = v.get<std::string>();
    size_t first = !s.empty() && s[0] == '-' ? 1 : 0;
    require(s.size() > first && s.size() < 100 && (s.size() == first+1 || s[first] != '0') && s != "-0",
            "noncanonical signed integer");
    require(std::all_of(s.begin()+first,s.end(),[](char c){return c >= '0' && c <= '9';}), "invalid signed integer");
    return Z(s);
}
Point parse_public_point(const J &v, const Field &f) {
    if (v.is_null()) return {};
    require(v.is_array() && v.size() == 2, "public point shape");
    auto coord = [&](const J &value) {
        if (!value.is_array()) return f.scalar(decimal(value,f.r.p));
        require(value.size() < f.modulus.size(), "public coordinate degree");
        P result;
        for (const auto &x : value) result.push_back(decimal(x,f.r.p));
        trim(result); // Fixed-width historical arrays explicitly pad with zero.
        return result;
    };
    Point result{false,coord(v[0]),coord(v[1])};
    require(canonical(f,result), "public point canonicalization");
    return result;
}

// Member order owns every field/curve referenced by reconstructed and bridge maps.
struct P192Setup {
    const Z p, r, b;
    Field fp5, fp2;
    Curve source5, source2;
    J reference, saved;
    std::unique_ptr<Map> reconstructed;
    std::unique_ptr<RationalMap> quadratic;
    explicit P192Setup(J &out, const std::string &reference_file = reference_path,
                       const std::string &polynomial_file = polynomial_path)
        : p("6277101735386680763835789423207666416083908700390324961279"),
          r("6277101735386680763835789423176059013767194773182842284081"),
          b("2455155546008943817740293915197451784769108058161191238065"),
          fp5{{p},P{p-8,p-1,0,0,0,1}}, fp2{{p},P{1,0,1}},
          source5{fp5,p-3,b}, source2{fp2,p-3,b} {
        Stamp total, importing;
        reference = J::parse(read_hashed(reference_file,out,"d805fd0a3622d05bcb5a661f01fff412eefbf1a8d266b0680b6daac3438d1183"));
        saved = J::parse(read_hashed(polynomial_file,out,"b58aef592d824ad512826d7e0b79240869fad180bd16c4dd237f6d613d6f5b60"));
        out["setup_duration"]["import"] = importing.elapsed();
        Stamp fields;
        check(out,"fixed_P192_source",reference.at("p") == p.get_str() && reference.at("r") == r.get_str()
              && fp5.base(poly(reference.at("source").at("a"),p,5)) == source5.a
              && fp5.base(poly(reference.at("source").at("b"),p,5)) == source5.b);
        check(out,"Fp5_irreducible",fp5.irreducible_prime_degree());
        check(out,"Fp2_irreducible",fp2.irreducible_prime_degree());
        out["setup_duration"]["field_and_source_checks"] = fields.elapsed();
        Stamp construction;
        Point kernel = point(reference.at("kernel").at("generator"),fp5);
        reconstructed = std::make_unique<Map>(source5,kernel,311);
        check(out,"kernel_order_311",reconstructed->kernel.size() == 310);
        const auto &stored_kernel = reference.at("kernel").at("points");
        require(stored_kernel.size() == 310, "frozen kernel count");
        for (size_t i=0; i<310; ++i) require(reconstructed->kernel[i] == point(stored_kernel[i],fp5), "kernel reconstruction");
        check(out,"all_kernel_points_match",true);
        Point frobenius{false,fp5.power(kernel.x,p),fp5.power(kernel.y,p)};
        check(out,"kernel_Frobenius_6",frobenius == source5.times(kernel,6));
        out["setup_duration"]["kernel_and_map_reconstruction"] = construction.elapsed();
        Stamp certificates;
        const auto &cert = saved.at("rational_certificate");
        P d = poly(cert.at("D"),p,156), n = poly(cert.at("N"),p,312), m = poly(cert.at("M"),p,466);
        check(out,"all_descended_coefficients_match",d == reconstructed->d && n == reconstructed->n && m == reconstructed->m);
        check(out,"codomain_coefficients_match",reconstructed->target_a == fp5.base(poly(reference.at("codomain").at("a"),p,5))
              && reconstructed->target_b == fp5.base(poly(reference.at("codomain").at("b"),p,5)));
        quadratic = std::make_unique<RationalMap>(source2,*reconstructed);
        check(out,"normalized_map",quadratic->normalized());
        check(out,"exact_curve_polynomial_identity",quadratic->equation_identity());
        P negative_m = fp2.r.scale(m,-1);
        check(out,"negative_M_still_satisfies_equation",equation_identity(source2,d,n,negative_m,reconstructed->target_a,reconstructed->target_b));
        check(out,"negative_M_normalization_rejected",!normalized(fp2.r,d,n,negative_m));
        check(out,"negative_M_constructor_rejected",rejects([&] {
            RationalMap bad(source2,d,n,negative_m,reconstructed->target_a,reconstructed->target_b);
        }));
        out["codomain"] = {{"a",reconstructed->target_a.get_str()},{"b",reconstructed->target_b.get_str()}};
        out["setup_duration"]["coefficient_certificates_and_bridge"] = certificates.elapsed();
        out["setup_duration"]["total"] = total.elapsed();
        out["setup_boundary"] = "Reconstructs the full Fp5 kernel and normalized map from the frozen supplied kernel generator; includes descent, certificate matching and Fp2 bridge setup. Kernel discovery is not performed. Setup uses shared uninstrumented replay arithmetic; times are single observations, not performance comparisons.";
    }
    const RationalMap &bridge() const { return *quadratic; }
    P192Setup(const P192Setup&) = delete;
    P192Setup& operator=(const P192Setup&) = delete;
};

void toy_qualification(bool development, J &out) {
    Stamp setup;
    Field f{{Z(7)},P{1,0,1}};
    Curve source{f,0,1};
    check(out,"toy_field_irreducible",f.irreducible_prime_degree());
    Point kernel{false,{},P{1}};
    Map direct_map(source,kernel,3);
    RationalMap map(source,direct_map);
    check(out,"toy_known_map",map.d == P{0,1} && map.n == P{4,0,0,1} && map.m == P{6,0,0,1});
    P negative_m = f.r.scale(map.m,-1);
    check(out,"toy_negative_M_satisfies_equation",equation_identity(source,map.d,map.n,negative_m,map.target_a,map.target_b));
    check(out,"toy_negative_M_normalization_rejected",!normalized(f.r,map.d,map.n,negative_m));
    check(out,"toy_negative_M_constructor_rejected",rejects([&] { RationalMap bad(source,map.d,map.n,negative_m,map.target_a,map.target_b); }));
    out["setup_duration"] = setup.elapsed();
    Stamp qualification;
    std::vector<Point> points;
    if (development) {
        points = {Point{},kernel,Point{false,P{2},P{3}},Point{false,P{0,1},P{3,1}}};
        out["scope"] = "Bounded development: four fixed F7^2 points only, plus their signed checks; no complete enumeration and no P192 call.";
    } else {
        points.push_back({});
        for (unsigned x0=0;x0<7;++x0) for (unsigned x1=0;x1<7;++x1)
            for (unsigned y0=0;y0<7;++y0) for (unsigned y1=0;y1<7;++y1) {
                P x{Z(x0),Z(x1)},y{Z(y0),Z(y1)};trim(x);trim(y);
                Point q{false,x,y};if(source.on(q))points.push_back(q);
            }
        check(out,"complete_F49_point_count",points.size() == 48);
        out["scope"] = "Complete F7^2 source curve: all 2401 affine coordinate pairs enumerated, every point including infinity and both kernel poles checked against direct Velu, with signed outputs.";
    }
    out["points"] = J::array();
    unsigned poles=0, extension_points=0;
    for (const Point &q : points) {
        require(source.on(q), "toy fixture off curve");
        J row;Evaluation value=recorded_eval(map,q,row);
        require(value.point == direct_map.direct(q), "toy direct Velu mismatch");
        Point negative=source.neg(q);J negative_row;Evaluation neg=recorded_eval(map,negative,negative_row);
        require(neg.point == map.target_curve().neg(value.point) && neg.point == direct_map.direct(negative), "toy signed output mismatch");
        bool kernel_point=std::find(direct_map.kernel.begin(),direct_map.kernel.end(),q)!=direct_map.kernel.end();
        require(value.denominator_zero == kernel_point, "toy pole classification");
        poles += value.denominator_zero;extension_points += !rational(q);
        row["negative"] = negative_row;out["points"].push_back(row);
    }
    check(out,"toy_direct_and_signed_outputs_match",true);
    check(out,"toy_nonrational_inputs_exercised",extension_points>0);
    if (!development) check(out,"exactly_two_finite_kernel_poles",poles==2);
    Point off{false,{}, {}};
    check(out,"off_curve_rejected",rejects([&] { map.evaluate(off); }));
    Point noncanonical{false,P{7},P{1}};
    check(out,"noncanonical_rejected",rejects([&] { map.evaluate(noncanonical); }));
    Point extension{false,P{0,1},P{3,1}};
    check(out,"frozen_base_only_API_rejects_valid_Fp2_point",source.on(extension)
          && rejects([&] { direct_map.evaluate(extension); }));
    out["point_count"] = points.size();out["finite_kernel_poles"] = poles;
    out["qualification_duration"] = qualification.elapsed();
}

void p192_qualification(J &out) {
    P192Setup setup(out);
    const auto &map=setup.bridge();const auto &f=setup.fp2;const auto &source=setup.source2;
    Stamp qualification;
    const auto &fixtures=setup.saved.at("qualification").at("fixtures");
    require(fixtures.size()==28,"saved rational fixture count");
    std::set<std::pair<unsigned,int>> fixture_labels;
    out["rational_fixtures"] = J::array();
    const Point g{false,P{Z("602046282375688656758213480587526111916698976636884684818")},
                         P{Z("174050332293622031404857552280219410364023488927386650641")}};
    for (const auto &fixture:fixtures) {
        unsigned scalar=fixture.at("public_fixture_scalar").get<unsigned>();int sign=fixture.at("sign").get<int>();
        require((sign==1||sign==-1)&&fixture_labels.emplace(scalar,sign).second,"saved fixture uniqueness/sign");
        Point q=point(fixture.at("input"),setup.fp5),expected=point(fixture.at("output"),setup.fp5);
        require(rational(q)&&rational(expected)&&q==source.times(g,Z(scalar)*sign),"saved rational fixture reconstruction");
        J row;Evaluation image=recorded_eval(map,q,row);
        require(!image.denominator_zero && image.point==expected && image.point==setup.reconstructed->evaluate(q),"saved signed output mismatch");
        row["public_fixture_scalar_outside_solver"] = scalar;row["sign"] = sign;
        out["rational_fixtures"].push_back(row);
    }
    check(out,"all_28_saved_signed_outputs_match",fixture_labels.size()==28);
    J shift=exact_json(read_hashed(shift_path,out));
    require(signed_integer(shift.at("p"))==setup.p && signed_integer(shift.at("r"))==setup.r
            && signed_integer(shift.at("a"))==source.a && signed_integer(shift.at("b"))==source.b,
            "shift source identity");
    Point p=parse_public_point(shift.at("R_6S"),f);
    check(out,"source_shift_is_not_two_torsion",!p.infinity && !p.y.empty() && !source.times(p,2).infinity);
    check(out,"source_shift_twice_nonrational",!rational(source.times(p,2)));
    J grow,prow;
    Evaluation gi=recorded_eval(map,g,grow),pi=recorded_eval(map,p,prow);
    out["generator"] = grow;out["actual_R_6S"] = prow;
    Curve target=map.target_curve();
    check(out,"generator_and_shift_denominators_nonzero",!gi.denominator_zero&&!pi.denominator_zero&&!gi.point.infinity&&!pi.point.infinity);
    check(out,"source_generator_order",source.on(g)&&source.times(g,setup.r).infinity);
    check(out,"target_generator_order",target.times(gi.point,setup.r).infinity&&!gi.point.infinity);
    check(out,"target_shift_twice_nonrational",!rational(target.times(pi.point,2)));
    out["shift_translation_panel"] = J::array();
    for (int j : {-3,-1,0,1,2,5}) {
        Point q=source.add(p,source.times(g,j));J row;Evaluation value=recorded_eval(map,q,row);
        require(!value.denominator_zero&&!value.point.infinity,"shift panel denominator/pole");
        require(value.point==target.add(pi.point,target.times(gi.point,j)),"quadratic shift translation mismatch");
        J negative;Evaluation neg=recorded_eval(map,source.neg(q),negative);
        require(!neg.denominator_zero&&neg.point==target.neg(value.point),"quadratic panel sign mismatch");
        row["public_translation_j"] = j;row["negative"] = negative;out["shift_translation_panel"].push_back(row);
    }
    check(out,"all_signed_shift_translations_match",true);
    check(out,"infinity_preserved",map.evaluate({}).point.infinity);
    Point kernel=point(setup.reference.at("kernel").at("generator"),setup.fp5);
    check(out,"frozen_base_only_API_rejects_valid_Fp5_kernel",rejects([&] { setup.reconstructed->evaluate(kernel); }));
    out["qualification_duration"] = qualification.elapsed();
    out["qualification_boundary"] = "Saved rational outputs, actual R_6S and signed translations over Fp2. Shared GMP field/group primitives; polynomial normalization and curve identities are certificates, not a separate arithmetic implementation. No direct Fp10 evaluation or scalar extraction is performed.";
}

// Returns only the exact Round72 public input schema. No fixture k is accepted
// or copied. Receipts, setup costs and coordinate outputs belong in a sidecar.
J transport(const std::string &input_file, J &out) {
    Stamp importing;
    J input=exact_json(read_hashed(input_file,out));
    const std::set<std::string> allowed{"p","D","a","b","r","G","Q","P","U","alpha","beta","coverage","width"};
    require(input.is_object()&&input.size()==allowed.size(),"transport exact public input schema required");
    for (auto it=input.begin();it!=input.end();++it) require(allowed.count(it.key())==1,"unexpected/private transport field");
    out["transport_input_import_duration"] = importing.elapsed();
    P192Setup setup(out);
    Stamp guard_start;
    require(signed_integer(input.at("p"))==setup.p && signed_integer(input.at("r"))==setup.r
            && decimal(input.at("a"),setup.p)==setup.source2.a && decimal(input.at("b"),setup.p)==setup.source2.b,
            "transport requires standard source P192");
    Z D=decimal(input.at("D"),setup.p),coverage=signed_integer(input.at("coverage")),width=signed_integer(input.at("width"));
    require(D>0 && coverage>0 && coverage<=4096 && width>0 && width<=64
            && coverage<=setup.r && 2*width<setup.r,"transport quadratic/layout limits");
    Field f{{setup.p},P{setup.p-D,0,1}};require(f.irreducible_prime_degree(),"transport reducible quadratic");
    Curve source{f,setup.source2.a,setup.source2.b};
    RationalMap map(source,*setup.reconstructed);Curve target=map.target_curve();
    Point g=parse_public_point(input.at("G"),f),q=parse_public_point(input.at("Q"),f),
          p=parse_public_point(input.at("P"),f),u=parse_public_point(input.at("U"),f);
    Z alpha=signed_integer(input.at("alpha")),beta=signed_integer(input.at("beta"));
    require(!g.infinity&&rational(g)&&rational(q)&&rational(u),"transport rational subgroup inputs");
    for (const Point *v:{&g,&q,&p,&u}) require(source.on(*v),"transport point off source");
    require(source.times(g,setup.r).infinity&&source.times(q,setup.r).infinity,"transport subgroup check");
    require(!rational(source.times(p,2)),"transport source 2P rational");
    Ring scalars{setup.r};
    require(source.add(source.times(g,scalars.mod(alpha)),source.times(q,scalars.mod(beta)))==u,"transport public labels");
    out["transport_guards_and_field_setup_duration"] = guard_start.elapsed();
    Stamp conversion;
    J output=input;out["transport_points"]=J::object();
    std::array<Point,4> before{g,q,p,u},after;
    const std::array<std::string,4> names{"G","Q","P","U"};
    for (size_t i=0;i<before.size();++i) {
        J row;Evaluation value=recorded_eval(map,before[i],row);
        require(!value.denominator_zero,"finite Fp2 input unexpectedly in 311 kernel");
        require(before[i].infinity==value.point.infinity,"transport unexpected infinity");
        after[i]=value.point;output[names[i]]=json_point(value.point,f);out["transport_points"][names[i]]=row;
    }
    output["a"]=map.target_a.get_str();output["b"]=map.target_b.get_str();
    out["transport_coordinate_conversion_duration"] = conversion.elapsed();
    Stamp target_guards;
    require(!after[0].infinity&&rational(after[0])&&rational(after[1])&&rational(after[3]),"transport output rational subgroup");
    require(target.times(after[0],setup.r).infinity&&target.times(after[1],setup.r).infinity,"transport target subgroup");
    require(!rational(target.times(after[2],2)),"transport target 2P rational");
    require(target.add(target.times(after[0],scalars.mod(alpha)),target.times(after[1],scalars.mod(beta)))==after[3],"transport target public labels");
    out["transport_target_verification_duration"] = target_guards.elapsed();
    check(out,"all_public_labels_and_layout_preserved",output.at("alpha")==input.at("alpha")&&output.at("beta")==input.at("beta")
          &&output.at("r")==input.at("r")&&output.at("coverage")==input.at("coverage")&&output.at("width")==input.at("width"));
    out["transport_boundary"] = "Four separately counted full-point calls (including duplicate public points); source/destination subgroup, shift and public-label verification timed separately. Reusable full map setup charged separately. Output is public Round72 input only; no generating scalar or solver result is accepted or emitted.";
    return output;
}

class ExclusiveOutput {
    int fd;
public:
    explicit ExclusiveOutput(const std::string &path) : fd(::open(path.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600)) {
        require(fd>=0,"cannot exclusively create output "+path+": "+std::strerror(errno));
    }
    ~ExclusiveOutput() { if(fd>=0)::close(fd); }
    ExclusiveOutput(const ExclusiveOutput&)=delete;
    void write_json(const J &value) {
        std::string bytes=value.dump(2)+"\n";size_t offset=0;
        while(offset<bytes.size()) {
            ssize_t n=::write(fd,bytes.data()+offset,bytes.size()-offset);
            if(n<0&&errno==EINTR)continue;
            require(n>0,"output write failure");offset+=size_t(n);
        }
        require(::fsync(fd)==0,"output sync failure");
    }
};
J metadata(const std::string &mode) {
    J out{{"schema","p192-degree311-quadratic-bridge/v1"},{"mode",mode},{"compiler",__VERSION__},{"gmp_version",gmp_version},
          {"accounting","Extension-capable Field call counts include Horner and both curve-equation guards, even for base-field operands. Inversion internals, reductions, allocations and comparisons are opaque; counts are not equivalent CPU units. Evaluation durations exclude JSON encoding. Setup and qualification durations are separate single observations, not speed measurements."},
          {"scope","Coordinate compatibility and endpoint accounting only; no CM extraction, orbit quotient, class closure or timing advantage claim."},
          {"source_hash_scope","Runtime source bytes; external build and pre-call manifests must bind the executable to these sources."}};
    out["source_sha256"][bridge_source]=sha256(read_bytes(bridge_source));
    std::string replay=read_bytes(replay_source);
    require(sha256(replay)=="f25065903f7cf3ade39ee91d4048418eae2ea45c3087a4905ff0428a1e03f80d","frozen replay source changed");
    out["source_sha256"][replay_source]=sha256(replay);
    return out;
}
} // namespace quad311

#ifndef QUAD311_NO_MAIN
int main(int argc,char **argv) {
    using namespace quad311;
    J out{{"schema","p192-degree311-quadratic-bridge/v1"},{"status","failed"}};
    std::unique_ptr<ExclusiveOutput> output,receipt;
    bool transporting=false;int code=0;
    Stamp total;
    try {
        require(argc>=2,"usage: bridge --dev|--toy|--p192 OUT.json; bridge --transport INPUT.json OUT.json");
        std::string mode=argv[1];transporting=mode=="--transport";
        require((transporting&&argc==4)||(!transporting&&argc==3&&(mode=="--dev"||mode=="--toy"||mode=="--p192")),"invalid bridge mode/arguments");
        output=std::make_unique<ExclusiveOutput>(argv[transporting?3:2]);
        if(transporting)receipt=std::make_unique<ExclusiveOutput>(std::string(argv[3])+".receipt.json");
        out=metadata(mode);
        if(mode=="--dev")toy_qualification(true,out);
        else if(mode=="--toy")toy_qualification(false,out);
        else if(mode=="--p192")p192_qualification(out);
        else {
            J public_input=transport(argv[2],out);
            out["transport_output_sha256"]=sha256(public_input.dump(2)+"\n");
            output->write_json(public_input);
        }
        out["status"]="passed";
    } catch(const std::exception &error) {
        out["status"]="failed";out["error"]=error.what();std::cerr<<error.what()<<'\n';code=1;
    }
    try {
        out["total_duration"]=total.elapsed();rusage usage{};
        require(getrusage(RUSAGE_SELF,&usage)==0,"resource receipt");out["max_rss_kib"]=usage.ru_maxrss;
        if(transporting) { if(receipt)receipt->write_json(out); }
        else if(output)output->write_json(out);
    } catch(const std::exception &error) {std::cerr<<error.what()<<'\n';return 2;}
    return code;
}
#endif
