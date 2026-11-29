// Separate GMP implementation for replay; no producer arithmetic is linked.
// Variable-time public-fixture research code, not a production cryptographic API.
#include <gmpxx.h>
#include <nlohmann/json.hpp>
#include <openssl/evp.h>
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <sys/resource.h>
#include <vector>

using Z = mpz_class;
using P = std::vector<Z>; // constant coefficient first; empty denotes zero
using J = nlohmann::json;

void require(bool ok, const std::string &message) {
    if (!ok) throw std::runtime_error(message);
}
void trim(P &v) { while (!v.empty() && v.back() == 0) v.pop_back(); }

struct Ring {
    Z p;
    Z mod(Z x) const { mpz_mod(x.get_mpz_t(), x.get_mpz_t(), p.get_mpz_t()); return x; }
    Z inv(const Z &x) const {
        Z r;
        require(mpz_invert(r.get_mpz_t(), x.get_mpz_t(), p.get_mpz_t()) != 0, "nonunit base inverse");
        return r;
    }
    P add(P a, const P &b) const {
        a.resize(std::max(a.size(), b.size()));
        for (size_t i=0; i<b.size(); ++i) a[i] = mod(a[i]+b[i]);
        trim(a); return a;
    }
    P scale(P a, const Z &b) const {
        for (auto &x:a) x=mod(x*b);
        trim(a); return a;
    }
    P sub(const P &a, const P &b) const { return add(a,scale(b,-1)); }
    P mul(const P &a, const P &b) const {
        if (a.empty() || b.empty()) return {};
        P c(a.size()+b.size()-1);
        for (size_t i=0;i<a.size();++i)
            for (size_t j=0;j<b.size();++j) c[i+j] += a[i]*b[j];
        for (auto &x:c) x=mod(x);
        trim(c); return c;
    }
    std::pair<P,P> divrem(P a, const P &b) const {
        require(!b.empty(), "zero polynomial divisor");
        P q(a.size()>=b.size()?a.size()-b.size()+1:0);
        const Z bi=inv(b.back());
        while (!a.empty() && a.size()>=b.size()) {
            size_t d=a.size()-b.size(); Z c=mod(a.back()*bi); q[d]=c;
            for (size_t i=0;i<b.size();++i) a[i+d]=mod(a[i+d]-c*b[i]);
            trim(a);
        }
        trim(q); return {q,a};
    }
    P rem(const P &a, const P &b) const { return divrem(a,b).second; }
    P gcd(P a, P b) const {
        while (!b.empty()) { P r=rem(a,b); a=b; b=r; }
        return a.empty()?a:scale(a,inv(a.back()));
    }
    P derivative(const P &a) const {
        P b(a.empty()?0:a.size()-1);
        for (size_t i=1;i<a.size();++i) b[i-1]=mod(a[i]*Z(static_cast<unsigned long>(i)));
        trim(b); return b;
    }
    Z eval(const P &a, const Z &x) const {
        Z v=0; for (auto i=a.rbegin();i!=a.rend();++i) v=mod(v*x+*i); return v;
    }
};

struct Field {
    Ring r;
    P modulus;
    P scalar(const Z &x) const { Z v=r.mod(x); return v==0?P{}:P{v}; }
    P add(const P &a,const P &b) const { return r.add(a,b); }
    P sub(const P &a,const P &b) const { return r.sub(a,b); }
    P mul(const P &a,const P &b) const { return r.rem(r.mul(a,b),modulus); }
    P scale(const P &a,const Z &b) const { return r.scale(a,b); }
    P inv(const P &a) const {
        P x=modulus,y=a,s{},t{1};
        while (!y.empty()) {
            auto [q,rem]=r.divrem(x,y);
            P u=r.rem(r.sub(s,r.mul(q,t)),modulus);
            x=y; y=rem; s=t; t=u;
        }
        require(x.size()==1, "nonunit extension inverse");
        return r.rem(r.scale(s,r.inv(x[0])),modulus);
    }
    P power(P a,Z n) const {
        P b{1};
        while (n>0) { if (mpz_odd_p(n.get_mpz_t())) b=mul(b,a); n>>=1; if(n>0) a=mul(a,a); }
        return b;
    }
    bool irreducible_prime_degree() const {
        size_t degree=modulus.size()-1;
        require(degree==2 || degree==5, "unsupported irreducibility degree");
        P x{0,1},xp=power(x,r.p);
        if (r.gcd(r.sub(xp,x),modulus)!=P{1}) return false;
        for (size_t i=1;i<degree;++i) xp=power(xp,r.p);
        return xp==x;
    }
    Z base(const P &a) const { require(a.size()<=1,"extension value is not base field"); return a.empty()?Z(0):a[0]; }
};

struct Point {
    bool infinity=true;
    P x,y;
    bool operator==(const Point &q) const {
        return infinity==q.infinity && (infinity || (x==q.x && y==q.y));
    }
};
struct Curve {
    const Field &f;
    Z a,b;
    bool on(const Point &q) const {
        return q.infinity || f.mul(q.y,q.y)==f.add(f.add(f.mul(f.mul(q.x,q.x),q.x),f.scale(q.x,a)),f.scalar(b));
    }
    Point neg(Point q) const { if (!q.infinity) q.y=f.scale(q.y,-1); return q; }
    Point add(const Point &u,const Point &v) const {
        if(u.infinity) return v;
        if(v.infinity) return u;
        P slope;
        if(u.x==v.x) {
            if(f.add(u.y,v.y).empty()) return {};
            require(u.y==v.y,"invalid equal-x pair");
            slope=f.mul(f.add(f.scale(f.mul(u.x,u.x),3),f.scalar(a)),f.inv(f.scale(u.y,2)));
        } else slope=f.mul(f.sub(v.y,u.y),f.inv(f.sub(v.x,u.x)));
        P x=f.sub(f.sub(f.mul(slope,slope),u.x),v.x);
        return {false,x,f.sub(f.mul(slope,f.sub(u.x,x)),u.y)};
    }
    Point times(Point q,Z n) const {
        if(n<0) {q=neg(q);n=-n;}
        Point v;
        while(n>0) {if(mpz_odd_p(n.get_mpz_t())) v=add(v,q);n>>=1;if(n>0) q=add(q,q);}
        return v;
    }
    bool nonsingular() const { return f.r.mod(4*a*a*a+27*b*b)!=0; }
};

Z decimal(const J &v,const Z &p) {
    require(v.is_string(),"coefficient must be a decimal string");
    std::string s=v.get<std::string>();
    require(!s.empty() && s.size()<100 && (s.size()==1 || s[0]!='0'),"noncanonical decimal string");
    require(std::all_of(s.begin(),s.end(),[](char c){return c>='0' && c<='9';}),"invalid decimal digit");
    Z x(s); require(x<p,"coefficient outside canonical field range"); return x;
}
P poly(const J &v,const Z &p,size_t size) {
    require(v.is_array() && v.size()==size,"coefficient array length");
    P a; for(const auto &x:v) a.push_back(decimal(x,p)); trim(a);return a;
}
Point point(const J &v,const Field &f) {
    if(v.is_null()) return {};
    require(v.is_array() && v.size()==2,"point shape");
    return {false,poly(v[0],f.r.p,f.modulus.size()-1),poly(v[1],f.r.p,f.modulus.size()-1)};
}
J json_poly(const P &a) {J out=J::array();for(const auto &x:a)out.push_back(x.get_str());return out;}
J json_point(const Point &q,const Field &f) {
    if(q.infinity)return nullptr;
    P x=q.x,y=q.y;x.resize(f.modulus.size()-1);y.resize(f.modulus.size()-1);
    return J::array({json_poly(x),json_poly(y)});
}

struct Map {
    const Curve &source;
    Z target_a,target_b;
    P d,n,m;
    std::vector<Point> kernel;
    Map(const Curve &e,const Point &k,unsigned degree):source(e) {
        const auto &f=e.f;const auto &r=f.r;
        require(degree>=3 && degree%2==1,"odd degree required");
        require(e.on(k) && !k.infinity,"invalid kernel generator");
        Point q=k;P t,w;
        for(unsigned i=1;i<degree;++i) {
            require(!q.infinity && e.on(q),"kernel point/order failure");
            require(std::find(kernel.begin(),kernel.end(),q)==kernel.end(),"duplicate kernel point");
            kernel.push_back(q);
            P u2=f.mul(q.x,q.x),u3=f.mul(u2,q.x);
            t=f.add(t,f.add(f.scale(u2,3),f.scalar(e.a)));
            w=f.add(w,f.add(f.add(f.scale(u3,5),f.scale(q.x,3*e.a)),f.scalar(2*e.b)));
            q=e.add(q,k);
        }
        require(q.infinity,"kernel not killed by degree");
        target_a=r.mod(e.a-5*f.base(t));target_b=r.mod(e.b-7*f.base(w));
        require((Curve{f,target_a,target_b}).nonsingular(),"singular target");
        std::vector<P> extended{P{1}};
        for(size_t i=0;i<(degree-1)/2;++i) {
            std::vector<P> next(extended.size()+1);
            for(size_t j=0;j<extended.size();++j) {
                next[j]=f.sub(next[j],f.mul(extended[j],kernel[i].x));
                next[j+1]=f.add(next[j+1],extended[j]);
            }
            extended=next;
        }
        for(const auto &c:extended)d.push_back(f.base(c));
        P dp=r.derivative(d),dpp=r.derivative(dp),d2=r.mul(d,d),cubic{e.b,e.a,0,1};
        // Kohel x numerator, expressed directly in polynomial coefficients.
        P leading{r.mod(2*d[d.size()-2]),Z(degree)};
        n=r.add(r.sub(r.mul(leading,d2),r.mul(P{r.mod(2*e.a),0,6},r.mul(dp,d))),
                r.scale(r.mul(cubic,r.sub(r.mul(dp,dp),r.mul(dpp,d))),4));
        m=r.sub(r.mul(r.derivative(n),d),r.scale(r.mul(n,dp),2));
    }
    bool identity(const P &D,const P &N,const P &M,const Z &a,const Z &b) const {
        const auto &r=source.f.r;P d2=r.mul(D,D),d4=r.mul(d2,d2),d6=r.mul(d4,d2);
        P left=r.mul(P{source.b,source.a,0,1},r.mul(M,M));
        P right=r.add(r.add(r.mul(r.mul(N,N),N),r.scale(r.mul(N,d4),a)),r.scale(d6,b));
        return r.sub(left,right).empty();
    }
    bool normalized(const P &D,const P &N,const P &M) const {
        const auto &r=source.f.r;
        return M==r.sub(r.mul(r.derivative(N),D),r.scale(r.mul(N,r.derivative(D)),2));
    }
    Point evaluate(const Point &q) const {
        require(source.on(q),"off-curve map input");if(q.infinity)return {};
        const auto &f=source.f;const auto &r=f.r;Z x=f.base(q.x),y=f.base(q.y),den=r.eval(d,x);
        if(den==0)return {};
        Z inv=r.inv(den),inv2=r.mod(inv*inv),inv3=r.mod(inv2*inv);
        Point result{false,f.scalar(r.mod(r.eval(n,x)*inv2)),f.scalar(r.mod(y*r.eval(m,x)*inv3))};
        require((Curve{f,target_a,target_b}).on(result),"map output off target");return result;
    }
    Point direct(const Point &q) const {
        require(source.on(q),"off-curve direct input");if(q.infinity)return {};
        if(std::find(kernel.begin(),kernel.end(),q)!=kernel.end())return {};
        Point result=q;const auto &f=source.f;
        for(const auto &k:kernel) {
            Point sum=source.add(q,k);require(!sum.infinity,"unexpected direct pole");
            result.x=f.add(result.x,f.sub(sum.x,k.x));result.y=f.add(result.y,f.sub(sum.y,k.y));
        }
        require((Curve{f,target_a,target_b}).on(result),"direct output off target");return result;
    }
};

template<class Function> bool rejects(Function fn) {try{fn();return false;}catch(const std::exception &){return true;}}
J self_test() {
    Field f{{Z(7)},P{1,0,1}};require(f.irreducible_prime_degree(),"toy field irreducibility");
    unsigned inverses=0;
    for(unsigned i=0;i<7;++i)for(unsigned j=0;j<7;++j){P a{Z(i),Z(j)};trim(a);if(!a.empty()){require(f.mul(a,f.inv(a))==P{1},"toy inverse");++inverses;}}
    require(rejects([&]{f.inv({});}),"zero inverse accepted");
    Curve e{f,0,1};Point k{false,{},P{1}};Map map(e,k,3);
    require(map.d==P{0,1} && map.n==P{4,0,0,1} && map.m==P{6,0,0,1},"toy symbolic map");
    require(map.identity(map.d,map.n,map.m,map.target_a,map.target_b),"toy identity");
    require(f.r.gcd(map.d,f.r.derivative(map.d))==P{1},"toy squarefree");
    std::vector<Point> points{{}};
    for(unsigned x=0;x<7;++x)for(unsigned y=0;y<7;++y){Point q{false,f.scalar(Z(x)),f.scalar(Z(y))};if(e.on(q))points.push_back(q);}
    require(points.size()==12,"toy point census");Curve target{f,map.target_a,map.target_b};unsigned sums=0;
    for(const auto &u:points){require(map.evaluate(u)==map.direct(u),"toy full-point formula mismatch");for(const auto &v:points){require(map.evaluate(e.add(u,v))==target.add(map.evaluate(u),map.evaluate(v)),"toy additivity");++sums;}}
    for(const auto &q:map.kernel)require(map.evaluate(q).infinity,"toy kernel pole");
    P bad=map.m;bad[0]=f.r.mod(bad[0]+1);require(!map.identity(map.d,map.n,bad,map.target_a,map.target_b),"toy mutation");
    return J{{"field_inverse_cases",inverses},{"rational_points",points.size()},{"ordered_additive_pairs",sums},{"status","passed"}};
}

std::string read_bytes(const std::string &path) {
    std::ifstream in(path,std::ios::binary);require(bool(in),"cannot open "+path);
    std::string bytes((std::istreambuf_iterator<char>(in)),{});require(bytes.size()<4*1024*1024,"input too large");return bytes;
}
std::string sha256(const std::string &bytes) {
    unsigned char digest[EVP_MAX_MD_SIZE];unsigned length=0;
    require(EVP_Digest(bytes.data(),bytes.size(),digest,&length,EVP_sha256(),nullptr)==1,"hash failure");
    std::ostringstream s;for(unsigned i=0;i<length;++i)s<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(digest[i]);return s.str();
}

void replay(const J &reference,const J &saved,J &out) {
    auto check=[&](const std::string &name,bool ok){out["checks"][name]=ok;require(ok,name);};
    Z p("6277101735386680763835789423207666416083908700390324961279");
    Z rorder("6277101735386680763835789423176059013767194773182842284081");
    Z b("2455155546008943817740293915197451784769108058161191238065");
    Field f{{p},P{p-8,p-1,0,0,0,1}};Curve e{f,p-3,b};const auto &ring=f.r;
    check("fixed_standard_source",reference.at("p")==p.get_str() && reference.at("r")==rorder.get_str()
          && f.base(poly(reference.at("source").at("a"),p,5))==e.a
          && f.base(poly(reference.at("source").at("b"),p,5))==e.b);
    check("field_irreducible",f.irreducible_prime_degree());check("source_nonsingular",e.nonsingular());
    Point k=point(reference.at("kernel").at("generator"),f);
    Map map(e,k,311);check("kernel_order_311",map.kernel.size()==310);
    const J &stored_kernel=reference.at("kernel").at("points");require(stored_kernel.size()==310,"stored kernel length");
    for(size_t i=0;i<310;++i)require(map.kernel[i]==point(stored_kernel[i],f),"kernel point mismatch at "+std::to_string(i));
    check("all_kernel_points_reconstructed",true);
    Point frobenius{false,f.power(k.x,p),f.power(k.y,p)};check("kernel_frobenius_eigenvalue_6",frobenius==e.times(k,6));
    const auto &certificate=saved.at("rational_certificate");
    P d=poly(certificate.at("D"),p,156),n=poly(certificate.at("N"),p,312),m=poly(certificate.at("M"),p,466);
    check("D_reconstructed_from_kernel",d==map.d);check("N_reconstructed",n==map.n);check("M_reconstructed",m==map.m);
    check("codomain_reconstructed",map.target_a==f.base(poly(reference.at("codomain").at("a"),p,5))
          && map.target_b==f.base(poly(reference.at("codomain").at("b"),p,5)));
    check("degrees_and_leading_coefficients",d.size()==156 && n.size()==312 && m.size()==466 && d.back()==1 && n.back()==1 && m.back()==1);
    check("kernel_squarefree",ring.gcd(d,ring.derivative(d))==P{1});check("no_x_cancellation",ring.gcd(d,n)==P{1});
    check("kernel_disjoint_from_two_torsion",ring.gcd(d,P{e.b,e.a,0,1})==P{1});
    check("exact_target_identity",map.identity(d,n,m,map.target_a,map.target_b));
    check("normalized_differential",map.normalized(d,n,m));
    Curve target{f,map.target_a,map.target_b};
    Point g{false,P{Z("602046282375688656758213480587526111916698976636884684818")},P{Z("174050332293622031404857552280219410364023488927386650641")}};
    check("standard_generator_order",e.on(g) && !g.infinity && e.times(g,rorder).infinity);
    const std::vector<unsigned> scalars{1,2,3,5,8,13,17,19,23,31,47,89,127,257};
    const auto &fixtures=saved.at("qualification").at("fixtures");require(fixtures.size()==28,"signed fixture count");
    std::set<std::pair<unsigned,int>> labels;
    out["fixture_outputs"]=J::array();
    for(const auto &fixture:fixtures) {
        unsigned scalar=fixture.at("public_fixture_scalar").get<unsigned>();int sign=fixture.at("sign").get<int>();
        require(std::find(scalars.begin(),scalars.end(),scalar)!=scalars.end() && (sign==1 || sign==-1),"fixture label");
        require(labels.emplace(scalar,sign).second,"duplicate signed fixture");
        Point q=point(fixture.at("input"),f),expected=point(fixture.at("output"),f);
        require(q==e.times(g,Z(scalar)*sign),"input scalar reconstruction");
        Point actual=map.evaluate(q);require(actual==expected,"stored output mismatch");
        require(map.direct(q)==actual,"direct full-kernel Velu mismatch");
        out["fixture_outputs"].push_back({{"scalar",scalar},{"sign",sign},{"output",json_point(actual,f)}});
    }
    check("signed_fixtures_28",labels.size()==28);
    out["fresh_outputs"]=J::array();
    for(unsigned scalar:{512u,1024u,4093u,65537u,104729u,1000003u})for(int sign:{1,-1}) {
        Point q=e.times(g,Z(scalar)*sign),actual=map.evaluate(q);
        require(actual==map.direct(q),"fresh direct Velu mismatch");
        out["fresh_outputs"].push_back({{"scalar",scalar},{"sign",sign},{"input",json_point(q,f)},{"output",json_point(actual,f)}});
    }
    check("fresh_signed_fixtures_12",out["fresh_outputs"].size()==12);
    for(unsigned i=1;i<=8;++i){Point u=e.times(g,Z(i)),v=e.times(g,Z(i+19));require(map.evaluate(e.add(u,v))==target.add(map.evaluate(u),map.evaluate(v)),"additivity mismatch");}
    check("additive_pairs_8",true);check("infinity",map.evaluate({}).infinity && map.direct({}).infinity);
    check("target_subgroup_order",target.times(map.evaluate(g),rorder).infinity && !map.evaluate(g).infinity);
    auto mutation=[&](std::string name,P D,P N,P M,Z a,Z B){check(name,!map.identity(D,N,M,a,B));};
    P bad=d;bad[0]=ring.mod(bad[0]+1);mutation("mutated_D_rejected",bad,n,m,map.target_a,map.target_b);
    bad=n;bad[0]=ring.mod(bad[0]+1);mutation("mutated_N_rejected",d,bad,m,map.target_a,map.target_b);
    bad=m;bad[0]=ring.mod(bad[0]+1);mutation("mutated_M_rejected",d,n,bad,map.target_a,map.target_b);
    mutation("mutated_target_a_rejected",d,n,m,ring.mod(map.target_a+1),map.target_b);
    mutation("mutated_target_b_rejected",d,n,m,map.target_a,ring.mod(map.target_b+1));
    bad=ring.scale(m,-1);check("sign_flip_satisfies_curve_identity",map.identity(d,n,bad,map.target_a,map.target_b));
    check("sign_flip_rejected_by_normalization",!map.normalized(d,n,bad));
    Point badk=k;badk.y=f.add(badk.y,P{1});check("mutated_kernel_point_rejected",!e.on(badk));
    Point badq=g;badq.y=f.add(badq.y,P{1});check("off_curve_input_rejected",rejects([&]{map.evaluate(badq);}));
    check("extension_input_rejected",rejects([&]{map.evaluate(k);}));
    J bad_d=certificate.at("D");Z noncanonical=d[0]+p;bad_d[0]=noncanonical.get_str();
    check("noncanonical_coefficient_rejected",rejects([&]{poly(bad_d,p,156);}));
    Point badout=map.evaluate(g);badout.y=f.add(badout.y,P{1});check("mutated_output_rejected",!target.on(badout));
    out["reconstructed"]={{"D",json_poly(d)},{"N",json_poly(n)},{"M",json_poly(m)},
                          {"target_a",map.target_a.get_str()},{"target_b",map.target_b.get_str()}};
}

int main(int argc,char **argv) {
    J out{{"schema","p192-degree311-gmp-replay/v1"},{"backend","GMP"},{"gmp_version",gmp_version},
          {"compiler",__VERSION__},{"independence","separate arithmetic and formulas; same author and host; no external signature"}};
    auto start=std::chrono::steady_clock::now();int code=0;
    try {
        out["toy_tests"]=self_test();
        if(argc==2 && std::string(argv[1])=="--self-test"){out["status"]="toy_tests_passed";std::cout<<out.dump(2)<<'\n';return 0;}
        require(argc==4,"usage: replay REFERENCE.json POLYNOMIAL.json OUTPUT.json");
        std::string reference=read_bytes(argv[1]),saved=read_bytes(argv[2]);
        out["input_sha256"]={{"reference",sha256(reference)},{"polynomial",sha256(saved)}};
        replay(J::parse(reference),J::parse(saved),out);out["status"]="all_replay_checks_passed";
    }catch(const std::exception &e){out["status"]="failed";out["error"]=e.what();code=1;}
    rusage usage{};getrusage(RUSAGE_SELF,&usage);
    out["resources"]={{"wall_ns",std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-start).count()},
                      {"max_rss_kib",usage.ru_maxrss},{"scope","whole correctness replay process; not an evaluator timing comparison"}};
    if(argc==4){std::ofstream file(argv[3]);if(!file){std::cerr<<"cannot write result\n";return 2;}file<<out.dump(2)<<'\n';}
    else std::cout<<out.dump(2)<<'\n';
    if(code)std::cerr<<out.value("error",std::string("failure"))<<'\n';
    return code;
}
