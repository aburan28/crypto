// Public-fixture, variable-time research code. Row multipoint is not KU MME.
#define main degree311_replay_unused_main
#include "../p192_fp5_velu_20261129/replay/replay.cpp"
#undef main
#include <array>
#include <map>
#include <cctype>
#include <memory>
#include <flint/fmpz.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>
#include <flint/fmpz_vec.h>
#include <time.h>

namespace r72 {
std::ofstream journal;
void retain(const std::string &kind,const J&row) {
    if(journal.is_open()){journal<<J{{"kind",kind},{"row",row}}.dump()<<'\n';journal.flush();require(bool(journal),"incremental journal write");}
}
using Mon = std::pair<unsigned,unsigned>;
using Poly = std::map<Mon,P>;
struct Surface { Poly even, odd; };
struct Meter {
    std::string stage="guards";
    std::map<std::string,std::map<std::string,uint64_t>> counts;
    void inc(const std::string &op,uint64_t n=1) { counts[stage][op]+=n; }
    J json() const { return counts; }
};
// Group operations are opaque ledger units, not expanded field-operation counts.
struct Ops {
    const Curve &e; Meter &m;
    P c(const Z &x) const { return e.f.scalar(x); }
    P add(const P &a,const P &b) const { m.inc("extension_add_outside_group");return e.f.add(a,b); }
    P mul(const P &a,const P &b) const { m.inc("extension_mul_outside_group");return e.f.mul(a,b); }
    Point addp(const Point &a,const Point &b) const { m.inc("group_add_calls");return e.add(a,b); }
    Point times(Point a,Z n) const {
        if(n<0) {a=e.neg(a);n=-n;}
        Point b;
        while(n>0) { if(mpz_odd_p(n.get_mpz_t())) b=addp(b,a); n>>=1; if(n>0) a=addp(a,a); }
        return b;
    }
    bool on(const Point &a) const {m.inc("curve_membership_calls");return e.on(a);}
};
void put(const Ops&o,Poly &p,Mon k,const P&v) {
    P n=o.add(p.count(k)?p.at(k):P{},v);
    if(n.empty()) p.erase(k); else p[k]=std::move(n);
}
Poly term(const P&v,unsigned i=0,unsigned j=0) {return v.empty()?Poly{}:Poly{{{i,j},v}};}
Poly sum(const Ops&o,Poly a,const Poly&b) {for(auto &[k,v]:b) put(o,a,k,v);return a;}
Poly scale(const Ops&o,const Poly&a,const P&b) {
    Poly r;for(auto &[k,v]:a) {P z=o.mul(v,b);if(!z.empty())r[k]=std::move(z);}return r;
}
Poly pmul(const Ops&o,const Poly&a,const Poly&b) {
    Poly r;for(auto &[k,v]:a)for(auto &[l,w]:b)put(o,r,{k.first+l.first,k.second+l.second},o.mul(v,w));return r;
}
Poly branch(const Ops&o) {
    Poly t=sum(o,sum(o,term(o.c(1),3,0),term(o.c(o.e.a),1,0)),term(o.c(o.e.b)));
    Poly v=sum(o,sum(o,term(o.c(1),0,3),term(o.c(o.e.a),0,1)),term(o.c(o.e.b)));
    return pmul(o,t,v);
}
Surface factor(const Ops&o,const Point&A,const Point&B) {
    require(!A.infinity&&!B.infinity,"infinite shifted giant");
    const P a=o.c(o.e.a),b=o.c(o.e.b);
    auto triple=[&](const P&x,bool axis) {
        auto mon=[&](const P&v,unsigned k){return axis?term(v,0,k):term(v,k,0);};
        auto s3=[&](Poly x,Poly y,Poly z){return sum(o,sum(o,x,y),z);};
        P x2=o.mul(x,x),aa=o.mul(a,a);
        Poly d=s3(mon(o.c(1),2),mon(o.mul(o.c(-2),x),1),mon(x2,0));
        Poly n=s3(mon(x,2),mon(o.add(x2,a),1),mon(o.add(o.mul(a,x),o.mul(o.c(2),b)),0));
        Poly f=s3(mon(x2,2),mon(o.add(o.mul(o.c(-2),o.mul(a,x)),o.mul(o.c(-4),b)),1),mon(o.add(aa,o.mul(o.c(-4),o.mul(b,x))),0));
        return std::array<Poly,3>{d,n,f};
    };
    auto g=triple(A.x,false),q=triple(B.x,true);
    return {sum(o,sum(o,pmul(o,g[2],q[0]),pmul(o,g[0],q[2])),scale(o,pmul(o,g[1],q[1]),o.c(-2))),term(o.mul(o.c(8),o.mul(A.y,B.y)))};
}
Surface product(const Ops&o,const Poly&h,const Surface&a,const Surface&b) {
    return {sum(o,pmul(o,a.even,b.even),pmul(o,pmul(o,a.odd,b.odd),h)),sum(o,pmul(o,a.even,b.odd),pmul(o,a.odd,b.even))};
}
Surface balanced(const Ops&o,const Poly&h,const std::vector<Surface>&v,size_t l,size_t r) {
    if(l==r)return {term(o.c(1)),{}};
    if(r-l==1)return v[l];
    size_t mid=l+(r-l)/2;auto a=balanced(o,h,v,l,mid);auto b=balanced(o,h,v,mid,r);return product(o,h,a,b);
}
P eval(const Ops&o,const Poly&p,const P&t,const P&v) {
    unsigned dx=0,dy=0;for(auto &[k,c]:p){dx=std::max(dx,k.first);dy=std::max(dy,k.second);}
    std::vector<P> tx{P{1}},vy{P{1}};
    for(unsigned i=1;i<=dx;++i)tx.push_back(o.mul(tx.back(),t));
    for(unsigned i=1;i<=dy;++i)vy.push_back(o.mul(vy.back(),v));
    P out;for(auto &[k,c]:p)out=o.add(out,o.mul(c,o.mul(tx[k.first],vy[k.second])));return out;
}
P evaluate(const Ops&o,const Surface&s,const Point&g,const Point&q) {
    require(!g.infinity&&!q.infinity,"infinite baby");
    return o.add(eval(o,s.even,g.x,q.x),o.mul(o.mul(g.y,q.y),eval(o,s.odd,g.x,q.x)));
}
#include "row_evaluator.inc"
struct Input {Point G,Q,shift,U;Z r,alpha,beta;unsigned coverage,width;};
Z modulo(Z a,const Z&r){mpz_mod(a.get_mpz_t(),a.get_mpz_t(),r.get_mpz_t());return a;}
bool basepoint(const Point&a){return a.infinity||(a.x.size()<=1&&a.y.size()<=1);}
bool canonical(const Field&f,const Point&a) {
    if(a.infinity)return a.x.empty()&&a.y.empty();
    for(auto *p:{&a.x,&a.y}) {
        if(p->size()>=f.modulus.size()||(!p->empty()&&p->back()==0))return false;
        for(auto &c:*p)if(c<0||c>=f.r.p)return false;
    }return true;
}
J solve(const Curve&e,const Input&in) {
    Meter meter;Ops o{e,meter};auto &G=in.G,&Q=in.Q,&S=in.shift,&U=in.U;
    require(in.r>2&&in.coverage>0&&in.coverage<=4096&&in.width>0&&in.width<=64,"layout limits");
    require(Z(in.coverage)<=in.r&&2*Z(in.width)<in.r,"layout exceeds subgroup");
    require(e.nonsingular()&&!G.infinity,"singular curve or zero generator");
    for(auto *x:{&G,&Q,&S,&U})require(canonical(e.f,*x)&&o.on(*x),"invalid point");
    require(basepoint(G)&&basepoint(Q)&&basepoint(U),"nonrational subgroup point");
    require(o.times(G,in.r).infinity&&o.times(Q,in.r).infinity,"subgroup check");
    require(!basepoint(o.times(S,2)),"2P is rational");
    meter.stage="labels";
    require(o.addp(o.times(G,modulo(in.alpha,in.r)),o.times(Q,modulo(in.beta,in.r)))==U,"invalid public U labels");
    J out={{"status","no_hit"},{"scalar",nullptr},{"witnesses",J::array()},{"zero_baby_chunks",J::array()},{"layout",{{"coverage",in.coverage},{"width",in.width}}}};
    Transcript transcript;
    out["arm"]=arm;
    auto finish=[&](){out["surface_sha256"]=transcript.finish();out["costs"]=meter.json();return out;};
    // Coordinate identities are complete scalar answers; no generating scalar is supplied.
    if(Q.infinity||Q==G) {
        Z k=Q.infinity?Z(0):Z(1);meter.stage="final_verification";
        require(o.times(G,k)==Q,"trivial scalar verification");
        out["status"]="trivial";out["scalar"]=k.get_str();return finish();
    }
    unsigned b=in.width,m=2*b+1,full=in.coverage/m,n=paired_tail()?(in.coverage+m-1)/m:full,chunk=1;while(chunk*chunk<b)++chunk;
    out["layout"]["full_blocks"]=full;out["layout"]["paired_blocks"]=n;out["layout"]["chunk_size"]=chunk;out["layout"]["tail_indices"]=paired_tail()?0:in.coverage-full*m;
    meter.stage="layout";
    std::vector<Point> gb(1),qb(1);gb.push_back(G);qb.push_back(Q);
    for(unsigned j=2;j<=b;++j){gb.push_back(o.addp(gb.back(),G));qb.push_back(o.addp(qb.back(),Q));}
    Point stepG=o.addp(o.addp(gb[b],gb[b]),G),stepQ=o.addp(o.addp(qb[b],qb[b]),Q);
    Point sg=gb[b],sq=qb[b],SU=o.addp(S,U);
    std::vector<Point> ag,bg;
    for(unsigned i=0;i<n;++i){ag.push_back(o.addp(S,sg));bg.push_back(o.addp(SU,sq));if(i+1<n){sg=o.addp(sg,stepG);sq=o.addp(sq,stepQ);}}
    out["layout"]["stored_point_slots"]=gb.size()+qb.size()+ag.size()+bg.size()+5;
    std::unique_ptr<RowEvaluator> batch;
    if(row_backend()&&n) {meter.stage="evaluation_setup";batch=std::make_unique<RowEvaluator>(o,gb,qb);}
    std::set<unsigned> witnesses;
    auto witness=[&](unsigned j,const Point&a,const Point&c){if(j>=in.coverage){meter.inc("clipped_candidates");return;}meter.inc("signed_point_pair_checks");require(!a.infinity&&!c.infinity,"infinite shifted witness");if(a==c)witnesses.insert(j);else require(a.x!=c.x,"opposite-sign x collision despite guard");};
    meter.stage="centres";for(unsigned i=0;i<n;++i)witness(i*m+b,ag[i],bg[i]);
    meter.stage="surface_formation";Poly h=branch(o);unsigned maxdeg=0,maxslots=0;
    for(unsigned start=0;start<n;start+=chunk) {
        unsigned end=std::min(start+chunk,n);std::vector<Surface> factors;
        meter.stage="surface_formation";
        for(unsigned i=start;i<end;++i)factors.push_back(factor(o,ag[i],bg[i]));
        Surface prod=balanced(o,h,factors,0,factors.size());
        maxslots=std::max(maxslots,unsigned(prod.even.size()+prod.odd.size()));
        for(const Poly *p:{&prod.even,&prod.odd})for(auto &[k,c]:*p)maxdeg=std::max(maxdeg,std::max(k.first,k.second));
        require(maxdeg<=2*chunk,"surface degree bound");
        meter.stage="surface_evaluation";
        std::vector<P> values(b);
        if(batch) values=batch->evaluate(prod);
        else for(unsigned j=1;j<=b;++j) values[j-1]=evaluate(o,prod,gb[j],qb[j]);
        for(unsigned j=1;j<=b;++j) {
            meter.stage="transcript";meter.inc("surface_records");transcript.add(start,j,values[j-1]);
            meter.stage="surface_evaluation";meter.inc("baby_chunk_evaluations");
            if(!values[j-1].empty())continue;
            out["zero_baby_chunks"].push_back({{"baby",j},{"first_block",start},{"block_end",end}});
            for(unsigned i=start;i<end;++i) {
                meter.stage="leaf_scan";meter.inc("leaf_factor_evaluations");
                if(!evaluate(o,factors[i-start],gb[j],qb[j]).empty())continue;
                meter.stage="witness_checks";
                require(ag[i].x!=gb[j].x&&bg[i].x!=qb[j].x,"pair formula pole");
                unsigned c=i*m+b;
                witness(c+j,o.addp(ag[i],gb[j]),o.addp(bg[i],qb[j]));
                witness(c-j,o.addp(ag[i],e.neg(gb[j])),o.addp(bg[i],e.neg(qb[j])));
            }
        }
    }
    out["layout"]["max_individual_degree"]=maxdeg;out["layout"]["max_product_coefficient_slots"]=maxslots;
    out["layout"]["dense_product_slot_bound"]=2*(2*chunk+1)*(2*chunk+1);
    meter.stage="tail";
    if(!paired_tail()&&n*m<in.coverage) {
        Point a=o.addp(S,o.times(G,n*m)),c=o.addp(SU,o.times(Q,n*m));
        for(unsigned j=n*m;j<in.coverage;++j){witness(j,a,c);if(j+1<in.coverage){a=o.addp(a,G);c=o.addp(c,Q);}}
    }
    for(unsigned j:witnesses) {
        meter.stage="scalar_recovery";Z num=modulo(Z(j)-in.alpha,in.r),den=modulo(Z(j)+in.beta,in.r);
        J row={{"j",j},{"numerator",num.get_str()},{"denominator",den.get_str()}};
        if(den==0){row["status"]="zero_denominator";out["status"]="zero_denominator";}
        else {
            Z inverse;meter.inc("scalar_inverse_calls");require(mpz_invert(inverse.get_mpz_t(),den.get_mpz_t(),in.r.get_mpz_t())!=0,"noninvertible recovery denominator");
            Z k=modulo(num*inverse,in.r);meter.stage="final_verification";
            require(o.times(G,k)==Q,"recovered scalar verification");row["status"]="recovered";row["scalar"]=k.get_str();out["status"]="recovered";out["scalar"]=k.get_str();
        }out["witnesses"].push_back(row);
    }
    if(batch){meter.stage="evaluation_teardown";batch.reset();}
    return finish();
}

// Exact import of historical JSON numeric literals: tokenization only, no floats.
J read_exact(const std::string&path) {
    std::string s=read_bytes(path),t;bool quoted=false,escape=false;
    for(size_t i=0;i<s.size();) {
        char c=s[i];
        if(quoted){t+=c;++i;if(escape)escape=false;else if(c=='\\')escape=true;else if(c=='"')quoted=false;continue;}
        if(c=='"'){quoted=true;t+=c;++i;continue;}
        if(c=='-'||std::isdigit(static_cast<unsigned char>(c))) {
            size_t k=i;if(c=='-')++i;size_t digits=i;
            while(i<s.size()&&std::isdigit(static_cast<unsigned char>(s[i])))++i;
            require(i>digits,"invalid integer token");require(i==s.size()||(s[i]!='.'&&s[i]!='e'&&s[i]!='E'),"floating fixture unsupported");
            t+='"';t+=s.substr(k,i-k);t+='"';continue;
        }t+=c;++i;
    }return J::parse(t);
}
Z zz(const J&x){require(x.is_string(),"exact integer required");return Z(x.get<std::string>());}
Point parse_point(const J&j,const Field&f) {
    if(j.is_null())return {};
    require(j.is_array()&&j.size()==2,"point shape");
    auto coord=[&](const J&v){P a;if(v.is_array()){require(v.size()<=2,"Fp2 coordinate degree");for(auto&x:v)a.push_back(decimal(x,f.r.p));trim(a);}else a=f.scalar(decimal(v,f.r.p));return a;};
    return {false,coord(j[0]),coord(j[1])};
}
J encode(const Point&p){if(p.infinity)return nullptr;J out=J::array();for(auto*c:{&p.x,&p.y}){J a=J::array();for(auto&z:*c)a.push_back(z.get_str());out.push_back(a);}return out;}

// Deliberately separate O(coverage) reference, never called by solve().
std::vector<unsigned> direct(const Curve&e,const Input&in) {
    std::vector<unsigned> v;Point a=in.shift,b=e.add(in.shift,in.U);
    for(unsigned j=0;j<in.coverage;++j){if(a==b)v.push_back(j);a=e.add(a,in.G);b=e.add(b,in.Q);}return v;
}
void check_result(const Curve&e,const Input&in,const J&out,const std::vector<unsigned>&ref) {
    if(out.at("status")=="trivial")require(in.Q.infinity||in.Q==in.G,"false trivial result");
    else {
        std::vector<unsigned> js;for(auto&w:out.at("witnesses"))js.push_back(w.at("j").get<unsigned>());
        require(js==ref,"reference witness mismatch");
        for(auto&w:out.at("witnesses")) {
            Z j=w.at("j").get<unsigned>(),den=modulo(j+in.beta,in.r),num=modulo(j-in.alpha,in.r);
            require(w.at("denominator")==den.get_str()&&w.at("numerator")==num.get_str(),"witness equation changed");
            require(e.times(e.add(in.G,e.neg(in.Q)),j)==in.U,"witness relation");
            require((den==0)==(w.at("status")=="zero_denominator"),"denominator status");
            if(den!=0)require(e.times(in.G,zz(w.at("scalar")))==in.Q,"witness scalar changed");
        }
        std::string status=ref.empty()?"no_hit":(modulo(Z(ref.front())+in.beta,in.r)==0?"zero_denominator":"recovered");
        require(out.at("status")==status,"output status mismatch");
    }
    if(!out.at("scalar").is_null())require(e.times(in.G,zz(out.at("scalar")))==in.Q,"output scalar changed");
    else require(out.at("status")=="no_hit"||out.at("status")=="zero_denominator","missing scalar");
}
template<class F> bool rejected(F f){try{f();return false;}catch(const std::exception&){return true;}}
unsigned width(unsigned r,bool cubic) {
    unsigned b=1;if(cubic){while(b*b*b<r*r)++b;}else{unsigned s=1;while((s+1)*(s+1)<=r)++s;b=std::max(1u,s/2);}return std::min(b,(r-1)/2);
}
struct Toy {unsigned p,D,a,b,r,gx,gy,sx,sy,sm;};
const Toy toys[]={{11,2,2,7,7,6,2,0,3,6},{17,3,2,2,19,5,1,1,8,6},{211,210,0,7,199,3,33,1,25,1}};

J small_suite(bool dev) {
    J out={{"schema","round72-extractor/v1"},{"mode",dev?"development":"small"},{"rows",J::array()},{"controls",J::array()},{"setup",J::array()}};
    for(const auto&t:toys) {
        if(dev&&t.p!=11)continue;
        Field f{{Z(t.p)},{Z(t.p-t.D),0,1}};Curve e{f,Z(t.a),Z(t.b)};
        require(f.irreducible_prime_degree(),"toy quadratic irreducibility");
        Point G{false,f.scalar(t.gx),f.scalar(t.gy)},S=e.times({false,f.scalar(t.sx),P{0,Z(t.sy)}},t.sm);
        require(e.on(S)&&e.on(G)&&e.times(G,t.r).infinity,"toy source checks");
        out["setup"].push_back({{"p",t.p},{"r",t.r},{"D",t.D},{"irreducible",true},{"G",encode(G)},{"P",encode(S)}});
        Z zeta=0,lambda=0;Meter cmsetup;cmsetup.stage="cm_public_generator_calibration";Ops cmop{e,cmsetup};
        if(t.p==211) {
            for(unsigned z=2;z<t.p;++z)if(f.r.mod(Z(z)*z*z)==1){zeta=z;break;}
            Point psiG=G;psiG.x=cmop.mul(f.scalar(zeta),G.x);
            for(unsigned l=1;l<t.r;++l)if((l*l+l+1)%t.r==0&&cmop.times(G,l)==psiG){lambda=l;break;}
            require(zeta!=0&&lambda!=0,"CM generator eigenvalue");
            out["cm"]={{"zeta",zeta.get_str()},{"lambda",lambda.get_str()},{"setup_costs",cmsetup.json()},{"scope","F211 j=0 only"}};
        }
        unsigned stop=dev?4:t.r;
        for(unsigned k=0;k<stop;++k)for(bool cubic:{false,true}) {
            Input in{G,e.times(G,k),S,G,Z(t.r),Z(1),Z(0),t.r,width(t.r,cubic)};
            auto ref=direct(e,in);J res=solve(e,in);check_result(e,in,res,ref);
            require(res.at("scalar")==Z(k).get_str(),"fixture scalar mismatch");
            J row={{"p",t.p},{"k_fixture_only",k},{"layout_name",cubic?"cubic":"sqrt"},{"reference_indices",ref},{"result",res}};
            J corrupt=res;corrupt["scalar"]=modulo(Z(k)+1,Z(t.r)).get_str();require(rejected([&]{check_result(e,in,corrupt,ref);}),"changed small scalar accepted");
            row["changed_scalar_rejected"]=true;
            Input rational=in;rational.shift=G;require(rejected([&]{solve(e,rational);}),"rational shift accepted");row["rational_shift_rejected"]=true;
            if(k>1) {
                for(unsigned s:{0u,2u}) {
                    Input ctl=in;ctl.U=e.times(e.add(G,e.neg(in.Q)),s);ctl.alpha=s;ctl.beta=-Z(s);
                    auto cr=direct(e,ctl);J c=solve(e,ctl);check_result(e,ctl,c,cr);
                    require(c.at("status")=="zero_denominator"&&c.at("scalar").is_null(),"planted U leaked scalar");
                    J control={{"p",t.p},{"k_fixture_only",k},{"layout_name",cubic?"cubic":"sqrt"},{"s",s},{"reference_indices",cr},{"result",c}};
                    out["controls"].push_back(control);retain("control",control);
                }
                unsigned j=ref.at(0);Z wrongj=modulo(-Z(j),Z(t.r)),inv;require(mpz_invert(inv.get_mpz_t(),wrongj.get_mpz_t(),in.r.get_mpz_t())!=0,"wrong-sign control inverse");
                Z wrong=modulo((wrongj-1)*inv,in.r);require(e.times(G,wrong)!=in.Q,"wrong-sign scalar accepted");row["wrong_j_sign_rejected"]=true;
            }
            if(t.p==211) {
                Meter transport;transport.stage="cm_transport";Ops cm{e,transport};auto psi=[&](Point p){if(!p.infinity)p.x=cm.mul(f.scalar(zeta),p.x);return p;};
                Input transformed=in;transformed.G=psi(in.G);transformed.Q=psi(in.Q);transformed.shift=psi(in.shift);transformed.U=psi(in.U);
                J transformed_result=solve(e,transformed);auto tr=direct(e,transformed);check_result(e,transformed,transformed_result,tr);
                require(tr==ref&&transformed_result.at("scalar")==res.at("scalar"),"CM complete transport changed scalar");
                row["cm_complete_transport"]={{"transport_costs",transport.json()},{"reference_indices",tr},{"result",transformed_result}};
                // Transforming only Q changes the logarithm relative to the unchanged G.
                Input partial=in;partial.Q=psi(in.Q);J pr=solve(e,partial);auto pref=direct(e,partial);check_result(e,partial,pr,pref);
                require(pr.at("scalar")==modulo(lambda*Z(k),in.r).get_str(),"CM partial transport scalar");
                if(k)require(pr.at("scalar")!=res.at("scalar"),"CM partial transport falsely invariant");
                row["cm_target_only"]={{"reference_indices",pref},{"result",pr},{"same_scalar_rejected",k!=0}};
            }
            out["rows"].push_back(row);retain("row",row);
        }
    }return out;
}
J p192_suite() {
    std::string root="research/cm-isogeny-attack-20261107/";
    auto src=read_exact(root+"round52-p192/input.json"),shift=read_exact(root+"round54-p192/P192-shift.json"),targets=read_exact(root+"round57-p192/P192-degrees.json"),planted=read_exact(root+"round63-p192/P192-blocks.json");
    Z p=zz(src.at("p")),r=zz(src.at("r"));Field f{{p},{1,0,1}};Curve e{f,zz(src.at("a")),zz(src.at("b"))};
    require(f.irreducible_prime_degree(),"P192 quadratic irreducibility");
    Point G=parse_point(src.at("G"),f),S=parse_point(shift.at("R_6S"),f);
    J out={{"schema","round72-extractor/v1"},{"mode","p192"},{"p",p.get_str()},{"r",r.get_str()},{"rows",J::array()},{"input_sha256",J::object()},{"setup",{{"quadratic_irreducible",true},{"G",encode(G)},{"P",encode(S)}}}};
    for(auto name:{"round52-p192/input.json","round54-p192/P192-shift.json","round57-p192/P192-degrees.json","round63-p192/P192-blocks.json"})out["input_sha256"][name]=sha256(read_bytes(root+name));
    auto run=[&](const std::string&name,const Input&in){auto ref=direct(e,in);J res=solve(e,in);check_result(e,in,res,ref);return J{{"name",name},{"Q",encode(in.Q)},{"U",encode(in.U)},{"alpha",in.alpha.get_str()},{"beta",in.beta.get_str()},{"reference_indices",ref},{"result",res}};};
    for(auto&row:planted.at("rows")) {
        unsigned j=zz(row.at("selected_j")).get_ui();Input in{G,parse_point(row.at("Q"),f),S,parse_point(row.at("U"),f),r,Z(j),-Z(j),27,4};
        J got=run("round63_"+row.at("target").get<std::string>()+"_"+std::to_string(j),in);
        require(got.at("reference_indices")==J::array({j})&&got.at("result").at("status")=="zero_denominator","Round63 expected rejection");
        J corrupt=got.at("result");corrupt["witnesses"][0]["j"]=(j+1)%27;
        require(rejected([&]{check_result(e,in,corrupt,std::vector<unsigned>{j});}),"changed P192 witness accepted");got["changed_witness_rejected"]=true;out["rows"].push_back(got);retain("row",got);
    }
    for(unsigned s:{2u,3u,4u,5u,8u,13u,17u,22u,26u}) {
        Z inv,ss(s);require(mpz_invert(inv.get_mpz_t(),ss.get_mpz_t(),r.get_mpz_t())!=0,"synthetic inverse");Z k=modulo(1-inv,r);
        Input in{G,e.times(G,k),S,G,r,Z(1),Z(0),27,4};J got=run("synthetic_s"+std::to_string(s),in);
        require(got.at("reference_indices")==J::array({s})&&got.at("result").at("scalar")==k.get_str(),"synthetic extraction mismatch");got["fixture_scalar_outside_solver"]=k.get_str();out["rows"].push_back(got);retain("row",got);
    }
    for(size_t i=4;i<targets.at("targets").size();++i) {
        auto&t=targets.at("targets")[i];Input in{G,parse_point(t.at("Q"),f),S,G,r,Z(1),Z(0),27,4};J got=run(t.at("name").get<std::string>(),in);out["rows"].push_back(got);retain("row",got);
    }return out;
}
J solve_file(const std::string&path) {
    J j=read_exact(path);Z p=zz(j.at("p")),D=zz(j.at("D")),r=zz(j.at("r"));
    require(p>3&&mpz_probab_prime_p(p.get_mpz_t(),30)>0&&r>2&&mpz_probab_prime_p(r.get_mpz_t(),30)>0,"prime input check");
    require(D>0&&D<p,"quadratic D range");Field f{{p},{p-D,0,1}};require(f.irreducible_prime_degree(),"quadratic reducible");
    Curve e{f,decimal(j.at("a"),p),decimal(j.at("b"),p)};
    Z coverage=zz(j.at("coverage")),w=zz(j.at("width"));require(coverage>0&&coverage<=4096&&w>0&&w<=64,"CLI limits");
    Input in{parse_point(j.at("G"),f),parse_point(j.at("Q"),f),parse_point(j.at("P"),f),parse_point(j.at("U"),f),r,zz(j.at("alpha")),zz(j.at("beta")),unsigned(coverage.get_ui()),unsigned(w.get_ui())};
    return solve(e,in);
}
void summarize(J &out) {
    J summary={{"arms",J::object()},{"cm_complete_same_witness_sets",0},{"cm_complete_same_cost_ledgers",0}};
    auto arm=[&](const std::string&name,const J&res){
        auto&a=summary["arms"][name];if(a.is_null())a={{"queries",0},{"statuses",J::object()},{"operation_totals",J::object()}};
        a["queries"]=a["queries"].get<uint64_t>()+1;
        auto&status=a["statuses"][res.at("status").get<std::string>()];status=(status.is_null()?0:status.get<uint64_t>())+1;
        for(auto &[stage,counts]:res.at("costs").items())for(auto &[op,n]:counts.items()) {auto&v=a["operation_totals"][op];v=(v.is_null()?0:v.get<uint64_t>())+n.get<uint64_t>();}
    };
    for(auto&row:out.at("rows")) {
        std::string name=out.at("mode")=="p192"?"p192_prefix":("F"+std::to_string(row.at("p").get<unsigned>())+"_"+row.at("layout_name").get<std::string>());
        arm(name,row.at("result"));
        if(row.contains("cm_complete_transport")) {
            arm(name+"_cm_complete",row.at("cm_complete_transport").at("result"));arm(name+"_cm_target_only",row.at("cm_target_only").at("result"));
            for(auto key:{"cm_complete_same_witness_sets","cm_complete_same_cost_ledgers"}) {
                bool equal=std::string(key)=="cm_complete_same_witness_sets"?row.at("reference_indices")==row.at("cm_complete_transport").at("reference_indices"):row.at("result").at("costs")==row.at("cm_complete_transport").at("result").at("costs");
                if(equal)summary[key]=summary[key].get<uint64_t>()+1;
            }
        }
    }
    if(out.contains("controls"))for(auto&row:out.at("controls"))arm("zero_denominator_controls",row.at("result"));
    if(out.contains("prefix_controls"))for(auto&row:out.at("prefix_controls"))arm("prefix_controls",row.at("result"));
    out["summary"]=summary;
}
#include "experiments.inc"
} // namespace r72
int main(int argc,char**argv) {
    try {
        require(argc>=3,"usage: extractor --self-test|--small|--p192 OUT ARM | --solve INPUT OUT ARM | --check RESULT | --audit DIR OUT | --timing OUT");
        std::string mode=argv[1];J out;
        if(mode=="--audit"||mode=="--dev-check"){require(argc==4,"audit DIR OUT");out=r72::audit(argv[2],mode=="--dev-check");std::ofstream f(argv[3]);f<<out.dump(2)<<'\n';require(bool(f),"audit write");return 0;}
        if(mode=="--check") {
            J saved=r72::read_result(argv[2]);std::string m=saved.at("mode");r72::arm=saved.at("arm").get<unsigned>();require(r72::arm<4,"arm range");
            require(m=="small"||m=="p192"||m=="development","replay mode");
            J replay=m=="p192"?r72::p192_suite():r72::small_suite(m=="development");
            r72::extend(replay);
            require(saved==replay,"full native replay differs");std::cout<<"native replay exact\n";return 0;
        }
        if(mode!="--timing") {require(argc==(mode=="--solve"?5:4),"explicit arm required");r72::arm=unsigned(std::stoul(argv[argc-1]));require(r72::arm<4,"arm range");}
        if(mode!="--solve") {r72::journal.open(std::string(argv[2])+".progress.jsonl");require(bool(r72::journal),"incremental journal open");}
        if(mode=="--small")out=r72::small_suite(false);
        else if(mode=="--p192")out=r72::p192_suite();
        else if(mode=="--self-test")out=r72::small_suite(true);
        else if(mode=="--solve")out=r72::solve_file(argv[2]);
        else if(mode=="--timing")out=r72::timing();
        else throw std::runtime_error("unknown mode");
        if(mode!="--solve"&&mode!="--timing")r72::extend(out);
        std::string path=mode=="--solve"?argv[3]:argv[2];std::ofstream f(path);require(bool(f),"output open");f<<out.dump(2)<<'\n';require(bool(f),"output write");
        std::cout<<"completed "<<mode<<"\n";return 0;
    }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
