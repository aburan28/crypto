// Public-fixture correctness qualification using the upstream PARI implementation.
// GPL-2.0-or-later, matching the linked PARI library. No producer arithmetic.
#include <pari/pari.h>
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
using J=nlohmann::json;
void need(bool b,const std::string& s){if(!b)throw std::runtime_error(s);}
std::string bytes(const char *path){std::ifstream f(path,std::ios::binary);need(bool(f),"open input");std::string s((std::istreambuf_iterator<char>(f)),{});need(s.size()<4*1024*1024,"input size");return s;}
std::string digest(const std::string& s){unsigned char b[EVP_MAX_MD_SIZE];unsigned n=0;need(EVP_Digest(s.data(),s.size(),b,&n,EVP_sha256(),nullptr)==1,"SHA256");std::ostringstream o;for(unsigned i=0;i<n;++i)o<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(b[i]);return o.str();}
std::string decimal(GEN a){char *s=GENtostr(liftint(a));std::string r(s);pari_free(s);return r;}
GEN integer(const J& j,GEN p){need(j.is_string(),"decimal string required");std::string s=j.get<std::string>();need(!s.empty() && (s.size()==1||s[0]!='0') && std::all_of(s.begin(),s.end(),[](char c){return c>='0'&&c<='9';}),"noncanonical decimal");GEN a=strtoi(s.c_str());need(cmpii(a,p)<0,"noncanonical residue");return a;}
GEN scalar(const J& j,GEN p){return gmodulo(integer(j,p),p);}
GEN base(const J& j,GEN p){need(j.is_array()&&j.size()==5,"extension length");for(size_t i=1;i<5;++i)need(j[i]=="0","base-field input required");return scalar(j[0],p);}
GEN point(const J& j,GEN p){if(j.is_null())return mkvec(gen_0);need(j.is_array()&&j.size()==2,"point shape");return mkvec2(base(j[0],p),base(j[1],p));}
J json_point(GEN q){if(lg(q)==2)return nullptr;return J::array({J::array({decimal(gel(q,1)),"0","0","0","0"}),J::array({decimal(gel(q,2)),"0","0","0","0"})});}
GEN polynomial(const J& j,GEN p,size_t size){need(j.is_array()&&j.size()==size,"coefficient count");GEN v=cgetg(size+1,t_VEC);for(size_t i=0;i<size;++i)gel(v,i+1)=scalar(j[i],p);return RgV_to_RgX(v,0);}
J json_poly(GEN a){J out=J::array();for(long i=0;i<=degpol(a);++i)out.push_back(decimal(polcoef(a,i,0)));return out;}
GEN checked_apply(GEN e,GEN map,GEN q){need(gequal1(ellisoncurve(e,q)),"off-curve input");return ellisogenyapply(map,q);}
J toy(){
    pari_sp start=avma;GEN p=stoi(7),e=ellinit(mkvec2(gen_0,gen_1),p,DEFAULTPREC);
    GEN d=gmul(gmodulo(gen_1,p),pol_x(0));GEN result=ellisogeny(e,d,0,0,1),map=gel(result,2),target=ellinit(gel(result,1),p,DEFAULTPREC);
    GEN expected=gp_read_str("[Mod(1,7)*(x^3+4),Mod(1,7)*y*(x^3+6),Mod(1,7)*x]");
    need(gequal(map,expected),"toy explicit map");need(gequal0(gel(gel(result,1),4))&&gequal(gel(gel(result,1),5),gmodulo(stoi(1),p)),"toy codomain");
    std::vector<GEN> points{mkvec(gen_0)};
    for(long x=0;x<7;++x)for(long y=0;y<7;++y){GEN q=mkvec2(gmodulo(stoi(x),p),gmodulo(stoi(y),p));if(gequal1(ellisoncurve(e,q)))points.push_back(q);}
    need(points.size()==12,"toy census");unsigned pairs=0;
    for(GEN u:points){GEN fu=checked_apply(e,map,u);need(gequal1(ellisoncurve(target,fu)),"toy codomain point");for(GEN v:points){need(gequal(checked_apply(e,map,elladd(e,u,v)),elladd(target,fu,checked_apply(e,map,v))),"toy homomorphism");++pairs;}}
    need(lg(checked_apply(e,map,mkvec2(gmodulo(gen_0,p),gmodulo(gen_1,p))))==2,"toy kernel");
    J out{{"points",points.size()},{"ordered_additive_pairs",pairs},{"explicit_map",true},{"kernel_pole",true}};set_avma(start);return out;
}
void qualify(const J& ref,const J& saved,const J& replay,J& out){
    auto check=[&](const std::string& n,bool b){out["checks"][n]=b;need(b,n);};
    GEN p=strtoi("6277101735386680763835789423207666416083908700390324961279");
    GEN order=strtoi("6277101735386680763835789423176059013767194773182842284081");
    GEN a=subis(p,3),b=strtoi("2455155546008943817740293915197451784769108058161191238065");
    check("fixed_standard_source",ref.at("p")==decimal(p)&&ref.at("r")==decimal(order)&&gequal(base(ref.at("source").at("a"),p),gmodulo(a,p))&&gequal(base(ref.at("source").at("b"),p),gmodulo(b,p)));
    GEN e=ellinit(mkvec2(a,b),p,DEFAULTPREC);
    const J& cert=saved.at("rational_certificate");GEN d=polynomial(cert.at("D"),p,156),n=polynomial(cert.at("N"),p,312),m=polynomial(cert.at("M"),p,466);
    // Only D and the source curve are supplied to the external constructor.
    GEN result=ellisogeny(e,d,0,0,1),target_coeff=gel(result,1),map=gel(result,2);
    check("codomain_matches",gequal0(gel(target_coeff,1))&&gequal0(gel(target_coeff,2))&&gequal0(gel(target_coeff,3))&&gequal(gel(target_coeff,4),base(ref.at("codomain").at("a"),p))&&gequal(gel(target_coeff,5),base(ref.at("codomain").at("b"),p)));
    check("kernel_polynomial_matches",gequal(gel(map,3),d));check("x_numerator_matches",gequal(gel(map,1),n));
    check("y_numerator_matches",gequal(gel(map,2),gmul(m,pol_x(1))));
    check("full_map_matches",gequal(map,mkvec3(n,gmul(m,pol_x(1)),d)));
    GEN target=ellinit(target_coeff,p,DEFAULTPREC);
    GEN g=mkvec2(gmodulo(strtoi("602046282375688656758213480587526111916698976636884684818"),p),gmodulo(strtoi("174050332293622031404857552280219410364023488927386650641"),p));
    check("source_generator_order",gequal1(ellisoncurve(e,g))&&lg(ellmul(e,g,order))==2);
    GEN image_g=checked_apply(e,map,g);check("target_image_order",lg(image_g)==3&&lg(ellmul(target,image_g,order))==2);
    out["constructed"]={{"D",json_poly(gel(map,3))},{"N",json_poly(gel(map,1))},{"M",json_poly(gsubst(gel(map,2),1,gen_1))},{"target_a",decimal(gel(target_coeff,4))},{"target_b",decimal(gel(target_coeff,5))}};
    std::set<std::pair<unsigned,int>> labels;const std::set<unsigned> allowed{1,2,3,5,8,13,17,19,23,31,47,89,127,257};
    out["stored_outputs"]=J::array();const auto& fixtures=saved.at("qualification").at("fixtures");need(fixtures.size()==28,"stored fixture count");
    for(const auto& f:fixtures){pari_sp checkpoint=avma;unsigned k=f.at("public_fixture_scalar");int sign=f.at("sign");need(allowed.count(k)&&(sign==1||sign==-1)&&labels.emplace(k,sign).second,"stored label");GEN q=point(f.at("input"),p),expected=point(f.at("output"),p);need(gequal(q,ellmul(e,g,stoi(long(k)*sign))),"stored scalar input");GEN actual=checked_apply(e,map,q);need(gequal(actual,expected)&&gequal1(ellisoncurve(target,actual)),"stored output equality");out["stored_outputs"].push_back({{"scalar",k},{"sign",sign},{"output",json_point(actual)}});set_avma(checkpoint);}
    check("signed_stored_fixtures_28",labels.size()==28);
    labels.clear();out["additional_outputs"]=J::array();const std::set<unsigned> extra{512,1024,4093,65537,104729,1000003};const auto& fresh=replay.at("fresh_outputs");need(fresh.size()==12,"additional count");
    for(const auto& f:fresh){pari_sp checkpoint=avma;unsigned k=f.at("scalar");int sign=f.at("sign");need(extra.count(k)&&(sign==1||sign==-1)&&labels.emplace(k,sign).second,"additional label");GEN q=point(f.at("input"),p),expected=point(f.at("output"),p);need(gequal(q,ellmul(e,g,stoi(long(k)*sign))),"additional scalar input");GEN actual=checked_apply(e,map,q);need(gequal(actual,expected)&&gequal1(ellisoncurve(target,actual)),"additional output equality");out["additional_outputs"].push_back({{"scalar",k},{"sign",sign},{"output",json_point(actual)}});set_avma(checkpoint);}
    check("additional_signed_fixtures_12",labels.size()==12);
    check("infinity",lg(checked_apply(e,map,mkvec(gen_0)))==2);
    for(long i=1;i<=8;++i){pari_sp checkpoint=avma;GEN u=ellmul(e,g,stoi(i)),v=ellmul(e,g,stoi(i+19));need(gequal(checked_apply(e,map,elladd(e,u,v)),elladd(target,checked_apply(e,map,u),checked_apply(e,map,v))),"additive pair");set_avma(checkpoint);}check("additive_pairs_8",true);
    check("negated_y_map_rejected",!gequal(map,mkvec3(n,gneg(gmul(m,pol_x(1))),d)));
    GEN bad=mkvec2(gel(image_g,1),gadd(gel(image_g,2),gen_1));check("mutated_saved_output_rejected",!gequal(image_g,bad));
    bool rejected=false;try{scalar(decimal(p),p);}catch(const std::runtime_error&){rejected=true;}check("noncanonical_input_rejected",rejected);
    rejected=false;try{checked_apply(e,map,mkvec2(gel(g,1),gadd(gel(g,2),gen_1)));}catch(const std::runtime_error&){rejected=true;}check("off_curve_input_rejected",rejected);
}
int main(int argc,char** argv){
    pari_init(256UL*1024*1024,1000000);J out{{"schema","p192-degree311-pari-qualification/v1"},{"backend","PARI"},{"version",decimal(pari_version())},{"compiler",__VERSION__},{"scope","external library implementation; same author/host; correctness only"}};
    auto start=std::chrono::steady_clock::now();int code=0;
    try{out["toy_tests"]=toy();if(argc==2&&std::string(argv[1])=="--self-test"){out["status"]="toy_tests_passed";std::cout<<out.dump(2)<<'\n';pari_close();return 0;}need(argc==5,"usage: qualify REFERENCE POLYNOMIAL GMP_REPLAY OUTPUT");std::string ref=bytes(argv[1]),saved=bytes(argv[2]),replay=bytes(argv[3]);out["input_sha256"]={{"reference",digest(ref)},{"polynomial",digest(saved)},{"gmp_replay",digest(replay)}};qualify(J::parse(ref),J::parse(saved),J::parse(replay),out);out["status"]="all_qualification_checks_passed";}catch(const std::exception& e){out["status"]="failed";out["error"]=e.what();code=1;}
    rusage usage{};getrusage(RUSAGE_SELF,&usage);out["resources"]={{"wall_ns",std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-start).count()},{"max_rss_kib",usage.ru_maxrss},{"scope","whole correctness process; not query timing"}};
    if(argc==5){std::ofstream file(argv[4]);need(bool(file),"result file");file<<out.dump(2)<<'\n';}else std::cout<<out.dump(2)<<'\n';if(code)std::cerr<<out.value("error",std::string("failure"))<<'\n';pari_close();return code;
}
