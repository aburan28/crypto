// GPL-2.0-or-later (links PARI). Native bridge; preserves prior GMP arithmetic.
#define main p192_saved_gmp_replay_main
#include "../replay/replay.cpp"
#undef main
#include <pari/pari.h>
#include <openssl/ec.h>
#include <openssl/obj_mac.h>
#include <array>
#include <cstring>
#include <memory>
#include <time.h>

using Encoded=std::array<unsigned char,49>;
static_assert(sizeof(unsigned long)==8,"This bridge pins 64-bit PARI limbs");
static std::string bridge_error,bridge_info;
static uint64_t cpu_clock(){timespec ts{};require(clock_gettime(CLOCK_THREAD_CPUTIME_ID,&ts)==0,"thread clock");return uint64_t(ts.tv_sec)*1000000000ULL+ts.tv_nsec;}
template<class Fn> void timed(J& stages,const std::string& name,Fn fn){auto c=cpu_clock();auto w=std::chrono::steady_clock::now();fn();stages.push_back({{"stage",name},{"thread_cpu_ns",cpu_clock()-c},{"wall_ns",std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-w).count()}});}
static void canonical(const Point& q,const Field& f){if(q.infinity)return;for(const P* v:{&q.x,&q.y})require(v->size()<=1&&(v->empty()||((*v)[0]>=0&&(*v)[0]<f.r.p)),"canonical base-field point required");}
static Encoded encode_gmp(const Point& q,const Field& f){Encoded out{};if(q.infinity)return out;canonical(q,f);out[0]=4;for(size_t i=0;i<2;++i){Z z=f.base(i?q.y:q.x);unsigned char tmp[24]{};size_t n=0;mpz_export(tmp,&n,1,1,1,0,z.get_mpz_t());require(n<=24,"GMP encoding overflow");std::memcpy(out.data()+1+i*24+24-n,tmp,n);}return out;}
static Encoded encode_pari(GEN q){Encoded out{};if(lg(q)==2)return out;require(lg(q)==3,"PARI point shape");out[0]=4;for(size_t i=0;i<2;++i){GEN z=liftint(gel(q,i+1));require(typ(z)==t_INT&&signe(z)>=0,"PARI coordinate type");for(size_t limb=0;limb<3;++limb){unsigned long w=itou(remi2n(z,64));for(size_t j=0;j<8;++j)out[1+i*24+23-(limb*8+j)]=static_cast<unsigned char>(w>>(j*8));z=shifti(z,-64);}require(gequal0(z),"PARI encoding overflow");}return out;}
static GEN as_gen(const Z& z){return strtoi(z.get_str().c_str());}
static GEN as_poly(const P& coefficients,GEN p){GEN v=cgetg(coefficients.size()+1,t_VEC);for(size_t i=0;i<coefficients.size();++i)gel(v,i+1)=gmodulo(as_gen(coefficients[i]),p);return RgV_to_RgX(v,0);}
static GEN as_point(const Point& q,const Field& f,GEN p){if(q.infinity)return mkvec(gen_0);canonical(q,f);return mkvec2(gmodulo(as_gen(f.base(q.x)),p),gmodulo(as_gen(f.base(q.y)),p));}
static void pari_canonical(GEN q,GEN p){if(lg(q)==2)return;require(lg(q)==3,"PARI point shape");for(long i=1;i<=2;++i){GEN z=liftint(gel(q,i));require(typ(z)==t_INT&&signe(z)>=0&&cmpii(z,p)<0,"PARI canonical residue");}}
static J native_toys(){
    J gmp=self_test();pari_sp mark=avma;
    GEN e=ellinit(mkvec2(gen_0,gen_1),stoi(7),DEFAULTPREC),d=gmul(gmodulo(gen_1,stoi(7)),pol_x(0));
    GEN result=ellisogeny(e,d,0,0,1),m=gel(result,2),target=ellinit(gel(result,1),stoi(7),DEFAULTPREC);
    require(gequal(m,gp_read_str("[Mod(1,7)*(x^3+4),Mod(1,7)*y*(x^3+6),Mod(1,7)*x]")),"PARI toy map");
    std::vector<GEN> points{mkvec(gen_0)};for(long x=0;x<7;++x)for(long y=0;y<7;++y){GEN q=mkvec2(gmodulo(stoi(x),stoi(7)),gmodulo(stoi(y),stoi(7)));if(gequal1(ellisoncurve(e,q)))points.push_back(q);}
    require(points.size()==12,"PARI toy census");unsigned pairs=0;for(GEN u:points)for(GEN v:points){require(gequal(ellisogenyapply(m,elladd(e,u,v)),elladd(target,ellisogenyapply(m,u),ellisogenyapply(m,v))),"PARI toy additivity");++pairs;}
    Field f{{Z("6277101735386680763835789423207666416083908700390324961279")},P{-8,-1,0,0,0,1}};unsigned encoding=0;
    std::vector<Z> cases{Z(0),Z(1),Z(255),Z(256),Z("18446744073709551615"),Z("18446744073709551616"),Z("3138550867693340381917894711603833208051177722232017256448"),f.r.p-1};
    for(const Z& x:cases){Point q{false,f.scalar(x),f.scalar(f.r.p-1-x)};GEN g=as_point(q,f,as_gen(f.r.p));require(encode_gmp(q,f)==encode_pari(g),"192-bit byte encoding");++encoding;}
    require(encode_gmp({},f)==encode_pari(mkvec(gen_0)),"infinity encoding");set_avma(mark);
    return {{"gmp",gmp},{"pari_points",12},{"pari_additive_pairs",pairs},{"encoding_boundary_cases",encoding},{"infinity_encoding",true}};
}
struct NativeContext {
    Field f;Curve e;std::unique_ptr<Map> map;std::vector<Point> inputs;std::vector<Encoded> expected;std::vector<GEN> pari_inputs;
    GEN prime=nullptr,pari_curve=nullptr,pari_target=nullptr,pari_map=nullptr,pari_addend=nullptr;
    Point addend;
    EC_GROUP* ssl_group=nullptr;BN_CTX* ssl_ctx=nullptr;EC_POINT* ssl_addend=nullptr;
    std::vector<EC_POINT*> ssl_inputs,ssl_outputs;
    J info;
    NativeContext(const J& reference,const J& polynomial,const J& replay):
      f{{Z("6277101735386680763835789423207666416083908700390324961279")},P{}},e{f,f.r.p-3,Z("2455155546008943817740293915197451784769108058161191238065")} {
      f.modulus=P{f.r.p-8,f.r.p-1,0,0,0,1};info["setup_stages"]=J::array();auto& stages=info["setup_stages"];
      timed(stages,"gmp_field_and_source_validation",[&]{require(f.irreducible_prime_degree()&&e.nonsingular(),"GMP field/source");});
      timed(stages,"gmp_kernel_D_N_M_construction",[&]{map=std::make_unique<Map>(e,point(reference.at("kernel").at("generator"),f),311);});
      timed(stages,"gmp_certificate_validation",[&]{const J& c=polynomial.at("rational_certificate");require(map->d==poly(c.at("D"),f.r.p,156)&&map->n==poly(c.at("N"),f.r.p,312)&&map->m==poly(c.at("M"),f.r.p,466),"GMP coefficients");require(map->identity(map->d,map->n,map->m,map->target_a,map->target_b)&&map->normalized(map->d,map->n,map->m),"GMP identity/normalization");});
      timed(stages,"gmp_fixture_import",[&]{for(const auto& row:polynomial.at("qualification").at("fixtures")){inputs.push_back(point(row.at("input"),f));expected.push_back(encode_gmp(point(row.at("output"),f),f));}for(const auto& row:replay.at("fresh_outputs")){inputs.push_back(point(row.at("input"),f));expected.push_back(encode_gmp(point(row.at("output"),f),f));}require(inputs.size()==40,"40 fixtures");});
      GEN kernel=nullptr;
      timed(stages,"pari_field_curve_and_D_import",[&]{prime=as_gen(f.r.p);pari_curve=ellinit(mkvec2(as_gen(e.a),as_gen(e.b)),prime,DEFAULTPREC);kernel=as_poly(map->d,prime);});
      timed(stages,"pari_rational_map_construction_from_D",[&]{GEN result=ellisogeny(pari_curve,kernel,0,0,1);pari_map=gel(result,2);pari_target=ellinit(gel(result,1),prime,DEFAULTPREC);});
      timed(stages,"pari_coefficients_and_fixture_import",[&]{require(gequal(gel(pari_map,3),kernel)&&gequal(gel(pari_map,1),as_poly(map->n,prime))&&gequal(gel(pari_map,2),gmul(as_poly(map->m,prime),pol_x(1))),"PARI coefficients");require(gequal(ell_get_a4(pari_target),gmodulo(as_gen(map->target_a),prime))&&gequal(ell_get_a6(pari_target),gmodulo(as_gen(map->target_b),prime)),"PARI target");for(const auto& q:inputs)pari_inputs.push_back(as_point(q,f,prime));});
      timed(stages,"addition_reference_contexts",[&]{
        for(const auto& row:polynomial.at("qualification").at("fixtures"))if(row.at("public_fixture_scalar")==17&&row.at("sign")==1)addend=point(row.at("input"),f);
        require(!addend.infinity&&e.on(addend),"fixed addend");pari_addend=as_point(addend,f,prime);
        ssl_group=EC_GROUP_new_by_curve_name(NID_X9_62_prime192v1);ssl_ctx=BN_CTX_new();require(ssl_group&&ssl_ctx,"OpenSSL context");
        auto import=[&](const Point& q){EC_POINT* p=EC_POINT_new(ssl_group);require(p,"OpenSSL point");Encoded bytes=encode_gmp(q,f);require(EC_POINT_oct2point(ssl_group,p,bytes.data(),q.infinity?1:49,ssl_ctx)==1,"OpenSSL import");return p;};
        ssl_addend=import(addend);for(const auto& q:inputs){ssl_inputs.push_back(import(q));EC_POINT* out=EC_POINT_new(ssl_group);require(out,"OpenSSL output");ssl_outputs.push_back(out);}
      });
      info["fixture_count"]=inputs.size();info["gmp_version"]=gmp_version;info["pari_version"]=PARIVERSION;info["compiler"]=__VERSION__;info["coefficients_checked"]=true;
      info["openssl_version"]=OpenSSL_version(0);
    }
    ~NativeContext(){for(auto p:ssl_inputs)EC_POINT_free(p);for(auto p:ssl_outputs)EC_POINT_free(p);EC_POINT_free(ssl_addend);BN_CTX_free(ssl_ctx);EC_GROUP_free(ssl_group);}
    Encoded apply(unsigned family,unsigned i){
      require(i<inputs.size(),"fixture index");if(family<2){canonical(inputs[i],f);Point q=family==0?map->direct(inputs[i]):map->evaluate(inputs[i]);return encode_gmp(q,f);}
      if(family==3){canonical(inputs[i],f);require(e.on(inputs[i]),"GMP addition input");Point q=e.add(inputs[i],addend);require(e.on(q),"GMP addition output");return encode_gmp(q,f);}
      if(family==5){canonical(inputs[i],f);require(EC_POINT_is_on_curve(ssl_group,ssl_inputs[i],ssl_ctx)==1,"OpenSSL source guard");require(EC_POINT_add(ssl_group,ssl_outputs[i],ssl_inputs[i],ssl_addend,ssl_ctx)==1,"OpenSSL addition");require(EC_POINT_is_on_curve(ssl_group,ssl_outputs[i],ssl_ctx)==1,"OpenSSL output guard");Encoded out{};size_t n=EC_POINT_point2oct(ssl_group,ssl_outputs[i],POINT_CONVERSION_UNCOMPRESSED,out.data(),49,ssl_ctx);require(n==1||n==49,"OpenSSL encoding");return out;}
      require(family==2||family==4,"external family");pari_sp mark=avma;GEN q=pari_inputs[i];pari_canonical(q,prime);require(gequal1(ellisoncurve(pari_curve,q)),"PARI source guard");GEN r=family==2?ellisogenyapply(pari_map,q):elladd(pari_curve,q,pari_addend);require(gequal1(ellisoncurve(family==2?pari_target:pari_curve,r)),"PARI target guard");Encoded out=encode_pari(r);set_avma(mark);return out;
    }
};
static std::unique_ptr<NativeContext> context;
extern "C" const char* ext_error(){return bridge_error.c_str();}
extern "C" const char* ext_info(){return bridge_info.c_str();}
extern "C" int ext_self_test(){try{pari_init(256UL*1024*1024,1000000);bridge_info=native_toys().dump();pari_close();return 1;}catch(const std::exception& e){bridge_error=e.what();return 0;}}
extern "C" int ext_prepare(const char* reference,const char* polynomial,const char* replay){try{pari_init(256UL*1024*1024,1000000);J toys=native_toys();auto a=read_bytes(reference),b=read_bytes(polynomial),c=read_bytes(replay);context=std::make_unique<NativeContext>(J::parse(a),J::parse(b),J::parse(c));context->info["toy_controls"]=toys;context->info["input_sha256"]={{"reference",sha256(a)},{"polynomial",sha256(b)},{"gmp_replay",sha256(c)}};bridge_info=context->info.dump();return 1;}catch(const std::exception& e){bridge_error=e.what();return 0;}}
extern "C" int ext_batch(unsigned family,const unsigned* indices,size_t count,size_t sweeps,unsigned char* out){try{require(context&&count>0&&sweeps>0,"batch inputs");for(size_t s=0;s<sweeps;++s)for(size_t i=0;i<count;++i){Encoded q=context->apply(family,indices[i]);std::memcpy(out+i*49,q.data(),49);}return 1;}catch(const std::exception& e){bridge_error=e.what();return 0;}}
extern "C" void ext_finish(){context.reset();pari_close();}
