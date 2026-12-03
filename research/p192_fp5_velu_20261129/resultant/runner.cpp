// SPDX-License-Identifier: GPL-3.0-or-later
#include "../external/bridge.cpp"
#undef ulong // PARI and FLINT both publish this macro; both are 64-bit here.
#include "flint_jet.hpp"
#include <fstream>
#include <map>
#include <numeric>

static J qualify_toy(const Field& f,const Curve& e,const Point& k,unsigned ell){
    rjet::Context c(f);rjet::Resultant fast(e,k,ell,c);Map slow(e,k,ell);
    require(fast.target_a==slow.target_a&&fast.target_b==slow.target_b,"toy target equality");
    std::vector<rjet::FE> d;for(const auto& a:slow.d)d.emplace_back(c,f.scalar(a));
    Field base{{f.r.p},P{0,1}};rjet::Context bc(base);std::vector<rjet::FE> bd;for(const auto& a:slow.d)bd.emplace_back(bc,f.scalar(a));
    rjet::Formula bf(bc,ell,e,fast.s1.base(),fast.target_a,fast.target_b);
    size_t jets=0,points=0,poles=0;
    for(long x=0;x<f.r.p.get_si();++x){rjet::FE xx(c,x);auto fj=fast.evaluate(xx);require(fj==rjet::horner(d,xx),"toy base jets");auto bj=rjet::horner(bd,rjet::FE(bc,x));for(size_t i=0;i<4;++i)require(fj[i].base()==bj[i].base(),"degree-one field jets");++jets;
      for(long y=0;y<f.r.p.get_si();++y){Point q{false,f.scalar(Z(x)),f.scalar(Z(y))};if(e.on(q)){Point expected=slow.direct(q);require(fast.apply(q)==expected,"toy full signed image");auto out=bf.image(rjet::FPoint(bc,q),bj);require(bf.on(out,true)&&Point{out.infinity,out.x.coefficients(),out.y.coefficients()}==expected,"degree-one field signed image");++points;}}}
    for(const auto& q:slow.kernel){rjet::FE x(c,q.x);require(fast.evaluate(x)==rjet::horner(d,x),"toy pole jets");require(fast.apply(q).infinity,"toy pole to infinity");++poles;}
    for(long v=0;v<f.r.p.get_si();++v){rjet::FE x(c,P{Z(v),Z(1)});require(fast.evaluate(x)==rjet::horner(d,x),"toy extension jets");++jets;}
    require(fast.apply({}).infinity,"toy infinity");
    require(rejects([&]{rjet::Resultant wrong(e,k,ell==3?5:3,c);}),"wrong kernel order rejected");
    require(rejects([&]{rjet::Resultant wrong(e,k,9,c);}),"composite degree rejected");
    require(rejects([&]{rjet::Resultant wrong(e,{},ell,c);}),"infinite kernel rejected");
    return {{"p",f.r.p.get_str()},{"degree",ell},{"base_points",points},{"jet_abscissas",jets},{"kernel_poles",poles},{"I",fast.I},{"J",fast.Jj},{"K",fast.K},{"target_a",fast.target_a.get_str()},{"target_b",fast.target_b.get_str()}};
}
static J toys(){
    J result=J::array();Field f7{{Z(7)},P{1,0,1}};Curve e7{f7,0,1};result.push_back(qualify_toy(f7,e7,{false,P{},P{1}},3));
    Field f71{{Z(71)},P{1,0,1}};require(f71.irreducible_prime_degree(),"toy irreducible");Curve e71{f71,5,5};
    result.push_back(qualify_toy(f71,e71,{false,P{4},P{35}},19));
    rjet::Context c(f71);Point kernel;
    for(long v=0;v<71&&kernel.infinity;++v){rjet::FE x(c,P{Z(v),Z(1)}),rhs=x*x*x+x.scale(5)+rjet::FE(c,5),y(c);
      if(fq_sqrt(y.v,rhs.v,c.v)){Point q{false,x.coefficients(),y.coefficients()};q=e71.times(q,Z(171));if(!q.infinity&&e71.times(q,Z(29)).infinity)kernel=q;}}
    require(!kernel.infinity&&(kernel.x.size()>1||kernel.y.size()>1),"extension toy kernel");
    result.push_back(qualify_toy(f71,e71,kernel,29));return result;
}

static const std::array<std::string,8> families={"flint_resultant_fp5","flint_horner_fp5","flint_horner_fp","gmp_rational","pari","gmp_affine","pari_affine","openssl_affine"};
static const std::array<size_t,8> minimum_calls={32,128,256,512,512,4096,4096,4096};
static const std::array<std::string,3> workloads={"single","legacy6","signed40"};
static const std::array<std::string,2> clocks={"thread_cpu_ns_per_call","wall_ns_per_call"};
static J statistics(std::vector<double> v){require(v.size()==9,"nine samples");std::sort(v.begin(),v.end());return {{"n",9},{"min",v.front()},{"median",v[4]},{"max",v.back()}};}
static Encoded encode_flint(const rjet::FPoint& q){Encoded out{};if(q.infinity)return out;out[0]=4;
    for(size_t i=0;i<2;++i){Z z=(i?q.y:q.x).base();unsigned char bytes[24]{};size_t count=0;mpz_export(bytes,&count,1,1,1,0,z.get_mpz_t());require(count<=24,"FLINT output encoding width");std::memcpy(out.data()+1+i*24+24-count,bytes,count);}return out;
}
struct Study {
    NativeContext& n;rjet::Context c5;Field f1;rjet::Context c1;
    std::unique_ptr<rjet::Resultant> fast;std::unique_ptr<rjet::Formula> formula5,formula1;
    std::vector<rjet::FE> d5,d1;std::vector<rjet::FPoint> q5,q1;J setup=J::array();
    Study(NativeContext& native,const Point& k):n(native),c5(n.f),f1{{n.f.r.p},P{0,1}},c1(f1){
      timed(setup,"flint_resultant_from_kernel_with_reciprocal_target",[&]{fast=std::make_unique<rjet::Resultant>(n.e,k,311,c5);});
      timed(setup,"flint_full_point_formula_and_D_fixture_import",[&]{
        formula5=std::make_unique<rjet::Formula>(c5,311,n.e,fast->s1.base(),fast->target_a,fast->target_b);
        formula1=std::make_unique<rjet::Formula>(c1,311,n.e,fast->s1.base(),fast->target_a,fast->target_b);
        for(const auto& v:n.map->d){d5.emplace_back(c5,n.f.scalar(v));d1.emplace_back(c1,n.f.scalar(v));}
        for(const auto& q:n.inputs){q5.emplace_back(c5,q);q1.emplace_back(c1,q);}
      });
    }
    Encoded apply(unsigned family,unsigned i)const{
        require(i<n.inputs.size(),"study fixture index");
        if(family>=3){static const unsigned codes[]={1,2,3,4,5};return n.apply(codes[family-3],i);}
        canonical(n.inputs[i],n.f);const auto& formula=family==2?*formula1:*formula5;const auto& q=family==2?q1[i]:q5[i];
        require(formula.on(q),"FLINT source guard");if(q.infinity)return Encoded{};
        auto jets=family==0?fast->evaluate(q.x):rjet::horner(family==2?d1:d5,q.x);
        auto out=formula.image(q,jets);require(formula.on(out,true),"FLINT target guard");return encode_flint(out);
    }
    J qualify(const Point& k)const{
        require(fast->target_a==n.map->target_a&&fast->target_b==n.map->target_b,"P192 reciprocal target equality");
        require(fast->s1.base()==n.f.r.mod(-n.map->d[154]),"P192 root sum");
        size_t jets=0;for(const auto& q:n.inputs){rjet::FE x(c5,q.x);require(fast->evaluate(x)==rjet::horner(d5,x),"P192 fixture jet equality");++jets;}
        for(const auto& q:n.map->kernel){rjet::FE x(c5,q.x);auto d=fast->evaluate(x);require(d==rjet::horner(d5,x)&&d[0].zero(),"P192 kernel jet equality");require(fast->apply(q).infinity,"P192 kernel infinity");++jets;}
        for(unsigned i=0;i<32;++i){rjet::FE x(c5,P{Z(i),Z(1),Z(i*i+1)});require(fast->evaluate(x)==rjet::horner(d5,x),"P192 extension jet equality");++jets;}
        // Each quadratic factor must be the correct pair (I-J,I+J), up to F0.
        size_t pairs=0;for(size_t i=0;i<fast->I.size();++i)for(size_t j=0;j<fast->Jj.size();++j){
          auto qm=n.e.times(k,Z(fast->I[i]-fast->Jj[j])),qp=n.e.times(k,Z(fast->I[i]+fast->Jj[j]));
          rjet::FE xm(c5,qm.x),xp(c5,qp.x),f0(c5),f1(c5),f2(c5);
          fq_poly_evaluate_fq(f0.v,fast->factors[j][0].v,fast->xi[i].v,c5.v);
          fq_poly_evaluate_fq(f1.v,fast->factors[j][1].v,fast->xi[i].v,c5.v);
          fq_poly_evaluate_fq(f2.v,fast->factors[j][2].v,fast->xi[i].v,c5.v);
          require(!f0.zero()&&f1==-(f0*(xm+xp))&&f2==f0*xm*xp,"P192 exact pair factor");++pairs;
        }
        for(unsigned i=0;i<40;++i)for(unsigned f=0;f<8;++f){Encoded expected=f<5?n.expected[i]:n.apply(3,i);require(apply(f,i)==expected,"P192 signed full output equality");}
        require(fast->apply({}).infinity,"P192 infinity");
        Point invalid=n.inputs[0];invalid.y=n.f.add(invalid.y,P{1});require(!n.e.on(invalid)&&rejects([&]{fast->apply(invalid);}),"invalid point rejected");
        Point noncanonical=n.inputs[0];noncanonical.x[0]+=n.f.r.p;require(rejects([&]{canonical(noncanonical,n.f);}),"noncanonical input rejected");
        require(rejects([&]{canonical(k,n.f);}),"extension point rejected by base API");
        auto d=fast->evaluate(q5[0].x),bad=d;bad[1]=bad[1]+rjet::FE(c5,1);require(encode_flint(formula5->image(q5[0],bad))!=n.expected[0],"mutated derivative detected");
        auto flipped=formula5->image(q5[0],d);flipped.y=-flipped.y;require(formula5->on(flipped,true)&&encode_flint(flipped)!=n.expected[0],"signed-output control detects negation");
        return {{"passed",true},{"jet_abscissas",jets},{"kernel_points",310},{"exact_quadratic_pairs",pairs},{"full_signed_fixtures",40},{"map_families",5},{"addition_families",3},{"I",fast->I},{"J",fast->Jj},{"K",fast->K},{"target_a",fast->target_a.get_str()},{"target_b",fast->target_b.get_str()},{"negative_controls",{"off_curve","noncanonical","extension_input","mutated_derivative","sign_flip"}}};
    }
};
static void measure(const std::string& output,const std::string& samples,bool qualification_only){
    J result={{"schema","degree311-resultant-matrix/v1"},{"flint_header_version",FLINT_VERSION},{"flint_debian_package_version","3.1.3-2"},{"compiler",__VERSION__},{"toys",toys()}};
    auto ref=read_bytes("runs/local-20261129T1954Z/result.json"),pol=read_bytes("basefield/local-20261129-a/result.json"),rep=read_bytes("replay/runs/local-20261129-a/result.json");
    require(sha256(ref)=="d805fd0a3622d05bcb5a661f01fff412eefbf1a8d266b0680b6daac3438d1183"&&sha256(pol)=="b58aef592d824ad512826d7e0b79240869fad180bd16c4dd237f6d613d6f5b60"&&sha256(rep)=="264293c97014c4a057bd93170e711f6eee3bc36b10c505ead10c8ccfb80db76c","frozen fixture hashes");
    result["setup"]=J::array();pari_init(256UL*1024*1024,1000000);
    {
      std::unique_ptr<NativeContext> native;std::unique_ptr<Study> study;
      timed(result["setup"],"native_reference_contexts",[&]{native=std::make_unique<NativeContext>(J::parse(ref),J::parse(pol),J::parse(rep));});
      Point kernel=point(J::parse(ref).at("kernel").at("generator"),native->f);
      timed(result["setup"],"flint_contexts_and_candidate",[&]{study=std::make_unique<Study>(*native,kernel);});
      result["reference_setup"]=native->info;result["flint_setup"]=study->setup;
      timed(result["setup"],"qualification",[&]{result["qualification"]=study->qualify(kernel);});
      std::ofstream incremental(samples);require(bool(incremental),"sample output");incremental<<J{{"setup",result}}.dump()<<'\n'<<std::flush;
      result["warmups"]=J::array();result["rounds"]=J::array();result["summary"]=J::array();result["aa_controls"]=J::array();result["paired_comparisons"]=J::array();
      if(!qualification_only){
        std::array<std::vector<unsigned>,3> indices={std::vector<unsigned>{0},std::vector<unsigned>{0,2,4,6,8,10},std::vector<unsigned>(40)};std::iota(indices[2].begin(),indices[2].end(),0);
        auto batch=[&](unsigned round,unsigned work,unsigned arm,bool warm){
          unsigned family=arm/2;size_t count=indices[work].size(),sweeps=(minimum_calls[family]+count-1)/count,calls=count*sweeps;
          std::vector<Encoded> last(count);auto cpu=cpu_clock();auto wall=std::chrono::steady_clock::now();
          for(size_t s=0;s<sweeps;++s)for(size_t i=0;i<count;++i)last[i]=study->apply(family,indices[work][i]);
          uint64_t cpu_ns=cpu_clock()-cpu;auto wall_ns=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-wall).count();
          for(size_t i=0;i<count;++i)require(last[i]==(family<5?native->expected[indices[work][i]]:native->apply(3,indices[work][i])),"timed output mismatch");
          J row={{"round",round},{"workload",workloads[work]},{"family",families[family]},{"arm",families[family]+(arm%2?"_b":"_a")},{"warmup",warm},{"input_count",count},{"sweeps",sweeps},{"calls",calls},{"thread_cpu_ns",cpu_ns},{"wall_ns",wall_ns},{clocks[0],double(cpu_ns)/calls},{clocks[1],double(wall_ns)/calls}};
          result[warm?"warmups":"rounds"].push_back(row);incremental<<row.dump()<<'\n'<<std::flush;
        };
        for(unsigned work=0;work<3;++work)for(unsigned arm=0;arm<16;++arm)batch(0,work,arm,true);
        for(unsigned round=0;round<9;++round)for(unsigned w=0;w<3;++w){unsigned work=(w+round)%3;for(unsigned pos=0;pos<16;++pos){unsigned a=(pos+round*3+w)%16;if((round+w)%2)a=15-a;batch(round,work,a,false);}}
        std::map<std::string,std::vector<double>> values;for(const auto& row:result["rounds"])for(const auto& clock:clocks){std::string key=row.at("workload").get<std::string>()+"/"+row.at("arm").get<std::string>()+"/"+clock;values[key].push_back(row.at(clock));}
        for(const auto& w:workloads)for(const auto& f:families)for(const auto& clock:clocks){
          auto a=values.at(w+"/"+f+"_a/"+clock),b=values.at(w+"/"+f+"_b/"+clock);std::vector<double> ratios;bool accepted=true;for(size_t i=0;i<9;++i){ratios.push_back(a[i]/b[i]);accepted=accepted&&ratios.back()>=.75&&ratios.back()<=1.25;}
          double med=statistics(ratios).at("median");accepted=accepted&&med>=.9&&med<=1.1;
          result["aa_controls"].push_back({{"workload",w},{"family",f},{"clock",clock},{"paired_ratios",ratios},{"summary",statistics(ratios)},{"accepted",accepted}});
          for(auto arm:{"_a","_b"})result["summary"].push_back({{"workload",w},{"family",f},{"arm",f+arm},{"clock",clock},{"summary",statistics(values.at(w+"/"+f+arm+"/"+clock))}});
        }
        for(const auto& w:workloads)for(unsigned fi=0;fi<5;++fi)for(const auto& reference:{std::string("pari"),std::string("gmp_rational"),std::string("flint_horner_fp5"),std::string("flint_horner_fp")})if(families[fi]!=reference)for(const auto& clock:clocks){
          std::vector<double> ratios;for(size_t i=0;i<9;++i)ratios.push_back(values.at(w+"/"+families[fi]+"_a/"+clock)[i]/values.at(w+"/"+reference+"_a/"+clock)[i]);
          bool aa=true;for(const auto& row:result["aa_controls"])if(row.at("workload")==w&&row.at("clock")==clock&&(row.at("family")==families[fi]||row.at("family")==reference))aa=aa&&row.at("accepted").get<bool>();
          result["paired_comparisons"].push_back({{"workload",w},{"family",families[fi]},{"reference",reference},{"clock",clock},{"paired_ratios",ratios},{"summary",statistics(ratios)},{"aa_controls_pass",aa}});
        }
      }
      std::ofstream out(output);require(bool(out),"result output");out<<result.dump(2)<<'\n';require(bool(out),"result write");
    }
    pari_close();
}
int main(int argc,char** argv){try{
    if(argc==2&&std::string(argv[1])=="--toys"){J out={{"schema","degree311-resultant-toys/v1"},{"flint_header_version",FLINT_VERSION},{"flint_debian_package_version","3.1.3-2"},{"compiler",__VERSION__},{"controls",toys()},{"passed",true}};std::cout<<out.dump(2)<<'\n';return 0;}
    require(argc==4&&(std::string(argv[1])=="--measure"||std::string(argv[1])=="--qualify"),"usage: runner --toys | --qualify|--measure RESULT SAMPLES");
    measure(argv[2],argv[3],std::string(argv[1])=="--qualify");return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
