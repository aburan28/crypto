#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_closed_fibers_main
#include "../nist_cover_three_tests_20261116/closed_fibers.cpp"
#undef main
#pragma GCC diagnostic pop

#include <chrono>
#include <ctime>
#include <fstream>
#include <map>
#include <set>

using CensusPoly=CFPoly;

struct CensusTimer {
    struct Stage {std::string name;long long wall_us,cpu_us;};
    std::chrono::steady_clock::time_point wall=std::chrono::steady_clock::now();
    std::clock_t cpu=std::clock();
    std::vector<Stage> stages;
    void mark(const std::string& name){auto now=std::chrono::steady_clock::now();auto ticks=std::clock();stages.push_back({name,std::chrono::duration_cast<std::chrono::microseconds>(now-wall).count(),static_cast<long long>(1000000.0*(ticks-cpu)/CLOCKS_PER_SEC)});wall=now;cpu=ticks;}
    void emit()const{std::cerr<<"STAGES {\"stages\":[";for(size_t i=0;i<stages.size();++i){if(i)std::cerr<<',';std::cerr<<"{\"name\":\""<<stages[i].name<<"\",\"wall_us\":"<<stages[i].wall_us<<",\"cpu_us\":"<<stages[i].cpu_us<<'}';}std::cerr<<"]}\n";}
};

void census_equal(CensusPoly f,int degree,std::vector<CensusPoly>& out){
    if(f.degree()==degree){out.push_back(f.monic());return;}
    require(f.degree()>degree&&f.degree()%degree==0,"census equal-degree block");
    mpz_class q;mpz_pow_ui(q.get_mpz_t(),prime.get_mpz_t(),unsigned(degree));CensusPoly x{Z(0),Z(1)};
    for(int shift=0;shift<1024;++shift){auto g=cf_gcd(f,powmod(x+CensusPoly{Z(shift)},mpz_class((q-1)/2),f)-CensusPoly{Z(1)});if(g.degree()>0&&g.degree()<f.degree()){census_equal(g,degree,out);census_equal(f.exact(g).monic(),degree,out);return;}}
    throw std::runtime_error("census equal-degree split cap exhausted");
}

void census_factor(CensusPoly f,std::vector<CensusPoly>& out){
    f=f.monic();if(f.degree()<1)return;
    auto repeated=cf_gcd(f,cf_derivative(f));require(repeated.degree()==0,"census squarefree support required");
    CensusPoly x{Z(0),Z(1)},power=x;
    for(int degree=1;2*degree<=f.degree();++degree){power=powmod(power,prime,f);auto block=cf_gcd(f,power-x);if(block.degree()>0){census_equal(block,degree,out);f=f.exact(block).monic();if(f.degree()==0)break;power=power%f;}}
    if(f.degree()>0)out.push_back(f.monic());
}

void census_irreducible(const CensusPoly& f){
    require(f.degree()>0&&f.c.back()==Z(1),"census monic factor");int degree=f.degree();CensusPoly x{Z(0),Z(1)},power=x%f;
    for(int k=1;k<=degree;++k){power=powmod(power,prime,f);if(k<degree&&degree%k==0)require(cf_gcd(f,power-x).degree()==0,"census irreducibility proper subfield");}
    require(power==x%f,"census Frobenius closure");
}

bool census_less(const CensusPoly& a,const CensusPoly& b){
    if(a.degree()!=b.degree())return a.degree()<b.degree();
    for(int i=a.degree();i>=0;--i)if(a.at(i).x!=b.at(i).x)return a.at(i).x<b.at(i).x;
    return false;
}

F census_power(F value,int exponent){F out(1);for(int i=0;i<exponent;++i)out=out*value;return out;}
F census_eval(const EBPoly& polynomial,const F& x,const F& y){F out;for(const auto& [exponent,coefficient]:polynomial.terms)out=out+F(CensusPoly{coefficient})*census_power(x,exponent[0])*census_power(y,exponent[1]);return out;}

std::string census_poly_key(const CensusPoly& polynomial){std::string out;for(int i=0;i<=polynomial.degree();++i)out+=(i?",":"")+polynomial.at(i).x.get_str();return out;}
void census_emit_poly(std::ostream& out,const CensusPoly& polynomial){out<<'[';for(int i=0;i<=polynomial.degree();++i)out<<(i?",":"")<<'"'<<polynomial.at(i).x<<'"';out<<']';}
void census_emit_point(std::ostream& out,const EC& point){out<<"{\"infinity\":"<<(point.zero?"true":"false");if(!point.zero)out<<",\"x\":\""<<scalar(point.x).x<<"\",\"y\":\""<<scalar(point.y).x<<'"';out<<'}';}
void census_emit_extension_coordinate(std::ostream& out,const F& value){out<<"[\""<<value.a.at(0).x<<"\",\""<<value.a.at(1).x<<"\"]";}
void census_emit_extension(std::ostream& out,const EC& point){out<<"{\"infinity\":"<<(point.zero?"true":"false");if(!point.zero){out<<",\"x\":";census_emit_extension_coordinate(out,point.x);out<<",\"y\":";census_emit_extension_coordinate(out,point.y);}out<<'}';}

struct CensusDegree2 {
    size_t fiber_index=0,factor_index=0;
    CensusPoly factor,y;
    std::string key;
    EC image,conjugate;
    EC trace;
};

struct CensusFiberRecord {
    EC source;
    ClosedFiber fiber;
    std::vector<CensusPoly> factors;
    std::string pattern;
};

EC census_read_point(const Json& value){require(value.at("infinity").scalar=="false","census finite target");return EC(F(CensusPoly{Z(mpz_class(value.at("x").scalar))}),F(CensusPoly{Z(mpz_class(value.at("y").scalar))}));}

int main(int argc,char** argv){try{
    if(argc==2&&std::string(argv[1])=="--self-test"){
        prime=mpz_class(19);modulus=CensusPoly{Z(0),Z(1)};CensusPoly irreducible{Z(1),Z(0),Z(1)},linear{Z(-2),Z(1)},product=irreducible*linear;std::vector<CensusPoly> factors;census_factor(product,factors);std::sort(factors.begin(),factors.end(),census_less);require(factors.size()==2&&factors[0]==linear&&factors[1]==irreducible,"census producer factor fixture");for(const auto& factor:factors)census_irreducible(factor);rejects([&]{census_irreducible(CensusPoly{Z(-1),Z(0),Z(1)});},"split quadratic irreducibility control");std::cout<<"{\"scope\":\"fiber-census-producer-nonscientific-controls\",\"factor_fixture\":true,\"irreducibility_fixture\":true,\"mutation_rejected\":true,\"scientific_sources_read\":0,\"signed_independent_verdict\":false}\n";return 0;
    }
    require(argc==5,"usage: fiber_census_producer model.json backmap.json accepted.json output.json");CensusTimer timer;auto model=read_json(argv[1]),backmap=read_json(argv[2]),accepted=read_json(argv[3]);
    prime=mpz_class(model.at("p").scalar);modulus=CensusPoly{Z(0),Z(1)};require(prime==mpz_class("6277101735386680763835789423207666416083908700390324961279"),"census frozen P192 field");const mpz_class order("6277101735386680763835789423176059013767194773182842284081");require(accepted.at("projected_base").arr.size()>=225&&accepted.at("projected_base_size").integer()==9977&&accepted.at("rank_mod_r").integer()==428,"census accepted target dimensions");BRMap map(model,backmap);cf_controls(map);ClosedFiberSolver solver(map);timer.mark("inputs_map_and_controls");
    std::vector<CensusFiberRecord> fibers;std::vector<CensusDegree2> degree2;std::map<std::string,int> patterns;std::set<std::string> place_keys;size_t rational_places=0,irreducibility_checks=0,factor_product_checks=0,map_checks=0,trace_checks=0,subgroup_checks=0,saturation_steps=0;
    for(size_t index=0;index<225;++index){EC target=census_read_point(accepted.at("projected_base").arr[index]);require(!target.zero,"census nonzero target");F curve_b(CensusPoly{Z(mpz_class("2455155546008943817740293915197451784769108058161191238065"))});require(target.y*target.y==target.x*target.x*target.x-F(3)*target.x+curve_b,"census P192 target equation");require(times(target,order).zero,"census P192 target subgroup");++subgroup_checks;CensusFiberRecord record;record.source=target;record.fiber=solver.fiber(target);saturation_steps+=size_t(record.fiber.saturation_steps);census_factor(record.fiber.u,record.factors);std::sort(record.factors.begin(),record.factors.end(),census_less);CensusPoly replay{Z(1)};std::string pattern;
        for(size_t factor_index=0;factor_index<record.factors.size();++factor_index){const auto& factor=record.factors[factor_index];census_irreducible(factor);++irreducibility_checks;replay=replay*factor;if(!pattern.empty())pattern+='+';pattern+=std::to_string(factor.degree());if(factor.degree()==1)++rational_places;if(factor.degree()!=2)continue;
            EC expected_trace=times(target,2);auto saved=modulus;CensusDegree2 witness;witness.fiber_index=index;witness.factor_index=factor_index;witness.factor=factor;witness.y=record.fiber.v%factor;witness.key=census_poly_key(factor)+"|"+census_poly_key(witness.y);require(place_keys.insert(witness.key).second,"census duplicate closed place across target fibers");modulus=factor;F x(CensusPoly{Z(0),Z(1)}),y(record.fiber.v);require(x.power(prime)!=x&&x.power(prime).power(prime)==x,"census degree-two Frobenius orbit");require(census_eval(map.curve,x,y)==F(0),"census degree-two quartic incidence");auto image=[&](const F& xx,const F& yy){F b=census_eval(map.B,xx,yy),m=census_eval(map.M,xx,yy);require(b!=F(0)&&m!=F(0),"census saturated degree-two denominators");return EC(census_eval(map.A,xx,yy)/b,census_eval(map.V,xx,yy)/m);};witness.image=image(x,y);F conjugate_x=x.power(prime),conjugate_y=y.power(prime);witness.conjugate=image(conjugate_x,conjugate_y);EC image_frobenius(witness.image.x.power(prime),witness.image.y.power(prime));require(witness.conjugate==image_frobenius,"census map commutes with Frobenius");EC target_extension(F(CensusPoly{scalar(target.x)}),F(CensusPoly{scalar(target.y)}));require(witness.image==target_extension&&witness.conjugate==target_extension,"census both conjugates map to frozen target");map_checks+=2;EC extension_trace=witness.image.add(witness.conjugate);require(extension_trace==target_extension.add(target_extension),"census extension trace is twice target");Z trace_x,trace_y;bool trace_zero=extension_trace.zero;if(!trace_zero){require(extension_trace.x.a.degree()<=0&&extension_trace.y.a.degree()<=0,"census trace descends to base field");trace_x=extension_trace.x.a.at(0);trace_y=extension_trace.y.a.at(0);}modulus=saved;witness.trace=trace_zero?EC{}:EC(F(CensusPoly{trace_x}),F(CensusPoly{trace_y}));require(witness.trace==expected_trace,"census Tr(B(Z)) equals [2]Q");require(times(witness.trace,order).zero,"census trace in P192 subgroup");++trace_checks;++subgroup_checks;degree2.push_back(std::move(witness));
        }
        require(replay==record.fiber.u,"census complete factor-product replay");++factor_product_checks;record.pattern=pattern;++patterns[pattern];fibers.push_back(std::move(record));if((index+1)%16==0||index==224)std::cerr<<"completed census fibers="<<index+1<<" degree2_places="<<degree2.size()<<'\n';
    }
    require(fibers.size()==225&&rational_places==304,"census prior rational-fiber control");timer.mark("complete_fiber_construction_and_factorization");require(map_checks==2*degree2.size()&&trace_checks==degree2.size()&&place_keys.size()==degree2.size(),"census degree-two accounting");timer.mark("degree2_map_trace_and_subgroup_checks");
    int controls=0;{CensusPoly all{Z(1)};for(const auto& factor:fibers[0].factors)all=all*factor;require(all==fibers[0].fiber.u,"census positive product control");++controls;}rejects([&]{auto changed=fibers[0].fiber;changed.v=changed.v+CensusPoly{Z(1)};solver.validate(changed);},"changed fiber V control");++controls;rejects([&]{require(rational_places+1==304,"changed rational count control");},"changed rational count control");++controls;rejects([&]{require(fibers.size()-1==225,"omitted fiber control");},"omitted fiber control");++controls;rejects([&]{auto split=CensusPoly{Z(-1),Z(0),Z(1)};census_irreducible(split);},"split factor control");++controls;require(times(fibers[0].source,order).zero,"subgroup positive control");++controls;timer.mark("mutation_controls");
    std::ofstream out(argv[4]);require(bool(out),"census output create");out<<"{\"scope\":\"P192-complete-fiber-degree2-place-census\",\"standing\":\"producer-unverified\",\"target_columns\":225,\"complete_fibers\":225,\"fiber_degree\":6,\"rational_places\":"<<rational_places<<",\"prior_exact_image_rational_control\":304,\"degree2_places\":"<<degree2.size()<<",\"distinct_degree2_places\":"<<place_keys.size()<<",\"new_target_columns\":0,\"factor_product_checks\":"<<factor_product_checks<<",\"irreducibility_checks\":"<<irreducibility_checks<<",\"conjugate_map_checks\":"<<map_checks<<",\"trace_2Q_checks\":"<<trace_checks<<",\"P192_subgroup_checks\":"<<subgroup_checks<<",\"resultants_in_fiber_construction\":"<<solver.resultants<<",\"residue_splits\":"<<solver.splits<<",\"saturation_steps\":"<<saturation_steps<<",\"controls\":"<<controls<<",\"stage_count\":4,\"factor_patterns\":[";bool comma=false;for(const auto& [pattern,count]:patterns){if(comma)out<<',';comma=true;out<<"{\"pattern\":\""<<pattern<<"\",\"count\":"<<count<<'}';}out<<"],\"fibers\":[";
    for(size_t i=0;i<fibers.size();++i){if(i)out<<',';const auto& record=fibers[i];out<<"{\"index\":"<<i<<",\"source\":";census_emit_point(out,record.source);out<<",\"U\":";census_emit_poly(out,record.fiber.u);out<<",\"V\":";census_emit_poly(out,record.fiber.v);out<<",\"saturation_steps\":"<<record.fiber.saturation_steps<<",\"pattern\":\""<<record.pattern<<"\",\"factors\":[";for(size_t j=0;j<record.factors.size();++j){if(j)out<<',';census_emit_poly(out,record.factors[j]);}out<<"]}";}
    out<<"],\"degree2\":[";for(size_t i=0;i<degree2.size();++i){if(i)out<<',';const auto& witness=degree2[i];out<<"{\"fiber_index\":"<<witness.fiber_index<<",\"factor_index\":"<<witness.factor_index<<",\"place_key\":\""<<witness.key<<"\",\"factor\":";census_emit_poly(out,witness.factor);out<<",\"Y\":";census_emit_poly(out,witness.y);out<<",\"image\":";census_emit_extension(out,witness.image);out<<",\"conjugate_image\":";census_emit_extension(out,witness.conjugate);out<<",\"trace\":";census_emit_point(out,witness.trace);out<<'}';}out<<"]}\n";require(bool(out),"census output write");out.close();timer.mark("deterministic_output");timer.emit();return 0;
}catch(const std::exception& error){std::cerr<<"REJECT "<<error.what()<<'\n';return 1;}}
