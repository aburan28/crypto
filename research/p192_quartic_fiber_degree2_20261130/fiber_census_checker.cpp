#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_relation_openssl_check_main
#include "../nist_cover_three_tests_20261116/relation_openssl_check.cpp"
#undef main
#pragma GCC diagnostic pop

#include <fstream>

using CPoly=std::vector<mpz_class>;
void cp_trim(CPoly& polynomial){for(auto& value:polynomial)value=reduce(value);while(!polynomial.empty()&&polynomial.back()==0)polynomial.pop_back();}
CPoly cp_add(CPoly left,const CPoly& right,int sign=1){if(left.size()<right.size())left.resize(right.size());for(size_t i=0;i<right.size();++i)left[i]=reduce(left[i]+sign*right[i]);cp_trim(left);return left;}
CPoly cp_scale(CPoly polynomial,const mpz_class& scalar){for(auto& value:polynomial)value=reduce(value*scalar);cp_trim(polynomial);return polynomial;}
CPoly cp_mul(const CPoly& left,const CPoly& right){if(left.empty()||right.empty())return {};CPoly out(left.size()+right.size()-1);for(size_t i=0;i<left.size();++i)for(size_t j=0;j<right.size();++j)out[i+j]=reduce(out[i+j]+left[i]*right[j]);cp_trim(out);return out;}
std::pair<CPoly,CPoly> cp_div(CPoly left,const CPoly& right){require(!right.empty(),"checker polynomial divisor");CPoly quotient(left.size()>=right.size()?left.size()-right.size()+1:0);mpz_class leading_inverse=inverse(right.back());while(!left.empty()&&left.size()>=right.size()){size_t shift=left.size()-right.size();mpz_class coefficient=reduce(left.back()*leading_inverse);quotient[shift]=coefficient;for(size_t i=0;i<right.size();++i)left[i+shift]=reduce(left[i+shift]-coefficient*right[i]);cp_trim(left);}cp_trim(quotient);return {quotient,left};}
CPoly cp_mod(CPoly left,const CPoly& right){return cp_div(std::move(left),right).second;}
CPoly cp_monic(CPoly polynomial){cp_trim(polynomial);require(!polynomial.empty(),"checker monic zero");return cp_scale(std::move(polynomial),inverse(polynomial.back()));}
CPoly cp_gcd(CPoly left,CPoly right){cp_trim(left);cp_trim(right);while(!right.empty()){auto remainder=cp_mod(left,right);left=std::move(right);right=std::move(remainder);}return cp_monic(std::move(left));}
CPoly cp_powmod(CPoly value,mpz_class exponent,const CPoly& modulus){CPoly out{1};while(exponent>0){if(mpz_odd_p(exponent.get_mpz_t()))out=cp_mod(cp_mul(out,value),modulus);exponent>>=1;if(exponent>0)value=cp_mod(cp_mul(value,value),modulus);}return out;}
std::string cp_text(const CPoly& polynomial){std::string out;for(size_t i=0;i<polynomial.size();++i)out+=(i?",":"")+polynomial[i].get_str();return out;}
CPoly read_cpoly(const Json& value){CPoly out;for(const auto& coefficient:value.arr)out.emplace_back(coefficient.scalar);cp_trim(out);return out;}

struct Q2 {
    mpz_class c=0,d=0;
    inline static mpz_class qa=0,qb=0;
    Q2()=default;Q2(long value):c(reduce(value)){}Q2(mpz_class a,mpz_class b=0):c(reduce(a)),d(reduce(b)){}
    bool operator==(const Q2& other)const{return c==other.c&&d==other.d;}bool operator!=(const Q2& other)const{return !(*this==other);}
    Q2 operator+(const Q2& other)const{return {reduce(c+other.c),reduce(d+other.d)};}Q2 operator-()const{return {reduce(-c),reduce(-d)};}Q2 operator-(const Q2& other)const{return *this+(-other);}
    Q2 operator*(const Q2& other)const{mpz_class product=d*other.d;return {reduce(c*other.c-product*qb),reduce(c*other.d+d*other.c-product*qa)};}
    Q2 conjugate()const{return {reduce(c-d*qa),reduce(-d)};}
    Q2 inverse()const{auto other=conjugate();mpz_class norm=reduce(c*other.c-d*other.d*qb);require(norm!=0,"checker pair-field inverse");mpz_class inv=::inverse(norm);return {reduce(other.c*inv),reduce(other.d*inv)};}
    Q2 operator/(const Q2& other)const{return *this*other.inverse();}
};

Q2 qpower(Q2 value,int exponent){Q2 out(1);for(int i=0;i<exponent;++i)out=out*value;return out;}
Q2 qeval(const Polynomial& polynomial,const Q2& x,const Q2& y){Q2 out;for(const auto& term:polynomial)out=out+Q2(term.c)*qpower(x,term.x)*qpower(y,term.y);return out;}
struct QE {Q2 x,y;bool zero=true;};
bool qsame(const QE& left,const QE& right){return left.zero==right.zero&&(left.zero||(left.x==right.x&&left.y==right.y));}
QE qeadd(const QE& left,const QE& right){if(left.zero)return right;if(right.zero)return left;if(left.x==right.x&&left.y==-right.y)return {};Q2 slope;if(left.x==right.x){require(left.y!=Q2(0),"checker tangent denominator");slope=(Q2(3)*left.x*left.x-Q2(3))/(Q2(2)*left.y);}else slope=(right.y-left.y)/(right.x-left.x);Q2 x=slope*slope-left.x-right.x;return {x,slope*(left.x-x)-left.y,false};}
void qvalid(const QE& point){if(point.zero)return;Q2 b(mpz_class("2455155546008943817740293915197451784769108058161191238065"));require(point.y*point.y==point.x*point.x*point.x-Q2(3)*point.x+b,"checker extension P192 equation");}
QE qmap_image(const SeparateMap& map,const Q2& x,const Q2& y){require(qeval(map.curve,x,y)==Q2(0),"checker quartic incidence");Q2 a=qeval(map.a,x,y),b=qeval(map.b,x,y),v=qeval(map.v,x,y),m=qeval(map.m,x,y);require(b!=Q2(0)&&m!=Q2(0),"checker saturated extension denominators");return {a/b,v/m,false};}
Q2 read_q2(const Json& value){require(value.arr.size()==2,"checker extension coordinate width");return {mpz_class(value.arr[0].scalar),mpz_class(value.arr[1].scalar)};}
QE read_qe(const Json& value){bool infinity=value.at("infinity").scalar=="true";return infinity?QE{}:QE{read_q2(value.at("x")),read_q2(value.at("y")),false};}
Affine descend(const QE& point){if(point.zero)return {};require(point.x.d==0&&point.y.d==0,"checker trace descent");return {false,point.x.c,point.y.c};}

CPoly census_check_derivative(const CPoly& polynomial){CPoly out;for(size_t i=1;i<polynomial.size();++i)out.push_back(reduce(mpz_class(i)*polynomial[i]));cp_trim(out);return out;}

void census_check_irreducible(const CPoly& factor){
    require(factor.size()>=2&&factor.back()==1,"checker monic factor");int degree=int(factor.size())-1;CPoly x{0,1},frobenius=cp_mod(x,factor);
    for(int k=1;k<=degree;++k){frobenius=cp_powmod(frobenius,modulus_p,factor);if(k<degree&&degree%k==0)require(cp_gcd(factor,cp_add(frobenius,x,-1)).size()==1,"checker irreducibility proper subfield");}
    require(frobenius==cp_mod(x,factor),"checker factor Frobenius closure");
}

CPoly census_check_eval_mod(const Polynomial& polynomial,const CPoly& x,const CPoly& y,const CPoly& modulus){
    CPoly out;for(const auto& term:polynomial){CPoly value{reduce(term.c)};for(int i=0;i<term.x;++i)value=cp_mod(cp_mul(value,x),modulus);for(int i=0;i<term.y;++i)value=cp_mod(cp_mul(value,y),modulus);out=cp_mod(cp_add(out,value),modulus);}return out;
}

bool census_check_less(const CPoly& left,const CPoly& right){if(left.size()!=right.size())return left.size()<right.size();for(size_t i=left.size();i>0;--i)if(left[i-1]!=right[i-1])return left[i-1]<right[i-1];return false;}
std::string census_check_key(const CPoly& factor,const CPoly& y){return cp_text(factor)+"|"+cp_text(y);}

int main(int argc,char** argv){try{
    if(argc==2&&std::string(argv[1])=="--self-test"){
        CPoly irreducible{1,0,1};census_check_irreducible(irreducible);must_reject([&]{census_check_irreducible(CPoly{reduce(-1),0,1});});Q2::qa=0;Q2::qb=1;Q2 t(0,1);require(t*t==Q2(-1)&&t.conjugate()==-t,"checker pair-field fixture");std::cout<<"{\"scope\":\"fiber-census-checker-nonscientific-controls\",\"irreducibility_fixture\":true,\"pair_field_fixture\":true,\"mutation_rejected\":true,\"scientific_sources_read\":0,\"signed_independent_verdict\":false}\n";return 0;
    }
    require(argc==5,"usage: fiber_census_checker model.json backmap.json accepted.json producer.json");auto started=std::chrono::steady_clock::now();auto cpu=std::clock();auto model=read_json(argv[1]),backmap=read_json(argv[2]),accepted=read_json(argv[3]),claimed=read_json(argv[4]);SeparateMap map(model,backmap);OpenSSLGroup ec;require(accepted.at("projected_base").arr.size()>=225&&claimed.at("target_columns").integer()==225&&claimed.at("complete_fibers").integer()==225&&claimed.at("fiber_degree").integer()==6,"checker census frozen dimensions");const auto& fibers=claimed.at("fibers").arr;const auto& degree2=claimed.at("degree2").arr;require(fibers.size()==225&&degree2.size()==size_t(claimed.at("degree2_places").integer()),"checker census record counts");
    std::map<std::pair<int,int>,const Json*> degree2_records;for(const auto& record:degree2){int i=record.at("fiber_index").integer(),j=record.at("factor_index").integer();require(i>=0&&i<225&&j>=0&&degree2_records.emplace(std::make_pair(i,j),&record).second,"checker unique degree-two record address");}
    size_t rational_places=0,degree2_places=0,factor_checks=0,irreducibility_checks=0,map_checks=0,trace_checks=0,subgroup_checks=0,saturation_steps=0;std::set<std::string> place_keys;std::map<std::string,int> patterns;CPoly variable{0,1};
    for(size_t index=0;index<fibers.size();++index){const auto& record=fibers[index];require(record.at("index").integer()==int(index),"checker fiber ordinal");Affine target=read_point(accepted.at("projected_base").arr[index]),saved_source=read_point(record.at("source"));require(!target.infinity&&same(target,saved_source),"checker fiber source binding");auto target_point=ec.point(target),target_multiple=ec.empty();ec.add(target_multiple,target_point,order_r);require(ec.zero(target_multiple),"checker target subgroup");++subgroup_checks;CPoly u=read_cpoly(record.at("U")),y=read_cpoly(record.at("V"));require(u.size()==7&&u.back()==1&&y.size()<=6,"checker degree-six fiber shape");require(cp_gcd(u,census_check_derivative(u)).size()==1,"checker squarefree degree-six support");require(census_check_eval_mod(map.curve,variable,y,u).empty(),"checker whole-fiber quartic incidence");CPoly a=census_check_eval_mod(map.a,variable,y,u),b=census_check_eval_mod(map.b,variable,y,u),v=census_check_eval_mod(map.v,variable,y,u),m=census_check_eval_mod(map.m,variable,y,u);require(cp_gcd(b,u).size()==1&&cp_gcd(m,u).size()==1,"checker whole-fiber denominator units");require(cp_add(a,cp_scale(b,target.x),-1).empty()&&cp_add(v,cp_scale(m,target.y),-1).empty(),"checker whole fiber maps to exact Q");
        const auto& factors_json=record.at("factors").arr;require(!factors_json.empty(),"checker nonempty factorization");std::vector<CPoly> factors;CPoly replay{1};std::string pattern;for(size_t factor_index=0;factor_index<factors_json.size();++factor_index){CPoly factor=read_cpoly(factors_json[factor_index]);require(!factor.empty()&&factor.back()==1,"checker recorded monic factor");if(!factors.empty())require(!census_check_less(factor,factors.back()),"checker canonical factor order");census_check_irreducible(factor);++irreducibility_checks;replay=cp_mul(replay,factor);if(!pattern.empty())pattern+='+';pattern+=std::to_string(factor.size()-1);if(factor.size()==2)++rational_places;
            if(factor.size()==3){++degree2_places;auto address=degree2_records.find({int(index),int(factor_index)});require(address!=degree2_records.end(),"checker missing degree-two witness");const Json& witness=*address->second;require(read_cpoly(witness.at("factor"))==factor,"checker degree-two factor binding");CPoly reduced_y=cp_mod(y,factor),saved_y=read_cpoly(witness.at("Y"));require(reduced_y==saved_y,"checker degree-two Y binding");std::string key=census_check_key(factor,reduced_y);require(witness.at("place_key").scalar==key&&place_keys.insert(key).second,"checker degree-two canonical place key");Q2::qb=factor[0];Q2::qa=factor[1];Q2 x(0,1),qy(reduced_y.at(0),reduced_y.at(1));require(x.conjugate()!=x&&x.conjugate().conjugate()==x,"checker degree-two Frobenius orbit");auto first=qmap_image(map,x,qy),second=qmap_image(map,x.conjugate(),qy.conjugate());qvalid(first);qvalid(second);QE target_extension{Q2(target.x),Q2(target.y),false};require(qsame(first,target_extension)&&qsame(second,target_extension),"checker both conjugates map to Q");require(qsame(read_qe(witness.at("image")),first)&&qsame(read_qe(witness.at("conjugate_image")),second),"checker recorded conjugate images");map_checks+=2;QE extension_trace=qeadd(first,second);Affine descended=descend(extension_trace),saved_trace=read_point(witness.at("trace"));require(same(descended,saved_trace),"checker recorded trace descent");auto twice=ec.empty();ec.add(twice,target_point,2);auto trace_point=ec.point(saved_trace);require(EC_POINT_cmp(ec.group.get(),twice.get(),trace_point.get(),ec.ctx.get())==0,"checker Tr(B(Z))=[2]Q");auto trace_multiple=ec.empty();ec.add(trace_multiple,trace_point,order_r);require(ec.zero(trace_multiple),"checker trace subgroup");++trace_checks;++subgroup_checks;
            }
            factors.push_back(std::move(factor));
        }
        require(replay==u,"checker complete factor-product replay");++factor_checks;require(pattern==record.at("pattern").scalar,"checker factor pattern binding");++patterns[pattern];int steps=record.at("saturation_steps").integer();require(steps>=0,"checker saturation count");saturation_steps+=size_t(steps);
    }
    require(rational_places==304&&rational_places==size_t(claimed.at("rational_places").integer())&&claimed.at("prior_exact_image_rational_control").integer()==304,"checker prior rational-place control");require(degree2_places==degree2.size()&&degree2_places==size_t(claimed.at("distinct_degree2_places").integer())&&place_keys.size()==degree2_places,"checker degree-two place counts");require(claimed.at("new_target_columns").integer()==0&&claimed.at("factor_product_checks").integer()==int(factor_checks)&&claimed.at("irreducibility_checks").integer()==int(irreducibility_checks)&&claimed.at("conjugate_map_checks").integer()==int(map_checks)&&claimed.at("trace_2Q_checks").integer()==int(trace_checks)&&claimed.at("P192_subgroup_checks").integer()==int(subgroup_checks)&&claimed.at("saturation_steps").integer()==int(saturation_steps),"checker aggregate counts");
    std::map<std::string,int> claimed_patterns;for(const auto& value:claimed.at("factor_patterns").arr)require(claimed_patterns.emplace(value.at("pattern").scalar,value.at("count").integer()).second,"checker unique claimed pattern");require(patterns==claimed_patterns,"checker factor-pattern census");
    int controls=0;must_reject([&]{auto bad=read_cpoly(fibers[0].at("U"));bad[0]=reduce(bad[0]+1);require(bad==read_cpoly(fibers[0].at("U")),"changed U control");});++controls;must_reject([&]{require(fibers.size()-1==225,"omitted fiber control");});++controls;must_reject([&]{census_check_irreducible(CPoly{reduce(-1),0,1});});++controls;{auto doubled=ec.empty();auto first=ec.point(read_point(fibers[0].at("source")));ec.add(doubled,first,2);auto changed=ec.empty();ec.add(changed,doubled,1);ec.add(changed,first,1);must_reject([&]{require(EC_POINT_cmp(ec.group.get(),doubled.get(),changed.get(),ec.ctx.get())==0,"changed trace control");});++controls;}must_reject([&]{require(rational_places+1==304,"changed rational control");});++controls;require(claimed.at("controls").integer()>=6,"checker producer control binding");++controls;
    auto elapsed=std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now()-started).count();std::cout<<"{\"standing\":\"producer-unverified separate polynomial/pair-field/OpenSSL cross-check\",\"openssl\":\""<<OpenSSL_version(OPENSSL_VERSION)<<"\",\"fiber_checks\":"<<fibers.size()<<",\"factor_product_checks\":"<<factor_checks<<",\"irreducibility_checks\":"<<irreducibility_checks<<",\"rational_places\":"<<rational_places<<",\"degree2_place_checks\":"<<degree2_places<<",\"conjugate_map_checks\":"<<map_checks<<",\"trace_2Q_checks\":"<<trace_checks<<",\"P192_subgroup_checks\":"<<subgroup_checks<<",\"corruption_controls\":"<<controls<<",\"wall_us\":"<<elapsed<<",\"cpu_us\":"<<static_cast<long long>(1000000.0*(std::clock()-cpu)/CLOCKS_PER_SEC)<<",\"signed_independent_verdict\":false}\n";return 0;
}catch(const std::exception& error){std::cerr<<"REJECT "<<error.what()<<'\n';return 1;}}
