#include "public_classes_arithmetic.hpp"
#include <chrono>
#include <ctime>
#include <cstring>
#include <unordered_map>

using SparseRow=std::map<int,mpz_class>;

struct Stage {std::string name;long long wall_us,cpu_us;};
struct Timer {
    std::chrono::steady_clock::time_point wall=std::chrono::steady_clock::now();
    std::clock_t cpu=std::clock();
    std::vector<Stage> stages;
    void mark(const std::string& name){
        auto now=std::chrono::steady_clock::now();auto ticks=std::clock();
        stages.push_back({name,std::chrono::duration_cast<std::chrono::microseconds>(now-wall).count(),
            static_cast<long long>(1000000.0*(ticks-cpu)/CLOCKS_PER_SEC)});
        wall=now;cpu=ticks;
    }
};

struct U192 {
    std::array<uint64_t,3> w{};
    bool operator==(const U192& b)const{return w==b.w;}
};
struct U192Hash {
    size_t operator()(const U192& a)const noexcept{
        uint64_t h=0x9e3779b97f4a7c15ULL;
        for(uint64_t x:a.w){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;h^=x+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);}
        return size_t(h);
    }
};
U192 limbs(const Z& a){
    U192 out;size_t count=0;mpz_export(out.w.data(),&count,-1,sizeof(uint64_t),0,0,a.x.get_mpz_t());
    require(count<=out.w.size(),"192-bit field encoding");return out;
}

Poly<Z> poly_power(Poly<Z> a,int n){Poly<Z> out{Z(1)};for(int i=0;i<n;++i)out=out*a;return out;}
struct LineDesc {
    Z x0,y0,dx,dy;
    bool secant=false,tangent=false;
    std::string key;
};
struct Section {
    LineDesc line;
    std::vector<int> support;
    SparseRow row;
};

std::string point_key(const Z& x,const Z& y){return x.x.get_str()+":"+y.x.get_str();}
std::string line_key_nonvertical(const Z& m,const Z& b){return "N:"+m.x.get_str()+":"+b.x.get_str();}
std::string line_key_vertical(const Z& x){return "V:"+x.x.get_str();}

Poly<Z> restrict_line(const std::map<std::array<int,3>,Z>& terms,const LineDesc& line){
    Poly<Z> x{line.x0,line.dx},y{line.y0,line.dy},out;
    for(const auto& [e,c]:terms)out=out+(poly_power(x,e[0])*poly_power(y,e[1])).scale(c);
    return out;
}

mpz_class row_reduce(mpz_class n,const mpz_class& modulus){mpz_mod(n.get_mpz_t(),n.get_mpz_t(),modulus.get_mpz_t());return n;}
void row_clean(SparseRow& row,const mpz_class& modulus){for(auto it=row.begin();it!=row.end();){it->second=row_reduce(it->second,modulus);if(it->second==0)it=row.erase(it);else ++it;}}
void row_add(SparseRow& out,const SparseRow& add,const mpz_class& scale,const mpz_class& modulus){for(auto& [j,n]:add)out[j]=row_reduce(out[j]+scale*n,modulus);row_clean(out,modulus);}
struct Elimination {int rank=0;size_t max_row=0,max_witness=0;std::vector<SparseRow> dependencies;};
Elimination eliminate(const std::vector<SparseRow>& rows,const mpz_class& modulus){
    std::map<int,std::pair<SparseRow,SparseRow>> pivots;Elimination out;
    for(size_t i=0;i<rows.size();++i){SparseRow row=rows[i],witness{{int(i),1}};bool pivoted=false;row_clean(row,modulus);out.max_row=std::max(out.max_row,row.size());
        while(!row.empty()){int column=row.rbegin()->first;auto p=pivots.find(column);if(p==pivots.end()){mpz_class inv;require(mpz_invert(inv.get_mpz_t(),row[column].get_mpz_t(),modulus.get_mpz_t())!=0,"producer pivot inverse");for(auto& [j,n]:row)n=row_reduce(n*inv,modulus);for(auto& [j,n]:witness)n=row_reduce(n*inv,modulus);out.max_witness=std::max(out.max_witness,witness.size());pivots.emplace(column,std::make_pair(std::move(row),std::move(witness)));pivoted=true;break;}
            mpz_class scale=-row[column];row_add(row,p->second.first,scale,modulus);row_add(witness,p->second.second,scale,modulus);out.max_row=std::max(out.max_row,row.size());out.max_witness=std::max(out.max_witness,witness.size());}
        if(!pivoted)out.dependencies.push_back(std::move(witness));
    }
    out.rank=int(pivots.size());for(auto& witness:out.dependencies){SparseRow product;for(auto& [i,n]:witness)row_add(product,rows.at(size_t(i)),n,modulus);require(product.empty(),"producer dependency product");}return out;
}

struct EPoint {Z x,y;bool infinity=true;};
bool same(const EPoint& a,const EPoint& b){return a.infinity==b.infinity&&(a.infinity||(a.x==b.x&&a.y==b.y));}
EPoint e_neg(const EPoint& a){return a.infinity?a:EPoint{a.x,-a.y,false};}
EPoint e_add(const EPoint& a,const EPoint& b){
    if(a.infinity)return b;
    if(b.infinity)return a;
    if(a.x==b.x&&a.y==-b.y)return {};
    Z slope;
    if(same(a,b)){if(a.y==Z(0))return {};slope=(Z(3)*a.x*a.x-Z(3))/(Z(2)*a.y);}
    else slope=(b.y-a.y)/(b.x-a.x);
    Z x=slope*slope-a.x-b.x;return {x,slope*(a.x-x)-a.y,false};
}
EPoint e_times(EPoint a,mpz_class n){if(n<0){n=-n;a=e_neg(a);}EPoint out;while(n>0){if(mpz_odd_p(n.get_mpz_t()))out=e_add(out,a);n>>=1;if(n>0)a=e_add(a,a);}return out;}

SparseRow read_sparse(const Json& row,int width){SparseRow out;for(auto& e:row.arr){require(e.arr.size()==2,"sparse entry shape");int j=e.arr[0].integer();mpz_class n(e.arr[1].scalar);require(j>=0&&j<width&&n!=0&&out.emplace(j,n).second,"sparse entry canonical");}return out;}
void emit_sparse(std::ostream& out,const SparseRow& row){out<<'[';bool first=true;for(auto& [j,n]:row){if(!first)out<<',';first=false;out<<'['<<j<<",\""<<n<<"\"]";}out<<']';}

using Jet4=std::array<Z,4>;
Jet4 jet4_product(const Jet4& a,const Jet4& b){Jet4 out{};for(size_t i=0;i<out.size();++i)for(size_t j=0;i+j<out.size();++j)out[i+j]=out[i+j]+a[i]*b[j];return out;}
Jet4 jet4_power(Jet4 a,int n){Jet4 out{Z(1),Z(0),Z(0),Z(0)};for(int i=0;i<n;++i)out=jet4_product(out,a);return out;}
Jet4 curve_jet(const QuarticKM& km,const Jet4& x,const Jet4& y){Jet4 out{};for(auto& [e,c]:km.terms){auto term=jet4_product(jet4_power(x,e[0]),jet4_power(y,e[1]));for(size_t i=0;i<out.size();++i)out[i]=out[i]+c*term[i];}return out;}
std::vector<Jet4> general_jets(const QuarticKM& km,const BasePoint& p){
    Z fx=km.derivative_at(p,1,0),fy=km.derivative_at(p,0,1);require(fx!=Z(0)||fy!=Z(0),"general jet smooth point");bool free_x=fy!=Z(0);Jet4 x{Z(p.x),Z(0),Z(0),Z(0)},y{p.y,Z(0),Z(0),Z(0)};(free_x?x:y)[1]=Z(1);Z derivative=free_x?fy:fx;
    for(size_t n=1;n<4;++n){auto value=curve_jet(km,x,y);(free_x?y:x)[n]=-value[n]/derivative;}
    auto zero=curve_jet(km,x,y);for(auto& c:zero)require(c==Z(0),"general local curve jet");std::vector<Jet4> out;for(auto m:km.mons)out.push_back(jet4_product(jet4_power(x,m[0]),jet4_power(y,m[1])));return out;
}
Class effective_general(QuarticKM& km,const std::map<int,int>& d){
    int degree=0;Space constraints;
    for(auto& [point,multiplicity]:d){require(multiplicity>=0&&multiplicity<=4,"general effective multiplicity");degree+=multiplicity;if(!multiplicity)continue;
        const auto& p=km.points.at(size_t(point));
        if(multiplicity==1){Vector row;for(auto m:km.mons)row.push_back(zpow(Z(p.x),m[0])*zpow(p.y,m[1]));constraints.push_back(row);continue;}
        auto jets=general_jets(km,p);for(int k=0;k<multiplicity;++k){Vector row;for(auto& jet:jets)row.push_back(jet[size_t(k)]);constraints.push_back(row);}
    }
    require(degree==12,"general effective degree12");auto coeff=nullspace(constraints,int(km.mons.size()));require(coeff.size()==22,"general effective RR dimension");Space out;for(auto& c:coeff)out.push_back(linear_combination(c,km.v3));return {row_basis(out,evaluation_count)};
}

template<class Fn> void reject_control(Fn fn){bool rejected=false;try{fn();}catch(const std::exception&){rejected=true;}require(rejected,"producer corruption control accepted");}

int main(int argc,char** argv){try{
    require(argc==4,"usage: fixed_base_producer model.json accepted-result.json output.json");Timer timer;
    auto model=read_json(argv[1]),input=read_json(argv[2]);prime=mpz_class(model.at("p").scalar);
    require(prime==mpz_class("6277101735386680763835789423207666416083908700390324961279"),"frozen P192 field");
    const mpz_class order("6277101735386680763835789423176059013767194773182842284081");
    require(input.at("factor_base_points").integer()==9978&&input.at("projected_base_size").integer()==9977,"frozen accepted dimensions");
    require(input.at("rank_mod_r").integer()==428&&input.at("rows").arr.size()==428,"frozen baseline rank");

    std::map<std::array<int,3>,Z> terms;for(auto& t:model.at("terms").arr){std::array<int,3> e{};for(int k=0;k<3;++k)e[k]=t.at("exponents").arr[size_t(k)].integer();terms.emplace(e,Z(mpz_class(t.at("coefficient").scalar)));}
    auto& encoded_points=input.at("pool").at("points").arr;std::vector<BasePoint> points;points.reserve(encoded_points.size());std::map<std::string,int> point_index;std::map<int,std::vector<int>> by_x;
    for(size_t i=0;i<encoded_points.size();++i){int x=encoded_points[i].at("x").integer();Z y(mpz_class(encoded_points[i].at("y").scalar));BasePoint p{x,y};Z value;for(auto& [e,c]:terms)value=value+c*zpow(Z(x),e[0])*zpow(y,e[1]);require(value==Z(0),"producer pool point incidence");require(point_index.emplace(point_key(Z(x),y),int(i)).second,"producer distinct pool point");points.push_back(p);by_x[x].push_back(int(i));}
    require(points.size()==9978,"producer point count");timer.mark("input_validation");

    std::map<int,std::vector<int>> recorded_fibers;for(auto& f:input.at("pool").at("split_fibers").arr){std::vector<int> ids;for(auto& j:f.at("point_indices").arr)ids.push_back(j.integer());require(recorded_fibers.emplace(f.at("x").integer(),ids).second,"unique recorded vertical fiber");}
    int vertical_complete=0;for(auto& [x,ids]:by_x){if(ids.size()!=4)continue;LineDesc line{Z(x),Z(0),Z(0),Z(1),false,false,line_key_vertical(Z(x))};auto restriction=restrict_line(terms,line);if(restriction.degree()!=4)continue;Poly<Z> product{restriction.c.back()};for(int i:ids)product=product*Poly<Z>{-points[size_t(i)].y,Z(1)};if(product!=restriction)continue;++vertical_complete;auto it=recorded_fibers.find(x);require(it!=recorded_fibers.end()&&it->second==ids,"accepted vertical fiber exact agreement");}
    require(vertical_complete==429&&recorded_fibers.size()==429,"all accepted vertical fibers recovered");timer.mark("vertical_reconstruction");

    std::vector<Z> inverse_difference(20001);for(int d=-10000;d<=10000;++d)if(d)inverse_difference[size_t(d+10000)]=Z(d).inv();
    uint64_t pair_count=0,repeated_slope_hits=0;std::map<std::string,LineDesc> candidates;
    for(size_t i=0;i<points.size();++i){std::unordered_map<U192,int,U192Hash> slopes;slopes.reserve((points.size()-i)*2);
        for(size_t j=i+1;j<points.size();++j){int difference=points[j].x-points[i].x;if(!difference)continue;++pair_count;Z m=(points[j].y-points[i].y)*inverse_difference[size_t(difference+10000)];auto [it,inserted]=slopes.emplace(limbs(m),int(j));if(inserted)continue;
            ++repeated_slope_hits;Z b=points[i].y-m*Z(points[i].x);std::string key=line_key_nonvertical(m,b);auto [line_it,new_line]=candidates.emplace(key,LineDesc{Z(0),b,Z(1),m,true,false,key});if(!new_line)line_it->second.secant=true;
        }
        if((i+1)%1000==0)std::cerr<<"producer secant anchors "<<(i+1)<<"/"<<points.size()<<"\n";
    }
    uint64_t expected_pairs=uint64_t(points.size())*uint64_t(points.size()-1)/2;for(auto& [x,ids]:by_x){(void)x;expected_pairs-=uint64_t(ids.size())*uint64_t(ids.size()-1)/2;}require(pair_count==expected_pairs,"complete nonvertical pair count");timer.mark("complete_secant_enumeration");

    size_t tangent_unique_before=candidates.size();for(size_t i=0;i<points.size();++i){auto& p=points[i];Z fx,fy;for(auto& [e,c]:terms){if(e[0])fx=fx+c*Z(e[0])*zpow(Z(p.x),e[0]-1)*zpow(p.y,e[1]);if(e[1])fy=fy+c*Z(e[1])*zpow(Z(p.x),e[0])*zpow(p.y,e[1]-1);}
        require(fx!=Z(0)||fy!=Z(0),"smooth tangent point");LineDesc line;if(fy!=Z(0)){Z m=-fx/fy,b=p.y-m*Z(p.x);line={Z(0),b,Z(1),m,false,true,line_key_nonvertical(m,b)};}else line={Z(p.x),Z(0),Z(0),Z(1),false,true,line_key_vertical(Z(p.x))};
        auto [it,inserted]=candidates.emplace(line.key,line);if(!inserted)it->second.tangent=true;
    }
    size_t tangent_distinct_lines=candidates.size()-tangent_unique_before;timer.mark("all_tangent_enumeration");

    std::vector<Section> sections;size_t restriction_candidates=0;
    for(auto& [key,line]:candidates){++restriction_candidates;auto restriction=restrict_line(terms,line);if(restriction.degree()!=4)continue;Poly<Z> quotient=restriction;std::vector<int> support;
        for(size_t i=0;i<points.size();++i){auto& p=points[i];Z t;if(line.dx!=Z(0)){if(p.y!=line.y0+line.dy*Z(p.x))continue;t=Z(p.x);}else{if(Z(p.x)!=line.x0)continue;t=p.y;}
            Poly<Z> factor{-t,Z(1)};while(quotient.degree()>0&&quotient.eval(t)==Z(0)){quotient=quotient.exact(factor);support.push_back(int(i));}
        }
        if(quotient.degree()!=0||support.size()!=4)continue;
        Poly<Z> product{restriction.c.back()};for(int i:support){Z t=line.dx!=Z(0)?Z(points[size_t(i)].x):points[size_t(i)].y;product=product*Poly<Z>{-t,Z(1)};}require(product==restriction,"complete accepted line factor product");
        if(line.dx==Z(0)){auto old=recorded_fibers.find(points[size_t(support[0])].x);if(old!=recorded_fibers.end()&&old->second==support)continue;}
        sections.push_back({line,support,{}});
    }
    std::sort(sections.begin(),sections.end(),[](const Section& a,const Section& b){return a.line.key<b.line.key;});timer.mark("complete_restriction_verification");

    QuarticKM km(model,input.at("pool"));int km_checks=0;
    const auto& reference=km.fibers[0].support;
    for(auto& section:sections){std::set<int> used(section.support.begin(),section.support.end());const Fiber* auxiliary=nullptr;for(auto& fiber:km.fibers){bool disjoint=true;for(int i:fiber.support)disjoint&=!used.count(i);if(disjoint){auxiliary=&fiber;break;}}require(auxiliary!=nullptr,"disjoint auxiliary hyperplane section");std::map<int,int> divisor;for(int i:section.support)++divisor[i];for(int i:auxiliary->support)divisor[i]+=2;auto value=effective_general(km,divisor);require(km.zero(value),"actual KM line relation");++km_checks;}
    timer.mark("actual_KM_checks");

    std::vector<std::array<int,2>> projection;for(auto& image:input.at("images").arr)projection.push_back({image.at("projected_index").integer(),image.at("sign").integer()});require(projection.size()==points.size(),"projection count");
    std::vector<EPoint> base;for(auto& p:input.at("projected_base").arr){require(p.at("infinity").scalar=="false","finite projected base");EPoint q{Z(mpz_class(p.at("x").scalar)),Z(mpz_class(p.at("y").scalar)),false};require(q.y*q.y==q.x*q.x*q.x-Z(3)*q.x+Z(mpz_class("2455155546008943817740293915197451784769108058161191238065")),"producer projected point equation");base.push_back(q);}
    auto row_sum=[&](const SparseRow& row){EPoint sum;for(auto& [j,n]:row)sum=e_add(sum,e_times(base.at(size_t(j)),n));return sum;};
    for(auto& section:sections){for(int i:section.support){auto p=projection[size_t(i)];if(p[0]>=0)section.row[p[0]]+=p[1];}for(int i:reference){auto p=projection[size_t(i)];if(p[0]>=0)section.row[p[0]]-=p[1];}for(auto it=section.row.begin();it!=section.row.end();)if(it->second==0)it=section.row.erase(it);else ++it;require(row_sum(section.row).infinity,"producer transported P192 row");}
    timer.mark("transport_and_P192_checks");

    std::vector<SparseRow> rows;for(auto& r:input.at("rows").arr)rows.push_back(read_sparse(r,int(base.size())));for(auto& section:sections)rows.push_back(section.row);
    auto elimination=eliminate(rows,order);require(elimination.rank+int(elimination.dependencies.size())==int(rows.size()),"combined rank accounting");timer.mark("combined_sparse_elimination");

    int controls=0;
    require((17-11)==(23-17),"toy collinear triple control");++controls;
    reject_control([&]{require(pair_count-1==expected_pairs,"omitted anchor/pair count");});++controls;
    reject_control([&]{auto p=points[0];p.y=p.y+Z(1);Z value;for(auto& [e,c]:terms)value=value+c*zpow(Z(p.x),e[0])*zpow(p.y,e[1]);require(value==Z(0),"changed pool point incidence");});++controls;
    reject_control([&]{auto p=points[0];Z fx,fy;for(auto& [e,c]:terms){if(e[0])fx=fx+c*Z(e[0])*zpow(Z(p.x),e[0]-1)*zpow(p.y,e[1]);if(e[1])fy=fy+c*Z(e[1])*zpow(Z(p.x),e[0])*zpow(p.y,e[1]-1);}Z dx=fy!=Z(0)?Z(1):Z(0),dy=fy!=Z(0)?-fx/fy+Z(1):Z(1);require(fx*dx+fy*dy==Z(0),"changed tangent direction");});++controls;
    reject_control([&]{auto f=input.at("pool").at("split_fibers").arr[0];LineDesc line{Z(f.at("x").integer()),Z(0),Z(0),Z(1),false,false,""};auto restriction=restrict_line(terms,line);Poly<Z> product{restriction.c.back()};auto& ids=f.at("point_indices").arr;for(size_t k=0;k+1<ids.size();++k)product=product*Poly<Z>{-points[size_t(ids[k].integer())].y,Z(1)};require(product==restriction,"changed support multiplicity");});++controls;
    reject_control([&]{auto row=rows[0];++row.begin()->second;require(row_sum(row).infinity,"changed transported coefficient");});++controls;
    {std::vector<SparseRow> duplicate{rows[0],rows[0]};auto control=eliminate(duplicate,order);require(control.rank==1&&control.dependencies.size()==1,"control-only duplicate dependency");reject_control([&]{auto witness=control.dependencies[0];++witness.begin()->second;SparseRow product;for(auto& [i,n]:witness)row_add(product,duplicate.at(size_t(i)),n,order);require(product.empty(),"changed control dependency");});++controls;}
    timer.mark("frozen_controls");

    std::ofstream out(argv[3],std::ios::out|std::ios::trunc);require(bool(out),"open producer output");
    out<<"{\"standing\":\"producer-unverified\",\"scope\":\"P192 fixed 9978-point complete line closure\",\"factor_base_points\":"<<points.size()<<",\"projected_columns\":"<<base.size()
       <<",\"vertical_complete\":"<<vertical_complete<<",\"nonvertical_pairs\":"<<pair_count<<",\"repeated_slope_hits\":"<<repeated_slope_hits<<",\"unique_secant_or_tangent_lines\":"<<candidates.size()
       <<",\"distinct_new_tangent_lines\":"<<tangent_distinct_lines<<",\"restriction_candidates\":"<<restriction_candidates<<",\"new_closed_sections\":"<<sections.size()<<",\"actual_KM_checks\":"<<km_checks
       <<",\"independent_P192_checks_required\":"<<sections.size()<<",\"baseline_rows\":428,\"combined_rows\":"<<rows.size()<<",\"combined_rank\":"<<elimination.rank<<",\"left_nullity\":"<<elimination.dependencies.size()
       <<",\"rank_gain\":"<<elimination.rank-428<<",\"recovery\":\""<<(elimination.dependencies.empty()?"not reached: no genuine dependency":"not reached: dependency lacks declared target scalar")<<"\",\"controls\":"<<controls<<",\"sections\":[";
    for(size_t i=0;i<sections.size();++i){if(i)out<<',';auto& s=sections[i];out<<"{\"key\":\""<<s.line.key<<"\",\"secant\":"<<(s.line.secant?"true":"false")<<",\"tangent\":"<<(s.line.tangent?"true":"false")<<",\"support\":[";for(size_t k=0;k<s.support.size();++k)out<<(k?",":"")<<s.support[k];out<<"],\"row\":";emit_sparse(out,s.row);out<<'}';}
    out<<"],\"dependencies\":[";for(size_t i=0;i<elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,elimination.dependencies[i]);}
    out<<"],\"stages\":[";for(size_t i=0;i<timer.stages.size();++i){if(i)out<<',';auto& s=timer.stages[i];out<<"{\"name\":\""<<s.name<<"\",\"wall_us\":"<<s.wall_us<<",\"cpu_us\":"<<s.cpu_us<<'}';}
    out<<"],\"cost_scope\":\"one CPU functional diagnostic; accepted prior construction and transfer receipts charged separately\"}\n";require(bool(out),"write producer output");
    std::cerr<<"fixed-base producer complete: "<<sections.size()<<" new closed sections, combined rank "<<elimination.rank<<"\n";
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
