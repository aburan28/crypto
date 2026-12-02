#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_relation_openssl_check_main
#include "../nist_cover_three_tests_20261116/relation_openssl_check.cpp"
#undef main
#pragma GCC diagnostic pop

using CPoly=std::vector<mpz_class>;
using CRow=std::map<int,mpz_class>;

void cp_trim(CPoly& f){for(auto& n:f)n=reduce(n);while(!f.empty()&&f.back()==0)f.pop_back();}
CPoly cp_add(CPoly a,const CPoly& b,int sign=1){if(a.size()<b.size())a.resize(b.size());for(size_t i=0;i<b.size();++i)a[i]=reduce(a[i]+sign*b[i]);cp_trim(a);return a;}
CPoly cp_scale(CPoly a,const mpz_class& c){for(auto& n:a)n=reduce(n*c);cp_trim(a);return a;}
CPoly cp_mul(const CPoly& a,const CPoly& b){if(a.empty()||b.empty())return {};CPoly out(a.size()+b.size()-1);for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j)out[i+j]=reduce(out[i+j]+a[i]*b[j]);cp_trim(out);return out;}
std::pair<CPoly,CPoly> cp_div(CPoly a,const CPoly& b){require(!b.empty(),"checker polynomial divisor");CPoly q(a.size()>=b.size()?a.size()-b.size()+1:0);mpz_class iv=inverse(b.back());while(!a.empty()&&a.size()>=b.size()){size_t shift=a.size()-b.size();mpz_class c=reduce(a.back()*iv);q[shift]=c;for(size_t i=0;i<b.size();++i)a[i+shift]=reduce(a[i+shift]-c*b[i]);cp_trim(a);}cp_trim(q);return {q,a};}
CPoly cp_mod(CPoly a,const CPoly& b){return cp_div(std::move(a),b).second;}
CPoly cp_monic(CPoly a){cp_trim(a);require(!a.empty(),"checker monic zero");return cp_scale(std::move(a),inverse(a.back()));}
CPoly cp_gcd(CPoly a,CPoly b){cp_trim(a);cp_trim(b);while(!b.empty()){auto r=cp_mod(a,b);a=std::move(b);b=std::move(r);}return cp_monic(std::move(a));}
CPoly cp_powmod(CPoly a,mpz_class n,const CPoly& m){CPoly out{1};while(n>0){if(mpz_odd_p(n.get_mpz_t()))out=cp_mod(cp_mul(out,a),m);n>>=1;if(n>0)a=cp_mod(cp_mul(a,a),m);}return out;}
CPoly cp_power(CPoly a,int n){CPoly out{1};for(int i=0;i<n;++i)out=cp_mul(out,a);return out;}
mpz_class cp_eval(const CPoly& f,const mpz_class& x){mpz_class out=0;for(auto i=f.rbegin();i!=f.rend();++i)out=reduce(out*x+*i);return out;}
CPoly cp_restrict(const Polynomial& curve,const mpz_class& x0,const mpz_class& y0,const mpz_class& dx,const mpz_class& dy){CPoly out;for(const auto& term:curve){auto value=cp_mul(cp_power(CPoly{x0,dx},term.x),cp_power(CPoly{y0,dy},term.y));out=cp_add(out,cp_scale(std::move(value),term.c));}return out;}

void cr_clean(CRow& row){for(auto i=row.begin();i!=row.end();){i->second=reduce(i->second,order_r);if(i->second==0)i=row.erase(i);else ++i;}}
void cr_add(CRow& out,const CRow& row,const mpz_class& scale){for(const auto& [j,n]:row)out[j]=reduce(out[j]+scale*n,order_r);cr_clean(out);}
struct CElimination {int rank=0;std::vector<CRow> dependencies;};
CElimination cr_eliminate(const std::vector<CRow>& input){std::map<int,std::pair<CRow,CRow>> pivots;CElimination out;for(size_t i=0;i<input.size();++i){CRow row=input[i],witness{{int(i),1}};cr_clean(row);bool inserted=false;while(!row.empty()){int column=row.begin()->first;auto at=pivots.find(column);if(at==pivots.end()){mpz_class iv=inverse(row[column],order_r);for(auto& [j,n]:row)n=reduce(n*iv,order_r);for(auto& [j,n]:witness)n=reduce(n*iv,order_r);pivots.emplace(column,std::make_pair(std::move(row),std::move(witness)));inserted=true;break;}mpz_class scale=-row[column];cr_add(row,at->second.first,scale);cr_add(witness,at->second.second,scale);}if(!inserted)out.dependencies.push_back(std::move(witness));}out.rank=int(pivots.size());for(const auto& witness:out.dependencies){CRow product;for(const auto& [i,n]:witness)cr_add(product,input.at(size_t(i)),n);require(product.empty(),"checker dependency product");}return out;}
CRow read_crow(const Json& row,int width){CRow out;for(const auto& e:row.arr){require(e.arr.size()==2,"checker sparse shape");int column=e.arr[0].integer();mpz_class value(e.arr[1].scalar);require(column>=0&&column<width&&value!=0&&out.emplace(column,value).second,"checker sparse canonical");}return out;}

struct ExpansionPoint {int x=0;mpz_class y=0;};
struct ExpansionLine {mpz_class x0=0,y0=0,dx=0,dy=0;bool secant=false,tangent=false;std::string key;};
struct ExpansionSection {ExpansionLine line;std::vector<int> support;CRow row;};

std::string expansion_line_key(const mpz_class& m,const mpz_class& b){return "N:"+m.get_str()+":"+b.get_str();}
CPoly expansion_restrict(const Polynomial& curve,const ExpansionLine& line){return cp_restrict(curve,line.x0,line.y0,line.dx,line.dy);}

int main(int argc,char** argv){try{
    require(argc==5,"usage: base_expansion_checker model.json backmap.json accepted.json producer.json");
    auto started=std::chrono::steady_clock::now();auto cpu=std::clock();
    auto model=read_json(argv[1]),backmap=read_json(argv[2]),accepted=read_json(argv[3]),claimed=read_json(argv[4]);
    require(accepted.at("factor_base_points").integer()==9978&&accepted.at("rank_mod_r").integer()==428,"checker accepted prefix dimensions");
    SeparateMap morphism(model,backmap);OpenSSLGroup ec;

    std::vector<ExpansionPoint> points;points.reserve(size_t(claimed.at("expanded_points").integer()));
    for(const auto& q:accepted.at("pool").at("points").arr)points.push_back({q.at("x").integer(),mpz_class(q.at("y").scalar)});
    size_t old_count=points.size();
    int last_x=9999;mpz_class last_y=-1;
    for(const auto& q:claimed.at("new_points_records").arr){
        int x=q.at("x").integer();mpz_class y(q.at("y").scalar);require(x>=10000&&x<20000,"checker new point x range");require(x>last_x||(x==last_x&&y>last_y),"checker ordered new points");last_x=x;last_y=y;points.push_back({x,y});
    }
    require(points.size()==size_t(claimed.at("expanded_points").integer())&&points.size()-old_count==size_t(claimed.at("new_points").integer()),"checker expanded point counts");
    std::vector<std::vector<int>> by_x(20000);std::map<std::pair<mpz_class,mpz_class>,int> point_index;
    for(size_t i=0;i<points.size();++i){require(evaluate(morphism.curve,points[i].x,points[i].y)==0,"checker expanded point incidence");require(point_index.emplace(std::make_pair(mpz_class(points[i].x),points[i].y),int(i)).second,"checker expanded point distinctness");by_x[size_t(points[i].x)].push_back(int(i));}

    std::vector<std::array<int,4>> split_support;std::vector<int> split_x;
    size_t total_rational_roots=0;
    for(int x=0;x<20000;++x){
        CPoly f(5);for(const auto& term:morphism.curve)f[size_t(term.y)]=reduce(f[size_t(term.y)]+term.c*power(mpz_class(x),term.x));cp_trim(f);require(f.size()==5,"checker degree-four vertical chart");
        auto rational=cp_gcd(f,cp_add(cp_powmod(CPoly{0,1},modulus_p,f),CPoly{0,1},-1));CPoly product{1};
        for(int id:by_x[size_t(x)])product=cp_mul(product,CPoly{reduce(-points[size_t(id)].y),1});
        require(cp_monic(product)==rational,"checker complete rational vertical roots");total_rational_roots+=by_x[size_t(x)].size();
        if(rational.size()==5){require(by_x[size_t(x)].size()==4&&cp_scale(product,f.back())==f,"checker full split vertical product");std::array<int,4> support{};for(size_t j=0;j<4;++j)support[j]=by_x[size_t(x)][j];split_x.push_back(x);split_support.push_back(support);}
    }
    require(total_rational_roots==points.size(),"checker rational root census");
    const auto& old_fibers=accepted.at("pool").at("split_fibers").arr;require(old_fibers.size()==429&&split_x.size()>=old_fibers.size(),"checker split fibre counts");
    for(size_t i=0;i<old_fibers.size();++i){require(split_x[i]==old_fibers[i].at("x").integer(),"checker old split x prefix");for(size_t j=0;j<4;++j)require(split_support[i][j]==old_fibers[i].at("point_indices").arr[j].integer(),"checker old split support prefix");}
    require(split_x.size()-old_fibers.size()==size_t(claimed.at("new_split_fibers").integer()),"checker new split fibre count");

    std::vector<Affine> images;std::vector<std::array<int,2>> projection;images.reserve(points.size());projection.reserve(points.size());
    std::vector<Affine> canonical;std::map<std::pair<mpz_class,mpz_class>,int> canonical_index;
    for(const auto& q:accepted.at("projected_base").arr){auto p=read_point(q);require(!p.infinity&&p.y<=modulus_p-p.y,"checker accepted canonical sign");int id=int(canonical.size());canonical.push_back(p);require(canonical_index.emplace(std::make_pair(p.x,p.y),id).second,"checker accepted canonical distinctness");}
    int old_local=0,old_infinity=0;
    for(size_t i=0;i<old_count;++i){const auto& record=accepted.at("images").arr[i];auto actual=morphism.image(points[i].x,points[i].y),saved=read_point(record.at("point"));require(same(actual,saved),"checker accepted image replay");old_local+=evaluate(morphism.b,points[i].x,points[i].y)==0||evaluate(morphism.m,points[i].x,points[i].y)==0;old_infinity+=saved.infinity;images.push_back(saved);projection.push_back({record.at("projected_index").integer(),record.at("sign").integer()});}
    require(old_local==accepted.at("local_map_points").integer()&&old_infinity==accepted.at("infinity_images").integer(),"checker accepted exceptional counts");
    const auto& new_image_records=claimed.at("new_images").arr;require(new_image_records.size()==points.size()-old_count,"checker new image record count");int new_local=0,new_infinity=0,new_columns=0;
    for(size_t k=0;k<new_image_records.size();++k){size_t i=old_count+k;const auto& record=new_image_records[k];auto actual=morphism.image(points[i].x,points[i].y),saved=read_point(record.at("point"));require(same(actual,saved),"checker new image replay");bool local=evaluate(morphism.b,points[i].x,points[i].y)==0||evaluate(morphism.m,points[i].x,points[i].y)==0;require((record.at("local").scalar=="true")==local,"checker new local flag");new_local+=local;new_infinity+=saved.infinity;images.push_back(saved);
        auto q=ec.point(saved),multiple=ec.empty();ec.add(multiple,q,order_r);require(ec.zero(multiple),"checker new image subgroup");
        if(saved.infinity){require(record.at("projected_index").integer()==-1&&record.at("sign").integer()==0,"checker new infinity projection");projection.push_back({-1,0});continue;}
        Affine normalized=saved;int sign=1;if(normalized.y>modulus_p-normalized.y){normalized.y=reduce(-normalized.y);sign=-1;}auto [at,created]=canonical_index.emplace(std::make_pair(normalized.x,normalized.y),int(canonical.size()));if(created){canonical.push_back(normalized);++new_columns;}require(record.at("projected_index").integer()==at->second&&record.at("sign").integer()==sign,"checker new canonical projection");projection.push_back({at->second,sign});
    }
    require(new_local==claimed.at("new_local_map_points").integer()&&new_infinity==claimed.at("new_infinity_images").integer()&&new_columns==claimed.at("new_projected_columns").integer()&&canonical.size()==size_t(claimed.at("expanded_projected_columns").integer()),"checker new image aggregate counts");

    auto check_sum=[&](const CRow& row){auto sum=ec.empty();for(const auto& [column,n]:row){auto q=ec.point(canonical.at(size_t(column)));ec.add(sum,q,n);}require(ec.zero(sum),"checker OpenSSL transported row");};
    std::vector<int> reference;for(const auto& id:old_fibers[0].at("point_indices").arr)reference.push_back(id.integer());
    std::vector<CRow> vertical_rows;for(const auto& row:accepted.at("rows").arr){auto parsed=read_crow(row,int(canonical.size()));check_sum(parsed);vertical_rows.push_back(std::move(parsed));}
    const auto& new_vertical=claimed.at("new_vertical_sections").arr;require(new_vertical.size()==split_x.size()-old_fibers.size(),"checker new vertical list size");
    for(size_t k=0;k<new_vertical.size();++k){size_t i=old_fibers.size()+k;const auto& record=new_vertical[k];require(record.at("x").integer()==split_x[i],"checker new vertical x");const auto& ids=record.at("support").arr;require(ids.size()==4,"checker new vertical support size");CRow row;
        for(size_t j=0;j<4;++j){int id=ids[j].integer();require(id==split_support[i][j],"checker new vertical support");auto label=projection[size_t(id)];if(label[0]>=0)row[label[0]]+=label[1];}
        for(int id:reference){auto label=projection[size_t(id)];if(label[0]>=0)row[label[0]]-=label[1];}cr_clean(row);require(row==read_crow(record.at("row"),int(canonical.size())),"checker new vertical row bytes");check_sum(row);vertical_rows.push_back(std::move(row));
    }

    std::vector<mpz_class> inverse_difference(39999);for(int d=-19999;d<=19999;++d)if(d)inverse_difference[size_t(d+19999)]=inverse(reduce(d));
    uint64_t comparisons=0,repeated=0;std::map<std::string,ExpansionLine> candidates;std::vector<std::pair<mpz_class,int>> slopes;slopes.reserve(points.size());
    for(size_t i=old_count;i<points.size();++i){slopes.clear();for(size_t j=0;j<points.size();++j){int d=points[j].x-points[i].x;if(!d)continue;++comparisons;mpz_class m=reduce((points[j].y-points[i].y)*inverse_difference[size_t(d+19999)]);slopes.emplace_back(m,int(j));}
        std::sort(slopes.begin(),slopes.end(),[](const auto& a,const auto& b){return a.first<b.first;});for(size_t first=0;first<slopes.size();){size_t last=first+1;while(last<slopes.size()&&slopes[last].first==slopes[first].first)++last;if(last-first>=2){repeated+=last-first-1;mpz_class m=slopes[first].first,b=reduce(points[i].y-m*points[i].x);auto key=expansion_line_key(m,b);auto [at,created]=candidates.emplace(key,ExpansionLine{0,b,1,m,true,false,key});if(!created)at->second.secant=true;}first=last;}
        if((i-old_count+1)%500==0)std::cerr<<"checker new secant anchors "<<(i-old_count+1)<<"/"<<(points.size()-old_count)<<"\n";
    }
    uint64_t expected=0;for(size_t i=old_count;i<points.size();++i)expected+=points.size()-by_x[size_t(points[i].x)].size();require(comparisons==expected,"checker complete new-anchor comparisons");size_t secant_candidates=candidates.size();
    auto fx=derivative(morphism.curve,0),fy=derivative(morphism.curve,1);
    for(const auto& p:points){mpz_class a=evaluate(fx,p.x,p.y),b=evaluate(fy,p.x,p.y);require(a!=0||b!=0,"checker expanded smooth tangent");ExpansionLine line;if(b!=0){mpz_class m=reduce(-a*inverse(b)),c=reduce(p.y-m*p.x);line={0,c,1,m,false,true,expansion_line_key(m,c)};}else line={mpz_class(p.x),0,0,1,false,true,"V:"+std::to_string(p.x)};auto [at,created]=candidates.emplace(line.key,line);if(!created)at->second.tangent=true;}
    size_t tangent_distinct=candidates.size()-secant_candidates;

    std::vector<ExpansionSection> sections;size_t restriction_candidates=0,infinity_candidates=0,old_only=0;
    for(const auto& [key,line]:candidates){(void)key;if(line.dx==0)continue;++restriction_candidates;auto restriction=expansion_restrict(morphism.curve,line);if(restriction.size()!=5){++infinity_candidates;continue;}auto quotient=restriction;std::vector<int> support;
        for(size_t i=0;i<points.size();++i){if(points[i].y!=reduce(line.y0+line.dy*points[i].x))continue;mpz_class t=points[i].x;CPoly factor{reduce(-t),1};while(quotient.size()>1&&cp_eval(quotient,t)==0){auto division=cp_div(quotient,factor);require(division.second.empty(),"checker exact supported division");quotient=std::move(division.first);support.push_back(int(i));}}
        if(quotient.size()!=1||support.size()!=4)continue;
        CPoly product{restriction.back()};for(int id:support)product=cp_mul(product,CPoly{reduce(-points[size_t(id)].x),1});require(product==restriction,"checker complete expanded line product");bool has_new=false;for(int id:support)has_new|=size_t(id)>=old_count;if(!has_new){++old_only;continue;}sections.push_back({line,std::move(support),{}});
    }
    require(old_only==0,"checker old prefix has no closed nonvertical line");std::sort(sections.begin(),sections.end(),[](const ExpansionSection& a,const ExpansionSection& b){return a.line.key<b.line.key;});
    require(mpz_class(claimed.at("new_anchor_comparisons").scalar)==comparisons&&mpz_class(claimed.at("repeated_slope_hits").scalar)==repeated,"checker incremental secant counts");require(size_t(claimed.at("new_secant_candidates").integer())==secant_candidates&&size_t(claimed.at("distinct_tangent_lines").integer())==tangent_distinct,"checker candidate counts");require(size_t(claimed.at("restriction_candidates").integer())==restriction_candidates&&size_t(claimed.at("infinity_candidates").integer())==infinity_candidates&&size_t(claimed.at("new_closed_nonvertical_sections").integer())==sections.size(),"checker closure counts");

    const auto& section_records=claimed.at("nonvertical_sections").arr;require(section_records.size()==sections.size(),"checker nonvertical record count");for(size_t k=0;k<sections.size();++k){auto& section=sections[k];const auto& record=section_records[k];require(record.at("key").scalar==section.line.key,"checker line key");const auto& ids=record.at("support").arr;require(ids.size()==section.support.size(),"checker section support size");for(size_t j=0;j<ids.size();++j)require(ids[j].integer()==section.support[j],"checker section support bytes");for(int id:section.support){auto label=projection[size_t(id)];if(label[0]>=0)section.row[label[0]]+=label[1];}for(int id:reference){auto label=projection[size_t(id)];if(label[0]>=0)section.row[label[0]]-=label[1];}cr_clean(section.row);require(section.row==read_crow(record.at("row"),int(canonical.size())),"checker section row bytes");check_sum(section.row);}

    auto vertical_elimination=cr_eliminate(vertical_rows);require(vertical_elimination.rank==claimed.at("expanded_vertical_rank").integer()&&vertical_elimination.dependencies.size()==size_t(claimed.at("vertical_left_nullity").integer()),"checker expanded vertical rank");auto combined_rows=vertical_rows;for(const auto& section:sections)combined_rows.push_back(section.row);auto combined_elimination=cr_eliminate(combined_rows);require(combined_elimination.rank==claimed.at("combined_rank").integer()&&combined_elimination.dependencies.size()==size_t(claimed.at("combined_left_nullity").integer()),"checker combined rank");require(combined_elimination.rank-vertical_elimination.rank==claimed.at("line_rank_gain").integer()&&combined_elimination.rank-428==claimed.at("total_rank_gain").integer(),"checker rank gains");
    auto check_witnesses=[&](const Json& records,const std::vector<CRow>& rows,size_t expected_nullity){std::vector<CRow> witnesses;for(const auto& record:records.arr){auto witness=read_crow(record,int(rows.size()));CRow product;for(const auto& [id,n]:witness)cr_add(product,rows.at(size_t(id)),n);require(product.empty(),"checker claimed dependency product");witnesses.push_back(std::move(witness));}require(witnesses.size()==expected_nullity,"checker dependency count");if(!witnesses.empty())require(cr_eliminate(witnesses).rank==int(witnesses.size()),"checker independent dependency basis");};
    check_witnesses(claimed.at("vertical_dependencies"),vertical_rows,vertical_elimination.dependencies.size());check_witnesses(claimed.at("combined_dependencies"),combined_rows,combined_elimination.dependencies.size());
    require(claimed.at("actual_vertical_KM_checks").integer()==int(new_vertical.size())&&claimed.at("actual_nonvertical_KM_checks").integer()==int(sections.size()),"checker binds producer KM counts");

    const auto& companions=accepted.at("public_composition_companions").arr;require(companions.size()==4,"checker four public companions");for(const auto& c:companions)ec.composition(ec.point(read_point(c.at("point"))),ec.point(read_point(c.at("norm"))));
    int controls=0;{mpz_class x1=11,y1=7,x2=17,y2=19,x3=23,y3=31;require(reduce((y2-y1)*inverse(x2-x1))==reduce((y3-y1)*inverse(x3-x1)),"checker injected collinear triple");++controls;}
    must_reject([&]{require(comparisons-1==expected,"checker omitted new anchor comparison");});++controls;
    must_reject([&]{auto p=points[old_count];++p.y;require(evaluate(morphism.curve,p.x,p.y)==0,"checker changed new point");});++controls;
    must_reject([&]{auto p=points[0];auto a=evaluate(fx,p.x,p.y),b=evaluate(fy,p.x,p.y);mpz_class dx=b!=0?1:0,dy=b!=0?reduce(-a*inverse(b)+1):1;require(reduce(a*dx+b*dy)==0,"checker changed tangent");});++controls;
    must_reject([&]{const auto& record=new_vertical[0];int x=record.at("x").integer();ExpansionLine line{mpz_class(x),0,0,1,false,false,""};auto restriction=expansion_restrict(morphism.curve,line);CPoly product{restriction.back()};const auto& ids=record.at("support").arr;for(size_t i=0;i+1<ids.size();++i)product=cp_mul(product,CPoly{reduce(-points[size_t(ids[i].integer())].y),1});require(product==restriction,"checker changed vertical multiplicity");});++controls;
    must_reject([&]{auto row=vertical_rows[428];++row.begin()->second;check_sum(row);});++controls;
    {std::vector<CRow> duplicate{vertical_rows[428],vertical_rows[428]};auto e=cr_eliminate(duplicate);require(e.rank==1&&e.dependencies.size()==1,"checker duplicate dependency positive");auto witness=e.dependencies[0];++witness.begin()->second;CRow product;for(const auto& [id,n]:witness)cr_add(product,duplicate[size_t(id)],n);require(!product.empty(),"checker changed witness rejection");++controls;}
    require(claimed.at("controls").integer()>=7,"producer controls recorded");

    auto elapsed=std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now()-started).count();
    std::cout<<"{\"standing\":\"producer-unverified separate GMP/OpenSSL cross-check\",\"openssl\":\""<<OpenSSL_version(OPENSSL_VERSION)<<"\",\"vertical_restriction_checks\":20000,\"factor_base_point_checks\":"<<points.size()<<",\"old_point_image_checks\":"<<old_count<<",\"new_point_image_checks\":"<<points.size()-old_count<<",\"new_anchor_comparisons\":"<<comparisons<<",\"tangent_checks\":"<<points.size()<<",\"candidate_restriction_checks\":"<<restriction_candidates<<",\"new_vertical_relation_checks\":"<<new_vertical.size()<<",\"new_nonvertical_relation_checks\":"<<sections.size()<<",\"producer_vertical_KM_checks_bound\":"<<claimed.at("actual_vertical_KM_checks").integer()<<",\"producer_nonvertical_KM_checks_bound\":"<<claimed.at("actual_nonvertical_KM_checks").integer()<<",\"expanded_vertical_rank\":"<<vertical_elimination.rank<<",\"combined_rank\":"<<combined_elimination.rank<<",\"combined_left_nullity\":"<<combined_elimination.dependencies.size()<<",\"public_composition_checks\":"<<companions.size()<<",\"corruption_controls\":"<<controls<<",\"wall_us\":"<<elapsed<<",\"cpu_us\":"<<static_cast<long long>(1000000.0*(std::clock()-cpu)/CLOCKS_PER_SEC)<<",\"signed_independent_verdict\":false}\n";
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
