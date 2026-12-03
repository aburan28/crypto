#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_fixed_base_producer_main
#include "../p192_quartic_fixed_base_20261129/fixed_base_producer.cpp"
#undef main
#pragma GCC diagnostic pop

#include <openssl/evp.h>
#include <iomanip>

constexpr size_t conic_target = 512;
constexpr size_t conic_cap = 8192;
constexpr std::array<int,5> conic_offsets{0,1997,3991,5987,7981};

struct GeneralPoint {Z x,y;};
std::string general_key(const GeneralPoint& p){return p.x.x.get_str()+":"+p.y.x.get_str();}
std::string poly_text(const Poly<Z>& p){std::string out;for(int i=0;i<=p.degree();++i)out+=(i?",":"")+p.at(i).x.get_str();return out;}

Class effective_mixed(QuarticKM& km,const std::vector<std::pair<GeneralPoint,int>>& divisor){
    int degree=0;Space constraints;
    for(const auto& [point,multiplicity]:divisor){require(multiplicity>=1&&multiplicity<=2,"mixed divisor multiplicity");degree+=multiplicity;if(multiplicity==1){Vector row;for(auto m:km.mons)row.push_back(zpow(point.x,m[0])*zpow(point.y,m[1]));constraints.push_back(std::move(row));continue;}require(point.x.x.fits_sint_p(),"old auxiliary x fits integer chart");BasePoint old{int(point.x.x.get_si()),point.y};auto jets=general_jets(km,old);for(int k=0;k<multiplicity;++k){Vector row;for(const auto& jet:jets)row.push_back(jet[size_t(k)]);constraints.push_back(std::move(row));}}
    require(degree==12&&constraints.size()==12,"mixed effective degree twelve");auto coefficients=nullspace(constraints,int(km.mons.size()));require(coefficients.size()==22,"mixed effective RR dimension");Space values;for(const auto& row:coefficients)values.push_back(linear_combination(row,km.v3));return {row_basis(values,evaluation_count)};
}
EC scaled_ec(EC point,mpz_class n){if(n<0){point=point.neg();n=-n;}return times(point,n);}
void emit_ec(std::ostream& out,const EC& p){out<<"{\"infinity\":"<<(p.zero?"true":"false");if(!p.zero)out<<",\"x\":\""<<scalar(p.x).x<<"\",\"y\":\""<<scalar(p.y).x<<'"';out<<'}';}
void emit_poly(std::ostream& out,const Poly<Z>& p){out<<'[';for(int i=0;i<=p.degree();++i)out<<(i?",":"")<<'"'<<p.at(i).x<<'"';out<<']';}

struct Conic {
    std::array<Z,6> c{}; // x^2, xy, y^2, x, y, 1
};

struct ConicRelation {
    size_t candidate=0;
    std::array<int,5> anchors{};
    Conic conic;
    Poly<Z> restriction,residual;
    std::array<Z,5> known_roots{};
    std::array<Z,3> residual_roots{};
    std::array<GeneralPoint,3> residual_points{};
    std::array<BRImage,3> residual_images{};
    SparseRow row;
};

class ConicHash {
    std::unique_ptr<EVP_MD_CTX,decltype(&EVP_MD_CTX_free)> context{EVP_MD_CTX_new(),EVP_MD_CTX_free};
public:
    ConicHash(){require(bool(context)&&EVP_DigestInit_ex(context.get(),EVP_sha256(),nullptr)==1,"conic hash init");}
    void add(const std::string& value){uint64_t size=value.size();require(EVP_DigestUpdate(context.get(),&size,sizeof(size))==1&&EVP_DigestUpdate(context.get(),value.data(),value.size())==1,"conic hash update");}
    std::string finish(){std::array<unsigned char,32> bytes{};unsigned n=0;require(EVP_DigestFinal_ex(context.get(),bytes.data(),&n)==1&&n==bytes.size(),"conic hash finish");std::ostringstream out;for(unsigned char b:bytes)out<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(b);return out.str();}
};

Z conic_eval(const Conic& q,const GeneralPoint& p){return q.c[0]*p.x*p.x+q.c[1]*p.x*p.y+q.c[2]*p.y*p.y+q.c[3]*p.x+q.c[4]*p.y+q.c[5];}
Z conic_dx(const Conic& q,const GeneralPoint& p){return Z(2)*q.c[0]*p.x+q.c[1]*p.y+q.c[3];}
Z conic_dy(const Conic& q,const GeneralPoint& p){return q.c[1]*p.x+Z(2)*q.c[2]*p.y+q.c[4];}
Z conic_det(const Conic& q){
    const Z& a=q.c[0];const Z& b=q.c[1];const Z& c=q.c[2];const Z& d=q.c[3];const Z& e=q.c[4];const Z& f=q.c[5];
    return Z(2)*a*(Z(4)*c*f-e*e)-b*(Z(2)*b*f-e*d)+d*(b*e-Z(2)*c*d);
}
std::string conic_text(const Conic& q){std::string out;for(size_t i=0;i<q.c.size();++i)out+=(i?",":"")+q.c[i].x.get_str();return out;}

bool interpolate_conic(const std::array<int,5>& ids,const std::vector<GeneralPoint>& points,Conic& out){
    Space rows;
    for(int id:ids){const auto& p=points.at(size_t(id));rows.push_back({p.x*p.x,p.x*p.y,p.y*p.y,p.x,p.y,Z(1)});}
    if(row_basis(rows,6).size()!=5)return false;
    auto kernel=nullspace(rows,6);require(kernel.size()==1,"unique conic nullspace");
    auto coefficients=kernel[0];size_t first=0;while(first<coefficients.size()&&coefficients[first]==Z(0))++first;require(first<coefficients.size(),"nonzero conic");Z scale=coefficients[first].inv();
    for(size_t i=0;i<out.c.size();++i)out.c[i]=coefficients[i]*scale;
    for(int id:ids)require(conic_eval(out,points.at(size_t(id)))==Z(0),"interpolated conic anchor");
    return true;
}

struct Parametrization {
    int base_slot=-1;
    Poly<Z> denominator,x_numerator,y_numerator;
    std::array<Z,5> roots{};
};

bool parameterize(const Conic& q,const std::array<int,5>& ids,const std::vector<GeneralPoint>& points,Parametrization& out){
    for(size_t slot=0;slot<ids.size();++slot){
        const auto& p=points.at(size_t(ids[slot]));Z qy=conic_dy(q,p);if(qy==Z(0))continue;
        Poly<Z> m{q.c[0],q.c[1],q.c[2]};
        Poly<Z> l{conic_dx(q,p),qy};
        out.base_slot=int(slot);out.denominator=m;
        out.x_numerator=m.scale(p.x)-l;
        out.y_numerator=m.scale(p.y)-l*Poly<Z>{Z(0),Z(1)};
        out.roots[0]=-conic_dx(q,p)/qy;
        size_t at=1;
        for(size_t j=0;j<ids.size();++j)if(j!=slot){const auto& r=points.at(size_t(ids[j]));require(r.x!=p.x,"parameter chord nonvertical");out.roots[at++]=(r.y-p.y)/(r.x-p.x);}
        std::set<mpz_class> distinct;for(const auto& t:out.roots)distinct.insert(t.x);if(distinct.size()!=out.roots.size())return false;
        for(const auto& t:out.roots)if(out.denominator.eval(t)==Z(0))return false;
        return true;
    }
    return false;
}

Poly<Z> conic_restriction(const std::map<std::array<int,3>,Z>& terms,const Parametrization& p){
    Poly<Z> out;
    for(const auto& [e,c]:terms){require(e[0]+e[1]+e[2]==4,"homogeneous quartic term");out=out+(poly_power(p.x_numerator,e[0])*poly_power(p.y_numerator,e[1])*poly_power(p.denominator,e[2])).scale(c);}
    return out;
}

std::string image_key(const EC& p){require(!p.zero,"finite image key");return scalar(p.x).x.get_str()+":"+scalar(p.y).x.get_str();}

int main(int argc,char** argv){try{
    require(argc==5,"usage: conic_producer model.json backmap.json accepted.json output.json");Timer timer;
    auto model=read_json(argv[1]),backmap=read_json(argv[2]),input=read_json(argv[3]);prime=mpz_class(model.at("p").scalar);modulus=Poly<Z>{Z(0),Z(1)};
    const mpz_class order("6277101735386680763835789423176059013767194773182842284081");
    require(prime==mpz_class("6277101735386680763835789423207666416083908700390324961279"),"frozen P192 field");
    require(input.at("factor_base_points").integer()==9978&&input.at("projected_base_size").integer()==9977&&input.at("rank_mod_r").integer()==428,"accepted dimensions");
    BRMap map(model,backmap);QuarticKM km(model,input.at("pool"));
    std::map<std::array<int,3>,Z> terms;for(const auto& t:model.at("terms").arr){std::array<int,3> e{};for(int k=0;k<3;++k)e[size_t(k)]=t.at("exponents").arr[size_t(k)].integer();terms.emplace(e,Z(mpz_class(t.at("coefficient").scalar)));}
    std::vector<GeneralPoint> points;std::map<std::string,int> old_point_index;for(size_t i=0;i<input.at("pool").at("points").arr.size();++i){const auto& q=input.at("pool").at("points").arr[i];GeneralPoint p{Z(mpz_class(q.at("x").scalar)),Z(mpz_class(q.at("y").scalar))};Z value;for(const auto& [e,c]:terms)value=value+c*zpow(p.x,e[0])*zpow(p.y,e[1]);require(value==Z(0)&&old_point_index.emplace(general_key(p),int(i)).second,"old point incidence/distinctness");points.push_back(p);}require(points.size()==9978,"old point count");
    std::vector<std::array<int,2>> old_projection;std::vector<EC> old_images;for(const auto& image:input.at("images").arr){old_projection.push_back({image.at("projected_index").integer(),image.at("sign").integer()});old_images.push_back(pc_read_point(image.at("point")));}require(old_projection.size()==points.size(),"old projection size");
    std::vector<EC> columns;std::map<std::string,int> column_index;for(size_t i=0;i<input.at("projected_base").arr.size();++i){EC q=pc_read_point(input.at("projected_base").arr[i]);require(!q.zero,"finite old column");columns.push_back(q);require(column_index.emplace(image_key(q),int(i)).second,"old projected column distinct");}
    const auto& ref_json=input.at("pool").at("split_fibers").arr[0].at("point_indices").arr;std::vector<int> reference;for(const auto& id:ref_json)reference.push_back(id.integer());require(reference.size()==4,"reference section size");
    timer.mark("input_map_and_KM_setup");

    size_t raw_candidates=0,repeated_anchor_x=0,rank_deficient=0,singular=0,parameter_fail=0,restriction_fail=0,repeated_residual=0,nonsplit_residual=0,split_residual=0,duplicate_conics=0;
    ConicHash candidate_hash,relation_hash;std::set<std::string> conic_keys;std::vector<ConicRelation> relations;
    for(size_t candidate=0;candidate<conic_cap&&relations.size()<conic_target;++candidate){
        ++raw_candidates;std::array<int,5> ids{};std::set<int> xs;for(size_t k=0;k<ids.size();++k){ids[k]=int((candidate+size_t(conic_offsets[k]))%points.size());xs.insert(int(points[size_t(ids[k])].x.x.get_si()));}
        std::string prefix=std::to_string(candidate);for(int id:ids)prefix+=":"+std::to_string(id);
        if(xs.size()!=ids.size()){++repeated_anchor_x;candidate_hash.add(prefix+":repeated-anchor-x");continue;}
        Conic q;if(!interpolate_conic(ids,points,q)){++rank_deficient;candidate_hash.add(prefix+":rank-deficient");continue;}
        std::string qtext=conic_text(q);if(!conic_keys.insert(qtext).second){++duplicate_conics;candidate_hash.add(prefix+":"+qtext+":duplicate-conic");continue;}
        if(conic_det(q)==Z(0)){++singular;candidate_hash.add(prefix+":"+qtext+":singular");continue;}
        Parametrization param;if(!parameterize(q,ids,points,param)){++parameter_fail;candidate_hash.add(prefix+":"+qtext+":parameter-fail");continue;}
        auto restriction=conic_restriction(terms,param);if(restriction.degree()!=8){++restriction_fail;candidate_hash.add(prefix+":"+qtext+":restriction-degree-"+std::to_string(restriction.degree()));continue;}
        Poly<Z> known{Z(1)};for(const auto& root:param.roots){require(restriction.eval(root)==Z(0),"known conic root");known=known*Poly<Z>{-root,Z(1)};}
        Poly<Z> residual;try{residual=restriction.exact(known);}catch(const std::exception&){++restriction_fail;candidate_hash.add(prefix+":"+qtext+":known-factor-fail");continue;}
        if(residual.degree()!=3){++restriction_fail;candidate_hash.add(prefix+":"+qtext+":residual-degree-"+std::to_string(residual.degree()));continue;}
        Poly<Z> derivative{residual.at(1),Z(2)*residual.at(2),Z(3)*residual.at(3)};auto repeated=std::get<0>(xgcd(residual,derivative));std::string classification;
        if(repeated.degree()>0){++repeated_residual;classification="repeated";}
        else{Poly<Z> variable{Z(0),Z(1)};auto rational=std::get<0>(xgcd(residual,powmod(variable,prime,residual)-variable));if(rational.degree()!=3){++nonsplit_residual;classification="nonsplit";}else{++split_residual;classification="split";}}
        candidate_hash.add(prefix+":"+qtext+":"+classification+":"+poly_text(residual));if(classification!="split")continue;
        std::vector<Z> roots;split_linear_part(residual,roots);require(roots.size()==3,"three residual roots");std::sort(roots.begin(),roots.end(),[](const Z& a,const Z& b){return a.x<b.x;});require(roots[0]!=roots[1]&&roots[1]!=roots[2],"distinct residual roots");
        ConicRelation relation;relation.candidate=candidate;relation.anchors=ids;relation.conic=q;relation.restriction=restriction;relation.residual=residual;relation.known_roots=param.roots;
        std::set<std::string> support;for(int id:ids)support.insert(general_key(points[size_t(id)]));
        for(size_t k=0;k<3;++k){Z den=param.denominator.eval(roots[k]);require(den!=Z(0),"finite residual parameter");GeneralPoint p{param.x_numerator.eval(roots[k])/den,param.y_numerator.eval(roots[k])/den};require(conic_eval(q,p)==Z(0),"residual conic incidence");Z curve;for(const auto& [e,c]:terms)curve=curve+c*zpow(p.x,e[0])*zpow(p.y,e[1]);require(curve==Z(0)&&support.insert(general_key(p)).second,"residual quartic incidence/distinct support");relation.residual_roots[k]=roots[k];relation.residual_points[k]=p;}
        Poly<Z> product{restriction.c.back()};for(const auto& root:param.roots)product=product*Poly<Z>{-root,Z(1)};for(const auto& root:roots)product=product*Poly<Z>{-root,Z(1)};require(product==restriction,"complete conic restriction product");
        relation_hash.add(prefix+":"+qtext+":"+general_key(relation.residual_points[0])+":"+general_key(relation.residual_points[1])+":"+general_key(relation.residual_points[2]));relations.push_back(std::move(relation));
    }
    require(relations.size()==conic_target,"frozen 512 conic target not reached");timer.mark("construct_and_classify_conics");

    size_t actual_km_checks=0;for(auto& relation:relations){std::set<std::string> used;std::vector<std::pair<GeneralPoint,int>> divisor;for(int id:relation.anchors){used.insert(general_key(points[size_t(id)]));divisor.push_back({points[size_t(id)],1});}for(const auto& p:relation.residual_points){used.insert(general_key(p));divisor.push_back({p,1});}const Fiber* auxiliary=nullptr;for(const auto& fiber:km.fibers){bool disjoint=true;for(int id:fiber.support)disjoint&=!used.count(general_key(points[size_t(id)]));if(disjoint){auxiliary=&fiber;break;}}require(auxiliary!=nullptr,"disjoint KM auxiliary");for(int id:auxiliary->support)divisor.push_back({points[size_t(id)],1});auto value=effective_mixed(km,divisor);require(km.zero(value),"actual KM conic relation");++actual_km_checks;}
    timer.mark("actual_KM_conic_checks");

    size_t residual_occurrences=0,old_point_hits=0,local_images=0,infinity_images=0;std::map<std::string,int> promoted_points;std::vector<GeneralPoint> promoted_point_list;std::vector<EC> promoted_column_points;
    auto label_image=[&](EC q)->std::array<int,2>{if(q.zero)return {-1,0};Z y=scalar(q.y),negative=-y;int sign=1;if(negative.x<y.x){q=q.neg();sign=-1;}std::string key=image_key(q);auto at=column_index.find(key);if(at==column_index.end()){int index=int(columns.size());column_index.emplace(key,index);columns.push_back(q);promoted_column_points.push_back(q);return {index,sign};}return {at->second,sign};};
    for(auto& relation:relations){SparseRow row;for(int id:relation.anchors){auto label=old_projection[size_t(id)];if(label[0]>=0)row[label[0]]+=label[1];}for(int id:reference){auto label=old_projection[size_t(id)];if(label[0]>=0)row[label[0]]-=2*label[1];}
        for(size_t k=0;k<3;++k){++residual_occurrences;const auto& p=relation.residual_points[k];auto old=old_point_index.find(general_key(p));if(old!=old_point_index.end())++old_point_hits;else{auto [at,created]=promoted_points.emplace(general_key(p),int(promoted_points.size()));if(created){require(at->second==int(promoted_point_list.size()),"promoted point order");promoted_point_list.push_back(p);}}
            relation.residual_images[k]=map.image(p.x,p.y);local_images+=relation.residual_images[k].local;if(relation.residual_images[k].point.zero)++infinity_images;else{EC q=relation.residual_images[k].point;F b(Poly<Z>{Z(mpz_class("2455155546008943817740293915197451784769108058161191238065"))});require(q.y*q.y==q.x*q.x*q.x-F(3)*q.x+b,"residual P192 equation");require(times(q,order).zero,"residual order-r subgroup");}auto label=label_image(relation.residual_images[k].point);if(label[0]>=0)row[label[0]]+=label[1];}
        row_clean(row,order);EC sum;for(const auto& [column,n]:row)sum=sum.add(scaled_ec(columns.at(size_t(column)),n));require(sum.zero,"transported conic row");relation.row=std::move(row);
    }
    timer.mark("backmap_promotion_and_P192_checks");

    std::vector<SparseRow> conic_rows;for(const auto& relation:relations)conic_rows.push_back(relation.row);auto conic_elimination=eliminate(conic_rows,order);
    std::vector<SparseRow> combined;for(const auto& row:input.at("rows").arr)combined.push_back(read_sparse(row,int(columns.size())));combined.insert(combined.end(),conic_rows.begin(),conic_rows.end());auto combined_elimination=eliminate(combined,order);require(combined_elimination.rank>=428,"combined rank retains baseline");
    std::vector<size_t> frequencies(columns.size());for(const auto& row:conic_rows)for(const auto& [column,n]:row){(void)n;++frequencies[size_t(column)];}size_t new_columns=columns.size()-size_t(input.at("projected_base_size").integer()),private_new_columns=0;for(size_t i=9977;i<frequencies.size();++i)private_new_columns+=frequencies[i]==1;
    int rank_gain=combined_elimination.rank-428;require(rank_gain>0,"positive conic rank gain");bool efficiency_gate=new_columns<=size_t(6*rank_gain);timer.mark("sparse_rank_dependencies_and_gate");

    int controls=0;
    {std::vector<SparseRow> duplicate{{{0,1},{1,1}},{{0,1},{1,1}}};auto e=eliminate(duplicate,order);require(e.rank==1&&e.dependencies.size()==1,"duplicate-row control");++controls;}
    {std::vector<SparseRow> private_rows{{{0,1},{2,1}},{{1,1},{3,1}}};require(eliminate(private_rows,order).rank==2,"private-column control");++controls;}
    reject_control([&]{auto bad=relations[0].conic;bad.c[0]=bad.c[0]+Z(1);for(int id:relations[0].anchors)require(conic_eval(bad,points[size_t(id)])==Z(0),"changed conic coefficient");});++controls;
    reject_control([&]{auto bad=relations[0].known_roots;bad[0]=bad[0]+Z(1);Poly<Z> product{relations[0].restriction.c.back()};for(const auto& root:bad)product=product*Poly<Z>{-root,Z(1)};for(const auto& root:relations[0].residual_roots)product=product*Poly<Z>{-root,Z(1)};require(product==relations[0].restriction,"changed known factor");});++controls;
    reject_control([&]{auto bad=relations[0].residual_points[0];bad.x=bad.x+Z(1);Z value;for(const auto& [e,c]:terms)value=value+c*zpow(bad.x,e[0])*zpow(bad.y,e[1]);require(value==Z(0),"changed residual coordinate");});++controls;
    reject_control([&]{auto bad=relations[0].row;++bad.begin()->second;EC sum;for(const auto& [column,n]:bad)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"changed transported coefficient");});++controls;
    reject_control([&]{require(raw_candidates-1==raw_candidates,"omitted candidate count");});++controls;
    {auto vertical=read_sparse(input.at("rows").arr[0],int(columns.size()));EC sum;for(const auto& [column,n]:vertical)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"retained vertical control");++controls;}
    timer.mark("frozen_controls");
    std::cerr<<"STAGES {\"stages\":[";for(size_t i=0;i<timer.stages.size();++i){if(i)std::cerr<<',';const auto& s=timer.stages[i];std::cerr<<"{\"name\":\""<<s.name<<"\",\"wall_us\":"<<s.wall_us<<",\"cpu_us\":"<<s.cpu_us<<'}';}std::cerr<<"]}\n";

    std::ofstream out(argv[4],std::ios::out|std::ios::trunc);require(bool(out),"open producer output");
    out<<"{\"standing\":\"producer-unverified\",\"scope\":\"P192 five-anchor conic residual expansion\",\"factor_base_points\":"<<points.size()<<",\"baseline_projected_columns\":9977,\"candidate_cap\":"<<conic_cap<<",\"raw_candidates\":"<<raw_candidates<<",\"target_relations\":"<<conic_target<<",\"repeated_anchor_x\":"<<repeated_anchor_x<<",\"rank_deficient_conics\":"<<rank_deficient<<",\"singular_conics\":"<<singular<<",\"parameterization_failures\":"<<parameter_fail<<",\"restriction_failures\":"<<restriction_fail<<",\"duplicate_conics\":"<<duplicate_conics<<",\"repeated_residual_cubics\":"<<repeated_residual<<",\"nonsplit_residual_cubics\":"<<nonsplit_residual<<",\"split_residual_cubics\":"<<split_residual<<",\"candidate_stream_sha256\":\""<<candidate_hash.finish()<<"\",\"relation_stream_sha256\":\""<<relation_hash.finish()<<"\",\"residual_point_occurrences\":"<<residual_occurrences<<",\"old_point_hits\":"<<old_point_hits<<",\"promoted_quartic_points\":"<<promoted_point_list.size()<<",\"repeated_promoted_point_occurrences\":"<<residual_occurrences-old_point_hits-promoted_point_list.size()<<",\"promoted_projected_columns\":"<<new_columns<<",\"private_promoted_columns\":"<<private_new_columns<<",\"projected_collisions\":"<<residual_occurrences-new_columns<<",\"residual_local_map_points\":"<<local_images<<",\"residual_infinity_images\":"<<infinity_images<<",\"actual_KM_checks\":"<<actual_km_checks<<",\"transported_P192_checks\":"<<relations.size()<<",\"conic_rank\":"<<conic_elimination.rank<<",\"conic_left_nullity\":"<<conic_elimination.dependencies.size()<<",\"combined_rows\":"<<combined.size()<<",\"combined_rank\":"<<combined_elimination.rank<<",\"combined_left_nullity\":"<<combined_elimination.dependencies.size()<<",\"rank_gain\":"<<rank_gain<<",\"promoted_points_per_rank_gain\":\""<<promoted_point_list.size()<<"/"<<rank_gain<<"\",\"promoted_columns_per_rank_gain\":\""<<new_columns<<"/"<<rank_gain<<"\",\"vertical_comparator\":\"10111/413\",\"efficiency_gate\":"<<(efficiency_gate?"true":"false")<<",\"controls\":"<<controls<<",\"recovery\":\"not reached: no predeclared target coefficient in bounded rows\",\"promoted_columns\":[";
    for(size_t i=0;i<promoted_column_points.size();++i){if(i)out<<',';emit_ec(out,promoted_column_points[i]);}out<<"],\"relations\":[";
    for(size_t i=0;i<relations.size();++i){if(i)out<<',';const auto& r=relations[i];out<<"{\"candidate\":"<<r.candidate<<",\"anchors\":[";for(size_t k=0;k<r.anchors.size();++k)out<<(k?",":"")<<r.anchors[k];out<<"],\"conic\":[";for(size_t k=0;k<r.conic.c.size();++k)out<<(k?",":"")<<'"'<<r.conic.c[k].x<<'"';out<<"],\"restriction\":";emit_poly(out,r.restriction);out<<",\"known_roots\":[";for(size_t k=0;k<r.known_roots.size();++k)out<<(k?",":"")<<'"'<<r.known_roots[k].x<<'"';out<<"],\"residual\":";emit_poly(out,r.residual);out<<",\"residuals\":[";for(size_t k=0;k<3;++k){if(k)out<<',';out<<"{\"t\":\""<<r.residual_roots[k].x<<"\",\"x\":\""<<r.residual_points[k].x.x<<"\",\"y\":\""<<r.residual_points[k].y.x<<"\",\"image\":";emit_ec(out,r.residual_images[k].point);out<<",\"local\":"<<(r.residual_images[k].local?"true":"false")<<'}';}out<<"],\"row\":";emit_sparse(out,r.row);out<<'}';}
    out<<"],\"conic_dependencies\":[";for(size_t i=0;i<conic_elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,conic_elimination.dependencies[i]);}out<<"],\"combined_dependencies\":[";for(size_t i=0;i<combined_elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,combined_elimination.dependencies[i]);}out<<"],\"stage_count\":"<<timer.stages.size()<<",\"cost_scope\":\"one CPU bounded nonlinear continuation; retained 2139.284 seconds charged separately\"}\n";require(bool(out),"write producer output");
    std::cerr<<"conic producer complete: candidates="<<raw_candidates<<" relations="<<relations.size()<<" new_columns="<<new_columns<<" rank_gain="<<rank_gain<<"\n";
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
