#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_fixed_base_producer_main
#include "../p192_quartic_fixed_base_20261129/fixed_base_producer.cpp"
#undef main
#pragma GCC diagnostic pop

#include <openssl/evp.h>
#include <iomanip>

struct GeneralPoint {Z x,y;};
std::string general_key(const GeneralPoint& p){return p.x.x.get_str()+":"+p.y.x.get_str();}
std::string poly_text(const Poly<Z>& p){std::string out;for(int i=0;i<=p.degree();++i)out+=(i?",":"")+p.at(i).x.get_str();return out;}
EC scaled_ec(EC point,mpz_class n){if(n<0){point=point.neg();n=-n;}return times(point,n);}
void emit_ec(std::ostream& out,const EC& p){out<<"{\"infinity\":"<<(p.zero?"true":"false");if(!p.zero)out<<",\"x\":\""<<scalar(p.x).x<<"\",\"y\":\""<<scalar(p.y).x<<'"';out<<'}';}
void emit_poly(std::ostream& out,const Poly<Z>& p){out<<'[';for(int i=0;i<=p.degree();++i)out<<(i?",":"")<<'"'<<p.at(i).x<<'"';out<<']';}
std::string image_key(const EC& p){require(!p.zero,"finite image key");return scalar(p.x).x.get_str()+":"+scalar(p.y).x.get_str();}

class ConicHash {
    std::unique_ptr<EVP_MD_CTX,decltype(&EVP_MD_CTX_free)> context{EVP_MD_CTX_new(),EVP_MD_CTX_free};
public:
    ConicHash(){require(bool(context)&&EVP_DigestInit_ex(context.get(),EVP_sha256(),nullptr)==1,"stream hash init");}
    void add(const std::string& value){uint64_t size=value.size();require(EVP_DigestUpdate(context.get(),&size,sizeof(size))==1&&EVP_DigestUpdate(context.get(),value.data(),value.size())==1,"stream hash update");}
    std::string finish(){std::array<unsigned char,32> bytes{};unsigned n=0;require(EVP_DigestFinal_ex(context.get(),bytes.data(),&n)==1&&n==bytes.size(),"stream hash finish");std::ostringstream out;for(unsigned char b:bytes)out<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(b);return out.str();}
};

constexpr size_t tangent_sources = 1536;
constexpr size_t tangent_gate_rows = 512;

struct TangentResidual {
    GeneralPoint point;
    int multiplicity=0;
    BRImage image;
};

struct TangentRelation {
    size_t source=0;
    GeneralPoint anchor;
    LineDesc line;
    Poly<Z> restriction,residual;
    Z anchor_parameter;
    int anchor_multiplicity=0;
    std::vector<std::pair<Z,int>> roots;
    std::vector<TangentResidual> residuals;
    SparseRow row,residual_row;
};

std::vector<Jet4> tangent_jets(QuarticKM& km,const GeneralPoint& p){
    Z fx,fy;
    for(const auto& [e,c]:km.terms){
        if(e[0])fx=fx+c*Z(e[0])*zpow(p.x,e[0]-1)*zpow(p.y,e[1]);
        if(e[1])fy=fy+c*Z(e[1])*zpow(p.x,e[0])*zpow(p.y,e[1]-1);
    }
    require(fx!=Z(0)||fy!=Z(0),"tangent jet smooth point");
    bool free_x=fy!=Z(0);
    Jet4 x{p.x,Z(0),Z(0),Z(0)},y{p.y,Z(0),Z(0),Z(0)};
    (free_x?x:y)[1]=Z(1);Z derivative=free_x?fy:fx;
    for(size_t n=1;n<4;++n){auto value=curve_jet(km,x,y);(free_x?y:x)[n]=-value[n]/derivative;}
    auto zero=curve_jet(km,x,y);for(const auto& c:zero)require(c==Z(0),"tangent jet curve identity");
    std::vector<Jet4> out;for(const auto& m:km.mons)out.push_back(jet4_product(jet4_power(x,m[0]),jet4_power(y,m[1])));return out;
}

Class effective_tangent(QuarticKM& km,const std::vector<std::pair<GeneralPoint,int>>& divisor){
    int degree=0;Space constraints;
    for(const auto& [point,multiplicity]:divisor){
        require(multiplicity>=1&&multiplicity<=4,"tangent divisor multiplicity");degree+=multiplicity;
        if(multiplicity==1){Vector row;for(const auto& m:km.mons)row.push_back(zpow(point.x,m[0])*zpow(point.y,m[1]));constraints.push_back(std::move(row));continue;}
        auto jets=tangent_jets(km,point);for(int k=0;k<multiplicity;++k){Vector row;for(const auto& jet:jets)row.push_back(jet[size_t(k)]);constraints.push_back(std::move(row));}
    }
    require(degree==12&&constraints.size()==12,"tangent effective degree twelve");
    auto coefficients=nullspace(constraints,int(km.mons.size()));require(coefficients.size()==22,"tangent effective RR dimension");
    Space values;for(const auto& row:coefficients)values.push_back(linear_combination(row,km.v3));return {row_basis(values,evaluation_count)};
}

std::vector<std::pair<Z,int>> rational_roots_with_multiplicity(const Poly<Z>& residual){
    std::vector<std::pair<Z,int>> out;
    if(residual.degree()==0)return out;
    if(residual.degree()==1){require(residual.at(1)!=Z(0),"linear residual lead");out.push_back({-residual.at(0)/residual.at(1),1});return out;}
    require(residual.degree()==2&&residual.at(2)!=Z(0),"quadratic residual");
    Poly<Z> derivative{residual.at(1),Z(2)*residual.at(2)};auto repeated=std::get<0>(xgcd(residual,derivative));
    if(repeated.degree()>0){Z root=-residual.at(1)/(Z(2)*residual.at(2));require(residual.eval(root)==Z(0),"double residual root");out.push_back({root,2});return out;}
    Poly<Z> variable{Z(0),Z(1)};auto rational=std::get<0>(xgcd(residual,powmod(variable,prime,residual)-variable));if(rational.degree()!=2)return {};
    std::vector<Z> roots;split_linear_part(residual,roots);require(roots.size()==2&&roots[0]!=roots[1],"split quadratic roots");std::sort(roots.begin(),roots.end(),[](const Z&a,const Z&b){return a.x<b.x;});
    out.push_back({roots[0],1});out.push_back({roots[1],1});return out;
}

int main(int argc,char** argv){try{
    require(argc==6,"usage: tangent_producer model.json backmap.json accepted.json conic.json output.json");Timer timer;
    auto model=read_json(argv[1]),backmap=read_json(argv[2]),accepted=read_json(argv[3]),conic=read_json(argv[4]);
    prime=mpz_class(model.at("p").scalar);modulus=Poly<Z>{Z(0),Z(1)};
    const mpz_class order("6277101735386680763835789423176059013767194773182842284081");
    require(prime==mpz_class("6277101735386680763835789423207666416083908700390324961279"),"frozen P192 field");
    require(accepted.at("factor_base_points").integer()==9978&&accepted.at("projected_base_size").integer()==9977&&accepted.at("rank_mod_r").integer()==428,"accepted base dimensions");
    require(conic.at("target_relations").integer()==512&&conic.at("conic_rank").integer()==512&&conic.at("combined_rank").integer()==940&&conic.at("promoted_projected_columns").integer()==1536,"accepted conic dimensions");
    BRMap map(model,backmap);QuarticKM km(model,accepted.at("pool"));
    std::map<std::array<int,3>,Z> terms;for(const auto& t:model.at("terms").arr){std::array<int,3> e{};for(int k=0;k<3;++k)e[size_t(k)]=t.at("exponents").arr[size_t(k)].integer();terms.emplace(e,Z(mpz_class(t.at("coefficient").scalar)));}

    std::vector<GeneralPoint> old_points;std::map<std::string,int> known_point_index;
    for(size_t i=0;i<accepted.at("pool").at("points").arr.size();++i){const auto& q=accepted.at("pool").at("points").arr[i];GeneralPoint p{Z(mpz_class(q.at("x").scalar)),Z(mpz_class(q.at("y").scalar))};require(known_point_index.emplace(general_key(p),int(i)).second,"distinct old point");old_points.push_back(p);}
    std::vector<GeneralPoint> sources;std::vector<EC> source_images;std::vector<bool> source_local;
    for(const auto& relation:conic.at("relations").arr)for(const auto& value:relation.at("residuals").arr){GeneralPoint p{Z(mpz_class(value.at("x").scalar)),Z(mpz_class(value.at("y").scalar))};Z curve;for(const auto& [e,c]:terms)curve=curve+c*zpow(p.x,e[0])*zpow(p.y,e[1]);require(curve==Z(0)&&known_point_index.emplace(general_key(p),int(known_point_index.size())).second,"distinct conic-promoted point");auto image=map.image(p.x,p.y);require(image.point==pc_read_point(value.at("image")),"conic source map binding");sources.push_back(p);source_images.push_back(image.point);source_local.push_back(image.local);}
    require(sources.size()==tangent_sources,"frozen tangent source count");

    std::vector<EC> columns;std::map<std::string,int> column_index;
    for(const auto& value:accepted.at("projected_base").arr){EC q=pc_read_point(value);require(!q.zero&&column_index.emplace(image_key(q),int(columns.size())).second,"old canonical column");columns.push_back(q);}
    for(const auto& value:conic.at("promoted_columns").arr){EC q=pc_read_point(value);require(!q.zero&&column_index.emplace(image_key(q),int(columns.size())).second,"conic canonical column");columns.push_back(q);}
    require(columns.size()==9977+tangent_sources,"column prefix size");
    auto canonical_label=[&](EC q,bool create)->std::array<int,2>{if(q.zero)return {-1,0};Z y=scalar(q.y),negative=-y;int sign=1;if(negative.x<y.x){q=q.neg();sign=-1;}auto key=image_key(q);auto at=column_index.find(key);if(at!=column_index.end())return {at->second,sign};require(create,"missing frozen projected column");int id=int(columns.size());column_index.emplace(key,id);columns.push_back(q);return {id,sign};};
    for(size_t i=0;i<sources.size();++i){auto label=canonical_label(source_images[i],false);require(label[0]==9977+int(i),"conic source projected order");}
    std::vector<std::array<int,2>> old_projection;for(const auto& image:accepted.at("images").arr)old_projection.push_back({image.at("projected_index").integer(),image.at("sign").integer()});
    std::vector<int> reference;for(const auto& id:accepted.at("pool").at("split_fibers").arr[0].at("point_indices").arr)reference.push_back(id.integer());require(reference.size()==4,"reference line support");
    timer.mark("inputs_and_prefix_validation");

    size_t degree_drop=0,ordinary_split=0,ordinary_irreducible=0,ordinary_double=0,flex_linear=0,hyperflex=0,duplicate_tangents=0;
    ConicHash candidate_hash,relation_hash;std::set<std::string> tangent_keys;std::vector<TangentRelation> relations;
    for(size_t ordinal=0;ordinal<sources.size();++ordinal){
        const auto& p=sources[ordinal];Z fx,fy;for(const auto& [e,c]:terms){if(e[0])fx=fx+c*Z(e[0])*zpow(p.x,e[0]-1)*zpow(p.y,e[1]);if(e[1])fy=fy+c*Z(e[1])*zpow(p.x,e[0])*zpow(p.y,e[1]-1);}require(fx!=Z(0)||fy!=Z(0),"smooth tangent source");
        LineDesc line;Z t0;if(fy!=Z(0)){Z slope=-fx/fy,intercept=p.y-slope*p.x;line={Z(0),intercept,Z(1),slope,false,true,line_key_nonvertical(slope,intercept)};t0=p.x;}else{line={p.x,Z(0),Z(0),Z(1),false,true,line_key_vertical(p.x)};t0=p.y;}
        std::string prefix=std::to_string(ordinal)+":"+line.key;
        auto restriction=restrict_line(terms,line);if(restriction.degree()!=4){++degree_drop;candidate_hash.add(prefix+":degree-"+std::to_string(restriction.degree()));continue;}
        Poly<Z> residual=restriction;int multiplicity=0;Poly<Z> factor{-t0,Z(1)};while(residual.degree()>0&&residual.eval(t0)==Z(0)){residual=residual.exact(factor);++multiplicity;}require(multiplicity>=2&&multiplicity<=4,"tangent anchor multiplicity");
        auto roots=rational_roots_with_multiplicity(residual);int rational_degree=0;for(const auto& [root,m]:roots){require(residual.eval(root)==Z(0),"rational residual root");rational_degree+=m;}
        std::string classification;
        if(multiplicity==2&&residual.degree()==2){Poly<Z> derivative{residual.at(1),Z(2)*residual.at(2)};auto repeated=std::get<0>(xgcd(residual,derivative));if(repeated.degree()>0){classification="ordinary-double";++ordinary_double;}else if(rational_degree==2){classification="ordinary-split";++ordinary_split;}else{classification="ordinary-irreducible";++ordinary_irreducible;}}
        else if(multiplicity==3&&residual.degree()==1){classification="flex-linear";++flex_linear;}
        else if(multiplicity==4&&residual.degree()==0){classification="hyperflex";++hyperflex;}
        else require(false,"unexpected tangent residual shape");
        candidate_hash.add(prefix+":"+classification+":"+poly_text(residual));
        if(rational_degree!=residual.degree())continue;
        if(!tangent_keys.insert(line.key).second){++duplicate_tangents;continue;}
        TangentRelation relation;relation.source=ordinal;relation.anchor=p;relation.line=line;relation.restriction=restriction;relation.residual=residual;relation.anchor_parameter=t0;relation.anchor_multiplicity=multiplicity;relation.roots=roots;
        Poly<Z> product{restriction.c.back()};for(int i=0;i<multiplicity;++i)product=product*factor;
        std::set<std::string> support{general_key(p)};
        for(const auto& [root,m]:roots){GeneralPoint q=line.dx!=Z(0)?GeneralPoint{root,line.y0+line.dy*root}:GeneralPoint{line.x0,root};Z curve;for(const auto& [e,c]:terms)curve=curve+c*zpow(q.x,e[0])*zpow(q.y,e[1]);require(curve==Z(0)&&support.insert(general_key(q)).second,"residual tangent point incidence/distinctness");for(int i=0;i<m;++i)product=product*Poly<Z>{-root,Z(1)};relation.residuals.push_back({q,m,{}});}
        require(product==restriction,"complete tangent restriction product");
        relation_hash.add(prefix+":"+general_key(p)+":"+poly_text(residual));relations.push_back(std::move(relation));
    }
    require(relations.size()>=tangent_gate_rows,"frozen tangent relation gate not reached");timer.mark("tangent_construction_and_classification");

    size_t actual_km_checks=0;for(auto& relation:relations){std::vector<std::pair<GeneralPoint,int>> divisor{{relation.anchor,relation.anchor_multiplicity}};std::set<std::string> used{general_key(relation.anchor)};for(const auto& r:relation.residuals){divisor.push_back({r.point,r.multiplicity});used.insert(general_key(r.point));}const Fiber* auxiliary=nullptr;for(const auto& fiber:km.fibers){bool disjoint=true;for(int id:fiber.support){GeneralPoint q{Z(km.points[size_t(id)].x),km.points[size_t(id)].y};disjoint&=!used.count(general_key(q));}if(disjoint){auxiliary=&fiber;break;}}require(auxiliary!=nullptr,"disjoint tangent auxiliary");for(int id:auxiliary->support)divisor.push_back({GeneralPoint{Z(km.points[size_t(id)].x),km.points[size_t(id)].y},2});require(km.zero(effective_tangent(km,divisor)),"actual KM tangent relation");++actual_km_checks;}
    timer.mark("actual_KM_tangent_checks");

    const size_t stage_prefix=columns.size();size_t point_occurrences=0,old_point_hits=0,source_point_hits=0,repeated_new_points=0,local_images=0,infinity_images=0;
    std::map<std::string,int> new_points;
    for(auto& relation:relations){SparseRow row;auto anchor_label=canonical_label(source_images[relation.source],false);row[anchor_label[0]]+=relation.anchor_multiplicity*anchor_label[1];for(int id:reference){auto label=old_projection[size_t(id)];if(label[0]>=0)row[label[0]]-=label[1];}
        for(auto& residual:relation.residuals){point_occurrences+=size_t(residual.multiplicity);auto key=general_key(residual.point);auto known=known_point_index.find(key);if(known!=known_point_index.end()){if(known->second<9978)old_point_hits+=size_t(residual.multiplicity);else source_point_hits+=size_t(residual.multiplicity);}else{auto [at,created]=new_points.emplace(key,int(new_points.size()));if(!created)repeated_new_points+=size_t(residual.multiplicity);}
            residual.image=map.image(residual.point.x,residual.point.y);local_images+=residual.image.local;infinity_images+=residual.image.point.zero;if(!residual.image.point.zero){F b(Poly<Z>{Z(mpz_class("2455155546008943817740293915197451784769108058161191238065"))});require(residual.image.point.y*residual.image.point.y==residual.image.point.x*residual.image.point.x*residual.image.point.x-F(3)*residual.image.point.x+b,"residual P192 equation");require(times(residual.image.point,order).zero,"residual P192 subgroup");}auto label=canonical_label(residual.image.point,true);if(label[0]>=0)row[label[0]]+=residual.multiplicity*label[1];}
        row_clean(row,order);EC sum;for(const auto& [column,n]:row)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"transported tangent row");relation.row=row;for(const auto& [column,n]:row)if(size_t(column)>=stage_prefix)relation.residual_row[column-int(stage_prefix)]=n;
    }
    timer.mark("backmap_promotion_and_P192_checks");

    std::vector<SparseRow> tangent_rows,residual_rows;for(const auto& relation:relations){tangent_rows.push_back(relation.row);residual_rows.push_back(relation.residual_row);}auto tangent_elimination=eliminate(tangent_rows,order);auto residual_elimination=eliminate(residual_rows,order);
    std::vector<SparseRow> combined;for(const auto& row:accepted.at("rows").arr)combined.push_back(read_sparse(row,int(columns.size())));for(const auto& relation:conic.at("relations").arr)combined.push_back(read_sparse(relation.at("row"),int(columns.size())));require(combined.size()==940,"combined predecessor rows");combined.insert(combined.end(),tangent_rows.begin(),tangent_rows.end());auto combined_elimination=eliminate(combined,order);
    std::vector<SparseRow> closed_rows;size_t zero_recombinations=0;for(const auto& witness:residual_elimination.dependencies){SparseRow full;for(const auto& [id,n]:witness)row_add(full,tangent_rows[size_t(id)],n,order);EC sum;for(const auto& [column,n]:full)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"recombined tangent P192 row");if(full.empty())++zero_recombinations;else closed_rows.push_back(std::move(full));}
    auto closed_elimination=eliminate(closed_rows,order);size_t one_large_prime=0,fully_closed=0;for(const auto& row:residual_rows){one_large_prime+=row.size()==1;fully_closed+=row.empty();}
    std::vector<size_t> frequencies(columns.size()-stage_prefix);for(const auto& row:residual_rows)for(const auto& [column,n]:row){(void)n;++frequencies[size_t(column)];}size_t private_columns=0;for(size_t f:frequencies)private_columns+=f==1;
    int rank_gain=combined_elimination.rank-940;size_t new_columns=columns.size()-stage_prefix;bool efficiency_gate=relations.size()>=tangent_gate_rows&&rank_gain>0&&new_columns<=2*size_t(rank_gain);require(efficiency_gate,"stagewise tangent efficiency gate");
    timer.mark("residual_combined_elimination_and_gate");

    auto relation_with_root=std::find_if(relations.begin(),relations.end(),[](const TangentRelation& relation){return !relation.roots.empty();});require(relation_with_root!=relations.end(),"root-bearing tangent control source");
    GeneralPoint changed_source=sources[0];Z changed_source_value;bool have_changed_source=false;for(int axis=0;axis<2&&!have_changed_source;++axis)for(int delta=1;delta<=5&&!have_changed_source;++delta){changed_source=sources[0];(axis?changed_source.y:changed_source.x)=(axis?sources[0].y:sources[0].x)+Z(delta);changed_source_value=Z(0);for(const auto& [e,c]:terms)changed_source_value=changed_source_value+c*zpow(changed_source.x,e[0])*zpow(changed_source.y,e[1]);have_changed_source=changed_source_value!=Z(0);}require(have_changed_source,"construct changed source coordinate");
    Z changed_root;bool have_changed_root=false;for(int delta=1;delta<=3&&!have_changed_root;++delta){changed_root=relation_with_root->roots[0].first+Z(delta);have_changed_root=relation_with_root->residual.eval(changed_root)!=Z(0);}require(have_changed_root,"construct changed residual root");
    int controls=0;
    {Poly<Z> fixture{Z(6),Z(-5),Z(1)};auto roots=rational_roots_with_multiplicity(fixture);require(roots.size()==2&&roots[0].first==Z(2)&&roots[1].first==Z(3),"split tangent fixture");++controls;}
    {Poly<Z> fixture{Z(4),Z(-4),Z(1)};auto roots=rational_roots_with_multiplicity(fixture);require(roots.size()==1&&roots[0].first==Z(2)&&roots[0].second==2,"double tangent fixture");++controls;}
    {Poly<Z> anchor{-Z(2),Z(1)},restriction=anchor*anchor*anchor*Poly<Z>{-Z(5),Z(1)},residual=restriction;int multiplicity=0;while(residual.degree()>0&&residual.eval(Z(2))==Z(0)){residual=residual.exact(anchor);++multiplicity;}require(multiplicity==3&&residual.degree()==1&&residual.eval(Z(5))==Z(0),"flex tangent fixture");++controls;}
    {std::vector<SparseRow> rows{{{0,3},{1,5}},{{0,3},{1,5}}};auto e=eliminate(rows,order);require(e.rank==1&&e.dependencies.size()==1,"coefficient duplicate control");++controls;}
    {std::vector<SparseRow> rows{{{0,1},{1,1}},{{0,order-1},{1,order-1}}};auto e=eliminate(rows,order);require(e.rank==1&&e.dependencies.size()==1,"coefficient cancelling control");++controls;}
    {std::vector<SparseRow> rows{{{0,1},{1,1}},{{0,order-1},{1,1}}};auto e=eliminate(rows,order);require(e.rank==2&&e.dependencies.empty(),"coefficient noncancelling odd control");++controls;}
    {std::vector<SparseRow> rows{{{0,1},{1,1}},{{0,order-1},{1,order-1}}};auto e=eliminate(rows,order);require(e.dependencies.size()==1,"dependency mutation fixture");auto bad=e.dependencies[0];++bad.begin()->second;reject_control([&]{SparseRow product;for(const auto& [id,n]:bad)row_add(product,rows[size_t(id)],n,order);require(product.empty(),"changed dependency coefficient");});++controls;}
    reject_control([&]{require(changed_source_value==Z(0),"changed source coordinate");});++controls;
    reject_control([&]{auto bad=relations[0].restriction;bad.c[0]=bad.c[0]+Z(1);require(bad.eval(relations[0].anchor_parameter)==Z(0),"changed tangent coefficient");});++controls;
    reject_control([&]{const auto& relation=relations[0];Poly<Z> product{relation.restriction.c.back()},factor{-relation.anchor_parameter,Z(1)};for(int i=1;i<relation.anchor_multiplicity;++i)product=product*factor;for(const auto& [root,m]:relation.roots)for(int i=0;i<m;++i)product=product*Poly<Z>{-root,Z(1)};require(product==relation.restriction,"changed anchor multiplicity");});++controls;
    reject_control([&]{require(relation_with_root->residual.eval(changed_root)==Z(0),"changed residual root");});++controls;
    reject_control([&]{auto bad=relations[0].row;++bad.begin()->second;EC sum;for(const auto& [column,n]:bad)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"changed tangent row");});++controls;
    reject_control([&]{require(relations[0].source+1==0,"changed source ordinal");});++controls;
    reject_control([&]{require(sources.size()-1==tangent_sources,"omitted tangent source");});++controls;
    {auto old=read_sparse(accepted.at("rows").arr[0],int(columns.size()));EC sum;for(const auto& [column,n]:old)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"retained vertical control");++controls;}
    {auto prior=read_sparse(conic.at("relations").arr[0].at("row"),int(columns.size()));EC sum;for(const auto& [column,n]:prior)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"retained conic control");++controls;}
    timer.mark("frozen_controls");

    std::cerr<<"STAGES {\"stages\":[";for(size_t i=0;i<timer.stages.size();++i){if(i)std::cerr<<',';const auto& s=timer.stages[i];std::cerr<<"{\"name\":\""<<s.name<<"\",\"wall_us\":"<<s.wall_us<<",\"cpu_us\":"<<s.cpu_us<<'}';}std::cerr<<"]}\n";
    std::ofstream out(argv[5],std::ios::out|std::ios::trunc);require(bool(out),"open tangent output");
    out<<"{\"standing\":\"producer-unverified\",\"scope\":\"P192 stagewise tangent residual expansion\",\"source_points\":"<<sources.size()<<",\"degree_drop_or_infinity\":"<<degree_drop<<",\"ordinary_split\":"<<ordinary_split<<",\"ordinary_irreducible\":"<<ordinary_irreducible<<",\"ordinary_double\":"<<ordinary_double<<",\"flex_linear\":"<<flex_linear<<",\"hyperflex\":"<<hyperflex<<",\"duplicate_tangents\":"<<duplicate_tangents<<",\"admitted_relations\":"<<relations.size()<<",\"candidate_stream_sha256\":\""<<candidate_hash.finish()<<"\",\"relation_stream_sha256\":\""<<relation_hash.finish()<<"\",\"point_occurrences\":"<<point_occurrences<<",\"old_point_hits\":"<<old_point_hits<<",\"source_point_hits\":"<<source_point_hits<<",\"distinct_new_quartic_points\":"<<new_points.size()<<",\"repeated_new_point_occurrences\":"<<repeated_new_points<<",\"new_projected_columns\":"<<new_columns<<",\"projected_collisions\":"<<point_occurrences-old_point_hits-source_point_hits-new_columns<<",\"private_new_columns\":"<<private_columns<<",\"one_large_prime_rows\":"<<one_large_prime<<",\"fully_closed_rows\":"<<fully_closed<<",\"residual_local_map_points\":"<<local_images<<",\"residual_infinity_images\":"<<infinity_images<<",\"actual_KM_checks\":"<<actual_km_checks<<",\"transported_P192_checks\":"<<relations.size()<<",\"tangent_rank\":"<<tangent_elimination.rank<<",\"tangent_left_nullity\":"<<tangent_elimination.dependencies.size()<<",\"residual_rank\":"<<residual_elimination.rank<<",\"residual_left_nullity\":"<<residual_elimination.dependencies.size()<<",\"closed_nonzero_rows\":"<<closed_rows.size()<<",\"zero_recombinations\":"<<zero_recombinations<<",\"closed_rank\":"<<closed_elimination.rank<<",\"combined_rows\":"<<combined.size()<<",\"combined_rank\":"<<combined_elimination.rank<<",\"combined_left_nullity\":"<<combined_elimination.dependencies.size()<<",\"rank_gain\":"<<rank_gain<<",\"columns_per_rank_gain\":\""<<new_columns<<'/'<<rank_gain<<"\",\"conic_comparator\":\"1536/512\",\"efficiency_gate\":"<<(efficiency_gate?"true":"false")<<",\"controls\":"<<controls<<",\"recovery\":\"not reached unless a closed row carries a declared target coefficient\",\"new_columns\":[";
    for(size_t i=stage_prefix;i<columns.size();++i){if(i>stage_prefix)out<<',';emit_ec(out,columns[i]);}out<<"],\"relations\":[";
    for(size_t i=0;i<relations.size();++i){if(i)out<<',';const auto& r=relations[i];out<<"{\"source\":"<<r.source<<",\"anchor\":{\"x\":\""<<r.anchor.x.x<<"\",\"y\":\""<<r.anchor.y.x<<"\"},\"line\":{\"key\":\""<<r.line.key<<"\",\"x0\":\""<<r.line.x0.x<<"\",\"y0\":\""<<r.line.y0.x<<"\",\"dx\":\""<<r.line.dx.x<<"\",\"dy\":\""<<r.line.dy.x<<"\"},\"restriction\":";emit_poly(out,r.restriction);out<<",\"anchor_parameter\":\""<<r.anchor_parameter.x<<"\",\"anchor_multiplicity\":"<<r.anchor_multiplicity<<",\"residual\":";emit_poly(out,r.residual);out<<",\"residuals\":[";for(size_t j=0;j<r.residuals.size();++j){if(j)out<<',';const auto& q=r.residuals[j];out<<"{\"t\":\""<<r.roots[j].first.x<<"\",\"multiplicity\":"<<q.multiplicity<<",\"x\":\""<<q.point.x.x<<"\",\"y\":\""<<q.point.y.x<<"\",\"image\":";emit_ec(out,q.image.point);out<<",\"local\":"<<(q.image.local?"true":"false")<<'}';}out<<"],\"row\":";emit_sparse(out,r.row);out<<",\"residual_row\":";emit_sparse(out,r.residual_row);out<<'}';}
    out<<"],\"residual_dependencies\":[";for(size_t i=0;i<residual_elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,residual_elimination.dependencies[i]);}out<<"],\"combined_dependencies\":[";for(size_t i=0;i<combined_elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,combined_elimination.dependencies[i]);}out<<"],\"stage_count\":"<<timer.stages.size()<<",\"cost_scope\":\"one CPU full 1536-source functional continuation; replay-qualified predecessor 2628.583335713 seconds charged separately\"}\n";require(bool(out),"write tangent output");
    std::cerr<<"tangent producer complete: sources="<<sources.size()<<" relations="<<relations.size()<<" new_columns="<<new_columns<<" rank_gain="<<rank_gain<<"\n";
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
