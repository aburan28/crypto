#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_fixed_base_producer_main
#include "../p192_quartic_fixed_base_20261129/fixed_base_producer.cpp"
#undef main
#pragma GCC diagnostic pop

#include <openssl/evp.h>
#include <iomanip>

struct GeneralPoint {Z x,y;};
std::string general_key(const GeneralPoint& point){return point.x.x.get_str()+":"+point.y.x.get_str();}
std::string poly_text(const Poly<Z>& polynomial){std::string out;for(int i=0;i<=polynomial.degree();++i)out+=(i?",":"")+polynomial.at(i).x.get_str();return out;}
EC scaled_ec(EC point,mpz_class n){if(n<0){point=point.neg();n=-n;}return times(point,n);}
void emit_ec(std::ostream& out,const EC& point){out<<"{\"infinity\":"<<(point.zero?"true":"false");if(!point.zero)out<<",\"x\":\""<<scalar(point.x).x<<"\",\"y\":\""<<scalar(point.y).x<<'"';out<<'}';}
void emit_poly(std::ostream& out,const Poly<Z>& polynomial){out<<'[';for(int i=0;i<=polynomial.degree();++i)out<<(i?",":"")<<'"'<<polynomial.at(i).x<<'"';out<<']';}
std::string image_key(const EC& point){require(!point.zero,"finite image key");return scalar(point.x).x.get_str()+":"+scalar(point.y).x.get_str();}

class D2Hash {
    std::unique_ptr<EVP_MD_CTX,decltype(&EVP_MD_CTX_free)> context{EVP_MD_CTX_new(),EVP_MD_CTX_free};
public:
    D2Hash(){require(bool(context)&&EVP_DigestInit_ex(context.get(),EVP_sha256(),nullptr)==1,"degree2 stream hash init");}
    void add(const std::string& value){uint64_t size=value.size();require(EVP_DigestUpdate(context.get(),&size,sizeof(size))==1&&EVP_DigestUpdate(context.get(),value.data(),value.size())==1,"degree2 stream hash update");}
    std::string finish(){std::array<unsigned char,32> bytes{};unsigned count=0;require(EVP_DigestFinal_ex(context.get(),bytes.data(),&count)==1&&count==bytes.size(),"degree2 stream hash finish");std::ostringstream out;for(unsigned char byte:bytes)out<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(byte);return out.str();}
};

constexpr size_t tangent_sources=1536;

std::vector<Jet4> tangent_jets(QuarticKM& km,const GeneralPoint& point){
    Z fx,fy;for(const auto& [e,c]:km.terms){if(e[0])fx=fx+c*Z(e[0])*zpow(point.x,e[0]-1)*zpow(point.y,e[1]);if(e[1])fy=fy+c*Z(e[1])*zpow(point.x,e[0])*zpow(point.y,e[1]-1);}require(fx!=Z(0)||fy!=Z(0),"degree2 tangent jet smooth point");bool free_x=fy!=Z(0);Jet4 x{point.x,Z(0),Z(0),Z(0)},y{point.y,Z(0),Z(0),Z(0)};(free_x?x:y)[1]=Z(1);Z derivative=free_x?fy:fx;for(size_t n=1;n<4;++n){auto value=curve_jet(km,x,y);(free_x?y:x)[n]=-value[n]/derivative;}auto zero=curve_jet(km,x,y);for(const auto& coefficient:zero)require(coefficient==Z(0),"degree2 tangent jet curve identity");std::vector<Jet4> out;for(const auto& monomial:km.mons)out.push_back(jet4_product(jet4_power(x,monomial[0]),jet4_power(y,monomial[1])));return out;
}

// This successor deliberately imports only the frozen source schedule and its
// established prime-field/KM arithmetic.  Extension evaluation below is new.
constexpr int D2_PRECISION=112;

F d2_power(F a,int n){F out(1);for(int i=0;i<n;++i)out=out*a;return out;}

struct D2Series {
    std::array<F,D2_PRECISION> c{};
    D2Series()=default;
    explicit D2Series(const F& a){c[0]=a;}
    D2Series scale(const F& a)const{D2Series r;for(int i=0;i<D2_PRECISION;++i)r.c[i]=c[i]*a;return r;}
    D2Series operator+(const D2Series& b)const{D2Series r;for(int i=0;i<D2_PRECISION;++i)r.c[i]=c[i]+b.c[i];return r;}
    D2Series operator-()const{return scale(F(-1));}
    D2Series operator-(const D2Series& b)const{return *this+(-b);}
    D2Series operator*(const D2Series& b)const{D2Series r;for(int i=0;i<D2_PRECISION;++i)if(c[i]!=F(0))for(int j=0;i+j<D2_PRECISION;++j)if(b.c[j]!=F(0))r.c[i+j]=r.c[i+j]+c[i]*b.c[j];return r;}
    D2Series inverse()const{require(c[0]!=F(0),"degree2 series unit");D2Series r;r.c[0]=c[0].inv();for(int n=1;n<D2_PRECISION;++n){F sum;for(int i=1;i<=n;++i)sum=sum+c[i]*r.c[n-i];r.c[n]=-sum*r.c[0];}return r;}
    D2Series operator/(const D2Series& b)const{return *this*b.inverse();}
    int order()const{int n=0;while(n<D2_PRECISION&&c[n]==F(0))++n;require(n<D2_PRECISION,"degree2 series precision exhausted");return n;}
};

struct D2Poly {
    std::map<std::array<int,2>,Z> terms;
    D2Poly partial(int axis)const{D2Poly r;for(const auto& [e,c]:terms)if(e[size_t(axis)]){auto f=e;--f[size_t(axis)];r.terms[f]=c*Z(e[size_t(axis)]);}return r;}
    F eval(const F& x,const F& y)const{F out;for(const auto& [e,c]:terms)out=out+F(Poly<Z>{c})*d2_power(x,e[0])*d2_power(y,e[1]);return out;}
    D2Series eval(const D2Series& x,const D2Series& y)const{std::array<D2Series,33> xp,yp;xp[0]=D2Series(F(1));yp[0]=D2Series(F(1));for(int i=1;i<33;++i){xp[i]=xp[i-1]*x;yp[i]=yp[i-1]*y;}D2Series out;for(const auto& [e,c]:terms){require(e[0]<33&&e[1]<33,"degree2 map exponent");out=out+(xp[size_t(e[0])]*yp[size_t(e[1])]).scale(F(Poly<Z>{c}));}return out;}
};

D2Poly d2_read_poly(const Json& value){D2Poly out;for(const auto& term:value.arr){const auto& e=term.at("exponents").arr;require(e.size()==2,"degree2 map polynomial dimension");std::array<int,2> exponent{e[0].integer(),e[1].integer()};require(exponent[0]>=0&&exponent[1]>=0&&exponent[0]<33&&exponent[1]<33,"degree2 map exponent bound");require(out.terms.emplace(exponent,Z(mpz_class(term.at("coefficient").scalar))).second,"degree2 duplicate monomial");}return out;}

struct D2MapImage {EC point;bool local=false;std::array<int,4> orders{};};
struct D2Map {
    D2Poly curve,fx,fy,a,b,v,m;
    D2Map(const Json& model,const Json& map){
        for(const auto& term:model.at("terms").arr){const auto& e=term.at("exponents").arr;require(e.size()==3&&e[2].integer()>=0,"degree2 homogeneous quartic term");curve.terms.emplace(std::array<int,2>{e[0].integer(),e[1].integer()},Z(mpz_class(term.at("coefficient").scalar)));}
        fx=curve.partial(0);fy=curve.partial(1);a=d2_read_poly(map.at("X_numerator"));b=d2_read_poly(map.at("X_denominator"));v=d2_read_poly(map.at("Y_numerator"));m=d2_read_poly(map.at("Y_denominator"));require(map.at("curve_map_degree").integer()==6,"degree2 retained map degree");
    }
    D2MapImage image(const F& x0,const F& y0)const{
        require(curve.eval(x0,y0)==F(0),"degree2 point on actual quartic");F av=a.eval(x0,y0),bv=b.eval(x0,y0),vv=v.eval(x0,y0),mv=m.eval(x0,y0);D2MapImage out;
        if(bv!=F(0)&&mv!=F(0)){out.point=EC(av/bv,vv/mv);return out;}
        out.local=true;D2Series x(x0),y(y0);if(fy.eval(x0,y0)!=F(0)){x.c[1]=F(1);for(int n=1;n<D2_PRECISION;n*=2)y=y-curve.eval(x,y)/fy.eval(x,y);}else{require(fx.eval(x0,y0)!=F(0),"degree2 smooth local chart");y.c[1]=F(1);for(int n=1;n<D2_PRECISION;n*=2)x=x-curve.eval(x,y)/fx.eval(x,y);}
        for(const auto& coefficient:curve.eval(x,y).c){require(coefficient==F(0),"degree2 exact local lift");}
        auto aa=a.eval(x,y),bb=b.eval(x,y),vy=v.eval(x,y),mm=m.eval(x,y);out.orders={aa.order(),bb.order(),vy.order(),mm.order()};int ox=out.orders[0]-out.orders[1],oy=out.orders[2]-out.orders[3];
        if(ox<0||oy<0){require(ox<0&&oy<0&&3*ox==2*oy,"degree2 elliptic infinity valuations");return out;}
        F xx=ox?F(0):aa.c[size_t(out.orders[0])]/bb.c[size_t(out.orders[1])];F yy=oy?F(0):vy.c[size_t(out.orders[2])]/mm.c[size_t(out.orders[3])];out.point=EC(xx,yy);return out;
    }
};

struct D2RecordedPoint {bool zero=true;std::array<Z,2> x{},y{};};
std::array<Z,2> d2_coefficients(const F& value){require(value.a.degree()<=1,"degree2 coordinate width");return {value.a.at(0),value.a.at(1)};}
D2RecordedPoint d2_record(const EC& point){D2RecordedPoint out;out.zero=point.zero;if(!point.zero){out.x=d2_coefficients(point.x);out.y=d2_coefficients(point.y);}return out;}
void d2_emit_recorded(std::ostream& out,const D2RecordedPoint& point){out<<"{\"infinity\":"<<(point.zero?"true":"false");if(!point.zero)out<<",\"x\":[\""<<point.x[0].x<<"\",\""<<point.x[1].x<<"\"],\"y\":[\""<<point.y[0].x<<"\",\""<<point.y[1].x<<"\"]";out<<'}';}

struct D2Trace {
    EC point;
    D2RecordedPoint image,conjugate;
    bool local=false;
    std::array<int,4> orders{};
};

D2Trace d2_trace(const D2Map& map,const LineDesc& line,const Poly<Z>& q,const mpz_class& order){
    require(q.degree()==2&&q.c.back()==Z(1),"degree2 monic modulus");auto saved=modulus;D2Trace out;Z tx,ty;bool trace_zero=true;
    {
        modulus=q;F t(Poly<Z>{Z(0),Z(1)}),x=F(Poly<Z>{line.x0})+F(Poly<Z>{line.dx})*t,y=F(Poly<Z>{line.y0})+F(Poly<Z>{line.dy})*t;
        require(x.power(prime)!=x||y.power(prime)!=y,"degree2 orbit length two");auto first=map.image(x,y),second=map.image(x.power(prime),y.power(prime));EC frobenius=first.point.zero?EC{}:EC(first.point.x.power(prime),first.point.y.power(prime));require(second.point==frobenius,"degree2 map commutes with Frobenius");require(first.local==second.local&&first.orders==second.orders,"degree2 conjugate local chart agreement");
        F curve_b(Poly<Z>{Z(mpz_class("2455155546008943817740293915197451784769108058161191238065"))});for(const EC* point:{&first.point,&second.point})if(!point->zero)require(point->y*point->y==point->x*point->x*point->x-F(3)*point->x+curve_b,"degree2 extension P192 equation");
        EC trace=first.point.add(second.point);EC trace_frobenius=trace.zero?EC{}:EC(trace.x.power(prime),trace.y.power(prime));require(trace_frobenius==trace,"degree2 trace Frobenius descent");out.image=d2_record(first.point);out.conjugate=d2_record(second.point);out.local=first.local;out.orders=first.orders;trace_zero=trace.zero;if(!trace.zero){tx=scalar(trace.x);ty=scalar(trace.y);}
    }
    modulus=saved;out.point=trace_zero?EC{}:EC(F(Poly<Z>{tx}),F(Poly<Z>{ty}));if(!out.point.zero){F curve_b(Poly<Z>{Z(mpz_class("2455155546008943817740293915197451784769108058161191238065"))});require(out.point.y*out.point.y==out.point.x*out.point.x*out.point.x-F(3)*out.point.x+curve_b,"degree2 descended P192 equation");require(times(out.point,order).zero,"degree2 descended P192 subgroup");}return out;
}

Class d2_effective(QuarticKM& km,const GeneralPoint& anchor,const LineDesc& line,const Poly<Z>& q,const Fiber& auxiliary){
    Space constraints;auto anchor_jets=tangent_jets(km,anchor);for(int k=0;k<2;++k){Vector row;for(const auto& jet:anchor_jets)row.push_back(jet[size_t(k)]);constraints.push_back(std::move(row));}
    auto saved=modulus;modulus=q;F t(Poly<Z>{Z(0),Z(1)}),x=F(Poly<Z>{line.x0})+F(Poly<Z>{line.dx})*t,y=F(Poly<Z>{line.y0})+F(Poly<Z>{line.dy})*t;Vector constant,linear;for(const auto& monomial:km.mons){F value=d2_power(x,monomial[0])*d2_power(y,monomial[1]);constant.push_back(value.a.at(0));linear.push_back(value.a.at(1));}modulus=saved;constraints.push_back(std::move(constant));constraints.push_back(std::move(linear));
    for(int id:auxiliary.support){GeneralPoint point{Z(km.points[size_t(id)].x),km.points[size_t(id)].y};auto jets=tangent_jets(km,point);for(int k=0;k<2;++k){Vector row;for(const auto& jet:jets)row.push_back(jet[size_t(k)]);constraints.push_back(std::move(row));}}
    require(constraints.size()==12,"degree2 effective constraint count");auto coefficients=nullspace(constraints,int(km.mons.size()));require(coefficients.size()==22,"degree2 effective RR dimension");Space values;for(const auto& row:coefficients)values.push_back(linear_combination(row,km.v3));return {row_basis(values,evaluation_count)};
}

struct D2Relation {
    size_t source=0;
    GeneralPoint anchor;
    LineDesc line;
    Poly<Z> restriction,residual;
    Z anchor_parameter,residual_scale;
    std::string place_key;
    int place_vertex=-1;
    D2Trace trace;
    SparseRow row;
};

int main(int argc,char** argv){try{
    if(argc==2&&std::string(argv[1])=="--self-test"){
        prime=mpz_class("6277101735386680763835789423207666416083908700390324961279");modulus=Poly<Z>{Z(1),Z(0),Z(1)};F t(Poly<Z>{Z(0),Z(1)});require(t*t==F(-1)&&t.power(prime)==-t,"degree2 producer extension fixture");D2Series value;value.c[0]=F(1);value.c[1]=t;auto product=value*value.inverse();require(product.c[0]==F(1),"degree2 producer series inverse constant");for(size_t i=1;i<product.c.size();++i)require(product.c[i]==F(0),"degree2 producer series inverse tail");std::cout<<"{\"scope\":\"degree2-producer-nonscientific-controls\",\"field_fixture\":true,\"frobenius_fixture\":true,\"series_fixture\":true,\"scientific_sources_read\":0,\"signed_independent_verdict\":false}\n";return 0;
    }
    require(argc==6,"usage: degree2_producer model.json backmap.json accepted.json conic.json output.json");Timer timer;auto model=read_json(argv[1]),backmap=read_json(argv[2]),accepted=read_json(argv[3]),conic=read_json(argv[4]);
    prime=mpz_class(model.at("p").scalar);modulus=Poly<Z>{Z(0),Z(1)};const mpz_class order("6277101735386680763835789423176059013767194773182842284081");require(prime==mpz_class("6277101735386680763835789423207666416083908700390324961279"),"degree2 frozen P192 field");require(accepted.at("factor_base_points").integer()==9978&&accepted.at("projected_base_size").integer()==9977&&accepted.at("rank_mod_r").integer()==428,"degree2 accepted base dimensions");require(conic.at("target_relations").integer()==512&&conic.at("combined_rank").integer()==940&&conic.at("promoted_projected_columns").integer()==1536,"degree2 accepted conic dimensions");
    BRMap base_map(model,backmap);D2Map extension_map(model,backmap);QuarticKM km(model,accepted.at("pool"));std::map<std::array<int,3>,Z> terms;for(const auto& term:model.at("terms").arr){std::array<int,3> e{};for(int k=0;k<3;++k)e[size_t(k)]=term.at("exponents").arr[size_t(k)].integer();terms.emplace(e,Z(mpz_class(term.at("coefficient").scalar)));}
    std::vector<GeneralPoint> sources;std::vector<EC> source_images;for(const auto& relation:conic.at("relations").arr)for(const auto& value:relation.at("residuals").arr){GeneralPoint point{Z(mpz_class(value.at("x").scalar)),Z(mpz_class(value.at("y").scalar))};Z curve_value;for(const auto& [e,c]:terms)curve_value=curve_value+c*zpow(point.x,e[0])*zpow(point.y,e[1]);require(curve_value==Z(0),"degree2 source on quartic");auto image=base_map.image(point.x,point.y);require(image.point==pc_read_point(value.at("image")),"degree2 source image binding");sources.push_back(point);source_images.push_back(image.point);}require(sources.size()==tangent_sources,"degree2 frozen source count");
    std::vector<EC> columns;std::map<std::string,int> column_index;for(const auto& value:accepted.at("projected_base").arr){EC point=pc_read_point(value);require(!point.zero&&column_index.emplace(image_key(point),int(columns.size())).second,"degree2 old canonical column");columns.push_back(point);}for(const auto& value:conic.at("promoted_columns").arr){EC point=pc_read_point(value);require(!point.zero&&column_index.emplace(image_key(point),int(columns.size())).second,"degree2 conic canonical column");columns.push_back(point);}require(columns.size()==9977+tangent_sources,"degree2 predecessor columns");const size_t predecessor_columns=columns.size();
    auto canonical_label=[&](EC point,bool create)->std::array<int,2>{if(point.zero)return {-1,0};Z y=scalar(point.y),negative=-y;int sign=1;if(negative.x<y.x){point=point.neg();sign=-1;}auto key=image_key(point);auto found=column_index.find(key);if(found!=column_index.end())return {found->second,sign};require(create,"degree2 missing frozen target column");int id=int(columns.size());column_index.emplace(key,id);columns.push_back(point);return {id,sign};};for(size_t i=0;i<sources.size();++i)require(canonical_label(source_images[i],false)[0]==9977+int(i),"degree2 conic source order");
    std::vector<std::array<int,2>> old_projection;for(const auto& image:accepted.at("images").arr)old_projection.push_back({image.at("projected_index").integer(),image.at("sign").integer()});std::vector<int> reference;for(const auto& id:accepted.at("pool").at("split_fibers").arr[0].at("point_indices").arr)reference.push_back(id.integer());require(reference.size()==4,"degree2 reference support");timer.mark("inputs_map_and_prefix_validation");

    size_t degree_drop=0,ordinary_split=0,ordinary_irreducible=0,ordinary_double=0,flex_linear=0,hyperflex=0,duplicates=0;D2Hash candidate_hash,relation_hash;std::set<std::string> tangent_keys;std::vector<D2Relation> relations;
    for(size_t ordinal=0;ordinal<sources.size();++ordinal){const auto& point=sources[ordinal];Z fx,fy;for(const auto& [e,c]:terms){if(e[0])fx=fx+c*Z(e[0])*zpow(point.x,e[0]-1)*zpow(point.y,e[1]);if(e[1])fy=fy+c*Z(e[1])*zpow(point.x,e[0])*zpow(point.y,e[1]-1);}require(fx!=Z(0)||fy!=Z(0),"degree2 smooth tangent source");LineDesc line;Z t0;if(fy!=Z(0)){Z slope=-fx/fy,intercept=point.y-slope*point.x;line={Z(0),intercept,Z(1),slope,false,true,line_key_nonvertical(slope,intercept)};t0=point.x;}else{line={point.x,Z(0),Z(0),Z(1),false,true,line_key_vertical(point.x)};t0=point.y;}std::string prefix=std::to_string(ordinal)+":"+line.key;auto restriction=restrict_line(terms,line);if(restriction.degree()!=4){++degree_drop;candidate_hash.add(prefix+":degree-"+std::to_string(restriction.degree()));continue;}Poly<Z> residual=restriction,factor{-t0,Z(1)};int multiplicity=0;while(residual.degree()>0&&residual.eval(t0)==Z(0)){residual=residual.exact(factor);++multiplicity;}require(multiplicity>=2&&multiplicity<=4,"degree2 tangent anchor multiplicity");std::string classification;bool admit=false;if(multiplicity==2&&residual.degree()==2){Poly<Z> derivative{residual.at(1),Z(2)*residual.at(2)};auto repeated=std::get<0>(xgcd(residual,derivative));if(repeated.degree()>0){classification="ordinary-double";++ordinary_double;}else{Poly<Z> variable{Z(0),Z(1)};auto rational=std::get<0>(xgcd(residual,powmod(variable,prime,residual)-variable));if(rational.degree()==2){classification="ordinary-split";++ordinary_split;}else{require(rational.degree()==0,"degree2 quadratic factor classification");classification="ordinary-irreducible";++ordinary_irreducible;admit=true;}}}else if(multiplicity==3&&residual.degree()==1){classification="flex-linear";++flex_linear;}else if(multiplicity==4&&residual.degree()==0){classification="hyperflex";++hyperflex;}else require(false,"degree2 unexpected tangent residual shape");candidate_hash.add(prefix+":"+classification+":"+poly_text(residual));if(!admit)continue;if(!tangent_keys.insert(line.key).second){++duplicates;continue;}D2Relation relation;relation.source=ordinal;relation.anchor=point;relation.line=line;relation.restriction=restriction;relation.anchor_parameter=t0;relation.residual_scale=residual.c.back();relation.residual=residual.monic();relation.place_key=line.key+":"+poly_text(relation.residual);Poly<Z> replay{relation.residual_scale};for(int i=0;i<2;++i)replay=replay*factor;replay=replay*relation.residual;require(replay==restriction,"degree2 complete tangent factorization");relation_hash.add(prefix+":"+general_key(point)+":"+poly_text(relation.residual));relations.push_back(std::move(relation));}
    require(!relations.empty(),"degree2 no irreducible tangent places");timer.mark("complete_classification_and_place_construction");

    size_t km_checks=0;for(const auto& relation:relations){const Fiber* auxiliary=nullptr;for(const auto& fiber:km.fibers){bool disjoint=true;for(int id:fiber.support){GeneralPoint q{Z(km.points[size_t(id)].x),km.points[size_t(id)].y};disjoint&=general_key(q)!=general_key(relation.anchor);}if(disjoint){auxiliary=&fiber;break;}}require(auxiliary!=nullptr,"degree2 disjoint KM auxiliary");require(km.zero(d2_effective(km,relation.anchor,relation.line,relation.residual,*auxiliary)),"degree2 actual KM tangent relation");++km_checks;}timer.mark("actual_KM_degree2_checks");

    std::map<std::string,int> place_index;size_t repeated_places=0,local_places=0,infinity_images=0,identity_traces=0;for(auto& relation:relations){auto [place,created]=place_index.emplace(relation.place_key,int(place_index.size()));relation.place_vertex=place->second;repeated_places+=!created;relation.trace=d2_trace(extension_map,relation.line,relation.residual,order);local_places+=relation.trace.local;infinity_images+=relation.trace.image.zero;identity_traces+=relation.trace.point.zero;SparseRow row;auto anchor=canonical_label(source_images[relation.source],false);row[anchor[0]]+=2*anchor[1];for(int id:reference){auto label=old_projection[size_t(id)];if(label[0]>=0)row[label[0]]-=label[1];}auto trace=canonical_label(relation.trace.point,true);if(trace[0]>=0)row[trace[0]]+=trace[1];row_clean(row,order);EC sum;for(const auto& [column,n]:row)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"degree2 transported P192 relation");relation.row=std::move(row);}timer.mark("extension_map_trace_and_P192_checks");

    std::vector<SparseRow> place_rows,target_rows;for(const auto& relation:relations){place_rows.push_back({{relation.place_vertex,1}});target_rows.push_back(relation.row);}auto place_elimination=eliminate(place_rows,order),target_elimination=eliminate(target_rows,order);std::vector<SparseRow> combined;for(const auto& row:accepted.at("rows").arr)combined.push_back(read_sparse(row,int(columns.size())));for(const auto& relation:conic.at("relations").arr)combined.push_back(read_sparse(relation.at("row"),int(columns.size())));require(combined.size()==940,"degree2 predecessor row count");combined.insert(combined.end(),target_rows.begin(),target_rows.end());auto combined_elimination=eliminate(combined,order);std::vector<SparseRow> closed_rows;size_t zero_recombinations=0;for(const auto& witness:place_elimination.dependencies){SparseRow row;for(const auto& [id,n]:witness)row_add(row,target_rows[size_t(id)],n,order);EC sum;for(const auto& [column,n]:row)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"degree2 recombined target row");if(row.empty())++zero_recombinations;else closed_rows.push_back(std::move(row));}auto closed_elimination=eliminate(closed_rows,order);int rank_gain=combined_elimination.rank-940;bool efficiency_gate=rank_gain>0;timer.mark("place_target_and_combined_elimination");

    int controls=0;{Poly<Z> x{Z(0),Z(1)};auto frobenius=powmod(x,prime,relations[0].residual);require(frobenius!=x&&powmod(frobenius,prime,relations[0].residual)==x,"degree2 irreducible Frobenius fixture");++controls;}{Poly<Z> split{Z(0),Z(-1),Z(1)},x{Z(0),Z(1)};require(std::get<0>(xgcd(split,powmod(x,prime,split)-x)).degree()==2,"degree2 reducible rejection fixture");++controls;}{Poly<Z> repeated{Z(4),Z(-4),Z(1)},derivative{Z(-4),Z(2)};require(std::get<0>(xgcd(repeated,derivative)).degree()==1,"degree2 repeated rejection fixture");++controls;}require(relations[0].place_key!=image_key(relations[0].trace.point.zero?source_images[0]:relations[0].trace.point),"degree2 source and target namespaces separated");++controls;reject_control([&]{auto bad=relations[0].residual;bad.c[0]=bad.c[0]+Z(1);require(bad==relations[0].residual,"degree2 changed quadratic coefficient");});++controls;reject_control([&]{auto bad=relations[0].row;++bad.begin()->second;EC sum;for(const auto& [column,n]:bad)sum=sum.add(scaled_ec(columns[size_t(column)],n));require(sum.zero,"degree2 changed target coefficient");});++controls;{std::vector<SparseRow> fixture{{{0,1}},{{0,1}}};auto e=eliminate(fixture,order);require(e.rank==1&&e.dependencies.size()==1,"degree2 repeated-place dependency fixture");auto bad=e.dependencies[0];++bad.begin()->second;reject_control([&]{SparseRow product;for(const auto& [id,n]:bad)row_add(product,fixture[size_t(id)],n,order);require(product.empty(),"degree2 changed dependency coefficient");});++controls;}reject_control([&]{require(relations.size()-1==relations.size(),"degree2 omitted relation");});++controls;reject_control([&]{auto bad=relations[0].trace.image;if(!bad.zero)bad.x[0]=bad.x[0]+Z(1);require(bad.x==relations[0].trace.image.x,"degree2 changed extension image");});++controls;reject_control([&]{bool bad=!relations[0].trace.local;require(bad==relations[0].trace.local,"degree2 changed local flag");});++controls;timer.mark("mutation_and_exception_controls");

    std::cerr<<"STAGES {\"stages\":[";for(size_t i=0;i<timer.stages.size();++i){if(i)std::cerr<<',';const auto& stage=timer.stages[i];std::cerr<<"{\"name\":\""<<stage.name<<"\",\"wall_us\":"<<stage.wall_us<<",\"cpu_us\":"<<stage.cpu_us<<'}';}std::cerr<<"]}\n";
    std::ofstream out(argv[5],std::ios::out|std::ios::trunc);require(bool(out),"open degree2 output");out<<"{\"standing\":\"producer-unverified\",\"scope\":\"P192 irreducible tangent degree-two closed places\",\"source_points\":"<<sources.size()<<",\"degree_drop_or_infinity\":"<<degree_drop<<",\"ordinary_split\":"<<ordinary_split<<",\"ordinary_irreducible\":"<<ordinary_irreducible<<",\"ordinary_double\":"<<ordinary_double<<",\"flex_linear\":"<<flex_linear<<",\"hyperflex\":"<<hyperflex<<",\"duplicate_tangents\":"<<duplicates<<",\"admitted_relations\":"<<relations.size()<<",\"candidate_stream_sha256\":\""<<candidate_hash.finish()<<"\",\"relation_stream_sha256\":\""<<relation_hash.finish()<<"\",\"distinct_degree2_places\":"<<place_index.size()<<",\"repeated_place_occurrences\":"<<repeated_places<<",\"new_trace_columns\":"<<columns.size()-predecessor_columns<<",\"local_place_images\":"<<local_places<<",\"extension_infinity_images\":"<<infinity_images<<",\"identity_traces\":"<<identity_traces<<",\"actual_KM_checks\":"<<km_checks<<",\"transported_P192_checks\":"<<relations.size()<<",\"place_rank\":"<<place_elimination.rank<<",\"place_left_nullity\":"<<place_elimination.dependencies.size()<<",\"target_rank\":"<<target_elimination.rank<<",\"target_left_nullity\":"<<target_elimination.dependencies.size()<<",\"combined_rank\":"<<combined_elimination.rank<<",\"combined_left_nullity\":"<<combined_elimination.dependencies.size()<<",\"rank_gain\":"<<rank_gain<<",\"closed_nonzero_rows\":"<<closed_rows.size()<<",\"closed_rank\":"<<closed_elimination.rank<<",\"zero_recombinations\":"<<zero_recombinations<<",\"rank_per_promoted_place\":\""<<rank_gain<<'/'<<place_index.size()<<"\",\"efficiency_gate\":"<<(efficiency_gate?"true":"false")<<",\"controls\":"<<controls<<",\"new_columns\":[";for(size_t i=predecessor_columns;i<columns.size();++i){if(i>predecessor_columns)out<<',';emit_ec(out,columns[i]);}out<<"],\"relations\":[";
    for(size_t i=0;i<relations.size();++i){if(i)out<<',';const auto& relation=relations[i];out<<"{\"source\":"<<relation.source<<",\"anchor\":{\"x\":\""<<relation.anchor.x.x<<"\",\"y\":\""<<relation.anchor.y.x<<"\"},\"line\":{\"key\":\""<<relation.line.key<<"\",\"x0\":\""<<relation.line.x0.x<<"\",\"y0\":\""<<relation.line.y0.x<<"\",\"dx\":\""<<relation.line.dx.x<<"\",\"dy\":\""<<relation.line.dy.x<<"\"},\"restriction\":";emit_poly(out,relation.restriction);out<<",\"anchor_parameter\":\""<<relation.anchor_parameter.x<<"\",\"anchor_multiplicity\":2,\"residual_scale\":\""<<relation.residual_scale.x<<"\",\"monic_residual\":";emit_poly(out,relation.residual);out<<",\"place_key\":\""<<relation.place_key<<"\",\"place_vertex\":"<<relation.place_vertex<<",\"extension_image\":";d2_emit_recorded(out,relation.trace.image);out<<",\"conjugate_image\":";d2_emit_recorded(out,relation.trace.conjugate);out<<",\"trace\":";emit_ec(out,relation.trace.point);out<<",\"local\":"<<(relation.trace.local?"true":"false")<<",\"orders\":["<<relation.trace.orders[0]<<','<<relation.trace.orders[1]<<','<<relation.trace.orders[2]<<','<<relation.trace.orders[3]<<"],\"row\":";emit_sparse(out,relation.row);out<<'}';}
    out<<"],\"place_dependencies\":[";for(size_t i=0;i<place_elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,place_elimination.dependencies[i]);}out<<"],\"closed_rows\":[";for(size_t i=0;i<closed_rows.size();++i){if(i)out<<',';emit_sparse(out,closed_rows[i]);}out<<"],\"stage_count\":"<<timer.stages.size()<<",\"cost_scope\":\"one CPU complete 1536-source degree-two successor; all predecessor and remote launch costs charged separately\"}\n";require(bool(out),"write degree2 output");std::cerr<<"degree2 producer complete: admitted="<<relations.size()<<" places="<<place_index.size()<<" rank_gain="<<rank_gain<<'\n';
    return 0;
}catch(const std::exception& error){std::cerr<<"REJECT "<<error.what()<<'\n';return 1;}}
