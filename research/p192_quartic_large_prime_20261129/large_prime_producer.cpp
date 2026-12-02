#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_fixed_base_producer_main
#include "../p192_quartic_fixed_base_20261129/fixed_base_producer.cpp"
#undef main
#pragma GCC diagnostic pop

#include <openssl/evp.h>
#include <iomanip>
#include <queue>

constexpr size_t accepted_edges=512;
constexpr size_t attempt_cap=4096;

struct GeneralPoint {Z x,y;};
struct PartialEdge {
    size_t attempt=0;
    int left=0,right=0;
    LineDesc line;
    Poly<Z> restriction,residual;
    std::array<GeneralPoint,2> large;
    std::array<BRImage,2> images;
    std::array<int,2> vertices{-1,-1};
    SparseRow base_row;
};

class StreamHash {
    std::unique_ptr<EVP_MD_CTX,decltype(&EVP_MD_CTX_free)> context{EVP_MD_CTX_new(),EVP_MD_CTX_free};
public:
    StreamHash(){require(bool(context)&&EVP_DigestInit_ex(context.get(),EVP_sha256(),nullptr)==1,"stream hash init");}
    void add(const std::string& value){uint64_t size=value.size();require(EVP_DigestUpdate(context.get(),&size,sizeof(size))==1&&EVP_DigestUpdate(context.get(),value.data(),value.size())==1,"stream hash update");}
    std::string finish(){std::array<unsigned char,32> bytes{};unsigned n=0;require(EVP_DigestFinal_ex(context.get(),bytes.data(),&n)==1&&n==bytes.size(),"stream hash finish");std::ostringstream out;for(unsigned char b:bytes)out<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(b);return out.str();}
};

class DSU {
    std::vector<int> parent,size;
public:
    int add(){int i=int(parent.size());parent.push_back(i);size.push_back(1);return i;}
    int find(int a){while(parent[size_t(a)]!=a){parent[size_t(a)]=parent[size_t(parent[size_t(a)])];a=parent[size_t(a)];}return a;}
    void join(int a,int b){a=find(a);b=find(b);if(a==b)return;if(size[size_t(a)]<size[size_t(b)])std::swap(a,b);parent[size_t(b)]=a;size[size_t(a)]+=size[size_t(b)];}
    std::vector<int> component_sizes(){std::map<int,int> counts;for(int i=0;i<int(parent.size());++i)++counts[find(i)];std::vector<int> out;for(auto [root,n]:counts){(void)root;out.push_back(n);}std::sort(out.begin(),out.end(),std::greater<int>());return out;}
};

std::string general_key(const GeneralPoint& p){return p.x.x.get_str()+":"+p.y.x.get_str();}
std::string poly_text(const Poly<Z>& p){std::string out;for(int i=0;i<=p.degree();++i)out+=(i?",":"")+p.at(i).x.get_str();return out;}

Class effective_mixed(QuarticKM& km,const std::vector<std::pair<GeneralPoint,int>>& divisor){
    int degree=0;Space constraints;
    for(const auto& [point,multiplicity]:divisor){
        require(multiplicity>=1&&multiplicity<=2,"mixed divisor multiplicity");degree+=multiplicity;
        if(multiplicity==1){Vector row;for(auto m:km.mons)row.push_back(zpow(point.x,m[0])*zpow(point.y,m[1]));constraints.push_back(std::move(row));continue;}
        require(point.x.x.fits_sint_p(),"old auxiliary x fits integer chart");BasePoint old{int(point.x.x.get_si()),point.y};auto jets=general_jets(km,old);
        for(int k=0;k<multiplicity;++k){Vector row;for(const auto& jet:jets)row.push_back(jet[size_t(k)]);constraints.push_back(std::move(row));}
    }
    require(degree==12&&constraints.size()==12,"mixed effective degree twelve");auto coefficients=nullspace(constraints,int(km.mons.size()));require(coefficients.size()==22,"mixed effective RR dimension");Space values;for(const auto& row:coefficients)values.push_back(linear_combination(row,km.v3));return {row_basis(values,evaluation_count)};
}

EC scaled_ec(EC point,mpz_class n){if(n<0){point=point.neg();n=-n;}return times(point,n);}
void emit_ec(std::ostream& out,const EC& p){out<<"{\"infinity\":"<<(p.zero?"true":"false");if(!p.zero)out<<",\"x\":\""<<scalar(p.x).x<<"\",\"y\":\""<<scalar(p.y).x<<'"';out<<'}';}
void emit_poly(std::ostream& out,const Poly<Z>& p){out<<'[';for(int i=0;i<=p.degree();++i)out<<(i?",":"")<<'"'<<p.at(i).x<<'"';out<<']';}

int main(int argc,char** argv){try{
    require(argc==5,"usage: large_prime_producer model.json backmap.json accepted.json output.json");Timer timer;
    auto model=read_json(argv[1]),backmap=read_json(argv[2]),input=read_json(argv[3]);prime=mpz_class(model.at("p").scalar);modulus=Poly<Z>{Z(0),Z(1)};
    const mpz_class order("6277101735386680763835789423176059013767194773182842284081");
    require(prime==mpz_class("6277101735386680763835789423207666416083908700390324961279"),"frozen P192 field");
    require(input.at("factor_base_points").integer()==9978&&input.at("projected_base_size").integer()==9977&&input.at("rank_mod_r").integer()==428,"accepted input dimensions");
    BRMap map(model,backmap);QuarticKM km(model,input.at("pool"));
    std::map<std::array<int,3>,Z> terms;for(const auto& t:model.at("terms").arr){std::array<int,3> e{};for(int k=0;k<3;++k)e[size_t(k)]=t.at("exponents").arr[size_t(k)].integer();terms.emplace(e,Z(mpz_class(t.at("coefficient").scalar)));}
    std::vector<GeneralPoint> points;std::map<std::string,int> base_keys;for(size_t i=0;i<input.at("pool").at("points").arr.size();++i){const auto& q=input.at("pool").at("points").arr[i];GeneralPoint p{Z(mpz_class(q.at("x").scalar)),Z(mpz_class(q.at("y").scalar))};Z value;for(const auto& [e,c]:terms)value=value+c*zpow(p.x,e[0])*zpow(p.y,e[1]);require(value==Z(0)&&base_keys.emplace(general_key(p),int(i)).second,"accepted base point incidence/distinctness");points.push_back(p);}
    require(points.size()==9978,"accepted point count");
    std::vector<std::array<int,2>> projection;std::vector<EC> old_images;for(const auto& image:input.at("images").arr){projection.push_back({image.at("projected_index").integer(),image.at("sign").integer()});old_images.push_back(pc_read_point(image.at("point")));}require(projection.size()==points.size(),"accepted projection count");
    std::vector<EC> canonical;for(const auto& p:input.at("projected_base").arr)canonical.push_back(pc_read_point(p));
    const auto& reference_json=input.at("pool").at("split_fibers").arr[0].at("point_indices").arr;std::vector<int> reference;SparseRow reference_row;EC reference_sum;for(const auto& id:reference_json){int i=id.integer();reference.push_back(i);reference_sum=reference_sum.add(old_images[size_t(i)]);auto label=projection[size_t(i)];if(label[0]>=0)reference_row[label[0]]-=label[1];}require(reference.size()==4,"reference section size");timer.mark("input_and_map_setup");

    size_t attempts=0,split=0,irreducible=0,doubles=0,local_images=0,infinity_images=0;StreamHash attempt_hash,edge_hash;std::vector<PartialEdge> edges;std::map<std::string,int> vertex_index;std::vector<GeneralPoint> vertices;std::set<std::pair<int,int>> edge_pairs;DSU dsu;
    for(size_t gap=1;gap<points.size()&&edges.size()<accepted_edges;++gap){
        for(size_t i=0;i+gap<points.size()&&edges.size()<accepted_edges;++i){size_t j=i+gap;if(points[i].x==points[j].x)continue;require(attempts<attempt_cap,"split PP acceptance not reached within attempt cap");++attempts;
            LineDesc line{points[i].x,points[i].y,points[j].x-points[i].x,points[j].y-points[i].y,true,false,""};line.key=line_key_nonvertical(line.dy/line.dx,line.y0-(line.dy/line.dx)*line.x0);
            auto restriction=restrict_line(terms,line);require(restriction.degree()==4&&restriction.eval(Z(0))==Z(0)&&restriction.eval(Z(1))==Z(0),"pair restriction seed roots");auto residual=restriction.exact(Poly<Z>{Z(0),Z(-1),Z(1)});require(residual.degree()==2&&residual*Poly<Z>{Z(0),Z(-1),Z(1)}==restriction,"exact residual quadratic");
            Poly<Z> derivative{residual.at(1),Z(2)*residual.at(2)};auto repeated=std::get<0>(xgcd(residual,derivative));std::string classification;
            if(repeated.degree()>0){require(repeated.degree()==1,"quadratic repeated factor shape");++doubles;classification="double";}
            else {Poly<Z> variable{Z(0),Z(1)};auto rational=std::get<0>(xgcd(residual,powmod(variable,prime,residual)-variable));if(rational.degree()==0){++irreducible;classification="irreducible";}else{require(rational.degree()==2,"quadratic rational factor degree");classification="split";}}
            attempt_hash.add(std::to_string(attempts)+":"+std::to_string(i)+":"+std::to_string(j)+":"+line.key+":"+classification+":"+poly_text(residual));
            if(classification!="split")continue;
            std::vector<Z> roots;split_linear_part(residual,roots);require(roots.size()==2&&roots[0]!=roots[1],"two distinct rational residual roots");std::sort(roots.begin(),roots.end(),[](const Z& a,const Z& b){return a.x<b.x;});PartialEdge edge;edge.attempt=attempts;edge.left=int(i);edge.right=int(j);edge.line=line;edge.restriction=restriction;edge.residual=residual;edge.base_row=reference_row;
            auto add_seed=[&](int id){auto label=projection[size_t(id)];if(label[0]>=0)edge.base_row[label[0]]+=label[1];};add_seed(edge.left);add_seed(edge.right);row_clean(edge.base_row,order);
            EC sum=old_images[i].add(old_images[j]).add(reference_sum.neg());
            for(size_t k=0;k<2;++k){edge.large[k]={line.x0+line.dx*roots[k],line.y0+line.dy*roots[k]};require(!base_keys.count(general_key(edge.large[k])),"split residual unexpectedly in fixed base");Z incidence;for(const auto& [e,c]:terms)incidence=incidence+c*zpow(edge.large[k].x,e[0])*zpow(edge.large[k].y,e[1]);require(incidence==Z(0),"residual quartic incidence");edge.images[k]=map.image(edge.large[k].x,edge.large[k].y);local_images+=edge.images[k].local;if(edge.images[k].point.zero)++infinity_images;else{EC q=edge.images[k].point;F b(Poly<Z>{Z(mpz_class("2455155546008943817740293915197451784769108058161191238065"))});require(q.y*q.y==q.x*q.x*q.x-F(3)*q.x+b,"residual P192 equation");require(times(q,order).zero,"residual order-r subgroup");}sum=sum.add(edge.images[k].point);
                std::string key=general_key(edge.large[k]);auto [at,created]=vertex_index.emplace(key,int(vertices.size()));if(created){vertices.push_back(edge.large[k]);require(dsu.add()==at->second,"DSU vertex order");}edge.vertices[k]=at->second;
            }
            require(sum.zero,"transported partial P192 relation");require(edge.vertices[0]!=edge.vertices[1],"distinct residual graph endpoints");auto pair=std::minmax(edge.vertices[0],edge.vertices[1]);edge_pairs.emplace(pair.first,pair.second);dsu.join(pair.first,pair.second);
            const Fiber* auxiliary=nullptr;for(const auto& fiber:km.fibers){bool disjoint=true;for(int id:fiber.support)disjoint&=id!=edge.left&&id!=edge.right;if(disjoint){auxiliary=&fiber;break;}}require(auxiliary!=nullptr,"disjoint KM auxiliary section");std::vector<std::pair<GeneralPoint,int>> divisor{{points[i],1},{points[j],1},{edge.large[0],1},{edge.large[1],1}};for(int id:auxiliary->support)divisor.push_back({points[size_t(id)],2});auto value=effective_mixed(km,divisor);require(km.zero(value),"actual KM partial line relation");
            edge_hash.add(std::to_string(edge.attempt)+":"+general_key(edge.large[0])+":"+general_key(edge.large[1])+":"+line.key);edges.push_back(std::move(edge));++split;
        }
    }
    require(edges.size()==accepted_edges&&attempts<=attempt_cap,"frozen accepted PP count");timer.mark("collect_and_check_512_KM_relations");

    std::vector<SparseRow> residual_rows;base_keys.clear();for(const auto& edge:edges)residual_rows.push_back({{edge.vertices[0],1},{edge.vertices[1],1}});auto residual_elimination=eliminate(residual_rows,order);require(residual_elimination.rank+int(residual_elimination.dependencies.size())==int(edges.size()),"residual rank accounting");
    std::vector<SparseRow> full_rows;int zero_recombinations=0;for(const auto& witness:residual_elimination.dependencies){SparseRow full;for(const auto& [edge_id,n]:witness)row_add(full,edges.at(size_t(edge_id)).base_row,n,order);if(full.empty())++zero_recombinations;else full_rows.push_back(std::move(full));}
    std::vector<SparseRow> combined;for(const auto& row:input.at("rows").arr)combined.push_back(read_sparse(row,int(canonical.size())));for(const auto& row:full_rows){EC sum;for(const auto& [column,n]:row)sum=sum.add(scaled_ec(canonical.at(size_t(column)),n));require(sum.zero,"recombined full P192 relation");combined.push_back(row);}auto combined_elimination=eliminate(combined,order);require(combined_elimination.rank>=428,"baseline closed rank retained");
    auto components=dsu.component_sizes();size_t graph_components=components.size();long long cyclomatic=static_cast<long long>(edges.size())-static_cast<long long>(vertices.size())+static_cast<long long>(graph_components);require(cyclomatic>=0,"graph cyclomatic nonnegative");timer.mark("graph_elimination_and_full_rank");

    int controls=0;
    {std::vector<SparseRow> duplicate{{{0,1},{1,1}},{{0,1},{1,1}}};auto e=eliminate(duplicate,order);require(e.rank==1&&e.dependencies.size()==1,"duplicate-edge positive control");++controls;}
    {std::vector<SparseRow> even{{{0,1},{1,1}},{{1,1},{2,1}},{{2,1},{3,1}},{{3,1},{0,1}}};auto e=eliminate(even,order);require(e.rank==3&&e.dependencies.size()==1,"even-cycle positive control");++controls;}
    {std::vector<SparseRow> odd{{{0,1},{1,1}},{{1,1},{2,1}},{{2,1},{0,1}}};auto e=eliminate(odd,order);require(e.rank==3&&e.dependencies.empty(),"odd-cycle coefficient control");++controls;}
    {auto vertical=read_sparse(input.at("rows").arr[0],int(canonical.size()));EC sum;for(const auto& [column,n]:vertical)sum=sum.add(scaled_ec(canonical[size_t(column)],n));require(sum.zero,"accepted vertical full control");++controls;}
    reject_control([&]{auto bad=edges[0].line;bad.dy=bad.dy+Z(1);require(bad.y0+bad.dy==points[size_t(edges[0].right)].y,"changed line coefficient");});++controls;
    reject_control([&]{auto bad=edges[0].large[0];bad.x=bad.x+Z(1);Z incidence;for(const auto& [e,c]:terms)incidence=incidence+c*zpow(bad.x,e[0])*zpow(bad.y,e[1]);require(incidence==Z(0),"changed residual coordinate");});++controls;
    reject_control([&]{require(attempts-1==attempts,"omitted attempt count");});++controls;
    {std::vector<SparseRow> duplicate{{{0,1},{1,1}},{{0,1},{1,1}}};auto e=eliminate(duplicate,order);auto witness=e.dependencies[0];++witness.begin()->second;SparseRow product;for(const auto& [id,n]:witness)row_add(product,duplicate[size_t(id)],n,order);require(!product.empty(),"changed witness must fail");++controls;}
    timer.mark("frozen_controls");

    std::ofstream out(argv[4],std::ios::out|std::ios::trunc);require(bool(out),"open producer output");out<<"{\"standing\":\"producer-unverified\",\"scope\":\"P192 quartic 512-edge rational PP graph\",\"factor_base_points\":"<<points.size()<<",\"projected_columns\":"<<canonical.size()<<",\"attempt_cap\":"<<attempt_cap<<",\"pair_attempts\":"<<attempts<<",\"split_relations\":"<<split<<",\"irreducible_residuals\":"<<irreducible<<",\"double_residuals\":"<<doubles<<",\"attempt_stream_sha256\":\""<<attempt_hash.finish()<<"\",\"edge_stream_sha256\":\""<<edge_hash.finish()<<"\",\"large_prime_vertices\":"<<vertices.size()<<",\"repeated_vertex_occurrences\":"<<2*edges.size()-vertices.size()<<",\"duplicate_endpoint_pairs\":"<<edges.size()-edge_pairs.size()<<",\"graph_components\":"<<graph_components<<",\"largest_component_vertices\":"<<(components.empty()?0:components[0])<<",\"graph_cyclomatic_count\":"<<cyclomatic<<",\"residual_rank\":"<<residual_elimination.rank<<",\"residual_nullity\":"<<residual_elimination.dependencies.size()<<",\"zero_recombinations\":"<<zero_recombinations<<",\"nonzero_full_rows\":"<<full_rows.size()<<",\"baseline_closed_rank\":428,\"combined_closed_rank\":"<<combined_elimination.rank<<",\"closed_rank_gain\":"<<combined_elimination.rank-428<<",\"actual_KM_checks\":"<<edges.size()<<",\"transported_partial_checks\":"<<edges.size()<<",\"residual_local_map_points\":"<<local_images<<",\"residual_infinity_images\":"<<infinity_images<<",\"controls\":"<<controls<<",\"recovery\":\""<<(full_rows.empty()?"not reached: no nonzero full recombination":"not reached: bounded rows contain no declared target coefficient")<<"\",\"relations\":[";
    for(size_t n=0;n<edges.size();++n){if(n)out<<',';const auto& edge=edges[n];out<<"{\"attempt\":"<<edge.attempt<<",\"left\":"<<edge.left<<",\"right\":"<<edge.right<<",\"line_key\":\""<<edge.line.key<<"\",\"restriction\":";emit_poly(out,edge.restriction);out<<",\"residual\":";emit_poly(out,edge.residual);out<<",\"large_primes\":[";for(size_t k=0;k<2;++k){if(k)out<<',';out<<"{\"x\":\""<<edge.large[k].x.x<<"\",\"y\":\""<<edge.large[k].y.x<<"\",\"vertex\":"<<edge.vertices[k]<<",\"image\":";emit_ec(out,edge.images[k].point);out<<",\"local\":"<<(edge.images[k].local?"true":"false")<<'}';}out<<"],\"base_row\":";emit_sparse(out,edge.base_row);out<<'}';}
    out<<"],\"residual_dependencies\":[";for(size_t i=0;i<residual_elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,residual_elimination.dependencies[i]);}out<<"],\"full_rows\":[";for(size_t i=0;i<full_rows.size();++i){if(i)out<<',';emit_sparse(out,full_rows[i]);}out<<"],\"stages\":[";for(size_t i=0;i<timer.stages.size();++i){if(i)out<<',';const auto& s=timer.stages[i];out<<"{\"name\":\""<<s.name<<"\",\"wall_us\":"<<s.wall_us<<",\"cpu_us\":"<<s.cpu_us<<'}';}out<<"],\"cost_scope\":\"one CPU bounded continuation; retained 2139.284 seconds charged separately\"}\n";require(bool(out),"write producer result");
    std::cerr<<"large-prime producer complete: attempts="<<attempts<<" edges="<<edges.size()<<" vertices="<<vertices.size()<<" residual_nullity="<<residual_elimination.dependencies.size()<<"\n";
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
