#include "public_classes_arithmetic.hpp"
#include <chrono>
#include <ctime>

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

mpz_class sr_reduce(mpz_class n,const mpz_class& modulus){mpz_mod(n.get_mpz_t(),n.get_mpz_t(),modulus.get_mpz_t());return n;}
void sr_clean(SparseRow& row,const mpz_class& modulus){
    for(auto it=row.begin();it!=row.end();){it->second=sr_reduce(it->second,modulus);if(it->second==0)it=row.erase(it);else ++it;}
}
void sr_add_scaled(SparseRow& out,const SparseRow& add,const mpz_class& scale,const mpz_class& modulus){
    for(auto& [column,value]:add)out[column]=sr_reduce(out[column]+scale*value,modulus);
    sr_clean(out,modulus);
}
struct SparseElimination {
    int rank=0;
    size_t max_row_support=0,max_witness_support=0;
    std::vector<SparseRow> dependencies;
};
SparseElimination eliminate(const std::vector<SparseRow>& input,const mpz_class& modulus){
    std::map<int,std::pair<SparseRow,SparseRow>> pivots;SparseElimination result;
    for(size_t i=0;i<input.size();++i){
        SparseRow row=input[i],witness{{int(i),1}};bool pivoted=false;sr_clean(row,modulus);
        result.max_row_support=std::max(result.max_row_support,row.size());
        while(!row.empty()){
            int column=row.rbegin()->first;auto pivot=pivots.find(column);
            if(pivot==pivots.end()){
                mpz_class inv;require(mpz_invert(inv.get_mpz_t(),row[column].get_mpz_t(),modulus.get_mpz_t())!=0,"sparse pivot inverse");
                for(auto& [j,n]:row)n=sr_reduce(n*inv,modulus);
                for(auto& [j,n]:witness)n=sr_reduce(n*inv,modulus);
                result.max_witness_support=std::max(result.max_witness_support,witness.size());
                pivots.emplace(column,std::make_pair(std::move(row),std::move(witness)));pivoted=true;break;
            }
            mpz_class scale=-row[column];sr_add_scaled(row,pivot->second.first,scale,modulus);sr_add_scaled(witness,pivot->second.second,scale,modulus);
            result.max_row_support=std::max(result.max_row_support,row.size());result.max_witness_support=std::max(result.max_witness_support,witness.size());
        }
        if(!pivoted)result.dependencies.push_back(std::move(witness));
    }
    result.rank=int(pivots.size());
    for(auto& witness:result.dependencies){SparseRow product;for(auto& [i,n]:witness)sr_add_scaled(product,input.at(size_t(i)),n,modulus);require(product.empty(),"sparse dependency multiplication");}
    return result;
}

void emit_point(std::ostream& out,const EC& p){
    out<<"{\"infinity\":"<<(p.zero?"true":"false");
    if(!p.zero)out<<",\"x\":\""<<scalar(p.x).x<<"\",\"y\":\""<<scalar(p.y).x<<'"';
    out<<'}';
}
void emit_sparse(std::ostream& out,const SparseRow& row){
    out<<'[';bool first=true;for(auto& [column,value]:row){if(!first)out<<',';first=false;out<<'['<<column<<",\""<<value<<"\"]";}out<<']';
}
void emit_pool(std::ostream& out,const std::vector<BasePoint>& points,const std::vector<Fiber>& fibers){
    out<<"{\"points\":[";for(size_t i=0;i<points.size();++i){if(i)out<<',';out<<"{\"x\":"<<points[i].x<<",\"y\":\""<<points[i].y.x<<"\"}";}
    out<<"],\"split_fibers\":[";for(size_t i=0;i<fibers.size();++i){if(i)out<<',';out<<"{\"x\":"<<fibers[i].x<<",\"point_indices\":[";
        for(size_t j=0;j<fibers[i].support.size();++j)out<<(j?",":"")<<fibers[i].support[j];
        out<<"]}";
    }
    out<<"]}";
}

int main(int argc,char** argv){try{
    Timer timer;require(argc==6,"usage: scaled_relation kernel3-study backmap.json public-classes.json candidate-lines output.json");
    int candidate_lines=std::stoi(argv[4]);require(candidate_lines==10000,"frozen candidate count");
    std::string root=argv[1];initialize_cover(read_json(root+"/inputs/p192-d7-prym.json"));Level2Input level;
    auto model=read_json(root+"/evidence/p192-d7-kernel3-plane-quartic.json"),map_input=read_json(argv[2]),public_input=read_json(argv[3]);
    require(model.at("kernel").integer()==3,"actual kernel3 input");BRMap map(model,map_input);
    mpz_class order("6277101735386680763835789423176059013767194773182842284081");timer.mark("input_and_field_setup");

    std::vector<BasePoint> points;std::vector<Fiber> fibers;Poly<Z> variable{Z(0),Z(1)};
    auto polynomial=[&](int x){std::vector<Z> c(5);for(auto& [e,a]:map.curve.terms)c[size_t(e[1])]=c[size_t(e[1])]+a*zpow(Z(x),e[0]);return Poly<Z>(c);};
    for(int x=0;x<candidate_lines;++x){
        auto f=polynomial(x);require(f.degree()==4,"degree4 vertical chart");
        auto rational=std::get<0>(xgcd(f,powmod(variable,prime,f)-variable));std::vector<Z> roots;split_linear_part(rational,roots);
        std::sort(roots.begin(),roots.end(),[](const Z& a,const Z& b){return a.x<b.x;});require(int(roots.size())==rational.degree(),"complete rational root list");
        Fiber fiber{x,{}};for(auto& y:roots){require(f.eval(y)==Z(0),"fresh point equation");fiber.support.push_back(int(points.size()));points.push_back({x,y});}
        if(roots.size()==4){Poly<Z> product{f.c.back()};for(auto& y:roots)product=product*Poly<Z>{-y,Z(1)};require(product==f,"full simple vertical fiber factorization");fibers.push_back(fiber);}
    }
    require(fibers.size()>=251,"minimum 250 non-reference split-fibre relations");timer.mark("collect_10000_vertical_candidates");

    std::ostringstream pool_text;emit_pool(pool_text,points,fibers);auto pool_json=Parser{pool_text.str()}.value();QuarticKM km(model,pool_json);timer.mark("target_KM_setup");
    for(size_t i=1;i<fibers.size();++i){std::map<int,int> divisor;for(int j:fibers[0].support)divisor[j]=2;for(int j:fibers[i].support)++divisor[j];auto c=km.effective(divisor);require(km.zero(c),"actual target Jacobian principal relation");}
    timer.mark("all_target_Jacobian_relation_checks");

    std::vector<BRImage> images;images.reserve(points.size());std::vector<EC> base;std::vector<std::array<int,2>> projection;projection.reserve(points.size());std::map<std::string,int> index;
    int local=0,infinity=0;F curve_b(Poly<Z>{Z(mpz_class("2455155546008943817740293915197451784769108058161191238065"))});
    for(auto& point:points){auto image=map.image(Z(point.x),point.y);images.push_back(image);if(image.local)++local;auto q=image.point;
        if(q.zero){++infinity;projection.push_back({-1,0});continue;}
        require(q.y*q.y==q.x*q.x*q.x-F(3)*q.x+curve_b,"projected exact P192 equation");require(times(q,order).zero,"projected subgroup");
        int sign=1;if(scalar(q.y).x>prime-scalar(q.y).x){q=q.neg();sign=-1;}auto key=scalar(q.x).x.get_str()+":"+scalar(q.y).x.get_str();
        auto [it,inserted]=index.emplace(key,int(base.size()));if(inserted)base.push_back(q);projection.push_back({it->second,sign});
    }
    timer.mark("all_point_norms_subgroup_checks_and_deduplication");

    std::vector<SparseRow> rows;rows.reserve(fibers.size()-1);int zero_rows=0;
    for(size_t i=1;i<fibers.size();++i){SparseRow row;for(int j:fibers[i].support)if(projection[size_t(j)][0]>=0)row[projection[size_t(j)][0]]+=projection[size_t(j)][1];
        for(int j:fibers[0].support)if(projection[size_t(j)][0]>=0)row[projection[size_t(j)][0]]-=projection[size_t(j)][1];
        for(auto it=row.begin();it!=row.end();)if(it->second==0)it=row.erase(it);else ++it;
        EC sum;for(auto& [j,signed_n]:row){mpz_class n=signed_n;EC q=base[size_t(j)];if(n<0){n=-n;q=q.neg();}sum=sum.add(times(q,n));}require(sum.zero,"transported elliptic relation");if(row.empty())++zero_rows;rows.push_back(std::move(row));
    }
    timer.mark("construct_and_check_all_transported_rows");

    std::vector<int> frequency(base.size());for(auto& row:rows)for(auto& [j,n]:row){(void)n;++frequency[size_t(j)];}
    int singleton_columns=0,rows_with_singleton=0;for(int n:frequency)if(n==1)++singleton_columns;
    for(auto& row:rows){bool singleton=false;for(auto& [j,n]:row){(void)n;singleton|=frequency[size_t(j)]==1;}if(singleton)++rows_with_singleton;}
    auto elimination=eliminate(rows,order);require(elimination.rank+int(elimination.dependencies.size())==int(rows.size()),"rank/nullity accounting");timer.mark("sparse_elimination_and_dependency_verification");

    rejects([&]{auto corrupted=rows.at(0);require(!corrupted.empty(),"nonempty row control");++corrupted.begin()->second;EC sum;for(auto& [j,signed_n]:corrupted){mpz_class n=signed_n;EC q=base[size_t(j)];if(n<0){n=-n;q=q.neg();}sum=sum.add(times(q,n));}require(sum.zero,"corrupted row sum");},"actual coefficient mutation");timer.mark("producer_negative_control");

    std::ofstream out(argv[5],std::ios::out|std::ios::trunc);require(bool(out),"open scaled result");
    out<<"{\"standing\":\"producer-unverified\",\"scope\":\"P192-kernel3-10000-vertical-sparse-transfer\",\"candidate_lines\":"<<candidate_lines
       <<",\"reference_fiber_x\":"<<fibers[0].x<<",\"factor_base_points\":"<<points.size()<<",\"split_fibers\":"<<fibers.size()<<",\"relations\":"<<rows.size()
       <<",\"projected_base_size\":"<<base.size()<<",\"rank_mod_r\":"<<elimination.rank<<",\"left_nullity\":"<<elimination.dependencies.size()
       <<",\"column_rank_deficiency\":"<<int(base.size())-elimination.rank<<",\"zero_projected_rows\":"<<zero_rows<<",\"singleton_columns\":"<<singleton_columns
       <<",\"rows_with_singleton\":"<<rows_with_singleton<<",\"max_elimination_row_support\":"<<elimination.max_row_support
       <<",\"max_dependency_support\":"<<elimination.max_witness_support<<",\"local_map_points\":"<<local<<",\"infinity_images\":"<<infinity
       <<",\"target_KM_zero_checks\":"<<fibers.size()-1<<",\"pool\":"<<pool_text.str()<<",\"images\":[";
    for(size_t i=0;i<images.size();++i){if(i)out<<',';out<<"{\"point\":";emit_point(out,images[i].point);out<<",\"projected_index\":"<<projection[i][0]<<",\"sign\":"<<projection[i][1]<<'}';}
    out<<"],\"projected_base\":[";for(size_t i=0;i<base.size();++i){if(i)out<<',';emit_point(out,base[i]);}
    out<<"],\"rows\":[";for(size_t i=0;i<rows.size();++i){if(i)out<<',';emit_sparse(out,rows[i]);}
    out<<"],\"dependencies\":[";for(size_t i=0;i<elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,elimination.dependencies[i]);}
    out<<"],\"column_frequencies\":[";for(size_t i=0;i<frequency.size();++i)out<<(i?",":"")<<frequency[i];
    out<<"],\"public_composition_companions\":[";auto& companions=public_input.at("public_class_spaces").arr;
    for(size_t i=0;i<companions.size();++i){if(i)out<<',';out<<"{\"point\":";emit_point(out,pc_read_point(companions[i].at("source_point")));out<<",\"norm\":";emit_point(out,pc_read_point(companions[i].at("norm_from_closed_divisor_pair")));out<<'}';}
    out<<"],\"stages\":[";for(size_t i=0;i<timer.stages.size();++i){if(i)out<<',';auto& s=timer.stages[i];out<<"{\"name\":\""<<s.name<<"\",\"wall_us\":"<<s.wall_us<<",\"cpu_us\":"<<s.cpu_us<<'}';}
    out<<"],\"cost_scope\":\"local one-CPU functional diagnostic; upstream synthesis receipt separate; initial torsion/module/kernel generation unpriced\"}\n";require(bool(out),"write scaled result");
    std::cerr<<"scaled pipeline complete: "<<rows.size()<<" rows, rank "<<elimination.rank<<", dependencies "<<elimination.dependencies.size()<<'\n';
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
