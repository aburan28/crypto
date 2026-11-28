#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_relation_checker_main
#include "relation_openssl_check.cpp"
#undef main
#pragma GCC diagnostic pop

using CheckSparse=std::map<int,mpz_class>;
using UPoly=std::vector<mpz_class>;

void up_trim(UPoly& f){for(auto& n:f)n=reduce(n);while(!f.empty()&&f.back()==0)f.pop_back();}
UPoly up_monic(UPoly f){up_trim(f);require(!f.empty(),"checker monic zero polynomial");mpz_class iv=inverse(f.back());for(auto& n:f)n=reduce(n*iv);return f;}
UPoly up_add(UPoly a,const UPoly& b,int sign=1){if(a.size()<b.size())a.resize(b.size());for(size_t i=0;i<b.size();++i)a[i]=reduce(a[i]+sign*b[i]);up_trim(a);return a;}
UPoly up_mul(const UPoly& a,const UPoly& b){if(a.empty()||b.empty())return {};UPoly c(a.size()+b.size()-1);for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j)c[i+j]=reduce(c[i+j]+a[i]*b[j]);up_trim(c);return c;}
UPoly up_mod(UPoly a,const UPoly& divisor){require(!divisor.empty(),"checker polynomial divisor");mpz_class lead_inv=inverse(divisor.back());
    while(a.size()>=divisor.size()&&!a.empty()){size_t shift=a.size()-divisor.size();mpz_class q=reduce(a.back()*lead_inv);for(size_t i=0;i<divisor.size();++i)a[i+shift]=reduce(a[i+shift]-q*divisor[i]);up_trim(a);}return a;}
UPoly up_gcd(UPoly a,UPoly b){up_trim(a);up_trim(b);while(!b.empty()){auto r=up_mod(a,b);a=std::move(b);b=std::move(r);}return up_monic(a);}
UPoly up_powmod(UPoly a,mpz_class exponent,const UPoly& modulus){UPoly out{1};while(exponent>0){if(mpz_odd_p(exponent.get_mpz_t()))out=up_mod(up_mul(out,a),modulus);exponent>>=1;if(exponent>0)a=up_mod(up_mul(a,a),modulus);}return out;}

mpz_class cs_reduce(mpz_class n){return reduce(n,order_r);}
void cs_clean(CheckSparse& row){for(auto it=row.begin();it!=row.end();){it->second=cs_reduce(it->second);if(it->second==0)it=row.erase(it);else ++it;}}
void cs_add(CheckSparse& out,const CheckSparse& add,const mpz_class& scale){for(auto& [j,n]:add)out[j]=cs_reduce(out[j]+scale*n);cs_clean(out);}
struct CheckElimination {int rank=0;size_t max_row=0,max_witness=0;std::vector<CheckSparse> dependencies;};
CheckElimination checker_eliminate(const std::vector<CheckSparse>& rows){
    std::map<int,std::pair<CheckSparse,CheckSparse>> pivots;CheckElimination out;
    for(size_t i=0;i<rows.size();++i){CheckSparse row=rows[i],witness{{int(i),1}};bool pivoted=false;cs_clean(row);out.max_row=std::max(out.max_row,row.size());
        while(!row.empty()){int column=row.rbegin()->first;auto p=pivots.find(column);if(p==pivots.end()){mpz_class iv=inverse(row[column],order_r);for(auto& [j,n]:row)n=cs_reduce(n*iv);for(auto& [j,n]:witness)n=cs_reduce(n*iv);out.max_witness=std::max(out.max_witness,witness.size());pivots.emplace(column,std::make_pair(std::move(row),std::move(witness)));pivoted=true;break;}
            mpz_class scale=-row[column];cs_add(row,p->second.first,scale);cs_add(witness,p->second.second,scale);out.max_row=std::max(out.max_row,row.size());out.max_witness=std::max(out.max_witness,witness.size());}
        if(!pivoted)out.dependencies.push_back(std::move(witness));
    }
    out.rank=int(pivots.size());for(auto& witness:out.dependencies){CheckSparse product;for(auto& [i,n]:witness)cs_add(product,rows.at(size_t(i)),n);require(product.empty(),"checker dependency product");}return out;
}
CheckSparse read_sparse(const Json& row,int limit,const std::string& label){CheckSparse out;for(auto& entry:row.arr){require(entry.arr.size()==2,label+" entry shape");int j=entry.arr[0].integer();mpz_class n(entry.arr[1].scalar);require(j>=0&&j<limit&&n!=0&&out.emplace(j,n).second,label+" unique nonzero index");}return out;}
bool equal_sparse(const CheckSparse& a,const CheckSparse& b){return a==b;}

int main(int argc,char** argv){try{
    auto start=std::chrono::steady_clock::now();auto cpu=std::clock();require(argc==4,"usage: scaled_checker model.json backmap.json scaled-result.json");
    auto model=read_json(argv[1]),map=read_json(argv[2]),data=read_json(argv[3]);require(data.at("candidate_lines").integer()==10000,"checker frozen candidate count");
    SeparateMap morphism(model,map);OpenSSLGroup ec;auto& pool=data.at("pool");auto& points=pool.at("points").arr;auto& fibers=pool.at("split_fibers").arr;
    auto& images=data.at("images").arr;auto& bases=data.at("projected_base").arr;require(points.size()==images.size(),"checker image count");

    std::vector<std::vector<int>> by_x(10000);int last_x=-1;mpz_class last_y=-1;
    for(size_t i=0;i<points.size();++i){int x=points[i].at("x").integer();mpz_class y(points[i].at("y").scalar);require(x>=0&&x<10000,"checker point candidate range");require(x>last_x||(x==last_x&&y>last_y),"checker ordered complete point pool");last_x=x;last_y=y;require(evaluate(morphism.curve,x,y)==0,"checker factor-base point equation");by_x[size_t(x)].push_back(int(i));}
    size_t fiber_cursor=0;
    for(int x=0;x<10000;++x){UPoly f(5);for(auto& t:morphism.curve)f[size_t(t.y)]=reduce(f[size_t(t.y)]+t.c*power(mpz_class(x),t.x));up_trim(f);require(f.size()==5,"checker quartic vertical degree");
        UPoly variable{0,1};auto rational=up_gcd(f,up_add(up_powmod(variable,modulus_p,f),variable,-1));UPoly product{1};
        for(int point_index:by_x[size_t(x)]){mpz_class y(points[size_t(point_index)].at("y").scalar);product=up_mul(product,UPoly{reduce(-y),1});}
        require(up_monic(product)==rational,"checker complete rational roots");
        if(rational.size()==5){require(fiber_cursor<fibers.size(),"checker missing split fiber");auto& fiber=fibers[fiber_cursor++];require(fiber.at("x").integer()==x,"checker split fiber order");auto& ids=fiber.at("point_indices").arr;require(ids.size()==4&&ids.size()==by_x[size_t(x)].size(),"checker split fiber support size");for(size_t j=0;j<ids.size();++j)require(ids[j].integer()==by_x[size_t(x)][j],"checker split fiber exact indices");require(up_monic(f)==product,"checker full split factor product");}
    }
    require(fiber_cursor==fibers.size(),"checker extra split fibers");require(fibers.size()>=251&&data.at("relations").integer()+1==int(fibers.size()),"checker relation acceptance count");

    std::vector<EP> base;std::set<std::pair<mpz_class,mpz_class>> distinct;
    for(auto& p:bases){auto a=read_point(p);require(!a.infinity&&a.y<=modulus_p-a.y,"checker canonical base sign");require(distinct.emplace(a.x,a.y).second,"checker unique base");base.push_back(ec.point(a));}
    std::vector<std::array<int,2>> projection;projection.reserve(points.size());
    for(size_t i=0;i<points.size();++i){mpz_class x(points[i].at("x").scalar),y(points[i].at("y").scalar);auto actual=morphism.image(x,y),recorded=read_point(images[i].at("point"));require(same(actual,recorded),"separate map image equality");auto q=ec.point(recorded),multiple=ec.empty();ec.add(multiple,q,order_r);require(ec.zero(multiple),"OpenSSL image subgroup");
        int index=images[i].at("projected_index").integer(),sign=images[i].at("sign").integer();if(recorded.infinity)require(index==-1&&sign==0,"checker infinity projection");else{require(index>=0&&size_t(index)<bases.size()&&(sign==1||sign==-1),"checker projection range");auto expected=read_point(bases[size_t(index)]);if(sign<0)expected.y=reduce(-expected.y);require(same(expected,recorded),"checker sign/dedup projection");}projection.push_back({index,sign});}

    auto check_sum=[&](const CheckSparse& row){auto sum=ec.empty();for(auto& [j,n]:row)ec.add(sum,base.at(size_t(j)),n);require(ec.zero(sum),"OpenSSL transported row sum");};
    auto& encoded_rows=data.at("rows").arr;require(encoded_rows.size()+1==fibers.size(),"checker row/fiber count");std::vector<CheckSparse> rows;rows.reserve(encoded_rows.size());
    for(size_t k=1;k<fibers.size();++k){CheckSparse actual;
        for(int side=0;side<2;++side){auto& support=fibers[side?k:0].at("point_indices").arr;for(auto& entry:support){auto p=projection.at(size_t(entry.integer()));if(p[0]>=0)actual[p[0]]+=(side?1:-1)*p[1];}}
        for(auto it=actual.begin();it!=actual.end();)if(it->second==0)it=actual.erase(it);else ++it;
        auto claimed=read_sparse(encoded_rows[k-1],int(base.size()),"checker row");require(equal_sparse(actual,claimed),"checker exact transported coefficients");check_sum(actual);rows.push_back(std::move(actual));
    }

    std::vector<int> frequency(base.size());for(auto& row:rows)for(auto& [j,n]:row){(void)n;++frequency[size_t(j)];}int singleton=0,rows_with_singleton=0;for(int n:frequency)if(n==1)++singleton;
    for(auto& row:rows){bool found=false;for(auto& [j,n]:row){(void)n;found|=frequency[size_t(j)]==1;}if(found)++rows_with_singleton;}
    require(data.at("column_frequencies").arr.size()==frequency.size(),"checker frequency vector size");for(size_t i=0;i<frequency.size();++i)require(data.at("column_frequencies").arr[i].integer()==frequency[i],"checker column frequency");
    auto elimination=checker_eliminate(rows);require(elimination.rank==data.at("rank_mod_r").integer(),"checker sparse rank");require(elimination.dependencies.size()==size_t(data.at("left_nullity").integer()),"checker left nullity");
    require(int(base.size())-elimination.rank==data.at("column_rank_deficiency").integer(),"checker column deficiency");require(singleton==data.at("singleton_columns").integer()&&rows_with_singleton==data.at("rows_with_singleton").integer(),"checker private columns");
    require(elimination.max_row==size_t(data.at("max_elimination_row_support").integer())&&elimination.max_witness==size_t(data.at("max_dependency_support").integer()),"checker sparse support maxima");
    auto& claimed_dependencies=data.at("dependencies").arr;require(claimed_dependencies.size()==elimination.dependencies.size(),"checker dependency count");for(size_t i=0;i<claimed_dependencies.size();++i)require(read_sparse(claimed_dependencies[i],int(rows.size()),"checker dependency")==elimination.dependencies[i],"checker dependency coefficients");

    auto& companions=data.at("public_composition_companions").arr;require(companions.size()==4,"four retained public companions");for(auto& c:companions)ec.composition(ec.point(read_point(c.at("point"))),ec.point(read_point(c.at("norm"))));
    int controls=0;
    must_reject([&]{auto row=rows.at(0);require(!row.empty(),"nonempty coefficient control");++row.begin()->second;check_sum(row);});++controls;
    must_reject([&]{auto p=read_point(bases.at(0));p.x=reduce(p.x+1);ec.point(p);});++controls;
    must_reject([&]{size_t i=0;while(i<images.size()&&read_point(images[i].at("point")).infinity)++i;require(i<images.size(),"finite image control");auto p=read_point(images[i].at("point"));p.y=reduce(p.y+1);auto& q=points[i];require(same(p,morphism.image(mpz_class(q.at("x").scalar),mpz_class(q.at("y").scalar))),"changed finite image equality");});++controls;
    must_reject([&]{auto& c=companions.at(1);auto norm=ec.point(read_point(c.at("norm"))),g=ec.empty();require(EC_POINT_copy(g.get(),EC_GROUP_get0_generator(ec.group.get()))==1,"copy OpenSSL generator");ec.add(norm,g,1);ec.composition(ec.point(read_point(c.at("point"))),norm);});++controls;
    if(!elimination.dependencies.empty()){must_reject([&]{auto witness=elimination.dependencies[0];++witness.begin()->second;CheckSparse product;for(auto& [i,n]:witness)cs_add(product,rows.at(size_t(i)),n);require(product.empty(),"mutated dependency product");});++controls;}

    auto us=std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"{\"standing\":\"producer-unverified separate arithmetic cross-check\",\"openssl\":\""<<OpenSSL_version(OPENSSL_VERSION)<<"\",\"candidate_factorizations\":10000,\"factor_base_point_checks\":"<<points.size()
       <<",\"split_fiber_factorizations\":"<<fibers.size()<<",\"point_image_checks\":"<<images.size()<<",\"elliptic_relation_checks\":"<<rows.size()<<",\"rank_mod_r\":"<<elimination.rank
       <<",\"left_nullity\":"<<elimination.dependencies.size()<<",\"column_rank_deficiency\":"<<int(base.size())-elimination.rank<<",\"singleton_columns\":"<<singleton
       <<",\"rows_with_singleton\":"<<rows_with_singleton<<",\"dependency_products\":"<<elimination.dependencies.size()<<",\"retained_public_composition_checks\":"<<companions.size()
       <<",\"corruption_controls\":"<<controls<<",\"wall_us\":"<<us<<",\"cpu_us\":"<<static_cast<long long>(1000000.0*(std::clock()-cpu)/CLOCKS_PER_SEC)
       <<",\"fresh_forward_map_executed\":false,\"signed_independent_verdict\":false}\n";
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
