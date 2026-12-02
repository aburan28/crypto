#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_fixed_base_producer_main
#include "../p192_quartic_fixed_base_20261129/fixed_base_producer.cpp"
#undef main
#pragma GCC diagnostic pop

#include <iomanip>

struct ExpandedImage {
    BRImage image;
    int column=-1;
    int sign=0;
};

struct ExpandedSection {
    LineDesc line;
    std::vector<int> support;
    SparseRow row;
};

struct SlopeEntry {
    U192 slope;
    int point=0;
};

bool word_less(const U192& a,const U192& b){
    for(int i=2;i>=0;--i){
        if(a.w[size_t(i)]!=b.w[size_t(i)])return a.w[size_t(i)]<b.w[size_t(i)];
    }
    return false;
}

void emit_ec_point(std::ostream& out,const EC& p){
    out<<"{\"infinity\":"<<(p.zero?"true":"false");
    if(!p.zero)out<<",\"x\":\""<<scalar(p.x).x<<"\",\"y\":\""<<scalar(p.y).x<<'"';
    out<<'}';
}

void emit_expanded_pool(std::ostream& out,const std::vector<BasePoint>& points,const std::vector<Fiber>& fibers){
    out<<"{\"points\":[";
    for(size_t i=0;i<points.size();++i){
        if(i)out<<',';
        out<<"{\"x\":"<<points[i].x<<",\"y\":\""<<points[i].y.x<<"\"}";
    }
    out<<"],\"split_fibers\":[";
    for(size_t i=0;i<fibers.size();++i){
        if(i)out<<',';
        out<<"{\"x\":"<<fibers[i].x<<",\"point_indices\":[";
        for(size_t j=0;j<fibers[i].support.size();++j)out<<(j?",":"")<<fibers[i].support[j];
        out<<"]}";
    }
    out<<"]}";
}

int main(int argc,char** argv){try{
    require(argc==5,"usage: base_expansion_producer model.json backmap.json accepted.json output.json");
    Timer timer;
    auto model=read_json(argv[1]),backmap=read_json(argv[2]),input=read_json(argv[3]);
    prime=mpz_class(model.at("p").scalar);modulus=Poly<Z>{Z(0),Z(1)};
    const mpz_class order("6277101735386680763835789423176059013767194773182842284081");
    require(prime==mpz_class("6277101735386680763835789423207666416083908700390324961279"),"frozen P192 field");
    require(input.at("factor_base_points").integer()==9978&&input.at("projected_base_size").integer()==9977,"accepted prefix dimensions");
    require(input.at("rank_mod_r").integer()==428&&input.at("rows").arr.size()==428,"accepted prefix rank");
    BRMap map(model,backmap);

    std::map<std::array<int,3>,Z> terms;
    for(const auto& t:model.at("terms").arr){
        std::array<int,3> e{};
        for(int k=0;k<3;++k)e[size_t(k)]=t.at("exponents").arr[size_t(k)].integer();
        terms.emplace(e,Z(mpz_class(t.at("coefficient").scalar)));
    }
    auto vertical_polynomial=[&](int x){
        std::vector<Z> coefficients(5);
        for(const auto& [e,c]:terms)coefficients[size_t(e[1])]=coefficients[size_t(e[1])]+c*zpow(Z(x),e[0]);
        return Poly<Z>(coefficients);
    };

    std::vector<BasePoint> points;
    std::vector<Fiber> fibers;
    std::map<int,std::vector<int>> by_x;
    std::map<std::string,int> point_index;
    Poly<Z> variable{Z(0),Z(1)};
    for(int x=0;x<20000;++x){
        auto f=vertical_polynomial(x);require(f.degree()==4,"degree-four vertical chart");
        auto rational=std::get<0>(xgcd(f,powmod(variable,prime,f)-variable));
        std::vector<Z> roots;split_linear_part(rational,roots);
        std::sort(roots.begin(),roots.end(),[](const Z& a,const Z& b){return a.x<b.x;});
        require(int(roots.size())==rational.degree(),"complete rational root list");
        Fiber fiber{x,{}};
        for(const auto& y:roots){
            require(f.eval(y)==Z(0),"expanded point incidence");
            int index=int(points.size());
            require(point_index.emplace(point_key(Z(x),y),index).second,"expanded point distinctness");
            points.push_back({x,y});fiber.support.push_back(index);by_x[x].push_back(index);
        }
        if(roots.size()==4){
            Poly<Z> product{f.c.back()};for(const auto& y:roots)product=product*Poly<Z>{-y,Z(1)};
            require(product==f,"expanded split-fibre product");fibers.push_back(std::move(fiber));
        }
        if(x==9999)timer.mark("enumerate_and_factor_old_prefix");
    }
    timer.mark("enumerate_and_factor_new_block");

    const auto& old_points=input.at("pool").at("points").arr;
    require(old_points.size()==9978&&points.size()>=old_points.size(),"expanded point prefix size");
    for(size_t i=0;i<old_points.size();++i){
        require(points[i].x==old_points[i].at("x").integer()&&points[i].y.x==mpz_class(old_points[i].at("y").scalar),"accepted point prefix equality");
    }
    const auto& old_fibers=input.at("pool").at("split_fibers").arr;
    require(old_fibers.size()==429&&fibers.size()>=old_fibers.size(),"expanded fibre prefix size");
    for(size_t i=0;i<old_fibers.size();++i){
        require(fibers[i].x==old_fibers[i].at("x").integer(),"accepted fibre x prefix equality");
        const auto& ids=old_fibers[i].at("point_indices").arr;require(ids.size()==fibers[i].support.size(),"accepted fibre support size");
        for(size_t j=0;j<ids.size();++j)require(ids[j].integer()==fibers[i].support[j],"accepted fibre support prefix equality");
    }
    require(fibers[old_fibers.size()].x>=10000,"new fibre boundary");
    timer.mark("accepted_prefix_validation");

    std::vector<std::array<int,2>> projection;
    std::vector<EC> canonical;
    std::map<std::string,int> canonical_index;
    for(const auto& p:input.at("projected_base").arr){
        auto q=pc_read_point(p);require(!q.zero,"finite accepted projected base");
        int index=int(canonical.size());canonical.push_back(q);
        require(canonical_index.emplace(scalar(q.x).x.get_str()+":"+scalar(q.y).x.get_str(),index).second,"accepted canonical base distinctness");
    }
    for(const auto& image:input.at("images").arr)projection.push_back({image.at("projected_index").integer(),image.at("sign").integer()});
    require(projection.size()==old_points.size(),"accepted projection prefix count");

    std::vector<ExpandedImage> new_images;new_images.reserve(points.size()-old_points.size());
    int new_local=0,new_infinity=0,new_columns=0;
    F curve_b(Poly<Z>{Z(mpz_class("2455155546008943817740293915197451784769108058161191238065"))});
    for(size_t i=old_points.size();i<points.size();++i){
        auto image=map.image(Z(points[i].x),points[i].y);new_local+=image.local;
        ExpandedImage record;record.image=image;
        if(image.point.zero){++new_infinity;projection.push_back({-1,0});new_images.push_back(std::move(record));continue;}
        auto q=image.point;require(q.y*q.y==q.x*q.x*q.x-F(3)*q.x+curve_b,"new image P192 equation");require(times(q,order).zero,"new image order-r subgroup");
        int sign=1;if(scalar(q.y).x>prime-scalar(q.y).x){q=q.neg();sign=-1;}
        auto key=scalar(q.x).x.get_str()+":"+scalar(q.y).x.get_str();auto [at,created]=canonical_index.emplace(key,int(canonical.size()));
        if(created){canonical.push_back(q);++new_columns;}
        record.column=at->second;record.sign=sign;projection.push_back({record.column,sign});new_images.push_back(std::move(record));
    }
    require(projection.size()==points.size(),"expanded projection count");
    timer.mark("new_backmap_subgroup_and_deduplication");

    std::ostringstream pool_text;emit_expanded_pool(pool_text,points,fibers);auto pool_json=Parser{pool_text.str()}.value();QuarticKM km(model,pool_json);
    timer.mark("expanded_KM_setup");
    const auto& reference=fibers[0].support;
    auto ec_sum=[&](const SparseRow& row){EC sum;for(const auto& [j,n0]:row){mpz_class n=n0;auto q=canonical.at(size_t(j));if(n<0){n=-n;q=q.neg();}sum=sum.add(times(q,n));}return sum;};

    std::vector<ExpandedSection> vertical_sections;
    for(size_t i=old_fibers.size();i<fibers.size();++i){
        std::map<int,int> divisor;for(int j:reference)divisor[j]=2;for(int j:fibers[i].support)++divisor[j];
        require(km.zero(km.effective(divisor)),"actual KM new vertical relation");
        SparseRow row;for(int j:fibers[i].support){auto label=projection[size_t(j)];if(label[0]>=0)row[label[0]]+=label[1];}for(int j:reference){auto label=projection[size_t(j)];if(label[0]>=0)row[label[0]]-=label[1];}row_clean(row,order);
        require(ec_sum(row).zero,"new vertical transported relation");
        LineDesc line{Z(fibers[i].x),Z(0),Z(0),Z(1),false,false,line_key_vertical(Z(fibers[i].x))};
        vertical_sections.push_back({line,fibers[i].support,std::move(row)});
    }
    require(!vertical_sections.empty(),"new split vertical positive control exists");
    timer.mark("new_vertical_KM_and_transport_checks");

    std::vector<Z> inverse_difference(39999);
    for(int d=-19999;d<=19999;++d)if(d)inverse_difference[size_t(d+19999)]=Z(d).inv();
    uint64_t comparisons=0,repeated_slope_hits=0;std::map<std::string,LineDesc> candidates;
    std::vector<SlopeEntry> slopes;slopes.reserve(points.size());
    for(size_t i=old_points.size();i<points.size();++i){
        slopes.clear();
        for(size_t j=0;j<points.size();++j){
            int difference=points[j].x-points[i].x;if(!difference)continue;++comparisons;
            Z m=(points[j].y-points[i].y)*inverse_difference[size_t(difference+19999)];slopes.push_back({limbs(m),int(j)});
        }
        std::sort(slopes.begin(),slopes.end(),[](const SlopeEntry& a,const SlopeEntry& b){return word_less(a.slope,b.slope);});
        for(size_t first=0;first<slopes.size();){
            size_t last=first+1;while(last<slopes.size()&&slopes[last].slope==slopes[first].slope)++last;
            if(last-first>=2){
                repeated_slope_hits+=last-first-1;int j=slopes[first].point;int difference=points[size_t(j)].x-points[i].x;
                Z m=(points[size_t(j)].y-points[i].y)*inverse_difference[size_t(difference+19999)],b=points[i].y-m*Z(points[i].x);auto key=line_key_nonvertical(m,b);
                auto [at,created]=candidates.emplace(key,LineDesc{Z(0),b,Z(1),m,true,false,key});if(!created)at->second.secant=true;
            }
            first=last;
        }
        if((i-old_points.size()+1)%500==0)std::cerr<<"producer new secant anchors "<<(i-old_points.size()+1)<<"/"<<(points.size()-old_points.size())<<"\n";
    }
    uint64_t expected_comparisons=0;for(size_t i=old_points.size();i<points.size();++i)expected_comparisons+=points.size()-by_x[points[i].x].size();
    require(comparisons==expected_comparisons,"complete new-anchor comparison count");
    timer.mark("complete_new_anchor_secants");

    size_t candidates_before_tangents=candidates.size();
    for(const auto& p:points){
        Z fx,fy;for(const auto& [e,c]:terms){if(e[0])fx=fx+c*Z(e[0])*zpow(Z(p.x),e[0]-1)*zpow(p.y,e[1]);if(e[1])fy=fy+c*Z(e[1])*zpow(Z(p.x),e[0])*zpow(p.y,e[1]-1);}
        require(fx!=Z(0)||fy!=Z(0),"expanded smooth tangent point");LineDesc line;
        if(fy!=Z(0)){Z m=-fx/fy,b=p.y-m*Z(p.x);line={Z(0),b,Z(1),m,false,true,line_key_nonvertical(m,b)};}
        else line={Z(p.x),Z(0),Z(0),Z(1),false,true,line_key_vertical(Z(p.x))};
        auto [at,created]=candidates.emplace(line.key,line);if(!created)at->second.tangent=true;
    }
    size_t distinct_tangent_lines=candidates.size()-candidates_before_tangents;
    timer.mark("all_expanded_tangents");

    std::vector<ExpandedSection> line_sections;size_t restriction_candidates=0,infinity_candidates=0,old_only_closed=0;
    for(const auto& [key,line]:candidates){
        (void)key;if(line.dx==Z(0))continue;++restriction_candidates;auto restriction=restrict_line(terms,line);if(restriction.degree()!=4){++infinity_candidates;continue;}
        auto quotient=restriction;std::vector<int> support;
        for(size_t i=0;i<points.size();++i){
            const auto& p=points[i];if(p.y!=line.y0+line.dy*Z(p.x))continue;Z t(p.x);Poly<Z> factor{-t,Z(1)};
            while(quotient.degree()>0&&quotient.eval(t)==Z(0)){quotient=quotient.exact(factor);support.push_back(int(i));}
        }
        if(quotient.degree()!=0||support.size()!=4)continue;
        Poly<Z> product{restriction.c.back()};for(int id:support)product=product*Poly<Z>{-Z(points[size_t(id)].x),Z(1)};require(product==restriction,"complete expanded line factor product");
        bool has_new=false;for(int id:support)has_new|=size_t(id)>=old_points.size();if(!has_new){++old_only_closed;continue;}
        line_sections.push_back({line,std::move(support),{}});
    }
    require(old_only_closed==0,"accepted prefix had no old-only closed line");
    std::sort(line_sections.begin(),line_sections.end(),[](const ExpandedSection& a,const ExpandedSection& b){return a.line.key<b.line.key;});
    timer.mark("complete_candidate_restrictions");

    for(auto& section:line_sections){
        std::set<int> used(section.support.begin(),section.support.end());const Fiber* auxiliary=nullptr;
        for(const auto& fiber:fibers){bool disjoint=true;for(int id:fiber.support)disjoint&=!used.count(id);if(disjoint){auxiliary=&fiber;break;}}
        require(auxiliary!=nullptr,"expanded disjoint auxiliary section");std::map<int,int> divisor;for(int id:section.support)++divisor[id];for(int id:auxiliary->support)divisor[id]+=2;
        require(km.zero(effective_general(km,divisor)),"actual KM expanded nonvertical relation");
        for(int id:section.support){auto label=projection[size_t(id)];if(label[0]>=0)section.row[label[0]]+=label[1];}for(int id:reference){auto label=projection[size_t(id)];if(label[0]>=0)section.row[label[0]]-=label[1];}row_clean(section.row,order);require(ec_sum(section.row).zero,"expanded nonvertical transported relation");
    }
    timer.mark("new_nonvertical_KM_and_transport_checks");

    std::vector<SparseRow> vertical_rows;for(const auto& row:input.at("rows").arr)vertical_rows.push_back(read_sparse(row,int(canonical.size())));for(const auto& section:vertical_sections)vertical_rows.push_back(section.row);
    auto vertical_elimination=eliminate(vertical_rows,order);require(vertical_elimination.rank+int(vertical_elimination.dependencies.size())==int(vertical_rows.size()),"expanded vertical rank accounting");
    auto combined_rows=vertical_rows;for(const auto& section:line_sections)combined_rows.push_back(section.row);auto combined_elimination=eliminate(combined_rows,order);require(combined_elimination.rank+int(combined_elimination.dependencies.size())==int(combined_rows.size()),"expanded combined rank accounting");
    timer.mark("vertical_and_combined_elimination");

    int controls=0;require((17-11)==(23-17),"collinear toy control");++controls;
    reject_control([&]{require(comparisons-1==expected_comparisons,"omitted new anchor comparison");});++controls;
    reject_control([&]{auto p=points[old_points.size()];p.y=p.y+Z(1);Z value;for(const auto& [e,c]:terms)value=value+c*zpow(Z(p.x),e[0])*zpow(p.y,e[1]);require(value==Z(0),"changed new point incidence");});++controls;
    reject_control([&]{auto p=points[0];Z fx,fy;for(const auto& [e,c]:terms){if(e[0])fx=fx+c*Z(e[0])*zpow(Z(p.x),e[0]-1)*zpow(p.y,e[1]);if(e[1])fy=fy+c*Z(e[1])*zpow(Z(p.x),e[0])*zpow(p.y,e[1]-1);}Z dx=fy!=Z(0)?Z(1):Z(0),dy=fy!=Z(0)?-fx/fy+Z(1):Z(1);require(fx*dx+fy*dy==Z(0),"changed expanded tangent");});++controls;
    reject_control([&]{const auto& section=vertical_sections[0];auto restriction=restrict_line(terms,section.line);Poly<Z> product{restriction.c.back()};for(size_t i=0;i+1<section.support.size();++i)product=product*Poly<Z>{-points[size_t(section.support[i])].y,Z(1)};require(product==restriction,"changed new vertical multiplicity");});++controls;
    reject_control([&]{auto row=vertical_sections[0].row;++row.begin()->second;require(ec_sum(row).zero,"changed new vertical coefficient");});++controls;
    {std::vector<SparseRow> duplicate{vertical_sections[0].row,vertical_sections[0].row};auto e=eliminate(duplicate,order);require(e.rank==1&&e.dependencies.size()==1,"duplicate dependency positive control");auto witness=e.dependencies[0];++witness.begin()->second;SparseRow product;for(const auto& [id,n]:witness)row_add(product,duplicate[size_t(id)],n,order);require(!product.empty(),"changed dependency witness rejection");++controls;}
    timer.mark("frozen_controls");

    std::ofstream out(argv[4],std::ios::out|std::ios::trunc);require(bool(out),"open expanded producer output");
    out<<"{\"standing\":\"producer-unverified\",\"scope\":\"P192 quartic deterministic x<20000 factor-base expansion\",\"old_points\":"<<old_points.size()<<",\"new_points\":"<<points.size()-old_points.size()<<",\"expanded_points\":"<<points.size()<<",\"old_split_fibers\":"<<old_fibers.size()<<",\"new_split_fibers\":"<<vertical_sections.size()<<",\"expanded_split_fibers\":"<<fibers.size()<<",\"old_projected_columns\":9977,\"new_projected_columns\":"<<new_columns<<",\"expanded_projected_columns\":"<<canonical.size()<<",\"new_local_map_points\":"<<new_local<<",\"new_infinity_images\":"<<new_infinity<<",\"new_anchor_comparisons\":"<<comparisons<<",\"repeated_slope_hits\":"<<repeated_slope_hits<<",\"new_secant_candidates\":"<<candidates_before_tangents<<",\"distinct_tangent_lines\":"<<distinct_tangent_lines<<",\"restriction_candidates\":"<<restriction_candidates<<",\"infinity_candidates\":"<<infinity_candidates<<",\"new_closed_nonvertical_sections\":"<<line_sections.size()<<",\"actual_vertical_KM_checks\":"<<vertical_sections.size()<<",\"actual_nonvertical_KM_checks\":"<<line_sections.size()<<",\"baseline_rank\":428,\"expanded_vertical_rows\":"<<vertical_rows.size()<<",\"expanded_vertical_rank\":"<<vertical_elimination.rank<<",\"vertical_left_nullity\":"<<vertical_elimination.dependencies.size()<<",\"combined_rows\":"<<combined_rows.size()<<",\"combined_rank\":"<<combined_elimination.rank<<",\"combined_left_nullity\":"<<combined_elimination.dependencies.size()<<",\"line_rank_gain\":"<<combined_elimination.rank-vertical_elimination.rank<<",\"total_rank_gain\":"<<combined_elimination.rank-428<<",\"controls\":"<<controls<<",\"recovery\":\""<<(combined_elimination.dependencies.empty()?"not reached: no genuine dependency":"not reached: dependencies contain no declared target coefficient")<<"\",\"new_points_records\":[";
    for(size_t i=old_points.size();i<points.size();++i){if(i!=old_points.size())out<<',';out<<"{\"x\":"<<points[i].x<<",\"y\":\""<<points[i].y.x<<"\"}";}
    out<<"],\"new_images\":[";for(size_t i=0;i<new_images.size();++i){if(i)out<<',';out<<"{\"point\":";emit_ec_point(out,new_images[i].image.point);out<<",\"projected_index\":"<<new_images[i].column<<",\"sign\":"<<new_images[i].sign<<",\"local\":"<<(new_images[i].image.local?"true":"false")<<'}';}
    out<<"],\"new_vertical_sections\":[";for(size_t i=0;i<vertical_sections.size();++i){if(i)out<<',';const auto& s=vertical_sections[i];out<<"{\"x\":"<<s.line.x0.x<<",\"support\":[";for(size_t j=0;j<s.support.size();++j)out<<(j?",":"")<<s.support[j];out<<"],\"row\":";emit_sparse(out,s.row);out<<'}';}
    out<<"],\"nonvertical_sections\":[";for(size_t i=0;i<line_sections.size();++i){if(i)out<<',';const auto& s=line_sections[i];out<<"{\"key\":\""<<s.line.key<<"\",\"secant\":"<<(s.line.secant?"true":"false")<<",\"tangent\":"<<(s.line.tangent?"true":"false")<<",\"support\":[";for(size_t j=0;j<s.support.size();++j)out<<(j?",":"")<<s.support[j];out<<"],\"row\":";emit_sparse(out,s.row);out<<'}';}
    out<<"],\"vertical_dependencies\":[";for(size_t i=0;i<vertical_elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,vertical_elimination.dependencies[i]);}
    out<<"],\"combined_dependencies\":[";for(size_t i=0;i<combined_elimination.dependencies.size();++i){if(i)out<<',';emit_sparse(out,combined_elimination.dependencies[i]);}
    out<<"],\"stages\":[";for(size_t i=0;i<timer.stages.size();++i){if(i)out<<',';const auto& s=timer.stages[i];out<<"{\"name\":\""<<s.name<<"\",\"wall_us\":"<<s.wall_us<<",\"cpu_us\":"<<s.cpu_us<<'}';}
    out<<"],\"cost_scope\":\"one CPU frozen 2x-abscissa continuation; retained accepted path charged separately\"}\n";require(bool(out),"write expanded producer output");
    std::cerr<<"base-expansion producer complete: points="<<points.size()<<" new vertical="<<vertical_sections.size()<<" new line="<<line_sections.size()<<" combined rank="<<combined_elimination.rank<<"\n";
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
