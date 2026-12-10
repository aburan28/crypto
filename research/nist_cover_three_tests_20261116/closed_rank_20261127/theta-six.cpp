#include "ramification-arithmetic.hpp"
#include "ramification-support.hpp"
#include "ramification-pole-engine.hpp"
#include "theta-support.hpp"

int main(int argc,char** argv)try {
    require(argc==17,"eight common inputs, seven prior receipts and plan/full mode");
    const std::string mode=argv[16];require(mode=="plan"||mode=="full","theta plan/full mode");
    const auto model=read_json(argv[1]),back=read_json(argv[2]),baseline=read_json(argv[3]),
               tangents=read_json(argv[4]),scan=read_json(argv[5]),expanded=read_json(argv[6]);
    ss_private(baseline,tangents);
    require(expanded.at("controls_pass").scalar=="true"&&expanded.at("closed_rank").integer()==6&&
            expanded.at("expanded_curve_pool").integer()==1434&&expanded.at("selected_sections").integer()==128,
            "successful frozen expansion dependency");
    const auto curve=read_bp(model.at("terms"),true);
    std::array<BP,4> map;size_t position=0;
    for(const auto* name:{"X_numerator","X_denominator","Y_numerator","Y_denominator"})map[position++]=read_bp(back.at(name));
    require(global_identity(curve,map),"actual expanded-conic map identity");
    std::vector<F> leading(5);
    for(const auto& [e,a]:curve.t)if(e[0]+e[1]==4)leading[size_t(e[1])]=a;
    const Poly infinity(std::move(leading)),z{F(0),F(1)};
    require(gcd(infinity,wide_power(z,prime(),infinity)-z).degree()==0,"no omitted rational source infinity");
    std::vector<::Point> base;
    std::vector<audit::Point> gmp_base,original_base;
    std::set<std::string> column_x;
    for(const auto& q:tangents.at("projected_base").arr) {
        const auto p=point(q);valid(p);
        require(!p.zero&&BN_cmp(p.y.p.at(0).n.get(),(-p.y.p.at(0)).n.get())<=0&&
                column_x.insert(decimal(p.x.p.at(0))).second,"original429canonical image columns");
        original_base.push_back(ec_gmp(p));
        if(base.size()<225){base.push_back(p);gmp_base.push_back(ec_gmp(p));}
    }
    require(original_base.size()==429,"original full image width");
    for(size_t i=0;i<225;++i)require(base[i]==point(baseline.at("projected_base").arr.at(i)),"old225prefix unchanged");
    require(expanded.at("selected_images").arr.size()==256&&expanded.at("fibres").arr.size()==256,
            "all256new image/fibre records");
    for(const auto& q:expanded.at("selected_images").arr) {
        const auto p=point(q);valid(p);
        require(!p.zero&&BN_cmp(p.y.p.at(0).n.get(),(-p.y.p.at(0)).n.get())<=0&&
                column_x.insert(decimal(p.x.p.at(0))).second,"new canonical auxiliary image column");
        base.push_back(p);gmp_base.push_back(ec_gmp(p));
    }
    require(base.size()==481,"expanded geometric image width");
    std::vector<CPoint> points;
    std::map<std::string,int> coordinates;
    auto append=[&](const Json& q,int index,int sign) {
        const auto x=coefficient(q.at("x")),y=coefficient(q.at("y"));
        const auto actual=fs_image(curve,map,x,y).value;
        require(actual==point(q.at("image"))&&coordinates.emplace(sp_key(x,y),int(points.size())).second,
                "fresh distinct expanded conic-pool image");
        if(index<0)require(index==-1&&sign==0&&actual.zero,"identity pool label");
        else {
            require(size_t(index)<base.size()&&(sign==1||sign==-1),"signed pool label bounds");
            auto expected=base.at(size_t(index));if(sign<0)expected.y=-expected.y;
            require(actual==expected,"pool exact canonical image/sign");
        }
        const auto fx=fs_eval(curve.partial(0),x,y),fy=fs_eval(curve.partial(1),x,y);
        require(fx!=F(0)||fy!=F(0),"smooth expanded pool point");
        points.push_back({{x,y,actual,index,sign},{F(1),x,y,x*x,x*y,y*y},
                          {F(0),fy,-fx,F(2)*x*fy,y*fy-x*fx,-F(2)*y*fx}});
    };
    for(const auto& q:scan.at("points").arr) {
        require(q.at("index").integer()<225,"old scan uses only original image domain");
        append(q,q.at("index").integer(),q.at("sign").integer());
    }
    require(points.size()==652,"unchanged old pool prefix");
    for(size_t i=0;i<256;++i) {
        const auto& fibre=expanded.at("fibres").arr.at(i);
        require(fibre.at("target").integer()==int(i),"ordered frozen fibre inventory");
        for(const auto& q:fibre.at("points").arr) {
            const auto claimed=point(q.at("image"));
            require(!claimed.zero&&claimed.x==base[225+i].x,"exact new fibre image x");
            append(q,int(225+i),claimed.y==base[225+i].y?1:-1);
        }
    }
    require(points.size()==1434&&points.size()<=3000,"complete bounded actual expanded pool");
    for(size_t i=0;i<226;++i) {
        const auto& q=baseline.at("pool").at("points").arr.at(i);
        require(decimal(points[i].value.x)==q.at("x").scalar&&decimal(points[i].value.y)==q.at("y").scalar&&
                points[i].value.image==point(baseline.at("images").arr.at(i).at("point")),"original226bindings");
    }
    std::vector<Anchors> known;
    std::vector<BP> lines;
    for(const auto& fibre:baseline.at("pool").at("split_fibers").arr) {
        Anchors ids{};
        require(fibre.at("point_indices").arr.size()==4,"original split degree4");
        for(size_t i=0;i<4;++i)ids[i]=fibre.at("point_indices").arr[i].integer();
        const auto& a=points.at(size_t(ids[0])).value;
        const auto& b=points.at(size_t(ids[1])).value;
        BP line;line.term({0,0},b.y*a.x-b.x*a.y);line.term({1,0},a.y-b.y);line.term({0,1},b.x-a.x);
        for(int id:ids)require(fs_eval(line,points.at(size_t(id)).value.x,points.at(size_t(id)).value.y)==F(0),
                               "original split line incidence");
        known.push_back(ids);lines.push_back(std::move(line));
    }
    require(known.size()==7,"original seven complete sections");
    SCRow reference(481);::Point kappa;
    for(int id:known[0]) {
        const auto& p=points.at(size_t(id)).value;kappa=add(kappa,p.image);
        if(p.index>=0)reference[size_t(p.index)]+=p.sign;
    }
    audit::SSL ssl;
    auto check_row=[&](const SCRow& row) {
        require(norm_test::row_sum(row,gmp_base).zero&&ec_ssl_zero(ec_sparse(row),gmp_base,ssl),
                "independent GMP/named conic or seed row sum");
    };
    std::vector<SCRow> line_rows;
    for(const auto& ids:known) {
        SCRow row(481);
        for(int id:ids){const auto& p=points.at(size_t(id)).value;if(p.index>=0)row[size_t(p.index)]+=p.sign;}
        for(size_t i=0;i<row.size();++i)row[i]-=reference[i];
        check_row(row);line_rows.push_back(std::move(row));
    }
    auto matrix=sc_read_matrix(tangents.at("matrix"));
    for(auto& row:matrix) {
        require(norm_test::row_sum(row,original_base).zero&&ec_ssl_zero(ec_sparse(row),original_base,ssl),
                "original108row sums in both implementations");
        row.resize(685);
    }
    std::set<ECSparse> seed_rows,allowed_rows;
    allowed_rows.insert(ECSparse{});
    for(const auto& row:baseline.at("rows").arr) {
        const auto sparse=ec_read_sparse(row,225);
        allowed_rows.insert(sparse);allowed_rows.insert(norm_test::opposite(sparse));
    }
    for(const auto& saved:expanded.at("seed_sections").arr) {
        const int i=saved.at("i").integer(),j=saved.at("j").integer();
        require(i>=0&&j>=0&&i<652&&j<652,"saved seed origins in old pool");
        const bool tangent=saved.at("tangent").scalar=="true";
        require(tangent?i==j:i<j,"saved seed secant/tangent order");
        const auto& a=points[size_t(i)].value;const auto& b=points[size_t(j)].value;
        const auto dx=coefficient(saved.at("direction").arr[0]),dy=coefficient(saved.at("direction").arr[1]);
        require(tangent?(dx==fs_eval(curve.partial(1),a.x,a.y)&&dy==-fs_eval(curve.partial(0),a.x,a.y)):
                        (dx==b.x-a.x&&dy==b.y-a.y),"saved seed direction binding");
        const auto restriction=ss_restrict(curve,a.x,a.y,dx,dy);
        require(restriction==read_poly(saved.at("restriction")),"actual saved seed restriction");
        const auto roots=ss_quadratic(restriction.exact(tangent?Poly{F(0),F(0),F(1)}:Poly{F(0),F(-1),F(1)}));
        require(roots.size()==2,"saved split residual factor product");
        std::array<std::string,2> computed{sp_key(a.x+dx*roots[0],a.y+dy*roots[0]),sp_key(a.x+dx*roots[1],a.y+dy*roots[1])},recorded;
        std::array<int,4> ids{i,j,0,0};
        for(size_t k=0;k<2;++k) {
            const auto& q=saved.at("residual_points").arr.at(k);
            recorded[k]=q.at("x").scalar+":"+q.at("y").scalar;
            ids[2+k]=coordinates.at(recorded[k]);
            require(points[size_t(ids[2+k])].value.image==point(q.at("image")),"saved residual exact image");
        }
        std::sort(computed.begin(),computed.end());std::sort(recorded.begin(),recorded.end());
        require(computed==recorded,"saved residual geometry and factors agree");
        SCRow row(481);
        for(int id:ids){const auto& p=points[size_t(id)].value;if(p.index>=0)row[size_t(p.index)]+=p.sign;}
        for(size_t k=0;k<row.size();++k)row[k]-=reference[k];
        const auto sparse=ec_sparse(row);
        require(sparse==ec_read_sparse(saved.at("row"),481)&&seed_rows.insert(sparse).second,"saved seed row exact binding");
        check_row(row);matrix.push_back(ec_embed(row));allowed_rows.insert(sparse);
        require(!tangent,"declared mixed-image family uses split secant seeds");
        std::set<int> distinct(ids.begin(),ids.end());require(distinct.size()==4,"four distinct known seed support points");
        BP line;line.term({0,0},dy*a.x-dx*a.y);line.term({1,0},-dy);line.term({0,1},dx);
        for(int id:ids)require(fs_eval(line,points[size_t(id)].value.x,points[size_t(id)].value.y)==F(0),"known seed line incidence");
        known.push_back(ids);lines.push_back(std::move(line));line_rows.push_back(row);
    }
    require(seed_rows.size()==128&&matrix.size()==236,"all128actual seed rows");
    std::set<ECSparse> norm_rows;
    for(const auto& row:expanded.at("norm_rows").arr) {
        const auto sparse=ec_read_sparse(row.at("row"),481);
        require(allowed_rows.count(sparse)&&norm_rows.insert(sparse).second,"saved norm row belongs to seed/baseline span");
    }
    require(norm_rows.size()==135,"all saved necessary norm rows bound");
    for(const auto& row:seed_rows)require(norm_rows.count(row),"all seeds in saved necessary norm inventory");
    require(sc_rank(matrix)==236&&ec_aux_rank(matrix)==230,"starting full236aux230closed6");


    const auto ram=read_json(argv[7]),shifted_prior=read_json(argv[8]);
    require(ram.at("controls_pass").scalar=="true"&&ram.at("full_rank").integer()==237&&
            ram.at("auxiliary_rank").integer()==231&&ram.at("closed_rank").integer()==6&&
            ram.at("branches").arr.size()==3&&ram.at("new_auxiliary_columns").integer()==3,
            "completed exact ramification certificate dependency");
    require(shifted_prior.at("controls_pass").scalar=="true"&&shifted_prior.at("closed_rank").integer()==6&&
            shifted_prior.at("distinct_rows_including_zero").integer()==1,"completed shifted-six dependency");
    const auto line=read_bp(back.at("L"));const auto ell=ramification::linear_coefficients(line);
    require(ell[1]!=F(0),"retained ramification-line parameterization");
    const F intercept=-ell[2]/ell[1],slope=-ell[0]/ell[1];
    const auto restriction=ss_restrict(curve,F(0),intercept,F(1),slope);
    require(restriction==read_poly(ram.at("affine_restriction"))&&restriction.degree()==4&&
            restriction.monic()==read_poly(ram.at("monic_restriction")),"exact ramification support restriction binding");
    std::vector<Poly> factors;std::array<audit::Point,3> traces;std::array<int,3> component_degrees{};
    for(size_t i=0;i<3;++i) {
        const auto& saved=ram.at("branches").arr[i];const auto factor=read_poly(saved.at("factor"));
        const int degree=i<2?1:2;component_degrees[i]=saved.at("source_degree").integer();
        require(factor.degree()==degree&&saved.at("source_degree").integer()==degree&&saved.at("image_degree").integer()==degree&&
                saved.at("multiplicity").integer()==1&&saved.at("conjugate_checked").scalar=="true","ordered simple ramification degrees1/1/2");
        irreducible(factor);factors.push_back(factor);residue_modulus=factor;
        const K x(read_poly(saved.at("source_x_coefficients"))),y(read_poly(saved.at("source_y_coefficients")));
        require(x==K(Poly{F(0),F(1)})&&y==K(intercept)+K(slope)*x&&
                evaluate(homogenize(curve,4),{R{x},R{y},R{K(1)}}).c.empty(),"actual closed ramification source support");
        const auto& image=saved.at("local").at("image");
        require(image.at("infinity").scalar=="false","finite retained branch image");
        const ::Point endpoint(K(read_poly(image.at("x_coefficients"))),K(read_poly(image.at("y_coefficients"))));valid(endpoint);
        if(degree==1) {
            const auto fresh=ramification::local_map(curve,map,line,x,y);
            require(fresh.image==endpoint&&fresh.index==2&&fresh.line_order==1,"fresh rational ramification pole map and removable-value resolution");
        } else require(!(ramification::frobenius(endpoint)==endpoint),"quadratic image exact field degree");
        auto bad=endpoint;bad.y=bad.y==K(0)?K(1):K(0);norm_test::rejects_norm([&]{valid(bad);});
        ::Point trace,current=endpoint;
        for(int j=0;j<degree;++j){trace=add(trace,current);current=ramification::frobenius(current);}
        require(current==endpoint&&(trace.zero||(trace.x.p.degree()<=0&&trace.y.p.degree()<=0)),"full source-degree rational pole trace");
        traces[i]=ec_gmp(trace);require(!traces[i].zero&&traces[i]==audit::read_point(saved.at("rational_trace")),"saved rational pole trace binding");
        (void)ssl.make(traces[i]);
    }
    residue_modulus=Poly{F(0),F(1)};verify_factor_product(factors,restriction.monic());
    const auto kappa_gmp=ec_gmp(kappa);
    require(audit::plus(audit::plus(traces[0],traces[1]),traces[2])==kappa_gmp,"complete ramification trace sum");
    norm_test::rejects_norm([&]{require(audit::plus(audit::plus(audit::negative(traces[0]),traces[1]),traces[2])==kappa_gmp,"mutated trace sign");});
    norm_test::rejects_norm([&]{require(audit::plus(audit::plus(traces[0],traces[1]),norm_test::multiply(traces[2],2))==kappa_gmp,"quadratic trace weighted twice");});
    std::vector<audit::Point> full_base=std::move(original_base);
    full_base.insert(full_base.end(),gmp_base.begin()+225,gmp_base.end());
    require(full_base.size()==685,"all retained images present");
    std::array<int,3> signs{};
    for(size_t i=0;i<3;++i) {
        auto canonical=traces[i];signs[i]=1;
        if(canonical.y>audit::mod(-canonical.y)){canonical=audit::negative(canonical);signs[i]=-1;}
        require(std::find(full_base.begin(),full_base.end(),canonical)==full_base.end(),"fresh distinct ramification trace image");
        const auto& saved=ram.at("branches").arr[i];
        require(saved.at("trace_column").integer()==int(685+i)&&saved.at("trace_sign").integer()==signs[i]&&
                canonical==audit::read_point(ram.at("fresh_auxiliary_images").arr.at(i)),"exact signed trace-column binding");
        full_base.push_back(canonical);
    }
    auto hword=ec_embed(reference);hword.resize(688);
    SCRow ram_row=hword;for(auto& c:ram_row)c=-c;
    for(size_t i=0;i<3;++i)ram_row[685+i]+=signs[i];
    require(ec_sparse(ram_row)==ec_read_sparse(ram.at("principal_row"),688)&&norm_test::row_sum(ram_row,full_base).zero&&
            ec_ssl_zero(ec_sparse(ram_row),full_base,ssl),"actual Ram-H row bound in both groups");
    for(auto& row:matrix)row.resize(688);
    matrix.push_back(ram_row);
    require(sc_rank(matrix)==237&&ec_aux_rank(matrix)==231,"actual full688matrix237/231/6 retained");
    theta_test::controls();
    for(size_t i=225;i<hword.size();++i)require(hword[i]==0,"canonical H reference is old-only");
    require(!kappa_gmp.zero&&norm_test::row_sum(hword,full_base)==kappa_gmp&&shifted::named_sum(hword,full_base,kappa_gmp,ssl),"theta actual H image in both groups");
    const SCBig half=(sc_n+1)/2;
    const auto s=theta_test::named_multiply(kappa_gmp,half,ssl);
    const auto target=theta_test::named_multiply(s,SCBig(3),ssl);
    const auto rho=theta_test::named_multiply(target,half,ssl);
    require(audit::plus(s,s)==kappa_gmp&&audit::plus(target,target)==norm_test::multiply(kappa_gmp,3)&&audit::plus(rho,rho)==target&&!target.zero,"theta half and weighted target identities");
    std::array<Json,8> records;records[0]=shifted_prior;
    for(size_t i=1;i<records.size();++i)records[i]=read_json(argv[8+i]);
    std::array<SCRow,8> references;
    std::array<audit::Point,8> targets;
    std::array<shifted::Found,8> prior_rows;
    int overlap=-1,orientation=0;
    for(size_t i=0;i<records.size();++i) {
        const auto& record=records[i];
        require(record.at("controls_pass").scalar=="true"&&record.at("unordered_triples").integer()==int(shifted::expected_count(451))&&
                record.at("independent_triple_streams_match").scalar=="true"&&record.at("independent_join_sets_match").scalar=="true","theta prior complete enumeration receipt");
        if(i<4) {
            require(record.at("reference").arr.size()==225,"theta prior dense old reference");references[i].resize(688);
            for(size_t j=0;j<225;++j)references[i][j]=SCBig(record.at("reference").arr[j].scalar);
        } else {
            const size_t family=i-4;
            require(record.at("family").integer()==int(family),"theta prior pole family binding");
            references[i]=norm_test::dense(ec_read_sparse(record.at("targets").arr.at(family).at("reference"),688),688);
            auto expected=hword;
            if(family<3)expected[685+family]+=(family<2?2:1)*signs[family];
            else {expected[685]+=signs[0];expected[686]+=signs[1];}
            require(references[i]==expected,"theta prior pole reference actual binding");
        }
        targets[i]=audit::read_point(record.at("target"));
        require(!targets[i].zero&&norm_test::row_sum(references[i],full_base)==targets[i]&&shifted::named_sum(references[i],full_base,targets[i],ssl),"theta prior target in both groups");
        if(i>=1&&i<=3)require(targets[i]==norm_test::multiply(kappa_gmp,int(i)),"theta completed kappa target binding");
        if(i==0)require(targets[i]==norm_test::multiply(audit::read_point(record.at("rho")),2),"theta completed 2rho binding");
        for(const auto& saved:record.at("rows").arr) {
            shifted::Witness witness;require(saved.at("labels").arr.size()==6,"theta prior six labels");
            for(size_t j=0;j<6;++j)witness.labels[j]=saved.at("labels").arr[j].integer();
            witness.sign=saved.at("overall_sign").integer();
            ECSparse row;
            if(i<4) {
                require(saved.at("row").arr.size()==225,"theta prior dense row width");SCRow dense(688);
                for(size_t j=0;j<225;++j)dense[j]=SCBig(saved.at("row").arr[j].scalar);
                row=ec_sparse(dense);
            } else row=ec_read_sparse(saved.at("row"),688);
            require(prior_rows[i].emplace(row,witness).second,"theta prior rows unique");
        }
        require(prior_rows[i].size()==size_t(record.at("distinct_rows_including_zero").integer()),"theta prior complete row inventory");
        shifted::verify(prior_rows[i],ec_sparse(references[i]),full_base,targets[i]);
        for(int sign:{1,-1})if(target==(sign==1?targets[i]:audit::negative(targets[i]))) {
            require(overlap==-1,"theta overlap uniquely identified");overlap=int(i);orientation=sign;
        }
    }
    std::cerr<<"THETA replay:1434points,688columns,237/231/6; controls pass; overlap="<<overlap<<" orientation="<<orientation<<'\n';
    auto emit_metadata=[&] {
        std::cout<<"\"controls_pass\":true,\"original_columns\":225,\"matrix_columns\":688,\"pool_size\":1434,\"kappa\":";
        ramification::emit_ap(kappa_gmp);std::cout<<",\"theta_image\":";ramification::emit_ap(s);
        std::cout<<",\"target\":";ramification::emit_ap(target);std::cout<<",\"rho\":";ramification::emit_ap(rho);
        std::cout<<",\"h_word\":";ec_emit_sparse(hword);
        std::cout<<",\"overlap_index\":"<<overlap<<",\"overlap_orientation\":"<<orientation<<",\"prior_targets\":[";
        for(size_t i=0;i<targets.size();++i){if(i)std::cout<<',';ramification::emit_ap(targets[i]);}
        std::cout<<"],\"completed_target_enumerations_rerun\":0";
    };
    if(mode=="plan") {
        std::cout<<"{\"schema\":\"p192-theta-six-plan-v1\",";emit_metadata();
        std::cout<<",\"full_rank\":237,\"auxiliary_rank\":231,\"closed_rank\":6,\"candidate_collection_executed\":false}\n";return 0;
    }
    shifted::Found found;shifted::Counts first_counts,second_counts;size_t triples=0;std::string digest;
    if(overlap>=0) {
        const size_t i=size_t(overlap);
        found=theta_test::reuse(prior_rows[i],ec_sparse(references[i]),orientation,hword,full_base,targets[i],ssl);
    } else {
        const std::vector<audit::Point> old_symbols(full_base.begin(),full_base.begin()+225);
        auto table=shifted::enumerate(old_symbols,rho);triples=table.rows.size();digest=table.digest;
        const auto words=shifted::grouped(table,{},first_counts),checked=shifted::merged(table,{},second_counts);
        require(words==checked&&first_counts.opposite_pairs==second_counts.opposite_pairs&&first_counts.identity_pairs==second_counts.identity_pairs,"theta both complete joins and minimal witnesses match");
        found=theta_test::convert(words,hword,full_base,target,ssl);
    }
    SCMat old_rows;
    for(const auto& saved:baseline.at("rows").arr)old_rows.push_back(norm_test::dense(ec_read_sparse(saved,225),225));
    require(old_rows.size()==6&&sc_rank(old_rows)==6,"theta original six-row basis");
    MIBasis old_basis(old_rows),full_basis(matrix);SCMat uncompressed=matrix;size_t added=0;
    for(const auto& [row,witness]:found) {
        const auto dense=norm_test::dense(row,688);auto reconstructed=theta_test::weighted(witness.labels,hword,full_base,target,ssl);
        if(witness.sign<0)for(auto& value:reconstructed)value=-value;
        require(ec_sparse(reconstructed)==row,"theta final weighted witness binding");
        const SCRow old(dense.begin(),dense.begin()+225);
        const bool dependent=old_basis.representation(old).first;
        require(dependent==full_basis.representation(dense).first,"theta old-only and full elimination independence agree");
        if(!dependent){old_basis.append(old,"theta:"+std::to_string(added));full_basis.append(dense,"theta:"+std::to_string(added));++added;}
        uncompressed.push_back(dense);require(uncompressed.size()<=4096,"theta combined row cap");
    }
    const size_t full=sc_rank(full_basis.source),aux=ec_aux_rank(full_basis.source),closed=sc_rank(old_basis.source);
    require(full==237+added&&aux==231&&closed==6+added&&full-aux==closed,"theta exact full/aux/old rank agreement");
    if(uncompressed.size()<=256)require(sc_rank(uncompressed)==full&&ec_aux_rank(uncompressed)==aux,"theta direct uncompressed rank agreement");
    auto numerical=matrix;SCRow unit(688);unit[0]=1;numerical.push_back(unit);
    require(sc_rank(numerical)==238&&ec_aux_rank(numerical)==231&&!norm_test::row_sum(unit,full_base).zero&&!ec_ssl_zero(ec_sparse(unit),full_base,ssl),"theta isolated actual-width rank7 unit fixture rejected by groups");
    std::cout<<"{\"schema\":\"p192-theta-six-v1\",";emit_metadata();
    std::cout<<",\"candidate_collection_executed\":true,\"collection\":\""<<(overlap<0?"new-target":"reused-complete-span")<<"\",\"new_unordered_triples\":"<<triples
             <<",\"stream_sha256\":\""<<digest<<"\",\"fresh_streams_and_joins_checked\":"<<(overlap<0?"true":"false")
             <<",\"distinct_weighted_rows\":"<<found.size()<<",\"full_rank\":"<<full<<",\"auxiliary_rank\":"<<aux<<",\"closed_rank\":"<<closed
             <<",\"candidate_gain\":"<<added<<",\"fixture_rows_in_actual_matrix\":0,\"explicit_theta_constructed\":false,\"positive_gain_established\":false,\"rows\":[";
    bool comma=false;
    for(const auto& [row,w]:found) {
        if(comma)std::cout<<',';
        comma=true;std::cout<<"{\"labels\":[";
        for(size_t i=0;i<6;++i)std::cout<<(i?",":"")<<w.labels[i];
        std::cout<<"],\"overall_sign\":"<<w.sign<<",\"row\":";ec_emit_sparse(norm_test::dense(row,688));std::cout<<'}';
    }
    std::cout<<"],\"standing\":\"necessary image condition; actual theta/RR/KM and separate replay required for positive gain\"}\n";
    return 0;
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}
