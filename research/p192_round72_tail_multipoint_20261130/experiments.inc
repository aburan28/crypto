// Native fixture extension, replay/audit and fixed timing matrix; not a Python driver.
J read_result(const std::string&path){std::ifstream f(path);require(bool(f),"result open: "+path);J j;f>>j;require(!f.bad(),"result read");return j;}
void extend(J&out){
    out["schema"]="round72-tail-multipoint/v1";out["arm"]=arm;
    out["backend"]=row_backend()?"flint-row-precomp":"direct";
    out["tail"]=paired_tail()?"paired-clipped":"explicit";
    out["prefix_controls"]=J::array();
    auto run=[&](const Curve&e,const Input&in,const J&meta){
        auto ref=direct(e,in);J res=solve(e,in);check_result(e,in,res,ref);
        J row=meta;row["coverage"]=in.coverage;row["reference_indices"]=ref;row["result"]=res;
        out["prefix_controls"].push_back(row);retain("prefix",row);
    };
    if(out.at("mode")=="small"||out.at("mode")=="development"){
        bool dev=out.at("mode")=="development";const auto&t=toys[dev?0:2];Field f{{Z(t.p)},{Z(t.p-t.D),0,1}};Curve e{f,Z(t.a),Z(t.b)};
        Point G{false,f.scalar(t.gx),f.scalar(t.gy)},S=e.times({false,f.scalar(t.sx),P{0,Z(t.sy)}},t.sm);
        for(unsigned coverage:{1u,t.r-1})for(unsigned k=0;k<(dev?4:t.r);++k)for(bool cubic:{false,true}){
            Input in{G,e.times(G,k),S,G,Z(t.r),Z(1),Z(0),coverage,width(t.r,cubic)};
            run(e,in,{{"p",t.p},{"k_fixture_only",k},{"layout_name",cubic?"cubic":"sqrt"}});
        }
    }else if(out.at("mode")=="p192"){
        std::string root="research/cm-isogeny-attack-20261107/";
        auto src=read_exact(root+"round52-p192/input.json"),shift=read_exact(root+"round54-p192/P192-shift.json");
        Z p=zz(src.at("p")),r=zz(src.at("r"));Field f{{p},{1,0,1}};Curve e{f,zz(src.at("a")),zz(src.at("b"))};
        Point G=parse_point(src.at("G"),f),S=parse_point(shift.at("R_6S"),f);
        for(unsigned coverage:{1u,26u,28u})for(unsigned s:{2u,26u,27u,28u,31u,35u}){
            Z inv,ss(s);require(mpz_invert(inv.get_mpz_t(),ss.get_mpz_t(),r.get_mpz_t())!=0,"prefix inverse");Z k=modulo(1-inv,r);
            Input in{G,e.times(G,k),S,G,r,Z(1),Z(0),coverage,4};
            run(e,in,{{"p",p.get_str()},{"s_fixture_only",s},{"fixture_scalar_outside_solver",k.get_str()}});
            auto &res=out["prefix_controls"].back().at("result");
            require(res.at("status")== (s<coverage?"recovered":"no_hit"),"clipped P192 expected outcome");
        }
    }
    summarize(out);
}
J semantic(const J&r){return {{"status",r.at("status")},{"scalar",r.at("scalar")},{"witnesses",r.at("witnesses")}};}
J old_costs(J j){j.erase("transcript");return j;}
J audit(const std::string&dir,bool dev=false){
    J receipt={{"schema","round72-tail-multipoint-audit/v1"},{"checks",J::object()},{"files",J::object()},{"summaries",J::object()}};
    auto count=[&](const char*name){auto&v=receipt["checks"][name];v=(v.is_null()?0:v.get<uint64_t>())+1;};
    for(const std::string &mode:dev?std::vector<std::string>{"development"}:std::vector<std::string>{"small","p192"}){
        std::array<J,4> results;
        for(unsigned a=0;a<4;++a){std::string path=dir+"/"+mode+"-"+std::to_string(a)+".json";results[a]=read_result(path);require(results[a].at("arm")==a,"audit arm");receipt["summaries"][mode+"-"+std::to_string(a)]=results[a].at("summary");std::ifstream f(path);std::string bytes((std::istreambuf_iterator<char>(f)),{});receipt["files"][path]=sha256(bytes);}
        auto compare=[&](const J&base,const J&got,unsigned a){
            require(semantic(base)==semantic(got),"four-arm semantics differ");count("four_arm_result_comparisons");
            for(const auto&w:got.at("witnesses"))require(w.at("j").get<unsigned>()<got.at("layout").at("coverage").get<unsigned>(),"out-of-range witness");
            if(a>=2){require(base.at("surface_sha256")==got.at("surface_sha256"),"row backend surface values differ");require(base.at("zero_baby_chunks")==got.at("zero_baby_chunks"),"row backend zero set differs");count("surface_transcript_comparisons");}
        };
        for(const std::string group:{"rows","controls","prefix_controls"}){
            if(!results[0].contains(group))continue;
            for(unsigned a=1;a<4;++a)require(results[a].at(group).size()==results[0].at(group).size(),"audit row count");
            for(size_t i=0;i<results[0].at(group).size();++i){
                for(unsigned a=1;a<4;++a){auto &row=results[a][group][i];compare(results[a>=2?a-2:0][group][i]["result"],row.at("result"),a);
                    for(const std::string cm:{"cm_complete_transport","cm_target_only"})if(row.contains(cm))compare(results[a>=2?a-2:0][group][i][cm]["result"],row[cm]["result"],a);
                }
            }
        }
        if(dev)continue;
        J old=read_result("research/p192_round72_extractor_20261130/runs/local-20261130-a/"+mode+".json");
        for(const std::string group:{"rows","controls"})if(old.contains(group)){
            require(old[group].size()==results[0][group].size(),"old scope changed");
            for(size_t i=0;i<old[group].size();++i){
                auto verify=[&](const J&prev,const J&now){require(semantic(prev)==semantic(now)&&prev.at("costs")==old_costs(now.at("costs")),"frozen baseline regression");count("old_baseline_cost_comparisons");};
                verify(old[group][i]["result"],results[0][group][i]["result"]);
                for(const std::string cm:{"cm_complete_transport","cm_target_only"})if(old[group][i].contains(cm))verify(old[group][i][cm]["result"],results[0][group][i][cm]["result"]);
            }
        }
    }
    receipt["passed"]=true;return receipt;
}
uint64_t cpu_ns(){timespec t{};require(clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t)==0,"CPU clock");return uint64_t(t.tv_sec)*1000000000+uint64_t(t.tv_nsec);}
uint64_t wall_ns(){return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now().time_since_epoch()).count();}
double median(std::vector<double>v){require(!v.empty(),"empty median");std::sort(v.begin(),v.end());return v[v.size()/2];}
J timing(){
    J out={{"schema","round72-tail-multipoint-timing/v1"},{"rounds",9},{"target_batch_ns",50000000},{"workloads",J::array()}};
    for(unsigned workload=0;workload<3;++workload){
        uint64_t setup_start=cpu_ns();
        Field f{{Z(211)},{1,0,1}};Curve e{f,0,7};Point G{false,f.scalar(3),f.scalar(33)},S{false,f.scalar(1),P{0,25}};Z r=199;
        unsigned coverage=199,b=width(199,workload==1);std::vector<Z> scalars{Z(2),Z(73)};
        if(workload==2){
            std::string root="research/cm-isogeny-attack-20261107/";auto src=read_exact(root+"round52-p192/input.json"),shift=read_exact(root+"round54-p192/P192-shift.json");
            Z p=zz(src.at("p"));r=zz(src.at("r"));f=Field{{p},{1,0,1}};e.a=zz(src.at("a"));e.b=zz(src.at("b"));G=parse_point(src.at("G"),f);S=parse_point(shift.at("R_6S"),f);coverage=28;b=4;scalars.clear();
            for(unsigned s:{26u,28u}){Z inv,ss(s);require(mpz_invert(inv.get_mpz_t(),ss.get_mpz_t(),r.get_mpz_t())!=0,"timing fixture inverse");scalars.push_back(modulo(1-inv,r));}
        }
        require(e.f.irreducible_prime_degree(),"timing quadratic");
        std::vector<Input> inputs;for(auto&k:scalars)inputs.push_back({G,e.times(G,k),S,G,r,1,0,coverage,b});
        std::array<std::vector<J>,4> expected;
        J w={{"name",workload==0?"F211_sqrt":workload==1?"F211_cubic":"P192_prefix28"},{"queries_per_repetition",inputs.size()},{"coverage",coverage},{"width",b},{"inputs",J::array()},{"calibration",J::array()},{"samples",J::array()}};
        for(const auto&in:inputs)w["inputs"].push_back({{"Q",encode(in.Q)},{"U",encode(in.U)},{"alpha",in.alpha.get_str()},{"beta",in.beta.get_str()}});
        for(arm=0;arm<4;++arm)for(const auto&in:inputs){auto res=solve(e,in);check_result(e,in,res,direct(e,in));expected[arm].push_back(res);}
        for(unsigned a=1;a<4;++a)for(size_t i=0;i<inputs.size();++i)require(semantic(expected[a][i])==semantic(expected[0][i]),"timing arm semantics");
        w["fixture_and_reference_setup_cpu_ns"]=cpu_ns()-setup_start;
        auto batch=[&](unsigned a,unsigned reps){arm=a;uint64_t c0=cpu_ns(),w0=wall_ns();for(unsigned rep=0;rep<reps;++rep)for(size_t i=0;i<inputs.size();++i){J res=solve(e,inputs[i]);require(res==expected[a][i],"timed query differs");}uint64_t wall=wall_ns()-w0,cpu=cpu_ns()-c0;return J{{"workload",w.at("name")},{"arm",a},{"repetitions",reps},{"queries",reps*inputs.size()},{"cpu_ns",cpu},{"wall_ns",wall}};};
        std::array<unsigned,4> reps{};
        for(unsigned a=0;a<4;++a){unsigned n=1;for(;;){J sample=batch(a,n);w["calibration"].push_back(sample);retain("calibration",sample);if(sample["cpu_ns"].get<uint64_t>()>=50000000||n==256)break;n*=2;}reps[a]=n;}
        std::array<std::array<std::vector<double>,2>,4> cpu,wall;
        for(unsigned round=0;round<9;++round)for(unsigned pos=0;pos<8;++pos){unsigned slot=(round%2?7-pos:pos);slot=(slot+round)%8;unsigned a=slot/2,replica=slot%2;
            J sample=batch(a,reps[a]);sample["round"]=round;sample["replica"]=replica;sample["position"]=pos;w["samples"].push_back(sample);retain("timing",sample);
            double q=sample["queries"].get<double>();cpu[a][replica].push_back(sample["cpu_ns"].get<double>()/q);wall[a][replica].push_back(sample["wall_ns"].get<double>()/q);
        }
        w["arms"]=J::array();std::array<double,4> med{};std::array<bool,4> admitted{};
        for(unsigned a=0;a<4;++a){std::vector<double> v=cpu[a][0];v.insert(v.end(),cpu[a][1].begin(),cpu[a][1].end());med[a]=median(v);
            double aa=std::abs(median(cpu[a][0])/median(cpu[a][1])-1),wa=std::abs(median(wall[a][0])/median(wall[a][1])-1);
            std::vector<double> paired;for(unsigned i=0;i<9;++i)paired.push_back(std::abs(cpu[a][0][i]/cpu[a][1][i]-1));
            double pairnoise=median(paired);admitted[a]=aa<=0.05&&wa<=0.05&&pairnoise<=0.10;
            w["arms"].push_back({{"arm",a},{"median_cpu_ns_per_query",med[a]},{"min_cpu_ns_per_query",*std::min_element(v.begin(),v.end())},{"max_cpu_ns_per_query",*std::max_element(v.begin(),v.end())},{"aa_median_relative_difference",aa},{"aa_wall_median_relative_difference",wa},{"aa_paired_median_difference",pairnoise},{"aa_pass",admitted[a]},{"solver_result_sha256",sha256(J(expected[a]).dump())}});
        }
        for(unsigned a=0;a<4;++a){w["arms"][a]["cpu_ratio_to_baseline"]=med[a]/med[0];w["arms"][a]["comparison_aa_pass"]=admitted[0]&&admitted[a];}
        out["workloads"].push_back(w);
    }
    out["accounting"]="Whole solve, transcript, tree setup/conversion/teardown, JSON result construction and exact per-query equality check; fixture/reference setup separately timed. No FLINT-internal field counts or L2 admission.";
    return out;
}
