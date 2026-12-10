// Reuse the unchanged, already controlled arithmetic/table/phase machinery.
#define main frozen_single_main
#include "../runner.cpp"
#undef main
#include "paired_random.hpp"

static json one_input(const json& group,const json& target) {
    return {{"schema","volcano.ic.public-instance/v1"},{"instance_id",target.at("instance_id")},{"p",group.at("p")},{"a",group.at("a")},{"b",group.at("b")},{"r",group.at("r")},{"P",group.at("P")},{"Q",target.at("Q")},{"factor_base",group.at("factor_base")}};
}
static void save(const std::string& file,const json& value){std::ofstream out(file);out<<value.dump(2)<<'\n';require(bool(out),"JSON write failed");}

int main(int argc,char** argv){try{
    require(argc==7&&std::string(argv[5])=="--private-output"&&std::string(argv[6])=="--explicit","usage: batch GROUP CONFIG SEED NEW_PRIVATE_DIR --private-output --explicit");
    auto input=load(argv[1]),config=load(argv[2]);
    keys(input,{"schema","curve_id","generator_index","p","a","b","r","P","factor_base","targets"});
    require(input.at("schema")=="volcano.ic.public-group/v1","group schema");
    bool group_config=config.at("schema")=="volcano.ic.bounded-group-config/v1";
    if(group_config)keys(config,{"schema","radius","memory_limit_bytes","max_setup_trials","deadline_seconds","target_probe_limit","target_first_probe"});
    else{keys(config,{"schema","radius","memory_limit_bytes","max_setup_trials","deadline_seconds"});require(config.at("schema")=="volcano.ic.bounded-config/v1","config schema");}
    U probe_limit=group_config?integer(config.at("target_probe_limit")):1;bool blind_first=group_config&&config.at("target_first_probe")=="blind";
    require(probe_limit>0&&probe_limit<=8&&(!group_config||config.at("target_first_probe")=="direct"||blind_first),"target probe policy");
    U rad=integer(config.at("radius")),memory=integer(config.at("memory_limit_bytes")),max_trials=integer(config.at("max_setup_trials")),seconds=integer(config.at("deadline_seconds"));
    require(rad>=1&&rad<=31&&memory<=(U(24)<<30)&&max_trials>0&&max_trials<=100000&&seconds>0&&seconds<=3600,"configuration bounds");
    auto sizes=layout(unsigned(rad));require(sizes.total_bytes<=memory,"table exceeds memory budget");
    require(input.at("targets").is_array()&&!input.at("targets").empty()&&input.at("targets").size()<=4096,"target count");
    U p=integer(input.at("p")),r=integer(input.at("r")),generator=integer(input.at("generator_index"));
    (void)integer(input.at("curve_id"));
    require(input.at("factor_base").is_array()&&input.at("factor_base").size()==12,"base width");
    std::set<std::string> ids;std::set<U> indices;
    for(const auto& target:input.at("targets")){keys(target,{"instance_id","key_index","Q"});require(target.at("instance_id").is_string()&&ids.insert(target.at("instance_id").get<std::string>()).second&&indices.insert(integer(target.at("key_index"))).second,"duplicate target identity");}
    umask(0077);std::string dir=argv[4];require(std::filesystem::create_directory(dir),"output directory must not exist");
    save(dir+"/group-input.json",input);save(dir+"/config.json",config);
    Journal log(dir+"/setup.private.jsonl"),random_log(dir+"/randomness.private.jsonl");PairedRandom rng(argv[3],generator,random_log);
    U epoch=wall();Curve e(p,integer(input.at("a")),integer(input.at("b")));RowSpace matrix(r);Field adjustment(r);json setup_phases=json::array(),results=json::array();
    U attempts=0,found=0,completed=0,distinct_left=0;std::string status="not_started";Journal* active=&log;
    Point P=read_point(input.at("P"));std::array<Point,12> base{};for(int i=0;i<12;++i)base[i]=read_point(input.at("factor_base")[i]);
    auto deadline=[&](U progress){require((wall()-epoch)/1000000000<seconds,"group deadline exceeded");if(progress%1048576==0)active->write({{"kind","progress"},{"entries",progress},{"wall_since_epoch_ns",wall()-epoch},{"setup_trials",attempts},{"setup_rank",matrix.rank()}});};
    try{
        {Phase phase(e,matrix,log,setup_phases,"input_validation");
            require(!P.infinity&&e.on(P)&&e.scalar(r,P).infinity,"invalid generator");
            std::set<U> xs;for(Point b:base)require(!b.infinity&&e.on(b)&&e.scalar(r,b).infinity&&xs.insert(b.x).second,"invalid base point");
            for(const auto& target:input.at("targets")){auto Q=read_point(target.at("Q"));require(!Q.infinity&&e.on(Q)&&e.scalar(r,Q).infinity,"invalid target");}phase.finish();}
        auto first=one_input(input,input.at("targets")[0]);
        log.write({{"kind","identity"},{"input",first},{"config",config},{"plan",{{"method","shared native bounded-coefficient MITM table and unknown-log relations"},{"payload_bytes",sizes.total_bytes},{"group_target_count",input.at("targets").size()}}}});
        Decomposer d(e,base,unsigned(rad),memory,deadline);
        {Phase phase(e,matrix,log,setup_phases,"reusable_table_construction");d.build();distinct_left=d.distinct_left_points;phase.finish();}
        while(attempts<max_trials&&matrix.rank()<12){deadline(1);++attempts;U t;Point R;
            auto suffix=std::to_string(attempts);
            {Phase phase(e,matrix,log,setup_phases,"setup_probe_generation");t=rng.below(r-1,"setup_scalar:"+suffix)+1;R=e.scalar(t,P);phase.finish();}
            Match m;{Phase phase(e,matrix,log,setup_phases,"setup_relation_search");m=d.find(R,[&](U n){return rng.below(n,"setup_choice:"+suffix);});phase.finish();}
            bool increased=false;if(m.found){++found;
                {Phase phase(e,matrix,log,setup_phases,"setup_relation_check");require(evaluate(e,base,m.coefficient)==R,"setup relation equation failed");phase.finish();}
                {Phase phase(e,matrix,log,setup_phases,"setup_linear_algebra");increased=matrix.insert(m.coefficient,t);phase.finish();}}
            log.write({{"kind","setup"},{"trial",attempts},{"t",std::to_string(t)},{"R",point_wire(R)},{"found",m.found},{"coefficients",m.coefficient},{"right_examined",m.right_examined},{"rank",matrix.rank()},{"rank_increased",increased}});
        }
        require(matrix.rank()==12,"insufficient setup rank");
        {Phase phase(e,matrix,log,setup_phases,"factor_base_log_verification");auto values=matrix.logs();for(int i=0;i<12;++i)require(e.scalar(values[i],P)==base[i],"base log equation failed");log.write({{"kind","factor_base_logs_private"},{"logs",values}});phase.finish();}
        std::vector<json> prefix;{std::ifstream f(dir+"/setup.private.jsonl");std::string line;while(std::getline(f,line))if(!line.empty())prefix.push_back(json::parse(line));}
        for(const auto& target:input.at("targets")){
            std::string case_dir=dir+"/K"+std::to_string(integer(target.at("key_index")));require(std::filesystem::create_directory(case_dir),"target output exists");
            auto case_input=one_input(input,target);save(case_dir+"/input.json",case_input);save(case_dir+"/config.json",config);
            Journal case_log(case_dir+"/records.private.jsonl");for(auto row:prefix){if(row.at("kind")=="identity")row["input"]=case_input;case_log.write(row);}
            active=&case_log;json phases=json::array();std::string target_status="not_started";bool recovered=false;U target_epoch=wall(),probes=0,translated_probes=0;
            try{
                auto Q=read_point(target.at("Q"));target_status="target_not_decomposed";
                for(U probe=1;probe<=probe_limit&&!recovered;++probe){deadline(1);++probes;U offset=0;Point R;auto suffix=target.at("key_index").get<std::string>()+":"+std::to_string(probe);
                    {Phase phase(e,matrix,case_log,phases,"target_randomization");if(probe>1||blind_first){offset=rng.below(r-1,"target_offset:"+suffix)+1;R=e.add(Q,e.scalar(offset,P));++translated_probes;}else R=Q;phase.finish();}
                    Match m;{Phase phase(e,matrix,case_log,phases,"target_decomposition");m=d.find(R,[&](U n){return rng.below(n,"target_choice:"+suffix);});phase.finish();}
                    case_log.write({{"kind","target_probe_private"},{"trial",probe},{"offset",std::to_string(offset)},{"R",point_wire(R)},{"found",m.found},{"coefficients",m.coefficient},{"right_examined",m.right_examined}});
                    if(!m.found)continue;
                    U raw,k;{Phase phase(e,matrix,case_log,phases,"target_log_dot_product");raw=matrix.recover(m.coefficient);phase.finish();}
                    {U begin=wall(),process=cpu();k=offset?adjustment.sub(raw,offset):raw;
                        json row={{"kind","phase"},{"name","target_scalar_adjustment"},{"completed",true},{"wall_ns",wall()-begin},{"process_cpu_ns",cpu()-process},{"cumulative_process_peak_rss_KiB",rss()},{"Fp",e.f.count.wire()},{"scalar_field",adjustment.count.wire()}};
                        case_log.write(row);phases.push_back(row);e.f.count={};adjustment.count={};}
                    {Phase phase(e,matrix,case_log,phases,"target_recovery_and_check");require(evaluate(e,base,m.coefficient)==R,"target decomposition equation failed");require(e.scalar(k,P)==Q,"original target scalar equation failed");phase.finish();}
                    case_log.write({{"kind","target_recovery_private"},{"coefficients",m.coefficient},{"k",std::to_string(k)},{"offset",std::to_string(offset)},{"probe",probe},{"right_examined",m.right_examined},{"public_equation_checked",true}});recovered=true;target_status="recovered_requires_independent_replay";++completed;
                }
            }catch(const std::exception& ex){target_status="failed_or_censored";case_log.write({{"kind","failure"},{"message",ex.what()}});}
            json outcome={{"instance_id",target.at("instance_id")},{"key_index",target.at("key_index")},{"status",target_status},{"native_target_equation_passed",recovered},{"target_probes",probes},{"translated_probes",translated_probes},{"target_epoch_wall_ns",wall()-target_epoch},{"target_phases",phases},{"independent_replay_status","not_run_by_collector"}};
            save(case_dir+"/summary.json",outcome);results.push_back(outcome);active=&log;log.write({{"kind","target_summary"},{"outcome",outcome}});
        }
        status=completed==input.at("targets").size()?"all_targets_recovered_requires_independent_replay":"partial_or_failed";
    }catch(const std::exception& ex){status="failed_or_censored";log.write({{"kind","failure"},{"message",ex.what()},{"setup_trials",attempts},{"rank",matrix.rank()}});}
    json summary={{"schema","volcano.ic.group-summary/v1"},{"curve_id",input.at("curve_id")},{"generator_index",input.at("generator_index")},{"status",status},{"planned_targets",input.at("targets").size()},{"attempted_targets",results.size()},{"native_completed_targets",completed},{"setup_trials",attempts},{"relations_found",found},{"rank",matrix.rank()},{"setup_phases",setup_phases},{"targets",results},{"epoch_wall_ns",wall()-epoch},{"cumulative_process_peak_rss_KiB",rss()},{"distinct_left_points",distinct_left},{"table_side_entries",sizes.side_entries},{"table_slots",sizes.slots},{"table_payload_bytes",sizes.total_bytes},{"generator_order",std::to_string(r)},{"independent_replay_status","not_run_by_collector"},{"algebraic_PDP_solver",false},{"shared_setup_charged_once",true},{"timing_class","non-isolated local diagnostic"},{"counter_definition","actual standard-residue calls; multiply and square disjoint; inverse overlaps its arithmetic; setup and target phases separate"}};
    save(dir+"/summary.json",summary);std::cout<<summary.dump()<<'\n';return completed==input.at("targets").size()?0:2;
}catch(const std::exception& ex){std::cerr<<"BATCH_IC_ERROR "<<ex.what()<<'\n';return 1;}}
