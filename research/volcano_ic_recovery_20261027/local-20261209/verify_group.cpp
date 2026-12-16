// Retain the separate affine arithmetic and fresh elimination, adding a
// parser/check for explicitly recorded translations of the unchanged Q.
#define main frozen_verify_main
#include "../verify.cpp"
#undef main
int main(int argc,char** argv){try{
    check(argc==4,"usage: verify_group PUBLIC_INPUT CONFIG PRIVATE_JOURNAL");auto input=load(argv[1]),config=load(argv[2]);check(input.at("schema")=="volcano.ic.public-instance/v1","input schema");
    U p=number(input.at("p")),r=number(input.at("r"));independent::Curve curve(p,number(input.at("a")),number(input.at("b")));Elimination eliminate(r);
    auto P=point(input.at("P")),Q=point(input.at("Q"));check(!P.infinity&&!Q.infinity&&curve.on(P)&&curve.on(Q)&&curve.times(r,P).infinity&&curve.times(r,Q).infinity,"public subgroup input");
    check(input.at("factor_base").size()==12,"base width");std::array<independent::Point,12> base{};std::set<U> xs;
    for(int i=0;i<12;++i){base[i]=point(input.at("factor_base")[i]);check(!base[i].infinity&&curve.on(base[i])&&curve.times(r,base[i]).infinity&&xs.insert(base[i].x).second,"base subgroup/sign orbit");}
    bool group_config=config.at("schema")=="volcano.ic.bounded-group-config/v1";U limit=group_config?number(config.at("target_probe_limit")):1;bool blind_first=group_config&&config.at("target_first_probe")=="blind";
    check(limit>0&&limit<=8,"probe limit");U radius=number(config.at("radius"));check(radius>=1&&radius<=31,"radius");
    auto coefficient=[&](const J& v){check(v.is_array()&&v.size()==12,"coefficient width");std::array<int,12> c{};for(int i=0;i<12;++i){check(v[i].is_number_integer()&&v[i]>=-int(radius)&&v[i]<=int(radius),"coefficient bound");c[i]=v[i].get<int>();}return c;};
    auto sum=[&](const std::array<int,12>& c){independent::Point out;for(int i=0;i<12;++i)out=curve.plus(out,curve.signed_times(c[i],base[i]));return out;};
    bool identity=false,logs_claimed=false,target=false,successful_probe=false;U attempts=0,relations=0,probes=0,translated=0,last_offset=0;std::size_t rank=0;std::array<int,12> last_coefficients{};std::vector<Elimination::Row> rows;
    std::ifstream stream(argv[3]);check(bool(stream),"journal open");std::string line;
    while(std::getline(stream,line)){if(line.empty())continue;auto row=J::parse(line);std::string kind=row.at("kind");
        if(kind=="identity"){check(!identity&&row.at("input")==input&&row.at("config")==config,"mixed input/config identity");identity=true;}
        else if(kind=="setup"){
            check(identity&&!logs_claimed&&!target,"setup ordering");++attempts;check(number(row.at("trial"))==attempts&&attempts<=number(config.at("max_setup_trials")),"setup trial sequence");U t=number(row.at("t"));check(t>0&&t<r&&point(row.at("R"))==curve.times(t,P),"setup RHS");
            auto before=rank;if(row.at("found").get<bool>()){auto c=coefficient(row.at("coefficients"));check(sum(c)==curve.times(t,P),"relation equation");Elimination::Row v{};for(int i=0;i<12;++i)v[i]=eliminate.signed_value(c[i]);v[12]=t;rows.push_back(v);++relations;rank=eliminate.solve(rows).first;}
            check(number(row.at("rank"))==rank&&row.at("rank_increased").get<bool>()==(rank>before),"rank metadata");
        }else if(kind=="factor_base_logs_private"){
            check(identity&&!logs_claimed&&rank==12&&!target,"log stage ordering");auto logs=eliminate.solve(rows).second;check(row.at("logs").size()==12,"log width");for(int i=0;i<12;++i)check(number(row.at("logs")[i])==logs[i]&&curve.times(logs[i],P)==base[i],"fresh base log equation");logs_claimed=true;
        }else if(kind=="target_probe_private"){
            check(identity&&logs_claimed&&!target&&!successful_probe,"probe ordering");++probes;check(probes<=limit&&number(row.at("trial"))==probes,"probe sequence");U offset=number(row.at("offset"));check(offset<r&&((probes==1&&!blind_first)?offset==0:offset>0),"probe offset policy");
            auto R=curve.plus(Q,curve.times(offset,P));check(point(row.at("R"))==R,"target translation equation");if(offset)++translated;
            if(row.at("found").get<bool>()){last_coefficients=coefficient(row.at("coefficients"));check(sum(last_coefficients)==R,"target decomposition equation");last_offset=offset;successful_probe=true;}
        }else if(kind=="target_recovery_private"){
            check(identity&&logs_claimed&&rank==12&&!target&&successful_probe,"recovery ordering");auto c=coefficient(row.at("coefficients"));U offset=number(row.at("offset")),k=number(row.at("k"));check(c==last_coefficients&&offset==last_offset&&number(row.at("probe"))==probes,"recovery/probe binding");
            auto logs=eliminate.solve(rows).second;U raw=eliminate.dot(c,logs),expected=U((W(raw)+r-offset)%r);
            check(k<r&&k==expected&&sum(c)==curve.plus(Q,curve.times(offset,P))&&curve.times(k,P)==Q,"original target recovery equation");target=true;
        }else if(kind=="failure")throw std::runtime_error("failed/censored journal");
        else check(kind=="phase"||kind=="progress","unrecognized journal kind");
    }
    check(identity&&logs_claimed&&rank==12&&target,"incomplete recovery journal");
    std::cout<<J({{"passed",true},{"instance_id",input.at("instance_id")},{"setup_trials",attempts},{"independently_checked_relations",relations},{"independent_rank",rank},{"factor_base_logs_checked",12},{"target_equations_checked",1},{"target_probes",probes},{"translated_probes",translated},{"method","separate affine/Euclidean arithmetic and fresh Gaussian elimination, including recorded target translation"},{"timing_or_counter_validation",false},{"parameter_primality_proved_by_this_checker",false}}).dump()<<'\n';return 0;
}catch(const std::exception& ex){std::cerr<<"GROUP_REPLAY_ERROR "<<ex.what()<<'\n';return 1;}}
