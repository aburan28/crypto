#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_relation_openssl_main
#include "relation_openssl_check.cpp"
#undef main
#pragma GCC diagnostic pop

#include <cstring>
#include <unordered_map>

using Sparse=std::map<int,mpz_class>;
using UPoly=std::vector<mpz_class>;

void trim(UPoly& f){for(auto& n:f)n=reduce(n);while(!f.empty()&&f.back()==0)f.pop_back();}
UPoly add_poly(UPoly a,const UPoly& b){if(a.size()<b.size())a.resize(b.size());for(size_t i=0;i<b.size();++i)a[i]=reduce(a[i]+b[i]);trim(a);return a;}
UPoly mul_poly(const UPoly& a,const UPoly& b){if(a.empty()||b.empty())return {};UPoly out(a.size()+b.size()-1);for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j)out[i+j]=reduce(out[i+j]+a[i]*b[j]);trim(out);return out;}
std::pair<UPoly,UPoly> divide_poly(UPoly a,const UPoly& b){require(!b.empty(),"checker polynomial divisor");UPoly q(a.size()>=b.size()?a.size()-b.size()+1:0);mpz_class inv=inverse(b.back());while(!a.empty()&&a.size()>=b.size()){size_t shift=a.size()-b.size();mpz_class c=reduce(a.back()*inv);q[shift]=c;for(size_t i=0;i<b.size();++i)a[i+shift]=reduce(a[i+shift]-c*b[i]);trim(a);}trim(q);return {q,a};}
mpz_class eval_poly(const UPoly& f,const mpz_class& t){mpz_class out=0;for(auto i=f.rbegin();i!=f.rend();++i)out=reduce(out*t+*i);return out;}
UPoly power_poly(UPoly a,int n){UPoly out{1};for(int i=0;i<n;++i)out=mul_poly(out,a);return out;}

struct CheckLine {mpz_class x0=0,y0=0,dx=0,dy=0;bool secant=false,tangent=false;std::string key;};
struct CheckSection {CheckLine line;std::vector<int> support;Sparse row;};
UPoly restrict_check(const Polynomial& curve,const CheckLine& line){UPoly x{line.x0,line.dx},y{line.y0,line.dy},out;for(auto& t:curve){auto term=mul_poly(power_poly(x,t.x),power_poly(y,t.y));for(auto& n:term)n=reduce(n*t.c);out=add_poly(out,term);}return out;}
std::string key_nonvertical(const mpz_class& m,const mpz_class& b){return "N:"+m.get_str()+":"+b.get_str();}
std::string key_vertical(const mpz_class& x){return "V:"+x.get_str();}

struct Word192 {std::array<uint64_t,3> w{};bool operator==(const Word192& b)const{return w==b.w;}};
struct WordHash {size_t operator()(const Word192& a)const noexcept{uint64_t h=0x9e3779b97f4a7c15ULL;for(uint64_t x:a.w){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;h^=x+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);}return size_t(h);}};
Word192 words(const mpz_class& a){Word192 out;size_t count=0;mpz_export(out.w.data(),&count,-1,sizeof(uint64_t),0,0,a.get_mpz_t());require(count<=out.w.size(),"checker 192-bit field encoding");return out;}

mpz_class sparse_reduce(mpz_class n){return reduce(n,order_r);}
void sparse_clean(Sparse& row){for(auto i=row.begin();i!=row.end();){i->second=sparse_reduce(i->second);if(i->second==0)i=row.erase(i);else ++i;}}
void sparse_add(Sparse& out,const Sparse& row,const mpz_class& scale){for(auto& [j,n]:row)out[j]=sparse_reduce(out[j]+scale*n);sparse_clean(out);}
struct CheckElimination {int rank=0;size_t max_row=0,max_witness=0;std::vector<Sparse> dependencies;};
CheckElimination check_eliminate(const std::vector<Sparse>& rows){
    std::map<int,std::pair<Sparse,Sparse>> pivots;CheckElimination out;
    for(size_t i=0;i<rows.size();++i){Sparse row=rows[i],witness{{int(i),1}};bool pivoted=false;sparse_clean(row);out.max_row=std::max(out.max_row,row.size());
        while(!row.empty()){int column=row.rbegin()->first;auto p=pivots.find(column);if(p==pivots.end()){mpz_class inv=inverse(row[column],order_r);for(auto& [j,n]:row)n=sparse_reduce(n*inv);for(auto& [j,n]:witness)n=sparse_reduce(n*inv);out.max_witness=std::max(out.max_witness,witness.size());pivots.emplace(column,std::make_pair(std::move(row),std::move(witness)));pivoted=true;break;}mpz_class scale=-row[column];sparse_add(row,p->second.first,scale);sparse_add(witness,p->second.second,scale);out.max_row=std::max(out.max_row,row.size());out.max_witness=std::max(out.max_witness,witness.size());}
        if(!pivoted)out.dependencies.push_back(std::move(witness));
    }
    out.rank=int(pivots.size());for(auto& witness:out.dependencies){Sparse product;for(auto& [i,n]:witness)sparse_add(product,rows.at(size_t(i)),n);require(product.empty(),"checker dependency multiplication");}return out;
}
Sparse read_sparse_row(const Json& row,int width){Sparse out;for(auto& e:row.arr){require(e.arr.size()==2,"checker sparse entry shape");int j=e.arr[0].integer();mpz_class n(e.arr[1].scalar);require(j>=0&&j<width&&n!=0&&out.emplace(j,n).second,"checker sparse canonical");}return out;}

int main(int argc,char** argv){try{
    require(argc==4,"usage: fixed_base_checker model.json accepted-result.json producer-result.json");auto wall=std::chrono::steady_clock::now();auto cpu=std::clock();
    auto model=read_json(argv[1]),input=read_json(argv[2]),claimed=read_json(argv[3]);auto curve=read_polynomial(model.at("terms"));auto fx=derivative(curve,0),fy=derivative(curve,1);
    require(input.at("factor_base_points").integer()==9978&&claimed.at("factor_base_points").integer()==9978,"checker frozen point count");
    struct CPoint{int x;mpz_class y;};std::vector<CPoint> points;std::map<int,std::vector<int>> by_x;std::map<std::pair<mpz_class,mpz_class>,int> point_index;
    auto& encoded=input.at("pool").at("points").arr;for(size_t i=0;i<encoded.size();++i){int x=encoded[i].at("x").integer();mpz_class y(encoded[i].at("y").scalar);require(evaluate(curve,x,y)==0,"checker pool point incidence");require(point_index.emplace(std::make_pair(mpz_class(x),y),int(i)).second,"checker distinct point");points.push_back({x,y});by_x[x].push_back(int(i));}

    std::map<int,std::vector<int>> recorded;for(auto& f:input.at("pool").at("split_fibers").arr){std::vector<int> ids;for(auto& j:f.at("point_indices").arr)ids.push_back(j.integer());require(recorded.emplace(f.at("x").integer(),ids).second,"checker unique recorded fiber");}
    int vertical_complete=0;for(auto& [x,ids]:by_x){if(ids.size()!=4)continue;CheckLine line{mpz_class(x),0,0,1,false,false,key_vertical(x)};auto restriction=restrict_check(curve,line);if(restriction.size()!=5)continue;UPoly product{restriction.back()};for(int i:ids)product=mul_poly(product,UPoly{reduce(-points[size_t(i)].y),1});if(product!=restriction)continue;++vertical_complete;auto it=recorded.find(x);require(it!=recorded.end()&&it->second==ids,"checker vertical exact agreement");}
    require(vertical_complete==429&&recorded.size()==429,"checker accepted vertical recovery");

    std::vector<mpz_class> invdiff(20001);for(int d=-10000;d<=10000;++d)if(d)invdiff[size_t(d+10000)]=inverse(reduce(d));
    uint64_t pair_count=0,repeated=0;std::map<std::string,CheckLine> candidates;
    for(size_t i=0;i<points.size();++i){std::unordered_map<Word192,int,WordHash> slopes;slopes.reserve((points.size()-i)*2);for(size_t j=i+1;j<points.size();++j){int d=points[j].x-points[i].x;if(!d)continue;++pair_count;mpz_class m=reduce((points[j].y-points[i].y)*invdiff[size_t(d+10000)]);auto [it,inserted]=slopes.emplace(words(m),int(j));if(inserted)continue;++repeated;mpz_class b=reduce(points[i].y-m*points[i].x);auto key=key_nonvertical(m,b);auto [line_it,new_line]=candidates.emplace(key,CheckLine{0,b,1,m,true,false,key});if(!new_line)line_it->second.secant=true;}
        if((i+1)%1000==0)std::cerr<<"checker secant anchors "<<(i+1)<<"/"<<points.size()<<"\n";
    }
    uint64_t expected=uint64_t(points.size())*uint64_t(points.size()-1)/2;for(auto& [x,ids]:by_x){(void)x;expected-=uint64_t(ids.size())*uint64_t(ids.size()-1)/2;}require(pair_count==expected,"checker complete pair count");

    size_t before_tangents=candidates.size();for(auto& p:points){mpz_class dfx=evaluate(fx,p.x,p.y),dfy=evaluate(fy,p.x,p.y);require(dfx!=0||dfy!=0,"checker smooth tangent");CheckLine line;if(dfy!=0){mpz_class m=reduce(-dfx*inverse(dfy)),b=reduce(p.y-m*p.x);line={0,b,1,m,false,true,key_nonvertical(m,b)};}else line={mpz_class(p.x),0,0,1,false,true,key_vertical(p.x)};auto [it,inserted]=candidates.emplace(line.key,line);if(!inserted)it->second.tangent=true;}
    size_t tangent_distinct=candidates.size()-before_tangents;

    std::vector<CheckSection> sections;for(auto& [key,line]:candidates){auto restriction=restrict_check(curve,line);if(restriction.size()!=5)continue;UPoly quotient=restriction;std::vector<int> support;
        for(size_t i=0;i<points.size();++i){auto& p=points[i];mpz_class t;if(line.dx!=0){if(p.y!=reduce(line.y0+line.dy*p.x))continue;t=p.x;}else{if(p.x!=line.x0)continue;t=p.y;}UPoly factor{reduce(-t),1};while(quotient.size()>1&&eval_poly(quotient,t)==0){auto qr=divide_poly(quotient,factor);require(qr.second.empty(),"checker exact supported division");quotient=std::move(qr.first);support.push_back(int(i));}}
        if(quotient.size()!=1||support.size()!=4)continue;
        UPoly product{restriction.back()};for(int i:support){mpz_class t=line.dx!=0?mpz_class(points[size_t(i)].x):points[size_t(i)].y;product=mul_poly(product,UPoly{reduce(-t),1});}require(product==restriction,"checker complete line product");if(line.dx==0){auto old=recorded.find(points[size_t(support[0])].x);if(old!=recorded.end()&&old->second==support)continue;}sections.push_back({line,support,{}});
    }
    std::sort(sections.begin(),sections.end(),[](const CheckSection& a,const CheckSection& b){return a.line.key<b.line.key;});
    require(claimed.at("vertical_complete").integer()==vertical_complete,"checker vertical count");require(mpz_class(claimed.at("nonvertical_pairs").scalar)==pair_count,"checker pair count claim");require(mpz_class(claimed.at("repeated_slope_hits").scalar)==repeated,"checker repeat count claim");require(size_t(claimed.at("unique_secant_or_tangent_lines").integer())==candidates.size(),"checker candidate count");require(size_t(claimed.at("distinct_new_tangent_lines").integer())==tangent_distinct,"checker tangent count");require(size_t(claimed.at("new_closed_sections").integer())==sections.size(),"checker closed section count");

    std::vector<std::array<int,2>> projection;for(auto& image:input.at("images").arr)projection.push_back({image.at("projected_index").integer(),image.at("sign").integer()});auto& projected=input.at("projected_base").arr;require(projection.size()==points.size(),"checker projection size");
    OpenSSLGroup ec;std::vector<EP> base;for(auto& p:projected)base.push_back(ec.point(read_point(p)));
    auto check_sum=[&](const Sparse& row){auto sum=ec.empty();for(auto& [j,n]:row)ec.add(sum,base.at(size_t(j)),n);require(ec.zero(sum),"independent OpenSSL row sum");};
    auto& claimed_sections=claimed.at("sections").arr;require(claimed_sections.size()==sections.size(),"checker section list size");
    for(size_t k=0;k<sections.size();++k){auto& section=sections[k];auto& record=claimed_sections[k];require(record.at("key").scalar==section.line.key,"checker normalized line key");auto& ids=record.at("support").arr;require(ids.size()==section.support.size(),"checker support size");for(size_t i=0;i<ids.size();++i)require(ids[i].integer()==section.support[i],"checker exact support");for(int i:section.support){auto p=projection[size_t(i)];if(p[0]>=0)section.row[p[0]]+=p[1];}for(auto& i:input.at("pool").at("split_fibers").arr[0].at("point_indices").arr){auto p=projection[size_t(i.integer())];if(p[0]>=0)section.row[p[0]]-=p[1];}for(auto i=section.row.begin();i!=section.row.end();)if(i->second==0)i=section.row.erase(i);else ++i;require(section.row==read_sparse_row(record.at("row"),int(base.size())),"checker exact transported row");check_sum(section.row);}

    std::vector<Sparse> rows;for(auto& row:input.at("rows").arr){rows.push_back(read_sparse_row(row,int(base.size())));check_sum(rows.back());}for(auto& section:sections)rows.push_back(section.row);auto elimination=check_eliminate(rows);
    require(elimination.rank==claimed.at("combined_rank").integer(),"checker combined rank");require(elimination.dependencies.size()==size_t(claimed.at("left_nullity").integer()),"checker left nullity");require(elimination.rank-428==claimed.at("rank_gain").integer(),"checker rank gain");auto& dependencies=claimed.at("dependencies").arr;require(dependencies.size()==elimination.dependencies.size(),"checker dependency count");for(size_t i=0;i<dependencies.size();++i)require(read_sparse_row(dependencies[i],int(rows.size()))==elimination.dependencies[i],"checker dependency witness");

    int controls=0;require((17-11)==(23-17),"checker toy triple");++controls;
    must_reject([&]{require(pair_count-1==expected,"checker omitted pair");});++controls;
    must_reject([&]{auto p=points[0];++p.y;require(evaluate(curve,p.x,p.y)==0,"checker changed point");});++controls;
    must_reject([&]{auto p=points[0];auto a=evaluate(fx,p.x,p.y),b=evaluate(fy,p.x,p.y);mpz_class dx=b!=0?1:0,dy=b!=0?reduce(-a*inverse(b)+1):1;require(reduce(a*dx+b*dy)==0,"checker changed tangent");});++controls;
    must_reject([&]{auto& f=input.at("pool").at("split_fibers").arr[0];CheckLine line{mpz_class(f.at("x").integer()),0,0,1,false,false,""};auto restriction=restrict_check(curve,line);UPoly product{restriction.back()};auto& ids=f.at("point_indices").arr;for(size_t i=0;i+1<ids.size();++i)product=mul_poly(product,UPoly{reduce(-points[size_t(ids[i].integer())].y),1});require(product==restriction,"checker changed multiplicity");});++controls;
    must_reject([&]{auto row=rows[0];++row.begin()->second;check_sum(row);});++controls;
    {std::vector<Sparse> duplicate{rows[0],rows[0]};auto control=check_eliminate(duplicate);require(control.rank==1&&control.dependencies.size()==1,"checker duplicate dependency control");must_reject([&]{auto witness=control.dependencies[0];++witness.begin()->second;Sparse product;for(auto& [i,n]:witness)sparse_add(product,duplicate.at(size_t(i)),n);require(product.empty(),"checker changed dependency");});++controls;}

    auto us=std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now()-wall).count();
    std::cout<<"{\"standing\":\"producer-unverified separate geometry/OpenSSL cross-check\",\"openssl\":\""<<OpenSSL_version(OPENSSL_VERSION)<<"\",\"factor_base_points\":"<<points.size()<<",\"vertical_complete\":"<<vertical_complete
       <<",\"nonvertical_pairs\":"<<pair_count<<",\"repeated_slope_hits\":"<<repeated<<",\"candidate_lines\":"<<candidates.size()<<",\"tangent_distinct_lines\":"<<tangent_distinct<<",\"new_closed_sections\":"<<sections.size()
       <<",\"elliptic_relation_checks\":"<<rows.size()<<",\"combined_rank\":"<<elimination.rank<<",\"left_nullity\":"<<elimination.dependencies.size()<<",\"rank_gain\":"<<elimination.rank-428<<",\"dependency_products\":"<<elimination.dependencies.size()
       <<",\"corruption_controls\":"<<controls<<",\"wall_us\":"<<us<<",\"cpu_us\":"<<static_cast<long long>(1000000.0*(std::clock()-cpu)/CLOCKS_PER_SEC)<<",\"signed_independent_verdict\":false}\n";
}catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 1;}}
