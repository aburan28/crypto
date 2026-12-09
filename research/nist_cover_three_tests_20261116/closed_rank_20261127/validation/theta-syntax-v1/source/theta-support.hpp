#pragma once
namespace theta_test {
using AP=audit::Point;
using Word=shifted::Word;
using Found=shifted::Found;
AP named_multiply(const AP& p,const SCBig& scalar,const audit::SSL& ssl) {
    auto source=ssl.make(p),out=ssl.make({});auto n=audit::bn(scalar);
    require(EC_POINT_mul(ssl.group.get(),out.get(),nullptr,source.get(),n.get(),ssl.context.get())==1,"theta named multiplication");
    const auto expected=norm_test::multiply(p,scalar);
    require(ssl.encode(out.get())==audit::key(expected),"theta scalar matches GMP");return expected;
}
SCRow weighted(const Word& labels,const SCRow& h,const std::vector<AP>& base,const AP& target,const audit::SSL& ssl) {
    require(std::is_sorted(labels.begin(),labels.end())&&h.size()==base.size(),"theta sorted labels and width");
    SCRow word(base.size());AP sum;
    for(int id:labels) {
        require(id>=0&&size_t(id)<=2*std::min(size_t(225),base.size()),"theta old signed label");
        if(id){word[size_t((id-1)/2)]+=id%2?1:-1;sum=audit::plus(sum,shifted::symbol(id,base));}
    }
    require(sum==target&&shifted::named_sum(word,base,target,ssl),"theta word target in both groups");
    SCRow row(h.size());for(size_t i=0;i<row.size();++i)row[i]=2*word[i]-3*h[i];
    require(norm_test::row_sum(row,base).zero&&ec_ssl_zero(ec_sparse(row),base,ssl),"theta weighted row in both groups");
    for(size_t i=225;i<row.size();++i)require(row[i]==0,"theta row has no auxiliary support");
    return row;
}
void keep(Found& out,const Word& word,const SCRow& h,const std::vector<AP>& base,const AP& target,const audit::SSL& ssl) {
    auto row=ec_sparse(weighted(word,h,base,target,ssl));shifted::Witness witness{word,1};
    if(!row.empty()&&row.begin()->second<0){row=norm_test::opposite(row);witness.sign=-1;}
    const auto [at,inserted]=out.emplace(row,witness);
    if(!inserted&&word<at->second.labels)at->second=witness;
    require(out.size()<=4096,"theta weighted row cap; completeness rejected");
}
Found convert(const Found& words,const SCRow& h,const std::vector<AP>& base,const AP& target,const audit::SSL& ssl) {
    Found out;
    for(const auto& [row,witness]:words) {
        auto reconstructed=shifted::coefficients(witness.labels,{});
        require(witness.sign==1||witness.sign==-1,"theta collector witness sign");
        if(witness.sign<0)reconstructed=norm_test::opposite(reconstructed);
        require(row==reconstructed,"theta collector coefficients bound");
        keep(out,witness.labels,h,base,target,ssl);
    }return out;
}
Found reuse(const Found& old,const ECSparse& reference,int sign,const SCRow& h,const std::vector<AP>& base,const AP& old_target,const audit::SSL& ssl) {
    require(sign==1||sign==-1,"theta reuse orientation");
    shifted::verify(old,reference,base,old_target);
    if(!old.empty())require(old.count(ECSparse{})==1,"theta nonempty reuse needs formal-reference witness");
    Found out;const auto target=sign==1?old_target:audit::negative(old_target);
    for(const auto& [row,witness]:old) {
        (void)row;auto labels=witness.labels;
        if(sign<0){for(auto& id:labels)if(id)id=id%2?id+1:id-1;std::sort(labels.begin(),labels.end());}
        keep(out,labels,h,base,target,ssl);
    }return out;
}
SCMat dense_rows(const Found& rows,size_t width) {
    SCMat out;for(const auto& entry:rows)out.push_back(norm_test::dense(entry.first,width));return out;
}
void same_span(const Found& a,const Found& b,size_t width) {
    auto first=dense_rows(a,width),second=dense_rows(b,width),joint=first;
    joint.insert(joint.end(),second.begin(),second.end());
    require(sc_rank(first)==sc_rank(second)&&sc_rank(first)==sc_rank(joint),"theta reused span equals exhaustive span");
}
void controls() {
    shifted::controls();audit::SSL ssl;
    auto generator=EC_GROUP_get0_generator(ssl.group.get());audit::BN x(BN_new()),y(BN_new());
    require(EC_POINT_get_affine_coordinates(ssl.group.get(),generator,x.get(),y.get(),ssl.context.get())==1,"theta fixture generator");
    auto integer=[](const audit::BN& n){char* value=BN_bn2dec(n.get());require(value,"theta fixture coordinate");audit::Big out(value);OPENSSL_free(value);return out;};
    const AP g{false,integer(x),integer(y)};const std::vector<AP> base{g,norm_test::multiply(g,2),norm_test::multiply(g,3)};
    const SCRow h{0,2,0};const auto target=norm_test::multiply(g,6);
    auto table=shifted::enumerate(base,base[2]);shifted::Counts a,b;
    const auto words=shifted::grouped(table,{},a),checked=shifted::merged(table,{},b);
    require(words==checked,"theta fixture both joins agree");
    const auto first=convert(words,h,base,target,ssl);Found brute;Word word{};
    std::function<void(size_t,int,AP)> visit=[&](size_t slot,int minimum,AP sum) {
        if(slot==6){if(sum==target)keep(brute,word,h,base,target,ssl);return;}
        for(int id=minimum;id<7;++id){word[slot]=id;visit(slot+1,id,audit::plus(sum,shifted::symbol(id,base)));}
    };
    visit(0,0,{});require(first==brute&&!first.empty()&&sc_rank(dense_rows(first,3))==2,"theta fixture exhaustive words and rank2");
    const ECSparse reference{{0,6}};shifted::Counts c;
    const auto old=shifted::grouped(table,reference,c);
    same_span(reuse(old,reference,1,h,base,target,ssl),brute,3);
    auto minus_h=h;for(auto& value:minus_h)value=-value;
    same_span(reuse(old,reference,-1,minus_h,base,target,ssl),brute,3);
    auto missing=old;missing.erase(ECSparse{});
    norm_test::rejects_norm([&]{(void)reuse(missing,reference,1,h,base,target,ssl);});
    auto omitted=first;omitted.erase(omitted.begin());
    norm_test::rejects_norm([&]{require(omitted==brute,"theta omitted weighted row");});
    const auto labels=first.begin()->second.labels;SCRow word_row(3);
    for(int id:labels)if(id)word_row[size_t((id-1)/2)]+=id%2?1:-1;
    auto wrong_weight=word_row,wrong_reference=word_row;
    for(size_t i=0;i<3;++i){wrong_weight[i]=3*word_row[i]-3*h[i];wrong_reference[i]=2*word_row[i]-2*h[i];}
    for(const auto& bad:{wrong_weight,wrong_reference})require(!norm_test::row_sum(bad,base).zero&&!shifted::named_sum(bad,base,{},ssl),"theta changed weight rejected by both groups");
    auto bad_labels=labels;bad_labels[0]=bad_labels[0]==0?1:0;std::sort(bad_labels.begin(),bad_labels.end());
    norm_test::rejects_norm([&]{(void)weighted(bad_labels,h,base,target,ssl);});
    auto numerical=dense_rows(first,3);numerical.push_back(SCRow{1,0,0});
    require(sc_rank(numerical)==3&&!norm_test::row_sum(numerical.back(),base).zero&&!shifted::named_sum(numerical.back(),base,{},ssl),"theta isolated numerical rank3 fixture fails groups");
}
}
