// After the pinned inverse-image enumerator and digest from #8376.
// Direct field inversion as a check on the torus batch. No external input.
int main(){
    V xs,nodes,table;
    for(auto a:alphabet()){
        check(a.x!=0);
        xs.push_back(a.x);
    }
    check(std::is_sorted(xs.begin(),xs.end()));
    const size_t n=14*xs.size()-6;
    U z=0;
    while(nodes.size()<n){
        V row;
        for(auto x:xs){
            U t=sub(1,mul(x,z));
            if(!t) break;
            row.push_back(inv(t));
        }
        if(row.size()==xs.size()){
            nodes.push_back(z);
            table.insert(table.end(),row.begin(),row.end());
        }
        ++z;
    }
    auto emit=[](const char *key,const V& v){
        std::cout<<key<<","<<v.size()<<","<<v.size()*8<<","<<digest(v)<<"\n";
    };
    std::cout<<"array,entries,u64_bytes,sha256_be\n";
    emit("axes",xs);emit("nodes",nodes);emit("weights",table);
    std::cout<<"skipped,"<<(z-nodes.size())<<",0,na\n";
}
