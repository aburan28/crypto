// Exhaust binary affine rank three on seven sites without a divided pivot.
int cases=0;
void extend(Rows& a,const Rows& more,int first,const array<bool,128>& space){
    bool covered=true;
    for(int j=0;j<7;j++){
        int n=0;
        for(auto x:a)n+=x[j]!=0;
        if(n<2)covered=false;
    }
    if(covered && a.size()>=5){
        cases++;
        if(dim(a,101,false)<int(a.size())){
            for(auto x:a){for(int j=0;j<7;j++)cout<<x[j];cout<<" ";}cout<<endl;
            throw logic_error("unresolved");
        }
    }
    for(int k=first;k<int(more.size());k++){
        V x=more[k];
        if(!ok(a,x))continue;
        bool good=true;
        for(auto y:a)for(int i=0;i<7;i++)if(x[i]%2 && y[i]%2 && sizeOf(x)>1 && sizeOf(y)>1){
            int j=max_element(x.begin(),x.end())-x.begin();
            int h=max_element(y.begin(),y.end())-y.begin();
            if(!space[(1<<j)^(1<<h)])good=false;
        }
        if(good){a.push_back(x);extend(a,more,k+1,space);a.pop_back();}
    }
}
void binary(){
    s=7;
    vector<int> masks;
    for(int i=2;i<128;i++)if(__builtin_popcount(i)==1 || __builtin_popcount(i)==3)masks.push_back(i);
    for(int x:masks)for(int y:masks)if(y>x)for(int z:masks)if(z>y && (1|x|y|z)==127){
        array<bool,128> space{};
        int n=0;
        for(int m=0;m<8;m++){
            int u=(m&1?x^1:0)^(m&2?y^1:0)^(m&4?z^1:0);
            n+=!space[u];space[u]=true;
        }
        if(n!=8)continue;
        Rows a,more;
        for(int i=0;i<7;i++)if(space[1^(1<<i)])
            for(int j=0;j<7;j++){V r{};r[i]++;r[j]+=2;more.push_back(r);}
        bool valid=true;
        for(int i:masks)if(space[i^1] && __builtin_popcount(i)==3){
            V r{};for(int j=0;j<7;j++)r[j]=(i>>j)&1;
            if(i==x || i==y || i==z){valid &= ok(a,r);a.push_back(r);}
            else more.push_back(r);
        }
        if(valid)extend(a,more,0,space);
    }
    cout<<"binary covered "<<cases<<endl;
}
