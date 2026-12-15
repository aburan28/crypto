// Integer forms for a grid with free target and upper-left square.
V add(V a,const V& x,int c=1){
    for(int i=0;i<10;i++)a[i]+=c*x[i];
    return a;
}
int content(V x){
    int g=0;
    for(int i:x)g=gcd(g,i);
    return g;
}
void require(bool v){if(!v)throw logic_error("arithmetic check");}
void arithmetic(){
    Rows cells{{0,1},{0,0,1},{1,-1,-1},{0,0,0,1},{0,0,0,0,1},
               {1,0,0,-1,-1},{1,-1,0,-1},{1,0,-1,0,-1},{-1,1,1,1,1}};
    int forced=0,others=0,unique=0;
    for(int i=0;i<9;i++){
        for(int j=0;j<i;j++)require(content(add(cells[i],cells[j],-1))==1);
        for(int j=i;j<9;j++)for(int k=j;k<9;k++){
            V x=add(add(add(cells[i],cells[j]),cells[k]),V{1},-1);
            int g=content(x);
            if(!g)forced++;
            else{require(g<=4 || g==6);others++;}
        }
    }
    require(forced==6);
    V p{};iota(p.begin(),p.end(),0);
    int arrangements=0;
    do{
        if(p[0] || p[1]>p[2] || p[3]>p[6] || p[1]>p[3])continue;
        arrangements++;
        int g=0;
        V t=add(add(cells[p[0]],cells[p[1]]),cells[p[2]]);
        for(int i=0;i<3;i++)for(int step:{1,3}){
            int j=step==1?3*i:i;
            V y=add(add(cells[p[j]],cells[p[j+step]]),cells[p[j+2*step]]);
            g=gcd(g,content(add(y,t,-1)));
        }
        require(g<=1);
        unique+=g==0;
    }while(next_permutation(p.begin(),p.begin()+9));
    require(arrangements==5040 && unique==1);
    cout<<"grid forced "<<forced<<" other "<<others<<" primitive alternative systems "<<arrangements-unique<<endl;
    Rows points{{1},{0,1},{0,0,1},{-1,1,1},{1,-1,1},{1,1,-1}};
    map<V,set<V>> merges;
    map<V,array<int,3>> profiles;
    for(int i=0;i<6;i++)for(int j=i;j<6;j++)for(int k=j;k<6;k++){
        V y=add(add(points[i],points[j]),points[k]),z=y;
        for(auto& a:z)a=mod(a,5);
        merges[z].insert(y);
        profiles[z][(i==j)+(j==k)]++;
    }
    int accidents=0;
    for(auto& item:merges){
        auto v=profiles[item.first];
        if(item.second.size()>1){
            require(item.second.size()==3 && v==array<int,3>{0,2,1});
            accidents++;
        }
        if(v[1]>=3)require(item.first==V{1,1,1} && v==array<int,3>{2,3,0});
    }
    require(accidents==3);
    cout<<"six mod5 targets "<<merges.size()<<" merged classes "<<accidents<<endl;
    // One singleton template over F5: three free centers and a target.
    points={{1},{0,1},{0,0,1},{-2,0,0,1},{0,-2,0,1},{0,0,-2,1}};
    map<V,int> hits;
    for(auto x:points)for(auto y:points)if(x!=y){
        V z=add(y,x,2);
        for(auto& a:z)a=mod(a,5);
        hits[z]++;
    }
    array<int,4> hist{};
    for(auto& item:hits){require(item.second<=3);hist[item.second]++;}
    require(hist[3]==1 && hits[V{0,0,0,1}]==3);
    cout<<"singleton mod5 multiplicities "<<hist[1]<<" "<<hist[2]<<" "<<hist[3]<<endl;
}
