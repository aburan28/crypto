#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using V=array<int,7>;
using Sites=array<V,7>;
using Pattern=vector<int>;
vector<V> rel;
vector<vector<int>> action;

V normal(V a){
    for(int x:a) if(x){
        if(x<0) for(int &y:a)y=-y;
        break;
    }
    return a;
}
V sum(const Sites &s,V a){
    V w{};
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)w[j]+=a[i]*s[i][j];
    return w;
}
bool project(Sites &s,int id){
    V w=sum(s,rel[id]);
    int k=0;
    while(k<7 && !w[k])k++;
    if(k==7)return false;
    for(auto &v:s){
        int t=v[k];
        for(int j=0;j<7;j++)v[j]=w[k]*v[j]-t*w[j];
    }
    return true;
}
Pattern close(Sites s){
    Pattern a;
    for(int i=0;i<210;i++)if(sum(s,rel[i])==V{})a.push_back(i);
    return a;
}
void init(){
    map<V,int> ids;
    for(int i=0;i<7;i++)for(int j=i;j<7;j++)
    for(int k=0;k<7;k++)for(int l=k;l<7;l++){
        if(i==k||i==l||j==k||j==l||(i==j&&k==l))continue;
        V v{};
        v[i]++;v[j]++;v[k]--;v[l]--;
        ids[normal(v)]=0;
    }
    assert(ids.size()==210);
    for(auto &p:ids){p.second=rel.size();rel.push_back(p.first);}
    V perm{0,1,2,3,4,5,6};
    do{
        vector<int> a;
        for(V v:rel){
            V t{};
            for(int j=0;j<7;j++)t[perm[j]]=v[j];
            a.push_back(ids.at(normal(t)));
        }
        action.push_back(a);
    }while(next_permutation(perm.begin(),perm.end()));
}
int dot(V a,V b){
    int t=0;
    for(int i=0;i<7;i++)t+=a[i]*b[i];
    return t;
}
int bases(Pattern p){
    int n=0;
    for(int i:p)for(int j:p)if(i<j)for(int k:p)if(j<k){
        V x=rel[i],y=rel[j],z=rel[k];
        int a=dot(x,x),b=dot(y,y),c=dot(z,z);
        int d=dot(x,y),e=dot(x,z),f=dot(y,z);
        n+=a*b*c+2*d*e*f>a*f*f+b*e*e+c*d*d;
    }
    return n;
}
int counts[8]{},isolated=0,ordinary=0,cube=0;
void show(int id,Pattern p,int orbit){
    Sites s{};
    for(int i=0;i<7;i++)s[i][i]=1;
    int rank=0;
    for(int i:p)rank+=project(s,i);
    assert(rank==3 && close(s)==p);
    // Reconstruct collisions independently by sorting unordered pair sums.
    map<V,vector<V>> buckets;
    set<V> recovered,expected;
    for(int i:p)expected.insert(rel[i]);
    for(int i=0;i<7;i++)for(int j=i;j<7;j++){
        V key{},term{};
        term[i]++;term[j]++;
        for(int k=0;k<7;k++)key[k]=s[i][k]+s[j][k];
        for(V v:buckets[key]){
            for(int k=0;k<7;k++)v[k]-=term[k];
            recovered.insert(normal(v));
        }
        buckets[key].push_back(term);
    }
    assert(expected==recovered);
    map<V,int> dif;
    for(V a:s)for(V b:s)if(a!=b){
        for(int i=0;i<7;i++)a[i]-=b[i];
        dif[a]++;
        for(int i=0;i<7;i++)a[i]+=b[i];
    }
    vector<int> even;
    for(int m=0;m<128;m++){
        V v{};
        for(int i=0;i<7;i++)v[i]=(m>>i)&1;
        bool ok=true;
        for(int i:p)if(dot(v,rel[i])%2)ok=false;
        if(ok)even.push_back(m);
    }
    set<Pattern> codes;
    for(int i=0;i<7;i++){
        Pattern c;
        for(int m:even)c.push_back((m>>i)&1);
        codes.insert(c);
    }
    int blocks=2;
    for(int a:even)if(a)for(int b:even)if(b&&!(a&b)&&a+b<127){
        blocks=max(blocks,3);
        for(int c:even)if(c&&!(c&(a|b))&&a+b+c<127)blocks=4;
    }
    assert(even.size()==16 && (blocks==2)==(codes.size()==7));
    cout<<id<<" "<<orbit<<" "<<bases(p)<<" "<<codes.size()<<" "<<blocks<<" ";
    Pattern mult;
    for(auto &t:dif)if(t.first==normal(t.first))mult.push_back(t.second);
    sort(mult.rbegin(),mult.rend());
    counts[codes.size()]++;
    int top=7+2*(mult[0]+mult[1]+mult[2]);
    bool freeSite=false;
    for(int j=0;j<7;j++){
        bool used=false;
        for(int i:p)used|=rel[i][j]!=0;
        freeSite|=!used;
    }
    if(freeSite)isolated++;
    else if(top<=23)ordinary++;
    else {
        assert(id==147 && mult==Pattern({3,3,3,2,2,2,1,1,1,1,1,1}));
        Sites vertices{};
        for(int j=0;j<7;j++)for(int b=0;b<3;b++)vertices[j][b]=(j>>b)&1;
        Pattern cp=close(vertices);
        bool found=false;
        for(auto &a:action){
            Pattern r;
            for(int i:cp)r.push_back(a[i]);
            sort(r.begin(),r.end());
            found|=r==p;
        }
        assert(found);
        cube++;
    }
    for(int k:mult)cout<<k;
    for(int i:p){
        cout<<" ";
        for(int sign:{1,-1}){
            if(sign<0)cout<<"=";
            for(int j=0;j<7;j++)for(int a=0;a<sign*rel[i][j];a++)cout<<j;
        }
    }
    cout<<"\n";
}
int main(){
    init();
    Sites unit{};
    for(int i=0;i<7;i++)unit[i][i]=1;
    map<Pattern,int> reps{{{},1}};
    for(int h=1;h<=3;h++){
        set<Pattern> seen;
        map<Pattern,int> next;
        for(auto &pair:reps){
            Sites s=unit;
            for(int i:pair.first)project(s,i);
            for(int j=0;j<210;j++){
                Sites t=s;
                if(!project(t,j)||set<V>(t.begin(),t.end()).size()!=7)continue;
                Pattern p=close(t);
                if(seen.count(p))continue;
                Pattern best=p;
                int stab=0;
                for(auto &a:action){
                    Pattern r;
                    for(int i:p)r.push_back(a[i]);
                    sort(r.begin(),r.end());
                    best=min(best,r);
                    stab+=r==p;
                    seen.insert(r);
                }
                next[best]=5040/stab;
            }
        }
        reps=next;
        cout<<"rank "<<h<<" orbits "<<reps.size()<<" labeled "<<seen.size()<<"\n";
    }
    int count=0,total=0;
    for(int i=0;i<210;i++)for(int j=i+1;j<210;j++)for(int k=j+1;k<210;k++){
        Sites t=unit;
        if(project(t,i)&&project(t,j)&&project(t,k)&&set<V>(t.begin(),t.end()).size()==7)count++;
    }
    cout<<"id orbit bases codes blocks multiplicities relations\n";
    int id=0;
    for(auto &pair:reps){
        show(++id,pair.first,pair.second);
        total+=pair.second*bases(pair.first);
    }
    assert(total==count);
    cout<<"valid triples "<<count<<"\n";
    for(int i=4;i<=7;i++)cout<<i<<" codes "<<counts[i]<<" orbits\n";
    cout<<"unused site "<<isolated<<" ordinary "<<ordinary<<" punctured cube "<<cube<<"\n";
    assert(isolated==64 && ordinary==83 && cube==1);
    // Equalize the two linear bounds at Z=17/10.
    static_assert(40*10+5*17==485);
    static_assert(365*10-15*17==485*7);
}
