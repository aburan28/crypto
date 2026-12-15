#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <map>
using namespace std;
using V=array<int,9>;
using Rows=vector<V>;
int s,p,b;
Rows pool;
int tested,covered,depend,six;
int sizeOf(V a){return *max_element(a.begin(),a.end());}
bool ok(const Rows& a,V x){
    for(auto y:a){
        int n=0;
        for(int j=0;j<s;j++)n+=min(x[j],y[j]);
        if(n>1)return false;
    }
    return true;
}
int dim(Rows a,int mod,bool affine){
    if(affine){
        for(int i=1;i<int(a.size());i++)for(int j=0;j<s;j++)a[i][j]-=a[0][j];
        a.erase(a.begin());
    }
    for(auto& x:a)for(int& t:x)t%=mod;
    int r=0;
    for(int j=0;j<s;j++){
        int i=r;
        while(i<int(a.size()) && !a[i][j])i++;
        if(i==int(a.size()))continue;
        swap(a[r],a[i]);
        for(i=r+1;i<int(a.size());i++){
            int d=a[i][j];
            for(int h=j;h<s;h++)a[i][h]=(a[i][h]*a[r][j]-d*a[r][h])%mod;
        }
        r++;
    }
    return r;
}
void test(Rows a){
    tested++;
    if(dim(a,p,true)!=b-1)return;
    Rows extra;
    for(auto x:pool)if(ok(a,x)){
        a.push_back(x);
        if(dim(a,p,true)==b-1)extra.push_back(x);
        a.pop_back();
    }
    if(extra.size()>12)throw logic_error("too many extensions");
    for(int m=1;m<(1<<extra.size());m++){
        a.resize(b);
        bool valid=true;
        for(int i=0;i<int(extra.size());i++)if(m>>i&1){
            valid &= ok(a,extra[i]);a.push_back(extra[i]);
        }
        for(int j=0;j<s;j++){
            int n=0;
            for(auto x:a)n+=x[j]!=0;
            if(n<2)valid=false;
        }
        if(!valid)continue;
        covered++;
        if(dim(a,101,false)==int(a.size()))continue;
        depend++;
        if(dim(a,2,true)>3 && s==6)continue;
        if(s!=6 || a.size()!=5)throw logic_error("unexpected dependence");
        V centers{},odds{};
        for(auto x:a)if(sizeOf(x)==2)
            for(int j=0;j<s;j++){
                centers[j]+=x[j]==2;
                odds[j]+=x[j]==1;
            }
        for(int j=0;j<s;j++)if(centers[j]+odds[j]!=1)throw logic_error("roles");
        for(V x:{centers,odds})if(count(a.begin(),a.end(),x)!=1)throw logic_error("missing row");
        six++;
    }
}
void visit(Rows& a,int used){
    if(int(a.size())==b){if(used==s)test(a);return;}
    if(used+2*(b-int(a.size()))<s)return;
    for(auto x:pool){
        int n=used;
        bool touches=false,gap=false;
        for(int i=0;i<s;i++)if(x[i]){
            if(i<used)touches=true;
            else if(i==n)n++;
            else gap=true;
        }
        if(gap || !touches || !ok(a,x))continue;
        a.push_back(x);visit(a,n);a.pop_back();
    }
}
void run(int sites,int mod){
    s=sites;p=mod;b=s==9?5:4;
    tested=covered=depend=six=0;
    pool.clear();
    for(int i=0;i<s;i++)for(int j=i;j<s;j++)for(int h=j;h<s;h++){
        V x{};x[i]++;x[j]++;x[h]++;
        if(sizeOf(x)==1 || (s!=7 && sizeOf(x)==2))pool.push_back(x);
    }
    Rows a{V{2,1}};
    visit(a,2);
    cout<<s<<" "<<p<<" "<<tested<<" "<<covered<<" "<<depend<<" "<<six<<endl;
}
#include "binary.inc"
void oldTargets(){
    // Integer coefficient triples in the three free centers.
    using Form=array<int,3>;
    vector<Form> points;
    for(int i=0;i<3;i++){
        Form x{};
        x[i]=1;
        points.push_back(x);
    }
    for(int i=0;i<3;i++){
        Form x{1,1,1};
        x[i]=-1;
        points.push_back(x);
    }
    map<Form,Form> counts;
    for(int i=0;i<6;i++)for(int j=i;j<6;j++)for(int k=j;k<6;k++){
        Form t{};
        for(int a=0;a<3;a++)t[a]=points[i][a]+points[j][a]+points[k][a];
        counts[t][(i==j)+(j==k)]++;
    }
    int triples=0;
    for(auto entry:counts)if(entry.second[1]>=3){
        triples++;
        if(entry.first!=Form{1,1,1} || entry.second!=Form{2,3,0})throw logic_error("old profile");
    }
    if(triples!=1)throw logic_error("old targets");
    cout<<"six-site formal targets "<<counts.size()<<" with three doubles "<<triples<<endl;
}
int main(){
    cout<<"sites p histories covered dependent_candidates six_pattern"<<endl;
    run(6,3);
    for(int q:{3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67})run(7,q);
    run(9,3);
    binary();
    oldTargets();
}
