#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <numeric>
#include <map>
using namespace std;
using V=array<int,9>;
using Rows=vector<V>;
int s,p,b;
Rows pool;
int tested,covered,depend,six;
bool relabel(Rows rows){
    Rows model{{2,1},{1,0,1,1},{1,0,0,0,1,1},{0,1,1,0,1},{0,0,2,0,0,1},{0,0,0,1,2}};
    sort(model.begin(),model.end());
    V perm{};iota(perm.begin(),perm.end(),0);
    do{
        Rows moved=rows;
        for(auto& x:moved){
            V y=x;
            for(int j=0;j<6;j++)x[j]=y[perm[j]];
        }
        sort(moved.begin(),moved.end());
        if(moved==model)return true;
    }while(next_permutation(perm.begin(),perm.begin()+6));
    return false;
}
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
        if(dim(a,2,true)>3){
            if(!relabel(a))throw logic_error("unknown list");
            continue;
        }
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
// Formal old double sums on two singletons-only targets and two
// pair targets sharing a pair. Binary offsets are a separate coordinate.
using Form=array<int,20>;
Form unit(int j){Form a{};a[j]=1;return a;}
Form add(Form a,Form b,int n=1){
    for(int j=0;j<20;j++)a[j]+=b[j]*n;
    a[19]&=1;
    return a;
}
void old(){
    vector<Form> points,targets;
    map<Form,int> doubles,abc;
    for(int j=0;j<4;j++){
        auto t=unit(j);targets.push_back(t);
        if(j<2){
            for(int h=0;h<3;h++){
                auto x=unit(4+3*j+h);
                points.push_back(x);
                points.push_back(add(t,x,-2));
            }
        }else{
            auto a=unit(10),x=unit(11+j);
            if(j==2){points.push_back(a);points.push_back(add(a,unit(19)));}
            points.push_back(add(t,a,-2));
            points.push_back(x);points.push_back(add(t,x,-2));
        }
    }
    for(auto x:points)for(auto y:points)if(x!=y)doubles[add(y,x,2)]++;
    for(int i=0;i<int(points.size());i++)for(int j=0;j<i;j++)for(int h=0;h<j;h++)
        abc[add(add(points[i],points[j]),points[h])]++;
    int n=0;
    for(auto item:doubles)if(item.second>=3)n++;
    if(n!=4)throw logic_error("extra target");
    for(auto t:targets)if(doubles[t]!=3 || abc[t])throw logic_error("wrong profile");
    cout<<"formal sites "<<points.size()<<" triple-double targets "<<n<<endl;
}
int main(){
    s=6;p=3;b=4;
    for(int i=0;i<s;i++)for(int j=i;j<s;j++)for(int k=j;k<s;k++){
        V x{};x[i]++;x[j]++;x[k]++;
        if(sizeOf(x)<3)pool.push_back(x);
    }
    Rows a{V{2,1}};
    visit(a,2);
    cout<<"histories "<<tested<<" covered "<<covered<<" candidates "<<depend
        <<" six "<<six<<" forced collision "<<depend-six<<endl;
    old();
}
