#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <set>
#include <map>
#include <vector>
#include <stdexcept>
using namespace std;
using V=array<int,10>;
using Rows=vector<V>;
int s,b;
Rows pool;
set<vector<int>> seen;
vector<int> expected;
long bases,covered,dependent;
int type(V x){return *max_element(x.begin(),x.begin()+s);}
bool ok(const Rows& a,V x){
    for(auto y:a){
        int n=0;
        for(int j=0;j<s;j++)n+=min(x[j],y[j]);
        if(n>1)return false;
    }
    return true;
}
// Sort site columns after each permutation of the rows.
vector<int> key(const Rows& a){
    vector<int> p(a.size()),best;
    iota(p.begin(),p.end(),0);
    do{
        vector<int> t(s);
        for(int j:p)for(int k=0;k<s;k++)t[k]=4*t[k]+a[j][k];
        sort(t.begin(),t.end());
        if(best.empty() || t<best)best=t;
    }while(next_permutation(p.begin(),p.end()));
    return best;
}
int mod(int a,int n){return (a%n+n)%n;}
struct Span{
    int n,r=0;
    V piv[10]{};
    explicit Span(int m):n(m){}
    V col{};
    V reduce(V x)const{
        for(int i=0;i<r;i++){
            int z=mod(x[col[i]],n);
            for(int j=0;j<=s;j++)x[j]=mod(x[j]-z*piv[i][j],n);
        }
        return x;
    }
    void insert(V x){
        x=reduce(x);
        for(int i=0;i<=s;i++){
            int z=mod(x[i],n);
            if(!z || (n==8 && z%2==0))continue;
            int q=1;
            while(q*z%n!=1)q++;
            for(int j=0;j<=s;j++)piv[r][j]=mod(x[j]*q,n);
            col[r++]=i;return;
        }
    }
    bool contains(V x)const{
        x=reduce(x);
        for(int j=0;j<=s;j++)if(mod(x[j],n))return false;
        return true;
    }
};
void report(Rows& a,int n){
    for(int j=0;j<s;j++){
        int cnt=0;
        for(auto x:a)cnt+=x[j]!=0;
        if(cnt<2)return;
    }
    covered++;
    Span f(101);
    for(auto x:a)f.insert(x);
    if(f.r==int(a.size()))return;
    dependent++;
    if(int(a.size())!=b+1 || key(a)!=expected)
        throw logic_error("unclassified circuit at modulus "+to_string(n));
}
void extend(Rows& a,const Rows& extra,int first,int n){
    for(int j=first;j<int(extra.size());j++)if(ok(a,extra[j])){
        a.push_back(extra[j]);
        report(a,n);extend(a,extra,j+1,n);
        a.pop_back();
    }
}
void test(Rows a,bool binary){
    if(!seen.insert(key(a)).second)return;
    bases++;
    Rows candidates;
    for(auto x:pool)if(ok(a,x))candidates.push_back(x);
    // The loop at modulus eight runs once. Odd moduli include a prime above 1000.
    for(int p=binary?8:5;p<=(binary?8:1009);p+=binary?1:2){
        if(!binary){
            bool prime=true;
            for(int d=3;d*d<=p;d+=2)if(p%d==0)prime=false;
            if(!prime)continue;
        }
        Span f(p);
        for(auto x:a)f.insert(x);
        if(f.r<b)continue;
        Rows extra;
        for(auto x:candidates)if(f.contains(x))extra.push_back(x);
        extend(a,extra,0,p);
    }
}
void grow(Rows& a,int used,bool binary,int singles){
    if(int(a.size())==b){
        if(used!=s)return;
        if(binary && singles){
            Rows t=a;
            for(int i=0;i<s;i++){
                t[singles-1][i]+=2;
                V x=t[singles-1];
                t.erase(t.begin()+singles-1);
                if(ok(t,x)){
                    t.push_back(x);grow(t,used,true,singles-1);t.pop_back();
                }
                t=a;
            }
        }else test(a,binary);
        return;
    }
    if(used+(binary?3:2)*(b-int(a.size()))<s)return;
    for(auto x:pool){
        if(binary && type(x)!=1)continue;
        int u=used;
        bool touch=false,skip=false;
        for(int i=0;i<s;i++)if(x[i]){
            if(i<used)touch=true;
            else if(i==u)u++;
            else skip=true;
        }
        if(skip || (!touch && !binary) || !ok(a,x))continue;
        a.push_back(x);grow(a,u,binary,singles);a.pop_back();
    }
}
void run(bool binary){
    seen.clear();bases=covered=dependent=0;
    if(s==6)expected=key({{2,0,0,1},{0,2,0,0,1},{0,0,2,0,0,1},{1,1,1},{0,0,0,1,1,1}});
    else expected=key({{1,1,1},{0,0,0,1,1,1},{0,0,0,0,0,0,1,1,1},
                       {1,0,0,1,0,0,1},{0,1,0,0,1,0,0,1},{0,0,1,0,0,1,0,0,1}});
    if(binary){
        for(int t=0;t<=b;t++){
            Rows a(t);
            for(int i=0;i<t;i++)a[i][i]=a[i][s]=1;
            grow(a,t,true,t);
        }
    }else{
        for(auto x:Rows{{3},{2,1},{1,1,1}}){
            int u=type(x);x[s]=1;
            Rows a{x};grow(a,4-u,false,0);
        }
    }
    if(!dependent)throw logic_error("positive control");
    cout<<s<<" "<<(binary?"mod8":"odd")<<" bases "<<bases<<" covered "<<covered<<" dep "<<dependent<<endl;
}
#include "forms.inc"
int main(){
    arithmetic();
    for(int sites:{6,9}){s=sites;
        b=s==6?4:5;
        pool.clear();
        for(int i=0;i<s;i++)for(int j=i;j<s;j++)for(int k=j;k<s;k++){
            V x{};x[i]++;x[j]++;x[k]++;x[s]=1;pool.push_back(x);
        }
        run(false);run(true);
    }
}
