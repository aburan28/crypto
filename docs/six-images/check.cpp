#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <map>
#include <set>
#include <vector>
using namespace std;
using V=array<int,6>;
using Pattern=vector<V>;
V unit(int i){V x{};x[i]=1;return x;}
V operator-(V x,V y){for(int i=0;i<6;i++)x[i]-=y[i];return x;}
V norm(V x){return max(x,V{}-x);}
int dot(V x,V y){return inner_product(x.begin(),x.end(),y.begin(),0);}
bool in(V x,V y,V z){
 int a=dot(x,x),b=dot(x,y),c=dot(x,z),d=dot(y,y),e=dot(y,z),f=dot(z,z);
 return (a*d-b*b)*f==a*e*e+d*c*c-2*b*c*e;
}
V perm{0,1,2,3,4,5};
Pattern canonical(Pattern p){
 V a=perm;
 Pattern best=p;
 do{
    Pattern r;
    for(V x:p){
        V y;
        for(int i=0;i<6;i++)y[i]=x[a[i]];
        r.push_back(norm(y));
    }
    sort(r.begin(),r.end());
    best=min(best,r);
 }while(next_permutation(a.begin(),a.end()));
 return best;
}
map<Pattern,int> enumerate(){
 set<V> edges,rel;
 for(int i:perm)for(int j:perm)if(i!=j)edges.insert(unit(i)-unit(j));
 for(auto x:edges)for(auto y:edges){
    V r=norm(x-y);
    if(dot(r,r)==4||dot(r,r)==6)rel.insert(r);
 }
 assert(rel.size()==105);
 set<Pattern> seen;
 map<Pattern,int> ans;
 for(auto x:rel)for(auto y:rel)if(x<y){
    bool ok=true;
    for(auto v:edges)if(in(x,y,v))ok=false;
    if(!ok)continue;
    Pattern p;
    for(auto v:rel)if(in(x,y,v))p.push_back(v);
    if(seen.insert(p).second)ans[canonical(p)]++;
 }
 return ans;
}
// Recover integer affine coordinates independently by solving for two
// pivot columns. Use them to count differences without using Gram tests.
array<V,6> realize(const Pattern &p){
 V a=p[0],b=p[1];
 for(int i:perm)for(int j:perm){
    int d=a[i]*b[j]-b[i]*a[j];
    if(!d)continue;
    array<V,6> v{};
    for(int k:perm)if(k!=i&&k!=j){
        v[k][k]=d;
        v[i][k]=a[j]*b[k]-b[j]*a[k];
        v[j][k]=b[i]*a[k]-a[i]*b[k];
    }
    return v;
 }
 abort();
}
Pattern recover(const array<V,6>& v){
 map<V,vector<V>> buckets;
 for(int i:perm)for(int j:perm)if(i!=j){
    assert(v[i]!=v[j]);
    buckets[v[i]-v[j]].push_back(unit(i)-unit(j));
 }
 set<V> rel;
 for(auto &kv:buckets)for(V x:kv.second)for(V y:kv.second)
    if(x!=y)rel.insert(norm(x-y));
 return Pattern(rel.begin(),rel.end());
}
void census(){
 auto cases=enumerate();
 assert(cases.size()==14);
 int count=0,id=0;
 for(auto [p,k]:cases){
    auto v=realize(p);
    assert(recover(v)==p);
    map<V,int> freq;
    for(V x:v)for(V y:v)freq[x-y]++;
    vector<int> sizes;
    for(auto &kv:freq)sizes.push_back(kv.second);
    sort(sizes.rbegin(),sizes.rend());
    int top=accumulate(sizes.begin(),sizes.begin()+6,0);
    assert(top<=18);
    // Independent orbit size by stabilizer count.
    int stabilizer=0;
    V order=perm;
    do{
        array<V,6> w;
        for(int i:perm)w[i]=v[order[i]];
        if(recover(w)==p)stabilizer++;
    }while(next_permutation(order.begin(),order.end()));
    assert(k*stabilizer==720);
    cout<<++id<<" "<<k<<" "<<top;
    for(auto x:p){
        cout<<" ";
        for(int a:{1,-1}){
            if(a==-1)cout<<"=";
            for(int i:perm)for(int j=0;j<a*x[i];j++)cout<<i;
        }
    }
    cout<<"\n";
    count+=k;
 }
 assert(count==3315);
 cout<<"labelled "<<count<<"\n";
}
void prism(){
 // Order is (0,1), (2,4), (3,5) along the common direction.
 array<V,6> v{};
 for(int i:{1,4,5})v[i][0]=1;
 for(int i:{2,4})v[i][1]=1;
 for(int i:{3,5})v[i][2]=1;
 auto p=canonical(recover(v));
 auto censusMap=enumerate();
 assert(censusMap.at(p)==60);
 long long q[6][6]={
    {5000,6000,3000,3000,1,1},
    {6000,5000,1,1,3000,3000},
    {3000,1,99000,90000,70000,1},
    {3000,1,90000,99000,1,70000},
    {1,3000,70000,1,99000,90000},
    {1,3000,1,70000,90000,99000}
 };
 long long m[6]={},total=0;
 map<V,long long> s;
 for(int i:perm)for(int j:perm){
    assert(q[i][j]==q[j][i]&&q[i][j]>0);
    m[i]+=q[i][j];total+=q[i][j];
    s[v[j]-v[i]]+=q[i][j];
 }
 constexpr long long scale=1000000000,clones=512;
 map<V,long long> line;
 long long row[6]={};
 for(int i:perm)for(int j:perm){
    V w=v[j]-v[i];
    __int128_t num=__int128_t(scale)*total*q[i][j]*q[i][j];
    __int128_t den=__int128_t(m[i])*m[j]*s.at(w);
    assert(den>0 && num<2*scale*den);
    long long upper=(num+den-1)/den;
    row[i]+=upper;line[w]+=upper;
 }
 long long largest=*max_element(row,row+6);
 for(auto &kv:line)largest=max(largest,kv.second);
 assert(largest*clones*100<199*scale*(clones-1));
 cout<<"total "<<total<<"\n";
 cout<<"rows";
 for(auto x:row)cout<<" "<<x;
 cout<<"\nlines";
 for(auto &kv:line)cout<<" "<<kv.second;
 cout<<"\nmaximum upper bound "<<largest<<"/"<<scale<<"\n";
}
// Count the grid differences directly at the two smallest scales.
void grids(){
 for(int l:{2,3}){
    map<array<int,3>,int> differences;
    int n=l*l*l;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)
        differences[{i%l-j%l,(i/l)%l-(j/l)%l,i/(l*l)-j/(l*l)}]++;
    vector<int> counts;
    for(auto &kv:differences)counts.push_back(kv.second);
    sort(counts.rbegin(),counts.rend());
    int top=accumulate(counts.begin(),counts.begin()+n,0);
    assert(top==(l==2?34:349));
    cout<<"grid "<<l<<" top "<<top<<"/"<<n*n<<"\n";
 }
 // At a cube vertex assign probability 24/100 to staying and to
 // each neighbor, 1/100 to each of the four other vertices.
 int row=0;
 for(int j=0;j<8;j++){
    int h=j%2+(j/2)%2+j/4,weight=h<=1?24:1;
    int line=8*weight;
    assert(line<200);
    row+=line/(8>>h);
 }
 assert(row<200);
 cout<<"cube row "<<row<<"/100\n";
}
int main(){
 census();
 prism();
 grids();
}
