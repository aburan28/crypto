#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using Z=long long;
using Wide=__int128_t;
using V=array<int,3>;
using Table=vector<vector<Z>>;

// Form the two local costs directly from the integer counts. Keep
// lower and upper bounds at a common scale without floating point.
void verify(const vector<V>& v,const Table& q){
    const int n=v.size();
    const Z scale=1000000;
    vector<Z> m(n),row(n);
    map<V,Z> s,line;
    auto diff=[&](int i,int j){
        V w{};
        for(int k=0;k<3;k++)w[k]=v[j][k]-v[i][k];
        return w;
    };
    Z total=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        assert(q[i][j]>0 && q[i][j]==q[j][i]);
        m[i]+=q[i][j];
        s[diff(i,j)]+=q[i][j];
        total+=q[i][j];
    }
    Z diagonal=0,bound=0;
    for(int i=0;i<n;i++){
        Z d=0,sum2=0;
        for(int j=0;j<n;j++){
            auto w=diff(i,j);
            Wide num=Wide(scale)*total*q[i][j]*q[i][j];
            Wide den=Wide(m[i])*m[j]*s.at(w);
            assert(num<2*scale*den);
            Z lo=num/den,hi=(num+den-1)/den;
            if(i==j)d=lo;
            sum2+=lo*lo;
            row[i]+=hi;
            line[w]+=hi;
        }
        diagonal+=d;
        // Round down again after applying the circle penalty.
        Z a=8*scale*scale;
        assert(sum2<a);
        bound+=Wide(d)*a/(a-sum2);
    }
    for(Z x:row)assert(x<2*scale);
    for(auto &p:line)assert(p.second<2*scale);
    assert(bound>2*scale);
    cout<<"n="<<n<<" diagonal >= "<<diagonal<<"/"<<scale
        <<" corrected >= "<<bound<<"/"<<scale<<"\n";
}

// Check the multiplicity two and distinct target assertions on
// integral complex points for several nontrivial affine maps.
void circles(){
    int peak=0,cases=0;
    for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++){
        if(b==0 && (a==0||a==1))continue;
        map<pair<int,int>,int> counts;
        map<pair<int,int>,bool> targets;
        for(int x=-10;x<=10;x++)for(int y=-10;y<=10;y++){
            if(y==0 && (x==0||x==1))continue;
            int u=a*x-b*y+1-a,v=b*x+a*y-b;
            if(u==0&&v==0)continue;
            assert(targets.emplace(make_pair(u,v),true).second);
            int k=++counts[{x*x+y*y,u*u+v*v}];
            assert(k<=2);
            peak=max(peak,k);
            cases++;
        }
    }
    assert(peak==2);
    cout<<cases<<" affine incidences, peak "<<peak<<"\n";
}
int main(){
    circles();
    verify({{0,0,0},{1,0,0},{0,1,0},{0,0,1},{1,1,0},{1,0,1}},
    {{5000,6000,3000,3000,1,1},
     {6000,5000,1,1,3000,3000},
     {3000,1,99000,90000,70000,1},
     {3000,1,90000,99000,1,70000},
     {1,3000,70000,1,99000,90000},
     {1,3000,1,70000,90000,99000}});
    vector<V> v;
    for(int i=0;i<8;i++)v.push_back({i/4,i/2%2,i%2});
    Table q(8,vector<Z>(8,1));
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){
        int d=0;
        for(int k=0;k<3;k++)d+=v[i][k]!=v[j][k];
        if(d<=1)q[i][j]=24;
    }
    verify(v,q);
}
