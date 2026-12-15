#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Point=array<int,3>;
Point line(Point a,Point b){
    Point l{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
    int d=gcd(l[0],gcd(l[1],l[2]));
    assert(d);
    for(int x:l) if(x){if(x<0) d=-d;break;}
    for(int &x:l) x/=d;
    return l;
}
int dot(Point a,Point b){return inner_product(a.begin(),a.end(),b.begin(),0);}
constexpr int n=101;
using T=array<long long,n>;
int main(){
    array<Point,n> a{};
    map<Point,int> mass;
    for(int i=0;i<n;++i){
        int v=i<40?0:i%36;
        a[i]={v/6,v%6,1};
        ++mass[a[i]];
    }
    map<Point,int> weight;
    for(auto [x,m]:mass) for(auto [y,k]:mass) if(x!=y) weight[line(x,y)]=0;
    for(auto &[l,w]:weight) for(auto [p,m]:mass) if(dot(l,p)==0) w+=m;
    long long common=0,primitive=0,dominant=0,ordinary=0;
    T c{},p{};
    for(int r=2;r<n;++r) for(int i=0;i<n;++i) for(int j=0;j<n;++j) if(i!=j){
        auto x=a[i], y=a[j], z=a[(i+r*(j-i)+n*n)%n];
        int pairs=(x==y)+(y==z)+(x==z);
        int rank=pairs==3?1:pairs?2:dot(line(x,y),z)==0?2:3;
        int same=x==y && y==z;
        int prim=0;
        if(x!=y){
            auto l=line(x,y);
            int mainpart=dot(l,z)==0 && 2*mass[z]<=weight[l];
            int heavy=dot(l,z)==0 && 2*mass[z]>weight[l];
            int correction=(z==x)+(z==y);
            prim=mainpart+heavy-correction;
            if(prim){dominant+=heavy;ordinary+=mainpart;}
        }
        assert(3-rank-pairs==prim-same);
        c[r]+=same;p[r]+=prim;
        common+=same;primitive+=prim;
    }
    assert(common && dominant && ordinary);
    cout<<"labels "<<n<<" points "<<mass.size()<<" lines "<<weight.size()<<"\n";
    cout<<"common "<<common<<" primitive "<<primitive<<" dominant "<<dominant
        <<" ordinary "<<ordinary<<"\n";
    // Integer check of the vector inequality for the common-point kernel.
    // Sum squared centered counts <= N^2 times the pair count.
    long long lhs=0,paircount=0;
    for(auto [x,m]:mass) paircount+=m*m;
    for(int r=2;r<n;++r) lhs+=((n-2)*c[r]-common)*((n-2)*c[r]-common);
    long long rhs=1LL*(n-2)*(n-2)*n*n*paircount;
    assert(lhs<=rhs);
    cout<<"Fourier inequality "<<lhs<<" <= "<<rhs<<"\n";
    // Check the interaction formula on a direct sum of two line arrangements.
    for(int r=2;r<n;++r){
        int s=2+(31*r)%(n-2);
        for(int i=0;i<n;++i) for(int j=0;j<n;++j) if(i!=j){
            int k=(i+r*(j-i)+n*n)%n;
            int u=(i+s*(j-i)+n*n)%n;
            int direct=0, K=0;
            for(int h:{k,u}){
                auto x=a[i],y=a[j],z=a[h];
                int pairs=(x==y)+(x==z)+(y==z);
                int rank=pairs==3?1:pairs?2:dot(line(x,y),z)==0?2:3;
                direct+=3-rank;
                K+=(rank==2 && !pairs)-(rank==1);
            }
            int A=2*(a[i]==a[j]),B=(a[i]==a[k])+(a[i]==a[u]),C=(a[j]==a[k])+(a[j]==a[u]);
            assert(direct*direct-A*A-B*B-C*C==K*(direct+A+B+C)+2*(A*B+A*C+B*C));
        }
    }
    cout<<"two-channel identities "<<(n-2)*n*(n-1)<<"\n";
}
