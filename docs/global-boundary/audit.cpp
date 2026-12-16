#include <array>
#include <map>
#include <cassert>
#include <iostream>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using Q=mpq_class;
Q sq(Q a){return a*a;}
Q f(long a,long b){return Q(a)/b;}
using Matrix=array<array<Q,7>,7>;
const long W[7][7]={
    {9336396409683074,8351261642320637,7719016048479312,0,2327639482394743,0,0,},
    {8351261642320637,8390103168850677,189238641787697,8244037555679448,818293441028488,1055527447201954,0,},
    {7719016048479312,189238641787697,7807424280291837,8262312769156710,0,0,2110498949952259,},
    {0,8244037555679448,8262312769156710,8934342826323584,0,0,1179724449423087,},
    {2327639482394743,818293441028488,0,0,2673019186169649,2226130615879310,3465307156681490,},
    {0,1055527447201954,0,0,2226130615879310,425802544353352,171306935103790,},
    {0,0,2110498949952259,1179724449423087,3465307156681490,171306935103790,2142831898496246,},
};
using Vec=array<int,3>;
Vec delta(int i,int j){
    Vec d{};
    for(int h=0;h<3;h++)d[h]=((j>>h)&1)-((i>>h)&1);
    return d;
}
// Reconstruct by actual three-bit differences rather than the LP slots.
int main(){
    Q M=f(1998055961975L,1000000000000L);
    Q H,L,m[7],e[7];
    Matrix a{},z{};
    map<Vec,Q> D,cost;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        assert(W[i][j]==W[j][i]&&W[i][j]>=0);
        if(i<4&&j<4)H+=W[i][j];
        if(i>=4)L+=W[i][j];
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        a[i][j]=Q(W[i][j])/(i<4&&j<4?H:L);
        if(i>=4||j<4)m[i]+=a[i][j];
        if(i<4||j<4)D[delta(i,j)]+=a[i][j];
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(a[i][j]>0){
        z[i][j]=sq(a[i][j])/(m[i]*m[j]*D.at(delta(i,j)));
        e[i]+=sq(z[i][j])/(2*sq(M));
    }
    Q circle;
    for(int i=0;i<7;i++){
        assert(m[i]>0&&e[i]<=f(1,2));
        Q row;
        for(int j=0;j<7;j++){
            row+=z[i][j];
            cost[delta(i,j)]+=z[i][j];
        }
        assert(row<M);
        circle+=z[i][i]/(1-e[i]);
    }
    for(auto &entry:cost)assert(entry.second<M);
    assert(circle<M);
    cout<<"ordered rational upper witness verified\n";

    // The inherited light bounds imply the initial clipped triangle.
    assert(f(3,53)/3>sq(f(1,8)));
    assert(f(1,126)/3>sq(f(3,64)));
    // Exact corner bounds for the surviving normalized heavy masses.
    for(Q p:{f(1,4),f(3,4)})for(Q t:{sq(f(5,8)),Q(1)})
        for(Q w:{f(1,4),Q(1)}){
            Q n[]={p,p*t,1-p,(1-p)*t*w};
            Q sum=n[0]+n[1]+n[2]+n[3];
            for(auto a:n)assert(a>f(18,1000)*sum&&a<f(65,100)*sum);
        }
    // With each root share <=.631 the squared norm is bounded
    // by concentrating .631 and .369 on two entries.
    Q top=sq(f(631,1000))+sq(f(369,1000));
    assert(sq(f(5,64))>f(11,1000)*top);
    assert(sq(f(209,1000))>f(81,1000)*top);
    assert(sq(f(389,2000))>f(70,1000)*top);
    cout<<"rational mass bounds verified\n";
}
