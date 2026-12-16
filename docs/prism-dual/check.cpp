#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
using namespace std;
using Z=long long;
using Wide=__int128_t;
using V=array<Z,3>;
constexpr Z B=100000;
long long countBoxes=0;
int deepest=0;

struct Test {
 V p,l;
 Z error,sum;
 // x bounds relative imbalances, with unit B. Stay uses upper endpoints.
 // Flip uses lower endpoints. Entries are scaled by 4 B squared.
 bool positive(V x,Z u,bool stay) const {
    Wide a[3][3];
    for(int i=0;i<3;i++){
        Z d;
        assert(x[i]>=0 && (stay ? x[i]<=B : x[i]<B));
        if(stay){
            Z plus=u+min(9*u/100,45*p[i]/100);
            Z minus=u+min(9*u/100,(x[i]>75000?0:11*p[i]/100));
            Z P=p[i]*(B*B-x[i]*x[i])/(B*B);
            Wide num=Wide(2)*plus*minus+P*(plus+minus);
            Wide den0=Wide(plus+minus+2*P)*B*B;
            Wide den1=den0+Wide(plus+minus)*x[i]*x[i]-2*Wide(plus-minus)*x[i]*B;
            d=p[i]+num*B*B/max(den0,den1);
        }else d=min(200*B,(2*p[i]+u)*B*B/(B*B-x[i]*x[i]));
        for(int j=0;j<3;j++)
            a[i][j]=(i==j?4*B*(d-error):0)-l[i]*p[j]-l[j]*p[i];
    }
    Wide det2=a[0][0]*a[1][1]-a[0][1]*a[1][0];
    Wide det3=det2*a[2][2]+2*a[0][1]*a[0][2]*a[1][2]
        -a[0][0]*a[1][2]*a[1][2]-a[1][1]*a[0][2]*a[0][2];
    return a[0][0]>0 && det2>0 && det3>0;
 }
 void visit(V lo,V hi,int depth=0) const {
    Z left=0,right=sum-2*B-2;
    while(right-left>1){
        Z mid=(right+left)/2;
        if(positive(hi,mid,true))right=mid;
        else left=mid;
    }
    Z u=right,v=sum-2*B-1-u;
    assert(u>0 && v>0 && u+v+2*B<sum);
    if(positive(hi,u,true)&&positive(lo,v,false)){
        ++countBoxes;
        deepest=max(deepest,depth);
        return;
    }
    int j=0;
    for(int i=1;i<3;i++)if(hi[i]-lo[i]>hi[j]-lo[j])j=i;
    if(hi[j]-lo[j]<=1){
        for(Z a:p)cerr<<a<<" ";
        for(Z a:lo)cerr<<a<<" ";
        cerr<<"failed\n";exit(1);
    }
    V mid=lo;
    mid[j]=(lo[j]+hi[j])/2;
    visit(mid,hi,depth+1);
    hi[j]=mid[j];
    visit(lo,hi,depth+1);
 }
 Test(V masses,Z t):p(masses){
    l={2*B+t*p[0]/10,2*B-t*p[1]/10,2*B-t*p[2]/10};
    error=t?100:0;
    sum=(l[0]+l[1]+l[2])/2;
 }
};
void region(V high,Z t){
    // Every permutation of the first region vertex. Include both
    // orders of the last two coordinates of the second region grid.
    V p={0,40000,60000};
    do{Test(p,0).visit({},high);}while(next_permutation(p.begin(),p.end()));
    for(Z a=0;a<=40000;a+=5000)for(Z b=0;a+b<=40000;b+=5000)
        Test({B-a-b,a,b},t).visit({},high);
}
// Independent finite checks of the conditional reduction. Start from
// asymmetric endpoint counts and reconstruct every oriented difference.
#include <cmath>
#include <map>
void reductions(){
    using V4=array<int,4>;
    for(int seed=0;seed<256;seed++){
        double q[6][6],m[6]={},p[3]={},sum=0;
        V4 w[6][6]{};
        map<V4,double> s;
        for(int i=0;i<6;i++)for(int j=i;j<6;j++){
            double x=1+((seed+7)*(i+1)*(j+11)+91*(i+j))%257;
            q[i][j]=q[j][i]=x;
            sum+=i==j?x:2*x;
        }
        for(int i=0;i<6;i++)for(int j=0;j<6;j++){
            q[i][j]/=sum;
            m[i]+=q[i][j];
            p[i/2]+=q[i][j];
            w[i][j][j/2]++;
            w[i][j][i/2]--;
            w[i][j][3]=j%2-i%2;
            s[w[i][j]]+=q[i][j];
        }
        double z[6][6],a[3]={},b[3],A=0,F=0;
        for(int i=0;i<6;i++)for(int j=0;j<6;j++)
            z[i][j]=q[i][j]*q[i][j]/(m[i]*m[j]*s.at(w[i][j]));
        for(int i=0;i<3;i++){
            int x=2*i;
            for(int k:{x,x+1})a[i]+=m[k]*sqrt(z[k][k])/p[i];
            b[i]=2*sqrt(m[x]*m[x+1]*z[x][x+1])/p[i];
            A+=p[i]*a[i];
            F+=p[i]*b[i];
        }
        for(int i=0;i<3;i++){
            double lhs=A*a[i]+F*b[i]/2;
            for(int j=0;j<3;j++)if(i!=j){
                double c=0,price=0;
                for(int x:{2*i,2*i+1})for(int y:{2*j,2*j+1}){
                    c+=q[x][y]/(p[i]*p[j]);
                    price+=m[x]*z[x][y]/p[i];
                }
                assert(c<=price+1e-12);
                lhs+=p[j]*c;
            }
            assert(abs(lhs-1)<1e-12);
        }
    }
}
int main(){
    region({75000,75000,75000},10);
    cout<<"7:1 region boxes "<<countBoxes<<" depth "<<deepest<<"\n";
    countBoxes=0;deepest=0;
    for(int i=0;i<3;i++){
        V high={25000,25000,25000};
        high[i]=B;
        region(high,4);
    }
    cout<<"free pair region boxes "<<countBoxes<<" depth "<<deepest<<"\n";
    reductions();
    cout<<"256 endpoint tables verified\n";
}
