#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
using namespace std;
using Z=long long;
using Wide=__int128_t;
using V=array<Z,3>;
constexpr Z B=100000; // unit for masses and multipliers

// Check both quadratic forms with outward bounds on the whole box.
// l is measured in units of 1/(2B), m in units of 1/B.
bool positive(V lo,V hi,V l,Z u,bool stay){
    Wide a[3][3];
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
        Z d=stay ? lo[i]+u+min(9*u/100,lo[i]/2) : 2*lo[i]+u;
        a[i][j]=(i==j?4*B*d:0)-l[i]*hi[j]-l[j]*hi[i];
    }
    Wide det2=a[0][0]*a[1][1]-a[0][1]*a[1][0];
    Wide det3=det2*a[2][2]+2*a[0][1]*a[0][2]*a[1][2]
        -a[0][0]*a[1][2]*a[1][2]-a[1][1]*a[0][2]*a[0][2];
    return a[0][0]>0 && det2>0 && det3>0;
}
Z leaves=0,skipped=0;
int deepest=0;
void visit(Z a,Z b,Z c,Z d,int depth){
    // a <= m_2 <= b, c <= m_3 <= d, sorted decreasingly.
    if(c>b || 2*a+c>B){++skipped;return;}
    V lo={max({B-b-d,a,B/3}),a,c};
    V hi={B-a-c,b,d};
    for(int t:{0,1}){
        V l={2*B+t*hi[0],2*B-t*a,2*B-t*c};
        Z sum=6*B+t*(lo[0]-b-d);
        Z left=0,right=2*B;
        while(right-left>1){
            Z mid=(right+left)/2;
            if(positive(lo,hi,l,mid,true))right=mid;
            else left=mid;
        }
        Z u=right,v=(500*sum-1)/1001-2*B-u;
        if(v>0 && positive(lo,hi,l,u,true) && positive(lo,hi,l,v,false)){
            assert(500*sum>1001*(2*B+u+v));
            ++leaves;
            deepest=max(deepest,depth);
            return;
        }
    }
    assert(b-a>1 || d-c>1);
    if(b-a>=d-c){
        Z h=(a+b)/2;
        visit(a,h,c,d,depth+1);
        visit(h,b,c,d,depth+1);
    }else{
        Z h=(c+d)/2;
        visit(a,b,c,h,depth+1);
        visit(a,b,h,d,depth+1);
    }
}
// Independently recompute the cube bounds at rational budgets M=h/k.
// Transition probabilities have common denominator 144*k.
void cube(Z h,Z k){
    Z x=12*(16*k-7*h),y=36*h,z=4*(10*h-16*k);
    Z den=144*k;
    Z transition[]={x,y/2,z/4,0};
    assert(x>0 && y%2==0 && z%4==0);
    Z multiplicity[27]={},line[27]={};
    int label[8][8],dist[8][8];
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){
        int w=0,r=0;
        for(int bit:{1,2,4}){
            int delta=int(bool(j&bit))-int(bool(i&bit));
            w=3*w+1+delta;
            r+=abs(delta);
        }
        label[i][j]=w;
        dist[i][j]=r;
        ++multiplicity[w];
    }
    for(int i=0;i<8;i++){
        Z mass=0,row=0,energy=0;
        for(int j=0;j<8;j++){
            int w=label[i][j];
            Z p=transition[dist[i][j]];
            Z cost=8*p/multiplicity[w];
            assert(cost*multiplicity[w]==8*p);
            mass+=p;
            line[w]+=cost;
            row+=cost;
            energy+=cost*cost;
        }
        assert(mass==den && row==144*h);
        Z residual=2*(144*h)*(8*x-144*h)+energy;
        assert(residual==384*(128*k*k+1028*h*k-571*h*h));
    }
    assert(*max_element(line,line+27)==144*h);
}
int main(){
    visit(0,B/2,0,B/3+1,0);
    cout<<"prism certified "<<leaves<<" skipped "<<skipped<<" max depth "<<deepest<<"\n";
    for(Z h=19000;h<=20000;h++)cube(h,10000);
    auto test=[](Z h){return 128*B*B+1028*h*B-571*h*h;};
    assert(test(191727)>0 && test(191728)<0);
    cout<<"1001 cube budgets checked, root in (1.91727,1.91728)\n";
}
