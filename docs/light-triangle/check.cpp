#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <gmpxx.h>
#ifdef NDEBUG
#error "Assertions are required"
#endif
using namespace std;
using I=__int128_t;
constexpr long A[7][7]={
 {9335657,7721576,8343305,      0,2188,   0,   0},
 {7721576,7830963, 185705,8250375,   0,1979,   0},
 {8343305, 185705,8419248,8239354, 785,   0, 980},
 {      0,8250375,8239354,8933504,   0,1118,   0},
 {   2188,      0,    785,      0,2516,3245,2072},
 {      0,   1979,      0,   1118,3245,1995, 157},
 {      0,      0,    980,      0,2072, 157, 395}
};
constexpr long Q=100000000, M=1999*(Q/1000), D=128;
long up(I a,I b){
    assert(a>=0&&b>0);
    I v=a/b+(a%b!=0);
    assert(v<4*Q);
    return long(v);
}
int key(int i){return (i&1)+3*(i>>1&1)+9*(i>>2);}
struct Bounds {
    long row=0,label=0,circle=0;
    void report()const{
        cout<<"row "<<row<<" label "<<label<<" circle "<<circle<<"\n";
        assert(max({row,label,circle})<M);
    }
};
// [lo/D,hi/D]. Strip one power of t from each light row and
// from each difference between layers before bounding denominators.
void interval(long lo,long hi,Bounds& out){
    long m[7]={},s[27]={},total=0;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        long a=A[i][j];
        assert(a>=0&&a==A[j][i]);
        total+=a*((i>=4||j>=4)?hi:D);
        m[i]+=a*(i<4&&j>=4?lo:D);
        s[13+key(j)-key(i)]+=a*(i>=4&&j>=4?lo:D);
    }
    assert(total==100000002*D+29954*hi);
    long labels[27]={},circle=0;
    for(int i=0;i<7;i++){
        assert(m[i]>0);
        long row=0,diag=0;
        I energy=0;
        for(int j=0;j<7;j++)if(A[i][j]){
            int w=13+key(j)-key(i);
            long z=up(I(Q)*total*A[i][j]*A[i][j]*D*D,I(m[i])*m[j]*s[w]);
            labels[w]+=z;row+=z;
            if(i==j)diag=z;
            energy+=I(z)*z;
        }
        out.row=max(out.row,row);
        I twice=I(2)*M*M;
        circle+=up(diag*twice,twice-energy);
    }
    out.label=max(out.label,*max_element(labels,labels+27));
    out.circle=max(out.circle,circle);
}
// Independent rational check. Directed differences are grouped by vectors, with
// the original normalization at positive t. No stripped masses here.
using R=mpq_class;
using Vec=array<int,3>;
Vec difference(int i,int j){
    Vec d{};
    for(int h=0;h<3;h++)d[h]=((j>>h)&1)-((i>>h)&1);
    return d;
}
void audit(R t,bool fillZeros=false){
    R q[7][7],m[7],total;
    map<Vec,R> s,cost;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        q[i][j]=A[i][j];
        if(fillZeros&&q[i][j]==0)q[i][j]=R(1)/(mpz_class(1)<<40);
        if(i>3||j>3)q[i][j]*=t;
        total+=q[i][j];
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        q[i][j]/=total;
        m[i]+=q[i][j];s[difference(i,j)]+=q[i][j];
    }
    R budget=R(1999)/1000,circle;
    for(int i=0;i<7;i++){
        assert(m[i]>0);
        R row,diag,e;
        for(int j=0;j<7;j++){
            auto w=difference(i,j);
            if(s[w]==0){assert(q[i][j]==0);continue;}
            R z=q[i][j]*q[i][j]/(m[i]*m[j]*s[w]);
            row+=z;cost[w]+=z;e+=z*z;
            if(i==j)diag=z;
        }
        assert(row<budget);
        R den=1-e/(2*budget*budget);
        assert(den>0);
        circle+=diag/den;
    }
    for(auto &item:cost)assert(item.second<budget);
    assert(circle<budget);
}
int main(){
    Bounds point,family;
    interval(D,D,point);
    for(int k=0;k<D;k++)interval(k,k+1,family);
    cout<<"scale "<<Q<<" budget "<<M<<"\n";
    cout<<"t=1 ";point.report();
    cout<<"family ";family.report();
    for(long k=1;k<=257;k++)audit(R(k)/257);
    audit(R(1)/(mpz_class(1)<<100));
    cout<<"258 exact rational checks passed\n";
    audit(R(1),true);
    cout<<"positive rational variant passed\n";
}
