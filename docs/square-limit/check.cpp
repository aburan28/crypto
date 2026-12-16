#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <gmpxx.h>
#ifdef NDEBUG
#error "Assertions required"
#endif
using namespace std;
using Q=mpq_class;
Q f(long x,long y=10000){return Q(x)/y;}
Q sq(Q x){return x*x;}
using V=array<Q,5>;
const Q M=f(19200);
Q w;
Q residual(V v){
    const Q alpha=w/(1+w);
    auto [a,u,c,d,s]=v;Q b=s+3-M-a;
    Q S=M-3+a+b,A=(1-a/2+d)/4;
    Q H=1+a*a/2+u*u+2*d*d,L=b*b+sq(c-b)/2;
    Q T=1+a+u;
    Q R=(2-A/(2*f(1641))-(1-S)/(2*f(6429)))/f(22968,100000);
    auto block=[&](int n,Q trace,Q t,Q r,Q l,Q m,Q q,Q plane)->Q{
        Q den=2*alpha+(1-alpha)*t*t,g=t*t/den,p=4*alpha*t/sq(den);
        assert(2*alpha>3*(1-alpha)*sq(t));
        assert(g+p*(1-t)<1/(1+alpha));
        assert(l*l+m*m<=1);
        Q length=(l*(2*q*trace-n*q*q*S)+m*plane*R)/M;
        return 2*r*trace-r*r*(n*(1-g+p*t)-p*length);
    };
    Q a0=f(7465),b0=f(6906),u0=f(-2655),c0=f(4289),d0=f(296),T0=1+a0+u0;
    Q P=1+a0*(a-a0/2)+u0*(2*u-u0)+2*d0*(2*d-d0)+c0*(2*c-c0)/3-M*S;
    Q J=b0*(2*b-b0)+(c0-b0)*(2*(c-b)-(c0-b0))/2+T0*(2*T-T0)/4-M*S;
    Q high=block(4,T,f(4579),f(4847),f(4366),f(8996),f(10368),P);
    Q light=block(3,c,f(2842),f(1588),f(1048),f(9944),f(4003),J);
    return H+L-M+w*(high+light-M*S);
}
void lower(Q weight,Q left,Q right){
    w=weight;
    assert(sq(f(22968,100000))>=f(1641)*f(6429)/2);
    assert(2-f(3800)/(2*f(1641))-1/(2*f(6429))>0);
    Q mat[6][6];
    V v{};
    Q z=mat[5][5]=residual(v);
    for(int i=0;i<5;i++){
        v[i]=1;Q plus=residual(v);
        v[i]=-1;Q minus=residual(v);
        v[i]=0;
        mat[i][i]=(plus+minus)/2-z;
        mat[i][5]=mat[5][i]=(plus-minus)/4;
        for(int j=0;j<i;j++){
            v[i]=v[j]=1;
            mat[i][j]=mat[j][i]=(residual(v)-plus-mat[j][j]-2*mat[j][5])/2;
            v[i]=v[j]=0;
        }
    }
    // Verify all coefficients on a tensor interpolation grid.
    for(int n=0;n<243;n++){
        int t=n;
        for(auto &a:v){a=t%3-1;t/=3;}
        Q value=mat[5][5];
        for(int i=0;i<5;i++){
            value+=2*mat[i][5]*v[i];
            for(int j=0;j<5;j++)value+=mat[i][j]*v[i]*v[j];
        }
        assert(value==residual(v));
    }
    for(int k=0;k<4;k++){
        assert(mat[k][k]>0);
        for(int i=k+1;i<6;i++)for(int j=k+1;j<6;j++)
            mat[i][j]-=mat[i][k]*mat[k][j]/mat[k][k];
    }
    assert(mat[4][4]<0);
    cout<<"w="<<w<<" endpoint lower bounds in millionths";
    for(Q s:{left,right}){
        Q m=mat[4][4]*s*s+2*mat[4][5]*s+mat[5][5];
        assert(m>f(2,1000));
        Q scaled=m*1000000;
        cout<<" "<<mpz_class(scaled.get_num()/scaled.get_den());
    }
    cout<<"\n";
}
static_assert(sizeof(long)>=8);
const long W[7][7]={
    {93363965398199056,83512619506603664,77190159406581280,0,233931937,0,0},
    {83512619506603664,83901034054871568,1892386624676611,82440375143178624,82239973,106082383,0},
    {77190159406581280,1892386624676611,78074240594461776,82623126227977920,0,0,212108938},
    {0,82440375143178624,82623126227977920,89343426134399488,0,0,118564439},
    {233931937,82239973,0,0,268643222,223730105,348269601},
    {0,106082383,0,0,223730105,42793903,17216653},
    {0,0,212108938,118564439,348269601,17216653,215358484},
};
const Q budget=f(199805597,100000000);
using Matrix=array<array<Q,7>,7>;
int key(int i){return (i&1)+3*(i>>1&1)+9*(i>>2);}
void upper(){
    long total=0,m[7]={},s[27]={};
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        long a=W[i][j];assert(a>=0&&a==W[j][i]);
        total+=a;
        if(i>3||j<4)m[i]+=a;
        if(i<4||j<4)s[13+key(j)-key(i)]+=a;
    }
    Q labels[27],circle,rows;
    for(int i=0;i<7;i++){
        Q row,energy,diag;assert(m[i]>0);
        for(int j=0;j<7;j++)if(W[i][j]){
            int k=13+key(j)-key(i);assert(s[k]>0);
            Q z=Q(total)*sq(W[i][j])/m[i]/m[j]/s[k];
            row+=z;energy+=z*z;labels[k]+=z;
            if(i==j)diag=z;
        }
        rows=max(rows,row);
        assert(energy<2*sq(budget));
        circle+=diag/(1-energy/(2*sq(budget)));
    }
    cout<<"upper bounds in trillionths";
    for(Q v:{rows,*max_element(labels,labels+27),circle}){
        assert(v<budget);
        Q scaled=v*1000000000000L;
        cout<<" "<<mpz_class(scaled.get_num()/scaled.get_den())+1;
    }
    cout<<"\n";
}
// Direct vector labels for ordinary laws and the reduced problem.
using Vec=array<int,3>;
Vec delta(int i,int j){
    Vec d{};
    for(int h=0;h<3;h++)d[h]=((j>>h)&1)-((i>>h)&1);
    return d;
}
Matrix costs(Matrix a,bool reduced){
    Q total,m[7];
    map<Vec,Q> s;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        if(!reduced||(i<4&&j<4))total+=a[i][j];
        if(!reduced||i>=4||j<4)m[i]+=a[i][j];
        if(!reduced||i<4||j<4)s[delta(i,j)]+=a[i][j];
    }
    Matrix z{};
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(a[i][j]!=0){
        auto w=delta(i,j);
        assert(m[i]>0&&m[j]>0&&s[w]>0);
        z[i][j]=total*sq(a[i][j])/(m[i]*m[j]*s[w]);
    }
    return z;
}
void test(Matrix z){
    Q circle;
    map<Vec,Q> labels;
    for(int i=0;i<7;i++){
        Q row,e;
        for(int j=0;j<7;j++){
            labels[delta(i,j)]+=z[i][j];row+=z[i][j];e+=sq(z[i][j]);
        }
        assert(row<budget);
        circle+=z[i][i]/(1-e/(2*sq(budget)));
    }
    for(auto &entry:labels)assert(entry.second<budget);
    assert(circle<budget);
}
void audit(){
    Matrix law{};
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)law[i][j]=W[i][j];
    Matrix limit=costs(law,true);
    test(limit);
    for(int k=0;k<=24;k++){
        Matrix a=law;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)
            if(i>=4||j>=4)a[i][j]/=1L<<k;
        Matrix z=costs(a,false);
        test(z);
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)
            assert(abs(z[i][j]-limit[i][j])<f(1,1000000)/(1L<<k));
    }
    // Three scales with a light-light difference absent from the square.
    for(int k=2;k<=15;k++){
        Matrix a{};
        Q t=f(1,1L<<k);
        for(int i=0;i<4;i++)a[i][i]=1;
        for(int i=4;i<7;i++){
            a[i][i]=a[i-4][i]=a[i][i-4]=t;
            t/=1L<<k;
        }
        a[5][6]=a[6][5]=t*t;
        Matrix copied=a;
        for(int i=4;i<7;i++)for(int j=4;j<7;j++)copied[i-4][j-4]+=a[i][j];
        auto z=costs(a,false),r=costs(copied,true);
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)
            assert(abs(z[i][j]-r[i][j])<f(20,1L<<k));
    }
    cout<<"reduced witness, 25 lifts and 14 scale checks passed\n";
}
int main(){
    lower(f(6700),0,f(3200));
    lower(f(5900),f(3200),f(6000));
    upper();
    audit();
}
