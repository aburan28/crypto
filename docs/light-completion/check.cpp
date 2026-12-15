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
using V=array<Q,4>;
const Q M=f(20000);
Q w;
Q residual(V v){
    const Q alpha=w/(1+w);
    auto [a,u,d,s]=v;Q b=s+3-M-a;
    Q S=M-3+a+b,A=(1-a/2+d)/4;
    Q H=1+a*a/2+u*u+2*d*d,L=3*b*b/2;
    Q T=1+a+u;
    Q R=(2-A/(2*f(1700))-(1-S)/(2*f(6500)))/f(23506,100000);
    auto block=[&](int n,Q trace,Q t,Q r,Q l,Q m,Q q,Q plane)->Q{
        Q den=2*alpha+(1-alpha)*t*t,g=t*t/den,p=4*alpha*t/sq(den);
        assert(2*alpha>3*(1-alpha)*sq(t));
        assert(g+p*(1-t)<1/(1+alpha));
        assert(l*l+m*m<=1);
        Q length=(l*(2*q*trace-n*q*q*S)+m*plane*R)/M;
        return 2*r*trace-r*r*(n*(1-g+p*t)-p*length);
    };
    Q a0=f(7550),u0=f(-3330),d0=f(350);
    Q P=1+a0*(a-a0/2)+u0*(2*u-u0)+2*d0*(2*d-d0)-2*A-M*S;
    Q high=block(3,T,f(4000),f(5900),f(7700),f(6379),f(13100),P);
    return H+L-M+w*(high-M*S);
}
void lower(Q weight){
    w=weight;
    assert(sq(f(23506,100000))>=f(1700)*f(6500)/2);
    assert(2-f(4000)/(2*f(1700))-1/(2*f(6500))>0);
    Q mat[5][5];
    V v{};
    Q z=mat[4][4]=residual(v);
    for(int i=0;i<4;i++){
        v[i]=1;Q plus=residual(v);
        v[i]=-1;Q minus=residual(v);
        v[i]=0;
        mat[i][i]=(plus+minus)/2-z;
        mat[i][4]=mat[4][i]=(plus-minus)/4;
        for(int j=0;j<i;j++){
            v[i]=v[j]=1;
            mat[i][j]=mat[j][i]=(residual(v)-plus-mat[j][j]-2*mat[j][4])/2;
            v[i]=v[j]=0;
        }
    }
    // Verify all coefficients on a tensor interpolation grid.
    for(int n=0;n<81;n++){
        int t=n;
        for(auto &a:v){a=t%3-1;t/=3;}
        Q value=mat[4][4];
        for(int i=0;i<4;i++){
            value+=2*mat[i][4]*v[i];
            for(int j=0;j<4;j++)value+=mat[i][j]*v[i]*v[j];
        }
        assert(value==residual(v));
    }
    for(int k=0;k<4;k++){
        assert(mat[k][k]>0);
        for(int i=k+1;i<5;i++)for(int j=k+1;j<5;j++)
            mat[i][j]-=mat[i][k]*mat[k][j]/mat[k][k];
    }
    assert(mat[4][4]>f(130));
    cout<<"four positive pivots, minimum > 13/1000\n";
}
const Q budget=f(1998055961980L,1000000000000L);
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
Q test(Matrix z,Q budget){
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
    return budget-circle;
}
void audit(){
    Matrix law{};
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)law[i][j]=Q(W[i][j])/(i>=4||j>=4?10000000000000L:1L);
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)assert(law[i][j]>=0&&law[i][j]==law[j][i]);
    Matrix limit=costs(law,true);
    assert(test(limit,budget)>0);
    Q e[7],h[7],l[7],H,L;
    map<Vec,Q> mass;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        e[i]+=sq(limit[i][j])/(2*sq(budget));
        if(i>=4){L+=law[i][j];l[i]+=law[i][j];}
        else if(j<4){H+=law[i][j];h[i]+=law[i][j];}
        else mass[delta(i,j)]+=law[i][j];
    }
    for(int i=0;i<4;i++)h[i]/=H;
    for(int i=4;i<7;i++)l[i]/=L;
    Matrix changed=limit;
    Q eps=f(1,1000000000000L);
    Q cross;
    for(int i=0;i<4;i++)for(int j=4;j<7;j++){
        cross+=law[i][j];
        changed[i][j]=changed[j][i]=limit[i][j]*(1+8*eps);
    }
    changed[5][5]*=sq(1-20*eps);
    Q smaller=budget-6*eps;
    assert(test(limit,smaller)<-eps/4);
    assert(test(changed,smaller)>0);
    assert(eps*(8*cross-20*law[5][5])/L>eps/4);
    Q mu[]={185259127,202256039,208720275,138280670,82819788,0,9566067};
    for(auto &v:mu)v/=1000000000;
    Q nu[]={f(43759716,1000000000),f(86927290,1000000000)};
    Q gamma=f(227525095,1000000000);
    Q gap,circle;
    map<Vec,Q> empty;
    for(int i=0;i<7;i++){
        Q row;
        for(auto z:limit[i])row+=z;
        gap+=mu[i]*(budget-row);
        circle+=limit[i][i]/(1-e[i]);
    }
    gap+=gamma*(budget-circle);
    for(int k=0;k<2;k++){
        Q sum;
        Vec w{};w[k]=1;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)
            if(delta(i,j)==w)sum+=limit[i][j];
        gap+=nu[k]*(budget-sum);
    }
    for(int i=0;i<7;i++)for(int j=max(4,i);j<7;j++){
        Q z=limit[i][j],p=mu[i],r=limit[i][i]/sq(1-e[i]);
        auto w=delta(i,j);
        if(i!=j){p+=mu[j];r+=limit[j][j]/sq(1-e[j]);}
        if(i>=4&&abs(w[0])+abs(w[1])==1)p+=nu[abs(w[1])];
        r*=gamma/(2*sq(budget));
        if(z==0){
            assert(i<4&&mass[w]==0&&p>0);
            empty[w]+=h[i]*l[j]/p;
            continue;
        }
        Q grad=law[i][j]/(L*z*(1+(i==j)));
        if(i==j){
            Q B=p+2*r*z;
            Q C=grad-gamma/(1-e[i]);
            assert(B>0);
            gap+=z*sq(C-B)/B;
        }else{
            assert(r>0);
            gap+=sq(grad-p-2*r*z)/(4*r);
        }
    }
    for(auto [w,t]:empty)assert(t<f(6800));
    assert(gap<15*eps);
    cout<<"old circle fails by > 0.25e-12, changed completion passes at 1.998055961974\n";
    cout<<"fixed trial at 1.998055961980, score gain in (0.25,15) x 10^-12\n";
}
int main(){lower(f(5500));audit();}
