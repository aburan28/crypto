#include <limits>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <cassert>
using namespace std;
constexpr int N=30;
double primal[N];
struct LP {
 double tab[400][N+1]{};
 int basic[400]{},non[N]{},n=0;
 // The simplex only proposes multipliers. Recheck against the original rows.
 bool certify(double *dual) const {
    constexpr long long unit=1000000000;
    __int128_t col[N+1]={};
    for(int i=0;i<n;i++){
        if(!isfinite(dual[i]) || abs(dual[i])>10000)return false;
        long long w=max(0LL,llround(unit*dual[i]));
        if(!w)continue;
        for(int j=0;j<=N;j++){
            double x=tab[i][j];
            if(x==0)continue;
            assert(isfinite(x) && abs(x)<100);
            long long lower=llround(unit*x)+(j==N?2:-2);
            col[j]+=__int128_t(w)*lower;
        }
    }
    // Every non-objective variable lies in [0,2].
    for(int j=1;j<N;j++)if(col[j]<0)col[N]-=2*col[j];
    return col[0]>col[N];
 }
 double *add(double b=0){
    fill(tab[n],tab[n]+N+1,0.);basic[n]=N+n;
    tab[n][N]=b;
    return tab[n++];
 }
 double solve(double *dual){
    double obj[N+1]={}; obj[0]=-1;
    for(int i=0;i<N;i++)non[i]=i;
    for(int step=0;step<500;step++){
        int j=min_element(obj,obj+N)-obj;
        if(obj[j]>-1e-9){
            fill(primal,primal+N,0.); for(int l=0;l<n;l++)if(basic[l]<N)primal[basic[l]]=tab[l][N];
            for(int i=0;i<N;i++)if(non[i]>=N)dual[non[i]-N]=obj[i];
            return obj[N];
        }
        int k=-1;
        for(int i=0;i<n;i++)if(tab[i][j]>1e-9 && (k<0||tab[i][N]/tab[i][j]<tab[k][N]/tab[k][j]))k=i;
        if(k<0)return 100;
        double v=tab[k][j];tab[k][j]=1;
        for(double &z:tab[k])z/=v;
        for(int i=-1;i<n;i++)if(i!=k){
            auto p=i<0?obj:tab[i];
            double t=p[j];if(t==0)continue;
            p[j]=0;for(int a=0;a<=N;a++)p[a]-=t*tab[k][a];
        }
        swap(basic[k],non[j]);
    }
    return 100;
 }
};
// Columns 1..15 are diagonal products, 16..25 are edge costs.
// Columns 26 and 27 hold the cross terms from repeated labels.
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(9-i)/2+j;}
int Z(int i,int j){if(i>j)swap(i,j);return 15+i*(7-i)/2+j;}
using V=array<double,5>;
struct Model {
 V m{},g{},sc{1,1,1,1,1};
 int special=-1; double factor=1;
 int pairs[2][2]{},np;
 Model(int type,double a,double b,double c,double e){
    double u=a*a;
    if(type<3){
        m={e,e*u,e*u*b,e*u*b*c*c,1-e};
        g={e*u*a*b*c,e*a*b*c,e*a*c,e*a,0};sc[3]=c;
        np=0;
        for(int i=1;i<=3;i++)if(i!=type+1){
            int j=i==1?2:1;
            pairs[np][0]=Z(0,i);pairs[np++][1]=Z(j,6-j-i);
        }
    }else{
        m={e,e*u,e*u*c*c,(1-e)*b,(1-e)*(1-b)};
        int i=type-3;
        g={e*u*c,e*c,e,0,0};sc[2]=c;
        // cross coefficient m_middle sqrt(m_left m_right) / m_i
        if(i==1)for(auto &v:g)v*=a;
        if(i==2)for(auto &v:g)v*=a*c;
        g[i]*=2;
        np=1;pairs[0][0]=Z(i,(i+1)%3);pairs[0][1]=Z(i,(i+2)%3);
    }
    double sum=0;for(double v:m)sum+=v;
    for(auto &v:m)v/=sum;
    for(auto &v:g)v/=sum;
 }
 double run(double *dual){
    LP lp;
    for(int i=0;i<5;i++){
        auto p=lp.add();p[0]=sc[i]*(i==special?factor:1);
        for(int j=0;j<5;j++){
            p[D(i,j)]-=m[j]*sc[i];
            if(i!=j)p[Z(i,j)]-=m[j]*sc[i];
        }
        for(int k=0;k<np;k++)p[26+k]=-g[i];
    }
    auto p=lp.add(2);for(int i=0;i<5;i++)p[D(i,i)]=1;
    for(int i=0;i<5;i++){
        p=lp.add(2);p[D(i,i)]=1;
        for(int j=0;j<5;j++)if(j!=i)p[Z(i,j)]=1;
    }
    for(int k=0;k<np;k++){
        p=lp.add(2);p[pairs[k][0]]=p[pairs[k][1]]=1;
    }
    auto bound=[&](int x,int y,int z){
        for(int i: {-10,-6,-4,-3,-2,-1,0,1,2,3,4,6,10}){
            double t=pow(1.45,i);
            assert(t>.01 && t<100);
            auto q=lp.add();q[x]=-t;q[y]=-1/t;q[z]=2;
        }
    };
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
    for(int k=0;k<np;k++)bound(pairs[k][0],pairs[k][1],26+k);
    LP copy=lp; double ans=copy.solve(dual);
    // Break degenerate pivots only in the search copy.
    for(int trial=1;trial<=4 && (ans==100 || (ans<.99999 && !lp.certify(dual)));trial++){
        copy=lp;
        fill(dual,dual+400,0.);
        for(int i=0;i<copy.n;i++)copy.tab[i][N]+=trial*1e-7*(1+(i*(73+trial))%193);
        ans=copy.solve(dual);
    }
    return ans<.99999 && lp.certify(dual)?0:1;
 }
};
long long nodes=0;
// Bound each normalized mass at corners. For the parallelogram,
// use a tangent lower bound on the quadratic denominator of g.
Model upper(int t,V lo,V hi){
 Model u(t,hi[0],hi[1],hi[2],hi[3]);
 V v{};
 for(int mask=0;mask<16;mask++){
    V x;
    for(int i=0;i<4;i++)x[i]=(mask>>i&1)?hi[i]:lo[i];
    Model m(t,x[0],x[1],x[2],x[3]);
    for(int i=0;i<5;i++)v[i]=max(v[i],m.m[i]);
 }
 u.m=v;
 double a=lo[0],b=lo[1],c=lo[2],e=hi[3];
 double A=hi[0],B=hi[1],C=hi[2];
 double z=(1+e*A*A*(t<3?1+B*(1+C*C):1+C*C))/(1+e*a*a*(t<3?1+b*(1+c*c):1+c*c));
 for(auto &w:u.g)w*=z;
 if(t<3){
 u.g[0]=e*A*A*A*B*C/(1+e*A*A*(1+B*(1+C*C)));
 auto ratio=[&](double k){return max(a/(1+k*a*a), A/(1+k*a*a+2*k*a*(A-a)));};
 u.g[1]=e*B*C*ratio(e*(1+B*(1+C*C)));
 u.g[2]=e*C*ratio(e*(1+b*(1+C*C)));
 u.g[3]=e*ratio(e*(1+b*(1+c*c)));
 }
 u.special=t<3?3:2; u.factor=c/C; if(c>0){u.sc[u.special]=c; u.factor=1;}
 return u;
}
void visit(int t,V lo,V hi,int dep=0){
 ++nodes;
 auto u=upper(t,lo,hi);
 double dual[400]={};
 if(u.run(dual)<.99999)return;
 if(dep>48){cerr<<"deep "<<t;for(double w:lo)cerr<<" "<<w;for(double w:hi)cerr<<" "<<w;cerr<<endl;exit(1);}
 // Split heuristically. Both children always require full verification.
 int j=0;
 double best=-1;
 for(int i=0;i<4;i++){
    V x=lo,y=hi;
    x[i]=y[i]=(lo[i]+hi[i])/2;
    double val=.01*(hi[i]-lo[i]);
    for(auto m:{upper(t,x,hi),upper(t,lo,y)})for(int k=0;k<5;k++){
        double gain=(k==u.special?m.sc[k]*m.factor-u.sc[k]*u.factor:0);
        for(int l=0;l<5;l++)
            gain+=(u.m[l]*u.sc[k]-m.m[l]*m.sc[k])*
                  (primal[D(k,l)]+(k==l?0:primal[Z(k,l)]));
        for(int l=0;l<u.np;l++)gain+=(u.g[k]-m.g[k])*primal[26+l];
        val+=dual[k]*gain;
    }
    if(val>best)best=val,j=i;
 }
 V mid=lo;
 mid[j]=(hi[j]+lo[j])/2;
 visit(t,mid,hi,dep+1);
 hi[j]=mid[j];
 visit(t,lo,hi,dep+1);
}
int main(int argc,char **argv){
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 for(int t=0;t<6;t++){
    if(argc>1 && t!=atoi(argv[1]))continue;
    nodes=0;
    visit(t,{},{1,1,1,1});
    cout<<"case "<<t<<" certified"<<endl;
    cerr<<"case "<<t<<" boxes "<<nodes<<endl;
 }
}
