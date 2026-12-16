#include <limits>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <cassert>
using namespace std;
constexpr int N=43;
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
// Columns 1..21 are stay products, 22..36 off-diagonal z.
// 37..39 are flip products and 40..42 the same-bit products.
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(11-i)/2+j;}
int Z(int i,int j){if(i>j)swap(i,j);return 21+i*(9-i)/2+j;}
int F(int i,int j){if(i>j)swap(i,j);return 36+i+j;}
using V=array<double,3>;
struct Model{
 V hi,lo,R;
 int mask;
 double t;
 void rows(LP &lp){
    // Separate stationarity inequalities for each heavy and scaled light row.
    for(int x=0;x<6;x++){
        auto a=lp.add();int i=x%3;
        double c=x<3?1:R[i];
        a[0]=x<3?1:lo[i];
        for(int y=0;y<6;y++){
            int j=y%3;
            double w=c*hi[j]*(y<3?1:t*R[j]*R[j]);
            a[D(x,y)]-=w;
            if(x!=y)a[Z(x,y)]-=w;
        }
        for(int j=0;j<3;j++)if(j!=i){
            double w=hi[j]*R[j]*(x<3?t*R[i]:1);
            a[F(i,j)]-=w;
            a[F(i,j)+3]-=w;
        }
    }
 }
 bool run(){
    LP lp;
    rows(lp);
    auto a=lp.add(2);
    for(int i=0;i<6;i++)a[D(i,i)]=1;
    // Circle cuts on endpoint prefixes, in addition to the zero label.
    for(int k=1;k<=6;k++){
        a=lp.add(2+0.17*k);
        for(int i=0;i<6;i++){a[D(i,i)]=1+(i<k?0.175:0);if(i<k)for(int j=0;j<6;j++)if(j!=i)a[Z(i,j)]+=0.085;}
    }
    for(int i=0;i<6;i++){
        a=lp.add(2);a[D(i,i)]=1;
        for(int j=0;j<6;j++)if(i!=j)a[Z(i,j)]=1;
    }
    a=lp.add(2);
    for(int i=0;i<3;i++)a[Z(i,i+3)]=1;
    auto bound=[&](int i,int j,int k){
        for(int s:{-5,-3,-2,-1,0,1,2,3,5}){
            double u=pow(1.55,s);
            assert(u>.01 && u<100);
            auto b=lp.add();b[i]=-u;b[j]=-1/u;b[k]=2;
        }
    };
    for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
        int h=((mask>>i)^(mask>>j))&1;
        int x=Z(i,j+3*h),y=Z(i+3,j+3*(1-h));
        a=lp.add(2);a[x]=a[y]=1;
        bound(x,y,F(i,j)+3);
        bound(Z(i,i+3),Z(j,j+3),F(i,j));
    }
    for(int i=0;i<6;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
    for(int trial=1;trial<=3;trial++){
        LP copy=lp;
        for(int i=0;i<copy.n;i++)copy.tab[i][N]+=trial*1e-8*(1+(i*(72+trial))%193);
        double dual[400]={};
        double ans=copy.solve(dual);
        if(ans<1 && lp.certify(dual))return true;
        if(ans>=1 && ans<50)break;
    }
    return false;
 }
};
using Box=array<double,4>;
long long nodes=0;
void visit(int mask,Box a,Box b,int depth){
 if(a[0]+a[1]>=1 || a[3]>=b[2])return;
 V m={min(b[0],1-a[1]),min(b[1],1-a[0]),1-a[0]-a[1]};
 V r={1,max(a[2],a[3]),a[3]},R={1,b[2],min(b[3],b[2])};
 Model u{m,r,R,mask,(mask==1||mask==2)?1./16:1./100};
 ++nodes;
 if(u.run())return;
 if(depth>45){cerr<<"unverified box "<<a[0]<<" "<<a[1]<<" "<<a[2]<<" "<<a[3]<<endl;exit(1);}
 int j=0;
 for(int i=1;i<4;i++)if((b[i]-a[i])*(i<2?3:1)>(b[j]-a[j])*(j<2?3:1))j=i;
 auto x=a;x[j]=(a[j]+b[j])/2;
 visit(mask,x,b,depth+1);
 b[j]=x[j];visit(mask,a,b,depth+1);
}
// Separate check from the full directed difference partition.
#include <map>
void checkRows(int mask){
    for(int seed=0;seed<64;seed++){
        using Label=array<int,4>;
        Label label[6][6]{};
        double q[6][6],m[6]={},z[6][6],total=0;
        map<Label,double> s;
        auto bit=[&](int i){return int(i>=3)^((mask>>(i%3))&1);};
        for(int x=0;x<6;x++)for(int y=x;y<6;y++){
            double w=1+((x+11)*(y+23)*(seed+5))%37;
            if(x<3 && y<3)w*=100;
            q[x][y]=q[y][x]=w;
            total+=w*(x==y?1:2);
        }
        for(int x=0;x<6;x++)for(int y=0;y<6;y++){
            q[x][y]/=total;m[x]+=q[x][y];
            auto &w=label[x][y];
            --w[x%3];++w[y%3];w[3]=bit(y)-bit(x);
            s[w]+=q[x][y];
        }
        double values[N]={};
        for(int x=0;x<6;x++)for(int y=0;y<6;y++){
            z[x][y]=q[x][y]*q[x][y]/(m[x]*m[y]*s.at(label[x][y]));
            if(x!=y)values[Z(x,y)]=z[x][y];
        }
        double t=0;
        for(int i=0;i<3;i++)t=max(t,m[i+3]/m[i]);
        V r{};
        for(int i=0;i<3;i++)r[i]=sqrt(m[i+3]/(t*m[i]));
        for(int x=0;x<6;x++)for(int y=x;y<6;y++)
            values[D(x,y)]=sqrt(z[x][x]*z[y][y]);
        for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
            values[F(i,j)]=sqrt(z[i][i+3]*z[j][j+3]);
            int k=bit(i)==bit(j)?j:j+3;
            values[F(i,j)+3]=sqrt(z[i][k]*z[i+3][k==j?j+3:j]);
        }
        Model u{{m[0],m[1],m[2]},r,r,mask,t};
        LP lp;
        u.rows(lp);
        for(int i=0;i<6;i++){
            double residual=lp.tab[i][0];
            for(int j=1;j<N;j++)residual+=lp.tab[i][j]*values[j];
            assert(abs(residual)<1e-11);
        }
    }
}
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
    assert(argc==2);
    int mask=atoi(argv[1]);
    assert(mask>=0 && mask<4);
    checkRows(mask);
    visit(mask,{},{1,1,1,1},0);
    cerr<<"mask "<<mask<<" nodes "<<nodes<<endl;
    cout<<"mask "<<mask<<" certified"<<endl;
}
