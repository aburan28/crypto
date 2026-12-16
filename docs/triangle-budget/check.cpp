#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <cassert>
#include <limits>
#include <map>
#include <cstdlib>
#include <cfenv>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using V=array<double,4>;
using L=array<double,6>;
constexpr int N=52;
using Row=array<double,N+1>;
using Rows=array<Row,6>;
long long calls,pivots,nodes,leaves;
// Search only. The warm inner dictionary and the outer multiplier search
// may fail without invalidating a certificate accepted by verify().
template<int n,int limit> struct Dictionary{
    int m=0,basic[limit],non[n];
    double tab[limit][n+1]{};
    Dictionary(){for(int j=0;j<n;j++)non[j]=j;}
    double* add(double rhs=0){
        assert(m<limit);
        basic[m]=n+m;
        tab[m][n]=rhs;
        return tab[m++];
    }
    bool solve(const double *cost,double *solution,double *dual=nullptr){
        double obj[n+1]={};
        for(int j=0;j<n;j++)if(non[j]<n)obj[j]=-cost[non[j]];
        for(int i=0;i<m;i++)if(basic[i]<n)
            for(int j=0;j<=n;j++)obj[j]+=cost[basic[i]]*tab[i][j];
        for(int step=0;step<400;step++){
            int j=min_element(obj,obj+n)-obj;
            if(obj[j]>-1e-8){
                fill(solution,solution+n,0.);
                for(int i=0;i<m;i++)if(basic[i]<n)solution[basic[i]]=tab[i][n];
                if(dual)for(int k=0;k<n;k++)if(non[k]>=n)dual[non[k]-n]=obj[k];
                return true;
            }
            int k=-1;
            for(int i=0;i<m;i++)if(tab[i][j]>1e-8 &&
                (k<0||tab[i][n]*tab[k][j]<tab[k][n]*tab[i][j]))k=i;
            if(k<0)return false;
            double v=tab[k][j];tab[k][j]=1;
            for(double &z:tab[k])z/=v;
            for(int i=-1;i<m;i++)if(i!=k){
                auto p=i<0?obj:tab[i];
                double t=p[j];if(t==0)continue;
                p[j]=0;for(int a=0;a<=n;a++)p[a]-=t*tab[k][a];
            }
            swap(basic[k],non[j]);
            if(n==N)pivots++;
        }
        return false;
    }
};
using LP=Dictionary<N,640>;
LP orig,work;
void reset(){
    work=orig;
    for(int i=0;i<work.m;i++)work.tab[i][N]+=2e-8*(1+(i*73)%193);
}
#include <numeric>
constexpr double M=1.95;
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(13-i)/2+j;}
int Z(int i,int j){
    if(i>j)swap(i,j);
    if(j<4)return 28+i*(5-i)/2+j;
    if(i<4)return 35+i;
    return i+j+30;
}
// 1..28 loops,29..34 heavy,35..38 cross,39..41 light,42..48 mixed
void setup(){
    auto &lp=orig;
    {auto a=lp.add();for(int i=0;i<4;i++)a[35+i]=1;for(int i=49;i<52;i++)a[i]=-1;}
    for(double u:{.7,1.,1.3,1.6,2.,2.5,3.,4.,5.}){
        auto a=lp.add();
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)a[D(i,j)]-=(i<4?1:-u)*(j<4?1:-u);
    }
    auto circle=[&](double a,double b,double c,bool equal){
        double weight[7]={1,1,1,1,a,b,c};
        auto row=lp.add();
        for(int i=0;i<7;i++){
            double v=weight[i];
            row[N]+=M*v*v;
            for(int j=0;j<7;j++)row[D(i,j)]+=v*weight[j];
            auto add=[&](int k,double t,double m=1){
                row[k]+=v*v*t/M;
                row[N]+=v*v*m*t*t/(2*M);
            };
            if(i<4){
                add(D(i,i),.36);
                add(Z(i,i^1),equal?.65:.63);
                add(Z(i,i^2),equal?.65:.63);
                add(Z(i,4),equal?.11:.1,3);
            }else{
                add(D(i,i),equal?(i==4?.21:.06):.36*v*v);
                for(int j=4;j<7;j++)if(i!=j)
                    add(Z(i,j),equal?(min(i,j)==4?.68:.63):.7);
            }
        }
    };
    for(double b:{.08,.24})for(double c:{.56,.8})for(double a:{.4,.64,.88}){
        circle(a,b,c,false);circle(a,c,b,false);
    }
    for(double b:{.18,.38,.58})for(double a:{.38,.65,.92})circle(a,b,b,true);
    for(int k=0;k<16;k++){
        auto a=lp.add(M+.07*M*__builtin_popcount(k));
        for(int i=0;i<7;i++){
            a[D(i,i)]=1;
            if(k>>i&1){
                a[D(i,i)]+=.145;
                for(int j=0;j<=4;j++)if(j!=i)a[Z(i,j)]+=.07;
            }
        }
    }
    for(int i=0;i<7;i++){
        auto a=lp.add(M);a[D(i,i)]=1;
        for(int j=(i<4?0:4);j<(i<4?5:7);j++)if(j!=i)a[Z(i,j)]=1;
        if(i>=4)a[49+i-4]=1;
    }
    auto a=lp.add(M);a[Z(0,1)]=a[Z(2,3)]=a[Z(4,5)]=1;
    a=lp.add(M);a[Z(0,2)]=a[Z(1,3)]=a[Z(4,6)]=1;
    auto bound=[&](int i,int j,int k,int extra=0){
        for(int s:{-10,-7,-5,-3,-2,-1,0,1,2,3,5,7,10}){
            double u=pow(1.237,s);assert(u>.1&&u<10);
            auto b=lp.add();b[i]=-u;b[j]=-1/u;b[k]=2;
            if(extra)b[extra]=-u;
        }
    };
    for(int i=0;i<7;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
    bound(Z(0,1),Z(2,3),42);
    bound(Z(0,2),Z(1,3),43);
    bound(Z(0,1),Z(4,5),44);
    bound(Z(2,3),Z(4,5),45);
    bound(Z(0,2),Z(4,6),46);
    bound(Z(1,3),Z(4,6),47);
    bound(Z(0,3),Z(5,6),48,Z(1,2));
    lp.add(M/2)[48]=1;
}
int flip;
using T=array<double,3>;
struct Region{V lo,hi;array<T,3> tri;};
double sq(double x){return x*x;}
Rows makeRows(V u,const Region &box,T x,T z){
    auto [p,t,w,r]=u;(void)r;
    V m{p,p,1-p,1-p},b{0,1,double(flip),double(1-flip)};
    V y{1,1,1,1},n;
    int j=3-flip;
    y[j]=w;
    double S=0;
    for(int i=0;i<4;i++)S+=n[i]=m[i]*sq(y[i])*(b[i]?t*t:1);
    double dt=sq(box.hi[1]-box.lo[1])/4,dw=sq(box.hi[2]-box.lo[2])/4;
    double gap=dt*(p+(1-p)*sq(box.hi[2]))+dw*(1-p)*sq(t);
    Rows out{};
    for(int i=0;i<4;i++){
        auto &a=out[i];
        a[0]=y[i]*S-(i==j?box.hi[2]:1)*(gap+(i==j?2*dw*(1-p)*t*t:0));
        for(int k=0;k<4;k++){
            a[D(i,k)]-=y[i]*n[k];
            if(i!=k)a[Z(i,k)]-=y[i]*n[k];
        }
        double coeff=m[i^2]*(i==j?1:w)*(b[i]?1:t*t);
        a[42]=a[43]=-coeff;
    }
    auto &a=out[4];
    double sum=inner_product(x.begin(),x.end(),z.begin(),0.);
    a[0]=sum*(S-gap);
    for(int i=0;i<4;i++){
        a[Z(i,4)]-=n[i]*sum;
        for(int k=0;k<3;k++)a[D(i,4+k)]-=n[i]*x[k]*z[k];
    }
    double mid=clamp((box.hi[0]+box.lo[0])/2,.005,.995);
    double v=sqrt((1-mid)/mid);
    assert(v>.06&&v<16); double h=(p*v+(1-p)/v)/2;
    double e=x[0]*z[1]+x[1]*z[0],f=x[0]*z[2]+x[2]*z[0],g=x[1]*z[2]+x[2]*z[1];
    a[44]=-e*p*t;
    a[45]=-e*(1-p)*t*w;
    a[46]=-f*h*(flip?t*w:1);
    a[47]=-f*h*(flip?t:t*t*w);
    a[48]=-g*h*(flip?1:t);
    return out;
}
// Upper bound obj on the static polytope by nonnegative combinations.
// Nonconstant variables are in [0,2], so pay twice any coefficient deficit.
bool verify(const Row& obj,const double* dual){
    constexpr long long unit=1000000000;
    __int128_t col[N+1]={};
    for(int j=0;j<N;j++)col[j]=-__int128_t(unit)*(llround(unit*obj[j])+2);
    for(int i=0;i<orig.m;i++){
        if(!isfinite(dual[i])||abs(dual[i])>100)return false;
        long long w=max(0LL,llround(unit*dual[i]));
        if(!w)continue;
        for(int j=0;j<=N;j++){
            double x=orig.tab[i][j];
            if(x==0)continue;
            long long lower=llround(unit*x)+(j==N?2:-2);
            col[j]+=__int128_t(w)*lower;
        }
    }
    for(int j=1;j<N;j++)if(col[j]<0)col[N]-=2*col[j];
    return col[0]>col[N];
}

// Search at the center. Relax one row near a vanishing mass.
// Acceptance requires the same l at all corners.
bool cert(const Region &box){
    Rows rr[48];
    int n=0;
    for(int mask=0;mask<8;mask++){
        V u{};
        for(int i=0;i<3;i++)u[i]=(mask>>i&1)?box.hi[i]:box.lo[i];
        for(int j=0;j<3;j++)for(int k=0;k<=j;k++){
            rr[n++]=makeRows(u,box,box.tri[j],box.tri[k]);
        }
    }
    V mid;
    T center{};
    for(int i=0;i<3;i++){
        mid[i]=(box.lo[i]+box.hi[i])/2;
        for(int j=0;j<3;j++)center[i]+=box.tri[j][i]/3;
    }
    mid[3]=0;
    auto rows=makeRows(mid,{mid,mid,box.tri},center,center);
    LP p=orig;
    double width=box.hi[2]-box.lo[2];
    rows[3-flip][0]-=2*width*(box.lo[2]<.3);
    for(int i=0;i<5;i++){
        auto a=p.add();
        for(int j=0;j<N;j++)a[j]=rows[i][j];
    }
    for(int i=0;i<p.m;i++)p.tab[i][N]+=2e-8*(1+(i*73)%193);
    double prices[640]={},goal[N]={1},sol[N];
    if(!p.solve(goal,sol,prices)||sol[0]>=1)return false;
    double scale=1;
    for(int i=0;i<5;i++)scale=max(scale,prices[orig.m+i]);
    for(int k=0;k<n;k++){
        Row obj{};
        for(int i=0;i<5;i++){
            double v=prices[orig.m+i];
            if(!isfinite(v))return false;
            for(int j=0;j<N;j++)obj[j]-=clamp(v/scale,0.,1.)*rr[k][i][j];
        }
        if(scale==1&&verify(obj,prices))continue;
        double dual[640]={},x[N];
        if(++calls%200==0)reset();
        Row objective=obj;objective[0]=0;
        if(!work.solve(objective.data(),x,dual)){reset();return false;}
        if(!verify(obj,dual))return false;
    }
    return true;
}
void visit(Region box,int depth){
    ++nodes;
    if(depth>6&&cert(box)){leaves++;return;}
    if(depth>=48){
        cerr<<"failed "<<nodes<<" ";
        for(auto x:box.lo)cerr<<x<<" ";
        for(auto x:box.tri[0])cerr<<x<<" ";
        cerr<<endl;exit(1);
    }
    int j=0,k=-1;
    V scale{1.8,1,1};
    double best=0;
    for(int i=0;i<3;i++){
        double d=scale[i]*(box.hi[i]-box.lo[i]);
        if(d>best)best=d,j=i;
    }
    for(int i=0;i<3;i++)for(int l=0;l<i;l++){
        double d=0;for(int r=0;r<3;r++)d+=sq(box.tri[i][r]-box.tri[l][r]);
        if(1.1*sqrt(d)>best)best=1.1*sqrt(d),j=i,k=l;
    }
    auto other=box;
    if(k<0)other.lo[j]=box.hi[j]=(box.lo[j]+box.hi[j])/2;
    else for(int i=0;i<3;i++)other.tri[j][i]=box.tri[k][i]=(box.tri[j][i]+box.tri[k][i])/2;
    visit(box,depth+1);visit(other,depth+1);
}
using Q=mpq_class;
Q f(long a,long b){return Q(a)/b;}
Q sq(Q x){return x*x;}
const Q budget=f(1998055962,1000000000);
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
// Check the reduction on direct laws in cube coordinates independently
// of the simplex dictionary and the power-of-two cover.
#include <random>
void geometry(){
    mt19937 rng(8266);
    auto draw=[&](){return (1+rng()%998)/1000.;};
    for(flip=0;flip<2;flip++)for(int trial=0;trial<512;trial++){
        Region box{};
        V u{},weights{};
        T x{},bary{};
        for(int i=0;i<3;i++){
            box.lo[i]=draw();box.hi[i]=draw();
            if(box.lo[i]>box.hi[i])swap(box.lo[i],box.hi[i]);
            weights[i]=draw();
            u[i]=box.lo[i]+weights[i]*(box.hi[i]-box.lo[i]);
            for(double &y:box.tri[i])y=draw();
            bary[i]=draw();
        }
        double total=accumulate(bary.begin(),bary.end(),0.);
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)x[i]+=box.tri[j][i]*bary[j]/total;
        double p=u[0],t=u[1],w=u[2],S=1+t*t*(p+(1-p)*w*w);
        double B=inner_product(x.begin(),x.end(),x.begin(),0.);
        double m[7]={p/S,p*t*t/S,(1-p)/S,(1-p)*sq(t*w)/S};
        if(flip)swap(m[2],m[3]);
        for(int j=4;j<7;j++)m[j]=sq(x[j-4])/B;
        int shift=trial%4;
        auto id=[&](int i){return i<4?i^shift:i;};
        auto diff=[&](int i,int j){return delta(id(i),id(j));};
        double q[7][7]{},z[7][7]{};
        for(int i=0;i<7;i++){
            q[i][i]=m[i];
            for(int j=(i<4?0:4);j<i;j++){
                double v=q[i][j]=q[j][i]=draw()*m[i]*m[j];
                q[i][i]-=v;q[j][j]-=v;
            }
        }
        for(int j=4;j<7;j++)for(int i=0;i<4;i++){
            q[i][j]=q[j][i]=draw()*q[j][j];
            q[j][j]-=q[i][j];
        }
        map<Vec,double> mass;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i<4||j<4)mass[diff(i,j)]+=q[i][j];
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)
            z[i][j]=sq(q[i][j])/(m[i]*m[j]*mass.at(diff(i,j)));
        Row a{};a[0]=1;
        double light=0,cross=0;
        for(int i=0;i<7;i++){
            for(int j=0;j<=i;j++)a[D(i,j)]=sqrt(z[i][i]*z[j][j]);
            for(int j=0;j<i;j++)a[Z(i,j)]+=z[i][j];
            if(i>=4){
                for(int j=0;j<4;j++)a[49+i-4]+=z[i][j];
                for(int j=4;j<7;j++)light+=q[i][j];
            }
        }
        for(int i=0;i<4;i++)cross+=m[i]*a[35+i];
        assert(cross+light>=1-1e-10);
        int h=shift==0||shift==3?1:0;
        a[42]=sqrt(z[0][1]*z[2][3]);
        a[43]=sqrt(z[0][2]*z[1][3]);
        a[44]=sqrt(z[0][1]*z[4][5]);
        a[45]=sqrt(z[2][3]*z[4][5]);
        a[46]=sqrt(z[0][2]*z[4][6]);
        a[47]=sqrt(z[1][3]*z[4][6]);
        a[48]=sqrt(z[h][3-h]*z[5][6]);
        auto dot=[&](Row row){return inner_product(a.begin(),a.end(),row.begin(),0.);};
        auto center=makeRows(u,{u,u,box.tri},x,x);
        for(int i=0;i<4;i++)assert(abs(dot(center[i]))<1e-8);
        assert(dot(center[4])<=S*B*(1-light-cross)+1e-8);
        L avg{};
        for(int mask=0;mask<8;mask++){
            double prob=1;V v{};
            for(int i=0;i<3;i++){
                bool hi=mask>>i&1;
                prob*=hi?weights[i]:1-weights[i];
                v[i]=hi?box.hi[i]:box.lo[i];
            }
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){
                auto rr=makeRows(v,box,box.tri[i],box.tri[j]);
                for(int k=0;k<5;k++)avg[k]+=prob*bary[i]*bary[j]/sq(total)*dot(rr[k]);
            }
        }
        for(int k=0;k<4;k++)assert(avg[k]<1e-8);
        assert(avg[4]<=S*B*(1-light-cross)+1e-8);
    }
    cout<<"1024 direct label and interpolation checks passed\n";
}
void audit(){
    Matrix law{};
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)law[i][j]=Q(W[i][j])/(i>=4||j>=4?10000000000000L:1L);
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)assert(law[i][j]>=0&&law[i][j]==law[j][i]);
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
    cout<<"upper witness and 25 lifts passed\n";
}
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559&&sizeof(long)>=8);
    assert(fegetround()==FE_TONEAREST);
    if(argc==1){geometry();audit();return 0;}
    assert(argc==3);
    setup();reset();
    flip=atoi(argv[1]);int k=atoi(argv[2]);
    assert(0<=flip&&flip<=1&&0<=k&&k<4);
    Region b{{},{1,1,1},{{{1,0,0},{0,1,0},{0,0,1}}}};
    b.lo[0]=k*.25;b.hi[0]=(k+1)*.25;
    visit(b,2);
    cerr<<"certified boxes "<<leaves<<endl;
    cout<<"orientation "<<flip<<" quarter "<<k<<" passed\n";
}
