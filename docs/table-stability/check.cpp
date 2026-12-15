#include <array>
#include <map>
#include <cassert>
#include <iostream>

#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
#include <algorithm>
#include <vector>
#include <cmath>
#include <cfenv>
#include <immintrin.h>
#include <limits>
// Packed (-lower,upper), both lanes rounded toward +infinity.
struct Q{
    __m128d v;
    Q():v(_mm_setzero_pd()){}
    Q(long a):v(_mm_set_pd(double(a),-double(a))){assert(a>=-9007199254740992L&&a<=9007199254740992L);}
    Q(double l,double h):v(_mm_set_pd(h,-l)){assert(l<=h);}
    explicit Q(__m128d x):v(x){}
    double lo()const{return -_mm_cvtsd_f64(v);}
    double hi()const{return _mm_cvtsd_f64(_mm_unpackhi_pd(v,v));}
    double get_d()const{return (lo()+hi())*.5;}
};
// Keep interval operations under the thread's live MXCSR rounding mode.
inline __m128d addUp(__m128d x,__m128d y){asm volatile("addpd %1,%0":"+x"(x):"x"(y));return x;}
inline __m128d mulUp(__m128d x,__m128d y){asm volatile("mulpd %1,%0":"+x"(x):"x"(y));return x;}
inline __m128d divUp(__m128d x,__m128d y){asm volatile("divpd %1,%0":"+x"(x):"x"(y));return x;}
inline Q operator+(Q a,Q b){return Q(addUp(a.v,b.v));}
inline Q operator-(Q a){return Q(_mm_shuffle_pd(a.v,a.v,1));}
inline Q operator-(Q a,Q b){return a+(-b);}
inline Q operator*(Q a,Q b){
    __m128d l=_mm_set1_pd(a.lo()),h=_mm_set1_pd(a.hi());
    __m128d left=a.lo()<0?(-b).v:b.v,right=a.hi()<0?(-b).v:b.v;
    return Q(_mm_max_pd(mulUp(_mm_andnot_pd(_mm_set1_pd(-0.),l),left),
                        mulUp(_mm_andnot_pd(_mm_set1_pd(-0.),h),right)));
}
inline Q operator/(Q a,Q b){
    if(b.hi()<0)return (-a)/(-b);
    assert(b.lo()>0);
    return Q(divUp(a.v,_mm_set_pd(a.hi()>0?b.lo():b.hi(),a.lo()<0?b.lo():b.hi())));
}
Q& operator+=(Q&a,const Q&b){return a=a+b;}
Q& operator-=(Q&a,const Q&b){return a=a-b;}
Q& operator/=(Q&a,const Q&b){return a=a/b;}
bool operator<(const Q&a,const Q&b){return a.hi()<b.lo();}
bool operator>(const Q&a,const Q&b){return b<a;}
bool contains0(Q a){return a.lo()<=0&&a.hi()>=0;}
Q abs(Q a){return a.lo()>=0?a:(a.hi()<=0?-a:Q(0,max((-a.lo()),a.hi())));}
Q max(Q a,Q b){return {max(a.lo(),b.lo()),max(a.hi(),b.hi())};}
Q min(Q a,Q b){return -max(-a,-b);}
Q mid(Q a){double x=a.get_d();return {x,x};}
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
#include <vector>
using V=array<Q,7>;
constexpr int n=33;
using Point=array<Q,n>;
using Mat=array<Point,n>;
struct AD{
    Q v,r,s;Point d{};
    AD(long x=0):v(x){}
    AD(Q x):v(x){}
};
AD operator+(const AD&a,const AD&b){
    AD r(a.v+b.v);r.r=a.r+b.r;r.s=a.s+b.s;for(int k=0;k<n;k++)r.d[k]=a.d[k]+b.d[k];return r;
}
AD operator-(const AD&a,const AD&b){
    AD r(a.v-b.v);r.r=a.r-b.r;r.s=a.s-b.s;for(int k=0;k<n;k++)r.d[k]=a.d[k]-b.d[k];return r;
}
AD operator*(const AD&a,const AD&b){
    AD r(a.v*b.v);r.r=a.r*b.v+a.v*b.r;r.s=a.s*b.v+2*a.r*b.r+a.v*b.s;for(int k=0;k<n;k++)r.d[k]=a.v*b.d[k]+b.v*a.d[k];return r;
}
AD operator/(const AD&a,const AD&b){
    AD r(a.v/b.v);r.r=(a.r-r.v*b.r)/b.v;r.s=(a.s-r.v*b.s-2*r.r*b.r)/b.v;for(int k=0;k<n;k++)r.d[k]=(a.d[k]-r.v*b.d[k])/b.v;return r;
}
AD& operator+=(AD&a,const AD&b){return a=a+b;}
AD& operator-=(AD&a,const AD&b){return a=a-b;}
AD sq(const AD&a){return a*a;}
Q g,cap,hit;
enum Mode {Free,Contact,Face};
thread_local Mode mode=Free;
thread_local Q tau;
V reference;
vector<pair<int,int>> edges;
Q integer(long x){return Q(x/2)*2+x%2;}
Point initial(){
    Q H,L,tr;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        if(i<4&&j<4){H+=integer(W[i][j]);if(i==j)tr+=integer(W[i][j]);}
        if(i>=4)L+=integer(W[i][j]);
        if(i>=4||j<4)reference[i]+=integer(W[i][j]);
        if(i<=j&&W[i][j])edges.emplace_back(i,j);
    }
    assert(edges.size()==20);
    for(int i=0;i<7;i++)reference[i]/=i<4?H:L;
    g=f(227525095,1000000000)*H/tr;
    Point x;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];x[k]=mid(integer(W[i][j])/(j<4?H:L));
    }
    long p[]={185259127,202256039,208720275,138280670,82819788,9566067,43759716,86927290};
    for(int k=0;k<8;k++)x[20+k]=mid(f(p[k],1000000000));
    x[28]=mid(f(199805596198L,100000000000L));
    return x;
}
struct Data{Point box;
    Q M,S;
    V m,t,pi;
    array<Q,9> price;
    Q z[20],J[20],H2[20];
};
struct System{Point value,first,second;Mat jac;};
System evaluateRoot(Point x,Data *out=nullptr,Point dir={}){
    AD u[n],res[n];
    for(int k=0;k<n;k++){u[k]=AD(x[k]);u[k].d[k]=1;u[k].r=dir[k];}
    AD tau(::tau);tau.r=1;if(mode==Contact)tau=u[32];
    AD M=u[28],m[7],loop[7],p[9],row[7],energy[7],z[20],tr;
    map<Vec,AD> D,cost;
    for(int k=0;k<9;k++)if(k!=5)p[k]=u[20+k-(k>5)];
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        D[delta(i,j)]+=i<4?u[k]:AD(tau)*u[k];
        m[j]+=u[k];
        if(i!=j)m[i]+=i>=4||j<4?u[k]:AD(tau)*u[k];
        if(i==j){loop[i]=u[k];tr+=i<4?u[k]:AD(tau)*u[k];}
    }
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];Vec w=delta(i,j);
        z[k]=AD(1+tau)*sq(u[k])/(m[i]*m[j]*D[w]);
        cost[w]+=z[k];
        row[i]+=z[k];energy[i]+=sq(z[k]);
        if(i!=j){row[j]+=z[k];energy[j]+=sq(z[k]);}
    }
    AD t[7],C[7],massLoss[7],direct[20],circle;
    for(int i=0;i<7;i++){
        AD a=AD(1+tau)*loop[i]/m[i];
        t[i]=a/(1-energy[i]/(2*sq(M)));
        circle+=t[i]*a;
        C[i]=AD(g)*sq(t[i])/(2*sq(M));
        massLoss[i]=2*AD(g)*t[i]*a;
        if(i!=5)res[20+i-(i>5)]=row[i]-M;
        res[29+(i>=4)]+=m[i];
    }
    res[29]-=1;res[30]-=1;
    res[26]=cost[{1,0,0}]-M;res[27]=cost[{0,1,0}]-M;
    res[28]=circle-AD(1+tau)*M*tr;
    map<Vec,AD> loss;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];Vec w=delta(i,j);
        AD B=p[i]+2*C[i]*z[k];
        if(i!=j)B+=p[j]+2*C[j]*z[k];
        if(w==Vec{1,0,0})B+=p[7];
        if(w==Vec{0,1,0})B+=p[8];
        AD amount=B*z[k],J=amount/D[w];
        massLoss[i]+=amount;massLoss[j]+=amount;
        direct[k]=2*amount/u[k];
        loss[w]+=J;
        if(out){out->J[k]=J.v;out->H2[k]=direct[k].v;out->z[k]=z[k].v;}
    }
    AD pi[7];
    for(int i=0;i<7;i++)pi[i]=u[29+(i>=4)]+massLoss[i]/m[i];
    if(mode==Face)pi[5]-=u[32];
    res[32]=mode==Free?u[32]:m[5]-AD(cap);
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];Vec w=delta(i,j);
        res[k]=direct[k]-pi[j];
        res[k]-=i<4?loss[w]:AD(tau)*loss[w];
        if(i!=j)res[k]-=i>=4||j<4?pi[i]:AD(tau)*pi[i];
        if(i==j){
            res[k]+=2*AD(g)*(1+tau)*t[i]/m[i];
            res[k]-=AD(g)*(1+tau)*(i<4?AD(1):tau)*M;
        }
    }
    AD slope;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];AD dh;
        if(i<4&&j>=4){dh=pi[i];res[k]-=u[31];}
        if(i>=4)dh=loss[delta(i,j)];
        if(i==j)dh+=AD(g)*(M*(i<4?AD(1):1+2*tau)-2*t[i]/m[i]);
        slope+=u[k]*(direct[k]/(2*(1+tau))-dh);
    }
    res[31]=u[31]-sq(tau)*slope;
    if(out){
        out->M=M.v;out->S=slope.v;
        for(int i=0;i<7;i++){
            out->m[i]=m[i].v;out->t[i]=t[i].v;out->pi[i]=pi[i].v;
        }
        for(int i=0;i<9;i++)out->price[i]=p[i].v;
        assert(row[5].v<M.v);
        for(auto &[w,v]:cost)if(w!=Vec{1,0,0}&&w!=Vec{0,1,0})assert(v.v<M.v);
    }
    System r;
    for(int i=0;i<n;i++){r.value[i]=res[i].v;r.first[i]=res[i].r;r.second[i]=res[i].s;r.jac[i]=res[i].d;}
    return r;
}
Mat inverse(Mat A){
    Mat B{};
    for(int i=0;i<n;i++)B[i][i]=1;
    for(int i=0;i<n;i++){
        int k=i;
        for(int j=i+1;j<n;j++)if(abs(A[j][i])>abs(A[k][i]))k=j;
        swap(A[i],A[k]);swap(B[i],B[k]);
        Q p=A[i][i];
        for(int j=0;j<n;j++){A[i][j]=mid(A[i][j]/p);B[i][j]=mid(B[i][j]/p);}
        for(int l=0;l<n;l++)if(l!=i){
            Q a=A[l][i];
            for(int j=0;j<n;j++){
                A[l][j]=mid(A[l][j]-a*A[i][j]);B[l][j]=mid(B[l][j]-a*B[i][j]);
            }
        }
    }
    return B;
}
Point mult(const Mat&A,const Point&x){
    Point y{};
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)y[i]+=A[i][j]*x[j];
    return y;
}
vector<V> vertices(const V&m,int start,int end){
    vector<V> out;
    for(int k=start;k<end;k++)for(int mask=0;mask<(1<<end);mask++){
        if(mask&((1<<start)-1)||mask&(1<<k))continue;
        V x{};
        for(int i=start;i<end;i++)if(i!=k){
            x[i]=(mask>>i&1)?1:-1;
            x[k]-=m[i]*x[i]/m[k];
        }
        if(!(abs(x[k])>1))out.push_back(x);
    }
    assert(!out.empty());
    return out;
}
struct Cell{
    int i,j;
    Q c,d,r,B;
    array<int,9> price{};
};
constexpr int N=50;
using Dir=array<Q,N>;
Q ball(Q b){return Q(-b.hi(),b.hi());}
constexpr int axes[]={0,1,2,5,6};
struct Aff{
    Q base,err;
    V l{};
    Aff(long v=0):base(v){}
    Aff(Q v):base(v){}
    Q range()const{
        Q r=abs(err);for(int i:axes)r+=abs(l[i]);
        return ball(r);
    }
    Q full()const{return base+range();}
};
Aff operator+(Aff a,Aff b){
    a.base+=b.base;a.err+=b.err;
    for(int i:axes)a.l[i]+=b.l[i];
    return a;
}
Aff operator-(Aff a,Aff b){
    a.base-=b.base;a.err-=b.err;
    for(int i:axes)a.l[i]-=b.l[i];
    return a;
}
Aff operator*(Aff a,Aff b){
    Aff u(a.base*b.base);
    for(int i:axes)u.l[i]=a.base*b.l[i]+b.base*a.l[i];
    u.err=a.base*b.err+b.base*a.err+a.range()*b.range();
    return u;
}
Aff operator/(Aff a,Aff b){
    Aff u(a.base/b.base);
    for(int i:axes)u.l[i]=(a.l[i]-u.base*b.l[i])/b.base;
    u.err=(a.err-u.base*b.err-u.range()*b.range())/b.full();
    return u;
}
Aff& operator+=(Aff&a,Aff b){return a=a+b;}
Aff& operator-=(Aff&a,Aff b){return a=a-b;}
Aff sq(Aff a){return a*a;}
void curvature(Data data,Q rho,Q end){
    const Q gain=f(4,1000);
    const double reg=.01;
    auto m=data.m,t=data.t,pi=data.pi;
    auto price=data.price;
    Q M=data.M;
    auto &J=data.J;
    auto &twiceH=data.H2;
    auto root=[&](int i)->Q{return 2*g*(1+tau)*t[i]/m[i];};
    vector<Cell> cells;
    map<Vec,Q> sums;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        auto c=[&](int l)->Q{return g*sq(t[l])/(2*sq(M));};
        Cell v{i,j,c(i),i==j?Q(0):c(j),data.z[k],0};
        v.price[i]=v.price[j]=1;
        Vec w=delta(i,j);
        if(w==Vec{1,0,0})v.price[7]=1;
        if(w==Vec{0,1,0})v.price[8]=1;
        sums[w]+=J[k];
        assert(J[k]>0&&twiceH[k]>0);

        Q P;
        for(int l=0;l<9;l++)P+=v.price[l]*price[l];
        v.B=P+2*(v.c+v.d)*v.r;
        cells.push_back(v);
    }
    for(int i=0;i<4;i++)for(int j=i+1;j<7;j++)if(!W[i][j])
        assert(sums[delta(i,j)].hi()==0);
    using A=array<double,N>;
    double K[N][N]{};
    // 0:7 mass changes, 7:16 row and label prices, 16:23 loop
    // slopes, 23:30 potentials, 30:50 denominator coefficients.
    auto unit=[](int i){A a{};a[i]=1;return a;};
    auto add=[](A &x,A y,double s){for(int i=0;i<N;i++)x[i]+=s*y[i];};
    auto term=[&](A a,A b,double w){
        for(int i=0;i<N;i++)for(int j=0;j<N;j++)K[i][j]+=w*(a[i]*b[j]+a[j]*b[i])/2;
    };
    auto deltaH=[&](int idx){ Cell v=cells[idx];
        A out=unit(23+v.j);
        if(v.i!=v.j)out[23+v.i]=v.j<4||v.i>=4?1:tau.get_d();
        if(v.i==v.j)out[16+v.i]=-root(v.i).get_d();
        for(int k=0;k<20;k++)
            if(delta(v.i,v.j)==delta(cells[k].i,cells[k].j))out[30+k]+=(v.i<4?1:tau.get_d())*J[k].get_d();
        for(double &x:out)x/=twiceH[idx].get_d();
        return out;
    };
    auto second=[&](int i,double s){
        A x=unit(i),b=unit(16+i),p=x;add(p,b,1);
        term(p,p,s);term(x,b,2*s);
    };
    for(int i=0;i<7;i++){
        term(unit(i),unit(23+i),-m[i].get_d());
        second(i,Q(g*sq(t[i])).get_d());
    }
    for(int k=0;k<20;k++){
        Cell v=cells[k];int i=v.i,j=v.j;
        A h=deltaH(k),d=unit(30+k),b=h;add(b,d,-1);
        double r=v.r.get_d(),B=v.B.get_d();
        term(unit(i),unit(j),r*B);
        term(b,b,r*B);
        add(b,h,1);
        term(unit(i),b,r*B);term(unit(j),b,r*B);
        second(i,-r*r*v.c.get_d());second(j,-r*r*v.d.get_d());
        b[i]++;b[j]++;
        for(double &x:b)x*=B;
        for(int l=0;l<9;l++)b[7+l]-=v.price[l];
        for(int l:{i,16+i})b[l]-=4*r*v.c.get_d();
        for(int l:{j,16+j})b[l]-=4*r*v.d.get_d();
        term(b,b,.25/Q(v.c+v.d).get_d());
    }
    for(int i=0;i<N;i++)K[12][i]=K[i][12]=0;
    K[12][12]=1;
    for(int i=16;i<N;i++)K[i][i]+=reg;
    A sol[7]{};
    double F[N][N];
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)F[i][j]=K[i][j];
    for(int i=7;i<N;i++){
        double p=F[i][i];assert(p>1e-9);
        for(double &x:F[i])x/=p;
        for(int j=0;j<N;j++)if(i!=j){
            double t=F[j][i];for(int l=0;l<N;l++)F[j][l]-=t*F[i][l];
        }
    }
    for(int i=0;i<7;i++){
        sol[i][i]=1;
        for(int j=7;j<N;j++)sol[i][j]=-F[j][i];
    }
    constexpr int ids[]={0,1,2,5,6};
    for(int i:ids){int k=i<4?3:4;add(sol[i],sol[k],-Q(m[i]/m[k]).get_d());}
    Dir response[7]{};
    for(int i:ids)for(int k=7;k<N;k++){
        assert(isfinite(sol[i][k])&&abs(sol[i][k])<10000);
        response[i][k]=f(llround(sol[i][k]*100000000),100000000);
        if(k==12)assert(response[i][k].lo()==0&&response[i][k].hi()==0);
    }
    auto direction=[&](V u){
        Dir x{};
        for(int i=0;i<7;i++)x[i]=u[i];
        for(int i:ids)for(int k=7;k<N;k++)x[k]+=response[i][k]*u[i];
        return x;
    };
    vector<Dir> corners;
    for(auto u:vertices(m,0,4))for(auto w:vertices(m,4,7)){
        for(int i=4;i<7;i++)u[i]=w[i];
        corners.push_back(direction(u));
    }
    assert(corners.size()>=72);
    auto hrel=[&](int k,const Dir &x)->Q{
        int i=cells[k].i,j=cells[k].j;
        Q h=x[23+j];
        if(i!=j)h+=(i>=4||j<4?Q(1):tau)*x[23+i];
        if(i==j)h-=root(i)*x[16+i];
        for(int l=0;l<20;l++)if(delta(i,j)==delta(cells[l].i,cells[l].j))h+=(i<4?Q(1):tau)*J[l]*x[30+l];
        return h/twiceH[k];
    };
    Dir peak{};
    Q beta[20],gap[20],maxH[20];
    for(auto &x:corners){
        for(int i=0;i<N;i++)peak[i]=max(peak[i],Q(abs(x[i])));
        for(int k=0;k<20;k++){
            Q h=hrel(k,x),j=x[30+k];
            beta[k]=max(beta[k],Q(abs(2*h-j)));
            gap[k]=max(gap[k],Q(abs(h-j)));
            maxH[k]=max(maxH[k],Q(abs(h)));
        }
    }
    Q rb[20];
    Q maxsum;Q minsum=10,maxabs=0,maxchange=0,single=10;
    for(auto &x:corners){
        Q sum,p[9],b[7];
        for(int i=0;i<9;i++){
            p[i]=price[i]+rho*x[7+i];sum+=p[i];
            assert(p[i].lo()>=0);
        }
        for(int i=0;i<7;i++)b[i]=pi[i]+rho*x[23+i];
        minsum=min(minsum,sum);maxsum=max(maxsum,sum);
        single=min(single,Q(p[0]+p[3]-sq(1+rho)*m[0]*m[3]*(b[0]+b[3])));
        map<Vec,Q> absents;
        for(int i=0;i<4;i++)for(int j=4;j<7;j++)if(!W[i][j])
            absents[delta(i,j)]+=sq(1+rho)*m[i]*m[j]/(p[i]+p[j]);
        for(auto [w,v]:absents)maxabs=max(maxabs,v);
    }
    for(int i=4;i<7;i++)for(int j=0;j<4;j++)
        maxchange=max(maxchange,Q(pi[i]+rho*peak[23+i]+end*(abs(pi[j])+rho*peak[23+j])+f(150,1000000)));
    assert(maxsum<1&&g<f(67,100)&&M>f(19,10)&&M<f(2005,1000));
    assert(single>sq(1+rho)*m[0]*m[3]/2&&maxabs*(maxchange+f(1,5))<1);
    assert(minsum>f(95,100)&&single>0&&maxabs*maxchange<1);
    for(int i=0;i<7;i++)assert(rho*peak[16+i]<1);
    for(int i=0;i<20;i++)assert(rho*maxH[i]<1);
    auto power=[&](int i,const Dir &x)->Q{
        return sq(x[i]+x[16+i])+2*x[i]*x[16+i];
    };
    auto tail=[&](int i)->Q{
        Q b=peak[16+i];return 2*(1+b)*b+rho*sq(b);
    };
    Q dmax[20],slopes[20],terms[20],den[20],tail3[20];
    auto cube=[](int i,const Dir &x)->Q{
        return 2*x[i]*x[16+i]*(x[i]+x[16+i]);
    };
    auto evaluate=[&](const Dir &x,bool remainder){
        Q lin,quad,err;
        for(int i=0;i<9;i++)lin+=M*x[7+i];
        for(int i=0;i<7;i++){
            lin+=2*g*sq(t[i])*(x[i]+x[16+i])-m[i]*(pi[i]*x[i]+x[23+i]);
            quad+=g*sq(t[i])*power(i,x)-m[i]*x[i]*x[23+i];
            err+=g*sq(t[i])*cube(i,x);
        }
        for(int k=0;k<20;k++){
            auto &v=cells[k];int i=v.i,j=v.j;
            Q h=hrel(k,x),q=x[30+k],C=v.c+v.d,R=v.r,B=v.B;
            Q b1=B*(x[i]+x[j]+2*h-q),c1=2*(v.c*(x[i]+x[16+i])+v.d*(x[j]+x[16+j]));
            Q b2=B*(x[i]*x[j]+(2*h-q)*(x[i]+x[j])+sq(h-q));
            Q c2=v.c*power(i,x)+v.d*power(j,x);
            for(int l=0;l<9;l++)b1-=v.price[l]*x[7+l];
            lin+=R*b1-sq(R)*c1;
            Q diff=b1-2*R*c1;
            quad+=R*b2-sq(R)*c2+sq(diff)/(4*C);
            Q b3=B*((2*h-q)*x[i]*x[j]+sq(h-q)*(x[i]+x[j]-q));
            Q c3=v.c*cube(i,x)+v.d*cube(j,x);
            Q slope=diff/(2*C);
            err+=R*b3-sq(R)*c3+slope*(b2-2*R*c2)-sq(slope)*c1;
            slopes[k]=slope;terms[k]=b2-2*R*c2-2*slope*c1;
            if(!remainder)continue;
            dmax[k]=max(dmax[k],abs(slope));
            Q jmax=peak[30+k];
            assert(rho*jmax<1);
        }
        return array<Q,3>{lin,quad,err};
    };
    Dir basis[7];
    Q mat[7][7];
    for(int i:ids){
        V u{};u[i]=1;int b=i<4?3:4;u[b]=-m[i]/m[b];
        basis[i]=direction(u);
        mat[i][i]=evaluate(basis[i],false)[1];
        for(int j:ids)if(j<i){
            Dir x=basis[i];for(int l=0;l<N;l++)x[l]+=basis[j][l];
            mat[i][j]=mat[j][i]=(evaluate(x,false)[1]-mat[i][i]-mat[j][j])/2;
        }
    }
    for(int i:ids)for(int j:ids){
        mat[i][j]=-mat[i][j];
        for(int k=0;k<7;k++)mat[i][j]-=basis[i][k]*basis[j][k]*gain;
    }
    for(auto &x:corners)assert(contains0(evaluate(x,true)[0]-(mode==Face?data.box[32]*m[5]*x[5]:Q(0))));
    // Majorize the quartic remainder by a quadratic in the direction.
    auto charge=[&](auto form,Q coeff){
        for(int i:ids)for(int j:ids)
            mat[i][j]-=sq(rho)*coeff*form(i)*form(j);
    };
    auto coord=[&](int a,Q coeff){charge([&](int l){return basis[l][a];},coeff);};
    for(int i=0;i<7;i++)coord(i,g*sq(t[i])*sq(peak[16+i]));
    Q sl[7][20];
    for(int i:ids){
        evaluate(basis[i],false);
        for(int k=0;k<20;k++)sl[i][k]=slopes[k];
    }
    for(int k=0;k<20;k++){
        auto &v=cells[k];int i=v.i,j=v.j;
        Q C=v.c+v.d,R=v.r,B=v.B,D=dmax[k],q=peak[30+k];
        Q b4=B*sq(gap[k])*sq(1+q)/(1-rho*q);
        Q b3=B*(beta[k]+sq(gap[k])*(2+q))+rho*b4;
        Q c3=v.c*tail(i)+v.d*tail(j);
        auto cm=[&](int n)->Q{
            Q b=peak[16+n];return 1+4*b+sq(b);
        };
        Q c2=v.c*cm(i)+v.d*cm(j)+rho*c3;
        den[k]=sq(1-rho)*C*sq(1-rho*(v.c*peak[16+i]+v.d*peak[16+j])/C);
        tail3[k]=b3+2*R*c3+2*D*c2;
        Q z=3*sq(rho)*tail3[k]/(4*den[k]);
        Q coef=B*((R+(D+z)*rho)*sq(1+q)/(1-rho*q)+(D+z)*(2+q));
        charge([&](int l){return Q(hrel(k,basis[l])-basis[l][30+k]);},coef);
        charge([&](int l){return sl[l][k];},c2*(1+2*z/D));
        for(int a:{i,j})coord(a,(D+z)*B*beta[k]/2);
        auto cubic=[&](int a,Q weight){
            Q b=peak[16+a];
            coord(a,2*R*(D+z)*weight*((1+b)*b+rho*sq(b)));
            coord(16+a,2*R*(D+z)*weight*(1+b)/b);
        };
        cubic(i,v.c);cubic(j,v.d);
    }

    Q maxTerm[20];
    // Symmetric polarization in one slot via third differences.
    for(auto &x:corners){
        Matrix a{};
        auto polar=[&](Dir u){
            Dir y=x,z=x;
            for(int k=0;k<N;k++){y[k]+=u[k];z[k]-=u[k];}
            return Q((evaluate(y,false)[2]+evaluate(z,false)[2]-2*evaluate(x,false)[2])/6);
        };
        Q diag[7];
        for(int i:ids){
            diag[i]=polar(basis[i]);
            a[i][i]=mat[i][i]-rho*diag[i];
            for(int j:ids)if(j<i){
                Dir u=basis[i];for(int k=0;k<N;k++)u[k]+=basis[j][k];
                a[i][j]=a[j][i]=mat[i][j]-rho*(polar(u)-diag[i]-diag[j])/2;
            }
        }
        Q forms[20][7];
        for(int i:ids){
            Dir y=x,z=x;
            for(int k=0;k<N;k++){y[k]+=basis[i][k];z[k]-=basis[i][k];}
            evaluate(y,false);
            for(int k=0;k<20;k++)forms[k][i]=terms[k]/4;
            evaluate(z,false);
            for(int k=0;k<20;k++)forms[k][i]-=terms[k]/4;
        }
        for(int k=0;k<20;k++){
            for(auto &y:corners){
                Q r;for(int i:ids)r+=forms[k][i]*y[i];
                maxTerm[k]=max(maxTerm[k],abs(r));
            }
            for(int i:ids)for(int j:ids)
                a[i][j]-=sq(rho)*f(3,2)*forms[k][i]*forms[k][j]/(4*den[k]);
        }
        for(int i:ids){
            assert(a[i][i]>0);
            for(int j:ids)if(j>i)for(int k:ids)if(k>i)
                a[j][k]-=a[i][j]*a[i][k]/a[i][i];
        }
    }
    for(int k=0;k<20;k++){
        rb[k]=sq(rho)*(maxTerm[k]+rho*tail3[k])/(2*den[k]);

    }
    Aff x[N],H[20],R[20];
    map<Vec,Aff> L;
    for(int k=0;k<N;k++)for(int i:axes)x[k].l[i]=rho*basis[i][k];
    for(int k=0;k<20;k++){
        H[k]=twiceH[k]; R[k]=data.z[k]; R[k].err=ball(rb[k]);
        L[delta(cells[k].i,cells[k].j)]+=J[k]*(1+x[30+k]);
    }
    for(int i:axes){
        evaluate(basis[i],false);
        for(int k=0;k<20;k++){
            H[k].l[i]=rho*twiceH[k]*hrel(k,basis[i]);
            R[k].l[i]=rho*slopes[k];
        }
    }


    Q kappa=f(95,100),D=ball(f(102,1000000)),a=1/(1+tau);
    Q y;
    for(int k=0;k<20;k++)if(edges[k].first<4&&edges[k].second>=4)y+=data.box[k];
    assert(data.S>kappa*y/(1-tau*y));
    assert(sq(end)*data.S+kappa*end*tau<f(150,1000000));
    Aff loss;
    Q pen;
    Aff row[7];V rowErr{},rowShift{},rowLocal{};
    for(int i=0;i<7;i++)row[i]=m[i]*x[i];
    auto vertex=[&](Aff z){
        Q r;
        for(auto &u:corners){
            Q l;for(int i:axes)l+=z.l[i]*u[i];
            r=max(r,abs(l));
        }
        return r/rho;
    };
    for(int k=0;k<20;k++){
        auto &v=cells[k];int i=v.i,j=v.j;
        Aff dh;
        if(i<4&&j>=4)dh=pi[i]+x[23+i]-kappa;
        if(i>=4)dh=L[delta(i,j)];
        if(i==j)dh+=g*M*(i<4?Q(1):1+2*tau)-2*g*t[i]/m[i]*(1+x[16+i]);
        Aff weight=m[i]*m[j]*a/(4*J[k])*(1+x[i])*(1+x[j])/(1+x[30+k]);
        Aff diff=weight*H[k]*(2*dh-a*H[k]);
        loss+=R[k]*diff;
        Q change=g*M*(i==j&&i>=4);
        Q tail=weight.full()*(2*H[k].full()*change+sq((dh-a*H[k]).full()+D*change))/(1+D*a);
        pen+=R[k].full()*tail+sq(diff.full()+D*tail)/(4*den[k]);
        Q w=weight.full()/(1+D*a),coeff=2*w*(H[k].full()+D*(dh.full()+D*change));
        Q alpha=data.box[k]/data.z[k],qmax=peak[30+k];
        Aff A=x[i]+x[j]+(H[k]-twiceH[k])/twiceH[k]-x[30+k];
        Q B=1+gap[k]*(2+qmax+rho)/(1-rho*qmax);
        Q R2=rb[k]/sq(rho);
        Q qtail=alpha*(R2+data.z[k]*B+(vertex(A)+rho*B)*(dmax[k]+rho*R2));
        Aff direct=data.box[k]*A+alpha*R[k];

        Q shift=abs(2*w*(dh.full()-a*H[k].full()+D*change)*R[k].full())+
            abs(coeff*(diff.full()+D*tail))/(2*den[k]);
        Q local=4*w*f(201,100)+sq(coeff)/(den[k]);
        if(i!=j){
            assert(vertex(direct)<f(44,100)&&qtail<17&&shift<17&&local<22);
            for(int p:{i,j}){
                bool cross=p<4&&j>=4;
                Q mult=cross?tau:Q(1);
                row[p]-=mult*direct;
                rowErr[p]+=mult*qtail;
                rowShift[p]+=mult*shift;
                rowLocal[p]+=sq(mult)*local;
            }
        }
    }
    assert(contains0(loss.base+kappa*y+data.S));
    assert(abs(loss.range())<rho*f(72,10)&&pen<350);
    assert(kappa/sq(end)-350>9000);
    assert(4*gain*9000>sq(f(72,10)));
    for(int i=0;i<7;i++){
        assert(vertex(row[i])<f(44,100)&&rowErr[i]<17&&rowLocal[i]<22);
        assert(rowShift[i]+(i<4)<17);
    }
    for(int k=0;k<20;k++)if(edges[k].second<4)assert(data.box[k]<f(1,10));
}
void cover(Data b,Data d,Q rho,Q end){
    for(int i=0;i<7;i++){
        Q width=mode==Face?f(1,100):f(2,100);
        Q lo=b.m[i]*(1-width),hi=b.m[i]*(1+width);
        if(i>=4)assert(hi<f(481,1000));
        else {
            assert(hi+end<f(271,1000)&&f(201,100)*f(271,1000)*f(481,1000)<sq(f(52,100)));
            assert(hi<f(26,100));
            lo=lo*(1-end);
            hi=hi+end*(f(52,100)-hi);
        }
        assert(lo>d.m[i]*(1-rho)&&hi<d.m[i]*(1+rho));
    }
}
Point seed;
Data boundary;
Point approximate(Q t){
    tau=t;
    Point x=seed;if(mode==Contact)x[32]=mid(f(65,10000));
    for(int k=0;k<7;k++){
        auto sys=evaluateRoot(x);
        auto step=mult(inverse(sys.jac),sys.value);
        for(int i=0;i<n;i++)x[i]=mid(x[i]-step[i]);
    }
    return x;
}
Q norm(const Point& a){
    Q m;
    for(auto x:a)m=max(m,abs(x));
    return m;
}
struct Segment{
    Point left,right;
    Q slope,bend,eps,a,b;
};
// Independent ordered-cost Lagrangian with fixed multipliers.
// Its second derivative here is along a straight line, without acceleration.
void ordered(const Data& d,const Point& velocity,AD y,AD eps,Segment& result){
    AD t(tau),M(d.M),q[7][7],mass[7],circle,lag,total[2],cross;
    t.r=1;M.r=velocity[28];M.d[21]=1;t.d[20]=1;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        AD u(d.box[k]);u.r=velocity[k];u.d[k]=1;q[i][j]=q[j][i]=u;
    }
    map<Vec,AD> label,cost;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        auto a=q[i][j];
        if(i<4&&j>=4)cross+=a;
        mass[i]+=i<4&&j>=4?t*a:a;
        label[delta(i,j)]+=i>=4&&j>=4?t*a:a;
    }
    for(int i=0;i<7;i++){
        AD row,en,loop;
        total[i>=4]+=mass[i];
        for(int j=0;j<7;j++)if(W[i][j]){
            Vec w=delta(i,j);
            AD z=(1+t)*sq(q[i][j])/(mass[i]*mass[j]*label[w]);
            row+=z;cost[w]+=z;en+=sq(z);if(i==j)loop=z;
        }
        if(i==5)assert(row.v<M.v);else assert(contains0(row.v-M.v));
        lag+=AD(d.price[i])*(row-M);
        circle+=loop/(1-en/(2*sq(M)));
    }
    assert(contains0(circle.v-M.v));
    for(auto &[w,z]:cost){
        if(!w[2]&&abs(w[0])+abs(w[1])==1)assert(contains0(z.v-M.v));
        else assert(z.v<M.v);
    }
    for(int i=0;i<2;i++){
        Vec w{};w[i]=1;
        lag+=AD(d.price[7+i])*(cost[w]-M);
        assert(contains0(total[i].v-1));
        lag-=AD(d.box[29+i])*(total[i]-1);
    }
    lag+=AD(g)*(1+t)*label[Vec{}]*(circle-M);
    lag-=AD(d.box[31])*cross;
    if(mode==Face)lag+=AD(d.box[32])*(mass[5]-AD(cap));
    for(int i=0;i<20;i++)assert(contains0(lag.d[i]));
    Q den=-lag.d[21];assert(den>1&&contains0(lag.d[20]-d.S));
    Q slope=(lag.d[20]+d.box[31]*y.r)/(den*eps.r);
    Q bend=((lag.s+d.box[31]*y.s)/den-slope*eps.s)/sq(eps.r);
    assert(contains0(slope-result.slope)&&contains0(bend-result.bend));
    for(auto a:{slope,result.slope})assert(a>f(34,100)&&a<f(36,100));
    for(auto a:{bend,result.bend})assert(a>f(-16,10)&&a<f(-12,10));
    result.bend=Q(max(bend.lo(),result.bend.lo()),min(bend.hi(),result.bend.hi()));


}
// Independent path checks at fixed epsilon and fixed total cross mass.
// The singleton price has a removable singularity at zero.
void paths(const Data& d,bool leak){
    AD q[7][7],mass[7],circle;
    map<Vec,AD> label,cost;
    Q h=f(1,10000000),step(0,h.hi());
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        Q dir=leak?Q(i==j&&(i==0||i==3)?-1:0):ball(1);
        AD a(d.box[k]+step*dir);a.r=dir;
        assert(a.v>0);
        q[i][j]=q[j][i]=a;
    }
    if(leak){q[0][3].v=step;q[0][3].r=1;q[3][0]=q[0][3];}
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        AD a=q[i][j];
        mass[i]+=i<4&&j>=4?AD(tau)*a:a;
        label[delta(i,j)]+=i>=4&&j>=4?AD(tau)*a:a;
    }
    Q bound;
    auto test=[&](AD z,bool tight){
        if(!tight)assert(z.v<d.M);
        bound=max(bound,leak?abs(z.r):abs(z.s)/2);
    };
    for(int i=0;i<7;i++){
        AD row,energy,loop;
        for(int j=0;j<7;j++){
            Vec w=delta(i,j);AD z;
            if(W[i][j])z=AD(1+tau)*sq(q[i][j])/(mass[i]*mass[j]*label[w]);
            else if(leak&&min(i,j)==0&&max(i,j)==3)
                z=AD(1+tau)*q[i][j]/(mass[i]*mass[j]);
            else continue;
            row+=z;energy+=sq(z);cost[w]+=z;
            if(i==j)loop=z;
        }
        test(row,i!=5);
        assert(energy.v<2*sq(d.M));
        circle+=loop/(1-energy/AD(2*sq(d.M)));
    }
    for(auto &[w,z]:cost)test(z,!w[2]&&abs(w[0])+abs(w[1])==1);
    test(circle,true);
    assert(bound<(leak?Q(16):Q(300000)));
}
Segment run(int index,int parts,bool after){
    Q a=after?hit:Q(0),b=after?f(1,100):hit;
    Q left=a+(b-a)*f(index,parts),right=a+(b-a)*f(index+1,parts);

    Q center=mid((left+right)/2),I(left.lo(),right.hi());
    Point x=approximate(center);
    auto sys=evaluateRoot(x);
    Mat B=inverse(sys.jac);
    auto v=mult(B,sys.first);
    for(auto &a:v)a=mid(-a);
    Q radius=f(1,100000000);
    Point box;Segment result;result.a=left;result.b=right;
    for(int k=0;k<n;k++){
        result.left[k]=x[k]+v[k]*(left-center);
        result.right[k]=x[k]+v[k]*(right-center);
        box[k]=x[k]+v[k]*(I-center)+ball(radius);
    }
    tau=I;
    Data d;
    auto full=evaluateRoot(box,&d,v);d.box=box;
    Mat H;
    Q q;
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){
            Q a=i==j;
            for(int k=0;k<n;k++)a-=B[i][k]*full.jac[k][j];
            H[i][j]=a;
        }
        Q sum;for(auto a:H[i])sum+=abs(a);q=max(q,sum);
    }
    auto defect=mult(B,full.first);
    Q err=norm(mult(B,sys.value))+abs(I-center)*norm(defect);
    assert(q<f(1,2)&&err<radius/4);
    auto solve=[&](Point a){
        Point w;
        for(auto &z:w)z=ball(norm(a)/(1-q));
        for(int l=0;l<5;l++){
            w=mult(H,w);
            for(int i=0;i<n;i++)w[i]-=a[i];
        }
        return w;
    };
    auto dv=solve(defect);
    for(int i=0;i<n;i++)v[i]+=dv[i];
    auto second=solve(mult(B,evaluateRoot(box,nullptr,v).second));
    Point vc=mult(B,sys.first);
    for(auto &a:vc)a=mid(-a);
    Point small=x;
    for(auto &a:small)a+=ball(norm(mult(B,sys.value))/(1-q));
    tau=center;
    auto correction=solve(mult(B,evaluateRoot(small,nullptr,vc).first));
    tau=I;
    for(int k=0;k<n;k++)v[k]=vc[k]+correction[k]+second[k]*(tau-center);
    second=solve(mult(B,evaluateRoot(box,nullptr,v).second));
    AD t(tau),y;t.r=1;
    for(int i=0;i<20;i++)if(edges[i].first<4&&edges[i].second>=4){
        AD cell(box[i]);cell.r=v[i];cell.s=second[i];y+=cell;
    }
    AD eps=t/(1-t*y);
    result.slope=v[28]/eps.r;
    result.bend=(second[28]-result.slope*eps.s)/sq(eps.r);
    result.eps=eps.v;ordered(d,v,y,eps,result);

    for(int i=0;i<7;i++){
        Q mass;
        for(int k=0;k<20;k++){
            auto [a,b]=edges[k];
            if(b==i||(a==i&&(i>=4||b<4)))mass+=box[k];
        }
        if(i<4)mass/=1-tau*y.v;
        if(mode==Free)assert(abs(mass/boundary.m[i]-1)<f(2,100));
        if(i!=5)assert(abs(mass/boundary.m[i]-1)<f(1,100));
        if(i==5){
            Q dm;
            for(int k=0;k<20;k++)if(edges[k].first==5||edges[k].second==5)dm+=v[k];
            if(mode==Free)assert(dm>f(23,100));
            else assert(contains0(dm)&&v[32]>f(36,100));
        }
    }
    assert(eps.r>f(99,100)&&eps.r<f(101,100));
    if(after&&index==parts-1&&parts>1)assert(eps.v>f(1,100));
    Q end=f(1004,100000);
    assert(eps.v<end&&d.M<f(201,100));
    for(int i=0;i<29;i++)assert(box[i]>0);
    Q rho=mode==Face?f(25,1000):f(36,1000);
    cover(boundary,d,rho,end);
    paths(d,false);paths(d,true);curvature(d,rho,end);
    return result;
}
// #8280 decimal coordinate bins coarsened to 1e-13.
const long bins[]={933639631098,835126178775,771901601971,951656204780,839010323506,18923865510,824403757773,334559591593,431552722822,780742414698,826231272410,862878249237,893434277812,482330787452,1092864844706,910154249199,1416792083295,174089478427,70038899655,876097656677,1852591278830,2022560363290,2087202712632,1382806779916,828197745348,95660599495,437597203194,869273054495,19980559619682,-25072061534664};
void upward(){
    static_assert(numeric_limits<double>::is_iec559&&sizeof(long)==8);
    assert(fesetround(FE_UPWARD)==0);
    assert((_mm_getcsr()&0xe040)==0x4000);
    feclearexcept(FE_ALL_EXCEPT);
}
int main(){
    upward();
    seed=initial();
    Point root{};
    for(int i=0;i<30;i++)root[i]=Q(f(bins[i],10000000000000L).lo(),f(bins[i]+1,10000000000000L).hi());
    tau=0;
    evaluateRoot(root,&boundary);
    cap=boundary.m[5]*f(101,100);mode=Contact;
    Point z=approximate(0);auto sys=evaluateRoot(z);Mat B=inverse(sys.jac);
    Q rad=f(1,100000000000L);
    for(auto &x:z)x+=ball(rad);
    auto jac=evaluateRoot(z).jac;
    for(int i=0;i<n;i++){
        Q sum;
        for(int j=0;j<n;j++){
            Q a=i==j;
            for(int k=0;k<n;k++)a-=B[i][k]*jac[k][j];
            sum+=abs(a);
        }
        assert(sum<f(1,2));
    }
    assert(norm(mult(B,sys.value))<rad/4);
    hit=z[32];z[32]=0;Q y;
    for(int k=0;k<20;k++)if(edges[k].first<4&&edges[k].second>=4)y+=z[k];
    Q eps=hit/(1-hit*y);
    assert(eps>f(653989044,100000000000L)&&eps<f(653989048,100000000000L));
    assert(z[28]>f(20003599980L,10000000000L)&&z[28]<f(20003599982L,10000000000L));
    mode=Free;
    for(bool after:{false,true}){
        int count=after?2400:4500;
        vector<Segment> sections(count);
        #pragma omp parallel
        {
            upward();mode=Free;
            #pragma omp for schedule(static)
            for(int i=0;i<count;i++)sections[i]=run(i,count,after);
            assert(!fetestexcept(FE_OVERFLOW|FE_DIVBYZERO|FE_INVALID));
        }
        for(int i=0;i<count;i++)for(int k=0;k<n;k++){
            Q prev=i?sections[i-1].right[k]:(after?z[k]:root[k]);
            assert(abs(prev-sections[i].left[k])<f(1,200000000));
        }
        if(!after)for(int k=0;k<n;k++)assert(abs(z[k]-sections.back().right[k])<f(1,200000000));
    }
    Q K=f(31,10),r=f(5,1900);
    assert(1+f(67,100)*sq(f(101,100))*(3+r)/(1-2*r-sq(r))<K);
    Q det=f(4,1000)*9000-sq(f(36,10));
    assert(K*9000<sq(Q(35))*det);
    auto cost=[&](Q b){return K*(22+(9000*sq(b)+f(72,10)*b*17+f(4,1000)*sq(Q(17)))/det);};
    assert(cost(f(44,100))<sq(Q(18)));
    assert(cost(f(44,100)+17*f(36,1000))<sq(Q(38)));
    assert(f(1022,1000)*(38+16*f(71,1000))<40);
    assert(f(1022,1000)*18<19&&f(1022,1000)*(16+17*sq(Q(35)))<22000);
    cout<<"6900 free-branch intervals, arbitrary supports, excess <= .005\n";
    cout<<"Mass-direction reserve .004, omission margin .2, residual factor 3.1\n";
    cout<<"Entry coefficients .44, 17, 17, 22 including reconstructed loops\n";
    cout<<"Independent paths through 1e-7: quadratic factor 300000, singleton factor 16\n";
}
