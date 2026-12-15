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
Q g,hit;
thread_local bool terminal=false;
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
    AD tau(::tau);tau.r=1;if(terminal)tau=u[32];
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
    res[32]=u[32];
    if(terminal){
        AD y;
        for(int k=0;k<20;k++)if(edges[k].first<4&&edges[k].second>=4)y+=u[k];
        res[32]=tau*(100+y)-1;
    }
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
Q ball(Q a){return Q(-a.hi(),a.hi());}
Point seed;
Data boundary;
Point approximate(Q t){
    tau=t;
    Point x=seed;if(terminal)x[32]=mid(f(1,100));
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

    for(int i=0;i<20;i++)assert(contains0(lag.d[i]));
    Q den=-lag.d[21];assert(den>1&&contains0(lag.d[20]-d.S));
    Q slope=(lag.d[20]+d.box[31]*y.r)/(den*eps.r);
    Q bend=((lag.s+d.box[31]*y.s)/den-slope*eps.s)/sq(eps.r);
    assert(contains0(slope-result.slope)&&contains0(bend-result.bend));
    for(auto a:{slope,result.slope})assert(a>f(34,100)&&a<f(36,100));
    for(auto a:{bend,result.bend})assert(a>f(-16,10)&&a<f(-12,10));
    result.bend=Q(max(bend.lo(),result.bend.lo()),min(bend.hi(),result.bend.hi()));


}
struct J{
    Q v,r;
    J(long x=0):v(x){}
    J(Q x,Q y=0):v(x),r(y){}
};
J operator+(J a,J b){return {a.v+b.v,a.r+b.r};}
J operator-(J a,J b){return {a.v-b.v,a.r-b.r};}
J operator*(J a,J b){return {a.v*b.v,a.v*b.r+a.r*b.v};}
J operator/(J a,J b){Q v=a.v/b.v;return {v,(a.r-v*b.r)/b.v};}
J& operator+=(J& a,J b){return a=a+b;}
J& operator-=(J& a,J b){return a=a-b;}
J sq(J a){return a*a;}
using Form=array<J,28>;
struct Factor{
    J value;
    Form grad{};
    void add(int i,J q,J weight){value+=q*weight;grad[i]+=weight;}
    Form logGrad(){
        Form l;
        for(int i=0;i<28;i++)l[i]=grad[i]/value;
        return l;
    }
};
using Grid=array<array<J,30>,30>;
struct Model{
    Grid K{};
    J D,eps;
    Form leak{},charge{};
};
vector<pair<int,int>> cells;
Model chart(const Point& box,const Point& velocity){
    Model out;
    auto &K=out.K;
    J x[33],q[28],p[9],t(tau,1),y;
    for(int i=0;i<33;i++)x[i]=J(box[i],velocity[i]);
    for(int i=0;i<9;i++)if(i!=5)p[i]=x[20+i-(i>5)];
    for(int k=0;k<20;k++)if(cells[k].first<4&&cells[k].second>=4)y+=x[k];
    J M=x[28],eps=t/(1-t*y);
    out.eps=eps;
    Factor N,m[7],tot[2];
    map<Vec,Factor> label;
    N.value=1+eps;
    for(int k=0;k<28;k++){
        auto [i,j]=cells[k];
        if(k<20)q[k]=j<4?x[k]/(1-t*y):x[k];
        bool cross=i<4&&j>=4;
        if(cross)N.add(k,q[k],eps);
        m[j].add(k,q[k],1);
        if(i!=j)m[i].add(k,q[k],cross?eps:J(1));
        tot[j>=4].add(k,q[k],i==j||cross?1:2);
        label[delta(i,j)].add(k,q[k],i>=4?eps:J(1));
    }
    J c=J(g)*(1+t)*label[Vec{}].value*(1-t*y);
    Form logs[7],nlog=N.logGrad(),dz[20],dE[7]{};
    J z[20],b[7],loop[7],eta[7];
    int loops[7]{};
    for(int i=0;i<7;i++){logs[i]=m[i].logGrad();b[i]=1;}
    for(int k=0;k<20;k++){
        auto [i,j]=cells[k];auto &d=label[delta(i,j)];
        auto l=d.logGrad();
        z[k]=N.value*sq(q[k])/(m[i].value*m[j].value*d.value);
        for(int a=0;a<28;a++)
            dz[k][a]=z[k]*(nlog[a]+(a==k?2/q[k]:J(0))-logs[i][a]-logs[j][a]-l[a]);
        auto add=[&](int u){
            b[u]-=sq(z[k])/(2*sq(M));
            for(int a=0;a<20;a++)dE[u][a]+=z[k]*dz[k][a]/sq(M);
        };
        add(i);if(i!=j)add(j);else{loop[i]=z[k];loops[i]=k;}
    }
    auto outer=[&](const Form &a,const Form &b,J scale){
        for(int i=0;i<20;i++){
            J temp=scale*a[i];
            for(int j=0;j<=i;j++)K[i][j]+=temp*b[j];
        }
    };
    for(int i=0;i<7;i++){
        eta[i]=c*loop[i]/(sq(M)*sq(b[i]));
        outer(dz[loops[i]],dE[i],c/sq(b[i]));
        outer(dE[i],dz[loops[i]],c/sq(b[i]));
        outer(dE[i],dE[i],2*c*loop[i]/(b[i]*sq(b[i])));
    }
    out.D=c;
    for(auto price:p)out.D+=price;
    Form gradient{};
    for(int k=0;k<20;k++){
        auto [i,j]=cells[k];Vec w=delta(i,j);
        J E=eta[i]+(i==j?J(0):eta[j]);
        J P=p[i]+(i==j?c/b[i]:p[j]);
        auto row=[&](int u){
            if(u==5)return;
            for(int a=0;a<20;a++)K[20+u-(u>5)][a]+=dz[k][a];
        };
        row(i);if(i!=j)row(j);
        if(!w[2]&&abs(w[0])+abs(w[1])==1){
            int h=abs(w[1]);P+=p[7+h];
            for(int a=0;a<20;a++)K[26+h][a]+=dz[k][a];
        }
        J B=P+E*z[k],amount=B*z[k];
        out.D+=E*sq(z[k])/M;
        for(int a=0;a<28;a++)gradient[a]+=B*dz[k][a];
        outer(dz[k],dz[k],E+B/z[k]);
        outer(nlog,nlog,J(0)-amount);
        outer(logs[i],logs[i],amount);outer(logs[j],logs[j],amount);
        auto l=label[w].logGrad();outer(l,l,amount);
        K[k][k]-=2*amount/sq(q[k]);
    }
    for(int a=0;a<20;a++)for(int i=0;i<2;i++)K[28+i][a]=tot[i].grad[a];
    for(int a=0;a<30;a++)for(int j=0;j<a;j++)K[j][a]=K[a][j];
    for(int k=0;k<28;k++){
        auto [i,j]=cells[k];
        J v=gradient[k]-gradient[loops[0]]*tot[0].grad[k]-gradient[loops[4]]*tot[1].grad[k];
        if(k<20){assert(contains0(v.v));continue;}
        assert(label[delta(i,j)].value.v.hi()==0);
        out.leak[k]=v;
        out.charge[k]=(p[i]+p[j])*N.value/(m[i].value*m[j].value);
    }
    return out;
}
// Taylor series in s, dual derivative in the conditional share.
// Also propagate retained gradients of the constant and linear terms.
struct Series {
    J c[4];
    Q dx[20],ds[20];
    Series(long a=0){c[0]=a;}
    Series(Q a){c[0]=a;}
};
Series operator+(const Series&a,const Series&b){
    Series z;
    for(int i=0;i<4;i++)z.c[i]=a.c[i]+b.c[i];
    for(int i=0;i<20;i++){z.dx[i]=a.dx[i]+b.dx[i];z.ds[i]=a.ds[i]+b.ds[i];}
    return z;
}
Series operator-(const Series&a,const Series&b){
    Series z;
    for(int i=0;i<4;i++)z.c[i]=a.c[i]-b.c[i];
    for(int i=0;i<20;i++){z.dx[i]=a.dx[i]-b.dx[i];z.ds[i]=a.ds[i]-b.ds[i];}
    return z;
}
Series operator*(const Series&a,const Series&b){
    Series z;
    for(int i=0;i<4;i++)for(int j=0;j<=i;j++)z.c[i]+=a.c[j]*b.c[i-j];
    for(int i=0;i<20;i++){
        z.dx[i]=a.dx[i]*b.c[0].v+a.c[0].v*b.dx[i];
        z.ds[i]=a.ds[i]*b.c[0].v+a.c[0].v*b.ds[i]+a.dx[i]*b.c[1].v+a.c[1].v*b.dx[i];
    }
    return z;
}
Series operator/(const Series&a,const Series&b){
    Series z;
    for(int i=0;i<4;i++){
        J t=a.c[i];
        for(int j=0;j<i;j++)t=t-z.c[j]*b.c[i-j];
        z.c[i]=t/b.c[0];
    }
    for(int i=0;i<20;i++){
        z.dx[i]=(a.dx[i]-z.c[0].v*b.dx[i])/b.c[0].v;
        z.ds[i]=(a.ds[i]-z.c[0].v*b.ds[i]-z.dx[i]*b.c[1].v-z.c[1].v*b.dx[i])/b.c[0].v;
    }
    return z;
}
Series& operator+=(Series&a,const Series&b){return a=a+b;}
Series sq(const Series&a){return a*a;}
struct Expansion { Series F; array<Series,10> G; };
Expansion direct(const Point& box,Q eps,const Point& dir,Q linear,Q quad,Q rho,Q share,const Point& acc={}){
    Expansion out;
    auto &F=out.F;auto &G=out.G;
    Series q[7][7],m[7],N(1+eps),B(box[28]),circle;
    B.c[1]=linear;B.c[2]=quad;
    Q y;
    for(int k=0;k<20;k++)if(cells[k].first<4&&cells[k].second>=4)y+=box[k];
    for(int k=0;k<20;k++){
        auto [i,j]=cells[k];
        Series x(j<4?box[k]/(1-tau*y):box[k]);
        x.dx[k]=1;x.c[1]=dir[k];x.c[2]=acc[k];q[i][j]=q[j][i]=x;
    }
    J b(share,1);
    q[2][4].c[1]=q[4][2].c[1]=rho*b;
    q[3][5].c[1]=q[5][3].c[1]=rho*(1-b);
    map<Vec,Series> labels,cost;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        auto &x=q[i][j];
        if(i<4&&j>=4){N+=eps*x;m[i]+=eps*x;}
        else{m[i]+=x;G[8+(i>=4)]+=x;}
        labels[delta(i,j)]+=i>=4&&j>=4?eps*x:x;
    }
    for(int i=0;i<7;i++){
        Series row,en,loop;
        for(int j=0;j<7;j++){
            Series z;
            Vec w=delta(i,j);
            if(W[i][j])z=N*sq(q[i][j])/(m[i]*m[j]*labels[w]);
            else if((min(i,j)==2&&max(i,j)==4)||(min(i,j)==3&&max(i,j)==5)){
                Series a;
                a.c[1]=rho*sq(min(i,j)==2?b:1-b);
                z=N*a/(m[i]*m[j]);
            }else continue;
            row+=z;en+=sq(z);cost[w]+=z;if(i==j)loop=z;
        }
        circle+=loop/(1-en/(2*sq(B)));
        if(i!=5)G[i-(i>5)]=row-B;
    }
    for(int k=0;k<2;k++){
        Vec w{};w[k]=1;G[6+k]=cost[w]-B;G[8+k]=G[8+k]-1;
    }
    for(int k=0;k<8;k++)F+=box[20+k]*G[k];
    Q c=g*(1+tau)*(1-tau*y)*labels[Vec{}].c[0].v;
    F+=c*(circle-B);
    return out;
}
void nextTerms(const Point& box,const Model& model,const Mat& B,const Mat& H,Q normH,
               const Point& col,Q share,Q loss,Q cost,bool sample){
    Q alpha=col[19]/(2*model.D.v),eps=model.eps.v;
    auto entry=direct(box,eps,col,0,alpha,0,0);
    Q cubic=entry.F.c[3].v;
    for(int i=0;i<10;i++){
        assert(contains0(entry.G[i].c[1].v));
        cubic+=col[20+i]*entry.G[i].c[2].v;
    }
    assert(contains0(entry.F.c[2].v));
    Q shift=-cubic/alpha;
    auto leak=direct(box,eps,{},1,0,loss,share);
    Point rhs{};
    for(int i=0;i<20;i++){
        rhs[i]=-leak.F.ds[i];
        Q t=entry.F.ds[i]-(i==19);
        for(int j=0;j<10;j++){
            assert(contains0(entry.G[j].dx[i]-model.K[20+j][i].v));
            t+=col[20+j]*entry.G[j].dx[i];
        }
        assert(contains0(t));
    }
    for(int i=0;i<10;i++)rhs[20+i]=-leak.G[i].c[1].v;
    auto a=mult(B,rhs);
    Point w{};
    for(auto &z:w)z=ball(norm(a)/(1-normH));
    for(int it=0;it<8;it++){
        w=mult(H,w);
        for(int j=0;j<30;j++)w[j]+=a[j];
    }
    auto path=direct(box,eps,w,1,0,loss,share);
    Q derivative=path.F.c[2].r;
    for(int j=0;j<10;j++){
        assert(contains0(path.G[j].c[1].v));
        derivative+=w[20+j]*path.G[j].c[1].r;
    }
    Q change=-derivative/(2*loss*(model.charge[24].v+model.charge[27].v));
    Q quadratic=leak.F.c[2].v;
    for(int j=0;j<30;j++)quadratic-=w[j]*rhs[j]/2;
    assert(contains0(quadratic-path.F.c[2].v));
    Q mass=-quadratic/cost;
    assert(shift>f(15,100)&&shift<f(23,100));
    assert(mass>200&&mass<265);
    assert(change> -41&&change< -33);
    if(sample){
        // Alternate check: solve for a retained second coefficient and
        // substitute it into the ordered series, including the circle.
        Point r{};
        for(int i=0;i<10;i++)r[20+i]=-entry.G[i].c[2].v;
        auto f0=mult(B,r);
        Point y{};
        for(auto &z:y)z=ball(norm(f0)/(1-normH));
        for(int it=0;it<8;it++){
            y=mult(H,y);
            for(int j=0;j<30;j++)y[j]+=f0[j];
        }
        Q amount=(shift*alpha-y[19])/col[19];
        for(int i=0;i<20;i++)y[i]+=amount*col[i];
        auto check=direct(box,eps,col,0,alpha,0,0,y);
        for(auto &v:check.G)assert(contains0(v.c[2].v));
        assert(contains0(check.F.c[3].v)&&abs(check.F.c[3].v)<f(1,100000));
        for(int i=0;i<20;i++){
            Q t=path.F.ds[i];
            for(int j=0;j<10;j++)t+=w[j+20]*path.G[j].dx[i];
            assert(contains0(t));
        }
        long e=terminal?185707:196418,m=terminal?256232292:209479489,
             d=terminal?-38785757:-34769245;
        assert(shift>f(e,1000000)&&shift<f(e+2,1000000));
        assert(mass>f(m,1000000)&&mass<f(m+1,1000000));
        assert(change>f(d,1000000)&&change<f(d+1,1000000));
        cout<<"next terms, lower endpoints in millionths (widths 2,1,1): "<<e<<" "<<m<<" "<<d<<"\n";
    }
}
void limits(const Point& box,const Point& velocity,bool sample=false,const Point& small={},Q center=0){
    Q scale=tau;
    tau=sample?scale:center;
    auto base=chart(sample?box:small,{});
    tau=scale;
    auto model=chart(box,velocity);
    auto &K=model.K;
    Mat A{};
    for(int i=0;i<30;i++)for(int j=0;j<30;j++)A[i][j]=mid(K[i][j].v);
    for(int i=30;i<n;i++)A[i][i]=1;
    auto B=inverse(A);
    Mat H{};
    Q normH;
    for(int i=0;i<30;i++){
        Q sum;
        for(int j=0;j<30;j++){
            Q a=i==j;
            for(int k=0;k<30;k++)a-=B[i][k]*K[k][j].v;
            H[i][j]=a;sum+=abs(a);
        }
        normH=max(normH,sum);
    }
    assert(model.D.v>1);
    assert(normH<f(1,2));
    Point column;J best;
    for(int i=0;i<20;i++){
        Point a{},w{};
        for(int j=0;j<30;j++)a[j]=B[j][i];
        for(auto &z:w)z=ball(norm(a)/(1-normH));
        for(int it=0;it<7;it++){
            w=mult(H,w);
            for(int j=0;j<30;j++)w[j]+=a[j];
        }
        J u(w[i]);
        for(int j=0;j<30;j++)for(int k=0;k<30;k++)u.r-=w[j]*w[k]*K[j][k].r;
        J sqmax=2*model.D*u;
        if(i==19){
            best=sqmax;column=w;
            assert(best.v>f(54,100));
            if(!sample)assert(best.r>2);
        }else assert(sqmax.v<f(42,100));
    }
    J u=model.charge[24],v=model.charge[27],l=model.leak[24],r=model.leak[27];
    J b=(2*v+r-l)/(2*(u+v)),cost=u*sq(b)+v*sq(1-b)+l*b+r*(1-b);
    J L=model.D/cost;
    assert(cost.v>0&&cost.v<f(1,2)&&b.v>f(55,100)&&b.v<f(58,100));
    if(!sample)assert(L.r>3&&b.r<0);
    for(int k=20;k<28;k++)if(k!=24&&k!=27)
        assert(model.charge[k].v+model.leak[k].v>f(8,10));
    // Enclose K^{-1} e by solving for the correction to a point proposal.
    Point proposal{},res{};
    for(int j=0;j<30;j++)proposal[j]=B[j][19];
    for(int j=0;j<30;j++){
        Q d;
        res[j]=j==19;
        for(int k=0;k<30;k++){
            res[j]-=base.K[j][k].v*proposal[k];
            d+=model.K[j][k].r*proposal[k];
        }
        if(!sample)res[j]-=(tau-center)*d;
    }
    Point corr=mult(B,res),step{};
    for(auto &a:step)a=ball(norm(corr)/(1-normH));
    for(int it=0;it<8;it++){
        step=mult(H,step);
        for(int j=0;j<30;j++)step[j]+=corr[j];
    }
    for(int j=0;j<30;j++)column[j]=proposal[j]+step[j];

    if(sample){
        long e=terminal?76531954:74459784,d=terminal?269705074:265198891,t=terminal?55861324:57019021;
        long den=100000000;
        assert(best.v>sq(f(e,den))&&best.v<sq(f(e+1,den)));
        assert(L.v>f(d,den)&&L.v<f(d+1,den));
        assert(b.v>f(t,den)&&b.v<f(t+1,den));

        cout<<"epsilon "<<(terminal?".01":"0")<<" floors at 1e8 (entry, omitted, share): "<<e<<" "<<d<<" "<<t<<"\n";
    }
    nextTerms(box,model,B,H,normH,column,b.v,L.v,cost.v,sample);
}
Segment run(int index,int parts){
    Q a=0,b=f(1,100);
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
        assert(abs(mass/boundary.m[i]-1)<f(2,100));
    }
    assert(eps.r>f(99,100)&&eps.r<f(101,100));
    if(index==parts-1&&parts>1)assert(eps.v>f(1,100));
    Q end=f(1004,100000);
    assert(eps.v<end&&d.M<f(201,100));
    for(int i=0;i<29;i++)assert(box[i]>0);

    limits(box,v,false,small,center);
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
    cells=edges;
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(!W[i][j])cells.emplace_back(i,j);
    constexpr int parts=7000;
    vector<Segment> sections(parts);
    #pragma omp parallel
    {
        upward();terminal=false;
        #pragma omp for schedule(static)
        for(int i=0;i<parts;i++)sections[i]=run(i,parts);
        assert(!fetestexcept(FE_OVERFLOW|FE_DIVBYZERO|FE_INVALID));
    }
    for(int i=0;i<parts;i++)for(int k=0;k<n;k++){
        Q prev=i?sections[i-1].right[k]:root[k];
        assert(abs(prev-sections[i].left[k])<f(1,200000000));
    }
    cout<<"7000 joined slabs, dominant 66 and pair 24/35, both constants strictly increasing\n";
    for(bool end:{false,true}){
        terminal=end;
        auto x=approximate(0);
        auto sys=evaluateRoot(x);Mat B=inverse(sys.jac);
        Q rad=f(1,100000000000L);
        Point box=x;
        for(auto &a:box)a+=ball(rad);
        auto jac=evaluateRoot(box).jac;
        Mat H{};
        for(int i=0;i<n;i++){
            Q sum;
            for(int j=0;j<n;j++){
                Q a=i==j;
                for(int k=0;k<n;k++)a-=B[i][k]*jac[k][j];
                sum+=abs(a);H[i][j]=a;
            }
            assert(sum<f(1,2));
        }
        Point f0=mult(B,sys.value);
        assert(norm(f0)<rad/4);
        Point u{};
        for(auto &z:u)z=ball(rad);
        for(int it=0;it<6;it++){
            u=mult(H,u);
            for(int j=0;j<n;j++)u[j]-=f0[j];
        }
        for(int j=0;j<n;j++)box[j]=x[j]+u[j];
        tau=end?box[32]:Q(0);box[32]=0;
        bool found=false;
        for(auto &s:sections)if(end?(tau>s.a&&tau<s.b):contains0(s.a)){
            Q w=(tau-s.a)/(s.b-s.a);
            for(int k=0;k<n;k++)assert(abs(box[k]-s.left[k]-w*(s.right[k]-s.left[k]))<f(1,100000000));
            found=true;
        }
        assert(found);
        limits(box,{},true);
    }
    terminal=false;
    assert(!fetestexcept(FE_OVERFLOW|FE_DIVBYZERO|FE_INVALID));
    cout<<".15 < shift < .23, 200 < mass correction < 265, -41 < share slope < -33\n";
}
