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
    Form leak{},charge{},grad{};
    J c;
    Q rowMax;
};
vector<pair<int,int>> cells;
thread_local bool coarse=false,testing=false;
Q h(){return f(1,100000L);}
Q radX(){return coarse?20*h():f(11,10)*h();}
Q radP(){return 8*h();}
Q radO(){return 16*sq(h());}
Model chart(const Point& box,const Point& velocity,int mode=0){
    // mode 1: independent omission perturbations. mode 2: entry tube.
    // mode 3: full directional bounds. mode 4: budget only.

    Model out;
    auto &K=out.K;
    J x[33],q[28],p[9],t(tau,1),y;
    for(int i=0;i<33;i++)x[i]=J(box[i],velocity[i]);
    for(int i=0;i<9;i++)if(i!=5)p[i]=x[20+i-(i>5)];
    for(int k=0;k<20;k++)if(cells[k].first<4&&cells[k].second>=4)y+=x[k];
    
    // Modes 5 and 6 anchor x at the optimizer and differentiate in x,
    // respectively, retaining independent budgets, omissions and prices.
    if(mode){
        t.r=0;y.r=0;
        for(auto &a:p)a.r=0;
        for(int i=0;i<9;i++)if(i!=5){
            if(!coarse)p[i].v+=mode==2?ball(4*h())*velocity[20+i-(i>5)]:ball(radP());
            if(mode==6)p[i].r=0;
            if(mode==2)p[i].r=velocity[20+i-(i>5)];
            if(mode==3)p[i].r=ball(1);
            assert(p[i].v>f(8,1000));
        }
    }
    J M=x[28],eps=t/(1-t*y);
    if(mode){
        M.v+=ball(radO());
        M.r=mode==2?velocity[28]:mode==3?ball(1):mode==4?Q(1):Q();
    }
    out.eps=eps;
    Factor N,m[7],tot[2];
    map<Vec,Factor> label;
    N.value=1+eps;
    J trace;
    for(int k=0;k<28;k++){
        auto [i,j]=cells[k];
        if(k<20){
            q[k]=j<4?x[k]/(1-t*y):x[k];
            if(i==j)trace+=(i<4?J(1):eps)*q[k];
            if(mode){
                if(mode!=5)q[k].v+=mode==2&&!coarse?ball(4*h())*velocity[k]:ball(radX());
                assert(q[k].v>0);
                q[k].r=(mode==2||mode==6)?velocity[k]:mode==3?ball(1):Q();
            }
        }else if(mode==1||mode>=3)q[k]=J(Q(0,radO().hi()),mode>=4?Q(0):ball(1));
        bool cross=i<4&&j>=4;
        if(cross)N.add(k,q[k],eps);
        m[j].add(k,q[k],1);
        if(i!=j)m[i].add(k,q[k],cross?eps:J(1));
        tot[j>=4].add(k,q[k],i==j||cross?1:2);
        label[delta(i,j)].add(k,q[k],i>=4?eps:J(1));
    }
    J c=J(g)*(1+t)*trace*(1-t*y);if(mode)c.r=0;out.c=c;
    Form logs[7],nlog=N.logGrad(),dz[28]{},dE[7]{};
    J z[28],b[7],loop[7],eta[7];
    int loops[7]{};
    for(int i=0;i<7;i++){logs[i]=m[i].logGrad();b[i]=1;}
    int count=(mode==1||mode>=3)?28:20;
    J rows[7];map<Vec,J> costs;
    for(int k=0;k<count;k++){
        auto [i,j]=cells[k];
        Factor d;
        if(k<20)d=label[delta(i,j)];else d.value=1;
        auto l=d.logGrad();
        z[k]=N.value*(k<20?sq(q[k]):J(Q(0,radO().hi()),mode>=4?Q(0):ball(1)))/(m[i].value*m[j].value*d.value);
        for(int a=0;a<28;a++)
            dz[k][a]=z[k]*(nlog[a]+(a==k&&k<20?2/q[k]:J(0))-logs[i][a]-logs[j][a]-l[a]);
        rows[i]+=z[k];if(i!=j)rows[j]+=z[k];costs[delta(i,j)]+=z[k];
        auto add=[&](int u){
            b[u]-=sq(z[k])/(2*sq(M));
            for(int a=0;a<20;a++)dE[u][a]+=z[k]*dz[k][a]/sq(M);
        };
        add(i);if(i!=j)add(j);else{loop[i]=z[k];loops[i]=k;}
    }
    if(mode==1){
        if(!coarse)assert(rows[5].v<M.v);
        for(int i=0;i<7;i++)if(i!=5){
            out.rowMax=max(out.rowMax,abs(rows[i].r));
        }
        for(auto &[w,r]:costs){
            if(!w[2]&&abs(w[0])+abs(w[1])==1)out.rowMax=max(out.rowMax,abs(r.r));
            else if(!coarse)assert(r.v<M.v);
        }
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
    for(int k=0;k<count;k++){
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
        if(k<20)outer(dz[k],dz[k],E+B/z[k]);
        else{
            // z = numerator * exp(log N - log m_i - log m_j)
            Form l{};
            for(int a=0;a<20;a++)l[a]=nlog[a]-logs[i][a]-logs[j][a];
            outer(l,l,amount+E*sq(z[k]));
            out.charge[k]=B*N.value/(m[i].value*m[j].value);
        }
        outer(nlog,nlog,J(0)-amount);
        outer(logs[i],logs[i],amount);outer(logs[j],logs[j],amount);
        if(k<20){
            auto l=label[w].logGrad();outer(l,l,amount);
            K[k][k]-=2*amount/sq(q[k]);
        }
    }
    for(int a=0;a<20;a++)for(int i=0;i<2;i++)K[28+i][a]=tot[i].grad[a];
    for(int a=0;a<30;a++)for(int j=0;j<a;j++)K[j][a]=K[a][j];
    for(int k=0;k<28;k++){
        auto [i,j]=cells[k];
        J v=gradient[k]-gradient[loops[0]]*tot[0].grad[k]-gradient[loops[4]]*tot[1].grad[k];
        out.grad[k]=gradient[k];
        if(k<20){if(!mode&&!testing)assert(contains0(v.v));continue;}
        if(count==28){out.leak[k]=v;continue;}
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
Expansion direct(const Point& box,Q eps,const Point& dir,Q linear,Q quad,Q rho,Q share,const Point& travel,Q panel,Q frozen=0){
    Expansion out;
    auto &F=out.F;auto &G=out.G;
    Series q[7][7],m[7],N(1+eps),B(box[28]+ball(radO())),circle;
    if(frozen>0)B.c[0]=box[28];
    B.c[1]=linear;B.c[2]=quad;
    Q y;
    for(int k=0;k<20;k++)if(cells[k].first<4&&cells[k].second>=4)y+=box[k];
    for(int k=0;k<20;k++){
        auto [i,j]=cells[k];
        Series x(j<4?box[k]/(1-tau*y):box[k]);
        x.c[0].v+=panel*travel[k];x.dx[k]=1;x.c[1]=dir[k];q[i][j]=q[j][i]=x;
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
    for(int k=0;k<8;k++)F+=(box[20+k]+panel*travel[20+k])*G[k];
    Q c=g*(1+tau)*(1-tau*y)*labels[Vec{}].c[0].v;
    if(frozen>0)c=frozen;
    F+=c*(circle-B);
    return out;
}
// Store the same linear form in frame and physical coordinates.
// The first half feeds outer products, the second bounds scalar increments.
using L=array<Q,40>;
L operator+(const L&a,const L&b){L r;for(int i=0;i<40;i++)r[i]=a[i]+b[i];return r;}
L operator-(const L&a,const L&b){L r;for(int i=0;i<40;i++)r[i]=a[i]-b[i];return r;}
L operator*(Q t,const L&a){L r;for(int i=0;i<40;i++)r[i]=t*a[i];return r;}
Q width(const L&a,Q rad){ Q w;for(int i=20;i<40;i++)w+=abs(a[i]);return ball(w*rad); }
void outer(Mat&T,Q c,const L&a,const L&b){
    for(int i=0;i<20;i++){
        Q v=c*a[i];
        for(int j=0;j<20;j++)T[i][j]+=v*b[j];
    }
}
L transform(L a,const Mat& U){
    L r{};
    for(int i=0;i<20;i++){
        r[i+20]=a[i];for(int j=0;j<20;j++)r[j]+=U[i][j]*a[i];
    }
    return r;
}
Q minBound(const L&r,const L&u,const L&v,Q rad,Q a,Q d){return ball(min(abs(width(r,rad)),abs(width(r+u+v,rad))+abs(a)+abs(d)));}
Mat chord(const Point& box,Model& model,Q rad,const Mat& U,const Point* point=nullptr){
    auto value=[&](const L& f){
        if(!point)return width(f,rad);
        Q t;
        for(int i=0;i<20;i++)t+=f[i]*(*point)[i];
        return t;
    };
    Q m[7],N=1+model.eps.v,q[20],y,M=box[28],c=model.c.v,eps=model.eps.v;
    L masses[7]{},total{};
    map<Vec,Q> D;
    map<Vec,L> labels;
    for(int k=0;k<20;k++)if(cells[k].first<4&&cells[k].second>=4)y+=box[k];
    for(int k=0;k<20;k++){
        auto [i,j]=cells[k];
        q[k]=j<4?box[k]/(1-tau*y):box[k];
        bool cross=i<4&&j>=4;
        Q h=cross?eps:Q(1),a=i>=4?eps:Q(1);
        if(cross){total[k]=eps;N+=eps*q[k];}
        m[j]+=q[k];masses[j][k]=1;
        if(i!=j){m[i]+=h*q[k];masses[i][k]=h;}
        D[delta(i,j)]+=a*q[k];labels[delta(i,j)][k]=a;
    }
    total=transform(total,U);
    for(auto &a:masses)a=transform(a,U);
    for(auto &e:labels)e.second=transform(e.second,U);
    L n=(1/N)*total,dz[20]{},db[7]{},rows[8]{};
    Q dn=value(n),b[7],z[20],eta[7],p[9];int loop[7]{};
    for(int i=0;i<7;i++)b[i]=1;
    for(int i=0;i<9;i++)if(i!=5)p[i]=box[20+i-(i>5)];
    for(int k=0;k<20;k++){
        auto [i,j]=cells[k];Vec w=delta(i,j);
        z[k]=N*sq(q[k])/(m[i]*m[j]*D[w]);
        b[i]-=sq(z[k])/(2*sq(M));
        if(i==j)loop[i]=k;else b[j]-=sq(z[k])/(2*sq(M));
    }
    for(int i=0;i<7;i++)eta[i]=c*z[loop[i]]/(sq(M)*sq(b[i]));
    Mat H{};
    for(int k=0;k<20;k++){
        auto [i,j]=cells[k];Vec w=delta(i,j);
        L x{};x[k]=1/q[k];x=transform(x,U);
        L u=(1/m[i])*masses[i],v=(1/m[j])*masses[j],l=(1/D[w])*labels[w];
        Q a=ball(min(abs(width(u,rad)),max(40*h(),2*rad))),d=ball(min(abs(width(v,rad)),max(40*h(),2*rad))),e=width(l,rad);
        if(point){a=value(u);d=value(v);e=value(l);}
        // G is the new denominator-to-N ratio divided by the old one.
        // g represents G-1 and base is its linearization.
        L base=u+v+l-n;
        L g=(1/(1+dn))*(base+d*u+(a+d+a*d)*l);
        Q G=(1+a)*(1+d)*(1+e)/(1+dn);
        L r=x-g;
        Q E=eta[i]+(i==j?Q(0):eta[j]);
        Q B=p[i]+(i==j?c/b[i]:p[j])+E*z[k];
        int axis=!w[2]&&abs(w[0])+abs(w[1])==1?6+abs(w[1]):-1;
        if(axis>=0)B+=p[1+axis];
        Q price=B*z[k];
        outer(H,price/G,r,r);
        Q f=price/(1+dn);
        outer(H,-f*(1+e),u,v);
        outer(H,-f,u+v,l);
        outer(H,f,n,base);
        dz[k]=z[k]*(2*x-base+((point?value(r):minBound(r,u,v,rad,a,d))/G)*r-(1/(1+dn))*(d*u+(a+d+a*d)*l-dn*base));
        outer(H,E/2,dz[k],dz[k]);
        L de=((z[k]+value(dz[k])/2)/sq(M))*dz[k];
        auto add=[&](int t){
            db[t]=db[t]+de;
            if(t!=5){int h=t-(t>5);rows[h]=rows[h]+dz[k];}
        };
        add(i);if(i!=j)add(j);
        if(axis>=0)rows[axis]=rows[axis]+dz[k];
    }
    for(int i=0;i<7;i++){
        auto &e=db[i];int k=loop[i];
        outer(H,c/(b[i]*(b[i]-value(e))),dz[k]+(z[k]/b[i])*e,e);
    }
    Mat out{};
    for(int i=0;i<20;i++){
        for(int j=0;j<20;j++)out[i][j]=H[i][j]+H[j][i];
        for(int j=0;j<8;j++)out[i][20+j]=out[20+j][i]=rows[j][i];
        for(int j=8;j<10;j++)for(int k=0;k<20;k++)out[20+j][i]+=model.K[20+j][k].v*U[k][i];
    }
    return out;
}
// Numerical proposal only. The spectral test verifies the actual frame.
Mat frame(Model& model,const Point& w){
    Mat C{},U{};
    for(int i=0;i<20;i++)for(int j=0;j<=i;j++){
        Q a=model.K[i][j].v;
        for(int k=0;k<10;k++)a+=model.K[k+20][i].v*model.K[k+20][j].v*w[k];
        for(int k=0;k<j;k++)a-=C[i][k]*C[j][k];
        if(i==j){
            double d=sqrt(a.get_d());C[i][i]=Q(d,d);
        }else C[i][j]=mid(a/C[j][j]);
    }
    for(int j=0;j<20;j++)for(int i=j;i>=0;i--){
        Q a=i==j;for(int k=i+1;k<=j;k++)a-=C[k][i]*U[k][j];
        U[i][j]=mid(a/C[i][i]);
    }
    return U;
}
void energy(const Point& box,Model& model,int pass){
    int scale=pass>0?10000:1200;
    Q rad=pass<0?40*h():pass==2?h():pass==1?f(16,10)*h():20*h();
    Point w{};
    Q sumw;
    for(int i=0;i<8;i++){
        Q sum;for(int j=0;j<20;j++)sum+=abs(model.K[i+20][j].v);
        w[i]=mid(scale*box[i+20]/sum);
        sumw+=w[i];
    }
    w[8]=w[9]=100;
    auto U=frame(model,w);
    Q mm,oo;
    for(int i=0;i<20;i++){
        Q t;for(int j=0;j<20;j++)t+=sq(U[i][j]);
        mm=max(mm,t);if(i!=19)oo=max(oo,t);
    }
    auto K=chord(box,model,rad,U);
    Mat E{};
    for(int i=0;i<20;i++)for(int j=0;j<20;j++){
        Q a=i==j;a-=K[i][j];
        for(int k=0;k<10;k++)a-=w[k]*K[k+20][i]*K[k+20][j];
        E[i][j]=abs(a);
    }
    Point z{};for(auto&a:z)a=1;
    for(int i=0;i<18;i++)z=mult(E,z);
    if(pass<0){assert(norm(z).hi()>1);return;}
    Q decay=pass==0?f(61,100):pass==1?f(18,100):f(13,100);
    Q power=1;for(int i=0;i<18;i++)power=power*decay;
    assert(norm(z)<power);
    assert(mm<(pass==0?f(31,100):f(26,100))&&oo<(pass==0?f(19,100):f(166,1000)));
    coarse=true;
    auto tube=chart(box,{},1),all=chart(box,{},3);
    coarse=false;
    Q ratio,go;
    for(int i=0;i<8;i++){
        Q l;
        for(int j=0;j<20;j++)l+=abs(tube.K[20+i][j].v);
        ratio=max(ratio,w[i]*(rad*l+1281*sq(h()))/box[i+20]);
        go=max(go,abs(all.grad[20+i].r)+abs(all.charge[20+i].r));
    }
    assert(sumw+200<500&&ratio<f(4,10)&&go<1300&&tube.rowMax<80&&tube.D.v<f(13,10));
    if(pass==0){
        for(int k=20;k<28;k++)if(k!=24&&k!=27)
            assert(model.leak[k].v+model.charge[k].v>f(8,10));
        // The zero chord recovers the congruence of the bordered matrix.
        Mat T=chord(box,model,0,U);
        for(int i=0;i<20;i++)for(int j=0;j<10;j++){
            Q v;
            for(int k=0;k<20;k++)v+=model.K[20+j][k].v*U[k][i];
            assert(contains0(v-T[20+j][i]));
        }
        Point d{},v{};
        for(int i=0;i<20;i++)d[i]=f((i*7+3)%17-8,16);
        v=mult(U,d);
        auto test=direct(box,model.eps.v,v,0,0,0,0,{},0);
        Q sum;
        for(int i=0;i<20;i++)for(int j=0;j<20;j++)sum+=T[i][j]*d[i]*d[j];
        assert(contains0(sum-2*test.F.c[2].v));
    }
}
// At the middle of a scale slab use point inputs to avoid subtracting
// two wide interval evaluations. No stationarity is required by the identity.
void finiteTest(Point point,Q center){
    Q saved=tau;tau=center;
    for(auto &x:point)x=mid(x);
    auto model=chart(point,{});
    Point w{};
    for(int i=0;i<10;i++)w[i]=i<8?Q(2):Q(100);
    Mat U=frame(model,w);
    for(int sign:{-1,1}){
        Point y{};
        for(int j=0;j<20;j++)y[j]=sign*f((7*j+3)%17-8,100000);
        Point x=mult(U,y);
        auto K=chord(point,model,20*h(),U,&y);
        auto initial=direct(point,model.eps.v,x,0,0,0,0,{},0,model.c.v);
        auto moved=direct(point,model.eps.v,{},0,0,0,0,x,1,model.c.v);
        Q q;
        for(int i=0;i<20;i++)for(int j=0;j<20;j++)q+=K[i][j]*y[i]*y[j]/2;
        assert(abs(q)>f(1,1000000000));
        Q residual=moved.F.c[0].v-initial.F.c[0].v-initial.F.c[1].v-q;
        assert(contains0(residual)&&abs(residual)<f(1,10000000000L));
        for(int i=0;i<10;i++){
            Q r=moved.G[i].c[0].v-initial.G[i].c[0].v;
            for(int j=0;j<20;j++)r-=K[20+i][j]*y[j];
            assert(contains0(r)&&abs(r)<f(1,10000000000L));
        }
    }
    tau=saved;
}
void limits(const Point& box,const Point& velocity,const Point& small,Q center){
    auto model=chart(box,velocity);
    if(tau.lo()<=0)energy(box,model,-1);
    if(tau.lo()<=0||tau.hi()>=.01){
        testing=true;finiteTest(small,center);testing=false;
    }
    for(int pass=0;pass<3;pass++)energy(box,model,pass);
    {
        auto tube=chart(box,{},1),all=chart(box,{},3);
        Mat A{};
        for(int i=0;i<30;i++)for(int j=0;j<30;j++)A[i][j]=mid(model.K[i][j].v);
        for(int i=30;i<n;i++)A[i][i]=1;
        auto B=inverse(A);
        Mat error{};
        auto root=chart(box,{},5);
        {
            // Integrate the Hessian with triangular weight and the active
            // gradients uniformly. Keep each shared displacement outside B.
            for(int a=0;a<20;a++){
                Point d{};d[a]=1;
                auto move=chart(box,d,6);
                for(int i=0;i<30;i++)for(int j=0;j<30;j++){
                    Q v,w;
                    for(int k=0;k<30;k++){
                        Q t=B[i][k]*move.K[k][j].r;
                        if(k<20&&j<20)v+=t;else w+=t;
                    }
                    error[i][j]+=ball(radX())*(2*v/3+w/2)+ball(radX())*(v/3+w/2);
                }
            }
        }
        Mat H{};
        Q normB,gx,go,gp,am;
        for(int i=0;i<30;i++){
            Q bs;
            for(int j=0;j<30;j++){
                Q a=i==j;
                for(int k=0;k<30;k++)a-=B[i][k]*root.K[k][j].v;
                H[i][j]=a+error[i][j];bs+=abs(B[i][j]);
            }
            normB=max(normB,bs);
            if(i<20)gx=max(gx,abs(tube.grad[i].r));
            if(i>=20){
                Q t;
                for(int j=0;j<20;j++)t+=abs(tube.K[i][j].v);
                am=max(am,t);
            }
        }
        for(int i=20;i<28;i++){
            go=max(go,abs(all.grad[i].r)+abs(all.charge[i].r));
            gp=max(gp,abs(tube.grad[i].r)+abs(tube.charge[i].r));
        }
        // Geometric series bound for the preconditioned inverse.
        Point u0{};for(auto &a:u0)a=1;
        Q geom;
        for(int it=0;it<18;it++){
            geom+=norm(u0);
            Point q{};
            for(int i=0;i<30;i++)for(int j=0;j<30;j++)q[i]+=abs(H[i][j])*u0[j];
            u0=q;
        }

        assert(norm(u0)<f(1,2)&&geom<100);
        assert(gx<300&&go<1300&&gp<300&&am<450&&tube.rowMax<80);
        assert(abs(all.D.r)<40&&tube.D.v>f(12,10)&&tube.D.v<f(13,10));
        assert(tube.charge[24].v+tube.charge[27].v>5&&tube.charge[24].v+tube.charge[27].v<7);
        for(int i=20;i<28;i++)if(i!=24&&i!=27)
        assert(tube.leak[i].v+tube.charge[i].v>f(8,10));
        J u=tube.charge[24],v35=tube.charge[27],l=tube.leak[24],r=tube.leak[27];
        J b=(2*v35+r-l)/(2*(u+v35)),k=u*sq(b)+v35*sq(1-b)+l*b+r*(1-b);
        assert(b.v>f(55,100)&&b.v<f(58,100)&&k.v>f(44,100)&&k.v<f(5,10));
        assert(abs(tube.c.v)<1);
        assert(k.v>f(4,10));
        auto solve=[&](Point rhs){
            auto a=mult(B,rhs);Point w{};
            for(auto &z:w)z=ball(200*norm(a));
            for(int it=0;it<64;it++){
                w=mult(H,w);
                for(int j=0;j<30;j++)w[j]+=a[j];
            }
            return w;
        };
        Point nn{};for(auto &t:nn)t=200*normB;
        for(int it=0;it<64;it++){
            Point t{};
            for(int i=0;i<30;i++)for(int j=0;j<30;j++)t[i]+=abs(B[i][j])+abs(H[i][j])*nn[j];
            nn=t;
        }
        Q n1;for(int i=0;i<20;i++)n1=max(n1,nn[i]);
        Q maxdiag,other;
        for(int i=0;i<20;i++){
            Point e{};e[i]=1;
            maxdiag=max(maxdiag,solve(e)[i]);if(i==18)other=maxdiag;
        }
        Q ag;for(int i=0;i<20;i++)ag=max(ag,abs(all.grad[i].r));
        assert(ag<40000&&abs(all.grad[0].r)<900&&abs(all.grad[14].r)<900);
        assert(norm(nn)<30&&n1<5&&other<f(17,100)&&maxdiag<f(33,100));

        {
            // Price-weighted bounds for the active slacks.
            Point width{};Q ratio,m;
            for(int j=0;j<8;j++)for(int k=0;k<20;k++)width[j]+=abs(tube.K[20+j][k].v)*radX()*2;
            for(int j=0;j<8;j++)width[j]+=6000*sq(h());
            Q slack;
            for(int j=0;j<8;j++){
                slack+=width[j]*(box[j+20]+radP());
                Point e{};e[j+20]=1;
                auto r=solve(e);Q q;
                for(int k=0;k<8;k++)q+=width[k]*abs(r[k+20]);
                ratio=max(ratio,q/(box[20+j]-radP()));
                for(int k=0;k<20;k++)m=max(m,abs(r[k])/(box[20+j]-radP()));
            }
            assert(ratio<f(8,10)&&m<8);
            assert(slack<f(2,1000));

        }
        auto budget=chart(box,{},4);
        for(int i=0;i<20;i++)assert(abs(budget.grad[i].r)<5);
        Q scale=tau;
        tau=center;auto midModel=chart(small,{});
        tau=scale;
        // Continue the entry extremizer in force. Bootstrap with the local inverse.
        Point wide{};
        for(int j=0;j<28;j++)wide[j]=B[j][19]+ball(f(1,100));
        wide[28]=ball(2*h());
        for(int j=0;j<20;j++)assert(abs(wide[j])<f(27,100));
        auto moving=chart(box,wide,2);
        auto Bdir=direct(box,model.eps.v,{},1,0,0,0,wide,ball(4*h()));
        Point proposal{},res{},gb{},der{},change{};
        for(int j=0;j<30;j++)proposal[j]=B[j][19];
        for(int j=0;j<30;j++){
            Q d,delta;
            res[j]=j==19;
            for(int k=0;k<30;k++){
                res[j]-=midModel.K[j][k].v*proposal[k];
                d+=model.K[j][k].r*proposal[k];
                delta+=moving.K[j][k].r*proposal[k];
            }
            res[j]-=(tau-center)*d+delta*ball(4*h());
            gb[j]=j<20?Bdir.F.ds[j]:Bdir.G[j-20].c[1].v;
        }
        Q beta=ball(2*h());
        Point rhs=res;
        for(int j=0;j<30;j++)rhs[j]-=beta*gb[j];
        auto v=solve(rhs);
        for(int j=0;j<30;j++)v[j]+=proposal[j];
        assert(norm(v)<f(13,10)&&v[19]>f(21,100)&&v[19]<f(24,100));
        for(int j=0;j<28;j++)assert(abs(v[j]-B[j][19])<f(1,100));
        for(int j=0;j<20;j++)assert(abs(v[j])<f(27,100));
        // Two whole-path refinements, then four force panels.
        for(int refine=0;refine<3;refine++){
            v[28]=ball(2*h());moving=chart(box,v,2);
            for(int j=0;j<30;j++){
                Q d,delta;
                rhs[j]=j==19;
                for(int k=0;k<30;k++){
                    rhs[j]-=midModel.K[j][k].v*proposal[k];
                    d+=model.K[j][k].r*proposal[k];
                    delta+=moving.K[j][k].r*proposal[k];
                }
                der[j]=d;change[j]=delta;
            }
            auto base=mult(B,rhs),direction=mult(B,der),drift=mult(B,change),unit=mult(B,gb);
            Mat sharp{};
            for(int i=0;i<30;i++)for(int j=0;j<30;j++){
                Q base=i==j,ds,dl;
                for(int k=0;k<30;k++){
                    base-=B[i][k]*midModel.K[k][j].v;
                    ds+=B[i][k]*model.K[k][j].r;
                    dl+=B[i][k]*moving.K[k][j].r;
                }
                sharp[i][j]=base-(tau-center)*ds-ball(4*h())*dl;
            }
            Point travel=v;
            for(int k=0;k<(refine==2?4:1);k++){
                Q panel=refine==2?Q(k-2,k-1)*2*h():ball(4*h());beta=panel*travel[19]/tube.D.v;
                auto origin=base;
                for(int j=0;j<30;j++)origin[j]-=(tau-center)*direction[j]+drift[j]*panel+beta*unit[j];
                for(auto &w:v)w=ball(200*norm(origin));
                for(int it=0;it<64;it++){
                    v=mult(sharp,v);
                    for(int j=0;j<30;j++)v[j]+=origin[j];
                }
                for(int j=0;j<30;j++)v[j]+=proposal[j];
                if(refine!=2)continue;
                Q slope=v[19];
                auto one=direct(box,model.eps.v,v,beta,0,0,0,travel,panel);
                Q mixed=2*beta*Bdir.F.c[2].v;
                for(int j=0;j<30;j++)mixed+=gb[j]*v[j];
                Q quad=(slope+beta*mixed)/(2*tube.D.v);
                assert(contains0(quad*tube.D.v-one.F.c[2].v));
                auto two=direct(box,model.eps.v,v,beta,quad,0,0,travel,panel);
                Q cubic=two.F.c[3].v;
                for(int j=0;j<10;j++)cubic+=v[20+j]*two.G[j].c[2].v;
                Q C3=cubic/(tube.D.v*slope*sq(slope));
                Q C2=quad/sq(slope);
                assert(norm(gb)<4&&norm(v)<f(13,10));
                assert(slope>f(21,100)&&slope<f(24,100));
                assert(C2>f(16,10)&&C2<f(19,10)&&C3> -3&&C3< -f(1,10));
            }
        }
        coarse=false;
    }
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
        assert(abs(mass/boundary.m[i]-1)+7*radX()/boundary.m[i]<f(2,100));
    }
    assert(eps.r>f(99,100)&&eps.r<f(101,100));
    if(index==parts-1&&parts>1)assert(eps.v>f(1,100));
    Q end=f(1004,100000);
    assert(eps.v<end&&d.M<f(201,100));
    for(int i=0;i<29;i++)assert(box[i]>0);

    limits(box,v,small,center);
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
    cout<<"four finite displacements agree with ordered costs to 1e-10\n";
    cout<<"7000 joined slabs through excess 1e-10, three energy bounds .61, .18, .13\n";
    cout<<"first slab at excess 4e-10: initial energy power upper endpoint exceeds one\n";
    cout<<"four force panels: 1.6 < second coefficient < 1.9, -3 < third coefficient < -.1\n";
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

    }
    terminal=false;
    assert(!fetestexcept(FE_OVERFLOW|FE_DIVBYZERO|FE_INVALID));
}
