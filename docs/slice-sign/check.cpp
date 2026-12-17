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
    Q rowMax;Point radial{};
};
vector<pair<int,int>> cells;
thread_local bool coarse=false,testing=false;
Q h(){return f(1,10000);}
thread_local Point caps,rate,share,deltaCost,profile,candidate;
Q rootUp(Q x){
    double d=sqrt(x.hi());Q v(d,d);v+=f(1,100000000);
    assert(sq(v)>x);return v;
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
    Q rb[20];for(int i=0;i<9;i++)if(i!=5)assert(price[i]-35*h()*peak[7+i]>f(5,1000));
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
    for(auto &x:corners)assert(contains0(evaluate(x,true)[0]-(Q(0))));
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
        Q a0=vertex(direct);
        Q boundZ=dmax[k]*35+R2*1225*h()+f(27,1000)*abs(diff.full()+D*tail)/(2*den[k])+rootUp(f(31,10)/den[k]);
        Q nearZ=min(f(201,100),data.z[k]+h()*boundZ);
        Q coeff2=4*w*nearZ+sq(coeff)/den[k];
        Q qbound=rootUp(f(31,10)*(coeff2+sq(a0)/f(256,100000)))+1225*h()*qtail+f(27,1000)*shift;
        if(j<4)qbound=f(101,100)*qbound+data.box[k]*f(264,100);
        caps[k]=min(Q(22),qbound);
        rate[k]=boundZ;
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
    for(int k=0;k<20;k++){
        int i=cells[k].i,j=cells[k].j;
        Q scale;
        if(i<4&&j>=4)scale=abs(pi[i]+x[23+i].range()-kappa);
        if(i>=4)scale=abs(L[delta(i,j)].full());
        if(i==j)scale=abs((i>=4?L[delta(i,j)].full():Q(0))+
            g*M*(i<4?Q(1):1+2*tau+D)-2*g*t[i]/m[i]*(1+x[16+i].range()));
        Q dh=f(27,1000)*scale/twiceH[k];
        Q den0,change0;
        for(int l=0;l<20;l++){
            auto [a,b]=edges[l];
            if(delta(a,b)!=delta(i,j))continue;
            Q weight=a<4?Q(1):tau;
            den0+=weight*data.box[l];
            change0+=weight*caps[l];
        }
        Q Dchart=den0/(j<4||i>=4?1-tau*y:Q(1));
        // Horizontal chart denominator includes epsilon times Z.
        Q width=change0*(j<4||i>=4?f(101,100):Q(1))/Dchart;
        Q massFactor=(1-width*h())/(1+f(264,100)*h());
        Q sigma=rootUp(f(31,10)/(J[k]*den0*massFactor*(1-35*h()*peak[30+k])));
        Q ratio=(35*gap[k]+dh+sigma*(1+35*h()*peak[30+k]))/(1-(35*maxH[k]+dh)*h());
        share[k]=ratio;
        Q upper=(1+ratio*h())*(1+f(27,1000)*h())*(1+f(264,100)*h())*(1+4000*sq(h()))/sq(1-35*h());
        deltaCost[k]=(upper-1)/h();

        assert(width<2000&&ratio<3000&&caps[k]*h()< (j<4?data.box[k]/(1-tau*y):data.box[k]));
    }
}

Q radX(){return coarse?20*h():h();}
Q radP(){return 5*h();}
Q radO(){return 16*sq(h());}
Model chart(const Point& box,const Point& velocity,int mode=0,const Point* path=nullptr,int side=0,int segment=-1){
    Q motion=(Q(-1,1)+side)*f(18,10)*h();if(!side)motion=2*motion;
    if(segment>=0)motion=side*Q(segment,segment+1)*f(6,10)*h();
    const auto& travel=path?*path:velocity;
    // mode 1: independent omission perturbations. mode 2: entry tube.
    // Mode 8 uses velocity[28] for the budget and [29] for each omission input.
    // Mode 7 differentiates along the physical pair at fixed share.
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
            if(!coarse&&mode!=5)p[i].v+=mode==2?motion*travel[20+i-(i>5)]:ball(profile[20+i-(i>5)]*h());
            if(mode==6||mode==8)p[i].r=velocity[20+i-(i>5)];
            if(mode==2)p[i].r=velocity[20+i-(i>5)];
            if(mode==3)p[i].r=ball(1);
            assert(p[i].v>f(8,1000));
        }
    }
    J M=x[28],eps=t/(1-t*y);
    if(mode){
        M.v+=ball(radO());
        M.r=(mode==2||mode==8)?velocity[28]:mode==3?ball(1):mode==4?Q(1):Q();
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
                if(mode!=5)q[k].v+=mode==2&&!coarse?motion*travel[k]:ball(profile[k]*h());
                assert(q[k].v>0);
                q[k].r=(mode==2||mode==6||mode==8)?velocity[k]:mode==3?ball(1):Q();
            }
        }else if(mode==1||mode>=3)q[k]=J(Q(0,radO().hi()),mode>=4?Q(0):ball(1));
        if(mode==8&&k>=20)q[k].r=velocity[29];
        if(mode==7&&k>=20)q[k].r=k==24?velocity[30]:k==27?(1-velocity[30]):Q();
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
        if(mode==8&&k>=20)z[k].r+=velocity[29]*N.value.v/(m[i].value.v*m[j].value.v);
        if(mode==7&&k>=20)z[k].r+=(k==24?sq(velocity[30]):k==27?sq((1-velocity[30])):Q())*N.value.v/(m[i].value.v*m[j].value.v);
        for(int a=0;a<28;a++)
            dz[k][a]=z[k]*(nlog[a]+(a==k&&k<20?2/q[k]:J(0))-logs[i][a]-logs[j][a]-l[a]);
        rows[i]+=z[k];if(i!=j)rows[j]+=z[k];costs[delta(i,j)]+=z[k];
        auto add=[&](int u){
            b[u]-=sq(z[k])/(2*sq(M));
            for(int a=0;a<20;a++)dE[u][a]+=z[k]*dz[k][a]/sq(M);
        };
        add(i);if(i!=j)add(j);else{loop[i]=z[k];loops[i]=k;}
    }
    if(mode==7){
        for(int i=0;i<7;i++)if(i!=5)out.radial[20+i-(i>5)]=rows[i].r;
        out.radial[26]=costs[Vec{1,0,0}].r;
        out.radial[27]=costs[Vec{0,1,0}].r;
        out.radial[29]=1;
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
Expansion direct(const Point& box,Q eps,const Point& dir,Q linear,Q quad,Q rho,Q share,const Point& travel,Q panel,Q frozen=0,Q r0=0){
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
    q[2][4].c[0]=q[4][2].c[0]=r0*b;
    q[3][5].c[0]=q[5][3].c[0]=r0*(1-b);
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
                a.c[0]=r0*sq(min(i,j)==2?b:1-b);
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
Q width(const L&a,Q rad){ Q w;for(int i=20;i<40;i++)w+=abs(a[i])*min(rad,caps[i-20]*h());return ball(w); }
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
Mat chord(const Point& box,Model& model,Q rad,const Mat& U,const Point* point=nullptr,Mat* nonlinear=nullptr){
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
    L rest[8]{};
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
        L rem=z[k]*(((point?value(r):ball(min(abs(minBound(r,u,v,rad,a,d)),deltaCost[k]*h()*G)))/G)*r-(1/(1+dn))*(d*u+(a+d+a*d)*l-dn*base));
        dz[k]=z[k]*(2*x-base)+rem;
        outer(H,E/2,dz[k],dz[k]);
        Q dz0=point?value(dz[k]):ball(min(abs(value(dz[k])),(rate[k]+10000*h())*h()));
        L de=((z[k]+dz0/2)/sq(M))*dz[k];
        auto add=[&](int t){
            db[t]=db[t]+de;
            if(t!=5){int h=t-(t>5);rows[h]=rows[h]+dz[k];rest[h]=rest[h]+rem;}
        };
        add(i);if(i!=j)add(j);
        if(axis>=0){rows[axis]=rows[axis]+dz[k];rest[axis]=rest[axis]+rem;}
    }
    for(int i=0;i<7;i++){
        auto &e=db[i];int k=loop[i];
        outer(H,c/(b[i]*(b[i]-value(e))),dz[k]+(z[k]/b[i])*e,e);
    }
    if(nonlinear)for(int i=0;i<8;i++)for(int j=0;j<20;j++)(*nonlinear)[i][j]=rest[i][j];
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
    int scale=pass>0?7500:850;
    Q rad=(22)*h();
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
    // For V the base derivative and L the nonlinear residual,
    // 2(V+L)^T W(V+L) - V^T WV + 2L^T WL = (V+2L)^T W(V+2L).
    Mat rem{},V{};
    auto K=chord(box,model,rad,U,nullptr,&rem);
    for(int k=0;k<10;k++)for(int i=0;i<20;i++)
        for(int j=0;j<20;j++)V[k][i]+=model.K[20+k][j].v*U[j][i];
    Mat E{};
    for(int i=0;i<20;i++)for(int j=0;j<20;j++){
        Q a=i==j;a-=K[i][j];
        for(int k=0;k<10;k++)a-=w[k]*(V[k][i]*V[k][j]-2*rem[k][i]*rem[k][j]);
        E[i][j]=abs(a);
    }
    Point z{};for(auto&a:z)a=1;
    for(int i=0;i<18;i++)z=mult(E,z);

    Q decay=pass==0?f(7,10):pass==1?f(21,100):pass==2?f(9,100):f(7,100);
    Q power=1;for(int i=0;i<18;i++)power=power*decay;
    assert(norm(z)<power);
    // Compare the former direct interval penalty on the same chord.
    if(!pass && tau.lo()<=0){
        Mat old{};
        for(int i=0;i<20;i++)for(int j=0;j<20;j++){
            Q t=i==j;t-=K[i][j];
            for(int k=0;k<10;k++)t-=w[k]*K[k+20][i]*K[k+20][j];
            old[i][j]=abs(t);
        }
        for(auto &a:z)a=1;
        for(int i=0;i<18;i++)z=mult(old,z);
        assert(norm(z).hi()>1);
    }
    profile=caps;
    {
        for(int i=0;i<20;i++){
            Q v;
            for(int j=0;j<20;j++)v+=sq(U[i][j]);
            caps[i]=min(caps[i],rootUp(f(262,100)*v/(1-decay)));
        }
    }
    assert(mm<(pass==0?f(34,100):f(26,100))&&oo<(pass==0?f(19,100):f(166,1000)));
    coarse=true;
    auto tube=chart(box,{},1);
    coarse=false;
    Q l=tube.grad[24].v-model.grad[14].v,r=tube.grad[27].v-model.grad[14].v,
        pu=tube.charge[24].v,pv=tube.charge[27].v;
    Q t0=f(565,1000); Q pair=l*t0+r*(1-t0)+pu*sq(t0)+pv*sq(1-t0)-sq(2*pv+r-l-2*(pu+pv)*t0)/(4*(pu+pv));
    Q small=pair;
    for(int k=20;k<28;k++)if(k!=24&&k!=27){
        Q pivot=k==20?2*model.grad[0].v:model.grad[14].v;
        small=min(small,tube.grad[k].v+tube.charge[k].v-pivot);
    }
    assert(tube.rowMax<80&&tube.D.v<f(13,10)&&sumw<(pass?160:18));
    assert(small>(pass?f(45,100):f(3,10)));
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
        Mat rem{};auto K=chord(point,model,20*h(),U,&y,&rem);
        auto initial=direct(point,model.eps.v,x,0,0,0,0,{},0,model.c.v);
        auto moved=direct(point,model.eps.v,{},0,0,0,0,x,1,model.c.v);
        Q q;
        for(int i=0;i<20;i++)for(int j=0;j<20;j++)q+=K[i][j]*y[i]*y[j]/2;
        assert(abs(q)>f(1,1000000000));
        Q residual=moved.F.c[0].v-initial.F.c[0].v-initial.F.c[1].v-q;
        assert(contains0(residual)&&abs(residual)<f(1,10000000000L));
        for(int i=0;i<10;i++){
            Q r=moved.G[i].c[0].v-initial.G[i].c[0].v;
            Q nonlinear=r-initial.G[i].c[1].v;
            for(int j=0;j<20;j++){
                nonlinear-=rem[i][j]*y[j];
                r-=K[20+i][j]*y[j];
            }
            assert(contains0(nonlinear)&&abs(nonlinear)<f(1,10000000000L));
            assert(contains0(r)&&abs(r)<f(1,10000000000L));
        }
    }
    tau=saved;
}
void limits(const Point& box,const Point& velocity,const Point& small,Q center){
    auto model=chart(box,velocity);

    if(tau.lo()<=0||tau.hi()>=.01){
        testing=true;finiteTest(small,center);testing=false;
    }
    for(int pass=0;pass<4;pass++)energy(box,model,pass);
    {

        Mat A{};
        for(int i=0;i<30;i++)for(int j=0;j<30;j++)A[i][j]=mid(model.K[i][j].v);
        for(int i=30;i<n;i++)A[i][i]=1;
        auto B=inverse(A);
        for(int j=0;j<28;j++){
            candidate[j]=max(f(26,100),f(36,10)*(abs(B[j][19])+f(1,100)));
            profile[j]=max(candidate[j],caps[j]);
        }
        assert(norm(caps)<1&&norm(candidate)<5);
        for(int j=0;j<20;j++)assert(profile[j]<1);
        auto tube=chart(box,{},1),all=chart(box,{},3);
        assert(abs(all.grad[14].r)<240&&tube.leak[20].v+tube.charge[20].v>f(13,10));
        Mat error{};
        auto root=chart(box,{},5);
        {
            // Integrate the Hessian with triangular weight and the active
            // gradients uniformly. Keep each shared displacement outside B.
            for(int a=0;a<28;a++){
                Point d{};d[a]=1;
                auto move=chart(box,d,6);
                for(int i=0;i<30;i++)for(int j=0;j<30;j++){
                    Q v,w;
                    for(int k=0;k<30;k++){
                        Q t=B[i][k]*move.K[k][j].r;
                        if(k<20&&j<20)v+=t;else w+=t;
                    }
                    if(a<20)error[i][j]+=ball(candidate[a]*h())*(2*v/3+w/2)+ball(profile[a]*h())*(v/3+w/2);
                    else error[i][j]+=ball(candidate[a]*h())*v;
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
        for(int it=0;it<28;it++){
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
        assert(b.v>f(55,100)&&b.v<f(58,100)&&k.v>f(42,100)&&k.v<f(52,100));
        assert(abs(tube.c.v)<1);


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
        Q row;for(int j=0;j<28;j++)row=max(row,nn[j]);assert(norm(nn)<30&&row<5&&maxdiag<f(33,100));
        for(int j=0;j<8;j++){
            Point e{};e[j+20]=1;
            auto r=solve(e);
            for(int k=0;k<20;k++)assert(abs(r[k])<6*(box[20+j]-radP()));
        }
        Point split{};split[30]=b.v;
        auto budget=chart(box,{},4),special=chart(box,split,7);
        for(int i=0;i<20;i++)assert(abs(special.grad[i].r)<100);
        for(int i=0;i<20;i++)assert(abs(budget.grad[i].r)<5);
        auto orderedRadial=direct(box,model.eps.v,{},k.v/tube.D.v,0,1,b.v,profile,ball(h()),0,Q(0,(4*sq(h())).hi()));
        Point second{},unit{};
        unit[19]=1;
        for(int i=0;i<20;i++)second[i]=orderedRadial.F.ds[i];
        for(int i=20;i<30;i++)second[i]=orderedRadial.G[i-20].c[1].v;
        Point first=special.radial;
        for(int i=0;i<20;i++)first[i]=special.grad[i].r+budget.grad[i].r*k.v/tube.D.v;
        for(int i=20;i<28;i++)first[i]-=k.v/tube.D.v;
        for(int i=0;i<30;i++)assert(contains0(first[i]-second[i]));
        // Refine K inverse applied to unit force.
        Point prop{},def{};
        for(int i=0;i<30;i++)prop[i]=B[i][19];
        auto tang=chart(box,prop,6);
        for(int i=0;i<30;i++){
            def[i]=unit[i];
            for(int j=0;j<30;j++){
                def[i]-=root.K[i][j].v*prop[j];

            }
        }
        auto centered=mult(B,def);
        for(int i=0;i<30;i++)for(int j=0;j<28;j++){
            Q a;
            for(int k=0;k<30;k++)a+=B[i][k]*tang.K[k][j].r;
            centered[i]+=a*ball(h()*candidate[j]);
        }
        Point w{};for(auto &a:w)a=ball(200*norm(centered));
        for(int it=0;it<64;it++){
            w=mult(H,w);
            for(int j=0;j<30;j++)w[j]+=centered[j];
        }
        for(int i=0;i<30;i++)w[i]+=prop[i];
        Q force=ball(f(355,100)*h());
        Q mass=4*sq(h()),db=180;
        for(int it=0;it<2;it++){
            Q cost=force*Q(.12,.35)/tube.D.v;
            Point rhs{};
            for(int i=0;i<20;i++)rhs[i]=budget.grad[i].r*cost+ball(600*mass*db);
            for(int i=20;i<28;i++)rhs[i]=-cost+ball(160*mass*db);
            auto a=solve(rhs);
            Point v{};
            for(int i=0;i<28;i++)v[i]=w[i]-a[i];
            v[28]=cost;v[29]=ball(2*mass*db);
            auto m=chart(box,v,8);
            Q phi=m.grad[24].r-m.grad[27].r+2*b.v*m.charge[24].r-2*(1-b.v)*m.charge[27].r;
            db=abs(phi)/10;
            if(!it){assert(db<3);continue;}
            // The fixed part contains only budget and physical share travel.
            // The multiplier components of w-a account for both normalizations.
            Point fixed{};fixed[28]=cost;fixed[29]=v[29];
            auto m0=chart(box,fixed,8);
            Q kd0=b.v*m0.grad[24].r+(1-b.v)*m0.grad[27].r+sq(b.v)*m0.charge[24].r+sq(1-b.v)*m0.charge[27].r;
            for(auto radial:{first,second}){
                Q mix=kd0-k.v*m0.D.r/tube.D.v;
                for(int j=0;j<30;j++)mix+=radial[j]*(w[j]-a[j]);
                mix=mix/(tube.D.v*v[19]);
                assert(mix>f(45,10)&&mix<13);
            }
        }
        Q scale=tau;
        tau=center;auto midModel=chart(small,{});
        tau=scale;
        // Continue the entry extremizer in force. Bootstrap with the local inverse.
        Point wide{};
        for(int j=0;j<28;j++)wide[j]=B[j][19]+ball(f(1,100));
        wide[28]=ball(2*h());
        for(int j=0;j<20;j++)assert(abs(wide[j])<f(27,100));
        Model moving;
        auto Bdir=direct(box,model.eps.v,{},1,0,0,0,wide,ball(f(36,10)*h()));
        Point proposal{},gb{},der{},change{},rhs{};
        for(int j=0;j<30;j++){
            proposal[j]=B[j][19];
            gb[j]=j<20?Bdir.F.ds[j]:Bdir.G[j-20].c[1].v;
        }
        Q beta;
        auto v=wide;
        for(int refine=0;refine<6;refine++){
            int side=refine<4?0:refine==4?-1:1;
            v[28]=ball(2*h());moving=chart(box,v,2);
            auto fixed=proposal;fixed[28]=0;
            Point paths[6]{},sumDrift{};
            for(int seg=side?0:-1;seg<(side?6:0);seg++){
                auto tangent=chart(box,fixed,2,&v,side,seg);
                Point bdir{};bdir[28]=1;
                auto bd=chart(box,bdir,2,&v,side,seg);
                Point budgetDrift{};
                for(int j=0;j<30;j++){
                    Q d,delta;
                    rhs[j]=j==19;
                    for(int k=0;k<30;k++){
                        rhs[j]-=midModel.K[j][k].v*proposal[k];
                        d+=model.K[j][k].r*proposal[k];
                        delta+=tangent.K[j][k].r*proposal[k];budgetDrift[j]+=bd.K[j][k].r*proposal[k];
                    }
                    der[j]=d;change[j]=delta;
                }
                auto drift=mult(B,change);
                auto cb=mult(B,budgetDrift);
                for(int i=0;i<30;i++){
                    drift[i]+=cb[i]*v[28];
                    for(int j=0;j<28;j++){
                        Q t;
                        for(int k=0;k<30;k++)t+=B[i][k]*tangent.K[k][j].r;
                        drift[i]+=t*(v[j]-proposal[j]);
                    }
                }
                for(int i=0;i<30;i++){
                    Q lo=seg>0?sumDrift[i]/seg:drift[i];
                    sumDrift[i]+=drift[i];
                    Q hi=seg>0?sumDrift[i]/(seg+1):drift[i];
                    paths[max(0,seg)][i]=Q(min(lo.lo(),hi.lo()),max(lo.hi(),hi.hi()));
                }
            }
            auto base=mult(B,rhs),direction=mult(B,der),unit=mult(B,gb);
            Mat sharp{};
            for(int i=0;i<30;i++)for(int j=0;j<30;j++){
                Q base=i==j,ds,dl;
                for(int k=0;k<30;k++){
                    base-=B[i][k]*midModel.K[k][j].v;
                    ds+=B[i][k]*model.K[k][j].r;
                    dl+=B[i][k]*moving.K[k][j].r;
                }
                sharp[i][j]=base-(tau-center)*ds-ball(f(36,10)*h())*dl;
            }
            Point travel=v;
            Point save=v;Q peak,avg;
            for(int k=0;k<(side?24:1);k++){
                Q panel=side?side*Q(k,k+1)*f(15,100)*h():ball(f(36,10)*h());beta=refine?panel*travel[19]/tube.D.v:ball(2*h());
                auto origin=base;
                for(int j=0;j<30;j++)origin[j]-=(tau-center)*direction[j]+paths[k/4][j]*panel+beta*unit[j];
                for(auto &w:v)w=ball(200*norm(origin));
                for(int it=0;it<64;it++){
                    v=mult(sharp,v);
                    for(int j=0;j<30;j++)v[j]+=origin[j];
                }
                for(int j=0;j<30;j++)v[j]+=proposal[j];
                if(k==0){
                    Q diff;
                    for(int j=0;j<28;j++)diff=max(diff,abs(v[j]-B[j][19]));
                    assert(diff<f(1,100));
                }
                if(!side)continue;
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
                if(!k)avg=peak=C3;
                else{
                    Q tail=1-f(21*k,24*24);
                    Q next=max(peak,C3);
                    avg+=tail*sq(tail)*(Q(next.hi(),next.hi())-Q(peak.hi(),peak.hi()));peak=next;
                }
                assert(C3> -5&&C3<2);
                if(k==23)assert(avg<f(-1,10));
                assert(C2>f(16,10)&&C2<f(19,10));
            }
            if(side)v=save;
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

    curvature(d,f(36,1000),end);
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
    cout<<"7000 joined slabs through excess 1e-8, energy bounds .70, .21, .09, .07\n";
    cout<<"first slab at excess 1e-8 has direct penalty power upper endpoint above one\n";
    cout<<"two mixed-partial enclosures within (4.5,13), zero-mass cubic in (-5,2) on 48 panels\n";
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
