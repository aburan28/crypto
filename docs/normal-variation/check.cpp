#include <array>
#include <map>
#include <cassert>
#include <iostream>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
#include <algorithm>
#include <vector>
#include <cmath>
const int bits=256;
const mpz_class unitZ=mpz_class(1)<<bits;
struct Q{
    mpz_class lo,hi;
    Q(long v=0):lo(v*unitZ),hi(lo){}
    Q(mpz_class l,mpz_class u):lo(l),hi(u){assert(lo<=hi);}
    double get_d()const{return ldexp(lo.get_d(),-bits);}
};
Q operator+(const Q&a,const Q&b){return {a.lo+b.lo,a.hi+b.hi};}
Q operator-(const Q&a){return {-a.hi,-a.lo};}
Q operator-(const Q&a,const Q&b){return a+(-b);}
Q operator*(const Q&a,const Q&b){
    mpz_class p=a.lo*b.lo,q=a.lo*b.hi,r=a.hi*b.lo,s=a.hi*b.hi;
    mpz_class l=min({p,q,r,s}),u=max({p,q,r,s});
    return {l>>bits,-((-u)>>bits)};
}
Q operator/(const Q&a,const Q&b){
    if(b.hi<0)return (-a)/(-b);
    assert(b.lo>0);
    mpz_class l=a.lo<<bits,u=a.hi<<bits;
    mpz_fdiv_q(l.get_mpz_t(),l.get_mpz_t(),(a.lo<0?b.lo:b.hi).get_mpz_t());
    mpz_cdiv_q(u.get_mpz_t(),u.get_mpz_t(),(a.hi<0?b.hi:b.lo).get_mpz_t());
    return {l,u};
}
Q& operator+=(Q&a,const Q&b){return a=a+b;}
Q& operator-=(Q&a,const Q&b){return a=a-b;}
Q& operator/=(Q&a,const Q&b){return a=a/b;}
bool operator<(const Q&a,const Q&b){return a.hi<b.lo;}
bool operator>(const Q&a,const Q&b){return b<a;}
bool contains0(Q a){return a.lo<=0&&a.hi>=0;}
Q abs(Q a){return a.lo>=0?a:(a.hi<=0?-a:Q(0,max(mpz_class(-a.lo),a.hi)));}
Q max(Q a,Q b){return {max(a.lo,b.lo),max(a.hi,b.hi)};}
Q min(Q a,Q b){return -max(-a,-b);}
Q mid(Q a){mpz_class x=(a.lo+a.hi)>>1;return {x,x};}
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
constexpr int n=31;
using Point=array<Q,n>;
using Mat=array<Point,n>;
struct AD{
    Q v;Point d{};
    AD(long x=0):v(x){}
    AD(Q x):v(x){}
};
AD operator+(const AD&a,const AD&b){
    AD r(a.v+b.v);for(int k=0;k<n;k++)r.d[k]=a.d[k]+b.d[k];return r;
}
AD operator-(const AD&a,const AD&b){
    AD r(a.v-b.v);for(int k=0;k<n;k++)r.d[k]=a.d[k]-b.d[k];return r;
}
AD operator*(const AD&a,const AD&b){
    AD r(a.v*b.v);for(int k=0;k<n;k++)r.d[k]=a.v*b.d[k]+b.v*a.d[k];return r;
}
AD operator/(const AD&a,const AD&b){
    AD r(a.v/b.v);for(int k=0;k<n;k++)r.d[k]=(a.d[k]-r.v*b.d[k])/b.v;return r;
}
AD& operator+=(AD&a,const AD&b){return a=a+b;}
AD& operator-=(AD&a,const AD&b){return a=a-b;}
AD sq(const AD&a){return a*a;}
Q g;
V reference;
vector<pair<int,int>> edges;
Point initial(){
    Q H,L,tr;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        if(i<4&&j<4){H+=W[i][j];if(i==j)tr+=W[i][j];}
        if(i>=4)L+=W[i][j];
        if(i>=4||j<4)reference[i]+=W[i][j];
        if(i<=j&&W[i][j])edges.emplace_back(i,j);
    }
    assert(edges.size()==20);
    for(int i=0;i<7;i++)reference[i]/=i<4?H:L;
    g=f(227525095,1000000000)*H/tr;
    Point x;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];x[k]=mid(Q(W[i][j])/(j<4?H:L));
    }
    long p[]={185259127,202256039,208720275,138280670,82819788,9566067,43759716,86927290};
    for(int k=0;k<8;k++)x[20+k]=mid(f(p[k],1000000000));
    x[28]=mid(f(199805596198L,100000000000L));
    return x;
}
struct Data{Point box;
    Q M;
    V m,t,pi;
    array<Q,9> price;
    Q z[20],J[20],H2[20];
};
struct System{Point value;Mat jac;};
System evaluateRoot(Point x,Data *out=nullptr){
    AD u[n],res[n];
    for(int k=0;k<n;k++){u[k]=AD(x[k]);u[k].d[k]=1;}
    AD M=u[28],m[7],loop[7],p[9],row[7],energy[7],z[20],tr;
    map<Vec,AD> D,cost;
    for(int k=0;k<9;k++)if(k!=5)p[k]=u[20+k-(k>5)];
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        if(i<4)D[delta(i,j)]+=u[k];
        m[j]+=u[k];
        if(i!=j&&(i>=4||j<4))m[i]+=u[k];
        if(i==j){loop[i]=u[k];if(i<4)tr+=u[k];}
    }
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];Vec w=delta(i,j);
        z[k]=sq(u[k])/(m[i]*m[j]*D[w]);
        cost[w]+=z[k];
        row[i]+=z[k];energy[i]+=sq(z[k]);
        if(i!=j){row[j]+=z[k];energy[j]+=sq(z[k]);}
    }
    AD t[7],C[7],massLoss[7],direct[20],circle;
    for(int i=0;i<7;i++){
        AD a=loop[i]/m[i];
        t[i]=a/(1-energy[i]/(2*sq(M)));
        circle+=t[i]*a;
        C[i]=AD(g)*sq(t[i])/(2*sq(M));
        massLoss[i]=2*AD(g)*t[i]*a;
        if(i!=5)res[20+i-(i>5)]=row[i]-M;
        res[29+(i>=4)]+=m[i];
    }
    res[29]-=1;res[30]-=1;
    res[26]=cost[{1,0,0}]-M;res[27]=cost[{0,1,0}]-M;
    res[28]=circle-M*tr;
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
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];Vec w=delta(i,j);
        res[k]=direct[k]-pi[j];
        if(i<4)res[k]-=loss[w];
        if(i!=j&&(i>=4||j<4))res[k]-=pi[i];
        if(i==j){
            res[k]+=2*AD(g)*t[i]/m[i];
            if(i<4)res[k]-=AD(g)*M;
        }
    }
    if(out){
        out->M=M.v;
        for(int i=0;i<7;i++){
            out->m[i]=m[i].v;out->t[i]=t[i].v;out->pi[i]=pi[i].v;
            assert(abs(m[i].v/reference[i]-1)<f(1,1000000));
        }
        for(int i=0;i<9;i++)out->price[i]=p[i].v;
        assert(row[5].v<M.v);
        for(auto &[w,v]:cost)if(w!=Vec{1,0,0}&&w!=Vec{0,1,0})assert(v.v<M.v);
    }
    System r;
    for(int i=0;i<n;i++){r.value[i]=res[i].v;r.jac[i]=res[i].d;}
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
// Independently differentiate the scalar Lagrangian on ordered cells.
// M is fixed in these partial derivatives. Prices are constants here.
void directedCheck(const Point& box,const Data& data){
    AD q[7][7],mass[7],total[2];
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];AD a(box[k]);a.d[k]=1;q[i][j]=q[j][i]=a;
    }
    map<Vec,AD> D,labels;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        if(i>=4||j<4)mass[i]+=q[i][j];
        if(i<4||j<4)D[delta(i,j)]+=q[i][j];
    }
    AD M(data.M),circle,partial;
    for(int i=0;i<7;i++){
        total[i>=4]+=mass[i];
        AD row,energy;
        for(int j=0;j<7;j++)if(W[i][j]){
            Vec w=delta(i,j);
            AD z=sq(q[i][j])/(mass[i]*mass[j]*D[w]);
            labels[w]+=z;row+=z;energy+=sq(z);
        }
        if(i==5)assert(row.v<M.v);
        else assert(contains0(row.v-M.v));
        partial+=AD(data.price[i])*(row-M);
        circle+=sq(q[i][i]/mass[i])/(1-energy/(2*sq(M)));
    }
    circle-=M*D[Vec{}];
    assert(contains0(circle.v));
    partial+=AD(g)*circle;
    for(auto &[w,v]:labels){
        if(w[2]==0&&abs(w[0])+abs(w[1])==1){
            assert(contains0(v.v-M.v));
            if(w[0]+w[1]==1)partial+=AD(data.price[7+abs(w[1])])*(v-M);
        }else assert(v.v<M.v);
    }
    for(int k=0;k<2;k++){
        assert(contains0(total[k].v-1));
        partial-=AD(box[29+k])*(total[k]-1);
    }
    for(int k=0;k<20;k++)assert(contains0(partial.d[k])&&abs(partial.d[k])<f(1,1000000000000000L));
    cout<<"directed active set and 20 stationarity cross-checks passed\n";
}
Data isolate(){
    Point x=initial();
    for(int k=0;k<6;k++){
        auto sys=evaluateRoot(x);
        auto y=mult(inverse(sys.jac),sys.value);
        for(int i=0;i<n;i++)x[i]=mid(x[i]-y[i]);
    }
    auto center=evaluateRoot(x);
    Mat B=inverse(center.jac);
    Point box=x;
    Q radius=f(1,1000000000000000L);
    radius=sq(radius);
    for(auto &v:box)v+=Q(-radius.hi,radius.hi);
    for(int i=0;i<29;i++)assert(box[i]>0);
    Data data;
    auto jac=evaluateRoot(box,&data).jac;
    auto step=mult(B,center.value);
    for(int i=0;i<n;i++){
        Q sum;
        for(int j=0;j<n;j++){
            Q a=i==j;
            for(int k=0;k<n;k++)a-=B[i][k]*jac[k][j];
            sum+=abs(a);
        }
        assert(sum<f(1,2)&&abs(step[i])<radius/4);
    }
    directedCheck(box,data);
    assert(reference[5]*Q(10003)<reference[6]*Q(9997));
    mpz_class scale;mpz_ui_pow_ui(scale.get_mpz_t(),10,25);
    cout<<"coordinates 0 through 29, floors in units of 1e-25\n";
    for(int i=0;i<n;i++){
        if(i==30){assert(contains0(box[i]));cout<<"30 zero by homogeneity\n";continue;}
        mpz_class floor=(box[i].lo*scale)>>bits;
        assert(box[i].hi*scale<(floor+1)*unitZ);
        cout<<i<<" "<<floor<<"\n";
    }
    data.box=box;
    return data;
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
        if(abs(x[k])<1)out.push_back(x);else assert(abs(x[k])>1);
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
void curvature(Data data){
    const Q rho=f(31,100000),gain=f(7,1000);
    const double reg=.01;
    auto m=data.m,t=data.t,pi=data.pi;
    auto price=data.price;
    Q M=data.M;
    auto &J=data.J;
    auto &twiceH=data.H2;
    auto root=[&](int i)->Q{return 2*g*t[i]/m[i];};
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
        v.B=m[i]*m[j]*sq(twiceH[k])/(4*J[k]);
        Q P;
        for(int l=0;l<9;l++)P+=v.price[l]*price[l];
        assert(contains0(v.B-P-2*(v.c+v.d)*v.r));
        cells.push_back(v);
    }
    for(int i=0;i<4;i++)for(int j=i+1;j<7;j++)if(!W[i][j])
        assert(sums[delta(i,j)].hi==0);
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
        if(v.i!=v.j&&(v.j<4||v.i>=4))out[23+v.i]=1;
        if(v.i==v.j)out[16+v.i]=-root(v.i).get_d();
        if(v.i<4)for(int k=0;k<20;k++)
            if(delta(v.i,v.j)==delta(cells[k].i,cells[k].j))out[30+k]+=J[k].get_d();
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
        if(k==12)assert(response[i][k].lo==0&&response[i][k].hi==0);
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
    assert(corners.size()==72);
    auto hrel=[&](int k,const Dir &x)->Q{
        int i=cells[k].i,j=cells[k].j;
        Q h=x[23+j];
        if(i!=j&&(i>=4||j<4))h+=x[23+i];
        if(i==j)h-=root(i)*x[16+i];
        if(i<4)for(int l=0;l<20;l++)if(delta(i,j)==delta(cells[l].i,cells[l].j))h+=J[l]*x[30+l];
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
    for(int i=0;i<9;i++)assert(peak[7+i]<3);
    Q minsum=10,maxabs=0,maxchange=0,single=10;
    for(auto &x:corners){
        Q sum,p[9],b[7];
        for(int i=0;i<9;i++){
            p[i]=price[i]+rho*x[7+i];sum+=p[i];
            assert(p[i].lo>=0);
        }
        for(int i=0;i<7;i++)b[i]=pi[i]+rho*x[23+i];
        minsum=min(minsum,sum);
        single=min(single,Q(p[0]+p[3]-sq(1+rho)*m[0]*m[3]*(b[0]+b[3])));
        map<Vec,Q> absents;
        for(int i=0;i<4;i++)for(int j=4;j<7;j++)if(!W[i][j])
            absents[delta(i,j)]+=sq(1+rho)*m[i]*m[j]/(p[i]+p[j]);
        for(auto [w,v]:absents)maxabs=max(maxabs,v);
    }
    for(int i=4;i<7;i++)maxchange=max(maxchange,Q(pi[i]+rho*peak[23+i]));
    assert(minsum>f(95,100)&&single>0&&maxabs*maxchange<1);
    for(int i=0;i<7;i++)assert(rho*peak[16+i]<1);
    for(int i=0;i<20;i++)assert(rho*maxH[i]<1);
    auto power=[&](int i,const Dir &x)->Q{
        return sq(x[i]+x[16+i])+2*x[i]*x[16+i];
    };
    auto tail=[&](int i)->Q{
        Q b=peak[16+i];return 2*(1+b)*b+rho*sq(b);
    };
    auto evaluate=[&](const Dir &x,bool remainder){
        Q lin,quad,err;
        for(int i=0;i<9;i++)lin+=M*x[7+i];
        for(int i=0;i<7;i++){
            lin+=2*g*sq(t[i])*(x[i]+x[16+i])-m[i]*(pi[i]*x[i]+x[23+i]);
            quad+=g*sq(t[i])*power(i,x)-m[i]*x[i]*x[23+i];
            if(remainder)err+=g*sq(t[i])*tail(i);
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
            if(!remainder)continue;
            Q jmax=peak[30+k];
            assert(rho*jmax<1);
            Q eb=B*(beta[k]+sq(gap[k])*(2+rho+jmax)/(1-rho*jmax));
            Q ec=v.c*tail(i)+v.d*tail(j);
            auto cm=[&](int n)->Q{
                Q b=peak[16+n];return 1+4*b+sq(b);
            };
            Q rest=B*(1+2*beta[k]+sq(gap[k]))+rho*eb+
                2*abs(R)*(v.c*cm(i)+v.d*cm(j)+rho*ec);
            Q lower=sq(1-rho)*C*sq(1-rho*(v.c*peak[16+i]+v.d*peak[16+j])/C);
            err+=abs(R)*eb+sq(R)*ec;
            err+=(sq(abs(diff)+rho*rest)/(4*lower)-sq(diff)/(4*C))/rho;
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
    for(int i:ids){
        assert(mat[i][i]>0);
        for(int j=i+1;j<7;j++)for(int k=i+1;k<7;k++)
            mat[j][k]-=mat[i][j]*mat[i][k]/mat[i][i];
    }
    // Separate, unexpanded evaluation at each vertex. Distribute the
    // label coefficients by scanning ordered source and destination bits.
    auto direct=[&](const Dir &x)->Q{
        Matrix form{};
        Q value,tt[7],p[9],pot[7],mass[7];
        for(int k=0;k<9;k++){
            p[k]=price[k]+rho*x[7+k];value-=M*p[k];
        }
        for(int i=0;i<7;i++){
            pot[i]=pi[i]+rho*x[23+i];
            mass[i]=m[i]*(1+rho*x[i]);
            tt[i]=t[i]*(1+rho*x[16+i])*(1+rho*x[i]);
            value+=mass[i]*pot[i]-g*sq(tt[i]);
            form[i][i]=2*g*tt[i]/mass[i];
            if(i<4)form[i][i]-=g*M;
        }
        for(int k=0;k<20;k++){
            int i=cells[k].i,j=cells[k].j;
            Q den=J[k]*(1+rho*x[30+k]),num=twiceH[k]*(1+rho*hrel(k,x));
            Vec w=delta(i,j);
            form[i][j]+=num;
            for(int u=0;u<4;u++)for(int v=0;v<7;v++)if(delta(u,v)==w)
                form[min(u,v)][max(u,v)]-=den;
            Q c=g*sq(tt[i])/(2*sq(M)),P=p[i];
            if(i!=j){c+=g*sq(tt[j])/(2*sq(M));P+=p[j];}
            if(w[2]==0&&abs(w[0])+abs(w[1])==1)P+=p[7+abs(w[1])];
            Q B=mass[i]*mass[j]*sq(num)/(4*den);
            value-=sq(B-P)/(4*c);
        }
        for(auto &v:cells){
            Q want=pot[v.j];
            if(v.i!=v.j&&(v.j<4||v.i>=4))want+=pot[v.i];
            assert(contains0(form[v.i][v.j]-want));
        }
        return value;
    };
    for(auto &x:corners){
        auto [l,q,r]=evaluate(x,true);
        assert(contains0(l)&&q<0&&r<21);
        assert(direct(x)>0);
    }
    assert(gain-rho*21>f(48,100000));
    cout<<"5 positive pivots, 72 interval vertex checks, gain > .00048\n";
}
// Uniform derivative test along the segment (epsilon,M+k epsilon).
// The root case has radius and endpoint zero.
pair<Q,Q> derivatives(const Data& d,Q radius,Q endpoint,Q start=0){
    Matrix a{},z{},dz{};
    V m{},y{},r{},row{},dr{},E{},dE{};
    Q Y,eps(start.lo,endpoint.hi),budget=d.M+eps*f(3,10);
    Q plus(0,radius.hi),both(-radius.hi,radius.hi);
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)a[i][j]=plus;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        a[i][j]=a[j][i]=d.box[k]+both;
        assert(a[i][j]>0);
    }
    map<Vec,Q> D,G;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        if(i>=4||j<4)m[i]+=a[i][j];
        if(i<4&&j>=4){Y+=a[i][j];y[i]+=a[i][j];}
        if(i<4||j<4)D[delta(i,j)]+=a[i][j];
        else G[delta(i,j)]+=a[i][j];
    }
    Q s;
    for(int i=0;i<7;i++){
        s=max(s,abs(m[i]/d.m[i]-1));
        r[i]=y[i]/m[i];
    }
    s=min(s,f(31,100000));
    Q perturb(-3*s.hi,3*s.hi);
    Q prices[9];
    for(int k=0;k<9;k++)prices[k]=d.price[k]+(k==5?Q(0):perturb);
    Q N0=1+eps*(1+Y);
    map<Vec,Q> label;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        Vec w=delta(i,j);
        Q cost,beta;
        if(W[i][j]){
            cost=sq(a[i][j])/(m[i]*m[j]*D[w]);
            beta=G[w]/D[w];
        }else{
            assert((min(i,j)==0&&max(i,j)==3)||((i<4)!=(j<4)));
            assert(G[w].hi==0);
            cost=plus/(m[i]*m[j]);
        }
        Q A=1+eps*r[i],B=1+eps*r[j],C=1+eps*beta;
        z[i][j]=cost*N0/(A*B*C);
        dz[i][j]=z[i][j]*((1+Y)/N0-r[i]/A-r[j]/B-beta/C);
        row[i]+=z[i][j];dr[i]+=dz[i][j];label[w]+=dz[i][j];
        E[i]+=sq(z[i][j]);dE[i]+=2*z[i][j]*dz[i][j];
    }
    Q normal,minusBudget;
    for(int i=0;i<7;i++){
        Q b=1-E[i]/(2*sq(budget));assert(b>0);
        normal+=prices[i]*dr[i]+g*D[Vec{}]*(dz[i][i]/b+
            z[i][i]*dE[i]/(2*sq(budget*b)));
        minusBudget+=prices[i]+g*D[Vec{}]*z[i][i]*E[i]/(sq(budget*b)*budget);
    }
    for(int k=0;k<2;k++){
        Vec w{};w[k]=1;
        normal+=prices[7+k]*label[w];minusBudget+=prices[7+k];
    }
    minusBudget+=g*D[Vec{}];
    return {normal,minusBudget};
}
// Quadratic series in the light scale, each coefficient carrying
// first partial derivatives in the 20 retained cells.
struct Jet{
    AD v,d,s;
    Jet(long c=0):v(c){}
    Jet(AD a,AD b=0,AD c=0):v(a),d(b),s(c){}
};
Jet operator+(const Jet&a,const Jet&b){return {a.v+b.v,a.d+b.d,a.s+b.s};}
Jet operator-(const Jet&a,const Jet&b){return {a.v-b.v,a.d-b.d,a.s-b.s};}
Jet operator*(const Jet&a,const Jet&b){
    return {a.v*b.v,a.d*b.v+a.v*b.d,a.s*b.v+a.d*b.d+a.v*b.s};
}
Jet operator/(const Jet&a,const Jet&b){
    AD v=a.v/b.v,t=(a.d-v*b.d)/b.v;
    return {v,t,(a.s-v*b.s-t*b.d)/b.v};
}
Jet& operator+=(Jet&a,const Jet&b){return a=a+b;}
Jet sq(const Jet&a){return a*a;}
Jet series(const Data& d,const Point& velocity,Point& rhs){
    Jet X[20],M(AD(d.M),AD(velocity[28])),eps(0,1),Y,m[7],row[7],energy[7],loop[7],tr;
    map<Vec,Jet> D,cost;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        Jet q(AD(d.box[k]),AD(velocity[k]));
        q.v.d[k]=1;X[k]=q;
        if(i==j&&j<4)tr+=q;
        m[j]+=q;
        if(i!=j)m[i]+=i<4&&j>=4?eps*q:q;
        if(i<4&&j>=4)Y+=q;
        D[delta(i,j)]+=i>=4?eps*q:q;
    }
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];Vec w=delta(i,j);
        Jet z=(1+eps*(1+Y))*sq(X[k])/(m[i]*m[j]*D[w]);
        cost[w]+=z;row[i]+=z;energy[i]+=sq(z);
        if(i!=j){row[j]+=z;energy[j]+=sq(z);}
        else loop[i]=z;
    }
    Jet priced,circle;
    for(int i=0;i<7;i++){
        if(i!=5)rhs[20+i-(i>5)]=(row[i]-M).d.v;
        priced+=Jet(AD(d.price[i]))*(row[i]-M);
        circle+=loop[i]/(1-energy[i]/(2*sq(M)));
    }
    for(int i=0;i<2;i++){
        Vec w{};w[i]=1;
        rhs[26+i]=(cost[w]-M).d.v;
        priced+=Jet(AD(d.price[7+i]))*(cost[w]-M);
    }
    Jet phi=tr*(circle-M);
    rhs[28]=phi.d.v;
    priced+=Jet(AD(g))*phi;
    for(int k=0;k<20;k++)rhs[k]=priced.d.d[k];
    return priced;
}
Q second(const Data& d,Q slope,Q den){
    Point rhs{},zero{};
    Jet normal=series(d,zero,rhs);
    assert(contains0(normal.d.v-slope*den));
    Mat A=evaluateRoot(d.box).jac,B=inverse(A);
    Point v=mult(B,rhs);
    for(auto &x:v)x=mid(-x);
    auto residual=mult(A,v);
    for(int i=0;i<n;i++)residual[i]+=rhs[i];
    auto error=mult(B,residual);
    Q radius=f(1,1000000000000000L);
    for(int i=0;i<n;i++){
        Q sum;
        for(int j=0;j<n;j++){
            Q a=i==j;
            for(int k=0;k<n;k++)a-=B[i][k]*A[k][j];
            sum+=abs(a);
        }
        assert(sum<f(1,2)&&abs(error[i])<radius/2);
        v[i]+=Q(-radius.hi,radius.hi);
    }
    assert(contains0(v[28]-slope));
    Jet result=series(d,v,rhs);
    for(int i=20;i<29;i++)assert(contains0(rhs[i]));
    return result.s.v/den;
}
int main(){
    auto d=isolate();
    Q Y,den,num;
    V y{};
    map<Vec,Q> G;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        if(i>=4)G[delta(i,j)]+=d.box[k];
        if(i<4&&j>=4){Y+=d.box[k];y[i]+=d.box[k];}
    }
    for(int i=0;i<7;i++)num+=(d.pi[i]-d.box[29+(i>=4)])*((1+Y)*d.m[i]/2-y[i]);
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        if(i>=4||j<4)num-=d.J[k]*G[delta(i,j)];
    }
    num-=g*d.M*G[Vec{}];
    for(auto p:d.price)den+=p;
    Q tr;
    for(int k=0;k<20;k++){
        auto [i,j]=edges[k];
        if(i==j&&i<4)tr+=d.box[k];
        den+=g*(sq(d.t[i])+(i==j?Q(0):sq(d.t[j])))*sq(d.z[k])/(sq(d.M)*d.M);
    }
    den+=g*tr;
    auto [a,b]=derivatives(d,0,0);
    assert(contains0(a-num)&&contains0(b-den));
    Q slope=num/den;
    Q quadratic=second(d,slope,den);
    assert(num>f(44797,100000)&&num<f(44798,100000));
    assert(den>f(125482,100000)&&den<f(125483,100000));
    assert(slope>f(35700056533159L,100000000000000L)&&slope<f(35700056533160L,100000000000000L));
    assert(quadratic>f(-724602343425L,1000000000000L)&&quadratic<f(-724602343423L,1000000000000L));
    cout<<"linear coefficient in (.35700056533159, .35700056533160)\n";
    cout<<"quadratic coefficient in (-.724602343425, -.724602343423)\n";
    curvature(d);
    Q worst=1;
    for(int k=0;k<64;k++){
        auto [x,y]=derivatives(d,f(1,10000),f(k+1,6400),f(k,6400));
        worst=min(worst,x-f(3,10)*y);
    }
    assert(worst>f(14,1000));
    cout<<"64 scale intervals, derivative along budget slope .30 exceeds .014\n";
}
