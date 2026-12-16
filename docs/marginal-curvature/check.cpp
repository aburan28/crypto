#include <array>
#include <map>
#include <cassert>
#include <iostream>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using Q=mpq_class;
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
#include <cmath>
using V=array<Q,7>;
vector<V> vertices(Q *m,int start,int end){
    vector<V> out;
    for(int k=start;k<end;k++)for(int mask=0;mask<(1<<end);mask++){
        if(mask&((1<<start)-1)||mask&(1<<k))continue;
        V x{};
        for(int i=start;i<end;i++)if(i!=k){
            x[i]=(mask>>i&1)?1:-1;
            x[k]-=m[i]*x[i]/m[k];
        }
        if(abs(x[k])<=1)out.push_back(x);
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
void audit(double reg,Q rho,Q gain,Q linearCap,Q cubicCap,Q left){
    Q M=f(199805596198L,100000000000L);
    Q H,L,m[7],t[7],pi[7],price[9];
    long ts[]={424553706887,382858846300,375654063454,408173293972,270006909973,120080602353,268932353262};
    long ps[]={1729429652181,1491960364030,1639988049266,1175218671168,999999992714,1000000043990,999999972203};
    long js[]={223845196161,1843932621396,1970790919199,423695127946,196392699702,6833037205468,1923503700965,409552604119,192135359295,192662931865,1723290837734,384169507445,153777605543,590447376484,38450185837,547837740621,887544493553,8455513,3701088792172,5404498584};
    long prices[]={185259127,202256039,208720275,138280670,82819788,0,9566067,43759716,86927290};
    const long scale=1000000000000L;
    Q trace;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        assert(W[i][j]==W[j][i]&&W[i][j]>=0);
        if(i<4&&j<4){H+=W[i][j];if(i==j)trace+=W[i][j];}
        if(i>=4)L+=W[i][j];
        if(i>=4||j<4)m[i]+=W[i][j];
    }
    Q g=f(227525095,1000000000)*H/trace;
    Q base;
    for(int i=0;i<9;i++){price[i]=f(prices[i],1000000000);base-=M*price[i];}
    for(int i=0;i<7;i++){
        m[i]/=i<4?H:L;t[i]=f(ts[i],scale);pi[i]=f(ps[i],scale);
        base+=pi[i]*m[i]-g*sq(t[i]);
    }
    // Check the reference directly, and separate the swapped light masses.
    assert((1+f(3,10000))*m[5]<(1-f(3,10000))*m[6]);
    Matrix a{};
    map<Vec,Q> D,cost;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        a[i][j]=Q(W[i][j])/(i<4&&j<4?H:L);
        if(i<4||j<4)D[delta(i,j)]+=a[i][j];
    }
    Q circle;
    for(int i=0;i<7;i++){
        Q row,energy,loop;
        for(int j=0;j<7;j++)if(a[i][j]>0){
            Vec w=delta(i,j);
            assert(D[w]>0);
            Q z=sq(a[i][j])/(m[i]*m[j]*D[w]);
            cost[w]+=z;row+=z;energy+=sq(z);
            if(i==j)loop=z;
        }
        assert(row<M);
        circle+=loop/(1-energy/(2*sq(M)));
    }
    assert(circle<M);
    for(auto [w,total]:cost)assert(total<M);
    auto root=[&](int i)->Q{return 2*g*t[i]/m[i];};
    vector<Cell> cells;
    map<Vec,Q> sums;
    for(int i=0;i<7;i++)for(int j=i;j<7;j++)if(W[i][j]){
        auto c=[&](int k)->Q{return g*sq(t[k])/(2*sq(M));};
        Cell v{i,j,c(i),i==j?Q(0):c(j),0,0};
        v.price[i]=v.price[j]=1;
        if(delta(i,j)==Vec{1,0,0})v.price[7]=1;
        if(delta(i,j)==Vec{0,1,0})v.price[8]=1;
        assert(cells.size()<20);
        sums[delta(i,j)]+=f(js[cells.size()],scale);
        cells.push_back(v);
    }
    assert(cells.size()==20);
    for(int i=0;i<4;i++)for(int j=i+1;j<7;j++)if(!W[i][j])assert(!sums[delta(i,j)]);
    Q J[20],twiceH[20];
    for(int k=0;k<20;k++){
        Cell &v=cells[k];int i=v.i,j=v.j;
        J[k]=f(js[k],scale);
        Q h=pi[j];
        if(i!=j&&(i>=4||j<4))h+=pi[i];
        if(i<4)h+=sums[delta(i,j)];
        if(i==j){h-=root(i);if(i<4)h+=g*M;}
        twiceH[k]=h;
        assert(h>0&&J[k]>0);
        v.B=m[i]*m[j]*sq(h)/(4*J[k]);
        Q P;
        for(int l=0;l<9;l++)P+=v.price[l]*price[l];
        v.r=(v.B-P)/(2*(v.c+v.d));
        base-=(v.c+v.d)*sq(v.r);
    }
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
    Q minsum=10,maxabs=0,maxchange=0,single=10;
    for(auto &x:corners){
        Q sum,p[9],b[7];
        for(int i=0;i<9;i++){
            p[i]=price[i]+rho*x[7+i];sum+=p[i];
            assert(p[i]>=0);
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
            assert(form[v.i][v.j]==want);
        }
        return value;
    };
    Q eps=f(15,1000000000000L);
    assert(base > -eps);
    for(auto &x:corners){
        auto [l,q,r]=evaluate(x,true);
        assert(l<linearCap&&r<cubicCap);
        assert(direct(x)>=base-rho*(l+rho*(q+rho*r)));
    }
    auto margin=[&](Q s)->Q{
        return -eps-s*linearCap+sq(s)*(gain-s*cubicCap);
    };
    if(gain>0){
        assert(margin(left)>0&&margin(rho)>0);
        cout<<"exclusion at reference budget on ["<<left<<", "<<rho<<"]\n";
    }else{
        assert(M+margin(rho)/f(95,100)>f(19901,10000));
        cout<<"budget > 1.9901 through relative radius "<<rho<<"\n";
    }
    cout<<"5 positive pivots, 72 exact vertex checks, quadratic gain "<<gain<<"\n";
}
int main(){
    audit(0,f(7,100000),f(155,10000),f(11,1000000000),123,f(4,100000));
    audit(.01,f(3,10000),f(7,1000),f(16,1000000000),21,f(6,100000));
    audit(.035,f(58,1000),0,f(11,1000000000),f(386,10),0);
}
