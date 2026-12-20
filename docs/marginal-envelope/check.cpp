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
void audit(Q M,Q rho,bool cut){
    Q H,L,m[7],e[7],t[7];
    Matrix a{},z{},coef{},target{};
    map<Vec,Q> D,loss;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        assert(W[i][j]==W[j][i]&&W[i][j]>=0);
        if(i<4&&j<4)H+=W[i][j];
        if(i>=4)L+=W[i][j];
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        a[i][j]=Q(W[i][j])/(i<4&&j<4?H:L);
        if(i>=4||j<4)m[i]+=a[i][j];
        if(i<4||j<4)D[delta(i,j)]+=a[i][j];
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(a[i][j]>0){
        z[i][j]=sq(a[i][j])/(m[i]*m[j]*D.at(delta(i,j)));
        e[i]+=sq(z[i][j])/(2*sq(M));
    }
    Q mu[]={185259127,202256039,208720275,138280670,82819788,0,9566067};
    for(auto &v:mu)v/=1000000000;
    Q nu[]={f(43759716,1000000000),f(86927290,1000000000)};
    Q g=f(227525095,1000000000)/D.at(Vec{});
    for(int i=0;i<7;i++){
        t[i]=a[i][i]/(m[i]*(1-e[i]));
        coef[i][i]+=2*g*t[i]/m[i];
        if(i<4)coef[i][i]-=g*M;
    }
    for(int i=0;i<7;i++)for(int j=i;j<7;j++){
        Vec w=delta(i,j);
        Q p=mu[i]+g*sq(t[i])*z[i][j]/sq(M);
        if(i!=j)p+=mu[j]+g*sq(t[j])*z[i][j]/sq(M);
        if(w[2]==0&&abs(w[0])+abs(w[1])==1)p+=nu[abs(w[1])];
        target[i][j]=z[i][j];
        if(D[w]==0){
            if(i<4&&j>=4)continue;
            else {assert(i==0&&j==3);coef[i][j]+=p/(m[i]*m[j]);}
        }else{
            coef[i][j]+=2*p*a[i][j]/(m[i]*m[j]*D[w]);
            loss[w]+=p*z[i][j]/D[w];
        }
    }
    for(int i=0;i<4;i++)for(int j=i;j<7;j++){
        Vec w=delta(i,j);
        if(j<4&&i!=j){
            Vec rev=delta(j,i);
            coef[i][j]-=loss[w]+loss[rev];
        }else coef[i][j]-=loss[w];
        if(j>=4&&D[w]==0)coef[i][j]+=1;
    }
    Q pi[7];
    for(int i=0;i<7;i++){pi[i]=coef[i][i];}
    // Rebalance positive off-diagonal coefficients through energy targets.
    Matrix shift{};
    map<Vec,Q> rhs;
    auto residual=[&](int i,int j)->Q{
        return pi[j]+(j<4||i>=4?pi[i]:Q(0))-coef[i][j];
    };
    for(int i=4;i<7;i++)for(int j=i+1;j<7;j++){
        Q r=residual(i,j);
        shift[i][j]=r*a[i][j]/(2*z[i][j]);
        rhs[delta(i,j)]+=r*a[i][j]/D.at(delta(i,j));
    }
    for(int i=0;i<4;i++)for(int j=i+1;j<7;j++)if(a[i][j]>0)
        rhs[delta(i,j)]+=residual(i,j)*a[i][j]/D.at(delta(i,j));
    for(int i=0;i<4;i++)for(int j=i+1;j<7;j++)if(a[i][j]>0)
        shift[i][j]=(residual(i,j)+rhs[delta(i,j)])*a[i][j]/(2*z[i][j]);
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(a[i][j]>0){
        Q c=g*(sq(t[i])+sq(t[j]))/(2*sq(M));
        Q r=z[i][j]+shift[i][j]/(2*c);
        assert(r>0);
        target[i][j]=r;
    }
    Q h[7],base=0;
    vector<Cell> cells;
    for(int i=0;i<7;i++)h[i]=g*sq(t[i])/(2*sq(M));
    Q price[9],slack[9];
    for(int k=0;k<9;k++){
        price[k]=k<7?mu[k]:nu[k-7];slack[k]=M;
        base-=M*price[k];
    }
    V grad{};
    for(int i=0;i<7;i++){
        base+=pi[i]*m[i]-g*sq(t[i]);
        grad[i]=pi[i]*m[i]-2*g*sq(t[i]);
    }
    for(int i=0;i<7;i++)for(int j=i;j<7;j++)if(a[i][j]>0){
        if(cut&&i==5&&j==6)continue;
        if(cut&&i==1&&j==2)continue;
        Cell v{i,j,h[i],i==j?Q(0):h[j],target[i][j],0};
        v.price[i]=v.price[j]=1;
        if(delta(i,j)==Vec{1,0,0})v.price[7]=1;
        if(delta(i,j)==Vec{0,1,0})v.price[8]=1;
        for(int k=0;k<9;k++)if(v.price[k]){
            v.B+=price[k];slack[k]-=v.r;
        }
        v.B+=2*(v.c+v.d)*v.r;
        base-=(v.c+v.d)*sq(v.r);
        grad[i]+=2*v.c*sq(v.r)-v.B*v.r;
        grad[j]+=2*v.d*sq(v.r)-v.B*v.r;
        cells.push_back(v);
    }
    // Rebuild the induced linear coefficients from bit differences.
    Matrix linear{};
    for(int i=0;i<7;i++){
        linear[i][i]=2*g*t[i]/m[i];
        if(i<4)linear[i][i]-=g*M;
        assert(t[i]>0);
    }
    for(auto &v:cells){
        int i=v.i,j=v.j;
        Vec label=delta(i,j);
        Q U=a[i][j]/D.at(label);
        assert(v.r>0&&v.B>0&&v.c>0&&v.d>=0);
        linear[i][j]+=2*v.B*U/(m[i]*m[j]);
        for(int k=0;k<4;k++)for(int l=0;l<7;l++)if(delta(k,l)==label)
            linear[min(k,l)][max(k,l)]-=v.B*sq(U)/(m[i]*m[j]);
    }
    for(int i=0;i<7;i++)for(int j=i;j<7;j++){
        Q want=pi[j];
        if(i!=j&&(j<4||i>=4))want+=pi[i];
        if(i<4&&j>=4&&a[i][j]==0){
            assert(D[delta(i,j)]==0&&want<f(11,10));
        }else if((i==0&&j==3)||(cut&&i==1&&j==2)){
            assert(linear[i][j]==0);
        }else if(cut&&i==5&&j==6){
            assert(linear[i][j]==0&&want<f(201,100));
        }else assert(linear[i][j]==want);
    }
    // All subsequent acceptance tests are rational, even though the
    // vertex proposals use a floating least-squares fit.
    auto testPrices=[&](Q *p){
        Q sum;
        for(int i=0;i<9;i++){assert(p[i]>=0);sum+=p[i];}
        assert(sum>f(95,100));
        map<Vec,Q> check;
        for(int i=0;i<4;i++)for(int j=4;j<7;j++)if(a[i][j]==0){
            assert(p[i]+p[j]>0);
            check[delta(i,j)]+=f(11,10)*sq(1+rho)*m[i]*m[j]/(p[i]+p[j]);
        }
        for(auto [w,v]:check)assert(v<1);
        for(int i=0;i<=(cut?1:0);i++){
            int j=3-i;
            assert(p[i]+p[j]>sq(1+rho)*m[i]*m[j]*(pi[i]+pi[j]));
        }
    };
    testPrices(price);
    Q worst=0,max1=0,max2=0;
    int n=0;
    for(auto u:vertices(m,0,4))for(auto w:vertices(m,4,7)){
        for(int i=4;i<7;i++)u[i]=w[i];
        n++;
        double mat[9][10]{};
        auto slope=[&](const Cell &v)->Q{
            return v.B*(u[v.i]+u[v.j])-4*v.r*(v.c*u[v.i]+v.d*u[v.j]);
        };
        for(auto &v:cells){
            double x=slope(v).get_d(),weight=1/Q(v.c+v.d).get_d();
            for(int k=0;k<9;k++)if(v.price[k]&&k!=5){
                for(int l=0;l<9;l++)if(v.price[l]&&l!=5)mat[k][l]+=weight;
                mat[k][9]+=weight*x;
            }
        }
        mat[5][5]=1;
        if(cut)for(int i=0;i<9;i++)if(i!=5)mat[i][9]-=Q(2*sq(1-rho)*slack[i]/rho).get_d();
        for(int i=0;i<9;i++){
            double val=mat[i][i];assert(val>0);
            for(double &y:mat[i])y/=val;
            for(int j=0;j<9;j++)if(i!=j){
                double d=mat[j][i];for(int k=0;k<10;k++)mat[j][k]-=d*mat[i][k];
            }
        }
        Q y[9],lin,quad;
        Q normalized[2]{};
        for(int i=0;i<7;i++){normalized[i>=4]+=u[i]*m[i];assert(abs(u[i])<=1);}
        assert(normalized[0]==0&&normalized[1]==0);
        Q next[9];
        for(int i=0;i<9;i++){
            y[i]=f(llround(mat[i][9]*10000000),10000000);

            lin+=slack[i]*y[i];next[i]=price[i]+rho*y[i];
        }
        testPrices(next);
        for(int i=0;i<7;i++){
            lin-=grad[i]*u[i];quad+=g*sq(t[i]*u[i]);
        }
        for(auto &v:cells){
            Q diff=slope(v);
            for(int k=0;k<9;k++)if(v.price[k])diff-=y[k];
            int i=v.i,j=v.j;
            quad+=v.B*v.r*sq(u[i]+u[j])/4;
            quad+=sq(abs(diff)+rho*(v.B+2*v.r*(v.c+v.d)))/(4*(v.c+v.d)*sq(1-rho));
        }
        max1=max(max1,lin);max2=max(max2,quad);
        worst=max(worst,Q(lin*rho+quad*sq(rho)));
    }
    assert(n==72);
    if(cut){
        assert(base-worst>f(97,1000000));
        assert(f(97,1000000)>f(201,100)*f(48,1000000));
        cout<<"72 normalized vertices, 1.3% radius at 1.9981 forces Z56 > .000048\n";
    }else{
        Q eps=f(15,1000000000000L),L=f(51,1000000000),K=f(7711,1000);
        assert(base > -eps && max1<L && max2<K);
        auto envelope=[&](Q r)->Q{return M-(eps+L*r+K*sq(r))/f(95,100);};
        assert(envelope(rho)>f(199025,100000));
        assert(envelope(f(1,100))>f(199724,100000));
        assert(envelope(f(32,1000))<f(199,100));
        cout<<"72 normalized vertices, unrestricted loss < 1.5e-11 + 5.1e-8 r + 7.711 r^2\n";
        cout<<"conditional lower bounds 1.99724 at 1%, 1.99025 at 3.1%\n";
    }
}
int main(){
    audit(f(19981,10000),f(13,1000),true);
    audit(f(199805596198L,100000000000L),f(31,1000),false);
}
