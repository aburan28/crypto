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
void audit(Q M,Q rho,Q minMass){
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
    // Verify the targets anew, using the label incidences in bit coordinates.
    Q bound=-M*(nu[0]+nu[1]),factor=sq(1+rho);
    Matrix linear{};
    map<Vec,Q> unseen;
    for(int i=0;i<7;i++){
        bound-=M*mu[i]+g*sq(t[i]);
        linear[i][i]=2*g*t[i]/((1+rho)*m[i]);
        if(i<4)linear[i][i]-=g*M;
    }
    for(int i=0;i<7;i++)for(int j=i;j<7;j++){
        Vec w=delta(i,j);
        Q c=g*sq(t[i])/(2*sq(M)),p=mu[i];
        if(i!=j){c+=g*sq(t[j])/(2*sq(M));p+=mu[j];}
        if(w==Vec{1,0,0})p+=nu[0];
        if(w==Vec{0,1,0})p+=nu[1];
        Q r=target[i][j];
        assert(c>f(1,10000));
        if(i==5&&j==6&&rho>0)continue;
        bound-=c*sq(r);
        p+=2*c*r;
        assert(p>0);
        if(D[w]==0){
            if(i<4&&j>=4)unseen[w]+=f(11,10)*factor*m[i]*m[j]/p;
            else{
                assert(i==0&&j==3);
                linear[i][j]+=p/(factor*m[i]*m[j]);
            }
            continue;
        }
        Q u=a[i][j]/D[w];
        linear[i][j]+=2*p*u/(m[i]*m[j]);
        for(int k=0;k<4;k++)for(int l=0;l<7;l++)if(delta(k,l)==w)
            linear[min(k,l)][max(k,l)]-=factor*p*sq(u)/(m[i]*m[j]);
    }
    for(auto [w,v]:unseen)assert(v<1);
    for(int i=0;i<4;i++)for(int j=4;j<7;j++)
        if(!D[delta(i,j)])linear[i][j]+=f(11,10);
    Q penalty[7]{};
    for(int i=0;i<7;i++)for(int j=i;j<7;j++){
        Q price=pi[j];
        if(i!=j&&(j<4||i>=4))price+=pi[i];
        Q diff=price-linear[i][j];
        if(rho==0&&a[i][j]>0)assert(diff==0);
        if(i==5&&j==6&&rho>0)continue;
        if(i!=j&&(j<4||i>=4)){diff/=2;if(diff>penalty[i])penalty[i]=diff;}
        if(diff>penalty[j])penalty[j]=diff;
    }
    for(int i=0;i<7;i++)bound+=m[i]*(pi[i]-penalty[i]-rho*abs(pi[i]-penalty[i]));
    // Final coefficient comparison uses only the proposed lower prices.
    Q low[7];
    for(int i=0;i<7;i++)low[i]=pi[i]-penalty[i];
    for(int i=0;i<7;i++)for(int j=i;j<7;j++){
        Q want=low[j];
        if(i!=j&&(i>=4||j<4))want+=low[i];
        if(rho==0&&a[i][j]==0)assert(linear[i][j]-want>f(9,100));
        if(rho>0&&i==5&&j==6)assert(want<3);
        else assert(linear[i][j]>=want);
    }
    if(rho>0){
        assert(bound>3*minMass);
        cout<<"relative radius "<<rho<<" at "<<M<<" forces Z56 > "<<minMass<<"\n";
    }else if(minMass==0){
        assert(bound>f(3,10000000000000L));
        cout<<"fixed masses excluded at 1.998055961968, margin > 3e-13\n";
    }else{
        Q circle;
        map<Vec,Q> cost;
        for(int i=0;i<7;i++){
            Q row;
            for(int j=0;j<7;j++){
                row+=z[i][j];cost[delta(i,j)]+=z[i][j];
            }
            assert(row<M);
            circle+=z[i][i]/(1-e[i]);
        }
        for(auto [w,v]:cost)assert(v<M);
        assert(circle<M);
        Q c=g*(sq(t[5])+sq(t[6]))/(2*sq(M));
        assert(abs(target[5][6]-f(440813,1000000))<f(1,1000000));
        assert(bound+c*sq(f(49,1000000))>0);
        assert(bound>-f(9,1000000000000L));
        cout<<"reference passes at 1.998055961975, forced |z56 - .440813| < .00005\n";
    }
}
int main(){
    audit(f(1998055961968L,1000000000000L),0,0);
    audit(f(1998055961975L,1000000000000L),0,1);
    audit(f(1999,1000),f(1,100000),f(3,100000));
    audit(f(19981,10000),f(1,10000),f(1,10000));
}
