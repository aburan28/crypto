#include <gmpxx.h>
#include <array>
#include <iostream>
#include <cassert>
#ifdef NDEBUG
#error assertions required
#endif
using Q=mpq_class;
using Z=mpz_class;
struct Cell{int i,j;const char* digits;};
// #8280, check.txt, coordinates 0 through 19, floors at 10^25.
Cell cells[]={
{0,0,"933639631098235465723829"},
{0,1,"835126178775361590858879"},
{0,2,"771901601971499459637950"},
{0,4,"951656204780665043668038"},
{1,1,"839010323506927632464020"},
{1,2,"18923865510096717778053"},
{1,3,"824403757773658813020922"},
{1,4,"334559591593408808971768"},
{1,5,"431552722822013178998526"},
{2,2,"780742414698925385120986"},
{2,3,"826231272410884807052843"},
{2,6,"862878249237645914775774"},
{3,3,"893434277812908739993863"},
{3,6,"482330787452631609592912"},
{4,4,"1092864844706623031759338"},
{4,5,"910154249199596622349517"},
{4,6,"1416792083295626442685279"},
{5,5,"174089478427439341734934"},
{5,6,"70038899655634573228073"},
{6,6,"876097656677857793972964"},
};
void checkLaws();
int main(){
    Z unit("10000000000000000000000000");
    Z lo[7]{},hi[7]{};
    // X rows count only X. Light rows count reverse cross cells and Z.
    for(auto c:cells)for(int i=0;i<7;i++){
        if(c.i!=i&&c.j!=i)continue;
        if(i<4&&c.j>=4)continue;
        lo[i]+=Z(c.digits);
        hi[i]+=Z(c.digits)+1;
    }
    const long ref[]={25440693,25174641,23977992,25406674,47060270,37081377,15858354};
    for(int i=0;i<7;i++){
        int v=i<4?(i^3):i;
        int j=(v&4)|((v&1)<<1)|((v&2)>>1);
        Q r=Q(ref[i])/100000000;
        assert(r*98001/100000-Q(3)/5000000>Q(98)*hi[j]/(100*unit));
        assert(r*101999/100000+Q(3)/5000000<Q(102)*lo[j]/(100*unit));
    }
    std::cout<<"seven exact chart conversions verified\n";
    checkLaws();
}

#include <map>
#include <random>
#include <algorithm>
using Step=std::array<int,3>;

// Generate actual symmetric tables with the prescribed positive
// marginals. The samples are for identities only, with no feasibility
// assumption. All horizontal and cross denominators are exact.
void checkLaws(){
    std::mt19937 rng(8464);
    Q c=Q(1998056000L)/1998055962L,delta=Q(19)/1000000000;
    for(int task=0;task<8;task++)for(int n=0;n<256;n++){
        auto index=[&](int i){return i<4?(i^(task%4)):i;};
        auto step=[&](int i,int j){
            Step d{};
            for(int k=0;k<3;k++)d[k]=((index(j)>>k)&1)-((index(i)>>k)&1);
            return d;
        };
        Q U=Q(n==0?100000:n==1?500000:100000+rng()%400001)/1000000000000L;
        Q A=1-U,a=U/A;
        Q p=Q(496+rng()%33)/1024,t=Q(992+rng()%33)/1024,w=Q(960+rng()%65)/1024;
        Q h[]={p,p*t*t,1-p,(1-p)*t*t*w*w};
        if(task>=4)std::swap(h[2],h[3]);
        Q S=h[0]+h[1]+h[2]+h[3];
        Q x[]={Q(24+rng()%5)/64,Q(22+rng()%3)/64,0};
        x[2]=1-x[0]-x[1];
        Q norm=x[0]*x[0]+x[1]*x[1]+x[2]*x[2];
        Q m[7],q[7][7]{};
        for(int i=0;i<7;i++){
            if(i<4)m[i]=A*h[i]/S;
            else m[i]=U*x[i-4]*x[i-4]/norm;
            q[i][i]=m[i];
        }
        for(int i=0;i<7;i++)for(int j=0;j<i;j++){
            Q weight=n%3==0?Q(rng()%2)/12:Q(1+rng()%100)/1200;
            q[i][j]=q[j][i]=weight*std::min(m[i],m[j]);
            q[i][i]-=q[i][j];q[j][j]-=q[i][j];
        }
        std::map<Step,Q> mass,heavy,light;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            auto d=step(i,j);
            mass[d]+=q[i][j];
            if(i<4&&j<4)heavy[d]+=q[i][j];
            if(i>=4&&j>=4)light[d]+=q[i][j];
        }
        auto product=[&](int i,int j,int u,int v)->Q{
            assert(step(i,j)==step(u,v));
            if(!q[i][j]||!q[u][v])return 0;
            return q[i][j]*q[u][v]/mass.at(step(i,j));
        };
        Q F[7]{},G[7]{},expanded[7]{};
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            if(!q[i][j])continue;
            auto d=step(i,j);
            if((i<4)==(j<4)){
                Q layer=i<4?A:U;
                F[i]+=q[i][j]*heavy[d]/(mass.at(d)*layer*A);
                G[i]+=q[i][j]*light[d]/(mass.at(d)*layer*U);
            }else if(i<4)G[i]+=q[i][j]/(A*U);
            else F[i]+=q[i][j]/(A*U);
        }
        for(int i=0;i<7;i++)for(int j=4;j<7;j++){
            Q layer=i<4?A:U;
            expanded[i]+=product(i,i,j,j)/(layer*U);
            if(i!=j)expanded[i]+=product(i,j,i,j)/(layer*U);
        }
        int links=0;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)
            for(int u=4;u<7;u++)for(int v=u+1;v<7;v++){
                if(step(i,j)!=step(u,v))continue;
                Q term=(product(i,j,u,v)+product(i,u,j,v))/(A*U);
                expanded[i]+=term;expanded[j]+=term;links++;
            }
        assert(links==5);
        for(int i=0;i<7;i++){
            Q r=m[i]/(i<4?A:U);
            assert(G[i]==expanded[i]);
            assert(A*F[i]+U*G[i]==r);
            assert(r-c*F[i]==a*(c*G[i]-r)-(1+a)*(c-1)*r);
            assert(r-c*F[i]<=a*c*G[i]-(a+delta)*r);
        }
    }
    std::cout<<"14336 exact positive-scale row identities passed\n";
}
