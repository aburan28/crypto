#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <gmpxx.h>
#ifdef NDEBUG
#error "Assertions required"
#endif
using namespace std;
using Q=mpq_class;
using Table=array<array<long,7>,7>;
static_assert(sizeof(long)>=8);
const Table nearLimit={{
    {933639515260962,835126172971308,771901663597370,0,23391085,0,0},
    {835126172971308,839010216163478,18923878043012,824403793315401,8223256,10607283,0},
    {771901663597370,18923878043012,780742388103684,826231328971844,0,0,21208978},
    {0,824403793315401,826231328971844,893434206673686,0,0,11855373},
    {23391085,8223256,0,0,26861896,22370994,34823815},
    {0,10607283,0,0,22370994,4279005,1721511},
    {0,0,21208978,11855373,34823815,1721511,21533895},
}};
const Table interior={{
    {9261631612,8168098301,7689444116,0,49003345,0,0},
    {8168098301,8211230169,205478733,8248204424,15333201,23692413,0},
    {7689444116,205478733,7753145942,8245438028,0,0,43477021},
    {0,8248204424,8245438028,8999756266,0,0,22796948},
    {49003345,15333201,0,0,55427323,47573501,70728825},
    {0,23692413,0,0,47573501,10269975,3902256},
    {0,0,43477021,22796948,70728825,3902256,42196490},
}};
Q sq(Q x){return x*x;}
Q frac(long a,long b){return Q(a)/b;}
const Q M=frac(232,125),alpha=frac(43,100),t=alpha;
const Q den=2*alpha+(1-alpha)*t*t;
const Q g=t*t/den,p=4*alpha*t/sq(den);
const Q k=frac(3182,1000),a=frac(2918,10000),b=frac(9564,10000);
const Q h=frac(161,100),c0=frac(4284,1000),c1=frac(-5961,1000);
const Q c2=frac(-28,10),c3=frac(189,1000);
Q residual(Q x,Q y,Q d){
    Q s=M-3+x,T=1+x+y,B=1+(x*x+y*y)/3+3*d*d/2;
    Q K=M*s+(1/alpha-1)*(M-B),A=(1-x/3+d)/4;
    Q C=1+M*(3-M)-3*M*M/4;
    assert(C>0);
    Q J=C*c0+(x-3*M/2)*c1/3+y*c2/3+3*d*c3/2;
    Q N=C*c0*c0+(c1*c1+c2*c2)/3+3*c3*c3/2;
    Q V=2*J-N*(h*A+(1-s)/(2*h))/2;
    return 2*k*T-k*k*K+p/M*(a*(2*T-7*s)+b*V)-7*(1-g+p*t);
}
long down(Q v){
    Q x=1000000000*v;assert(x>=0);
    mpz_class n=x.get_num()/x.get_den();
    return n.get_si();
}
void lower(){
    assert(sq(a)+sq(b)<1);
    assert(2*alpha>3*(1-alpha)*sq(t));
    assert(g+p*(1-t)<1/(1+alpha));
    Q z=residual(0,0,0),minimum=z;
    array<Q,3> u{},v{};
    for(int j=0;j<3;j++){
        Q plus=residual(j==0,j==1,j==2);
        Q minus=residual(-(j==0),-(j==1),-(j==2));
        u[j]=(plus+minus)/2-z;
        v[j]=(plus-minus)/2;
        assert(u[j]>0);
        minimum-=sq(v[j])/(4*u[j]);
    }
    for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++)for(int l=-1;l<=1;l++){
        Q expect=z;int r[]={i,j,l};
        for(int m=0;m<3;m++)expect+=u[m]*r[m]*r[m]+v[m]*r[m];
        assert(expect==residual(i,j,l));
    }
    assert(minimum>frac(3,100));
    cout<<"quadratic minimum rounded down in billionths "<<down(minimum)<<"\n";
}
int key(int i){return (i&1)+3*(i>>1&1)+9*(i>>2);}
// For the first array, upper-bound every cost simultaneously for 0<t<=1.
void envelope(const Table& q,bool family,Q budget){
    long total=0,m[7]={},s[27]={};
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        long w=q[i][j];assert(w>=0&&w==q[j][i]);
        total+=w;
        if(!family||i>=4||j<4)m[i]+=w;
        if(!family||i<4||j<4)s[13+key(j)-key(i)]+=w;
    }
    Q label[27],circle,maxrow;
    for(int i=0;i<7;i++){
        assert(m[i]>0);
        Q row,e,diag;
        for(int j=0;j<7;j++)if(q[i][j]){
            int w=13+key(j)-key(i);assert(s[w]>0);
            Q z=Q(total)*sq(q[i][j])/m[i]/m[j]/s[w];
            label[w]+=z;row+=z;e+=z*z;
            if(i==j)diag=z;
        }
        assert(e<2*sq(budget));
        circle+=diag/(1-e/(2*sq(budget)));
        maxrow=max(maxrow,row);
    }
    Q maxlabel=*max_element(label,label+27);
    assert(max({maxrow,maxlabel,circle})<budget);
    cout<<"mass numerator sum "<<total<<"\n";
    cout<<"upper billionths "<<down(maxrow)+1<<" "<<down(maxlabel)+1<<" "<<down(circle)+1<<"\n";
    if(!family)assert(frac(*min_element(m,m+7),total)>frac(85,100000));
}
// A second calculation builds the normalized law and groups vector
// differences. Check the original inequalities and the trace identities.
using Vec=array<int,3>;
Vec diff(int i,int j){
    Vec w{};
    for(int k=0;k<3;k++)w[k]=((j>>k)&1)-((i>>k)&1);
    return w;
}
void audit(const Table& a,Q scale,Q budget){
    Q q[7][7],m[7],sum;
    map<Vec,Q> s,zsum;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        q[i][j]=a[i][j];
        if(i>=4||j>=4)q[i][j]*=scale;
        sum+=q[i][j];
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        q[i][j]/=sum;m[i]+=q[i][j];s[diff(i,j)]+=q[i][j];
    }
    Q mean[3],matrix[3][6];
    for(int h=0;h<3;h++)for(int i=0;i<7;i++)if(i>>h&1)mean[h]+=m[i];
    Q f[7][3];
    for(int i=0;i<7;i++)for(int h=0;h<3;h++)f[i][h]=((i>>h)&1)-mean[h];
    for(int h=0;h<3;h++)for(int k=0;k<3;k++){
        matrix[h][3+k]=h==k;
        for(int i=0;i<7;i++)matrix[h][k]+=m[i]*f[i][h]*f[i][k];
    }
    for(int h=0;h<3;h++){
        Q pivot=matrix[h][h];assert(pivot>0);
        for(auto &v:matrix[h])v/=pivot;
        for(int k=0;k<3;k++)if(k!=h){
            Q u=matrix[k][h];
            for(int j=0;j<6;j++)matrix[k][j]-=u*matrix[h][j];
        }
    }
    Q x,T,U,hs,weighted,zero,circle,d;
    for(int i=0;i<7;i++){
        Q row,energy,diag;
        for(int j=0;j<7;j++){
            Vec w=diff(i,j);
            if(s[w]==0)continue;
            Q z=sq(q[i][j])/(m[i]*m[j]*s[w]);
            zsum[w]+=z;row+=z;energy+=z*z;
            weighted+=m[i]*z;hs+=s[w]*z;
            if(i==j){diag=z;zero+=m[i]*z;}
            for(int h=0;h<3;h++)for(int k=0;k<3;k++)
                x+=q[i][j]*f[i][h]*matrix[h][3+k]*f[j][k];
        }
        assert(row<budget);
        circle+=diag/(1-energy/(2*sq(budget)));
        T+=q[i][i]/m[i];U+=sq(q[i][i]/m[i]);
    }
    assert(circle<budget);
    for(auto &kv:zsum)assert(kv.second<budget);
    for(int h=0;h<3;h++){
        Q cross;
        for(auto &kv:s)if(kv.first[h]==1)cross+=kv.second;
        Q deficit=x/3-1+cross/(mean[h]*(1-mean[h]));
        d=max(d,deficit);
    }
    Q y=T-1-x,B=1+(sq(x)+sq(y))/3+3*sq(d)/2;
    assert(B<=hs&&hs<=budget*(1-s[Vec{}])+U);
    assert(weighted-zero>=3-x&&zero>=s[Vec{}]);
    for(auto &kv:s)if(kv.first!=Vec{})assert(kv.second<=(1-x/3+d)/4);
}
int main(){
    lower();
    envelope(nearLimit,true,frac(19980562,10000000));
    envelope(interior,false,frac(199999,100000));
    for(int i=0;i<=20;i++)audit(nearLimit,frac(1,1L<<i),frac(19980562,10000000));
    audit(interior,1,frac(199999,100000));
    cout<<"22 direct rational checks passed\n";
}
