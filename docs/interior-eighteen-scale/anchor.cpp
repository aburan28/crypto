#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <cassert>
#include <limits>
#include <map>
#include <cstdlib>
#include <cfenv>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using V=array<double,4>;
using L=array<double,7>;
constexpr int N=66;
using Row=array<double,N+1>;
using Rows=array<Row,7>;
long long calls,pivots,nodes,leaves;
// Search only. The warm inner dictionary and the outer multiplier search
// may fail without invalidating a certificate accepted by verify().
template<int n,int limit> struct Dictionary{
    int m=0,basic[limit],non[n];
    double tab[limit][n+1]{};
    Dictionary(){for(int j=0;j<n;j++)non[j]=j;}
    double* add(double rhs=0){
        assert(m<limit);fill_n(tab[m],n+1,0.);
        basic[m]=n+m;
        tab[m][n]=rhs;
        return tab[m++];
    }
    bool solve(const double *cost,double *solution,double *dual=nullptr){
        double obj[n+1]={};
        for(int j=0;j<n;j++)if(non[j]<n)obj[j]=-cost[non[j]];
        for(int i=0;i<m;i++)if(basic[i]<n)
            for(int j=0;j<=n;j++)obj[j]+=cost[basic[i]]*tab[i][j];
        for(int step=0;step<1800;step++){
            int j=min_element(obj,obj+n)-obj;
            if(obj[j]>-1e-8){
                fill(solution,solution+n,0.);
                for(int i=0;i<m;i++)if(basic[i]<n)solution[basic[i]]=tab[i][n];
                if(dual)for(int k=0;k<n;k++)if(non[k]>=n)dual[non[k]-n]=obj[k];
                return true;
            }
            int k=-1;
            for(int i=0;i<m;i++)if(tab[i][j]>1e-8 &&
                (k<0||tab[i][n]*tab[k][j]<tab[k][n]*tab[i][j]))k=i;
            if(k<0)return false;
            double v=tab[k][j];tab[k][j]=1;
            for(double &z:tab[k])z/=v;
            for(int i=-1;i<m;i++)if(i!=k){
                auto p=i<0?obj:tab[i];
                double t=p[j];if(t==0)continue;
                p[j]=0;for(int a=0;a<=n;a++)p[a]-=t*tab[k][a];
            }
            swap(basic[k],non[j]);
            if(n==N)pivots++;
        }
        return false;
    }
};
using LP=Dictionary<N,800>;
LP orig,work;
void reset(){
    work=orig;
    for(int i=0;i<work.m;i++)work.tab[i][N]+=2e-8*(1+(i*73)%193);
}
#include <numeric>
// Relax the left sides uniformly in the finite-scale cover.
constexpr double high=1.998056;
double M=high;
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(13-i)/2+j;}
int Z(int i,int j){
    if(i>j)swap(i,j);
    if(j<4)return 28+i*(5-i)/2+j;
    assert(i>=4);
    return i+j+30;
}
int shift,flip;
int C(int i,int j){return 49+3*i+j-4;}
// Edge ab in the square corresponds to jk in the light triangle.
// Tag labels by the endpoint of the same side of the translated edge.
struct Link{int a,b,j,k;};
Link links[5];
void setup(){
    auto &lp=orig;
    int n=0;
    for(int j=4;j<7;j++)for(int k=j+1;k<7;k++){
        int d=j^k;
        for(int a=0;a<4;a++)if(((a^shift^j)&d)==0)
            links[n++]={a,a^d,j,k};
    }
    assert(n==5);
    for(double u:{.7,1.,1.3,1.6,2.,2.5,3.,4.,5.}){
        auto a=lp.add();
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)a[D(i,j)]-=(i<4?1:-u)*(j<4?1:-u);
    }
    auto circle=[&](double a,double b,double c,bool equal){
        double weight[7]={1,1,1,1,a,b,c};
        auto row=lp.add();
        for(int i=0;i<7;i++){
            double v=weight[i];
            row[N]+=M*v*v;
            for(int j=0;j<7;j++)row[D(i,j)]+=v*weight[j];
            auto add=[&](int k,double t,double m=1){
                row[k]+=v*v*t/M;
                row[N]+=v*v*m*t*t/(2*M);
            };
            if(i<4){
                add(D(i,i),.36);
                add(Z(i,i^1),equal?.65:.63);
                add(Z(i,i^2),equal?.65:.63);
                for(int j=4;j<7;j++)add(C(i,j),equal?.11:(i==(shift^(j-4))?.22:.04));
            }else{
                add(D(i,i),equal?(i==4?.21:.06):.36*v*v);
                for(int j=4;j<7;j++)if(i!=j)
                    add(Z(i,j),equal?(min(i,j)==4?.68:.63):.7);
            }
        }
    };
    for(double b:{.08,.24})for(double c:{.56,.8})for(double a:{.4,.64,.88}){
        circle(a,b,c,false);circle(a,c,b,false);
    }
    for(double b:{.18,.38,.58})for(double a:{.38,.65,.92})circle(a,b,b,true);
    for(int k=0;k<16;k++){
        auto a=lp.add(M+.07*M*__builtin_popcount(k));
        for(int i=0;i<7;i++){
            a[D(i,i)]=1;
            if(k>>i&1){
                a[D(i,i)]+=.145;
                for(int j=0;j<7;j++)if(j!=i)a[j<4?Z(i,j):C(i,j)]+=.07;
            }
        }
    }
    for(int i=0;i<7;i++){
        auto a=lp.add(M);a[D(i,i)]=1;
        for(int j=0;j<7;j++)if(j!=i)
            a[(i<4)==(j<4)?Z(i,j):C(min(i,j),max(i,j))]=1;
    }
    auto a=lp.add(M);a[Z(0,1)]=a[Z(2,3)]=a[Z(4,5)]=1;
    a=lp.add(M);a[Z(0,2)]=a[Z(1,3)]=a[Z(4,6)]=1;
    auto bound=[&](int i,int j,int k,int extra=0){
        for(int s:{-7,-3,-1,0,1,3,7}){
            double u=pow(1.29,s);assert(u>.1&&u<10);
            auto b=lp.add();b[i]=-u;b[j]=-1/u;b[k]=2;
            if(extra)b[extra]=-u;
        }
    };
    for(int i=0;i<7;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
    bound(Z(0,1),Z(2,3),42);
    bound(Z(0,2),Z(1,3),43);
    for(int t=0;t<5;t++){
        auto [i,j,k,l]=links[t];
        bound(Z(i,j),Z(k,l),44+t);
        bound(C(i,k),C(j,l),61+t);
    }
    auto [i,j,k,l]=links[4];
    a=lp.add(M);a[Z(i,j)]=a[Z(k,l)]=1;
    a=lp.add(M);for(int m=0;m<3;m++)a[C(m^shift,m+4)]=1;
    for(int t=0;t<4;t++){
        auto [i,j,k,l]=links[t];
        if((i^shift)!=k-4){a=lp.add(M);a[C(i,k)]=a[C(j,l)]=1;}
    }
}
using T=array<double,3>;
struct Region{V lo,hi;array<T,3> tri;};
double sq(double x){return x*x;}
bool relax=true;

Rows makeRows(V u,const Region &box,T x){
    auto [p,t,w,r]=u;(void)r;
    V m{p,p,1-p,1-p},beta{0,1,double(flip),double(1-flip)};
    V y{1,1,1,1},n;
    int j=3-flip;
    y[j]=w;
    double S=0;
    for(int i=0;i<4;i++)S+=n[i]=m[i]*sq(y[i])*(beta[i]?t*t:1);
    // Interpolate in squared ratios away from zero. Divide the last
    // heavy equation by w there, using convexity of 1/sqrt(w^2).
    bool squared=box.lo[1]>=.25&&box.lo[2]>=.25;
    double dt=sq(box.hi[1]-box.lo[1])/4,dw=sq(box.hi[2]-box.lo[2])/4;
    double gap=dt*(p+(1-p)*sq(box.hi[2]))+dw*(1-p)*sq(t);
    if(squared)gap=0;
    Rows out{};
    for(int i=0;i<4;i++){
        auto &a=out[i];
        a[0]=y[i]*S-(i==j?box.hi[2]:1)*(gap+(i==j?2*dw*(1-p)*t*t:0));
        for(int k=0;k<4;k++){
            a[D(i,k)]-=y[i]*n[k];
            if(i!=k)a[Z(i,k)]-=y[i]*n[k];
        }
        double coeff=m[i^2]*(i==j?1:w)*(beta[i]?1:t*t);
        a[42]=a[43]=-coeff;
        if(squared){
            double mid=(box.lo[2]+box.hi[2])/2;
            if(i==j){
                for(double &q:a)q/=w;
            }else a[42]=a[43]=-m[i^2]*(mid+w*w/mid)/2*(beta[i]?1:t*t);
        }
    }
    for(int k=4;k<7;k++){
        auto &a=out[k];
        a[0]=x[k-4]*(S-gap);
        for(int i=0;i<4;i++)a[D(i,k)]=a[C(i,k)]=-x[k-4]*n[i];
    }
    double mid=clamp((box.hi[0]+box.lo[0])/2,.005,.995);
    double v=sqrt((1-mid)/mid);assert(v>.06&&v<16);
    double h=(p*v+(1-p)/v)/2;
    for(int k=0;k<5;k++){
        auto [a,b,i,l]=links[k];
        double r=((a^b)==1?m[a]:h)*y[a]*y[b]*(beta[a]?t:1)*(beta[b]?t:1);
        if(squared){
            double mt=(box.lo[1]+box.hi[1])/2,mw=(box.lo[2]+box.hi[2])/2;
            int power=int(beta[a]+beta[b]);
            r=((a^b)==1?m[a]:h)*(power==2?t*t:power?(mt+t*t/mt)/2:1)
                *((a==j||b==j)?(mw+w*w/mw)/2:1);
        }
        out[i][44+k]=out[i][61+k]=-x[l-4]*r;
        out[l][44+k]=out[l][61+k]=-x[i-4]*r;
    }
    if(relax){
        // Lower bound sum of squares of normalized light masses.
        double collision=0;
        T low{1,1,1},high{},upper{};
        for(auto v:box.tri)for(int k=0;k<3;k++){
            low[k]=min(low[k],v[k]);
            high[k]=max(high[k],v[k]);
        }
        for(int k=0;k<3;k++){
            upper[k]=sq(high[k])/(sq(high[k])+sq(low[(k+1)%3])+sq(low[(k+2)%3]));
            double lo=1,rest=0;
            for(auto v:box.tri){
                lo=min(lo,v[k]);
                rest=max(rest,sq(v[(k+1)%3])+sq(v[(k+2)%3]));
            }
            collision+=sq(sq(lo)/(sq(lo)+rest));
        }
        double P=box.hi[0],Q=1-box.lo[0],T2=sq(box.hi[1]);
        V cap{P,P*T2,Q,Q*T2*sq(box.hi[2])};
        if(flip)swap(cap[2],cap[3]);
        double lower=1+sq(box.lo[1])*(box.lo[0]+(1-P)*sq(box.lo[2]));
        double spread=max(.0001,1.000001-collision);
        double alpha=min(1.,.000001+*max_element(upper.begin(),upper.end()));
        double normHi=1+T2*(P+(1-P)*sq(box.hi[2]));
        for(int i=0;i<4;i++){
            // Each anchor and the larger satellite ratio have
            // floors from the pair test.
            double base=std::max(4500e-6/(1+sq(box.hi[1])),.982*(i<2?box.lo[0]:1-box.hi[0])/normHi);
            if(beta[i])base=std::max(20.1555e-6,base*std::max(4500e-6,sq(box.lo[1])));
            // Contacts arriving at one head share its marginal.
            T separate{},largest{},products{};
            array<T,3> headCap{};
            for(int k=0;k<3;k++)products[k]=cap[i]*upper[k]/lower;
            for(auto [a,b,k,l]:links)if(a==i||b==i){
                if(i==b)swap(k,l);
                products[k-4]+=cap[a^b^i]*upper[l-4]/lower;
            }
            double edge=.000001;
            for(auto [a,b,k,l]:links)if(a==i||b==i){
                if(i==b)swap(k,l);
                double M=cap[a^b^i]/lower, y=upper[l-4], x=upper[k-4];
                edge+=4*x*M*y;
                double contact=M*y+sqrt(M*y*products[k-4]);
                headCap[l-4][k-4]=min({y,sqrt(2*M*y),contact});
                separate[l-4]+=x*headCap[l-4][k-4];
                largest[l-4]=max(largest[l-4],x);
            }
            for(int l=0;l<3;l++){
                double best=min(separate[l],largest[l]*upper[l]);
                for(double price:upper){
                    double paid=price*upper[l];
                    for(int k=0;k<3;k++)paid+=max(0.,upper[k]-price)*headCap[l][k];
                    best=min(best,paid);
                }
                edge+=2*best;
            }
            double J=min({1.5,3*spread,edge})/base,A=1-alpha;
            double loss=min(44100e-6/sqrt(base),.01832994*max(sqrt(J),sqrt(6*alpha-1+J+A*A)-A));
            // Reserve 0.012 of the odds for the complementary rows.
            // The unpriced fraction is at most 0.346.
            double W=i==j&&squared?box.lo[2]:1.;
            double v=i==j&&!squared?w:1.;
            double B=base*sq(W);
            bool blend=B>=.0001;
            double price=blend?.012:0.,residual=blend?.346:1.;
            if(i==j&&!squared)out[i][0]=(1+price)*out[i][0]-S*loss*residual;
            else out[i][0]*=max(0.,1+price-residual*loss/W);
            if(blend){
                for(int k=4;k<7;k++){
                    double c=price*S*v*upper[k-4];
                    out[i][D(i,k)]-=c;out[i][C(i,k)]-=c;
                }
                for(int r=0;r<5;r++){
                    auto [a,b,k,l]=links[r];
                    if(a!=i&&b!=i)continue;
                    double c=price*sqrt(normHi*cap[a^b^i]/B*upper[k-4]*upper[l-4]);
                    out[i][44+r]-=c;out[i][61+r]-=c;
                }
            }
        }
        for(int k=4;k<7;k++){
            out[k][0]*=1.00565;
            for(int l=4;l<7;l++){
                double c=.012*S*x[k-4]*upper[l-4];
                out[k][D(k,l)]-=c;
                if(k!=l)out[k][Z(k,l)]-=c;
            }
        }
    }
    return out;
}
// Upper bound obj on the static polytope by nonnegative combinations.
// Nonconstant variables are in [0,2], so pay twice any coefficient deficit.
bool verify(const Row& obj,const double* dual){
    constexpr long long unit=1000000000;
    __int128_t col[N+1]={};
    for(int j=0;j<N;j++)col[j]=-__int128_t(unit)*(llround(unit*obj[j])+5);
    for(int i=0;i<orig.m;i++){
        if(!isfinite(dual[i])||abs(dual[i])>100)return false;
        long long w=max(0LL,llround(unit*dual[i]));
        if(!w)continue;
        for(int j=0;j<=N;j++){
            double x=orig.tab[i][j];
            if(x==0)continue;
            long long lower=llround(unit*x)+(j==N?5:-5);
            col[j]+=__int128_t(w)*lower;
        }
    }
    for(int j=1;j<N;j++)if(col[j]<0)col[N]-=2*col[j];
    return col[0]>col[N];
}

int cell(int i,int j){
    if(i>j)swap(i,j);
    return i==j?D(i,i):i<4&&j>=4?C(i,j):Z(i,j);
}
// Add supporting planes adapted to a relaxation point.
void cut(double *s){
    auto val=[&](int i,int j){return max(0.,s[cell(i,j)]);};
    double d[7][7],b[7],x[7],y[7];
    for(int i=0;i<7;i++){
        double r=0;
        for(int j=0;j<7;j++){
            r+=sq(val(i,j));d[i][j]=s[D(i,j)];
        }
        b[i]=max(.4,1-r/(2*M*M)); x[i]=1;
    }
    for(int l=0;l<10;l++){
        double peak=0;
        for(int i=0;i<7;i++){
            y[i]=inner_product(x,x+7,d[i],0.)/b[i];peak=max(peak,y[i]);
        }
        for(int i=0;i<7;i++)x[i]=y[i]/peak;
    }
    for(double v:x)assert(isfinite(v)&&abs(v)<=1);
    auto a=orig.add();
    for(int i=0;i<7;i++){
        a[N]+=M*sq(x[i]);
        for(int j=0;j<7;j++){
            a[D(i,j)]+=x[i]*x[j];
            double t=clamp(val(i,j),0.,2.);
            a[cell(i,j)]+=sq(x[i])*t/M;
            a[N]+=sq(x[i])*sq(t)/(2*M);
        }
    }
    auto bound=[&](int i,int j,int k){
        double u=clamp(sqrt((max(s[j],0.)+1e-5)/(max(s[i],0.)+1e-5)),.0625,16.);
        assert(u>=.0625&&u<=16);
        if(u*s[i]+s[j]/u>=2*s[k]-1e-5)return;
        auto r=orig.add();r[i]=-u;r[j]=-1/u;r[k]=2;
    };
    for(int i=0;i<7;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
    bound(Z(0,1),Z(2,3),42);
    bound(Z(0,2),Z(1,3),43);
    for(int t=0;t<5;t++){
        auto [i,j,k,l]=links[t];
        bound(Z(i,j),Z(k,l),44+t);
        bound(C(i,k),C(j,l),61+t);
    }
    // PSD cuts from pairwise contrast with leading vector
    double r[7];double q=0;
    for(int i=0;i<7;i++){
        r[i]=inner_product(d[i],d[i]+7,x,0.);q+=x[i]*r[i];
    }
    auto sep=[&](double *v){
        double t=0;
        for(int i=0;i<7;i++)t+=r[i]*v[i]/q;
        for(int i=0;i<7;i++)v[i]-=t*x[i];
        double gap=0;
        for(int i=0;i<7;i++)gap+=v[i]*inner_product(d[i],d[i]+7,v,0.);
        if(gap>=-1e-6)return;
        for(int i=0;i<7;i++)assert(abs(v[i])<4);
        auto p=orig.add();
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)p[D(i,j)]-=v[i]*v[j];
    };
    for(int i=0;i<7;i++){double v[7]{};v[i]=1;sep(v);}
}

// Search at the center. Relax one row near a vanishing mass.
// Acceptance requires the same l at all corners.
bool cert(const Region &box,int depth){
    Rows rr[24];
    int n=0;
    for(int mask=0;mask<8;mask++){
        V u{};
        for(int i=0;i<3;i++)u[i]=(mask>>i&1)?box.hi[i]:box.lo[i];
        for(int j=0;j<3;j++){
            rr[n++]=makeRows(u,box,box.tri[j]);
        }
    }
    V mid;
    T center{};
    for(int i=0;i<3;i++){
        mid[i]=(box.lo[i]+box.hi[i])/2;
        for(int j=0;j<3;j++)center[i]+=box.tri[j][i]/3;
    }
    mid[3]=0;
    auto rows=makeRows(mid,{mid,mid,box.tri},center);
    LP p;
    double width=box.hi[2]-box.lo[2];
    rows[3-flip][0]-=2*width*(box.lo[2]<.3);
    for(int i=0;i<3;i++){double lo=1,hi=0;for(auto x:box.tri)lo=min(lo,x[i]),hi=max(hi,x[i]);if(lo<.1)rows[4+i][0]-=.75*(hi-lo);}
    double prices[800],goal[N]={1},sol[N];
    for(int iter=0;;iter++){
    p=orig;
    for(int i=0;i<7;i++){
        auto a=p.add();
        for(int j=0;j<N;j++)a[j]=rows[i][j];
    }
    for(int i=0;i<p.m;i++)p.tab[i][N]+=2e-8*(1+(i*73)%193);
    fill_n(prices,800,0.);
    if(!p.solve(goal,sol,prices))return false;
    if(depth<14||sol[0]<.965||iter>=(depth>=23?7:3)||orig.m>740||(iter>0&&sol[0]<.985))break;
    cut(sol);reset();
    }
    if(sol[0]>=1)return false;
    double scale=1;
    for(int i=0;i<7;i++)scale=max(scale,prices[orig.m+i]);
    for(int test=0;test<n;test++){
        int u=test%8; if(test/8==1)u=7-u;
        int k=3*(u^(u>>1))+test/8;
        Row obj{};
        for(int i=0;i<7;i++){
            double v=prices[orig.m+i];
            if(!isfinite(v))return false;
            for(int j=0;j<N;j++)obj[j]-=clamp(v/scale,0.,1.)*rr[k][i][j];
        }
        if(scale==1&&verify(obj,prices))continue;
        double dual[800]={},x[N];
        if(++calls%200==0)reset();
        Row objective=obj;objective[0]=0;
        if(!work.solve(objective.data(),x,dual)){reset();return false;}
        if(!verify(obj,dual))return false;
    }
    return true;
}
void visit(Region box,int depth){
    ++nodes;
    // Stop only inside the claimed parameter window.
    double p=box.lo[0],q=1-box.hi[0],t=box.lo[1],w=box.lo[2];
    // Concentration tests on upper bounds for both satellites and each anchor.
    double T=sq(box.hi[1]), R=box.hi[0]*T+T*sq(box.hi[2]);
    if(R<.004499||min(box.hi[0],1-p)+R<.004499)return;
    double lower=1+sq(t)*(p+q*sq(w));
    if(min(box.hi[0]*(1+T),(1-p)*(1+T*sq(box.hi[2])))<.004499*lower)return;
    bool inside=p>=.25&&q>=.25&&t>=.625&&w>=.5;
    for(auto x:box.tri)
        inside=inside&&x[0]>=.203125&&x[0]<=.625&&x[1]<=.65625;
    if(inside)return;
    int save=orig.m;
    bool ok=depth>6&&cert(box,depth);
    if(orig.m!=save){orig.m=save;reset();}
    if(ok){leaves++;return;}
    if(nodes%500<2)cerr<<nodes<<" "<<depth<<" "<<box.lo[0]<<" "<<box.lo[1]<<" "<<box.lo[2]<<" "<<calls<<" "<<pivots<<endl;
    if(depth>=52){
        cerr<<"failed "<<nodes<<" ";
        for(auto x:box.lo)cerr<<x<<" ";
        for(auto x:box.tri[0])cerr<<x<<" ";
        cerr<<endl;exit(1);
    }
    int j=0,k=-1;
    V scale{max(1.7,min(25.,.08/(min(p,q)+.0001))),.84,.84};
    double best=0;
    for(int i=0;i<3;i++){
        double d=scale[i]*(box.hi[i]-box.lo[i]);
        if(d>best)best=d,j=i;
    }
    for(int i=0;i<3;i++)for(int l=0;l<i;l++){
        double d=0;for(int r=0;r<3;r++)d+=sq(box.tri[i][r]-box.tri[l][r]);
        if(1.1*sqrt(d)>best)best=1.1*sqrt(d),j=i,k=l;
    }
    auto other=box;
    if(k<0)other.lo[j]=box.hi[j]=(box.lo[j]+box.hi[j])/2;
    else for(int i=0;i<3;i++)other.tri[j][i]=box.tri[k][i]=(box.tri[j][i]+box.tri[k][i])/2;
    visit(other,depth+1);visit(box,depth+1);
}
void audit();
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559);
    assert(fegetround()==FE_TONEAREST);
    if(argc==1){relax=false;audit();return 0;}
    assert(argc==2);
    int task=atoi(argv[1]);assert(task>=0&&task<8);
    flip=task/4;shift=task%4;
    setup();reset();
    Region b{{},{1,1,1},{{{1,0,0},{0,1,0},{0,0,1}}}};
    // Full ordered light triangle
    b.tri={{{0,.5,.5},{0,1,0},{1,0,0}}};
    visit(b,0);
    cerr<<"task "<<task<<" certified boxes "<<leaves<<endl;
    cout<<"orientation "<<flip<<" reflection "<<shift<<" passed\n";
}
#include <random>
using Vec=array<int,3>;
Vec delta(int i,int j){
    Vec d{};
    for(int h=0;h<3;h++)d[h]=((j>>h)&1)-((i>>h)&1);
    return d;
}
// Check every light and heavy identity against direct vector labels.
void audit(){
    mt19937 rng(8267);
    auto draw=[&](){return (1+rng()%998)/1000.;};
    for(int task=0;task<8;task++){
        flip=task/4;shift=task%4;
        orig=LP{};setup();
        for(int trial=0;trial<256;trial++){
            Region box{};
            V u{},weights{};
            T x{},bary{};
            for(int i=0;i<3;i++){
                box.lo[i]=draw();box.hi[i]=draw();
                if(box.lo[i]>box.hi[i])swap(box.lo[i],box.hi[i]);
                if(box.lo[i]==box.hi[i])box.lo[i]/=2;
                weights[i]=draw();
                u[i]=box.lo[i]+weights[i]*(box.hi[i]-box.lo[i]);
                for(double &y:box.tri[i])y=draw();
                bary[i]=draw();
            }
            double total=accumulate(bary.begin(),bary.end(),0.);
            for(int i=0;i<3;i++)for(int j=0;j<3;j++)x[i]+=box.tri[j][i]*bary[j]/total;
            double p=u[0],t=u[1],w=u[2],S=1+t*t*(p+(1-p)*w*w);
            double B=inner_product(x.begin(),x.end(),x.begin(),0.);
            double m[7]={p/S,p*t*t/S,(1-p)/S,(1-p)*sq(t*w)/S};
            if(flip)swap(m[2],m[3]);
            for(int j=4;j<7;j++)m[j]=sq(x[j-4])/B;
            auto id=[&](int i){return i<4?i^shift:i;};
            auto diff=[&](int i,int j){return delta(id(i),id(j));};
            double q[7][7]{},z[7][7]{};
            for(int i=0;i<7;i++){
                q[i][i]=m[i];
                for(int j=(i<4?0:4);j<i;j++){
                    double v=q[i][j]=q[j][i]=draw()*m[i]*m[j];
                    q[i][i]-=v;q[j][j]-=v;
                }
            }
            for(int j=4;j<7;j++)for(int i=0;i<4;i++){
                q[i][j]=q[j][i]=draw()*q[j][j];
                q[j][j]-=q[i][j];
            }
            map<Vec,double> mass;
            for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i<4||j<4)mass[diff(i,j)]+=q[i][j];
            for(int i=0;i<7;i++)for(int j=0;j<7;j++)
                z[i][j]=sq(q[i][j])/(m[i]*m[j]*mass.at(diff(i,j)));
            Row a{};a[0]=1;
            for(int i=0;i<7;i++){
                for(int j=0;j<=i;j++)a[D(i,j)]=sqrt(z[i][i]*z[j][j]);
                for(int j=0;j<i;j++)a[i>=4&&j<4?C(j,i):Z(i,j)]=z[i][j];
            }
            a[42]=sqrt(z[0][1]*z[2][3]);
            a[43]=sqrt(z[0][2]*z[1][3]);
            for(int k=0;k<5;k++){
                auto [i,j,g,h]=links[k];
                assert(diff(i,j)==diff(g,h)&&diff(i,g)==diff(j,h));
                a[44+k]=sqrt(z[i][j]*z[g][h]);
                a[61+k]=sqrt(z[i][g]*z[j][h]);
            }
            auto dot=[&](Row row){return inner_product(a.begin(),a.end(),row.begin(),0.);};
            auto exact=makeRows(u,{u,u,box.tri},x);
            for(int i=0;i<7;i++){
                double v=dot(exact[i]);
                assert(v<1e-8);
                if(i<4||(p>=.005&&p<=.995))assert(abs(v)<1e-8);
            }
            L avg{};
            for(int mask=0;mask<8;mask++){
                double prob=1;V v{};
                for(int i=0;i<3;i++){
                    bool hi=mask>>i&1;
                    double a=weights[i];
                    if(i>0&&box.lo[1]>=.25&&box.lo[2]>=.25)
                        a=(sq(u[i])-sq(box.lo[i]))/(sq(box.hi[i])-sq(box.lo[i]));
                    prob*=hi?a:1-a;
                    v[i]=hi?box.hi[i]:box.lo[i];
                }
                for(int i=0;i<3;i++){
                    auto rr=makeRows(v,box,box.tri[i]);
                    for(int k=0;k<7;k++)avg[k]+=prob*bary[i]/total*dot(rr[k]);
                }
            }
            for(double value:avg)assert(value<1e-8);
        }
    }
    cout<<"2048 direct label and interpolation checks passed\n";
}
