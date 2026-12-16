#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <cassert>
#include <limits>
#include <map>
#include <cstdlib>
using namespace std;
using V=array<double,4>;
using L=array<double,6>;
constexpr int N=43;
using Row=array<double,N+1>;
using Rows=array<Row,6>;
long long calls,pivots,nodes,leaves;
// Search only. The warm inner dictionary and the outer multiplier search
// may fail without invalidating a certificate accepted by verify().
template<int n,int limit> struct Dictionary{
    int m=0,basic[limit],non[n];
    double tab[limit][n+1]{};
    Dictionary(){for(int j=0;j<n;j++)non[j]=j;}
    double* add(double rhs=0){
        assert(m<limit);
        basic[m]=n+m;
        tab[m][n]=rhs;
        return tab[m++];
    }
    bool solve(const double *cost,double *solution,double *dual=nullptr){
        double obj[n+1]={};
        for(int j=0;j<n;j++)if(non[j]<n)obj[j]=-cost[non[j]];
        for(int i=0;i<m;i++)if(basic[i]<n)
            for(int j=0;j<=n;j++)obj[j]+=cost[basic[i]]*tab[i][j];
        for(int step=0;step<400;step++){
            int j=min_element(obj,obj+n)-obj;
            if(obj[j]>-1e-9){
                fill(solution,solution+n,0.);
                for(int i=0;i<m;i++)if(basic[i]<n)solution[basic[i]]=tab[i][n];
                if(dual)for(int k=0;k<n;k++)if(non[k]>=n)dual[non[k]-n]=obj[k];
                return true;
            }
            int k=-1;
            for(int i=0;i<m;i++)if(tab[i][j]>1e-9 &&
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
using LP=Dictionary<N,520>;
LP orig,work;
void reset(){
    work=orig;
    for(int i=0;i<work.m;i++)work.tab[i][N]+=1e-8*(1+(i*73)%193);
}
// Slots 1..21 hold stay products, 22..36 edge costs, 37..40 mixed
// products. Slot 0 denotes the constant.
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(11-i)/2+j;}
int Z(int i,int j){if(i>j)swap(i,j);return 21+i*(9-i)/2+j;}
#include <set>
#include <vector>
#include <numeric>
// Heavy pairs (0,1),(2,3), retained light pair (4,5).
// Z(i,4) stores cross row sum for heavy i.
void setup(){
    auto &lp=orig;
    for(double q:{.5,.65,.8,.95})for(double v:{.4,.55,.7})for(double f:{.65,.85}){
        auto row=lp.add();
        for(int i=0;i<6;i++){
            double b=i<4?1:q;
            row[N]+=2*b*b;
            for(int j=0;j<6;j++)row[D(i,j)]+=b*(j<4?1:q);
            auto add=[&](int k,double t,double m=1){
                row[k]+=b*b*t/2;
                row[N]+=b*b*m*t*t/4;
            };
            add(D(i,i),i<4?.36:.22);
            if(i<4){
                add(Z(i,i^1),v);
                add(Z(i,i^2),f);
                add(Z(i,4),.13,3);
            }else add(Z(4,5),.95);
        }
    }
    for(int k=0;k<16;k++){
        auto a=lp.add(2+.14*__builtin_popcount(k));
        for(int i=0;i<6;i++){
            a[D(i,i)]=1;
            if(k>>i&1){
                a[D(i,i)]+=.145;
                for(int j=0;j<=4;j++)if(j!=i)a[Z(i,j)]+=.07;
            }
        }
    }
    for(int i=0;i<4;i++){
        auto a=lp.add(2);a[D(i,i)]=1;
        for(int j=0;j<=4;j++)if(j!=i)a[Z(i,j)]=1;
    }
    for(int i:{4,5}){
        auto a=lp.add(2);a[D(i,i)]=a[Z(4,5)]=1;
    }
    auto a=lp.add(2);a[Z(0,1)]=a[Z(2,3)]=a[Z(4,5)]=1;
    a=lp.add(2);a[Z(0,2)]=a[Z(1,3)]=1;
    auto bound=[&](int i,int j,int k){
        for(int s:{-11,-6,-4,-3,-2,-1,0,1,2,3,4,6,11}){
            double u=pow(1.21,s);assert(u>.1&&u<10);
            auto b=lp.add();b[i]=-u;b[j]=-1/u;b[k]=2;
        }
    };
    for(int i=0;i<6;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
    bound(Z(0,1),Z(2,3),37);
    bound(Z(0,2),Z(1,3),38);
    bound(Z(0,1),Z(4,5),39);
    bound(Z(2,3),Z(4,5),40);
}
int flip;
struct Region{V lo,hi;};
double sq(double x){return x*x;}
Rows makeRows(V u,const Region &box){
    auto [p,t,w,r]=u;
    V m{p,p,1-p,1-p},b{0,1,double(flip),double(1-flip)};
    V y{1,1,1,1},n;
    int j=3-flip;
    y[j]=w;
    double S=0;
    for(int i=0;i<4;i++)S+=n[i]=m[i]*sq(y[i])*(b[i]?t*t:1);
    double dt=sq(box.hi[1]-box.lo[1])/4,dw=sq(box.hi[2]-box.lo[2])/4,dr=sq(box.hi[3]-box.lo[3])/4;
    double gap=dt*(p+(1-p)*sq(box.hi[2]))+dw*(1-p)*sq(t);
    Rows out{};
    for(int i=0;i<4;i++){
        auto &a=out[i];
        a[0]=y[i]*S-(i==j?box.hi[2]:1)*(gap+(i==j?2*dw*(1-p)*t*t:0));
        for(int k=0;k<4;k++){
            a[D(i,k)]-=y[i]*n[k];
            if(i!=k)a[Z(i,k)]-=y[i]*n[k];
        }
        double coeff=m[i^2]*(i==j?1:w)*(b[i]?1:t*t);
        a[37]=a[38]=-coeff;
    }
    auto &a=out[4];
    a[0]=(1+r*r)*(S-gap)-dr*(1+sq(box.hi[1]));
    for(int i=0;i<4;i++){
        a[Z(i,4)]-=n[i]*(1+r*r);
        a[D(i,4)]-=n[i];
        a[D(i,5)]-=n[i]*r*r;
    }
    a[39]=-2*r*p*t;
    a[40]=-2*r*(1-p)*t*w;
    return out;
}
// Upper bound obj on the static polytope by nonnegative combinations.
// Nonconstant variables are in [0,2], so pay twice any coefficient deficit.
bool verify(const Row& obj,const double* dual){
    constexpr long long unit=1000000000;
    __int128_t col[N+1]={};
    for(int j=0;j<N;j++)col[j]=-__int128_t(unit)*(llround(unit*obj[j])+2);
    for(int i=0;i<orig.m;i++){
        if(!isfinite(dual[i])||abs(dual[i])>100)return false;
        long long w=max(0LL,llround(unit*dual[i]));
        if(!w)continue;
        for(int j=0;j<=N;j++){
            double x=orig.tab[i][j];
            if(x==0)continue;
            long long lower=llround(unit*x)+(j==N?2:-2);
            col[j]+=__int128_t(w)*lower;
        }
    }
    for(int j=1;j<N;j++)if(col[j]<0)col[N]-=2*col[j];
    return col[0]>col[N];
}

// For each candidate l, separate at a failing corner and try again.
// Acceptance requires the same l at all corners.
bool cert(const Region &box,int depth){
    Rows rr[24];
    int n=0;
    for(int mask=0;mask<16;mask++){
        V u{};
        for(int i=0;i<4;i++)u[i]=(mask>>i&1)?box.hi[i]:box.lo[i];
        rr[n++]=makeRows(u,box);
    }
    // For small boxes a single price vector can often serve all corners.
    // Optimize on componentwise minima but verify each original corner.
    if(depth>23){
        LP tiny=orig;
        for(int i=0;i<6;i++){
            auto row=tiny.add();
            for(int h=0;h<N;h++){
                row[h]=rr[0][i][h];
                for(int j=1;j<n;j++)row[h]=min(row[h],rr[j][i][h]);
            }
        }
        for(int i=0;i<tiny.m;i++)tiny.tab[i][N]+=1e-8*(1+(i*73)%193);
        double dual[520]={},goal[N]={1},sol[N];
        if(tiny.solve(goal,sol,dual)){
            bool good=true;
            for(int k=0;k<n&&good;k++){
                Row obj{};
                for(int i=0;i<6;i++){
                    double l=dual[orig.m+i];
                    if(!isfinite(l)){good=false;break;}
                    for(int h=0;h<N;h++)obj[h]-=clamp(l,0.,1.)*rr[k][i][h];
                }
                good=good&&verify(obj,dual);
            }
            if(good)return true;
        }
    }
    Dictionary<7,200> outer;
    auto a=outer.add(1);fill(a,a+6,1.);
    double cost[7]={0,0,0,0,0,0,1};
    for(int i=0;i<6;i++){
        a=outer.add();a[6]=1;for(int j=0;j<6;j++)a[j]=-1;
    }
    int start=0;
    for(int step=0;step<120;step++){
        double weights[7];
        auto tmp=outer;
        if(!tmp.solve(cost,weights)||weights[6]<1e-7)return false;
        L l;
        for(int i=0;i<6;i++){
            if(!isfinite(weights[i]))return false;
            l[i]=clamp(weights[i],0.,1.);
        }
        bool ok=true;
        for(int j=0;j<n;j++){
            int k=(j+start)%n;
            Row obj{};
            for(int i=0;i<6;i++)for(int h=0;h<N;h++)obj[h]-=l[i]*rr[k][i][h];
            double dual[520]={},x[N];
            if(++calls%500==0)reset();
            Row objective=obj;objective[0]=0;
            if(!work.solve(objective.data(),x,dual)){reset();return false;}
            if(verify(obj,dual))continue;
            a=outer.add();a[6]=1;
            for(int i=0;i<6;i++){
                a[i]=-rr[k][i][0];
                for(int h=1;h<N;h++)a[i]-=rr[k][i][h]*x[h];
            }
            ok=false;start=k;break;
        }
        if(ok)return true;
    }
    return false;
}
void visit(Region box,int depth){
    ++nodes;
    if(cert(box,depth)){leaves++;return;}
    if(depth>=48){
        cerr<<"failed "<<nodes<<" ";
        for(auto x:box.lo)cerr<<x<<" ";
        cerr<<endl;exit(1);
    }
    int j=0;
    V scale{1.2,1,1,.65};
    for(int i=1;i<4;i++)if(scale[i]*(box.hi[i]-box.lo[i])>scale[j]*(box.hi[j]-box.lo[j]))j=i;
    auto other=box;
    other.lo[j]=box.hi[j]=(box.lo[j]+box.hi[j])/2;
    visit(box,depth+1);visit(other,depth+1);
}
#include <random>
#include <cfenv>
#ifdef NDEBUG
#error Assertions required
#endif
// Build genuine reduced laws using the original three-bit geometry.
// Check the mass identities and the interpolation direction independently.
void audit(){
    mt19937 rng(8264);
    auto sample=[&](){return (1+rng()%999)/1000.;};
    const int id[]={1,5,2,6,0,4,3};
    auto key=[&](int i){
        int x=id[i];
        return (x&1)+3*(x>>1&1)+9*(x>>2);
    };
    for(int k=0;k<512;k++){
        Region box{};
        V u,theta;
        for(int i=0;i<4;i++){
            box.hi[i]=sample();box.lo[i]=sample();
            if(box.lo[i]>box.hi[i])swap(box.lo[i],box.hi[i]);
            theta[i]=sample();
            u[i]=(1-theta[i])*box.lo[i]+theta[i]*box.hi[i];
        }
        auto [p,t,w,r]=u;
        double h[7]={p,p*t*t,1-p,(1-p)*t*t*w*w};
        if(flip)swap(h[2],h[3]);
        double S=accumulate(h,h+4,0.);
        for(int i=0;i<4;i++)h[i]/=S;
        double lambda=sample();
        h[4]=(1-lambda)/(1+r*r);h[5]=h[4]*r*r;h[6]=lambda;
        double q[7][7]{},z[7][7]{},s[27]{},F[14]{};
        for(int i=0;i<4;i++){
            q[i][i]=h[i];
            for(int j=0;j<i;j++){
                double x=q[i][j]=q[j][i]=sample()*h[i]*h[j];
                q[i][i]-=x;q[j][j]-=x;
            }
        }
        q[4][5]=q[5][4]=sample()*h[5];
        for(int j=4;j<7;j++){
            double a=h[j]-(j==6?0:q[4][5]);
            q[j][j]=sample()*a;
            double y[4];for(double &v:y)v=sample();
            for(int i=0;i<4;i++)q[i][j]=q[j][i]=(a-q[j][j])*y[i]/accumulate(y,y+4,0.);
        }
        for(int i=0;i<4;i++)for(int j=0;j<7;j++){
            int d=key(j)-key(i);
            if(j<4)s[13+d]+=q[i][j];
            else F[abs(d)]+=q[i][j];
        }
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(q[i][j]){
            int d=key(j)-key(i);
            double mass=((i<4)==(j<4))?s[13+d]:F[abs(d)];
            assert(mass>0);
            z[i][j]=sq(q[i][j])/(h[i]*h[j]*mass);
        }
        double pair=(q[4][4]+q[5][5]+2*q[4][5])/(1-lambda),single=q[6][6]/lambda;
        Row a{};a[0]=1;
        double cross=0;
        for(int i=0;i<4;i++){
            for(int j=0;j<i;j++)a[Z(i,j)]=z[i][j];
            for(int j=4;j<7;j++)a[Z(i,4)]+=z[i][j];
            cross+=h[i]*a[Z(i,4)];
        }
        for(int i=0;i<6;i++)for(int j=0;j<=i;j++)
            a[D(i,j)]=sqrt(z[i][i]*z[j][j]);
        a[37]=sqrt(z[0][1]*z[2][3]);
        a[38]=sqrt(z[0][2]*z[1][3]);
        a[39]=sqrt(z[0][1]*z[4][5]);
        a[40]=sqrt(z[2][3]*z[4][5]);
        assert(cross+lambda*single+(1-lambda)*pair>=1-1e-10);
        auto dot=[&](Row row){return inner_product(a.begin(),a.end(),row.begin(),0.);};
        auto exact=makeRows(u,{u,u});
        for(int i=0;i<4;i++)assert(abs(dot(exact[i]))<1e-8);
        assert(abs(dot(exact[4])-S*(1+r*r)*(1-cross-pair))<1e-8);
        V e=u;e[3]=0;
        for(int i=0;i<4;i++)a[D(i,4)]=sqrt(z[i][i]*z[6][6]);
        assert(abs(dot(makeRows(e,{e,e})[4])-S*(1-cross-single))<1e-8);
        for(int i=0;i<4;i++)a[D(i,4)]=sqrt(z[i][i]*z[4][4]);
        L avg{};
        for(int mask=0;mask<16;mask++){
            V corner;double prob=1;
            for(int i=0;i<4;i++){
                bool high=mask>>i&1;
                corner[i]=high?box.hi[i]:box.lo[i];
                prob*=high?theta[i]:1-theta[i];
            }
            auto rr=makeRows(corner,box);
            for(int i=0;i<5;i++)avg[i]+=prob*dot(rr[i]);
        }
        for(int i=0;i<5;i++)assert(avg[i]<=dot(exact[i])+1e-8);
    }
}
int main(){
    static_assert(numeric_limits<double>::is_iec559);
    assert(fegetround()==FE_TONEAREST);
    setup();reset();
    for(flip=0;flip<=1;flip++){
        audit();
        long long before=leaves;
        visit({{},{1,1,1,1}},0);
        cerr<<"certified boxes "<<leaves-before<<"\n";
        cout<<"orientation "<<flip<<" certified, 512 direct checks passed\n";
    }
}
