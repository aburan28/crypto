#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <cassert>
#include <limits>
#include <map>
#include <cstdlib>
using namespace std;
using V=array<double,3>;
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
using LP=Dictionary<N,360>;
LP orig,work;
void reset(){
    work=orig;
    for(int i=0;i<work.m;i++)work.tab[i][N]+=1e-8*(1+(i*73)%193);
}
// Slots 1..21 hold stay products, 22..36 edge costs, 37..39 flip
// products and 40..42 same-bit products. Slot 0 denotes the constant.
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(11-i)/2+j;}
int Z(int i,int j){if(i>j)swap(i,j);return 21+i*(9-i)/2+j;}
int F(int i,int j){if(i>j)swap(i,j);return 36+i+j;}
void setup(LP &lp,int mask){
    auto a=lp.add(2);
    for(int i=0;i<6;i++)a[D(i,i)]=1;
    // Circle cuts on endpoint prefixes, in addition to the zero label.
    for(int k=1;k<=6;k++){
        a=lp.add(2+0.17*k);
        for(int i=0;i<6;i++){a[D(i,i)]=1+(i<k?0.175:0);if(i<k)for(int j=0;j<6;j++)if(j!=i)a[Z(i,j)]+=0.085;}
    }
    for(int i=0;i<6;i++){
        a=lp.add(2);a[D(i,i)]=1;
        for(int j=0;j<6;j++)if(i!=j)a[Z(i,j)]=1;
    }
    a=lp.add(2);
    for(int i=0;i<3;i++)a[Z(i,i+3)]=1;
    auto bound=[&](int i,int j,int k){
        for(int s:{-5,-3,-2,-1,0,1,2,3,5}){
            double u=pow(1.55,s);
            assert(u>.01 && u<100);
            auto b=lp.add();b[i]=-u;b[j]=-1/u;b[k]=2;
        }
    };
    for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
        int h=((mask>>i)^(mask>>j))&1;
        int x=Z(i,j+3*h),y=Z(i+3,j+3*(1-h));
        a=lp.add(2);a[x]=a[y]=1;
        bound(x,y,F(i,j)+3);
        bound(Z(i,i+3),Z(j,j+3),F(i,j));
    }
    for(int i=0;i<6;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
}
struct Region{
    array<V,3> tri;
    V lo,hi;
};
// Residual = normalized left side minus right side. Correct the
// interpolated left side by the endpoint variance bound.
Rows makeRows(V p,V u,const Region &box){
    Rows out{};
    double sum=1,gap=0;
    V e;
    for(int i=0;i<3;i++){
        sum+=p[i]*u[i]*u[i];
        double w=box.hi[i]-box.lo[i];
        e[i]=p[i]*w*w/4;gap+=e[i];
    }
    for(int x=0;x<6;x++){
        int i=x%3;
        Row &a=out[x];
        double c=x<3?1:u[i];
        a[0]=x<3?sum-gap:c*sum-box.hi[i]*(gap+2*e[i]);
        for(int y=0;y<6;y++){
            int j=y%3;
            double w=c*p[j]*(y<3?1:u[j]*u[j]);
            a[D(x,y)]-=w;
            if(x!=y)a[Z(x,y)]-=w;
        }
        for(int j=0;j<3;j++)if(j!=i){
            double w=p[j]*u[j]*(x<3?u[i]:1);
            a[F(i,j)]-=w;
            a[F(i,j)+3]-=w;
        }
    }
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
// Acceptance requires the same l at all 24 corners.
bool cert(const Region &box,int depth){
    Rows rr[24];
    int n=0;
    for(V p:box.tri)for(int mask=0;mask<8;mask++){
        V u;for(int i=0;i<3;i++)u[i]=(mask>>i&1)?box.hi[i]:box.lo[i];
        rr[n++]=makeRows(p,u,box);
    }
    // For small boxes a single price vector can often serve all corners.
    // Optimize on componentwise minima but verify each original corner.
    if(depth>18){
        LP tiny=orig;
        for(int i=0;i<6;i++){
            auto row=tiny.add();
            for(int h=0;h<N;h++){
                row[h]=rr[0][i][h];
                for(int j=1;j<n;j++)row[h]=min(row[h],rr[j][i][h]);
            }
        }
        for(int i=0;i<tiny.m;i++)tiny.tab[i][N]+=1e-8*(1+(i*73)%193);
        double dual[360]={},goal[N]={1},sol[N];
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
            double dual[360]={},x[N];
            if(++calls%5000==0)reset();
            if(!work.solve(obj.data(),x,dual)){reset();return false;}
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
    for(int i=1;i<3;i++){
        box.hi[i]=min(box.hi[i],box.hi[i-1]);
    }
    for(int i=1;i>=0;i--)box.lo[i]=max(box.lo[i],box.lo[i+1]);
    for(int i=0;i<3;i++)if(box.lo[i]>=box.hi[i])return;
    ++nodes;
    if(cert(box,depth)){leaves++;return;}
    if(depth>=42){cerr<<"deep "<<box.lo[0]<<" "<<box.lo[1]<<" "<<box.lo[2]<<" p "<<box.tri[0][0]<<" "<<box.tri[0][1]<<endl;exit(1);}
    double w=0;int k=-1;
    for(int i=0;i<3;i++)if(box.hi[i]-box.lo[i]>w)w=box.hi[i]-box.lo[i],k=i;
    for(int i=0;i<3;i++){
        double s=0;for(int j=0;j<3;j++)s+=abs(box.tri[i][j]-box.tri[(i+1)%3][j]);
        if(.4*s>w)k=3+i,w=.4*s;
    }
    auto other=box;
    if(k<3)other.lo[k]=box.hi[k]=(box.lo[k]+box.hi[k])/2;
    else{
        k-=3;int h=(k+1)%3;
        for(int j=0;j<3;j++)other.tri[k][j]=box.tri[h][j]=(box.tri[k][j]+box.tri[h][j])/2;
    }
    visit(box,depth+1);visit(other,depth+1);
}
// Direct enumeration of labelled differences checks the identities
// and the sign of the interpolation correction on asymmetric tables.
void checkRows(int mask){
    for(int seed=0;seed<64;seed++){
        using Label=array<int,4>;
        Label label[6][6]{};
        double q[6][6],m[6]={},z[6][6],total=0;
        map<Label,double> s;
        auto bit=[&](int i){return int(i>=3)^((mask>>(i%3))&1);};
        for(int x=0;x<6;x++)for(int y=x;y<6;y++){
            double w=1+((x+11)*(y+23)*(seed+5))%37;
            if(x<3 && y<3)w*=10+seed;
            q[x][y]=q[y][x]=w;
            total+=w*(x==y?1:2);
        }
        for(int x=0;x<6;x++)for(int y=0;y<6;y++){
            q[x][y]/=total;m[x]+=q[x][y];
            auto &w=label[x][y];
            --w[x%3];++w[y%3];w[3]=bit(y)-bit(x);
            s[w]+=q[x][y];
        }
        double values[N]={};
        for(int x=0;x<6;x++)for(int y=0;y<6;y++){
            z[x][y]=q[x][y]*q[x][y]/(m[x]*m[y]*s.at(label[x][y]));
            if(x!=y)values[Z(x,y)]=z[x][y];
        }
        for(int x=0;x<6;x++)for(int y=x;y<6;y++)
            values[D(x,y)]=sqrt(z[x][x]*z[y][y]);
        for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
            values[F(i,j)]=sqrt(z[i][i+3]*z[j][j+3]);
            int k=bit(i)==bit(j)?j:j+3;
            values[F(i,j)+3]=sqrt(z[i][k]*z[i+3][k==j?j+3:j]);
        }
        V p,u;
        Region b{};
        for(int i=0;i<3;i++){
            p[i]=m[i]/(m[0]+m[1]+m[2]);
            u[i]=sqrt(m[i+3]/m[i]);
            b.lo[i]=u[i]/2;
            b.hi[i]=u[i]+0.125;
        }
        values[0]=1;
        auto evaluate=[&](const Row &row){
            double v=0;
            for(int j=0;j<N;j++)v+=row[j]*values[j];
            return v;
        };
        for(auto row:makeRows(p,u,Region{{},u,u}))assert(abs(evaluate(row))<1e-11);
        L interpolated{};
        for(int j=0;j<3;j++)for(int k=0;k<8;k++){
            V v{},corner;
            v[j]=1;
            double weight=p[j];
            for(int i=0;i<3;i++){
                double f=(u[i]-b.lo[i])/(b.hi[i]-b.lo[i]);
                bool high=(k>>i)&1;
                weight*=high?f:1-f;
                corner[i]=high?b.hi[i]:b.lo[i];
            }
            auto rows=makeRows(v,corner,b);
            for(int i=0;i<6;i++)interpolated[i]+=weight*evaluate(rows[i]);
        }
        for(double x:interpolated)assert(x<=1e-11);
    }
}
int main(int argc,char**argv){
    assert(argc==2);
    static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
    int mask=atoi(argv[1]);
    assert(mask>=0 && mask<4);
    setup(orig,mask);reset();
    checkRows(mask);
    Region box{{V{1,0,0},V{0,1,0},V{0,0,1}},{.09375,0,0},{1,.78125,.390625}};
    visit(box,0);
    cerr<<"mask "<<mask<<" boxes "<<nodes<<" leaves "<<leaves<<endl;
    cout<<"mask "<<mask<<" certified"<<endl;
}
