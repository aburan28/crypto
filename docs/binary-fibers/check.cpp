#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <cassert>
#include <limits>
#include <map>
#include <cstdlib>
using namespace std;
using V=array<double,7>;
using L=array<double,7>;
constexpr int N=62;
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
        for(int step=0;step<1500;step++){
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
using LP=Dictionary<N,1400>;
LP orig,work;
void reset(){
    work=orig;
    for(int i=0;i<work.m;i++)work.tab[i][N]+=1e-8*(1+(i*73)%193);
}
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(13-i)/2+j;}
int Z(int i,int j){if(i>j)swap(i,j);return 28+i*(11-i)/2+j;}
struct Edge{int x,y;};
struct Term{int x,y,k,l,col;};
#include <vector>
#include <set>
using Point=array<int,7>;
Point coord;
vector<Term> terms;
int label(int i){return coord[i];}
int orbit;
void setup(LP &lp){
    // Face with a parallel pair and one remaining vertex.
    if(orbit==147)for(int h:{1,2,4})for(int k:{1,2,4})if(h!=k){
        int l=h^k^7;
        for(int j:{h,h|l,h|k})for(int v:{h,h|l,h|k})if(v<j)
        for(double t:{.7,1.,1.35,1.7}){
            int i=l;
            auto a=lp.add();
            a[D(j,j)]=a[D(v,v)]=-1;
            a[D(j,v)]=-2;
            a[D(i,i)]=-t*t;
            a[D(i,j)]=a[D(i,v)]=2*t;
        }
        for(double r:{.75,1.})for(double s:{0.,.4,.7}){
            double u[7]{};
            u[0]=u[l]=1;u[k]=u[l|k]=r;
            u[h]=.66;u[h|l]=.78;u[h|k]=s;
            auto a=lp.add();
            for(int i=0;i<7;i++){
                a[N]+=2*u[i]*u[i];
                for(int j=0;j<7;j++){
                    a[D(i,j)]+=u[i]*u[j];
                    int d=i^j;
                    double t=i==j?.35*u[i]:(d==h?.22:d==k?(i&h?.32:.7):d==l?(i&h?.82:.6):d==(h|k)&&((i&h)==0)==(bool)(i&k)?.42:0);
                    a[i==j?D(i,i):Z(i,j)]+=u[i]*u[i]*t/2;
                    a[N]+=u[i]*u[i]*t*t/4;
                }
            }
        }
    }
    for(int h:{1,2,4})for(int m=0;m<8;m++)if(!(m&h))
    for(double r:{.6,.8,1.})for(double s:{.28,.48}){
        auto row=lp.add();
        auto weight=[&](int i){
            if(i&h)return s;
            return __builtin_popcount(i^m)==1?r:1.;
        };
        for(int i=0;i<7;i++){
            double u=weight(i);
            row[N]+=2*u*u;
            for(int j=0;j<7;j++){
                row[D(i,j)]+=u*weight(j);
                double t=i==j?(i&h?.12:.44):(__builtin_popcount(i^j)==1?((i^j)==h?.22:.62):0);
                row[i==j?D(i,i):Z(i,j)]+=u*u*t/2;
                row[N]+=u*u*t*t/4;
            }
        }
    }
    for(int h:{1,2,4})for(int mask=0;mask<8;mask++)if(!(mask&h))
    for(double r:{1.,.67,.4}){
        auto row=lp.add();
        for(int i=0;i<7;i++)if(!(i&h)){
            double u=pow(r,__builtin_popcount(i^mask));
            row[N]+=2*u*u;
            for(int j=0;j<7;j++)if(!(j&h)){
                row[D(i,j)]+=u*pow(r,__builtin_popcount(j^mask));
                double t=i==j?.47:(__builtin_popcount(i^j)==1?.72:0);
                row[i==j?D(i,i):Z(i,j)]+=u*u*t/2;
                row[N]+=u*u*t*t/4;
            }
        }
    }
    auto a=lp.add(2);
    for(int i=0;i<7;i++)a[D(i,i)]=1;
    // Circle inequalities on all subsets.
    for(int k=1;k<128;k++){
        a=lp.add(2+0.14*__builtin_popcount(k));
        for(int i=0;i<7;i++){
            a[D(i,i)]=1;
            if(k>>i&1){
                a[D(i,i)]+=0.146;
                for(int j=0;j<7;j++)if(j!=i)a[Z(i,j)]+=0.07;
            }
        }
    }
    for(int i=0;i<7;i++){
        a=lp.add(2);a[D(i,i)]=1;
        for(int j=0;j<7;j++)if(i!=j)a[Z(i,j)]=1;
    }
    auto bound=[&](int i,int j,int k){
        for(int s:{-13,-9,-7,-6,-5,-4,-3,-2,-1,0,1,2,3,4,5,6,7,9,13}){
            double u=pow(1.16,s);
            assert(u>.01 && u<100);
            auto b=lp.add();b[i]=-u;b[j]=-1/u;b[k]=2;
        }
    };
    map<int,vector<Edge>> labels;
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
        if(label(j)>label(i))labels[label(j)-label(i)].push_back({i,j});
        else labels[label(i)-label(j)].push_back({j,i});
    int col=50;
    for(auto &kv:labels){
        auto &edges=kv.second;
        if(edges.size()<2)continue;
        auto row=lp.add(2);
        for(auto [i,j]:edges)row[Z(i,j)]=1;
        for(auto [i,j]:edges)for(auto [k,l]:edges)if(i<k){
            assert(col<N);
            bound(Z(i,j),Z(k,l),col);
            terms.push_back({i,j,k,l,col});
            terms.push_back({j,i,l,k,col});
            terms.push_back({k,l,i,j,col});
            terms.push_back({l,k,j,i,col});
            ++col;
        }
    }
    for(int i=0;i<7;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
}
struct Region{
    V lo,hi;
};
long long omitted;
double factor;
Point code,fiber;
bool low;
Rows makeRows(V u,const Region &box){
    Rows out{};
    V n{},w{};
    double sum=0,loss=0;
    double delta=box.hi[5]-box.lo[5];
    auto marker=[&](int i){
        int c=fiber[i];
        return low?c:c+4*((c^(c>>1))&1);
    };
    for(int i=0;i<7;i++){
        w[i]=low&&fiber[i]==3?u[5]:1;
        n[i]=w[i]*w[i];
        for(int j=0;j<3;j++)if(marker(i)>>j&1)n[i]*=u[3+j];
        sum+=n[i];
        if(low&&fiber[i]==3)loss+=u[3]*u[4]*delta*delta/4;
    }
    for(int x=0;x<7;x++){
        out[x][0]=factor*(w[x]*sum-loss*(low&&fiber[x]==3?3*box.hi[5]:1));
        for(int y=0;y<7;y++){
            out[x][D(x,y)]-=w[x]*n[y];
            if(x!=y)out[x][Z(x,y)]-=w[x]*n[y];
        }
    }
    for(auto [x,y,k,l,col]:terms){
        double a=w[y]*w[k]*w[l];
        for(int j=0;j<3;j++){
            auto h=[&](int i){return marker(i)>>j&1;};
            int e=h(y)+h(k)+h(l)-h(x);
            assert(e==0||e==2);
            if(e)a*=u[j+3];
        }
        out[x][col]-=a;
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
// Acceptance requires the same l at all corners.
bool cert(const Region &box){
    Rows rr[8];
    int n=0;
    for(int mask=0;mask<64;mask+=8){
        V u{};
        for(int i=0;i<6;i++)u[i]=(mask>>i&1)?box.hi[i]:box.lo[i];
        rr[n++]=makeRows(u,box);
    }
    {
        LP tiny=orig;
        for(int i=0;i<7;i++){
            auto row=tiny.add();
            for(int h=0;h<N;h++){
                row[h]=rr[0][i][h];
                for(int j=1;j<n;j++)row[h]=min(row[h],rr[j][i][h]);
            }
        }
        for(int i=0;i<tiny.m;i++)tiny.tab[i][N]+=1e-8*(1+(i*73)%193);
        double dual[1400]={},goal[N]={1},sol[N];
        if(tiny.solve(goal,sol,dual)){
            bool good=true;
            for(int k=0;k<n&&good;k++){
                Row obj{};
                for(int i=0;i<7;i++){
                    double l=dual[orig.m+i];
                    if(!isfinite(l)){good=false;break;}
                    for(int h=0;h<N;h++)obj[h]-=clamp(l,0.,1.)*rr[k][i][h];
                }
                good=good&&verify(obj,dual);
            }
            if(good)return true;
        }
    }
    Dictionary<8,200> outer;
    auto a=outer.add(1);fill(a,a+7,1.);
    double cost[8]={0,0,0,0,0,0,0,1};
    for(int i=0;i<7;i++){
        a=outer.add();a[7]=1;for(int j=0;j<7;j++)a[j]=-1;
    }
    int start=0;
    for(int step=0;step<45;step++){
        double weights[8];
        auto tmp=outer;
        if(!tmp.solve(cost,weights)||weights[7]<1e-7)return false;
        L l;
        for(int i=0;i<7;i++){
            if(!isfinite(weights[i]))return false;
            l[i]=clamp(weights[i],0.,1.);
        }
        bool ok=true;
        for(int j=0;j<n;j++){
            int k=(j+start)%n;
            Row obj{};
            for(int i=0;i<7;i++)for(int h=0;h<N;h++)obj[h]-=l[i]*rr[k][i][h];
            double dual[1400]={},x[N];
            if(++calls%100==0)reset();
            Row objective=obj;objective[0]=0;
            if(!work.solve(objective.data(),x,dual)){reset();return false;}
            if(verify(obj,dual))continue;
            a=outer.add();a[7]=1;
            for(int i=0;i<7;i++){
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
    if(orbit==147&&low)for(int j:{3,4}){
        // suppress bit j-3. Check whether the four remaining points form a face.
        int common=7,count=0;
        for(int i=0;i<7;i++)if(!(fiber[i]>>(j-3)&1))common&=7-i,count++;
        if(count!=4||!common)continue;
        // The lightest fiber must lie entirely in the weight-two layer.
        if(fiber[1]==3||fiber[2]==3||fiber[4]==3)continue;
        int other=7-j;
        double limit=std::count(fiber.begin(),fiber.end(),3)==1?.0625:.125;
        if(box.hi[j]<=limit&&box.lo[other]>=.5){omitted++;return;}
        auto split=[&](int k,double x){
            Region right=box;
            right.lo[k]=box.hi[k]=x;
            visit(box,depth+1);visit(right,depth+1);
        };
        if(box.lo[j]<limit&&box.hi[j]>limit){split(j,limit);return;}
        if(box.hi[j]<=limit&&box.lo[other]<.5&&box.hi[other]>.5){split(other,.5);return;}
    }
    ++nodes;
    if(cert(box)){leaves++;return;}
    if(depth>=36){
        for(double x:box.lo)cerr<<x<<" ";
        cerr<<endl;exit(1);
    }
    int k=-1;double best=0;
    for(int i=3;i<6;i++){
        double w=(box.hi[i]-box.lo[i])*(i==5&&low?1.5:1);
        if(w>best)best=w,k=i;
    }
    Region other=box;
    other.lo[k]=box.hi[k]=(box.lo[k]+box.hi[k])/2;
    visit(box,depth+1);visit(other,depth+1);
}
// Reconstruct pair sums independently of the directed label grouping.
void checkLabels(){
    set<int> got;
    for(int i=0;i<7;i++)for(int j=i;j<7;j++)
    for(int k=i+1;k<7;k++)for(int l=k;l<7;l++){
        if(coord[i]+coord[j]!=coord[k]+coord[l])continue;
        got.insert(1000*i+100*j+10*k+l);
        assert((code[i]^code[j]^code[k]^code[l])==0);
        if(orbit==147)for(int h:{1,2,4})
            assert((i&h)+(j&h)==(k&h)+(l&h));
    }
    if(orbit==145)assert(got==set<int>({3645,1623,513,614}));
    if(orbit==148)assert(got==set<int>({3645,1623,234}));
    assert(terms.size()==8*got.size());
}
void sample(){
    for(int seed=1;seed<=8;seed++){
        double q[7][7],z[7][7];
        map<int,double> s;
        V m{},u{};
        double total=0;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            q[i][j]=1+((i+j+3)*seed+7*i*j)%23;
            total+=q[i][j];
        }
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            q[i][j]/=total;
            m[i]+=q[i][j];
            s[coord[j]-coord[i]]+=q[i][j];
        }
        Row X{};X[0]=1;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            z[i][j]=q[i][j]*q[i][j]/(m[i]*m[j]*s[coord[j]-coord[i]]);
            if(i!=j)X[Z(i,j)]=z[i][j];
        }
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)
            X[D(i,j)]=sqrt(z[i][i]*z[j][j]);
        for(auto [x,y,k,l,col]:terms)X[col]=sqrt(z[x][y]*z[k][l]);
        for(int j=3;j<6;j++)u[j]=((seed*j)%13+1)/16.;
        Region point{u,u};
        auto a=makeRows(u,point);
        V n{};
        double sum=0;
        for(int i=0;i<7;i++){
            double b=u[3],c=u[4],t=u[5];
            V masses=low?V{1,b,c,b*c*t*t}:V{1,b*t,c*t,b*c};
            n[i]=masses[fiber[i]];
            sum+=n[i];
        }
        for(int x=0;x<7;x++){
            double expected=factor*sum,actual=0;
            for(int j=0;j<N;j++)actual+=a[x][j]*X[j];
            for(int y=0;y<7;y++)for(int k=0;k<7;k++)for(int l=0;l<7;l++)
                if(coord[y]-coord[x]==coord[l]-coord[k])
                    expected-=sqrt(n[y]*n[k]*n[l]/n[x]*z[x][y]*z[k][l]);
            if(low&&fiber[x]==3)expected*=u[5];
            assert(abs(expected-actual)<1e-10);
        }
    }
}
int main(int argc,char**argv){
    assert(argc==2);
    orbit=atoi(argv[1]);
    factor=orbit==148?.99:.999;
    assert(orbit==145||orbit==147||orbit==148);
    coord={orbit==145?89:109,0,1,10,100,-79,11};
    code={7,0,1,2,4,5,3};
    if(orbit==147)for(int i=0;i<7;i++){
        code[i]=i;
        coord[i]=(i&1)+3*(i>>1&1)+9*(i>>2);
    }
    setup(orig);
    checkLabels();
    Region box{};box.hi.fill(1);
    vector<Point> sym;
    Point p{0,1,2,3,4,5,6};
    do{
        bool ok=true;
        for(auto [x,y,k,l,col]:terms)
            if(coord[p[y]]-coord[p[x]]!=coord[p[l]]-coord[p[k]])ok=false;
        if(ok){
            if(orbit==147){
                assert(p[0]==0);
                for(int i=0;i<7;i++)assert(__builtin_popcount(i)==__builtin_popcount(p[i]));
                for(int h:{1,2,4})for(int i=0;i<7;i++)assert(bool(i&h)==bool(p[i]&p[h]));
            }
            sym.push_back(p);
        }
    }while(next_permutation(p.begin(),p.end()));
    for(bool mode:{false,true}){
        low=mode;
        omitted=0;
        set<Point> charts;
        for(int h=1;h<8;h++){
            map<int,int> ids;
            for(int c:code)ids[min(c,c^h)]=0;
            assert(ids.size()==4);
            array<int,4> order{0,1,2,3};
            do{
                int j=0;
                for(auto &kv:ids)kv.second=order[j++];
                Point best;best.fill(7);
                for(Point a:sym){
                    Point f;
                    for(int i=0;i<7;i++){
                        int c=code[a[i]];
                        f[i]=ids.at(min(c,c^h));
                    }
                    if(low){
                        for(int swap=0;swap<2;swap++){
                            best=min(best,f);
                            for(int &v:f)if(v==1||v==2)v=3-v;
                        }
                    }else{
                        int next=1;
                        int rename[4]={};
                        for(int &v:f)if(v){
                            if(!rename[v])rename[v]=next++;
                            v=rename[v];
                        }
                        best=min(best,f);
                    }
                }
                charts.insert(best);
            }while(next_permutation(order.begin(),order.end()));
        }
        cout<<orbit<<(low?" low ":" high ")<<charts.size()<<" charts"<<endl;
        for(auto f:charts){
            fiber=f;
            reset();sample();visit(box,0);
        }
        cout<<"open boxes "<<omitted<<endl;
    }
}
