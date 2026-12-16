#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <cassert>
#include <string>
#include <set>
#include <vector>
#include <map>
#include <cstdlib>
#ifdef NDEBUG
#error "This proof requires assertions"
#endif
using namespace std;
using V=array<double,7>;
constexpr int N=62;
using Row=array<double,N+1>;
using Rows=array<Row,7>;
// Search only. The center proposal and the corner LPs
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

        }
        return false;
    }
};
using LP=Dictionary<N,380>;
LP orig,work;
void reset(){
    work=orig;
    for(int i=0;i<work.m;i++)work.tab[i][N]+=1e-10*(1+(i*73)%193);
}
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(13-i)/2+j;}
int Z(int i,int j){if(i>j)swap(i,j);return 28+i*(11-i)/2+j;}
struct Edge{int x,y;};
struct Term{int x,y,k,l,col;};
using Point=array<int,7>;
Point coord;
vector<Term> terms;
int label(int i){return coord[i];}
void setup(LP &lp){
    auto a=lp.add(2);
    for(int i=0;i<7;i++)a[D(i,i)]=1;
    for(int i=0;i<7;i++){
        a=lp.add(2);a[D(i,i)]=1;
        for(int j=0;j<7;j++)if(i!=j)a[Z(i,j)]=1;
    }
    auto bound=[&](int i,int j,int k){
        auto b=lp.add();b[i]=b[j]=-1;b[k]=2;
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
constexpr double factor=2047./2048;
Point fiber;
Rows makeRows(V u,const Region &box){
    Rows out{};
    V n{},w{};
    double sum=0,loss=0;
    double delta=box.hi[5]-box.lo[5];
    for(int i=0;i<7;i++){
        w[i]=fiber[i]==3?u[5]:1;
        n[i]=w[i]*w[i];
        for(int j=0;j<2;j++)if(fiber[i]>>j&1)n[i]*=u[3+j];
        sum+=n[i];
        if(fiber[i]==3)loss+=u[3]*u[4]*delta*delta/4;
    }
    for(int x=0;x<7;x++){
        out[x][0]=factor*(w[x]*sum-loss*(fiber[x]==3?3*box.hi[5]:1));
        for(int y=0;y<7;y++){
            out[x][D(x,y)]-=w[x]*n[y];
            if(x!=y)out[x][Z(x,y)]-=w[x]*n[y];
        }
    }
    for(auto [x,y,k,l,col]:terms){
        double a=w[y]*w[k]*w[l];
        for(int j=0;j<2;j++){
            auto h=[&](int i){return fiber[i]>>j&1;};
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
// Interpret every dyadic coefficient at the common scale 2^49.
long long exact(double x){
    assert(isfinite(x)&&abs(x)<1024);
    double y=ldexp(x,49);
    long long k=llround(y);
    assert(double(k)==y);
    return k;
}
long long price(double x){
    assert(isfinite(x)&&abs(x)<=100);
    return max(0LL,llround(ldexp(x,32)));
}
bool verify(const Rows& r,V l,const double* dual){
    __int128_t col[N+1]={};
    for(int i=0;i<7;i++)for(int j=0;j<N;j++)
        col[j]+=__int128_t(price(l[i]))*exact(r[i][j]);
    for(int i=0;i<orig.m;i++){
        if(!isfinite(dual[i])||abs(dual[i])>100)return false;
        auto w=price(dual[i]);
        if(!w)continue;
        for(int j=0;j<=N;j++)col[j]+=__int128_t(w)*exact(orig.tab[i][j]);
    }
    for(int j=1;j<N;j++)if(col[j]<0)col[N]-=2*col[j];
    return col[0]>col[N];
}
// The LP solution and Jacobi rotations only propose test parameters.
double quant(double x){
    assert(isfinite(x));
    return round(clamp(x,-2.,2.)*1024)/1024;
}
void refine(double *X){
    auto val=[&](int i,int j){return max(0.,X[i==j?D(i,i):Z(i,j)]);};
    V b{};
    for(int i=0;i<7;i++){
        double e=0;
        for(int j=0;j<7;j++)e+=pow(val(i,j),2);
        b[i]=quant(sqrt(val(i,i))/max(.5,1-e/8));
    }
    auto a=orig.add();
    for(int i=0;i<7;i++){
        a[N]+=2*b[i]*b[i];
        for(int j=0;j<7;j++){
            a[D(i,j)]+=b[i]*b[j];
            double t=quant(val(i,j));
            a[i==j?D(i,i):Z(i,j)]+=b[i]*b[i]*t/2;
            a[N]+=b[i]*b[i]*t*t/4;
        }
    }
    double A[7][7],B[7][7];
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)A[i][j]=X[D(i,j)],B[i][j]=i==j;
    for(int step=0;step<10;step++)for(int i=0;i<7;i++)for(int j=0;j<i;j++){
        double t=.5*atan2(2*A[i][j],A[i][i]-A[j][j]);
        auto rot=[&](double &x,double &y){double z=x;x=z*cos(t)+y*sin(t);y=y*cos(t)-z*sin(t);};
        for(int k=0;k<7;k++)rot(A[i][k],A[j][k]),rot(B[i][k],B[j][k]);
        for(int k=0;k<7;k++)rot(A[k][i],A[k][j]);
    }
    for(int k=0;k<7;k++)if(A[k][k]<-1e-6){
        auto row=orig.add();
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)row[D(i,j)]-=quant(B[k][i])*quant(B[k][j]);
    }
    auto gm=[&](int i,int j,int k){
        if(X[k]<sqrt(abs(X[i]*X[j]))+.000002)return;
        double u=clamp(sqrt(max(1e-10,X[j])/max(1e-10,X[i])),.02,50.);
        assert(isfinite(u));
        long long m=llround(u*1048576);
        assert(m>16384&&m<=52428800);
        long long inv=((1LL<<52)+m-1)/m;
        auto row=orig.add();row[i]=-ldexp(m,-20);row[j]=-ldexp(inv,-32);row[k]=2;
    };
    for(int i=0;i<7;i++)for(int j=0;j<i;j++)gm(D(i,i),D(j,j),D(i,j));
    for(auto [i,j,k,l,col]:terms)if(i<k&&coord[i]<coord[j])gm(Z(i,j),Z(k,l),col);

}
// Drop inactive optional inequalities. Never drop the initial rows.
int fixedRows;
LP tiny;
long long age[380],stamp;
int sIndex;
double last;
void prune(){
    int j=fixedRows;
    for(int i=j;i<orig.m;i++)if(age[i]+3>=stamp){
        if(j!=i)copy_n(orig.tab[i],N+1,orig.tab[j]);
        age[j++]=age[i];
    }
    for(int k=j;k<orig.m;k++)fill_n(orig.tab[k],N+1,0.);
    orig.m=j;
}
// Seek a single set of nonnegative multipliers for the whole box.
bool train(const Rows& rr,V& l){
    tiny=orig;
    for(int i=0;i<7;i++)copy_n(rr[i].data(),N,tiny.add());
    for(int i=0;i<tiny.m;i++)tiny.tab[i][N]+=1e-10*(1+(i*73)%193);
    double dual[380]={},goal[N]={1},sol[N];
    if(!tiny.solve(goal,sol,dual))return false;
    ++stamp;
    for(int j=fixedRows;j<orig.m;j++)if(dual[j]>1e-9)age[j]=stamp;
    for(int i=0;i<7;i++)l[i]=clamp(dual[orig.m+i],0.,1.);
    last=sol[0];
    if(orig.m>275)prune();
    if(orig.m<325){
        int start=orig.m;
        refine(sol);
        for(int j=start;j<orig.m;j++)age[j]=stamp-2;
    }
    return true;
}
bool check(const Rows& r,V l){
    Row obj{};
    for(int i=0;i<7;i++){
        assert(isfinite(l[i])&&l[i]>=0&&l[i]<=1);
        for(int j=0;j<N;j++)obj[j]-=l[i]*r[i][j];
    }
    double dual[380]={},x[N];
    Row goal=obj;goal[0]=0;
    if(!work.solve(goal.data(),x,dual))return false;
    return verify(r,l,dual);
}
// Independent expansion at every corner. Rebuild the matched quadruples
// bit by bit. Use total exponents before subtracting the source powers.
void audit(V u,const Region& box,const Rows& r){
    auto power=[](double a,int k){
        double result=1;
        assert(k>=0&&k<=3);
        while(k--)result*=a;
        return result;
    };
    int cost[7][7]={};
    int next=1;
    for(int i=0;i<7;i++)for(int j=i;j<7;j++)assert(D(i,j)==next++);
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        assert(Z(i,j)==next);cost[i][j]=cost[j][i]=next++;
    }
    map<pair<int,int>,int> col;
    for(auto t:terms){
        int a=cost[t.x][t.y],b=cost[t.k][t.l];
        if(a>b)swap(a,b);
        if(col.count({a,b}))assert(col.at({a,b})==t.col);
        col[{a,b}]=t.col;
    }
    assert(col.size()==12);
    set<int> unique;
    for(auto entry:col)unique.insert(entry.second);
    assert(unique.size()==12);
    V weights{1,u[3],u[4],u[3]*u[4]*u[5]*u[5]};
    for(int x=0;x<7;x++){
        Row row{};
        double total=0;
        for(int i:fiber)total+=weights[i];
        double delta=box.hi[5]-box.lo[5];
        double error=count(fiber.begin(),fiber.end(),3)*u[3]*u[4]*delta*delta/4;
        row[0]=factor*(fiber[x]==3?u[5]*total-3*box.hi[5]*error:total-error);
        for(int y=0;y<7;y++)for(int k=0;k<7;k++)for(int l=0;l<7;l++){
            bool same=true;
            for(int b:{1,2,4})if((y&b)+(k&b)!=(x&b)+(l&b))same=false;
            if(!same)continue;
            int j;
            if(x==y)j=D(x,k);
            else if(x==k)j=cost[x][y];
            else j=col.at(minmax(cost[x][y],cost[k][l]));
            double a=1;
            for(int bit:{1,2}){
                int n=0;
                for(int i:{x,y,k,l})n+=bool(fiber[i]&bit);
                assert(n%2==0);
                a*=power(u[bit+2],n/2-bool(fiber[x]&bit));
            }
            row[j]-=a*power(u[5],(fiber[y]==3)+(fiber[k]==3)+(fiber[l]==3));
        }
        assert(row==r[x]);
    }
}
// At the boundary s=0 find candidate multipliers, then test all corners.
bool cert(const Region& box,int depth){
    Rows rr[8];
    V mid{},l{};
    for(int j=3;j<=5;j++)mid[j]=(box.lo[j]+box.hi[j])/2;
    mid[sIndex]=box.lo[sIndex];
    for(int i=0;i<8;i++){
        V u{};
        for(int j=3;j<=5;j++)u[j]=(i>>(j-3)&1)?box.hi[j]:box.lo[j];
        rr[i]=makeRows(u,box);
        for(int j=3;j<=5;j++)assert(u[j]*256==round(u[j]*256));
        audit(u,box,rr[i]);
    }
    auto center=makeRows(mid,{mid,mid});
    for(int t=0;t<(depth>9?12:4);t++){
        if(!train(center,l))break;
        if(last>=1)continue;
        reset();
        int i=0;while(i<8&&check(rr[i],l))i++;
        if(i==8)return true;
        if(t>1)break;
    }
    return false;
}
void visit(Region box,int depth){

    if(cert(box,depth))return;
    if(depth>=14){
        cerr<<"deep "<<last<<" "<<box.lo[3]<<" "<<box.lo[4]<<" "<<box.lo[5]<<endl;exit(1);
    }
    int k=-1;double best=0;
    for(int i=3;i<6;i++){
        double w=(box.hi[i]-box.lo[i])*(i==5?1.5:i==sIndex?0.:1.);
        if(w>best)best=w,k=i;
    }
    Region other=box;
    other.lo[k]=box.hi[k]=(box.lo[k]+box.hi[k])/2;
    visit(box,depth+1);visit(other,depth+1);
}
// Enumerate the omitted regions from the projection directions and S3,
// without using the collision automorphism search of #8259.
const string charts[]={"0011223","0011223","0110233","1001233","1010232"};
void census(){
    set<pair<string,int>> found,want;
    for(int id=0;id<5;id++)want.emplace(charts[id],id?2:1);
    for(int h=1;h<8;h++)for(int singleton=0;singleton<4;singleton++){
        string a="00112233";a.erase(2*singleton,1);
        do{
            bool ok=true;
            for(int i=0;i<7;i++)for(int j=0;j<i;j++)
                if((a[i]==a[j])!=((i^j)==h))ok=false;
            if(!ok)continue;
            array<int,3> p{1,2,4};
            string best=a;
            do{
                string b=a;
                for(int i=0;i<7;i++){
                    int j=0;
                    for(int k=0;k<3;k++)if(i>>k&1)j+=p[k];
                    b[i]=a[j];
                }
                best=min(best,b);
                for(char& c:b)if(c=='1'||c=='2')c='1'+'2'-c;
                best=min(best,b);
            }while(next_permutation(p.begin(),p.end()));
            if(best!=a)continue;
            for(int small:{1,2})for(int bit:{1,2,4}){
                bool open=true;
                for(int i=0;i<7;i++){
                    if(bool(i&bit)!=bool((a[i]-'0')&small))open=false;
                    if(a[i]=='3'&&__builtin_popcount(i)!=2)open=false;
                }
                if(open)found.emplace(a,small);
            }
        }while(next_permutation(a.begin(),a.end()));
    }
    assert(found==want);
}
int main(int argc,char**argv){
    assert(argc==2);census();
    int id=atoi(argv[1]);
    assert(id>=0&&id<5);
    for(int i=0;i<7;i++){
        fiber[i]=charts[id][i]-'0';
        coord[i]=(i&1)+3*(i>>1&1)+9*(i>>2);
    }
    setup(orig);fixedRows=orig.m;
    Region box{};sIndex=id?4:3;
    box.hi[5]=box.hi[7-sIndex]=1;
    box.hi[sIndex]=count(fiber.begin(),fiber.end(),3)==1?.0625:.125;
    box.lo[7-sIndex]=.5;
    visit(box,0);
    cout<<charts[id]<<" small "<<(id?"c":"b")<<" certified"<<endl;
}
