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
using LP=Dictionary<N,360>;
LP orig,work;
void reset(){
    work=orig;
    for(int i=0;i<work.m;i++)work.tab[i][N]+=1e-8*(1+(i*73)%193);
}
// Slots 1..21 hold stay products, 22..36 edge costs, 37..42 mixed
// products. Slot 0 denotes the constant.
int D(int i,int j){if(i>j)swap(i,j);return 1+i*(11-i)/2+j;}
int Z(int i,int j){if(i>j)swap(i,j);return 21+i*(9-i)/2+j;}
#include <set>
#include <vector>
#include <numeric>
namespace census {
using V=array<int,6>;
using Pattern=vector<V>;
V unit(int i){V x{};x[i]=1;return x;}
V operator-(V x,V y){for(int i=0;i<6;i++)x[i]-=y[i];return x;}
V norm(V x){return max(x,V{}-x);}
int dot(V x,V y){return inner_product(x.begin(),x.end(),y.begin(),0);}
bool in(V x,V y,V z){
 int a=dot(x,x),b=dot(x,y),c=dot(x,z),d=dot(y,y),e=dot(y,z),f=dot(z,z);
 return (a*d-b*b)*f==a*e*e+d*c*c-2*b*c*e;
}
V perm{0,1,2,3,4,5};
Pattern canonical(Pattern p){
 V a=perm;
 Pattern best=p;
 do{
    Pattern r;
    for(V x:p){
        V y;
        for(int i=0;i<6;i++)y[i]=x[a[i]];
        r.push_back(norm(y));
    }
    sort(r.begin(),r.end());
    best=min(best,r);
 }while(next_permutation(a.begin(),a.end()));
 return best;
}
map<Pattern,int> enumerate(){
 set<V> edges,rel;
 for(int i:perm)for(int j:perm)if(i!=j)edges.insert(unit(i)-unit(j));
 for(auto x:edges)for(auto y:edges){
    V r=norm(x-y);
    if(dot(r,r)==4||dot(r,r)==6)rel.insert(r);
 }
 assert(rel.size()==105);
 set<Pattern> seen;
 map<Pattern,int> ans;
 for(auto x:rel)for(auto y:rel)if(x<y){
    bool ok=true;
    for(auto v:edges)if(in(x,y,v))ok=false;
    if(!ok)continue;
    Pattern p;
    for(auto v:rel)if(in(x,y,v))p.push_back(v);
    if(seen.insert(p).second)ans[canonical(p)]++;
 }
 return ans;
}
// Recover integer affine coordinates independently by solving for two
// pivot columns. Use them to count differences without using Gram tests.
array<V,6> realize(const Pattern &p){
 V a=p[0],b=p[1];
 for(int i:perm)for(int j:perm){
    int d=a[i]*b[j]-b[i]*a[j];
    if(!d)continue;
    array<V,6> v{};
    for(int k:perm)if(k!=i&&k!=j){
        v[k][k]=d;
        v[i][k]=a[j]*b[k]-b[j]*a[k];
        v[j][k]=b[i]*a[k]-a[i]*b[k];
    }
    return v;
 }
 abort();
}
Pattern recover(const array<V,6>& v){
 map<V,vector<V>> buckets;
 for(int i:perm)for(int j:perm)if(i!=j){
    assert(v[i]!=v[j]);
    buckets[v[i]-v[j]].push_back(unit(i)-unit(j));
 }
 set<V> rel;
 for(auto &kv:buckets)for(V x:kv.second)for(V y:kv.second)
    if(x!=y)rel.insert(norm(x-y));
 return Pattern(rel.begin(),rel.end());
}
}
struct Edge{int x,y;};
struct Term{int x,y,k,l,col;};
using Point=census::V;
using Sites=array<Point,6>;
Sites sites;
vector<Term> terms;
int groups;
Point group,bit,slot;
void setup(LP &lp,bool dense){
    auto a=lp.add(2);
    for(int i=0;i<6;i++)a[D(i,i)]=1;
    // Circle inequalities on prefixes, or every subset for the prism.
    for(int k=1;k<64;k++){
        if(!dense && (k&(k+1)))continue;
        a=lp.add(2+0.17*__builtin_popcount(k));
        for(int i=0;i<6;i++){
            a[D(i,i)]=1;
            if(k>>i&1){
                a[D(i,i)]+=0.175;
                for(int j=0;j<6;j++)if(j!=i)a[Z(i,j)]+=0.085;
            }
        }
    }
    for(int i=0;i<6;i++){
        a=lp.add(2);a[D(i,i)]=1;
        for(int j=0;j<6;j++)if(i!=j)a[Z(i,j)]=1;
    }
    auto bound=[&](int i,int j,int k){
        for(int s:{-8,-5,-4,-3,-2,-1,0,1,2,3,4,5,8}){
            if(!dense && (abs(s)==4||abs(s)==8))continue;
            double u=pow(dense?1.3:1.55,s);
            assert(u>.01 && u<100);
            auto b=lp.add();b[i]=-u;b[j]=-1/u;b[k]=2;
        }
    };
    using namespace census;
    map<Point,vector<Edge>> labels;
    for(int i:perm)for(int j:perm)if(sites[i]<sites[j])
        labels[sites[j]-sites[i]].push_back({i,j});
    int col=37;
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
    for(int i=0;i<6;i++)for(int j=0;j<i;j++)bound(D(i,i),D(j,j),D(i,j));
}
struct Region{
    array<V,4> tri;
    V lo,hi;
};
Rows makeRows(V p,V u,const Region &box){
    Rows out{};
    double t=groups==3?u[2]:1;
    double sum=0,gap=0;
    L w,n,e{},high;
    for(int i=0;i<6;i++){
        w[i]=slot[i]<0?1:u[slot[i]];
        high[i]=slot[i]<0?1:box.hi[slot[i]];
        double q=p[group[i]]*(bit[i]?t:1);
        n[i]=q*w[i]*w[i];
        sum+=n[i];
        if(slot[i]>=0){
            double width=high[i]-box.lo[slot[i]];
            e[i]=q*width*width/4;
            gap+=e[i];
        }
    }
    for(int x=0;x<6;x++){
        auto &a=out[x];
        a[0]=w[x]*sum-high[x]*(gap+2*e[x]);
        for(int y=0;y<6;y++){
            a[D(x,y)]-=w[x]*n[y];
            if(x!=y)a[Z(x,y)]-=w[x]*n[y];
        }
    }
    for(auto [x,y,k,l,col]:terms){
        // The other two occurrences have the same block label.
        assert((group[x]^group[y]^group[k]^group[l])==0);
        int j=group[y]==group[x]?group[k]:group[y];
        int power=bit[y]+bit[k]+bit[l]-bit[x];
        assert(power==0||power==2);
        out[x][col]-=p[j]*w[y]*w[k]*w[l]*(power?t:1);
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
bool cert(const Region &box,int depth){
    Rows rr[24];
    int n=0;
    for(int j=0;j<groups;j++)for(int mask=0;mask<(groups==3?8:4);mask++){
        V p=box.tri[j];
        V u{};for(int i=0;i<3;i++)u[i]=(mask>>i&1)?box.hi[i]:box.lo[i];
        rr[n++]=makeRows(p,u,box);
    }
    // For small boxes a single price vector can often serve all corners.
    // Optimize on componentwise minima but verify each original corner.
    if(depth>13){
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
    if(depth>=40){
        cerr<<"deep "<<box.lo[0]<<" "<<box.lo[1]<<" "<<box.lo[2]<<" p ";
        for(double x:box.tri[0])cerr<<x<<" ";
        cerr<<endl;exit(1);
    }
    double w=0;int k=-1,h=-1;
    for(int i=0;i<(groups==3?3:2);i++)if(box.hi[i]-box.lo[i]>w)w=box.hi[i]-box.lo[i],k=i;
    for(int i=0;i<groups;i++)for(int l=i+1;l<groups;l++){
        double s=0;for(int j=0;j<groups;j++)s+=abs(box.tri[i][j]-box.tri[l][j]);
        if(.4*s>w)k=i,h=l,w=.4*s;
    }
    auto other=box;
    if(h<0)other.lo[k]=box.hi[k]=(box.lo[k]+box.hi[k])/2;
    else for(int j=0;j<groups;j++)other.tri[k][j]=box.tri[h][j]=(box.tri[k][j]+box.tri[h][j])/2;
    visit(box,depth+1);visit(other,depth+1);
}
bool valid(int subset){
    for(auto [i,j,k,l,c]:terms)
        if(((subset>>i)^(subset>>j)^(subset>>k)^(subset>>l))&1)return false;
    return true;
}
void partition(int i,int g){
    static int best=100;
    static Point a{};
    if(i==6){
        if(g<3||g<groups)return;
        int cost=0;
        for(int j=0;j<g;j++){
            int mask=0,k=0;
            for(int x=0;x<6;x++)if(a[x]==j)mask|=1<<x,k++;
            if(!valid(mask))return;
            cost+=k*k;
        }
        if(g>groups||cost<best)group=a,groups=g,best=cost;
        return;
    }
    for(int j=0;j<=g&&j<4;j++)a[i]=j,partition(i+1,max(g,j+1));
}
// Quotient the mass charts by permutations preserving the partition
// and all difference equalities. No symmetry of probabilities is assumed.
set<array<int,3>> done;
vector<Point> sym;
void automorphisms(){
    Point a=census::perm;
    auto relations=census::recover(sites);
    do{
        bool ok=true;
        Sites v;
        for(int i=0;i<6;i++){
            v[i]=sites[a[i]];
            for(int j=0;j<i;j++)
                if((group[i]==group[j])!=(group[a[i]]==group[a[j]]))ok=false;
        }
        if(ok&&census::recover(v)==relations)sym.push_back(a);
    }while(next_permutation(a.begin(),a.end()));
}
bool duplicate(int anchors,int marked,int leader){
    array<int,3> key{anchors,marked,marked?leader:0};
    for(auto a:sym){
        int r=0,s=0;
        for(int i=0;i<6;i++){
            if(anchors>>i&1)r|=1<<a[i];
            if(marked>>i&1)s|=1<<a[i];
        }
        key=min(key,array<int,3>{r,s,marked?a[leader]:0});
    }
    return !done.insert(key).second;
}
// Generate probability laws from symmetric flows, independently of
// the polynomial equations. Recover each mass chart from its marginals.
void sample(int anchors,int marked,int leader){
    using namespace census;
    for(int seed=1;seed<=16;seed++){
        double q[6][6],m[6]={},total=0;
        for(int i:perm)for(int j=i;j<6;j++){
            q[i][j]=q[j][i]=1+((i+11)*(j+23)*(seed+5))%37;
            if(i==j)q[i][j]+=((anchors>>i)&1)?500:((marked&&leader==i)?200:0);
            total+=q[i][j]*(i==j?1:2);
        }
        map<Point,double> label;
        for(int i:perm)for(int j:perm){
            q[i][j]/=total;m[i]+=q[i][j];
            label[sites[j]-sites[i]]+=q[i][j];
        }
        Row values{};values[0]=1;
        for(int i:perm)for(int j:perm)if(i!=j)
            values[Z(i,j)]=q[i][j]*q[i][j]/(m[i]*m[j]*label.at(sites[j]-sites[i]));
        for(int i:perm)for(int j:perm)
            values[D(i,j)]=q[i][i]*q[j][j]/(m[i]*m[j]*label.at(Point{}));
        for(auto [i,j,k,l,c]:terms)
            values[c]=sqrt(values[Z(i,j)]*values[Z(k,l)]);
        ::V p{},u{};
        double base=0;
        for(int i:perm)if(anchors>>i&1){
            p[group[i]]=m[i];
            base+=m[i];
        }
        u[2]=marked?m[leader]/p[group[leader]]:1;
        for(int i:perm)if(slot[i]>=0)
            u[slot[i]]=sqrt(m[i]/(p[group[i]]*(bit[i]?u[2]:1)));
        for(double &v:p)v/=base;
        for(double v:u)assert(v>=0&&v<=1);
        auto eval=[&](const Row &r){
            return inner_product(r.begin(),r.begin()+N,values.begin(),0.);
        };
        for(auto row:makeRows(p,u,Region{{},u,u}))assert(abs(eval(row))<1e-10);
        Region b{};b.hi={1,1,1,0};
        L interpolated{};
        for(int j=0;j<groups;j++)for(int k=0;k<8;k++){
            ::V vertex{},corner{};vertex[j]=1;
            double weight=p[j];
            for(int i=0;i<3;i++){
                corner[i]=(k>>i)&1;
                weight*=corner[i]?u[i]:1-u[i];
            }
            auto rows=makeRows(vertex,corner,b);
            for(int i:perm)interpolated[i]+=weight*eval(rows[i]);
        }
        for(double v:interpolated)assert(v<1e-10);
    }
}
int main(int argc,char**argv){
    assert(argc==2);
    static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
    int id=atoi(argv[1]);
    auto patterns=census::enumerate();
    assert(id>=1 && id<=14 && patterns.size()==14);
    sites=census::realize(next(patterns.begin(),id-1)->first);
    assert(census::recover(sites)==next(patterns.begin(),id-1)->first);
    setup(orig,id==13);reset();
    partition(0,0);assert(groups>=3);
    automorphisms();
    cerr<<id<<" blocks ";for(int g:group)cerr<<g;
    cerr<<endl;
    for(int anchors=0;anchors<64;anchors++){
        int cnt[4]={};
        for(int i=0;i<6;i++)if(anchors>>i&1)cnt[group[i]]++;
        if(count(cnt,cnt+groups,1)!=groups)continue;
        int marked=0;
        if(groups==3){
            for(int j=1;j<64;j++)if(!(j&anchors)&&valid(j)){marked=j;break;}
            assert(marked);
        }
        for(int leader=0;leader<6;leader++)if(marked?(marked>>leader&1):!leader){
            if(duplicate(anchors,marked,leader))continue;
            reset();calls=0;
            int n=0;
            for(int i=0;i<6;i++){
                bit[i]=marked>>i&1;
                slot[i]=(anchors>>i&1)||(marked&&i==leader)?-1:n++;
            }
            assert(n==2);
            Region b{};b.hi={1,1,1,0};
            for(int j=0;j<groups;j++)b.tri[j][j]=1;
            sample(anchors,marked,leader);
            visit(b,0);
        }
    }
    assert(!done.empty());
    cout<<"orbit "<<id<<" charts "<<done.size()<<" certified"<<endl;
    cerr<<id<<" boxes "<<nodes<<" leaves "<<leaves<<endl;
}
