#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using Q=pair<int,int>;
using V=vector<double>;
using Mass=map<Q,double>;
struct Edge { array<Q,4> u; double w; };
Q ratio(int a,int b){
    int g=gcd(a,b)*(b<0?-1:1);
    return {a/g,b/g};
}
int valuation(int a,int p){
    assert(a);
    int k=0;
    while(a%p==0){a/=p; ++k;}
    return k;
}
void run(vector<int> x,double score){
    int n=x.size();
    vector<Edge> edges;
    double total=0;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) if(i!=j){
        double w=score?1:1+(i+j)%7;
        edges.push_back({{Q{i,1},Q{j,1},ratio(x[j],x[i]),ratio(1-x[j],1-x[i])},w});
        total+=w;
    }
    Mass p[4];
    for(auto &a:edges){
        a.w/=total;
        for(int h=0;h<4;h++) p[h][a.u[h]]+=a.w;
    }
    constexpr double eps=1e-8;
    if(score) for(auto a:edges){
        double z=1;
        for(int h=0;h<4;h++) z*=p[h].at(a.u[h]);
        assert(abs(sqrt(z)-score*a.w)<eps);
    }
    double budget[4][4]={};
    for(int h=0;h<4;h++) for(int k=h+1;k<4;k++){
        map<pair<Q,Q>,double> joint;
        for(auto a:edges) joint[{a.u[h],a.u[k]}]+=a.w;
        assert(joint.size()==edges.size());
        double hs=0;
        for(auto [uv,w]:joint) hs+=w*w/p[h].at(uv.first)/p[k].at(uv.second);
        if(score) assert(hs<=1/(score*score)+eps);
        budget[h][k]=hs-1;
    }
    auto dot=[&](const V& f,const V& g){
        double s=0;
        for(int i=0;i<n;i++) s+=p[0].at({i,1})*f[i]*g[i];
        return s;
    };
    cout<<"n="<<n<<" stationary="<<bool(score);
    for(int h:{2,3}){
        vector<V> basis;
        V one(n,1);
        for(int prime=2;prime<=256;prime++){
            bool composite=false;
            for(int j=2;j*j<=prime;j++) if(prime%j==0) composite=true;
            if(composite) continue;
            V f(n);
            for(int i=0;i<n;i++) f[i]=valuation(h==2?x[i]:1-x[i],prime);
            double mean=dot(f,one);
            for(auto &z:f) z-=mean;
            for(auto &g:basis){
                double t=dot(f,g);
                for(int i=0;i<n;i++) f[i]-=t*g[i];
            }
            double norm=sqrt(dot(f,f));
            if(norm<eps) continue;
            for(auto &z:f) z/=norm;
            basis.push_back(f);
        }
        double tau=0,cost=0;
        for(auto &f:basis){
            Mass cond;
            for(auto a:edges){
                double u=f[a.u[0].first],v=f[a.u[1].first];
                tau+=a.w*u*v;
                cond[a.u[h]]+=a.w*u/p[h].at(a.u[h]);
            }
            for(auto a:edges){
                auto q=a.u[h];
                double odd=(cond.at(q)-cond.at(ratio(q.second,q.first)))/2;
                assert(abs(2*odd-f[a.u[0].first]+f[a.u[1].first])<eps);
                cost+=a.w*odd*odd;
            }
        }
        int d=basis.size();
        assert(abs(2*cost-d+tau)<eps && cost<=budget[0][h]+eps);
        assert(tau*tau<=d*budget[0][1]+eps);
        if(d && d<n-1)
            assert(tau*tau/d+(1+tau)*(1+tau)/(n-1-d)<=budget[0][1]+eps);
        if(d==n-1) assert(abs(tau+1)<eps);
        cout<<" labels="<<p[h].size()<<" directions="<<d;
    }
    cout<<"\n";
}
int main(){
    run({-2,2},sqrt(0.5));
    run({3,7,17,41,103},0.2);
    run({2,4,8,16,32,64,128,256},0);
    run({-3,-2,-1,2,3,4},0);
}
