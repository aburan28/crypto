#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
void check(bool t){if(!t)throw logic_error("certificate");}
void ranks(){
    // Fixing the target gives the bipartite line-incidence matrix.
    for(int m=1;m<512;m++){
        int p[6]={0,1,2,3,4,5},r=0;
        for(int i=0;i<9;i++)if(m>>i&1){
            int x=p[i/3],y=p[3+i%3];
            if(x!=y){
                r++;
                for(int& a:p)if(a==x)a=y;
            }
        }
        int f=__builtin_popcount(unsigned(m));
        check(2*r>f);
    }
}
double iterate(double c,int it){
    double x=1,mu=0;
    for(int j=0;j<it;j++){
        mu=c*c*x*x/2;
        x=-expm1(-mu);
    }
    return x-mu*exp(-mu);
}
void sample(int n,int k,int trials){
    mt19937 rng(n+k);
    auto draw=[&](){
        unsigned long long cap=(1ULL<<32)/n*n;
        unsigned z;
        do{z=rng();}while(z>=cap);
        return int(z%n);
    };
    vector<int> a(k),loc(n,-1),d(k);
    double ties=0,repeats=0,survive=0;
    for(int rep=0;rep<trials;rep++){
        for(int i=0;i<k;i++){
            do{a[i]=draw();}while(loc[a[i]]>=0);
            loc[a[i]]=i;
        }
        vector<array<int,3>> rows;
        int abc[2]{},dbl[2]{};
        for(int i=0;i<k;i++){
            for(int s=0;s<2;s++){
                int j=loc[(2*n+s-2*a[i])%n];
                if(j<0 || j==i)continue;
                dbl[s]++;
                if(!s)rows.push_back({i,j,-1});
            }
            if(a[i]==0)rows.push_back({i,-1,-1});
            for(int j=i+1;j<k;j++){
                int t=n-a[i]-a[j];if(t<0)t+=n;if(t==n)t=0;
                int h=loc[t];
                if(h>j){rows.push_back({i,j,h});abc[0]++;}
                if(++t==n)t=0;
                abc[1]+=loc[t]>j;
            }
        }
        repeats+=dbl[0];
        ties+=abc[0]==abc[1] && dbl[0]==dbl[1];
        vector<int> live(k,1);
        for(int it=0;it<5;it++){
            fill(d.begin(),d.end(),0);
            for(auto edge:rows){
                bool ok=true;
                for(int i:edge)if(i>=0 && !live[i])ok=false;
                if(ok)for(int i:edge)if(i>=0)d[i]++;
            }
            for(int i=0;i<k;i++)live[i]=d[i]>=2;
        }
        for(int x:live)survive+=x;
        for(int x:a)loc[x]=-1;
    }
    double c=k/sqrt(double(n)),lam=c*c,mu=k*(k-1.)*(k-2.)/(6*n);
    double p=exp(-lam),q=0;
    for(int j=0;j<100;j++){q+=p*p;p*=lam/(j+1);}
    cout<<n<<" "<<k<<" "<<trials<<" "<<c<<" "<<repeats/trials<<" "<<lam
        <<" "<<survive/(k*double(trials))<<" "<<iterate(c,5)
        <<" "<<ties/trials<<" "<<q/sqrt(4*acos(-1.)*mu)<<endl;
}
int main(){
    ranks();
    double a=0.5,b=0.99;
    for(int i=0;i<70;i++){
        double x=(a+b)/2;
        if(x/(1-x)+2*log1p(-x)<0)a=x;else b=x;
    }
    cout<<fixed<<setprecision(6)<<"fixed-target masks 511 threshold "<<sqrt(-2*log1p(-a))/a<<endl;
    cout<<"N k trials c doubles limit live5 limit tie local_proxy"<<endl;
    for(int k:{100,180,220,250,300})sample(10007,k,6000);
}
