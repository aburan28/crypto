// Exact multinomial moments and direct finite-group planted comparisons.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
using R=long double;
void check(bool b){if(!b) throw logic_error("check failed");}
R logfac(int n){return lgammal(n+1.L);}
R poi(int j,R u){return exp(j*log(u)-u-logfac(j));}
R bin(int n,int j,R p){
    if(n<j) return 0;
    return exp(logfac(n)-logfac(n-j)-logfac(j)+j*log(p)+(n-j)*log1p(-p));
}
void exact(int k,int l){
    R v=R(k)/l, exact1=0, exact2=0, pred1=0,pred2=0;
    for(int i=0;i<=min(k/2,60);i++){
        int m=i+3;
        R w=bin(k-3,i,1.L/l), a=bin(k-m,m,1.L/(l-1)), b=bin(k-2*m,m,1.L/(l-2));
        exact1+=w*(l-1)*a;
        exact2+=w*(l-1)*a*(l-2)*b;
        R pred=l*poi(m,v);
        pred1+=poi(i,v)*pred;
        pred2+=poi(i,v)*pred*pred;
    }
    cout<<k<<" "<<l<<" "<<double(exact1/pred1)<<" "<<double(exact2/pred2)<<endl;
    if(k>=10000) check(abs(exact1/pred1-1)<0.01 && abs(exact2/pred2-1)<0.01);
}
int complement(int a,int b){
    int c=0;
    for(int p=1;a || b;p*=3,a/=3,b/=3) c+=p*((6-a%3-b%3)%3);
    return c;
}
struct Fiber{
    int pop=0,d=0;
    bool bad=false;
    unsigned long long mask=0;
};
void sample(int q,int l){
    // G = F_3^d x C_l, q=3^d. Translate the first planted point to zero.
    const int k=60, trials=10000;
    const int N=q*l;
    mt19937 rng(N);
    vector<int> x(k),y(k),seen(N,-1);
    vector<vector<int>> neg(q,vector<int>(q));
    for(int i=0;i<q;i++) for(int j=0;j<q;j++) neg[i][j]=complement(i,j);
    int hits=0,clean=0;
    long long total=0;
    for(int rep=0;rep<trials;rep++){
        x[1]=1+rng()%(q-1);
        x[2]=neg[0][x[1]];
        vector<vector<int>> loc(q);
        vector<Fiber> f(l);
        for(int i=0;i<k;i++){
            int t=x[i]*l;
            if(i>=3){
                do {t=rng()%N;} while(seen[t]==rep);
                x[i]=t/l; y[i]=t%l;
            }
            seen[t]=rep;
            loc[x[i]].push_back(i);
            f[3*y[i]%l].pop++;
        }
        for(int i=0;i<k;i++) for(int j=i;j<k;j++)
            for(int h:loc[neg[x[i]][x[j]]]) if(h>=j && h!=i){
                int t=(y[i]+y[j]+y[h])%l;
                auto& z=f[t];
                if(i==j || j==h){z.bad=true;continue;}
                z.d++;
                auto mask=(1ULL<<i)|(1ULL<<j)|(1ULL<<h);
                if(z.mask&mask) z.bad=true;
                z.mask|=mask;
                if(i>=3 && 3*y[i]%l==t && 3*y[j]%l==t) z.bad=true;
            }
        if(f[0].bad) continue;
        clean++;
        int n=0;
        for(int t=1;t<l;t++) if(!f[t].bad && f[t].pop==f[0].pop && f[t].d==f[0].d) n++;
        total+=n;
        hits+=n>0;
    }
    R v=R(k)/l,u=R(k)*k*k/(6*N),mean=0,hit=0;
    for(int i=0;i<30;i++) for(int j=0;j<30;j++){
        R w=poi(i,v)*poi(j,u),m=l*poi(i+3,v)*poi(j+1,u);
        mean+=w*m;
        hit+=w*(-expm1l(-m));
    }
    check(clean>trials/2 && hits>0);
    cout<<q<<" "<<l<<" "<<clean<<" "<<double(total)/trials<<" "<<double(mean)
        <<" "<<double(hits)/trials<<" "<<double(hit)<<endl;
}
int main(){
    cout<<fixed<<setprecision(6);
    cout<<"k l occupancy_factorial_ratios_1_2"<<endl;
    for(int r:{10,30,100,300}){
        int k=r*r;
        for(int l:{k,k*r,4*k*r}) exact(k,l);
    }
    cout<<"q l clean_roots mean proxy_mean hit proxy_hit"<<endl;
    sample(729,50);
    sample(243,148);
    sample(81,445);
}
