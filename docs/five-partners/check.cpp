#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
using R=long double;
void check(bool b){if(!b)throw logic_error("identity");}
// Direct sampling in F_2^d x C_h (h odd). Count all four-double
// targets without constants. Compare to the unmarked partner law.
void sample(int k,int q,int h){
    check(h%2==1);
    mt19937 rng(2026+k);
    const int runs=4000;
    vector<int> x(k),y(k),freq(h),id(q*h,-1);
    int zero=0,one=0,corezero=0;
    for(int t=0;t<runs;t++){
        fill(freq.begin(),freq.end(),0);
        for(int i=0;i<k;i++){
            int a;
            do{a=rng()%(q*h);}while(id[a]==t);
            id[a]=t;x[i]=a/h;y[i]=a%h;
            freq[y[i]]++;
        }
        corezero+=*max_element(freq.begin(),freq.end())<3;
        vector<int> idx(k);
        for(int j=0;j<k;j++)idx[j]=j;
        sort(idx.begin(),idx.end(),[&](int a,int b){return x[a]<x[b];});
        vector<int> colors;
        for(int i=0;i<k;i++)if(freq[y[i]]>0){
            colors.push_back(y[i]);
            freq[y[i]]*=-1;
        }
        int count=0; bool four=*min_element(freq.begin(),freq.end())<=-4;
        // All represented centers of a color contribute to its target.
        // Mark a target containing any constant with a large penalty.
        vector<int> hit(h),touched;
        for(int j=0;j<k;){
            int start=j;
            while(j<k && x[idx[j]]==x[idx[start]])j++;
            if(j-start==1 && !four)continue;
            for(int i=start;i<j;i++)for(int c:colors){
                int a=(2*c+y[idx[i]])%h;
                if(!hit[a])touched.push_back(a);
                hit[a]+=c==y[idx[i]]?k+1:-freq[c];
            }
            for(int a:touched){count+=hit[a]==4;hit[a]=0;}
            touched.clear();
        }
        zero+=count==0;one+=count==1;
    }
    R v=R(k)*k*k/(q*h),t=R(k)*k*k/(6*h*h),a=3*t*v/4;
    R p=exp(-a+t*expm1(-v));
    cout<<k<<" "<<R(corezero)/runs<<" "<<exp(-t)<<" "<<R(zero)/runs<<" "<<p
        <<" "<<R(one)/runs<<" "<<p*(a+t*v*exp(-v))<<endl;
}
R poi(int j,R u){return exp(-u+j*log(u)-lgammal(j+1));}
void score(R u,R b){
    R v=6*u,t=1/(6*b*b),a=3*t*v/4;
    R hit=0,one=0,naive=0;
    for(int d=0;d<40;d++){
        R r=poi(d+1,u),p=exp(-a*r+t*expm1(-v*r));
        R p0=0,p1=0;
        for(int n=0;n<80;n++){
            R m=(a+n*v)*r;
            p0+=poi(n,t)*exp(-m);
            p1+=poi(n,t)*m*exp(-m);
        }
        check(abs(p-p0)<1e-13L && abs(p*(a*r+t*v*r*exp(-v*r))-p1)<1e-13L);
        hit+=poi(d,u)*(1-p0);one+=poi(d,u)*p1;
        naive+=poi(d,u)*(-expm1(-(a+t*v)*r));
    }
    cout<<u<<" "<<b<<" "<<hit<<" "<<one<<" "<<naive<<endl;
}
int main(){
    cout<<fixed<<setprecision(6)<<"u b hit one independent"<<endl;
    for(R u:{0.25L,1.L,2.L})for(R b:{0.5L,1.L,2.L})score(u,b);
    cout<<"k core_zero limit zero limit one limit"<<endl;
    sample(64,256,255);
    sample(144,1024,865);
    sample(256,2048,2049);
}
