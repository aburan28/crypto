#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
void require(bool ok){if(!ok)throw logic_error("check failed");}
// The row/column differences on each restricted set of fresh cells.
void grid(){
    array<int,10> least;
    least.fill(6);
    for(int mask=1;mask<512;mask++){
        int piv[5][5]{},r=0;
        for(int j=0;j<9;j++)if(mask>>j&1){
            int a[5]={j/3==1,j/3==2,j%3==0,j%3==1,j%3==2};
            for(int& x:a)x-=j/3==0;
            for(int i=0;i<5;i++)if(a[i]){
                if(!piv[i][i]){copy(a,a+5,piv[i]);r++;break;}
                int d=a[i];
                for(int h=i;h<5;h++)a[h]=(a[h]*piv[i][i]-d*piv[i][h])%101;
            }
        }
        int f=__builtin_popcount(unsigned(mask));
        least[f]=min(least[f],r);
        require(2*r>=f || f==9);
        if(f==9)require(r==4);
    }
    cout<<"minimum ranks";
    for(int f=1;f<=9;f++)cout<<" "<<least[f];
    cout<<endl;
}
// Uniform ordered sample by rejection, then exact degrees via complements.
// Count intersections too, using the number of arrivals through each site.
void sample(int n,int k,int reps){
    mt19937 gen(n+k);
    vector<int> pos(n,-1),a(k),deg(k);
    long long ties=0;
    double total=0,squares=0,intersections=0;
    auto draw=[&](){
        unsigned long long span=1ULL<<32,cap=span-span%n;
        unsigned z;
        do{z=gen();}while(z>=cap);
        return int(z%n);
    };
    for(int trial=0;trial<reps;trial++){
        for(int i=0;i<k;i++){
            int x;
            do{x=draw();}while(pos[x]>=0);
            pos[x]=i;a[i]=x;
        }
        fill(deg.begin(),deg.end(),0);
        int d=0,e=0;
        for(int i=0;i<k;i++)for(int j=i+1;j<k;j++){
            int t=n-a[i]-a[j];
            if(t<0)t+=n;
            if(t==n)t=0;
            int h=pos[t];
            if(h>j){d++;deg[i]++;deg[j]++;deg[h]++;}
            if(++t==n)t=0;
            e+=pos[t]>j;
        }
        for(int x:deg)intersections+=x*(x-1)/2;
        total+=d;squares+=d*d;ties+=d==e;
        for(int x:a)pos[x]=-1;
    }
    double mu=double(k)*(k-1)*(k-2)/(6*n),mean=total/reps;
    require(abs(mean-mu)<6*sqrt(mu/reps));
    cout<<n<<" "<<k<<" "<<reps<<" "<<mu<<" "<<mean<<" "<<(squares/reps-mean*mean)/mu
        <<" "<<intersections/reps<<" "<<double(ties)/reps*sqrt(4*acos(-1.)*mu)<<endl;
}
int main(){
    grid();
    cout<<fixed<<setprecision(5)<<"N k samples mu mean var_ratio intersecting_pairs local_ratio"<<endl;
    sample(100003,120,12000);
    sample(1000003,360,5000);
    sample(1000003,500,4000);
}
