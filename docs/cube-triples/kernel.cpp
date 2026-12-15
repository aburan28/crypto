// Evaluate the Poisson score by two different expansions. Compare shared
// edge weights to the direct enumeration of four letters in K.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using R=long double;
using V=vector<R>;
constexpr int D=36;
void close(R a,R b) {
    if(abs(a-b)>1e-12L*(1+abs(b))) throw logic_error("kernel check");
}
V pois(R x) {
    V v(D+2,exp(-x));
    for(int i=1;i<=D+1;i++) v[i]=v[i-1]*x/i;
    return v;
}
void run(vector<int> moduli) {
    int n=1;
    for(int m:moduli) n*=m;
    vector<vector<int>> table(n,vector<int>(n));
    for(int x=0;x<n;x++) for(int y=0;y<n;y++) {
        int j=1;
        for(int m:moduli) {
            table[x][y]+=j*((x/j+y/j)%m);
            j*=m;
        }
    }
    vector<int> v(n);
    int h=0,B=0;
    for(int i=0;i<n;i++) v[table[i][i]]=1;
    for(int i=0;i<n;i++) if(v[i]) { h++; B+=!table[i][i]; }
    long long gg=0,mm=0;
    for(int a=0;a<n;a++) for(int b=0;b<n;b++) for(int c=0;c<n;c++) for(int d=0;d<n;d++) {
        int s=table[table[a][b]][table[c][d]];
        int t=0;
        for(int j:{a,b,c,d}) t+=table[table[j][j]][table[j][j]]==s;
        bool mono=true;
        for(int j:{b,c,d}) mono&=table[j][j]==table[a][a];
        (mono ? gg : mm)+=t*(t-1);
    }
    R q=n/h,div=q*q*q;
    close(gg/div,12*h);
    close(mm/div,12*h*(h*B-1));
    for(R u:{0.125L,0.5L,1.L,2.L}) {
        R x=u/(h*h),y=u-x;
        auto a=pois(x),b=pois(y),p=pois(u);
        auto f=[&](int i,int j){ return (p[i+j]-a[i]*b[j])/h; };
        R mean=0,square=0,dg=0,dm=0,grid=0;
        for(int i=0;i<=D;i++) for(int j=0;i+j<=D;j++) {
            R prob=a[i]*b[j],t=f(i,j);
            mean+=prob*t; square+=prob*t*t;
            dg+=prob*(f(i+1,j)-t);
            dm+=prob*(f(i,j+1)-t);
        }
        for(int j=0;j<=D-6;j++) grid+=p[j]*p[j+6]*p[j+6];
        auto I=[](R t){return cyl_bessel_i(0.L,2*t);};
        R center=exp(-2*u)*(I(u)-I(x)*I(y))/(2*h);
        close(mean/2,center);
        // Forward differences give the two marked derivatives by summing
        // rooted stars with one slot selected.
        vector<V> diff(D+1,V(D+1));
        for(int i=0;i<=D;i++) for(int j=0;i+j<=D;j++) diff[i][j]=f(i,j);
        for(int l=1;l<=D;l++) for(int i=D;i>=l;i--)
            for(int j=0;i+j<=D;j++) diff[i][j]-=diff[i-1][j];
        for(int l=1;l<=D;l++) for(int j=D;j>=l;j--)
            for(int i=0;i+j<=D;i++) diff[i][j]-=diff[i][j-1];
        R g=0,m=0;
        for(int i=0;i<=D;i++) for(int j=0;i+j<=D;j++) {
            R term=diff[i][j]*a[i]*b[j]*exp(u);
            g+=term*i/x; m+=term*j/y;
        }
        close(g,dg); close(m,dm);
        R variance=square-mean*mean+u*(gg*g*g+mm*m*m)/(4*div*h*h*h);
        cout<<h<<" "<<B<<" "<<u<<" "<<center<<" "<<variance<<" "<<u*u*grid/2<<'\n';
    }
}
int main() {
    cout<<"h B u center gaussian_variance grid_variance\n"<<scientific<<setprecision(8);
    for(vector<int> f:vector<vector<int>>{{4},{3},{8},{4,4},{5},{4,3}}) run(f);
}
