// Independent finite checks of the root Poisson kernel and gradient variance.
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using R=long double;
void close(R a,R b) {
    if(fabsl(a-b)>1e-12L*(1+fabsl(b))) throw logic_error("moment mismatch");
}
void kernel(int h,R mu) {
    R p=1.L/(h*h);
    // Two independent lists of roots. Enumerate tied lengths and good counts.
    R mass=expl(-mu),sum=0;
    for(int d=1;d<=32;d++) {
        mass*=mu/d;
        vector<R> a{1};
        for(int i=0;i<d;i++) {
            vector<R> next(i+2);
            for(int j=0;j<=i;j++) {
                next[j]+=a[j]*(1-p);
                next[j+1]+=a[j]*p;
            }
            a.swap(next);
        }
        for(int i=0;i<=d;i++) for(int j=0;j<i;j++) sum+=mass*mass*a[i]*a[j];
    }
    R x=2*mu;
    R closed=expl(-x)*(cyl_bessel_i(0.L,x)-cyl_bessel_i(0.L,p*x)*cyl_bessel_i(0.L,(1-p)*x))/2;
    close(sum,closed);
}
void variance(int n,int m) {
    int h=n*m,B=0;
    auto add=[&](int a,int b){ return (a%n+b%n)%n+n*((a/n+b/n)%m); };
    vector<int> good(h),mixed(h);
    for(int a=0;a<h;a++) B+=add(a,a)==0;
    auto enumerate=[&](auto emit) {
        for(int i=0;i<h;i++) for(int j=0;j<h;j++)
            for(int l=0;l<h;l++) for(int z=0;z<h;z++) {
                int t=add(add(i,j),add(l,z));
                for(int s=0;s<h;s++) if(add(s,s)==t) {
                    vector<int> v;
                    for(int x:{i,j,l,z}) if(add(x,x)==s) v.push_back(x);
                    if(!v.empty()) emit(v);
                }
            }
    };
    auto mono=[](const vector<int>& v){return v.size()==4 && v[0]==v[1] && v[0]==v[2] && v[0]==v[3];};
    enumerate([&](const vector<int>& v) {
        if(mono(v)) good[v.front()]++;
        else for(int i:v) mixed[i]++;
    });
    long long squares=0;
    enumerate([&](const vector<int>& v) {
        int derivative=0;
        if(mono(v)) derivative=4*mixed[v[0]];
        else for(int i:v) derivative+=4*good[i];
        squares+=derivative*derivative;
    });
    int a=4*(h*h-1),b=a+12*(h-1);
    if(squares!=16LL*h*(a*a+b+12*h*(B-1))) throw logic_error("gradient variance");
    for(R mu:{0.01L,0.1L,0.25L,0.5L,1.L,2.L}) kernel(h,mu);
    cout<<"H=C"<<n<<" x C"<<m<<" B="<<B<<" variance_times_h^9="<<squares<<'\n';
}
int main() {
    for(int n=2;n<=12;n++) variance(n,1);
    for(int n:{2,3,4,6}) variance(n,2);
    variance(4,4);
}
