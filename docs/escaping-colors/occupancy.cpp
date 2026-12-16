// Exact recurrences up to floating-point roundoff for the partner pool
// of a planted block. Compare to the two leading terms.
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
using namespace std;
using R=long double;
R mass(int n,int j,R p) {
    if(j<0 || j>n) return 0;
    return exp(lgammal(n+1.L)-lgammal(j+1.L)-lgammal(n-j+1.L)
               +j*log(p)+(n-j)*log1p(-p));
}
int main() {
    cout<<fixed<<setprecision(6);
    cout<<"k h same_ratio tied_ratio\n";
    for(int h:{8,16,32,64,128}) for(int k:{h*h,h*h*h}) {
        R same=0,tied=0;
        for(int j=0;j<=(k-8)/2;j++) {
            R outer=mass(k-4,j,1.L/h);
            tied+=outer*(j+4)*(h-1)*mass(k-4-j,j+4,1.L/(h-1));
        }
        same=4+(k-4.L)/h;
        cout<<k<<" "<<h<<" "<<same*h/k<<" "<<tied/sqrt(R(k)*h)*2*sqrt(acos(-1.L))<<'\n';
    }
    for(R u:{0.125L,0.5L,1.L,2.L,4.L}) {
        R v=exp(-u),z=0;
        for(int j=0;j<64;j++) {
            R next=v*u/(j+1);
            z+=v*next;
            v=next;
        }
        if(abs(z-exp(-2*u)*cyl_bessel_i(1.L,2*u))>1e-13L)
            throw logic_error("adjacent Poisson mass");
    }
}
