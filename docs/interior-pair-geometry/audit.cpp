// Rational branch cover. All square roots are bounded by integer arithmetic.
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <algorithm>
#include <cstdlib>
#ifdef NDEBUG
#error assertions required
#endif
using Q=mpq_class;
Q sq(Q a){return a*a;}
Q pos(Q a){return a>0?a:Q(0);}
Q root(Q a){
    assert(a>=0);
    const long scale=10000000;
    mpz_class n=a.get_num()*scale*scale/a.get_den();
    mpz_sqrt(n.get_mpz_t(),n.get_mpz_t());
    Q v=Q(n+1)/scale;
    assert(sq(v)>a);
    return v;
}
Q circle(Q x,Q z,Q f){
    Q den=1-(sq(x)+sq(z)+sq(f)/5)/8;
    if(den<=0)return 3;
    return x/den;
}
const Q U(81,62500),u(9,250);
long leaves=0;
bool discard(Q b,Q B,Q r,Q R,int n){
    const Q a=1-B-U,A=1-b,S=1-2*b*r,T=B*R+U/2;
    if(S<=0)return true;
    Q x=sq(pos(1-(B*R+U)/a))/S;
    Q y=sq(pos(1-R-std::min(Q(3,50),Q(U/b))))/S;
    Q z=sq(r)/((r+U/(2*b))*A);
    if(x+z>2||y+z>2)return true;
    Q D=a*x+b*y+(1-U)*z+(n-2);
    Q err=n==2?3:25,f=0,g=0;
    const Q E=n==2?Q(1,2):Q(36), J=n==2?Q(9,20):Q(93,5);
    for(int i=0;i<8;i++){
        Q C=2-circle(x,z,f)-circle(y,z,g);
        if(C<0)return true;
        Q M=C-C*C*C/250;
        Q H=root(n*(S*M+2*T*(2-z)));
        if(D>H+u*err)return true;
        Q h=pos(D-u*err),P=pos(n-H-u*err);
        if(h>n)return true;
        Q W=pos(sq(h)/n-pos(S-T)*M)/T;
        Q rem=(n==2?8:10)-W-P/A;
        if(rem<0)return true;
        Q next=root(E*(n-h))+root(J*rem);
        if(next<err)err=next;
        if(D>H+u*err)return true;
        f=pos(P-B*(2-y-z))/A;
        g=pos(P-A*(2-x-z))/B;
        if(f+x+z>2||g+y+z>2)return true;
    }
    return false;
}
void cover(Q b,Q B,Q r,Q R,int depth,int n){
    if(discard(b,B,r,R,n)){++leaves;return;}
    if(depth>=48){std::cerr<<"unresolved "<<b.get_d()<<" "<<r.get_d()<<std::endl;std::exit(1);}
    if(2*(B-b)>R-r){
        Q mid=(b+B)/2;
        cover(b,mid,r,R,depth+1,n);
        cover(mid,B,r,R,depth+1,n);
    }else{
        Q mid=(r+R)/2;
        cover(b,B,r,mid,depth+1,n);
        cover(b,B,mid,R,depth+1,n);
    }
}
int main(){
    Q L(1,400), X=sq(1-2*L);
    assert(sq(Q(2,25))>2*L*Q(27,25));
    assert(sq(Q(27,10))>6*(2-X+Q(1,20)*Q(27,10)));
    assert(sq(Q(47,10))>Q(129,25)*Q(17,4));
    assert(sq(1+X-Q(37,100))>3*(2-circle(X,0,0)));
    assert(sq(u)==U && L-U>Q(3,2500));
    assert(sq(Q(3,50))*Q(3,2500)>2*sq(U));
    assert(sq(Q(3,50))>2*U*Q(53,50));
    assert(Q(3,8)+Q(3,50)+4*U<Q(9,20));
    assert(Q(103,50)*9<Q(93,5));
    for(int n:{2,3}){
        leaves=0;
        cover(Q(3,2500),Q(1,2),0,1,0,n);
        std::cout<<n<<" classes: "<<leaves<<" GMP rectangles passed"<<std::endl;
    }
}
