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
Q circle(Q x,Q z,Q f,int count){
    Q den=1-(sq(x)+sq(z)+sq(f)/count)/8;
    if(den<=0)return 3;
    return x/den;
}
// Modes 0,1,2 give the third class weight 0, 3/10, 1.
const Q n[]={2,Q(23,10),3}, norm[]={2,Q(209,100),3};
const Q slope[]={Q(139,1000),Q(951,1000),Q(2813,1000)};
const Q fixedTerm[]={Q(91,1000),Q(275,1000),Q(45,100)};
long leaves=0,tests=0;
bool discard(Q b,Q B,Q r,Q R,int mode,Q low,Q U,Q dl,Q dh){
    ++tests;
    if(2*b+low>1||2*dl>U)return true;
    const Q a=1-B-U,A=1-b-low,S=1-2*b*r-2*dl,T=B*R+dh,L=U-2*dl;
    const Q N=n[mode],m=norm[mode],u=root(U);
    if(S<=0)return true;
    Q x=sq(pos(1-(B*R+L)/a))/S;
    Q y=sq(pos(1-R-std::min(Q(L/b),root(std::min(Q(2*U),Q(2*sq(U)/b))))))/S;
    Q z=pos(r-root(R*std::min(U,Q(sq(U)/(2*b)))))/A;
    z=std::max(z,Q(b*sq(r)/(A*T)));
    Q gain=0;
    if(b>=Q(1,10)){
        Q k=pos(1-(B*R+L)/a)/S,j=pos(1-R-L/b)/S;
        Q p=k/a-sq(k),q=j/b-sq(j);
        if(p>=0&&q>=0){
            x+=2*L*sq(k);
            y=sq(j)*(S+2*L);
            gain=2*L*std::min({Q(p+q),Q(p+sq(j)),Q(q+sq(k))});
        }
    }
    if(x+z>2||y+z>2)return true;
    Q D=a*x+b*y+std::min(a,b)*gain+(1-U)*z+(N-2);
    Q err=12,f=0,g=0,cap=2-z;
    const int count=mode?5:4;
    for(int i=0;i<10;i++){
        Q C=2-gain*(1+(3*sq(std::min(x,y))+sq(z))/8)-circle(x,z,f,count)-circle(y,z,g,count);
        if(C<0)return true;
        Q M=C-C*C*C/250;
        Q upper=m*std::min(Q(S*M+2*T*cap),Q(M+2*T*pos(cap-M)));
        if(mode==0&&26*T>=S*C)
            upper=std::min(upper,Q((2-sq(cap)/32)*(S*C+2*T*cap)));
        Q H=root(upper);
        if(D>H+u*err)return true;
        Q h=pos(D-u*err),P=pos(N-H-u*err);
        if(h>N)return true;
        Q W=pos(sq(h)/m-pos(S-T)*M)/T;
        Q rem=(mode?10:8)-W-P/A;
        if(rem<0)return true;
        Q next=root((slope[mode]*((mode?3:2)-h)+fixedTerm[mode])*rem);
        if(next<err)err=next;
        if(D>H+u*err)return true;
        f=pos(P-B*(2-y-z))/A;
        g=pos(P-A*(2-x-z))/B;
        if(f+x+z>2||g+y+z>2)return true;
    }
    return false;
}
bool strip(Q b,Q B,Q r,Q R,int mode,Q l,Q h,Q v,Q w,int d){
    if(discard(b,B,r,R,mode,l,h,v,w))return true;
    if(!d)return false;
    if(h-l>3*(w-v)){
        Q k=(l+h)/2;
        return strip(b,B,r,R,mode,l,k,v,w,d-1)&&strip(b,B,r,R,mode,k,h,v,w,d-1);
    }
    Q k=(v+w)/2;
    return strip(b,B,r,R,mode,l,h,v,k,d-1)&&strip(b,B,r,R,mode,l,h,k,w,d-1);
}
void cover(Q b,Q B,Q r,Q R,int depth,int n){
    if(strip(b,B,r,R,n,Q(4,625),Q(1,100),0,Q(1,200),depth<18?0:depth<24?3:depth<30?6:10)){++leaves;return;}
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
int main(int argc,char**argv){
    Q U(1,100);
    assert(Q(5,4)/9<slope[0]);
    assert(Q(5,8)/9+Q(25,8)*U*(Q(1,2)+Q(2,81))+U/2<fixedTerm[0]);
    assert(Q(5,8)*(Q(1,9)+Q(6,10)+Q(81,100))<slope[1]);
    assert(Q(25,16)*U*(sq(Q(37,10))+2*sq(Q(13,10)))+3*U/4<fixedTerm[1]);
    assert(Q(5,8)*Q(9,2)<slope[2]);
    assert(Q(25,16)*U*(sq(Q(9,2))+8)+3*U/4<fixedTerm[2]);
    for(int mode:{0,1,2}){
        if(argc>1&&atoi(argv[1])!=mode)continue;
        leaves=tests=0;
        cover(Q(4,3125),Q(621,1250),0,1,0,mode);
        std::cout<<"mode "<<mode<<": "<<leaves<<" rectangles, "<<tests<<" GMP tests passed"<<std::endl;
    }
}
