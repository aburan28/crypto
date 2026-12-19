// Directed fixed point, independent of the binary64 interval operators.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <array>
#include <cstdint>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using Z=__int128_t;
constexpr Z D=100000000;
constexpr Z sq(Z x){return x*x;}
Z up(Z a,Z b){assert(a>=0&&b>0);return (a+b-1)/b;}
Z pos(Z a){return max(Z(0),a);}
Z root(Z a){
    assert(a>=0);
    Z k=Z(sqrt(double(a*D)))+1;
    assert(k>=0&&k*k>=a*D);
    return k;
}
struct Price{int wt,v,tau,extra,split;};
const Price table[]={
{0,989,24380,0,500},
{50,935,25466,0,500},
{120,878,27240,0,500},
{400,780,48290,0,500},
{1000,650,74761,0,500},
{0,989,18285,0,750},
{50,935,19100,3916,750},
{120,878,20430,21531,750},
{400,780,27410,83522,750},
{1000,650,56071,74761,750},
{0,989,15238,0,875},
{50,935,15917,5405,875},
{120,878,17025,20696,875},
{400,780,22842,74753,875},
{1000,650,46726,70276,875},
{0,989,13714,0,1000},
{50,935,14325,2937,1000},
{120,878,15323,16148,1000},
{400,780,20558,62642,1000},
{1000,650,42053,56071,1000},
};
int part;
using Box=array<Z,8>;
bool reject(const Box& box,int low,int high,int branch,Z sl,Z sh){
    auto [l,h,v,w,u,U,i,j]=box;
    if(u>5*h||2*l+u>D||2*i>U)return true;
    const int ratio[]={3,8,20,50,100};
    if(100*u>(400+2*ratio[part%5])*h)return true;
    Z floor=pos(u-2*j)*low/16,L=up((U-2*i)*high,16);
    Z S=D-2*(l*v/D+i+floor),T=up(h*w,D)+j;
    if(S<=0||floor>L)return true;
    Z a=D-h-U,A=D-l-u;
    Z k=pos(D-up(h*w+L*D,a))*D/S;
    Z x=k*k*S/sq(D);
    Z z=max(pos(v-root(up(w*min(U,up(U*U,2*l)),D)))*D/A,l*v*v/(T*A));
    Z cap=2*D-z;
    Z prod=min(U*U,2*h*U);
    if(4*i*i*D*D>cap*T*prod)return true;
    Z y=sq(pos(D-w-min({root(2*U),root(up(2*U*U,l)),up(L*D,l)})))/S;
    Z F=L;
    for(int n=0;n<4;n++){
        if(y>cap)return true;
        Z G=min(cap-y,branch==1?D:2*D);
        Z P=min(up(U-2*i+L,2),up(U*U*D*D,l*(2*D*D-h*G)));
        Z E=root(up(G*P,D));
        F=min(F,up(h*E,D));
        y=max(y,sq(pos(D-w-E))/S);
    }
    Z t=pos(D-w-up(F*D,l))*D/S;
    Z p=k*D/a-up(k*k,D),q=t*D/l-up(t*t,D),gain=0;
    if(p>=0&&q>=0){
        Z B=pos(F-floor);
        x=k*k*(S+2*(L-floor))/sq(D);
        y=t*t*(S+2*B)/sq(D);
        Z kk=k*k/D,tt=t*t/D;
        Z H=min({p*L+q*F,tt*L+q*F,p*L+kk*F,p*F+tt*(L-F)+kk*F});
        Z one=H-up(t*t,D)*pos(floor-F);
        Z two=min(k*D/a,t*D/l)*F-up(k*k,D)*(L-floor)-up(t*t,D)*B;
        gain=2*pos(max(one,two))/D;
    }
    auto [wt,vv,tau,extra,sp]=table[part];
    Z N=2*D+wt*D/1000,m=2*D+sq(wt)*D/1000000;
    Z budget=2*D-(a*x+l*y+min(a,l)*gain+(D-U)*z)/D;
    if(budget<0)return true;
    Z d=N-up(1000*budget,vv);
    Z charge=D,f=0,g=branch==2?D:0;
    Z rows=5;
    auto circ=[&](Z X,Z R){
        Z den=rows*(8*D*D-X*X-z*z)-R*R;
        return den<=0?3*D:8*rows*D*D*X/den;
    };
    for(int n=0;n<13;n++){
        if(x+f>cap||y+g>cap)return true;
        Z c=2*D-gain-gain*(3*sq(min(x,y))+z*z)/(8*D*D)-circ(x,f)-circ(y,g);
        if(c<0)return true;
        Z M=c-c*c*c/(260*D*D);
        Z lhs=m*min(S*M+2*T*cap,D*M+2*T*pos(cap-M));
        Z tilted=m+D/4+(m-2*D)/4;
        bool small=sp<=500;
        if(small)lhs=min(lhs,tilted*(S*M+up(4*T*cap,3)));
        if(small)lhs=min(lhs,(2*tilted-m)*(S*M+T*cap));
        if(!small&&26*T*D>=S*c)
            lhs=min(lhs,(m-cap*cap/(32*D))*(S*c+2*T*cap));
        if(sp==750&&17*T*D>=S*c)
            lhs=min(lhs,(m+3*D/8-cap*cap/(32*D))*(S*c+up(4*T*cap,3)));
        Z norm=m,split=sp*D/1000+(small?(m-2*D)/2:0);
        Z loss=pos(m-split-sh)/14;
        if(!small){
            Z z0=pos(cap-up(4*D,7));
            loss+=7*z0*z0/(192*D);
        }
        if(small)lhs=min(lhs,(m+split-loss)*(S*c+T*cap));
        if(S*c<=10*T*D){
           lhs=min(lhs,(norm-loss)*(S*c+2*T*cap));
           lhs=min(lhs,(norm+split/2-loss)*(S*c+up(4*T*cap,3)));
           lhs=min(lhs,(norm+split/4-loss)*(S*c+up(8*T*cap,5)));
        }
        Z hi=min(N,root(up(lhs,D*D))),lo=pos(d-charge);
        if(lo>hi)return true;
        Z need=vv*pos(N-hi-charge)/1000;
        f=max(f,pos(D*need-h*(cap-y))/A);
        g=max(g,pos(D*need-A*(cap-x))/h);
        Z used=pos(lo*lo*D/m-pos(S-T)*M)/T;
        if(small)used=max(used,pos(2*lo*lo*D/(2*tilted-m)-pos(2*S-T)*M)/T);
        if(small)used=max(used,pos(3*lo*lo*D/tilted-pos(3*S-2*T)*M)/(2*T));
        used=max(used,8*i*i*D*D/(T*prod));
        Z rem=2*rows*D-sl-used-need*D/A-pos(A-h)*g/A;
        if(rem<0)return true;
        charge=min(charge,up(tau*rem+extra*D,1000000));
        if(d>hi+charge)return true;
    }
    return false;
}

bool test(const Box& box,int l,int h){
    auto close=[&](Z sl,Z sh){
        if(reject(box,l,h,0,sl,sh))return true;
        return box[0]<D/10&&reject(box,l,h,1,sl,sh)&&reject(box,l,h,2,sl,sh);
    };
    if(close(0,10*D))return true;
    if(!close(0,D/4))return false;
    if(close(D/4,10*D))return true;
    for(int k=1;k<=8;k++)
        if(!close(k*D/4,k==8?10*D:(k+1)*D/4))return false;
    return true;
}
long leaves;
void visit(Box box,int lo,int hi,int depth){
    if(test(box,lo,hi)){if(++leaves%2000000==0)cerr<<leaves<<" "<<double(box[0])/D<<" "<<double(box[2])/D<<endl;return;}
    if(depth>=17&&hi-lo>1){
        int k=(lo+hi)/2;
        if(test(box,lo,k))lo=k;
        else if(test(box,k,hi))hi=k;
        else if(depth>=24){
            visit(box,lo,k,depth+1);visit(box,k,hi,depth+1);return;
        }
    }
    int weights[]={20,12,3,9};
    int axis=0;Z widest=0;
    for(int i=0;i<4;i++){
        Z span=weights[i]*(box[2*i+1]-box[2*i]);
        if(span>widest)widest=span,axis=2*i;
    }
    Z mid=(box[axis]+box[axis+1])/2;
    if(mid==box[axis]||depth>100){
        for(auto x:box)cerr<<double(x)/D<<" ";
        cerr<<lo<<" "<<hi<<endl;exit(1);
    }
    Box right=box;right[axis]=mid;box[axis+1]=mid;
    visit(right,lo,hi,depth+1);visit(box,lo,hi,depth+1);
}
int main(int argc,char**argv){
    for(part=0;part<20;part++){
        if(argc==2&&atoi(argv[1])!=part)continue;
        leaves=0;
        Z cuts[]={8*D/1000,D/5,2*D/5,9600*D/20000};
        for(int a=2;a>=0;a--)
            visit({cuts[a],cuts[a+1],0,D,400*D/10000,484*D/10000,0,484*D/20000},0,16,0);
        cout<<"case "<<part<<" passed "<<leaves<<" fixed-point boxes"<<endl;
    }
}
