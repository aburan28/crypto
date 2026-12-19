// Independent binary64 interval enclosure. Each real operation takes
// one step outwards. An inconclusive box must pass both children.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cfenv>
#include <iostream>
#include <limits>
#include <cstring>
#include <cstdint>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif
// IEC 60559 binary64. Adjacent magnitudes have adjacent encodings.
static_assert(sizeof(double)==8&&sizeof(uint64_t)==8);
double up(double x){
    assert(isfinite(x));
    if(!x)return numeric_limits<double>::denorm_min();
    uint64_t k;
    memcpy(&k,&x,8);
    if(x<0)--k;else ++k;
    memcpy(&x,&k,8);
    return x;
}
double dn(double x){return -up(-x);}
struct I {
    double l,h;
    I(double x):l(x),h(x){}
    I(double x,double y):l(x),h(y){assert(l<=h);}
};
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
    if(a.l>=0&&b.l>=0)return {dn(a.l*b.l),up(a.h*b.h)};
    initializer_list<double> p={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
    return {dn(min(p)),up(max(p))};
}
I operator/(I a,I b){
    assert(b.l>0);
    return a*I(dn(1/b.h),up(1/b.l));
}
I sq(I a){return a*a;}
I pos(I a){return {max(0.,a.l),max(0.,a.h)};}
I root(I a){assert(a.h>=0);return up(sqrt(a.h));}
I low(I x){return x.l;}
I high(I x){return x.h;}
I lesser(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I circle(I x,I z,I f,int count){
    I den=1-(sq(x)+sq(z)+sq(f)/count)/8;
    if(den.h<=0)return 3;
    return low(x/den.h);
}
// Indexed by split interval, then by class ratio.
const int weight[]={0,50,120,400,1000};
const int scale[]={989,935,878,780,650};
const int rate[]={24380,25466,27240,48290,74761,18285,19100,20430,27410,56071,15238,15917,17025,22842,46726,13714,14325,15323,20558,42053};
const int offset[]={0,0,0,0,0,0,3916,21531,83522,74761,0,5405,20696,74753,70276,0,2937,16148,62642,56071};
long leaves;int part;
bool discard(double b,double B,double r,double R,int mode,double l,double u,double dl,double dh,int start,int end,int split,double sl,double sh){
    if((5*I(B)).h<l||(2*I(b)+l).l>1||2*dl>u)return true;
    const int ratio[]={3,8,20,50,100};
    if((100*I(l)-(400+2*ratio[part%5])*I(B)).l>0)return true;
    I a=low(1-I(B)-u),A=high(1-I(b)-l),S=high(1-2*I(b)*r-2*dl),T=high(I(B)*R+dh),L=high(I(u)-2*dl);
    I floor=low(pos(I(l)-2*dh)*start/16);
    L=high(L*end/16);
    S=high(S-2*floor);
    I w=I(weight[part%5])/1000,N=2+w,m=2+sq(w),discount=I(scale[part%5])/1000;
    if(S.h<=0)return true;
    I k=low(pos(1-(I(B)*R+L)/a)/S),j=low(pos(1-R*I(1)-L/b)/S);
    I x=low(sq(k)*S);
    I y=low(sq(pos(1-I(R)-lesser(L/b,root(lesser(2*u,2*sq(u)/b)))))/S);
    I z=max((pos(I(r)-root(R*lesser(u,sq(u)/(2*b))))/A).l,(b*sq(r)/(A*T)).l);
    I cap=high(2-z);
    if((4*sq(dl)-cap*T*lesser(sq(u),2*I(B)*u)).l>0)return true;
    if((y+z).l>2)return true;
    I F=L;
    I maxG=split==1?I(1):I(2);
    I minG=split==2?I(1):I(0);
    I match=high(lesser(u,(I(u)-2*dl+L)/2));
    if(part==3||part==4){
        if((x+z).l>2)return true;
        I price=root(A*B*pos(2-x-z))+I(B)*root(lesser(maxG,pos(2-y-z)));
        I walk=I(B)*root(10);
        match=high(lesser(match,sq(price+walk)));
        I maxContact=high(lesser(L,price*root(match)));
        if(floor.l>maxContact.h)return true;
        I loops=high(pos(2-circle(x,z,0,5)-circle(y,z,minG,5)));
        I least=low(pos(I(l)-2*dh-maxContact-2*walk*root(match)));
        if((sq(least)-S*I(B)*u*loops).l>0)return true;
    }
    for(int pass=0;pass<3;pass++){
        if((y+z).l>2)return true;
        I room=high(lesser(maxG,2-y-z));
        I e=root(room*lesser(match,sq(u)/(b*(2-B*room))));
        F=high(lesser(F,B*e));
        y=max(y.l,(sq(pos(1-I(R)-e))/S).l);
    }
    j=low(pos(1-I(R)-F/b)/S);
    I gain=0;

    I p=k/a-sq(k),q=j/b-sq(j);
    if(p.l>=0&&q.l>=0){
        x=low(sq(k)*(S+2*low(L-floor)));
        I free=low(pos(F-floor));
        y=low(sq(j)*(S+2*free));
        // Surplus as a function of the two contact masses.
        I v=lesser(k/a,j/b);
        I h0=lesser(p*L+q*F,lesser(sq(j)*L+q*F,lesser(p*L+sq(k)*F,p*F+sq(j)*(L-F)+sq(k)*F)));
        gain=low(pos(2*(h0+sq(k)*floor+sq(j)*lesser(F,floor)-(sq(k)+sq(j))*floor)));
        gain=max(gain.l,pos(2*(v*F-sq(k)*(L-floor)-sq(j)*free)).l);
    }
    I budget=high(2-(a*x+I(b)*y+lesser(a,b)*gain+(1-I(u))*z));
    if(budget.h<0)return true;
    I D=low(N-budget/discount);
    I err=1,f=0,g=minG;
    int count=5;
    for(int i=0;i<11;i++){
        if((x+f).l>cap.h||(y+g).l>cap.h)return true;
        I C=high(2-gain*(1+(3*sq(lesser(x,y))+sq(z))/8)-circle(x,z,f,count)-circle(y,z,g,count));
        if(C.h<0)return true;
        I M=high(C-C*C*C/250);
        I upper=m*lesser(S*M+2*T*cap,M+2*T*pos(cap-M));
        I normW=m+(I(1)/2+(m-2)/2)/2;
        if(mode==0)upper=lesser(upper,normW*(S*M+4*T*cap/3));
        if((mode>0)&&(26*T-S*C).l>=0)
            upper=lesser(upper,(m-sq(cap)/32)*(S*C+2*T*cap));
        if((mode==1)&&(17*T-S*C).l>=0)
            upper=lesser(upper,(m+I(3)/8-sq(cap)/32)*(S*C+4*T*cap/3));
        if((S*C-10*T).h<=0){
            I sigma=(mode==0)?I(1)/2+(m-2)/2:
                (mode==1)?I(3)/4:(mode==2?I(7)/8:I(1));
            I penalty=pos(m-sigma-sh)/14;
            if(mode>0)
                penalty=penalty+7*sq(pos(cap-I(4)/7))/192;
            I left=m-penalty;
            upper=lesser(upper,left*(S*C+2*T*cap));
            upper=lesser(upper,(left+sigma/4)*(S*C+8*T*cap/5));
            upper=lesser(upper,(left+sigma/2)*(S*C+4*T*cap/3));
        }
        if(mode==0){
            I splitCap=I(1)/2+(m-2)/2;
            upper=lesser(upper,(m+splitCap)*(S*M+T*cap));
            upper=lesser(upper,(m+splitCap-pos(m-splitCap-sh)/14)*(S*C+T*cap));
        }
        I H=root(upper);
        if(D.l>(H+err).h)return true;
        I h=low(pos(D-err)),P=low(discount*pos(N-H-err));
        I W=low(pos(sq(h)/m-pos(S-T)*M)/T);
        if(mode==0)W=max(W.l,(pos(3*sq(h)/normW-pos(3*S-2*T)*M)/(2*T)).l);
        if(mode==0)W=max(W.l,(pos(2*sq(h)/(2*normW-m)-pos(2*S-T)*M)/T).l);
        W=max(W.l,(8*sq(dl)/(T*lesser(sq(u),2*I(B)*u))).l);
        I rem=high(I(2*count)-sl-W-P/A-pos(1-B/A)*g);
        if(rem.h<0)return true;
        err=lesser(err,high((rate[part]*rem+offset[part])/1000000));
        if(D.l>(H+err).h)return true;
        f=low(pos(P-B*(cap-y))/A);
        g=max(minG.l,(pos(P-A*(cap-x))/B).l);
    }
    return false;
}
void cover(I box[],int depth,int mode,int lo=0,int hi=16){
    auto [b,B]=box[0];auto [r,R]=box[1];auto [l,u]=box[2];auto [i,j]=box[3];
    auto pass=[&](int s,int e){
        auto reject=[&](double lowSlack,double highSlack){
            auto tryCost=[&](int split){
                return discard(b,B,r,R,mode,l,u,i,j,s,e,split,lowSlack,highSlack);
            };
            return tryCost(0)||(b<.08&&tryCost(1)&&tryCost(2));
        };
        if(reject(0,10))return true;
        if(!reject(0,.25))return false;
        for(int k=1;k<=8;k++){
            if(reject(k*.25,10))return true;
            if(k==8||!reject(k*.25,(k+1)*.25))return false;
        }
        return false;
    };
    if(pass(lo,hi)){if(++leaves%500000==0)cerr<<leaves<<" "<<b<<" "<<r<<endl;return;}
    if(depth>=18&&lo+1<hi){
        int mid=(lo+hi)/2;
        if(pass(lo,mid))lo=mid;
        else if(pass(mid,hi))hi=mid;
        else if(depth>=25){
            cover(box,depth+1,mode,lo,mid);
            cover(box,depth+1,mode,mid,hi);
            return;
        }
    }
    double width[]={2*(B-b),R-r,.5*(u-l),1.2*(j-i)};
    int k=max_element(width,width+4)-width;
    I x=box[k];double mid=(x.l+x.h)/2;
    if(depth>85||mid<=x.l||mid>=x.h){
        cerr<<"unresolved "<<b<<" "<<r<<" "<<l<<" "<<i<<" "<<lo<<" "<<hi<<endl;exit(1);
    }
    box[k]={x.l,mid};cover(box,depth+1,mode,lo,hi);
    box[k]={mid,x.h};cover(box,depth+1,mode,lo,hi);
    box[k]=x;
}
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559);
    assert(fegetround()==FE_TONEAREST);
    I box[]={{dn(.008),up(.48)},{0,1},{dn(.04),up(.0484)},{0,up(.0242)}};
    for(part=0;part<20;part++){
        if(argc==2&&atoi(argv[1])!=part)continue;
        int mode=part/5;
        leaves=0;cover(box,0,mode);
        cout<<"case "<<part<<" passed "<<leaves<<" interval boxes"<<endl;
    }
}
