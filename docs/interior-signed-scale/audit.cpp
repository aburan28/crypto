#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <algorithm>
#ifdef NDEBUG
#error assertions required
#endif
using Q=mpq_class;
Q ten(int n){
    Q x=1;
    while(n>0){x*=10;--n;}
    while(n<0){x/=10;++n;}
    return x;
}
Q sq(Q a){return a*a;}
// Compare loss and residual by rational contraction of the original table.
int label(int i,int j){
    int w=0;
    for(int k=0;k<3;k++) w=3*w+1+((j>>k)&1)-((i>>k)&1);
    return w;
}
void fixture(int seed){
    Q q[7][7],m[7],s[27],p[27],total=0,U=0;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        int a=((i+1)*(j+1)*17+seed*13)%53;
        if(i==j||a>seed%41)q[i][j]=a+1;
        if(i<4&&j<4)q[i][j]*=ten(1+seed%12);
        total+=q[i][j];
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        q[i][j]/=total;
        int w=label(i,j);
        m[i]+=q[i][j];s[w]+=q[i][j];
        if(i<4&&j<4)p[w]+=q[i][j];
        if(i>=4)U+=q[i][j];
    }
    Q a=0,b=0;
    for(int w=1;w<27;w+=3)if(s[w]>0){
        a+=sq(p[w])/s[w];
        b+=sq(s[w]-p[w])/s[w];
    }
    assert(a-sq(1-U)==b-sq(U));
    Q cap=0;
    for(int i=0;i<7;i++){
        Q row=0;
        for(int j=0;j<7;j++)if(q[i][j]!=0)
            row+=sq(q[i][j])/(m[i]*m[j]*s[label(i,j)]);
        cap=std::max(cap,row);
    }
    for(int i=0;i<7;i++){
        Q core=0,extra=0;
        for(int j=0;j<7;j++)if(q[i][j]!=0){
            int w=label(i,j);
            if((i<4)==(j<4)){
                core+=q[i][j]*p[w]/s[w];
                extra+=q[i][j]*(s[w]-p[w])/s[w];
            }else if(i<4)extra+=q[i][j];
            else core+=q[i][j];
        }
        assert(core+extra==m[i]);
        if(i<4)assert(sq(extra)<=sq(U)*m[i]*cap*(cap+1));
        else assert(extra<=U*m[i]*cap);
    }
}
int main(){
    for(int i=0;i<128;i++)fixture(i);
    Q u=5*ten(-7),anchor=(ten(-5)-u)/2;
    Q cut=19*ten(-5),base=89*ten(-11);
    assert(anchor>47*ten(-7) && (1-u)/2>Q(499,1000));
    assert(anchor*cut>base);
    for(Q a:{anchor,cut})assert(a*(4*ten(-4)-u-2*a)>base);
    assert(6*sq(u)<sq(125*ten(-8)));
    assert(4*125*ten(-8)<1 && 16*sq(125*ten(-8))<base);
    for(Q p:{Q(1,4),Q(3,4)})for(Q t:{Q(5,8),Q(1)})
        for(Q w:{Q(1,2),Q(1)}){
            Q n[]={p,p*sq(t),1-p,(1-p)*sq(t*w)};
            Q sum=n[0]+n[1]+n[2]+n[3];
            for(auto z:n)assert(z>Q(9,500)*sum && z<Q(13,20)*sum);
        }
    Q cap=sq(Q(21,32))+sq(Q(11,32));
    assert(sq(Q(13,64))>Q(3,40)*cap);
    assert(sq(Q(3,16))>Q(8,125)*cap);
    assert(sq(Q(5,64))>Q(11,1000)*cap);
    assert(sq(u/(1-u))<26*ten(-14));
    std::cout<<"128 exact signed identities, row losses and window bounds passed\n";
}
