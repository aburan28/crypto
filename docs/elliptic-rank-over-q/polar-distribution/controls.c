#include <stdio.h>
#include <stdlib.h>

/* Vector layout low to high: 1, V, V, 1. */
typedef struct { unsigned i,j,u,a,A,b,B,h; } Row;
static unsigned pair(unsigned x, unsigned y) {
    return ((x & (y>>1)) ^ ((x>>1) & y)) & 1;
}
static unsigned act(Row g, unsigned x) {
    return (x&1 ? g.i : 0) ^ (x&2 ? g.j : 0);
}
static unsigned apply(Row g, unsigned z) {
    unsigned c=z>>5, r=act(g,(z>>1)&3), s=act(g,(z>>3)&3);
    unsigned top=(z&1)^pair(g.a,r)^pair(g.A,s)^(c*g.h);
    return top | ((r^(g.u*s)^(c*g.B))<<1) | ((s^(c*g.b))<<3) | (c<<5);
}
static unsigned solve(Row g, unsigned a) {
    for(unsigned x=0;x<4;++x) if((act(g,x)^x)==a) return x;
    abort();
}
static unsigned theta(Row g) {
    for(unsigned z=32;z<64;z+=2) {
        unsigned t=apply(g,z)^z;
        if(t<2) return t;
    }
    abort();
}
static Row unpack(unsigned n) {
    return (Row){2,3,n&1,(n>>1)&3,(n>>3)&3,(n>>5)&3,(n>>7)&3,n>>9};
}
int main(void) {
    unsigned tests=0, controls=0, jumps=0, changes=0, wrong=0;
    for(unsigned n=0;n<1024;++n) for(unsigned i=2;i<=3;++i) {
        Row g=unpack(n);
        g.i=i;g.j=(i==2 ? 3 : 1);
        unsigned x=solve(g,g.a), y=solve(g,g.b);
        unsigned X=solve(g,g.A^(g.u*x));
        unsigned h=theta(g);
        if(h!=(g.h^pair(x,g.B)^pair(X,g.b))) return 1;
        ++tests;
        controls+=h!=(g.h^pair(x,g.B)^pair(solve(g,g.A),g.b));
        for(unsigned j=0;j<32;++j) {
            unsigned p=j&3,q=(j>>2)&3,c=j>>4;
            Row tau={1,2,1,0,p,0,q,c};
            unsigned delta=2;
            for(unsigned z=32;z<64;z+=2) {
                unsigned d=apply(tau,apply(g,z))^z;
                if(d<2) {delta=d^h;break;}
            }
            unsigned pred=c^pair(p,y)^pair(x,q^y);
            if(delta!=pred) return 2;
            ++jumps;
            changes+=delta;
            wrong+=delta!=(c^pair(p,y)^pair(x,q));
        }
    }
    printf("inert matrices %u, missing correction failures %u\n",tests,controls);
    printf("inertia products %u, changed %u, omitted pairing failures %u\n",jumps,changes,wrong);
    return !(tests==2048 && controls && jumps==65536 && changes==32768 && wrong);
}
