#include <assert.h>
#include <stdio.h>
#include <stdint.h>

typedef uint8_t Vec;
static Vec add(Vec a, Vec b) {
    unsigned out=0;
    for (int i=0; i<8; i+=2)
        out |= (((a>>i)+(b>>i))&3u)<<i;
    return out;
}
static Vec neg(Vec x) { return add(x,add(x,x)); }
static Vec sum(Vec a, Vec b, Vec c) { return add(add(a,b),c); }
static unsigned rot(unsigned t) {
    unsigned x=t&3u, y=(t>>2)&3u;
    return ((-y)&3u) | (((x-y)&3u)<<2);
}
static Vec frob(Vec x) { return rot(x) | (rot(x>>4)<<4); }
static Vec inertia(unsigned sign, Vec x) {
    Vec y=(x>>4)|(x<<4);
    return sign ? neg(y) : y;
}
static unsigned char cob[256][256];

static void local(unsigned s) {
    for (unsigned x=0;x<256;x++)
        for (unsigned y=0;y<256;y++) cob[x][y]=0;
    for (unsigned a=0;a<256;a++) {
        Vec u=add(frob(a),neg(a)), v=add(inertia(s,a),neg(a));
        assert(!cob[u][v]);
        cob[u][v]=1;
    }
    unsigned total=0;
    for (unsigned u=0;u<256;u++)
        for (unsigned v=0;v<256;v++) {
            int ok = !sum(u,frob(u),frob(frob(u))) && !add(v,inertia(s,v))
                 && add(u,frob(v))==add(v,inertia(s,u));
            assert(ok==cob[u][v]);
            total+=ok;
        }
    assert(total==256);
    printf("inertia sign %u, cocycles equal coboundaries %u\n",s,total);
}

int main(void) {
    local(0); local(1);
    unsigned checked=0,wrong=0;
    for (unsigned x=0;x<256;x++)
        for (unsigned y=0;y<256;y++) {
            if (add(x,x)!=add(y,y)) continue;
            for (unsigned z=0;z<256;z++) {
                if (add(x,x)!=add(z,z)) continue;
                Vec t=sum(x,y,z);
                assert(add(t,t)==add(x,x));
                for (unsigned mask=0;mask<8;mask++) {
                    unsigned a=mask&1, b=(mask>>1)&1, c=mask>>2;
                    Vec image=sum(inertia(a,x),inertia(b,y),inertia(c,z));
                    assert(image==inertia(a^b^c,t));
                    wrong+=image!=inertia(1^a^b^c,t);
                    ++checked;
                }
            }
        }
    assert(checked==524288 && wrong==491520);
    printf("triples with signs %u, changed sign failures %u\n",checked,wrong);
}
