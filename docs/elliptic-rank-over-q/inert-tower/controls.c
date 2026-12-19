#include <stdio.h>
#include <stdlib.h>

static unsigned parity(unsigned x) {
    unsigned r = 0;
    for (; x; x &= x-1) r ^= 1;
    return r;
}

/* All alternating forms on F_2^5, norm the low two coordinates. */
static int lifts(void) {
    unsigned valid=0, checked=0, dropped=0, empty=0;
    for (unsigned mask=0; mask<1024; ++mask) {
        unsigned rows[5]={0}, lin[32]={0}, bit=0;
        for(unsigned i=0;i<5;i++) for(unsigned j=i+1;j<5;j++,bit++)
            if(mask & (1u<<bit)) {
                rows[i]|=1u<<j;
                rows[j]|=1u<<i;
            }
        for(unsigned x=0;x<32;x++) for(unsigned i=0;i<5;i++)
            if(x & (1u<<i)) lin[x]^=rows[i];
        unsigned answers=0, bad=0;
        for(unsigned x=1;x<32;x+=4) for(unsigned y=2;y<32;y+=4) {
            unsigned z=1u<<parity(lin[x]&y);
            bad|=z;
            if(((lin[x]|lin[y]) & 28)==0) {answers|=z;checked++;}
        }
        if(answers==3) return 1;
        if(!answers) {empty++; continue;}
        valid++;
        dropped+=bad==3;
    }
    printf("norm fibers: %u soluble, %u empty, %u checked pairs, %u ambiguous without orthogonality\n",
           valid,empty,checked,dropped);
    return !empty || !valid || !dropped;
}

/* Bits index the regular basis of a multiquadratic group algebra. */
static unsigned delta(unsigned x,unsigned axis,unsigned n) {
    unsigned y=x;
    for(unsigned i=0;i<n;i++) if(x & (1u<<i)) y^=1u<<(i^axis);
    return y;
}
static int traces(void) {
    unsigned checked=0, omitted=0;
    for(unsigned k=1;k<=4;k++) {
        unsigned n=1u<<k, full=(1u<<n)-1;
        for(unsigned x=0;x<=full;x++) {
            unsigned y=x;
            for(unsigned j=1;j<n;j*=2) {
                if(j==n/2) omitted+=y!=full*parity(x);
                y=delta(y,j,n);
            }
            if(y!=full*parity(x)) return 1;
            if(delta(x,0,n)) return 2;
            checked++;
        }
    }
    printf("trace vectors %u, mismatches after dropping last direction %u\n",checked,omitted);
    return !omitted;
}

static int ranks(void) {
    for(unsigned n=2;n<=6;n++) {
        unsigned total=1u<<(n*(n-1)/2), count[7]={0};
        for(unsigned mask=0;mask<total;mask++) {
            unsigned rows[6]={0},bit=0,r=0;
            for(unsigned i=0;i<n;i++) for(unsigned j=i+1;j<n;j++,bit++)
                if(mask & (1u<<bit)) {rows[i]|=1u<<j;rows[j]|=1u<<i;}
            for(unsigned j=0;j<n;j++) {
                unsigned i=r;
                while(i<n && !(rows[i] & (1u<<j))) i++;
                if(i==n) continue;
                unsigned z=rows[i]; rows[i]=rows[r]; rows[r]=z;
                for(i=r+1;i<n;i++) if(rows[i] & (1u<<j)) rows[i]^=z;
                r++;
            }
            if(r%2) return 1;
            count[n-r]++;
        }
        if(count[n]!=1) return 2;
        printf("dimension %u nullities",n);
        for(unsigned j=0;j<=n;j++) printf(" %u",count[j]);
        puts("");
    }
    return 0;
}
int main(void) {return lifts() || traces() || ranks();}
