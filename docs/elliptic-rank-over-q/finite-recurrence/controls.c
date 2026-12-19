#include <stdio.h>

static unsigned parity(unsigned x) {
    unsigned b=0;
    for(;x;x&=x-1) b^=1;
    return b;
}

static unsigned returnCount(unsigned n, unsigned line, unsigned quad, int cubic) {
    unsigned result=0;
    for (unsigned v=1;v<(1u<<n);v++) {
        if (parity(line&v)) continue;
        unsigned monomials=v, bit=n;
        for(unsigned i=0;i<n;i++) for(unsigned j=i+1;j<n;j++,bit++)
            if((v>>i)&(v>>j)&1u) monomials|=1u<<bit;
        unsigned value=parity(quad&monomials);
        if(cubic && (v&7)==7) value^=1;
        result+=!value;
    }
    return result;
}

int main(void) {
    for(unsigned n=3;n<=4;n++) {
        unsigned missing=0, changed=0, total=0;
        for(unsigned line=0;line<(1u<<n);line++)
        for(unsigned quad=0;quad<(1u<<(n*(n+1)/2));quad++) {
            total++;
            missing+=returnCount(n,line,quad,0)==0;
            changed+=returnCount(n,line,quad,1)==0;
        }
        printf("directions %u tests %u no return %u with cubic term %u\n",
               n,total,missing,changed);
        if(n==3 ? !missing : (missing || !changed)) return 1;
    }
    unsigned steps=0, errors=0;
    for(unsigned x=1;x<64;x++) for(unsigned pivot=1;pivot<64;pivot<<=1)
    if(pivot&x) for(unsigned y=0;y<64;y++) {
        unsigned z=y^((y&pivot)?x:0);
        if(z&pivot) return 2;
        if(!z && y && y!=x) return 3;
        errors+=((y&~pivot)==0 && y && y!=x);
        steps++;
    }
    printf("pivot tests %u, false returns under deletion alone %u\n",steps,errors);
    return errors==0;
}
