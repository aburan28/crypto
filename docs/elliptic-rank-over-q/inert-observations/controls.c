#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

/* Exact integer test. For each threshold, the active subproducts evaluate
   different Walsh characters on 64 equally weighted outside states. */
enum { k = 6, size = 1 << k };
struct entry { unsigned bits; uint64_t r; };
static int cmp(const void *p, const void *q) {
    uint64_t a=((const struct entry*)p)->r, b=((const struct entry*)q)->r;
    return (a>b)-(a<b);
}
static unsigned count(unsigned v) {
    unsigned c=0;
    for(; v; v &= v-1) ++c;
    return c;
}
static unsigned weight(unsigned m) {
    unsigned x=1;
    for(unsigned i=0;i<k;i++) x*=i<m ? 3 : 2;
    return x; /* 2^k times (3/2)^m */
}
int main(void) {
    unsigned p[k]={5,7,13,19,41,59};
    struct entry a[size];
    uint64_t total=1, mass=1, tilted=1;
    for(unsigned j=0;j<k;j++) {
        total*=p[j]; mass*=p[j]+1; tilted*=2*p[j]+3;
    }
    for(unsigned i=0;i<size;i++) {
        a[i]=(struct entry){i,1};
        for(unsigned j=0;j<k;j++) if(i&(1u<<j)) a[i].r*=p[j];
    }
    qsort(a,size,sizeof(*a),cmp);
    unsigned checks=0, broken=0, unequal=0;
    for(unsigned color=0;color<size;color++) {
        int cells[49][size]={{0}}, wrong[49][size]={{0}};
        unsigned n[49]={0};
        uint64_t m[49]={0}, evidence[49]={0}, sum=0, sumw=0;
        for(unsigned i=0;i<size;i++) {
            unsigned v=a[i].bits, j=count(v&color)*7+count(v&~color);
            uint64_t width=total/a[i].r-(i+1<size ? total/a[i+1].r : 0);
            n[j]++; m[j]+=total/a[i].r;
            for(unsigned t=0;t<size;t++) {
                cells[j][t]+=count(v&t)%2 ? -1 : 1;
                wrong[j][t]+=count((v&~3u)&t)%2 ? -1 : 1;
            }
            for(unsigned c=0;c<49;c++) if(n[c]) {
                unsigned sq=0, alt=0, gap=0;
                for(unsigned t=0;t<size;t++) {
                    int x=cells[c][t], y=wrong[c][t];
                    sq+=x*x; alt+=y*y; gap+=abs(x);
                }
                if(sq!=size*n[c]) return 1;
                broken+=alt!=sq;
                evidence[c]+=gap*width;
                checks++;
            }
            unequal+=i && width!=total/a[i].r;
        }
        for(unsigned c=0;c<49;c++) if(n[c]) {
            sum+=m[c]; sumw+=weight(c/7+c%7)*m[c];
            if((__uint128_t)evidence[c]*evidence[c] >
               (__uint128_t)4*size*size*total*m[c]) return 2;
        }
        if(sum!=mass || sumw!=tilted) return 3;
    }
    printf("colorings %u, active cell checks %u, unequal widths %u\n",size,checks,unequal);
    printf("omitting two character bits breaks %u checks\n",broken);
    return broken==0;
}
