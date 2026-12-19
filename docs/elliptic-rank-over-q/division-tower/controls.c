/* Independent finite controls, with no number-field computation. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
enum { P=23, P2=P*P, P3=P2*P };
static int powp(int n) {
    int x=1;
    while (n-- > 0) x*=P;
    return x;
}
static void layers(void) {
    /* First coordinate truncates Q_23/Z_23 at depth 3. Second coordinate
       is finite, admitted only at the given entry level. */
    static unsigned char top[P3*P2];
    int cases=0,late=0,extra=0;
    for (int t=0;t<=1;++t) for (int d=0;d<=2;++d)
    for (int entry=d;entry<=3;++entry) for (int shift=0;shift<=2;++shift) {
        int size=powp(d), previous=1, plateau=0;
        for (int n=1;n<=3;++n) {
            int h=powp(n), card=0, high=0;
            memset(top,0,sizeof(top));
            /* Change coordinates by y -> x + shift*y*(P3/size). */
            for (int y=0;y<size;++y) for (int x=0;x<P3;++x) {
                if (n<entry && y) continue;
                int z=(x+shift*y*(P3/size))%P3;
                if ((t? h*z : z)%P3) continue;
                ++card;
                int u=(h/P*x)%P3, v=(h/P*y)%size;
                int idx=u*size+v;
                if (!top[idx]) { top[idx]=1; ++high; }
            }
            assert(card==powp(t*n)*(n>=entry?size:1));
            assert(high>=powp(t));
            if (high>powp(t)) ++extra;
            if (n>entry) {
                assert(high==powp(t));
                assert(card==previous*powp(t));
            }
            if (card==previous*powp(t)) plateau=1;
            else if (plateau) ++late;
            previous=card;
            ++cases;
        }
    }
    assert(late && extra);
    printf("%d layer checks, %d strict upper bounds, %d jumps after plateau\n",
           cases,extra,late);
}
static void tate(void) {
    int checks=0,wrong=0;
    for (int n=2;n<=3;++n) for (int u=1;u<=P;u*=P) {
        int order=powp(n),a=P+1,accepted=0;
        for (int b=0;b<order;++b) {
            int x=0,y=0;
            /* Directly iterate c(U^(j+1))=c(U)+U c(U^j). */
            for (int j=0;j<a;++j) {
                x=(x+u*y)%order;
                y=(y+b)%order;
            }
            if (y!=b) continue;
            for (int d=0;d<order;++d) {
                ++checks;
                if ((x+a*u*d)%order) { ++wrong; continue; }
                assert((P*b)%order==0 && (2*a*u*d)%order==0);
                ++accepted;
            }
        }
        assert(accepted==P*u);
    }
    assert(wrong>0);
    printf("%d normalized Tate cases, %d false positives without horizontal relation\n",
           checks,wrong);
}
/* Synthetic torsion module of order 23^(n+1). The automorphism
   x -> (1+23^n)x fixes M_n, but moves a primitive of order 23^(n+1). */
static void shift(void) {
    for (int n=1;n<=3;++n) {
        int m=powp(n), order=m*P;
        for (int x=0;x<order;x+=P) assert(((int64_t)m*x)%order==0);
        int b=1;
        assert((int64_t)P*m*b%order==0);
        assert((m*b)%order!=0);
        assert((int64_t)m*(P*b)%order==0);
        /* The unshifted layer is missing the last factor of 23. */
        int small=powp(n-1);
        assert(small*P==m && (m/P)%small==0 && (m/P)%m!=0);
    }
    puts("3 missing-shift controls detected");
}
int main(void) {
    shift();
    layers();
    tate();
    return 0;
}
