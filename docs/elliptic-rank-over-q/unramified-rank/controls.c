/* Finite controls for the central lift and split Tate tests. */
#include <assert.h>
#include <stdio.h>

enum { P=23, SIZE=2*P*P };
typedef struct { int a, b, sign; } Element;
static int red(int x) { return (x%P+P)%P; }
static Element elt(int i) {
    return (Element){i%P,(i/P)%P,i>=P*P?-1:1};
}
static Element mul(Element x,Element y) {
    return (Element){red(x.a+x.sign*y.a),red(x.b+x.sign*y.b),x.sign*y.sign};
}
static Element inv(Element x) {
    return (Element){red(-x.sign*x.a),red(-x.sign*x.b),x.sign};
}
static Element lift(Element g,Element z) {
    Element t=mul(mul(g,z),inv(mul(z,g)));
    assert(t.sign==1);
    return (Element){red(12*t.a),red(12*t.b),g.sign};
}
static int same(Element x,Element y) {
    return x.a==y.a && x.b==y.b && x.sign==y.sign;
}
int main(void) {
    Element z={7,15,-1},bad={7,15,1};
    int corrupt=0,pairs=0;
    for (int i=0;i<SIZE;++i) {
        Element g=elt(i);
        if (g.sign==1) {
            assert(same(lift(g,z),g));
            corrupt+=!same(lift(g,bad),g);
        }
        for (int j=0;j<SIZE;++j) {
            Element h=elt(j);
            assert(same(lift(mul(g,h),z),mul(lift(g,z),lift(h,z))));
            ++pairs;
        }
    }
    assert(corrupt==P*P-1);
    printf("%d cocycle pairs, %d wrong-sign failures\n",pairs,corrupt);
    int cases=0,lost=0,wrong=0;
    for (int q=2;q<P;++q) {
        int f=1;
        for (int v=q; v!=1; v=red(v*q)) ++f;
        assert(22%f==0);
        /* Frobenius values (u,v) modulo changes (q-1,0)*t.
           u is on the roots-of-unity line. */
        for (int u=0;u<P;++u) for (int v=0;v<P;++v) {
            int finite=0;
            for (int t=0;t<P;++t)
                if (red(u+(q-1)*t)==0 && v==0) finite=1;
            int x=0,y=0;
            for (int j=0;j<f;++j) { x=red(q*x+u); y=red(y+v); }
            assert((y==0)==finite);
            if ((x==0)!=finite) ++wrong;
            if ((red(P*y)==0)!=finite) ++lost;
            ++cases;
        }
    }
    assert(lost==21*23*22 && wrong==lost);
    printf("%d local cases, %d lost at degree times 23, %d wrong-line failures\n",
           cases,lost,wrong);
    return 0;
}
