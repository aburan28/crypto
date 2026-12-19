/* Enumerate the quartic tests, the odd-order lifting step and the
   mod-5 factorizations independently of Lean and PARI. */
#include <assert.h>
#include <stdio.h>
#include <stdint.h>

static int mod(int x, int p) { int r=x%p; return r<0?r+p:r; }
static int square(int x,int p) {
    for(int i=0;i<p;i++) if(mod(i*i-x,p)==0) return 1;
    return 0;
}
static int directions(int d,int a,int b,int m) {
    int found=0;
    for(int u=0;u<m;u++) for(int v=0;v<m;v++) {
        int p=m==4?2:7;
        if(u%p==0 && v%p==0) continue;
        int rhs=d*u*u*u*u+a*u*u*v*v+b*v*v*v*v;
        if(square(rhs,m)) found++;
    }
    return found;
}
static void local(void) {
    assert(!directions(-1,5,-1,7));
    assert(!directions(7,1,-1,4));
    assert(directions(-1,2,-1,7)>0);
    assert(directions(7,2,-1,4)>0);
    for(int d=1;d<7;d++) {
        int ok=0;
        for(int u=0;u<7;u++) for(int v=0;v<7;v++) if(u||v)
        for(int w=0;w<7;w++) {
            int t=d*u*u-v*v;
            if(mod(d*w*w-t*t,7)==0) ok=1;
        }
        assert(ok==square(d,7));
    }
    puts("local exclusions at 7 and 2, both coefficient changes detected");
}
static void factors(void) {
    /* f(X) has coefficients in ascending order. */
    int f[2][5]={{1,4,3,3,1},{3,2,2,0,1}};
    for(int i=0;i<2;i++) {
        for(int x=0;x<5;x++) {
            int v=0;
            for(int j=4;j>=0;j--) v=mod(x*v+f[i][j],5);
            assert(v);
        }
        for(int a=0;a<5;a++) for(int b=0;b<5;b++) {
            int v[5];
            for(int j=0;j<5;j++) v[j]=f[i][j];
            for(int j=4;j>=2;j--) {
                v[j-1]=mod(v[j-1]-a*v[j],5);
                v[j-2]=mod(v[j-2]-b*v[j],5);
            }
            assert(v[1]||v[0]);
        }
    }
    puts("two irreducible quartics, 10 residue and 50 quadratic divisions");
}
static void signs(void) {
    int tries=0,bad=0;
    for(int target=0;target<256;target++) {
        int sign=0,wrong=0,cubic=0;
        for(int j=0;j<8;j++) if(target&(1<<j)) {
            int bit=1<<j;
            for(int e=0;e<3;e++) {
                sign^=bit; cubic=(cubic+1+j%2)%3;
                if(e<2) wrong^=bit;
            }
        }
        assert(sign==target && cubic==0);
        if(wrong!=target) bad++;
        tries++;
    }
    assert(bad==255);
    printf("%d sign patterns, square loses %d, cube preserves all\n",tries,bad);
}
int main(void) { factors(); local(); signs(); return 0; }
