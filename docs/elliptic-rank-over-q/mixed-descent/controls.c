/* Signed square classes at infinity, 2, 3, 19 for t=2. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>

static int sf(int a) {
    a = abs(a);
    if (!a) return 0;
    for (int i=2; i*i<=a; ++i) if (!(a%(i*i))) return 0;
    return 1;
}
static int leg(int a,int p) {
    a = (a%p+p)%p;
    if (!a) return 0;
    for (int x=1; x<p; ++x) if (x*x%p==a) return 1;
    return -1;
}
static int odd(int a,int p) {
    int v = (a%p==0);
    return 2*v+(leg(v?a/p:a,p)==1);
}
static int label(int a) {
    int v = (a%2==0);
    int r = (((v?a/2:a)%8+8)%8)/2;
    return (((a<0)*8+4*v+r)*4+odd(a,3))*4+odd(a,19);
}
static int act(int a,int c) {
    int x=abs(a), y=abs(c);
    while (y) { int r=x%y; x=y; y=r; }
    return (a/x)*(c/x);
}
/* Good odd ramified primes and the two division fields. */
static int score(int a,int *support) {
    int s=0;
    *support=0;
    a=abs(a);
    for (int p=2; a>1; ++p) {
        if (p*p>a) p=a;
        if (a%p) continue;
        a/=p;
        if (p==2 || p==3 || p==19) continue;
        s+=(leg(-2,p)-leg(57,p))/2;
        ++*support;
    }
    return s;
}
int main(void) {
    enum { H=2048, B=16384, K=256 };
    int c[K]={0}, seen[K]={0}, used=0, n=0, changed=0;
    for (int i=1; i<=B; ++i) if (sf(i))
        for (int e=-1; e<=1; e+=2) {
            int j=label(i*e);
            if (!c[j]) { c[j]=i*e; ++used; }
        }
    printf("represented %d classes\n",used); assert(used==K);
    for (int u=-H; u<=H; ++u) if (sf(u)) {
        int j=label(u), d=act(u,c[j]), w, r;
        assert(sf(d) && abs(d)<=H*B && act(d,c[j])==u);
        assert(d>0 && d%8==1 && leg(d,3)==1 && leg(d,19)==1);
        (void)score(c[j],&w);
        int s=score(d,&r), t=score(u,&r);
        assert(abs(s-t)<=w);
        if (s!=t) ++changed;
        /* 2 is a nonsquare at 19. Corrupt the local correction. */
        assert(leg(act(d,2),19)==-1);
        seen[j]=1;
        ++n;
    }
    int labels=0;
    for (int j=0; j<K; ++j) labels+=seen[j];
    assert(changed>0);
    printf("%d signed inputs, %d labels used, %d score changes, %d corruptions detected\n",
           n,labels,changed,n);
    return 0;
}
