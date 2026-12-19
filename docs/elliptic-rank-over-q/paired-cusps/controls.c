/* Independent finite controls. No global Galois class is assumed computed. */
#include <assert.h>
#include <stdio.h>

static int square(int a,int p) {
    for(int i=0;i<=p/2;i++) if(i*i%p==a%p) return 1;
    return 0;
}
static int kernel(int a[2][2]) {
    int n=0;
    for(int x=0;x<2;x++) for(int y=0;y<2;y++)
        if(!((a[0][0]*x+a[0][1]*y)%2) &&
           !((a[1][0]*x+a[1][1]*y)%2)) n++;
    return n;
}
static void paired(void) {
    int p[2]={1549,5653},q[2]={2833,6121},m[2][2],r[2][2];
    for(int i=0;i<2;i++) for(int j=0;j<2;j++) {
        m[i][j]=!square(q[j],p[i]);
        r[j][i]=!square(p[i],q[j]);
        assert(m[i][j]==(i==j) && m[i][j]==r[j][i]);
    }
    assert(kernel(m)==1 && kernel(r)==1);
    m[1][1]=r[1][1]=0;
    assert(kernel(m)==2 && kernel(r)==2);
    puts("two residue matrices, changing one reciprocal pair doubles both kernels");
}
static int det(int a,int b) {return ((a%3)*(b/3)-(a/3)*(b%3)+6)%3;}
static int on_line(int a,int b) {
    for(int k=0;k<3;k++)
        if((k*(a%3))%3==b%3 && (k*(a/3))%3==b/3) return 1;
    return 0;
}
static void cup(void) {
    int ok=0,wrong=0,off=0;
    for(int a=1;a<9;a++) for(int b=0;b<9;b++) {
        int e=(det(a,b)-det(b,a)+3)%3;
        int bad=(det(a,b)+det(b,a))%3;
        assert((e==0)==on_line(a,b));
        ok+=e==0;
        wrong+=(bad==0 && e!=0);
        for(int j=0;j<9;j++) for(int k=0;k<9;k++)
            if(e && (e+det(j,k)-det(k,j)+6)%3==0) off++;
    }
    assert(ok==24 && wrong==48 && off>0);
    assert(!on_line(0,1) && det(0,1)==0);
    printf("%d collinear cases, %d sign errors, %d cancellations from a second place\n",
           ok,wrong,off);
}
static void extra(void) {
    /* Four active primes and two independent extra linear tests.
       Also drop a test or duplicate a column of the localization map. */
    int kept=0,relaxed=0;
    unsigned char seen[81]={0};
    int distinct=0;
    for(int a=0;a<3;a++) for(int b=0;b<3;b++)
    for(int c=0;c<3;c++) for(int d=0;d<3;d++) {
        int bad1=(a+2*b+c)%3, bad2=(b+2*c+d)%3;
        kept+=!bad1 && !bad2;
        relaxed+=!bad1;
        int code=(a+b)%3 + 9*c + 27*d;
        if(!seen[code]) { distinct++; seen[code]=1; }
    }
    assert(kept==9 && relaxed==27 && distinct==27);
    printf("extra tests leave %d/81, one test leaves %d, duplicated inertia gives %d images\n",
           kept,relaxed,distinct);
}
int main(void) { paired(); cup(); extra(); return 0; }
