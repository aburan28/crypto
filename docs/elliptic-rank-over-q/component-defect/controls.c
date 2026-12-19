/* Independent finite checks of adjacent descent and correlated local tests. */
#include <assert.h>
#include <stdio.h>
#include <string.h>
enum { P=23, M=P*P };

static void norm(void) {
    int cases=0;
    for(int i=0;i<P;++i) for(int j=0;j<P;++j)
    for(int k=0;k<P;++k) for(int l=0;l<P;++l) {
        for(int basis=0;basis<2;++basis) {
            int x=1-basis,y=basis,s=0,t=0;
            for(int a=0;a<P;++a) {
                s=(s+x)%M;
                t=(t+y)%M;
                int u=(x+P*(i*x+j*y))%M;
                int v=(y+P*(k*x+l*y))%M;
                x=u; y=v;
            }
            assert(x==1-basis && y==basis);
            assert(s==P*x && t==P*y);
            ++cases;
        }
    }
    /* For p=2 and f(x)=3x mod 4, f^2 fixes x, but the norm differs. */
    assert(3*3%4==1 && (1+3)%4!=2);
    printf("%d matrix columns, even-prime control detected\n",cases);
}

static int countImage(int n,int j,int second,int *order) {
    int m=n==1?P:M, mul=n==1?1:P;
    unsigned char seen[P][P]={0};
    int count=0;
    *order=0;
    /* At j=1 multiply classes by 23 in the next denominator.
       Both component targets have exponent 23. */
    for(int x=0;x<m;++x) for(int y=0;y<m;++y) {
        if(!j && ((x+y)%P || (2*x+second*y)%P)) continue;
        ++*order;
        int a=((x*mul)%m)/(m/P);
        int b=((y*mul)%m)/(m/P);
        if(!seen[a][b]) { seen[a][b]=1; ++count; }
    }
    return count;
}
static void joint(void) {
    int c1,c2,all;
    assert(countImage(1,0,2,&c1)==P);
    assert(countImage(2,0,2,&c2)==P);
    assert(c1==P && c2==P*P*P && c2/c1==P*P);
    assert(countImage(2,1,2,&all)==P*P && all==M*M);
    assert(countImage(2,0,3,&c2)==1 && c2==M);
    printf("dependent tests cost one direction, changed row costs two\n");
}
static void example(void) {
    const int t[]={1,8},v[]={9,1};
    int rankloss=0, corrupt=0;
    for(int n=1;n<=2;++n) {
        int m=n==1?P:M;
        /* Exercise all possible second digits of the unit-normalized slope. */
        for(int h=0;h<(n==1?1:P);++h) {
            int all=0,filtered=0,changed=0;
            for(int y=0;y<m;++y) for(int x=0;x<m;++x) {
                if ((t[0]*x+(t[1]+h*P)*y)%m) continue;
                ++all;
                if((v[0]*x+v[1]*y)%P!=0 && n==1) ++rankloss;
                if(!((v[0]*x+v[1]*y)%P)) ++filtered;
                if(!((3*x+y)%P)) ++changed;
            }
            assert(all==m && filtered==m/P && changed==all);
            ++corrupt;
        }
    }
    assert(rankloss==P-1);
    printf("%d slope cases, %d nonzero level-one classes rejected, corrupt row detected\n",
           corrupt,rankloss);
}
int main(void) { norm(); joint(); example(); return 0; }
