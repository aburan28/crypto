/* Independent exhaustive search over all subspaces of (F2^2)^3. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>

static unsigned count, obstruct, need_sums;
static int bits(unsigned x) {
    int n=0;
    for (; x; x>>=1) n+=(int)(x&1);
    return n;
}
static int logsize(int size) {
    int n=0;
    while ((1<<n)<size) ++n;
    assert((1<<n)==size);
    return n;
}
static int optimum(uint64_t u, const uint64_t killed[8], int allow) {
    int best=8;
    for (int s=0; s<128; ++s) {
        if ((s & ~allow) || bits(s)>=best) continue;
        uint64_t rem=u;
        for (int t=1; t<=7; ++t) if (s & (1<<(t-1))) rem &= killed[t];
        if (rem==1) best=bits(s);
    }
    return best;
}
static void check(const int row[],int n) {
    int line[4]={0};
    uint64_t u=0, killed[8]={0};
    for (int i=0;i<(1<<n);++i) {
        int v=0;
        for (int j=0;j<n;++j) if (i&(1<<j)) v^=row[j];
        uint64_t mask=UINT64_C(1)<<v;
        assert(!(u & mask));
        u|=mask;
        for (int c=1;c<=3;++c) {
            int ok=1;
            for (int j=0;j<3;++j) {
                int p=(v>>(2*j))&3;
                if (p && p!=c) ok=0;
            }
            line[c]+=ok;
        }
        for (int t=1;t<8;++t) {
            int z=0;
            for (int j=0;j<3;++j) if (t&(1<<j)) z^=(v>>(2*j))&3;
            if (!z) killed[t]|=mask;
        }
    }
    int expected=(n+1)/2;
    for (int c=1;c<=3;++c) {
        int d=logsize(line[c]);
        if (d>expected) expected=d;
    }
    assert(optimum(u,killed,127)==expected);
    /* Removing all sums restricts the tests to coordinates. */
    if (optimum(u,killed,1|2|8)>expected) ++need_sums;
    if (expected>(n+1)/2) ++obstruct;
    ++count;
}
static void enumerate(void) {
    for (int piv=0;piv<64;++piv) {
        int freebits=0;
        for (int i=0;i<6;++i) if (piv&(1<<i))
            for (int j=i+1;j<6;++j) if (!(piv&(1<<j))) ++freebits;
        for (int u=0;u<(1<<freebits);++u) {
            int rows[6]={0}, r=0, k=0;
            for (int i=0;i<6;++i) if (piv&(1<<i)) {
                rows[r]=1<<i;
                for (int j=i+1;j<6;++j) if (!(piv&(1<<j))) {
                    if (u&(1<<k)) rows[r]|=1<<j;
                    ++k;
                }
                ++r;
            }
            check(rows,r);
        }
    }
}
int main(void) {
    enumerate();
    assert(count==2825 && obstruct>0 && need_sums>0);
    printf("%u spaces, %u need the line term, %u need sums\n",count,obstruct,need_sums);
    /* Project two independent columns by (3,5), then translate.
       Dropping the quotient tests both coordinates and changes the count. */
    const int q=23;
    int hist[23][23]={{0}}, simultaneous=0;
    for (int a=0;a<q;++a) for (int b=0;b<q;++b)
        for (int c=0;c<q;++c) for (int d=0;d<q;++d) {
            ++hist[(3*a+5*b+7)%q][(3*c+5*d+11)%q];
            simultaneous+=a==0 && b==0 && c==0 && d==0;
        }
    for (int i=0;i<q;++i) for (int j=0;j<q;++j) assert(hist[i][j]==q*q);
    assert(simultaneous==1 && simultaneous!=hist[0][0]);
    printf("rank two over F23, %d lifts per projected form, %d split zero map\n",
           hist[0][0],simultaneous);
    return 0;
}
