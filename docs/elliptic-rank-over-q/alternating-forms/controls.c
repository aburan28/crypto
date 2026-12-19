#include <assert.h>
#include <stdio.h>

/* Rows and vectors are packed with coordinate zero in the low bit. */
static unsigned nullity(const unsigned *rows, unsigned n) {
    unsigned basis[8]={0}, rank=0;
    for (unsigned i=0; i<n; ++i) {
        unsigned x=rows[i];
        while (x) {
            unsigned k=__builtin_ctz(x);
            if (!basis[k]) {basis[k]=x; ++rank; break;}
            x^=basis[k];
        }
    }
    return n-rank;
}

int main(void) {
    for (unsigned n=0; n<=6; ++n) {
        unsigned checks=0, corner=0, transpose=0;
        unsigned edges=n*(n+1)/2-n;
        for (unsigned mask=0; mask<(1u<<edges); ++mask) {
            unsigned rows[8]={0}, k=0;
            for (unsigned i=0;i<n;++i)
                for (unsigned j=0;j<i;++j,++k)
                    if ((mask>>k)&1u) {
                        rows[i]|=1u<<j;
                        rows[j]|=1u<<i;
                    }
            unsigned d=nullity(rows,n), up=0;
            unsigned rad[64], count=0;
            for (unsigned x=0;x<(1u<<n);++x) {
                unsigned nz=0;
                for (unsigned i=0;i<n;++i) nz|=__builtin_parity(rows[i]&x);
                if (!nz) rad[count++]=x;
            }
            assert(count==(1u<<d));
            for (unsigned v=0; v<(1u<<n); ++v) {
                unsigned ok=1, b[8]={0};
                for (unsigned i=0;i<count;++i) ok &= !__builtin_parity(rad[i]&v);
                for (unsigned i=0;i<n;++i) b[i]=rows[i]|(((v>>i)&1u)<<n);
                b[n]=v;
                assert(ok || d>0);
                unsigned want=ok?d+1:d-1;
                assert(nullity(b,n+1)==want);
                ++checks; up+=ok;
                b[n]=v|(1u<<n);
                corner+=nullity(b,n+1)!=want;
                b[n]=0;
                transpose+=nullity(b,n+1)!=want;
            }
            assert((up<<d)==(1u<<n));
        }
        assert(corner && (n==0 || transpose));
        printf("size %u extensions %u wrong corner %u missing transpose %u\n",
               n+1,checks,corner,transpose);
    }
}
