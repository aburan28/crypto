#include <mpfr.h>
#include <assert.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>

enum { N = 40000, D = 769 };
static int factor[N+1], chi[N+1];
static long a[N+1];

static void characters(int p) {
    // p odd prime. Fill with -1 before marking the nonzero squares.
    chi[0]=0;
    for(int i=1;i<p;++i) chi[i]=-1;
    for(long i=1;i<=p/2;++i) chi[(i*i)%p]=1;
}

static void coefficients(void) {
    a[1]=1;
    for(int n=2;n<=N;++n) {
        if(!factor[n]) {
            for(int m=n;m<=N;m+=n) if(!factor[m]) factor[m]=n;
            if(n==2) { a[n]=-2; continue; }
            characters(n);
            long sum=0;
            for(int64_t x=0;x<n;++x)
                sum+=chi[(4*x*x*x+4*x*x-8*x+1)%n];
            a[n]=-sum;
        } else {
            int p=factor[n], m=n/p;
            a[n]=a[p]*a[m];
            if(!(m%p) && p!=389) a[n]-=p*a[m/p];
        }
        assert(labs(a[n])<=2*n);
    }
    assert(a[389]==1);
    characters(D);
}

// q = exp(-2*pi/(D*sqrt(389))). All operations round outwards.
static void base(mpfr_t q, int upper) {
    mpfr_rnd_t r=upper ? MPFR_RNDU : MPFR_RNDD;
    mpfr_rnd_t s=upper ? MPFR_RNDD : MPFR_RNDU;
    mpfr_t den;
    mpfr_init2(den,128);
    mpfr_sqrt_ui(den,389,r);
    mpfr_mul_ui(den,den,D,r);
    mpfr_const_pi(q,s);
    mpfr_mul_si(q,q,-2,r);
    mpfr_div(q,q,den,r);
    mpfr_exp(q,q,r);
    mpfr_clear(den);
}

static void endpoint(mpfr_t out, int upper, int change) {
    mpfr_t lo,hi,left,right,term,tail;
    mpfr_inits2(128,lo,hi,left,right,term,tail,(mpfr_ptr)0);
    base(lo,0); base(hi,1);
    mpfr_set_ui(left,1,MPFR_RNDN);
    mpfr_set_ui(right,1,MPFR_RNDN);
    mpfr_set_ui(out,0,MPFR_RNDN);
    mpfr_rnd_t r=upper ? MPFR_RNDU : MPFR_RNDD;
    for(int n=1;n<=N;++n) {
        mpfr_mul(left,left,lo,MPFR_RNDD);
        mpfr_mul(right,right,hi,MPFR_RNDU);
        long b=2*a[n]*chi[n%D];
        if(change && n==1) b=-b;
        mpfr_mul_si(term,(upper==(b>=0))?right:left,b,r);
        mpfr_div_ui(term,term,n,r);
        mpfr_add(out,out,term,r);
    }
    mpfr_mul(tail,right,hi,MPFR_RNDU);
    mpfr_mul_ui(tail,tail,4,MPFR_RNDU);
    mpfr_ui_sub(term,1,hi,MPFR_RNDD);
    mpfr_div(tail,tail,term,MPFR_RNDU);
    if(upper) mpfr_add(out,out,tail,r);
    else mpfr_sub(out,out,tail,r);
    mpfr_clears(lo,hi,left,right,term,tail,(mpfr_ptr)0);
}

int main(void) {
    coefficients();
    mpfr_t lo,hi;
    mpfr_inits2(128,lo,hi,(mpfr_ptr)0);
    for(int flip=0;flip<=1;++flip) {
        endpoint(lo,0,flip); endpoint(hi,1,flip);
        assert(mpfr_cmp(lo,hi)<=0);
        if(!flip) assert(mpfr_cmp_ui(lo,2)>0 && mpfr_cmp_ui(hi,3)<0);
        else assert(mpfr_cmp_ui(hi,0)<0);
        mpfr_printf("%s [%.9RDf, %.9RUf]\n",flip?"changed a1":"L interval",lo,hi);
    }
    mpfr_clears(lo,hi,(mpfr_ptr)0);
    return 0;
}
