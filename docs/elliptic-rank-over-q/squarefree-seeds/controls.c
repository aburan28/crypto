#include <assert.h>
#include <inttypes.h>
#include <stdio.h>

typedef uint64_t U;
struct row { U seed,n,p,a,b,c; };
static const struct row columns[] = {
  {1,1481,1481,4,5923,5925},
  {1,77977,77977,4,311907,311909},
  {1,115483937,1481,7,4,1149},
  {1,115483937,77977,4,7,1149},
  {2,2962,1481,1,10,41},
  {2,155954,77977,1,234,433},
  {2,230967874,1481,71,26,10625},
  {2,230967874,77977,7,114,6505},
  {7,10367,1481,1,23,72},
  {7,545839,77977,1,81,352},
  {7,808387559,1481,225,16,14653},
  {7,808387559,77977,37,17,10476},
  {14,20734,1481,1,14,65},
  {14,1091678,77977,1,166,681},
  {14,1616775118,1481,401,14,21263},
  {14,1616775118,77977,45,64,15583},
  {1,8233,8233,4,32931,32933},
  {2,16466,8233,1,114,185},
  {3,24699,8233,1,4,91},
  {6,49398,8233,1,14,97},
  {1,6361,6361,4,25443,25445},
  {2,12722,6361,1,10,81},
  {5,31805,6361,1,52,141},
  {10,63610,6361,1,150,481},
  {15,34215,2281,1,20,91},
  {1,73,73,4,291,293},
  {1,4153,4153,4,16611,16613},
  {1,303169,73,9,4,269},
  {1,303169,4153,4,9,269},
  {2,146,73,1,2,9},
  {2,8306,4153,1,6,65},
  {2,606338,73,47,2,441},
  {2,606338,4153,1,6,97},
};

static U gcd(U a, U b) { return b ? gcd(b,a%b) : a; }

static U mul(U a, U b) {
    assert(!a || b <= UINT64_MAX/a);
    return a*b;
}

static U power(U a, U n, U p) {
    U r = 1;
    a %= p;
    for (; n; n >>= 1) {
        if (n & 1) r = mul(r,a)%p;
        a = mul(a,a)%p;
    }
    return r;
}

static int sq(U c, U p) { return c%p != 0 && power(c,(p-1)/2,p)==1; }

static void check_prime(U p) {
    assert(p > 2 && p%16 == 9);
    for (U d=2; d <= p/d; d++) assert(p%d);
    assert(power(2,(p-1)/4,p)==1);
}

static int conic(U p, U m, U a, U b, U c) {
    U lhs = mul(c,c), part = mul(p,mul(a,a));
    return a && b && c && gcd(gcd(a,b),c)==1 && lhs >= part &&
        lhs-part == mul(m,mul(b,b));
}


static unsigned factors(U n, U *v) {
    unsigned r=0;
    assert(n>0);
    for (U p=2;p<=n;p++) {
        if (n%p) continue;
        assert(r<5);
        v[r++]=p;
        n/=p;
        assert(n%p);
    }
    return r;
}

/* Evaluate both Monsky equations directly on every binary vector.
   Zhang (2.4) and (2.6) use different coordinate conventions. */
static unsigned nullity(U n) {
    U primes[5];
    unsigned k=factors(n%2?n:n/2,primes);
    unsigned A[5][5]={{0}}, count=0;
    for (unsigned i=0;i<k;i++) for (unsigned j=0;j<k;j++)
        if (i!=j) A[i][i]^=(A[i][j]=!sq(primes[j],primes[i]));
    for (unsigned v=0;v<(1u<<(2*k));v++) {
        int ok=1;
        for (unsigned i=0;i<k;i++) {
            U p=primes[i];
            unsigned x=(v>>i)&1, y=(v>>(k+i))&1;
            unsigned two=!sq(2,p), neg=!sq(p-1,p);
            unsigned a=two*x ^ (n%2 ? two : neg)*y;
            unsigned b=two*x ^ (n%2 ? !sq(p-2,p) : two)*y;
            for (unsigned j=0;j<k;j++) {
                a^=(n%2 ? A[i][j] : A[j][i])*((v>>j)&1);
                b^=A[i][j]*((v>>(k+j))&1);
            }
            if (a||b) ok=0;
        }
        count+=ok;
    }
    unsigned d=0;
    while ((1u<<d)<count) d++;
    assert((1u<<d)==count);
    return d;
}

static unsigned hits;
static void product(U seed, U n) {
    U primes[5];
    unsigned k=factors(n,primes), selected=0;
    assert(n%seed==0);
    for (unsigned i=0;i<k;i++) {
        U p=primes[i];
        if (seed%p==0) continue;
        check_prime(p);
        selected++;
        for (unsigned j=0;j<k;j++) if (i!=j) {
            assert(sq(primes[j],p) && sq(p,primes[j]));
        }
        unsigned found=0;
        for (unsigned z=0;z<sizeof columns/sizeof *columns;z++) {
            struct row w=columns[z];
            if (w.seed!=seed || w.n!=n || w.p!=p) continue;
            found++;
            hits++;
            assert(conic(p,n/p,w.a,w.b,w.c));
            assert(!conic(p,n/p,w.a,w.b,w.c+1));
            assert(!conic(p,n/p,2*w.a,2*w.b,2*w.c));
            for (unsigned j=0;j<k;j++) {
                assert(sq(w.c,primes[j]));
                if (seed%primes[j]) assert(sq(w.c%2?w.c:w.c/2,primes[j]));
            }
        }
        assert(found==1);
    }
    assert(nullity(n)==nullity(seed)+2*selected);
    printf("seed=%" PRIu64 " n=%" PRIu64 " s2=%u limit=%u\n",seed,n,nullity(n),nullity(seed));
}

int main(void) {
    assert(!sq(0,2) && sq(1,2));
    const U tests[][3]={{1,1481,77977},{2,1481,77977},{7,1481,77977},{14,1481,77977},
        {1,8233,1},{2,8233,1},{3,8233,1},{6,8233,1},
        {1,6361,1},{2,6361,1},{5,6361,1},{10,6361,1},
        {15,2281,1},{1,73,4153},{2,73,4153}};
    for (unsigned i=0;i<sizeof tests/sizeof *tests;i++) {
        U s=tests[i][0],p=tests[i][1],q=tests[i][2];
        product(s,s*p);
        if (q>1) {product(s,s*q); product(s,s*p*q);}
    }
    assert(hits==33 && nullity(3)==0 && nullity(219)==2 && nullity(291)==2);
    check_prime(73);
    assert(sq(73,3) && sq(3,73) && conic(73,3,1,3,10) && !sq(10,73));
    assert(sq(97,3) && sq(3,97) && conic(97,3,1,1,10) && !sq(10,97));
    puts("33 conics passed, 66 corruptions rejected, both higher symbols negative");
}
