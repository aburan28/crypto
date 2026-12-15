"""Small independent certificates for the positive four-dilate estimate."""
from collections import Counter
from math import isqrt


def check(p,r):
    H={1}
    g=p%r
    while g!=1:
        H.add(g)
        g=g*p%r
    T={(h+1)%r for h in H}-{0}
    products=Counter(a*b%r for a in T for b in T)
    energy=sum(c*c for c in products.values())
    ratio={}
    freq=Counter()
    for den in sorted(T):
        inv=pow(den,-1,r)
        for num in sorted(T):
            z=num*inv%r
            ratio[z]=num,den
            freq[z]+=1
    assert sum(v*v for v in freq.values())==energy
    assert len(ratio)*energy>=len(T)**4
    # Uneven deterministic exponent set. No curve coordinates needed here.
    B={i*i%r for i in range(isqrt(r)+1)}
    best=0
    collisions=0
    for slope,(num,den) in ratio.items():
        sums=Counter((x+slope*y)%r for x in B for y in B)
        collisions+=sum(v*v for v in sums.values())
        if len(sums)>best:
            best=len(sums)
            a,b=(num-1)%r,(den-1)%r
            assert a in H and b in H
            # The same x and y must occur twice in the four terms.
            assert {z*den%r for z in sums}=={(x+b*x+y+a*y)%r for x in B for y in B}
    n=len(B)
    assert collisions<=len(ratio)*n*n+n**4
    assert best*(n*n*energy+len(T)**4)>=n*n*len(T)**4
    print(p,r,len(H),len(T),energy,len(ratio),n,best)


if __name__=='__main__':
    print('p r order shifted_size energy slopes shift_count largest_sumset')
    for p,r in [(2,5),(2,7),(3,11),(3,13),(2,31),(401,419),(701,709)]:
        check(p,r)
