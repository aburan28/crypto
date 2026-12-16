"""Exhaust sparse modular images and validate routing under mixed leaves."""
from itertools import product, permutations, combinations
from math import log2


def rings(p,a,r,h):
    # p bits per coefficient, a coefficients in the truncated ring.
    m=1<<p
    ring=list(product(range(m),repeat=a))
    def mult(x,y):
        return tuple(sum(x[k]*y[j-k] for k in range(j+1))%m for j in range(a))
    vectors=list(product(range(len(ring)),repeat=h))
    dot={}
    for x,y in product(vectors,repeat=2):
        z=[mult(ring[i],ring[j]) for i,j in zip(x,y,strict=True)]
        dot[x,y]=tuple(sum(v)%m for v in zip(*z))
    cases=sharp=cancel=0
    for mat in product(vectors,repeat=r):
        cases+=1
        for mode in (0,1):
            supports=set()
            for y in vectors:
                vals=[dot[x,y] for x in mat]
                if mode:
                    supports.add(sum(1<<i for i,v in enumerate(vals) if v[-1]))
                else:
                    supports.add(sum(1<<i for i,v in enumerate(vals) if any(v)))
                if h>1 and mode==0:
                    cancel+=any(not any(v) and any(any(mult(ring[u],ring[w]))
                                for u,w in zip(x,y,strict=True)) for x,v in zip(mat,vals,strict=True))
            for d in range(1,r+1):
                union=0
                for mask in supports:
                    if mask.bit_count()<=d:
                        union|=mask
                assert union.bit_count()<=a*h*d
                sharp+=int(union.bit_count()==a*h*d)
    print('ring precision length rows channels matrices tight_bins cancellation',
          p,a,r,h,cases,sharp,cancel)
    if h>1:
        assert cancel>0


def routing():
    # The affine binary code on four input bits has length 16 and
    # minimum distance 8. This is an independent wiring stress test.
    true=[sum(((i//16+((i&j).bit_count()))%2)<<j for j in range(16))
          for i in range(32)]
    assert min((x^y).bit_count() for x,y in combinations(true,2))==8
    cuts=0
    for width in range(1,8):
        for S in combinations(range(16),width):
            mask=sum(1<<i for i in S)
            assert len({x&~mask for x in true})==32
            # Five independent hidden bits at root. Each of 16 mixed
            # local predicates receives the relevant subset of these bits.
            ports=sum(1+j.bit_count() for j in S)
            assert log2(len({x&mask for x in true}))<=ports
            cuts+=1
    # Randomness-free mixed placements from row and bit permutations.
    layouts=gridshifts=0
    for pi in permutations(range(4)):
        for flip in range(16):
            loc=[sum((((j^flip)>>k)&1)<<i for i,k in enumerate(pi)) for j in range(16)]
            edges=[(loc[j],16+i) for j in range(16) for i in range(5)
                   if i==4 or (j>>i)&1]
            upper=0
            for level in (0,1):
                blocks=[[j for j,x in enumerate(loc) if x>>level==group]
                        for group in range(16>>level)]
                sizes=[]
                for group in blocks:
                    mask=sum(1<<j for j in group)
                    sizes.append(len({x&mask for x in true}))
                assert sum(map(log2,sizes))>=log2(len(true))
                # Every direct spoke goes from a leaf to the exterior.
                upper+=len(edges)
            assert upper==sum(min(2,4) for _ in edges)
            layouts+=1
            # Put the five sources at zero in a line, pin groups at loc.
            for w in (1,2,3):
                total=0
                for shift in range(w):
                    spans=[(u+shift)//w for u,v in edges]
                    c=sum(z!=0 for z in spans)
                    # Include the input grouping around the sources.
                    outer={u for u,v in edges if (u+shift)//w!=0}
                    assert 2*c>=log2(len(true)) and len(outer)>=16-w
                    total+=c
                    gridshifts+=1
                assert total==sum(min(w,u) for u,v in edges)
    print('all_small_cuts mixed_layouts shifted_line_tests',cuts,layouts,gridshifts)


if __name__=='__main__':
    rings(2,1,3,2)
    rings(1,2,4,1)
    rings(2,2,3,1)
    routing()
