"""Fresh matched toy samples with compressed, shuffled and independent lists."""
from collections import Counter, defaultdict
from math import isqrt
from random import Random
import numpy as np
from incidence import Curve, hashed, dimensions, toy_table, CHAIN, FIXED, rank


def modular_rank(rows,r):
    if not rows:
        return 0
    assert r<10000
    A = np.array(rows,dtype=np.int64)
    h = 0
    for j in range(A.shape[1]):
        nz = np.flatnonzero(A[h:,j])
        if not len(nz):
            continue
        i = h+int(nz[0])
        A[[i,h]] = A[[h,i]]
        A[h,j:] = A[h,j:]*pow(int(A[h,j]),-1,r)%r
        active = h+nz[1:]
        if len(active):
            A[active,j:] = (A[active,j:]-A[active,j,None]*A[h,j:])%r
        h += 1
    return h


def main():
    E = Curve(3329,3,17,3407)
    K,H = 256,8209
    r = E.r
    rng = Random(2203329)
    builds = 16
    perm = list(range(r))
    rng.shuffle(perm)  # One code permutation, fixed for the entire panel.
    totals = defaultdict(Counter)
    print('p r K H m builds rng',E.p,r,K,H,3,builds,2203329)
    print('id law family numerator_of_x_over_L_in_quarters threshold n active rows rank ann evaldim net isolated invisible other')
    for j in range(builds):
        coeff = [(rng.randrange(1,H),rng.randrange(H)) for _ in range(K)]
        tags = [rng.randrange(r) for _ in range(3)]
        assert len(set(tags))==3 and all(tags)
        iid = rng.sample(range(r),r)
        for name,family,k in (('fixed',FIXED,3),('chain',CHAIN,2)):
            for rate in (1,4,16):
                # Smallest w giving F*(r*w/H)^2/r >= rate/4.
                w = isqrt((rate*H*H-1)//(4*len(family)*r))+1
                assert 4*len(family)*r*(w-1)**2 < rate*H**2 <= 4*len(family)*r*w*w
                pts,colors = hashed(E,coeff,H,w)
                for law,points in (('code',pts),('perm',[perm[i] for i in pts]),('iid',iid[:len(pts)])):
                    b = toy_table(points,colors,r,tags[:k],family,E)
                    z = dimensions(b,len(pts),r,modular_rank)
                    assert z['net'] in (0,1)
                    if j==0 and rate<=4:
                        assert z==dimensions(b,len(pts),r,rank)
                    print(j,law,name,rate,w,len(pts),*z.values())
                    box = totals[law,name,rate]
                    box.update(z)
                    box.update(n=len(pts),full=int(z['invisible']==0),
                               with_isolated=int(z['net']>0 and z['isolated']>0),
                               with_other=int(z['net']>0 and z['other']>0),
                               abundant_failure=int(z['rows']>len(pts) and z['net']==0))
        E.plus.cache_clear()
    print('totals law family rate n rows net full isolated invisible with_isolated with_other abundant_failure')
    for (law,name,rate),z in sorted(totals.items()):
        print(law,name,rate,*(z[k] for k in ('n','rows','net','full','isolated','invisible',
                                             'with_isolated','with_other','abundant_failure')))


if __name__=='__main__':
    main()
