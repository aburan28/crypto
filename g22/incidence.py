"""Small public incidence matrices. Only ranks and dimensions are returned."""
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g21'))
from common import Curve, hashed, key, netrank, rank

FIXED = ((1,2,3),)
CHAIN = FIXED + ((1,2,4),)


def differences(blocks,r):
    return [tuple((x-y)%r for x,y in zip(a,b[0],strict=True)) for b in blocks for a in b[1:]]


def dimensions(blocks,n,r,routine=rank):
    rows = [a for b in blocks for a in b]
    d = routine(differences(blocks,r),r)
    h = routine(rows,r)
    q = sum(bool(b) for b in blocks)
    touched = sum(any(col) for col in zip(*rows)) if rows else 0
    assert 0 <= d <= h <= min(n,len(rows)) and h-d<=q
    return dict(active=q,rows=len(rows),rank=h,ann=n-d,evaldim=h-d,net=q-h+d,
                isolated=n-touched,invisible=n-h,other=touched-h)


def toy_table(points,colors,r,goals,family,E=None):
    # Enumerated public group indices. For the two last indices the
    # first one is forced since both tested triples start with 1.
    assert len(set(points))==len(points)
    n = len(points)
    lookup = {x:i for i,x in enumerate(points)}
    blocks = []
    for y in goals:
        b = []
        for a in family:
            assert a in CHAIN
            for i,j in product(range(n),repeat=2):
                if colors[i]==colors[j]:
                    continue
                k = lookup.get((y-2*points[i]-a[2]*points[j])%r)
                if k is None or colors[k] in (colors[i],colors[j]):
                    continue
                v = [0]*n
                v[k],v[i],v[j] = a
                b.append(tuple(v))
                if E is not None:
                    P,Q,R = (E.points[points[h]] for h in (k,i,j))
                    u = E.plus(Q,R)
                    z = E.plus(E.plus(u,u),P)
                    assert E.plus(z,R if a[2]==3 else E.plus(R,R))==E.points[y]
        assert len(set(b))==len(b)
        blocks.append(b)
    return blocks
