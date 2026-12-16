"""Small public group incidence experiments. No logarithm extraction."""
from collections import defaultdict
from itertools import product
from pathlib import Path
from math import prod
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cycle2'))
from network import Curve


def abscissas(E):
    # In these checked prime-order fixtures all finite points have a distinct negative.
    return sorted([p for p in E.points if p is not None and p[1]%2==0])


def slots(E,m,tau,rng):
    # The toy group is the full curve over F_p. Hash x itself over F_p.
    # An inverse image implementation would inspect exactly tau residues.
    xs = {p[0]:p for p in abscissas(E)}
    data, seeds = [], []
    for _ in range(m):
        a,b = rng.randrange(1,E.p),rng.randrange(E.p)
        seeds.append((a,b))
        inv = pow(a,-1,E.p)
        xx = [(z-b)*inv%E.p for z in range(tau)]
        data.append([xs[x] for x in xx if x in xs])
        assert set(data[-1]) == {P for x,P in xs.items() if (a*x+b)%E.p < tau}
    return data,seeds


def patterns(sizes,signed):
    offsets = [sum(sizes[:i]) for i in range(len(sizes))]
    options = [[(start+j,s) for j in range(n) for s in ((1,-1) if signed else (1,))]
               for start,n in zip(offsets,sizes)]
    for choice in product(*options):
        v = [0]*sum(sizes)
        for i,s in choice:
            v[i] = s
        yield tuple(v)


class Table:
    """Deliberately explicit toy compiler with all slot-labelled rows."""
    def __init__(self,E,groups,signed=True):
        self.E, self.groups, self.signed = E,groups,signed
        self.sizes = tuple(map(len,groups))
        self.d = sum(self.sizes)
        self.rows = prod((2 if signed else 1)*n for n in self.sizes)
        self.fibers = defaultdict(list)
        values = [x for g in groups for x in g]
        self.adds = 0
        for row in patterns(self.sizes,signed):
            acc = None
            for i,s in enumerate(row):
                if s:
                    acc = E.plus(acc,values[i] if s==1 else E.neg(values[i]))
                    self.adds += 1
            self.fibers[acc].append(row)
        assert self.adds == self.rows*len(groups)
        assert self.rows == sum(map(len,self.fibers.values()))


class Span:
    """A triangular basis over a prime field with literal vector operation counts."""
    def __init__(self,r):
        self.r = r
        self.basis = {}
        self.calls = self.madds = self.scales = 0

    def reduce(self,v):
        self.calls += 1
        w = [x%self.r for x in v]
        while any(w):
            j = next(i for i,x in enumerate(w) if x)
            if j not in self.basis:
                break
            a = w[j]
            w = [(x-a*y)%self.r for x,y in zip(w,self.basis[j],strict=True)]
            self.madds += len(w)
        return w

    def add(self,v):
        w = self.reduce(v)
        if not any(w):
            return False
        j = next(i for i,x in enumerate(w) if x)
        a = pow(w[j],-1,self.r)
        self.basis[j] = tuple(x*a%self.r for x in w)
        self.scales += len(w)
        return True


def rank(rows,r):
    b = Span(r)
    for v in rows:
        b.add(v)
    return len(b.basis)


def netrank(rows,labels,t,r):
    augmented = [row+tuple(int(j==i) for j in range(t))
                 for row,i in zip(rows,labels,strict=True)]
    return rank(augmented,r)-rank(rows,r)


def run(table,seq,policy,rng=None):
    """First nonzero projected dependency. Tag bits distinguish fresh draws."""
    r = table.E.r
    A,U = Span(r),Span(r)
    usage = [0]*table.d
    submitted = tried = successes = neutral = 0
    for k,target in enumerate(seq):
        candidates = table.fibers.get(target,())
        if not candidates:
            continue
        successes += 1
        if policy == 'first':
            chosen = candidates[:1]
            tried += 1
        elif policy == 'uniform':
            chosen = [rng.choice(candidates)]
            tried += 1
        elif policy == 'reuse':
            # Look for immediate dependence, then favor previously used columns.
            best, score = None,-1
            for v in candidates:
                tried += 1
                if not any(A.reduce(v)):
                    best = v
                    break
                gain = sum(n for a,n in zip(v,usage) if a)
                if gain > score:
                    score,best = gain,v
            chosen = [best]
        elif policy == 'all':
            chosen = candidates
        else:
            raise ValueError(policy)
        tag = tuple(int(j==k) for j in range(len(seq)))
        for row in chosen:
            submitted += 1
            tried += policy == 'all'
            independent = A.add(row)
            if policy == 'all':
                new = U.add(row+tag)
                assert new or not independent
            else:
                new = True   # one row per fresh label
            if not independent and new:
                return (1,k+1,successes,tried,submitted,neutral,
                        A.madds+U.madds,A.scales+U.scales)
            neutral += not independent
            for j,t in enumerate(row):
                usage[j] += bool(t)
    return (0,len(seq),successes,tried,submitted,neutral,
            A.madds+U.madds,A.scales+U.scales)
