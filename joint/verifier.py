"""Exact two-party Boolean predicates for signed affine sum verification on toy groups.

The code uses coordinate addition only in the verifier. Scalar indices of toy
points are used by the separate exhaustive tests as an independent oracle.
"""
from dataclasses import dataclass
from itertools import product


def code(E,P):
    return 2*E.p if P is None else 2*P[0]+(P[1]&1)


@dataclass(frozen=True)
class Side:
    E: object
    base: object
    terms: tuple
    positions: tuple

    def point(self,x):
        if not 0<=x<1<<len(self.terms):
            raise ValueError('invalid local address')
        acc=self.base
        for i,P in enumerate(self.terms):
            if x>>i&1:
                acc=self.E.plus(acc,P)
        return acc

    def predicate(self,x,z,lo=0,width=None):
        width=self.E.bits+1 if width is None else width
        if not (0<=lo<lo+width<=self.E.bits+1 and 0<=z<1<<width):
            return False
        return (code(self.E,self.point(x))>>lo)%(1<<width)==z

    def pack(self,addr):
        return sum(((addr>>j)&1)<<i for i,j in enumerate(self.positions))

    def scatter(self,x):
        return sum(((x>>i)&1)<<j for i,j in enumerate(self.positions))


class Joint:
    def __init__(self,E,seeds,sizes,mask=None):
        if not sizes or len(sizes)!=len(seeds) or not all(1<=n<=E.r for n in sizes):
            raise ValueError('invalid shape')
        self.E=E
        self.sizes=tuple(sizes)
        self.layout=[]
        terms=[]
        offset=None
        for i,((U,V),n) in enumerate(zip(seeds,sizes)):
            k=(n-1).bit_length()
            self.layout.append((len(terms),k))
            offset=E.plus(offset,U)
            P=V
            for j in range(k):
                terms.append(P)
                P=E.plus(P,P)
            if i:
                terms.append(E.neg(E.plus(E.plus(U,U),E.mult(V,n-1))))
        self.B=len(terms)
        self.width=E.bits+1
        if mask is None:
            mask=sum(1<<j for j in range(0,self.B,2))
        if not 0<=mask<1<<self.B:
            raise ValueError('invalid partition')
        left=tuple(j for j in range(self.B) if mask>>j&1)
        right=tuple(j for j in range(self.B) if not mask>>j&1)
        # Put every constant on the left. Move all right variables across the equality.
        self.L=Side(E,offset,tuple(terms[j] for j in left),left)
        self.R=Side(E,None,tuple(E.neg(terms[j]) for j in right),right)

    def valid(self,addr):
        return 0<=addr<1<<self.B and all(
            ((addr>>start)%(1<<k))<n for n,(start,k) in zip(self.sizes,self.layout))

    def decode(self,addr):
        if not self.valid(addr):
            raise ValueError('padded address')
        row=[]
        for i,(n,(start,k)) in enumerate(zip(self.sizes,self.layout)):
            x=(addr>>start)%(1<<k)
            neg=i and (addr>>(start+k))&1
            row.append((n-1-x,-1) if neg else (x,1))
        return tuple(row)

    def ports(self,addr,z):
        return (self.valid(addr) and self.L.predicate(self.L.pack(addr),z)
                and self.R.predicate(self.R.pack(addr),z))

    def exact_count(self,fixed=0,values=0,drop_orientation=False):
        """Contract local tables over the point code with a pin mask.

        The rectangular case needs only the two histograms. Padded shapes
        include a separate range constraint, checked explicitly on the join.
        """
        buckets=[]
        rectangular=all(n&(n-1)==0 for n in self.sizes)
        for side in (self.L,self.R):
            hist={}
            for x in range(1<<len(side.positions)):
                bits=side.scatter(x)
                if (x^side.pack(values))&side.pack(fixed):
                    continue
                z=code(self.E,side.point(x))
                if drop_orientation:
                    z>>=1
                if rectangular:
                    hist[z]=hist.get(z,0)+1
                else:
                    hist.setdefault(z,[]).append(bits)
            buckets.append(hist)
        a,b=buckets
        if rectangular:
            return sum(count*b.get(z,0) for z,count in a.items())
        return sum(self.valid(i|j) for z in a.keys()&b.keys() for i,j in product(a[z],b[z]))

    def first(self):
        if not self.exact_count():
            return None
        mask=value=0
        for j in reversed(range(self.B)):
            mask|=1<<j
            if not self.exact_count(mask,value):
                value|=1<<j
        return value


class Folded:
    """Orbit test on rectangular layouts. Decode the two possible right signs."""
    def __init__(self,net):
        if any(n&(n-1) for n in net.sizes) or not net.R.positions:
            raise ValueError('requires a full right cube and at least one right bit')
        self.net=net
        E=net.E
        # Solve L=R by comparing L-C and R-C for C=sum(right weights)/2.
        allbits=(1<<len(net.R.positions))-1
        shift=E.neg(E.mult(net.R.point(allbits),(E.r+1)//2))
        self.left=Side(E,E.plus(net.L.base,shift),net.L.terms,net.L.positions)
        self.right=Side(E,shift,net.R.terms,net.R.positions)
        self.full=allbits
        self.width=E.bits

    def tag(self,side,x):
        P=side.point(x)
        return self.net.E.p if P is None else P[0]

    def ports(self,left,right,z):
        if not (0<=left<1<<len(self.left.positions) and 0<=right<=self.full//2
                and 0<=z<1<<self.width):
            return False
        return self.tag(self.left,left)==z and self.tag(self.right,right)==z

    def recover(self,left,right):
        if not 0<=right<=self.full//2:
            raise ValueError('orbit representative must have top right bit zero')
        P,Q=self.left.point(left),self.right.point(right)
        words=[]
        for j,R in ((right,Q),(right^self.full,self.net.E.neg(Q))):
            if P==R:
                words.append(self.left.scatter(left)|self.right.scatter(j))
        return words

    def witnesses(self):
        a={}
        for x in range(1<<len(self.left.positions)):
            a.setdefault(self.tag(self.left,x),[]).append(x)
        for y in range((self.full+1)//2):
            for x in a.get(self.tag(self.right,y),()):
                yield x,y
