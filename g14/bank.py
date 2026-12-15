"""Explicit Boolean predicates for the quadratic test bank on synthetic groups."""
from collections import defaultdict
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'connected'))
from rolling import Curve, Joint, normalized, code


def bit(x, j):
    return (x >> j) & 1


def pack(x, ids):
    return sum(bit(x,j) << k for k,j in enumerate(ids))


def point(curve, weights, z):
    P = None
    for i, w in enumerate(weights):
        if bit(z, i):
            P = curve.plus(P, w)
    return code(curve, P)


class Bank:
    """u_i includes a product of preceding address bits. v may mix z and y."""
    def __init__(self, curve, weights, width, groups, mixed):
        B, H = self.B, self.H = len(weights), curve.bits+1
        d, g = self.d, self.g = width, groups
        assert B >= 2 and 1 <= d <= B and 1 <= g <= H
        self.E, self.weights, self.mixed = curve, weights, mixed
        self.shifts = [code(curve, w) & 3 for w in weights]
        # Start the triangular target transform at bit 1 so the sign (0) is mixed.
        self.order = list(range(1,H)) + [0]
        self.windows = [tuple((i+j)%B for j in range(d)) for i in range(g)]
        self.parts = [tuple(range(i,H,g)) for i in range(g)]
        self.ports, self.edges = defaultdict(list), []
        self.tables = [defaultdict(set) for i in range(g)]

        def wire(a, b):
            self.ports[a].append(len(self.edges))
            self.ports[b].append(len(self.edges))
            self.edges.append((a,b))

        for side, n in [('z',B),('y',H)]:
            for i in range(n):
                wire(('pin',side,i),('copy',side,i))
        for i in range(B):
            wire(('copy','z',i),('u',i))
            if i >= 2:
                for j in (i-1, i-2):
                    wire(('copy','z',j),('u',i))
            wire(('u',i),('fan',i))
        for k, j in enumerate(self.order):
            wire(('copy','y',j),('v',j))
            if k and mixed:
                wire(('copy','y',self.order[k-1]),('v',j))
                wire(('copy','z',(k-1)%B),('v',j))
        for i, (a, t) in enumerate(zip(self.windows, self.parts)):
            for j in a:
                wire(('fan',j),('test',i))
            for j in t:
                wire(('v',j),('test',i))
        assert len(self.edges) == 5*B+3*H-4+g*d+mixed*(2*H-2)
        self.degree = max(map(len, self.ports.values()))
        self.hidden = len(self.edges) - B - H

    def transform(self, z, inverse=False):
        out = z & 3
        for j in range(2, self.B):
            src = out if inverse else z
            c = self.shifts[j]
            x = (bit(src,j-1) ^ (c&1)) & (bit(src,j-2) ^ (c>>1))
            out |= (bit(z,j) ^ x) << j
        return out

    def target(self, z, y, inverse=False):
        if not self.mixed:
            return y
        out = bit(y,1) << 1
        for k in range(1,self.H):
            j = self.order[k]
            x = bit(z,(k-1)%self.B) & bit(out if inverse else y,self.order[k-1])
            out |= (bit(y,j) ^ x) << j
        return out

    def local(self, node, bits):
        kind, j = node[:2]
        if kind == 'pin':
            return True
        if kind in ('copy','fan'):
            return all(b == bits[0] for b in bits)
        if kind in ('u','v'):
            if len(bits) == 2:
                return bits[0] == bits[1]
            c = self.shifts[j] if kind == 'u' else 0
            return bits[3] == (bits[0] ^ ((bits[1] ^ (c&1)) & (bits[2] ^ (c>>1))))
        a = sum(x << k for k,x in enumerate(bits[:self.d]))
        b = sum(x << k for k,x in enumerate(bits[self.d:]))
        return b in self.tables[j].get(a, ())

    def compile(self):
        """Toy enumeration, exponential in B. No assumption of free tables."""
        for z in range(1 << self.B):
            u = self.transform(z)
            v = self.target(z, point(self.E,self.weights,z))
            for a, t, table in zip(self.windows,self.parts,self.tables):
                table[pack(u,a)].add(pack(v,t))

    def direct(self, i, key, value):
        """Table-free exact terminal for full-width input."""
        assert self.d == self.B
        u = sum(bit(key,j) << pos for j,pos in enumerate(self.windows[i]))
        z = self.transform(u, inverse=True)
        return pack(self.target(z,point(self.E,self.weights,z)), self.parts[i]) == value

    def accept(self,z,y):
        u, v = self.transform(z), self.target(z,y)
        return all(pack(v,t) in table[pack(u,a)]
                   for a,t,table in zip(self.windows,self.parts,self.tables))

    def multiplicity(self,z):
        u, result = self.transform(z), 1
        for a, table in zip(self.windows,self.tables):
            result *= len(table[pack(u,a)])
        return result

    def extract(self,y):
        # Address pinning on the toy contraction.
        live = [z for z in range(1 << self.B) if self.accept(z,y)]
        if not live:
            return None
        for i in reversed(range(self.B)):
            zeros = [z for z in live if not bit(z,i)]
            live = zeros or live
        return live[0]
