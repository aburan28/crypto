"""Toy Boolean graph. All pins, fanouts and parity wires are explicit."""
from collections import defaultdict
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'connected'))
from rolling import Curve, Joint, normalized, code


def change(x, n):
    return (x ^ (x << 1)) & ((1 << n) - 1)


def undo(u, n):
    x = bit = 0
    for i in range(n):
        bit ^= u >> i & 1
        x |= bit << i
    return x


def pack(x, indices):
    return sum(((x >> j) & 1) << k for k, j in enumerate(indices))


def point_code(curve, weights, z):
    p = None
    for i, w in enumerate(weights):
        if z >> i & 1:
            p = curve.plus(p, w)
    return code(curve, p)


class Windows:
    """g output fragments, each seeing d cyclic address parities."""
    def __init__(self, B, H, d, g):
        assert 1 <= d <= B and 1 <= g <= H
        self.B, self.H, self.d, self.g = B, H, d, g
        self.inputs = [tuple((i + j) % B for j in range(d)) for i in range(g)]
        self.outputs = [tuple(range(i, H, g)) for i in range(g)]
        self.ports = defaultdict(list)
        self.wires = []

        def edge(source, sink):
            for v in (source, sink):
                self.ports[v].append(len(self.wires))
            self.wires.append((source, sink))

        for side, n in [('z', B), ('y', H)]:
            for i in range(n):
                edge(('pin', side, i), ('copy', side, i))
            for i in range(n):
                for j in range(max(0, i-1), i+1):
                    edge(('copy', side, j), ('xor', side, i))
            if side == 'z':
                for i in range(n):
                    edge(('xor', side, i), ('fan', i))
        for i in range(g):
            for j in self.inputs[i]:
                edge(('fan', j), ('test', i))
            for j in self.outputs[i]:
                edge(('xor', 'y', j), ('test', i))
        self.edges = len(self.wires)
        self.degree = max(map(len, self.ports.values()))
        self.hidden = self.edges - B - H
        assert self.edges == 4*(B+H)-2+g*d
        assert self.degree == max(3, d+(H+g-1)//g, max(1+sum(j in a for a in self.inputs)
                                                         for j in range(B)))
        self.allowed = [defaultdict(set) for _ in self.inputs]

    def nonplanar_certificate(self):
        # A literal K3,3 subgraph, no connectivity proxy.
        return all((('fan', j), ('test', i)) in self.wires
                   for i in range(3) for j in range(2, 5))

    def compile(self, curve, weights):
        assert len(weights) == self.B and curve.bits+1 == self.H
        for table in self.allowed:
            table.clear()
        for z in range(1 << self.B):
            u = change(z, self.B)
            v = change(point_code(curve, weights, z), self.H)
            for t, a, b in zip(self.allowed, self.inputs, self.outputs):
                t[pack(u, a)].add(pack(v, b))

    def direct(self, curve, weights, i, key, value):
        """Uniform entry evaluator, full width only. No tables or logarithms."""
        assert self.d == self.B
        u = sum(((key >> k) & 1) << j for k, j in enumerate(self.inputs[i]))
        y = point_code(curve, weights, undo(u, self.B))
        return pack(change(y, self.H), self.outputs[i]) == value

    def vertex(self, node, bits):
        tag = node[0]
        if tag == 'pin':
            return True
        if tag in ('copy', 'fan'):
            return all(v == bits[0] for v in bits)
        if tag == 'xor':
            return sum(bits) % 2 == 0
        key = sum(v << j for j, v in enumerate(bits[:self.d]))
        value = sum(v << j for j, v in enumerate(bits[self.d:]))
        return value in self.allowed[node[1]].get(key, ())

    def contract(self, z, y):
        # Unique extension through all linear vertices, then multiply tests.
        u, v = change(z, self.B), change(y, self.H)
        return all(pack(v, b) in t[pack(u, a)]
                   for t, a, b in zip(self.allowed, self.inputs, self.outputs))

    def multiplicity(self, z):
        # Number of legal bit strings y including any non-point strings.
        u, count = change(z, self.B), 1
        for t, a in zip(self.allowed, self.inputs):
            count *= len(t[pack(u, a)])
        return count

    def extract(self, y):
        # Toy contraction only. Keep the least extension by pinning.
        live = [z for z in range(1 << self.B) if self.contract(z, y)]
        if not live:
            return None
        for i in reversed(range(self.B)):
            zeros = [z for z in live if not (z >> i & 1)]
            live = zeros or live
        return live[0]
