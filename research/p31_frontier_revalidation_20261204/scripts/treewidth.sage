"""
Min-fill treewidth estimate for the bit-level constraint graph of a schoolbook
multiplier (the arithmetic core of the EC-addition network).

If the primal graph has treewidth w, variable elimination contracts the network
in time 2^{O(w)}.  A linear growth w ~ b would confirm that the decomposition
network needs the ETH-refuting contraction, not a polynomial tree decomposition.
"""
import json


def multiplier_graph(b):
    """Variables and scopes for a schoolbook b x b multiplier."""
    V = []
    scopes = []

    def var(name):
        V.append(name)
        return name

    A = [var(f"a{i}") for i in range(b)]
    B = [var(f"b{i}") for i in range(b)]
    # partial products p[i][j] = a_i * b_j
    P = [[var(f"p{i}_{j}") for j in range(b)] for i in range(b)]
    for i in range(b):
        for j in range(b):
            scopes.append([A[i], B[j], P[i][j]])
    # column-wise carry-save addition: at column k add the partial products
    # p[i][k-i], plus the carry from column k-1, in a chain of full adders
    carry = var("c0_0")
    for k in range(2 * b - 1):
        terms = [P[i][k - i] for i in range(b) if 0 <= k - i < b]
        terms.append(carry)
        # chain full adders over the terms
        acc = None
        cin = None
        nxt = None
        # first two terms: half adder
        if len(terms) >= 2:
            s = var(f"s{k}_0")
            scopes.append([terms[0], terms[1], s])
            acc = s
            cin = None
        # remaining terms: full adders producing carries
        for t in terms[2:]:
            s = var(f"s{k}_{t}")
            cout = var(f"c{k}_{t}")
            scopes.append([acc, t, cout, s])
            acc = s
            carry = cout
        if len(terms) == 1:
            acc = terms[0]
        # final sum bit of this column is acc; next carry is `carry`
    return V, scopes


def min_fill_width(V, scopes):
    adj = {v: set() for v in V}
    for sc in scopes:
        for i, u in enumerate(sc):
            for w in sc[i + 1:]:
                adj[u].add(w)
                adj[w].add(u)
    alive = set(V)
    width = 0
    while alive:
        best, best_fill = None, None
        for v in alive:
            nb = adj[v] & alive
            k = len(nb)
            fill = 0
            nbl = list(nb)
            for i in range(len(nbl)):
                for j in range(i + 1, len(nbl)):
                    if nbl[j] not in adj[nbl[i]]:
                        fill += 1
            if best_fill is None or (fill, k) < best_fill:
                best, best_fill = v, (fill, k)
        nb = list(adj[best] & alive)
        width = max(width, len(nb))
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                adj[nb[i]].add(nb[j])
                adj[nb[j]].add(nb[i])
        alive.discard(best)
    return width


if __name__ == "__main__":
    out = []
    for b in range(3, 13):
        V, scopes = multiplier_graph(b)
        w = min_fill_width(V, scopes)
        out.append({"b": b, "vars": len(V), "scopes": len(scopes), "width": w,
                    "width_over_b": round(w / b, 3)})
        print(json.dumps(out[-1]), flush=True)
