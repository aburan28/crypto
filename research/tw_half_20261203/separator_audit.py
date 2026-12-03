# Separator split audit: replay a min-fill elimination on the exported PACE
# graph and record (iA, iB, iS, t) for each bag.  iA/iB/iS are the interface
# vertices in the eliminated prefix, the remaining suffix, and the bag; t is
# the bag size.

import heapq
import json
import sys


def parse_gr(path):
    with open(path) as f:
        tokens = [line.split() for line in f if line.strip() and not line.startswith("c")]
    header = tokens[0]
    assert header[0] == "p", header
    n = int(header[2])
    adj = [set() for _ in range(n)]
    for parts in tokens[1:]:
        if len(parts) != 2:
            continue
        u, v = int(parts[0]) - 1, int(parts[1]) - 1
        if u != v:
            adj[u].add(v)
            adj[v].add(u)
    return n, adj


def fill_count(adj, v):
    nb = list(adj[v])
    missing = 0
    for i in range(len(nb)):
        a = nb[i]
        for j in range(i + 1, len(nb)):
            if nb[j] not in adj[a]:
                missing += 1
    return missing


def eliminate_min_fill(n, adj):
    heap = []
    version = [0] * n
    alive = [True] * n
    degree = [len(adj[v]) for v in range(n)]
    for v in range(n):
        heapq.heappush(heap, (fill_count(adj, v), degree[v], v, version[v]))
    order = []
    bags = []
    while heap:
        f, d, v, ver = heapq.heappop(heap)
        if not alive[v] or ver != version[v]:
            continue
        nb = list(adj[v])
        # stale fill? recompute to be safe
        cur = fill_count(adj, v)
        if cur != f:
            heapq.heappush(heap, (cur, d, v, ver))
            continue
        bag = set(nb)
        bags.append((v, bag))
        for i in range(len(nb)):
            a = nb[i]
            for j in range(i + 1, len(nb)):
                b = nb[j]
                if b not in adj[a]:
                    adj[a].add(b)
                    adj[b].add(a)
        for u in nb:
            adj[u].discard(v)
            degree[u] = len(adj[u])
            version[u] += 1
            heapq.heappush(heap, (fill_count(adj, u), degree[u], u, version[u]))
        adj[v].clear()
        alive[v] = False
        order.append(v)
    return order, bags


def audit(gr_path, row, balance_frac=0.25):
    n, adj = parse_gr(gr_path)
    iface = set(row["interface"])
    b = len(iface)  # factor-base interface bits; free_bits adds constrained aux y's
    order, bags = eliminate_min_fill(n, adj)
    # replay prefix interface counts
    prefix_iface = 0
    done = set()
    rows = []
    for step, (v, bag) in enumerate(bags):
        t = len(bag)
        iS = len(bag & iface)
        iA = prefix_iface  # interface in eliminated prefix
        # suffix interface: all interface minus prefix minus bag (minus v if v is interface)
        suffix_iface = b - iA - iS - (1 if v in iface else 0)
        prefix_size = step
        suffix_size = n - step - 1 - t
        rows.append({
            "step": step, "t": t, "iA": iA, "iB": suffix_iface, "iS": iS,
            "prefix": prefix_size, "suffix": suffix_size,
            "balanced": min(prefix_size, suffix_size) >= balance_frac * n,
        })
        done.add(v)
        if v in iface:
            prefix_iface += 1
    bal = [r for r in rows if r["balanced"]]
    print(f"== {row['relation']} b={row['bits']} n={n} B={b} "
          f"(interface={len(iface)}) bags={len(rows)} balanced={len(bal)}")
    if bal:
        best = min(bal, key=lambda r: (r["t"], -min(r["prefix"], r["suffix"])))
        print(f"  min balanced t={best['t']} (iA={best['iA']} iB={best['iB']} "
              f"iS={best['iS']} prefix={best['prefix']} suffix={best['suffix']})")
        max_is = max(bal, key=lambda r: r["iS"])
        print(f"  max iS balanced: t={max_is['t']} iS={max_is['iS']} "
              f"(iA={max_is['iA']} iB={max_is['iB']})")
        low = [r for r in bal if r["t"] < b / 2]
        print(f"  balanced bags with t < B/2 = {b/2}: {len(low)}")
        valid = [r for r in bal if r["iA"] > 0 and r["iB"] > 0 and r["iS"] == 0]
        print(f"  valid (iA>0, iB>0, iS=0) balanced bags: {len(valid)}")
        if valid:
            vbest = min(valid, key=lambda r: r["t"])
            print(f"  min valid t={vbest['t']} (iA={vbest['iA']} iB={vbest['iB']} "
                  f"iS={vbest['iS']}); max(iA,iB)={max(vbest['iA'], vbest['iB'])}")
            vlow = [r for r in valid if r["t"] < b / 2]
            print(f"  valid bags with t < B/2: {len(vlow)}")
    print(f"  global bag min t={min(r['t'] for r in rows)} "
          f"max t={max(r['t'] for r in rows)}")
    return rows


if __name__ == "__main__":
    rows = json.load(open(sys.argv[1]))
    idx = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    audit(rows[idx]["gr_file"], rows[idx])
