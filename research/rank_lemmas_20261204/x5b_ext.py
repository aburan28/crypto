#!/usr/bin/env python3
"""X5b — adversarial extensions of the link rank lemma (lead F).

(a) link C_x at b=10 with 300 random balanced splits per x (small x);
(b) rigidity for FULL-WIDTH constants x at b=10 (100 random splits each);
(c) ADVERSARIAL low-rank split search at b=10: hill-climbing over
    position swaps from several starts, minimizing the exact rank;
(d) the constant-multiplication relation {(q, y) : y = q*p} under
    balanced splits (predicted log2 rank >= b/2 on the natural split).

Prediction (A2 L1/L2): log2 rank >= b - O(1) for every balanced split.
Kill: any split with log2 rank <= 0.6 b.
"""
import json
import random
import sys
from rank_lemmas import link_rows, sparse_rank, split_key

q = (1 << 61) - 1

def entries_for(link, side, other, bits):
    entries = {}
    side = list(side); other = list(other)
    for t, ups in link.items():
        for u in ups:
            r = split_key(t, u, bits, side, 2 * bits)
            c = split_key(t, u, bits, other, 2 * bits)
            entries.setdefault(r, {})[c] = (r * 1315423911 + c * 2654435761 + 1) % q
    return entries

def rank_of(link, side, bits):
    sset = set(side)
    other = [i for i in range(2 * bits) if i not in sset]
    return sparse_rank(entries_for(link, side, other, bits), q)

def main():
    rng = random.Random(20261206)
    bits = 10
    # prime p = 3 mod 4, p in (2^{b-1}, 2^b)
    def is_prime(n):
        if n < 2: return False
        for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
            if n % sp == 0: return n == sp
        d, s = n-1, 0
        while d % 2 == 0: d//=2; s+=1
        for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
            x = pow(sp,d,n)
            if x in (1,n-1): continue
            for _ in range(s-1):
                x = x*x%n
                if x == n-1: break
            else: return False
        return True
    p = (1 << bits) - 1
    while not (p % 4 == 3 and is_prime(p)): p -= 2
    a, b = 2, 3
    print(f"p={p} a={a} b={b}", flush=True)
    out = {"p": p, "bits": bits, "random_small": {}, "full_width": {}, "adversarial": {}, "const_mult_p": {}}

    xs_small = [1, 2, 3, 5]
    xs_full = [p - 1, p // 2, (1 << (bits // 2)) | 1, rng.randrange(1, p)]

    # (a) small x, 300 random splits
    for x in xs_small:
        link = link_rows(p, a, b, x, 1 << bits)
        ranks = []
        for _ in range(300):
            side = sorted(rng.sample(range(2 * bits), bits))
            ranks.append(rank_of(link, side, bits))
        mn = min(ranks)
        out["random_small"][x] = {"min": mn, "rho": mn.bit_length() / bits, "n": len(ranks)}
        print(f"(a) small x={x}: 300 splits, min rank {mn} rho={mn.bit_length()/bits:.3f}", flush=True)

    # (b) full-width x, 100 random splits
    for x in xs_full:
        link = link_rows(p, a, b, x, 1 << bits)
        ranks = [rank_of(link, sorted(rng.sample(range(2 * bits), bits)), bits) for _ in range(100)]
        mn = min(ranks)
        out["full_width"][x] = {"min": mn, "rho": mn.bit_length() / bits, "rows": len(link), "n": len(ranks)}
        print(f"(b) full-width x={x}: 100 splits, min rank {mn} rho={mn.bit_length()/bits:.3f} rows={len(link)}", flush=True)

    # (c) adversarial hill-climb at b=10, small x
    for x in xs_small:
        link = link_rows(p, a, b, x, 1 << bits)
        best_global = None
        for restart in range(6):
            if restart == 0:
                side = set(range(bits))            # natural split
            else:
                side = set(rng.sample(range(2 * bits), bits))
            cur = rank_of(link, side, bits)
            improved = True
            steps = 0
            while improved and steps < 400:
                improved = False
                steps += 1
                A = sorted(side); B = [i for i in range(2 * bits) if i not in side]
                cand = [(i, j) for i in A for j in B]
                rng.shuffle(cand)
                for i, j in cand[:40]:              # sampled neighbourhood
                    trial = (side - {i}) | {j}
                    r = rank_of(link, trial, bits)
                    if r < cur:
                        cur, side, improved = r, trial, True
                        break
            if best_global is None or cur < best_global[0]:
                best_global = (cur, sorted(side))
        out["adversarial"][x] = {"min": best_global[0], "rho": best_global[0].bit_length() / bits,
                                 "side": best_global[1]}
        print(f"(c) adversarial x={x}: min rank {best_global[0]} rho={best_global[0].bit_length()/bits:.3f} side={best_global[1]}", flush=True)

    # (d) constant multiplication by p: q (bits), y = q*p (2 bits), 3 bits total
    for bits_d, p_d in ((8, 199), (10, p), (12, 4093 if 4093 % 4 == 3 else 4091)):
        sides = []
        sides.append(list(range(bits_d)))                  # natural: A = q bits
        sides.append(list(range(bits_d, 3 * bits_d)))      # A = y bits
        for _ in range(30):
            sides.append(sorted(rng.sample(range(3 * bits_d), (3 * bits_d) // 2)))
        ranks = []
        for side in sides:
            sset = set(side); other = [i for i in range(3 * bits_d) if i not in sset]
            entries = {}
            for qq in range(1 << bits_d):
                y = qq * p_d
                if y >= (1 << (2 * bits_d)):
                    continue
                allbits = qq | (y << bits_d)
                r = sum(((allbits >> i) & 1) << j for j, i in enumerate(sorted(side)))
                c = sum(((allbits >> i) & 1) << j for j, i in enumerate(other))
                entries.setdefault(r, {})[c] = (r * 2654435761 + c * 40503 + 1) % q
            ranks.append(sparse_rank(entries, q))
        mn = min(ranks)
        out["const_mult_p"][bits_d] = {"min": mn, "rho": mn.bit_length() / bits_d, "ranks": ranks}
        print(f"(d) const-mult by p, b={bits_d}: min rank {mn} rho={mn.bit_length()/bits_d:.3f} (natural {ranks[0]}, {ranks[1]})", flush=True)

    json.dump(out, open("rank_lemmas_x5b.json", "w"), indent=1)
    print("done", flush=True)

if __name__ == "__main__":
    main()
