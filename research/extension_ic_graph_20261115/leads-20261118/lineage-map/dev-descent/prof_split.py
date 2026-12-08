#!/usr/bin/env python3
"""prof_split.py — dev analysis of the NAGAO_PROF per-residual JSONL.

Aggregates the replay tally's per-kind primitives across residuals: the
symbolic/matrix-build share (WordOp-family) vs the reduction share
(FieldMul/FieldAdd — row_ops charges one mul + one add per row operation),
and cross-checks the replay share of the total Nagao work against the
2026-12-03 profile record (replay 0.613, linear 0.38, post 0.005).

Usage: python3 prof_split.py <prof.jsonl> [<prof.jsonl> ...]
DEV tooling (the nagao-early-abort lane's analyze.py pattern); not frozen
analysis. All numbers [pcc:unverified].
"""
import json
import sys
from collections import defaultdict


def load(path):
    recs = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                recs.append(json.loads(line))
    return recs


def num(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return 0


def gates(b):
    """bitop/v1 gate prices for a b-bit prime field (bitops.rs fp module)."""
    def int_add(w): return 5 * w
    def int_mul(w): return w * w + 5 * w * max(w - 1, 0)
    def f_add(w): return 2 * int_add(w) + 3 * w
    def f_mul(w): return 2 * int_mul(w) + f_add(w)
    def f_inv(w): return 2 * w * f_add(w)
    return {"field_add": f_add(b), "field_mul": f_mul(b), "field_sqr": f_mul(b),
            "field_inv": f_inv(b), "word_op": 64, "hash_probe": 4 * b}


def priced_split(prims, b):
    g = gates(b)
    out = {}
    for k, v in prims.items():
        if k in g:
            out[k] = v * g[k]
    return out


def main():
    import math
    b_default = 10  # p = 1009 -> bits = 10
    for path in sys.argv[1:]:
        recs = load(path)
        print(f"== {path}: {len(recs)} residuals")
        # price fields are strings of the priced bitops (price_all)
        tot = defaultdict(int)
        prims = defaultdict(int)
        statuses = defaultdict(int)
        n_replay = 0
        replay_price = 0
        nagao_price = 0
        lin_price = 0
        post_price = 0
        per = []
        for r in recs:
            nag = num(r.get("nagao"))
            rep = num(r.get("replay"))
            lin = num(r.get("lin"))
            post = num(r.get("post"))
            nagao_price += nag
            replay_price += rep
            lin_price += lin
            post_price += post
            statuses[r.get("status", "?")] += 1
            if r.get("replay") is not None:
                n_replay += 1
                per.append((rep / nag if nag else 0.0, r.get("i"), rep, nag))
            rp = r.get("replay_prims") or {}
            for k, v in rp.items():
                prims[k] += num(v)
        print(f"  nagao total priced: {nagao_price:,}")
        print(f"  replay priced:      {replay_price:,}  ({replay_price/nagao_price:.3f} of nagao)" if nagao_price else "")
        print(f"  lin priced:         {lin_price:,}  ({lin_price/nagao_price:.3f})" if nagao_price else "")
        print(f"  post priced:        {post_price:,}  ({post_price/nagao_price:.3f})" if nagao_price else "")
        print(f"  residuals with a replay: {n_replay}/{len(recs)}")
        print(f"  statuses: {dict(statuses)}")
        if prims:
            print("  replay tally primitives (counts):")
            for k, v in sorted(prims.items(), key=lambda kv: -kv[1]):
                print(f"    {k}: {v:,}")
            fm = prims.get("field_mul", 0) + prims.get("FieldMul", 0)
            fa = prims.get("field_add", 0) + prims.get("FieldAdd", 0)
            wo = sum(v for k, v in prims.items() if "word" in k.lower())
            pr_ = sum(v for k, v in prims.items() if "probe" in k.lower() or "hash" in k.lower())
            if fm + fa + wo > 0:
                print(f"  replay kind split (counts): mul+add {fm+fa:,} | word {wo:,} | probe {pr_:,}")
                print(f"    mul+add share: {(fm+fa)/(fm+fa+wo+pr_):.3f}  word share: {wo/(fm+fa+wo+pr_):.3f}")
            # the priced split (bitop/v1, p = 1009 -> b = 10): the replay's
            # priced total from the record is the check
            ps = priced_split(prims, 10)
            tot_ps = sum(ps.values())
            if tot_ps > 0:
                print("  replay priced split (b=10): " + "  ".join(
                    f"{k} {v/1e9:.1f}e9 ({v/tot_ps:.3f})" for k, v in sorted(ps.items(), key=lambda kv: -kv[1]) if v > 0))
                red = ps.get("field_mul", 0) + ps.get("field_add", 0)
                print(f"    reduction (mul+add) share of replay: {red/tot_ps:.3f}  "
                      f"symbolic/build (word) share: {ps.get('word_op', 0)/tot_ps:.3f}")
        if per:
            per.sort()
            print(f"  per-residual replay share: min {per[0][0]:.3f} (t{per[0][1]})  max {per[-1][0]:.3f} (t{per[-1][1]})  "
                  f"mean {sum(x[0] for x in per)/len(per):.3f}")
        # the reduction's two halves (prof_reduce.py instrumentation):
        # reduce_ops (the pair-row reducer pass) vs rref_ops (the rref
        # echelon form of the surviving rows); the replay's row_ops total
        # is the field_mul count (each row op charges one mul + one add)
        red = sum(num(r.get("reduce_ops")) for r in recs)
        rref = sum(num(r.get("rref_ops")) for r in recs)
        fm_total = prims.get("field_mul", 0)
        if red + rref > 0:
            print(f"  reduction halves (row-ops): reducer pass {red:,} ({red/(red+rref):.3f})  "
                  f"rref echelon {rref:,} ({rref/(red+rref):.3f})")
            if fm_total:
                print(f"    coverage: (red+rref)/field_mul = {(red+rref)/fm_total:.3f} "
                      f"(the rest: interreduction + other count_ops sites)")


if __name__ == "__main__":
    main()