#!/usr/bin/env python3
"""Tabulate the Spec A rows: observed terminating degree against the bound.

Reads this directory's ``*.jsonl`` row files (the ``--engine f4`` arm and the
``--engine dreg`` arm, which the pilot writes with ``--out``) and prints one
table per arm plus the paired read-out that Spec A asks for.

It computes nothing the instrument did not measure: every column is a field of
the row. Censored cells (``timed_out``, ``dreg_censored_at``,
``syz_censored_at``) are printed as bounds, never dropped.

Usage, from the repository root:

    python3 research/pkm_f4_profile_fp20_20261215/tabulate.py [DIR]
"""

import json
import pathlib
import sys
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent


def load(d):
    """All rows of every .jsonl in d, tagged with their file."""
    out = []
    for f in sorted(pathlib.Path(d).glob("*.jsonl")):
        for line in f.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if not isinstance(r, dict) or r.get("m") is None:
                continue  # the trailing summary object the pilot appends
            r["_file"] = f.name
            out.append(r)
    return out


def f4_table(rows):
    cols = [
        ("t", "t"),
        ("N", "N"),
        ("n_vars", "vars"),
        ("n_equations", "eqs"),
        ("solving_degree_max", "D_obs"),
        ("degree_reached", "D_reached"),
        ("last_productive_degree", "D_lastprod"),
        ("max_rows", "max_rows"),
        ("max_cols", "max_cols"),
        ("max_cols_to_solution", "cols_to_sol"),
        ("steps", "steps"),
        ("basis_len", "basis"),
        ("ms", "ms"),
    ]
    print("\n## Observed arm: terminating solving degree and Macaulay shape\n")
    print("| engine | " + " | ".join(h for _, h in cols) + " | sat | censored |")
    print("|" + "---|" * (len(cols) + 3))
    for r in sorted(
        rows, key=lambda r: (str(r.get("engine")), r.get("t") or 0, str(r.get("target")))
    ):
        cens = []
        if r.get("timed_out"):
            cens.append("budget")
        if r.get("pairs_above_bound"):
            cens.append(f"pairs>bound={r['pairs_above_bound']}")
        vals = []
        for k, _ in cols:
            v = r.get(k)
            vals.append(f"{v:.0f}" if isinstance(v, float) else ("-" if v is None else str(v)))
        sat = "refutation" if r.get("inconsistent") else "solve"
        print(
            f"| {r.get('engine')} | "
            + " | ".join(vals)
            + f" | {sat} | {', '.join(cens) if cens else 'no'} |"
        )
    if any(r.get("timed_out") for r in rows):
        print(
            "\n`censored = budget` means the cell hit `--budget`: its `D_obs` is a "
            "**lower bound** on the terminating degree, not the terminating degree."
        )


def dreg_table(rows):
    print("\n## Bound arm (--engine dreg): Hilbert function, D_reg, syzygy first fall degree\n")
    print("| t | N | D_reg | reached | ffd_syz^K | ffd_syz^K+ | HF(d) | censored |")
    print("|---|---|---|---|---|---|---|---|")
    for r in sorted(rows, key=lambda r: (r.get("t") or 0, str(r.get("target")))):
        hf = r.get("hilbert_function") or []
        shape, verdict = hf_shape(hf)
        hfs = ", ".join(str(x) for x in hf[:6]) + (" …" if len(hf) > 6 else "")
        if shape:
            hfs += f" ({shape})"
        cens = [
            f"{k}={r[k]}"
            for k in ("dreg_censored_at", "syz_censored_at")
            if r.get(k) is not None
        ]
        if verdict == "falling" and r.get("dreg") is None:
            cens.append(f"D_reg censored at d={r.get('dreg_reached')}")
        dreg = r.get("dreg")
        dreg_s = (
            str(dreg)
            if dreg is not None
            else ("none" if verdict == "flat" else f">{r.get('dreg_reached')}")
        )
        print(
            f"| {r.get('t')} | {r.get('N')} | {dreg_s} "
            f"| {r.get('dreg_reached')} | {r.get('ffd_syz_koszul')} | {r.get('ffd_syz_koszul_plus')} "
            f"| {hfs} | {', '.join(cens) if cens else 'no'} |"
        )
    print(
        "\n`D_reg = none` is reported **only** where the Hilbert function has gone "
        "flat at a positive value: that is positive-dimensionality at infinity, so "
        "no degree of regularity exists and the governing bound is the syzygy first "
        "fall degree. Where `HF` is still *falling* at the `--hky-cmax` cutoff, "
        "nothing is concluded: the cell is reported as `D_reg > reached`, a bound."
    )


def hf_shape(hf):
    """Describe the Hilbert function's tail: flat (positive-dimensional) or still falling.

    A falling tail at the cutoff proves nothing about `D_reg`; only a tail that
    has settled at a positive value does.
    """
    if len(hf) < 3:
        return "", "short"
    a, b, c = hf[-3:]
    if c == 0:
        return "reaches 0", "zero"
    if a == b == c:
        return f"flat at {c}", "flat"
    if a >= b >= c and (a - c) <= max(2, c // 100):
        return f"settling at {c}", "flat"
    if a > b > c:
        return f"still falling at the cutoff ({a} > {b} > {c})", "falling"
    return f"tail {a}, {b}, {c}", "other"


def paired(f4, dreg):
    """The Spec A read-out: observed terminating degree against the bound, per t."""
    by_t = defaultdict(dict)
    for r in f4:
        t = r.get("t")
        d = r.get("solving_degree_max")
        if d is None:
            continue
        cur = by_t[t].get("D_obs")
        by_t[t]["D_obs"] = d if cur is None else max(cur, d)
        by_t[t]["censored"] = by_t[t].get("censored") or bool(r.get("timed_out"))
    for r in dreg:
        t = r.get("t")
        by_t[t]["ffd"] = r.get("ffd_syz_koszul")
        dreg_v = r.get("dreg")
        _, verdict = hf_shape(r.get("hilbert_function") or [])
        by_t[t]["dreg"] = (
            str(dreg_v)
            if dreg_v is not None
            else ("none" if verdict == "flat" else f">{r.get('dreg_reached')}")
        )
    print("\n## Paired read-out (Spec A Axis 1)\n")
    print("| t | D_obs | ffd_syz^K | D_reg | D_obs − ffd | reads as |")
    print("|---|---|---|---|---|---|")
    for t in sorted(k for k in by_t if k is not None):
        e = by_t[t]
        o, f, dr = e.get("D_obs"), e.get("ffd"), e.get("dreg")
        gap = o - f if isinstance(o, int) and isinstance(f, int) else None
        if gap is None:
            reads = "incomplete (one arm missing)"
        elif e.get("censored"):
            reads = f"gap >= {gap} (D_obs censored: lower bound)"
        elif gap == 0:
            reads = "at the bound -> algebraic"
        else:
            reads = f"{gap} above the first fall degree -> not pinned at the bound"
        print(
            f"| {t} | {o if o is not None else '-'}{'+' if e.get('censored') else ''} "
            f"| {f if f is not None else '-'} | {dr if dr is not None else '-'} "
            f"| {gap if gap is not None else '-'} | {reads} |"
        )
    print(
        "\nA gap above the first fall degree is **not** by itself an implementation "
        "gap: F4 is expected to terminate at or above the first fall degree. It "
        "rules out the 'already pinned at the governing bound' branch of Spec A's "
        "fork, which is the branch that would make the wall fundamental for this "
        "formulation. With no `D_reg` at `m = 3` there is no upper bound to compare "
        "against, so neither branch is established by Axis 1 alone."
    )


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else HERE
    rows = load(d)
    if not rows:
        print(f"no rows in {d}")
        return 1
    f4 = [r for r in rows if not str(r.get("engine") or "").startswith("dreg")]
    dreg = [r for r in rows if str(r.get("engine") or "").startswith("dreg")]
    ps = sorted({r.get("p") for r in rows})
    ms = sorted({r.get("m") for r in rows})
    print(f"# Spec A rows: {len(rows)} ({len(f4)} f4, {len(dreg)} dreg)")
    print(f"\nprimes: {ps}; m: {ms}; kinds: {sorted({r.get('kind') for r in rows})}")
    if len(ps) > 1:
        print(
            "\n**WARNING: more than one prime in this directory.** Spec A's whole "
            "point is to pair the two arms on ONE prime; check before reading the "
            "paired table."
        )
    if f4:
        f4_table(f4)
    if dreg:
        dreg_table(dreg)
    if f4 and dreg:
        paired(f4, dreg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
