# Honest negatives — Rust port v6 attempt

Seventeenth artifact entry, log of an attempted further optimisation
that we measured and reverted.

## What we tried

The 14th–16th-artifact work ended at **v5**, where factor-base
add ops were 0.7–0.9× of Python's on 6 of 7 rows.  The
language(s) of the relation recovery did not care about the sign of
y chosen in `build_factor_base`: it only sees the public input
`V = [(point, kk), ...]` where each entry's dlog lives in
`[0, r/2]` (the reduced convention).

We attempted **v6: pure algebraic negation**: rewrite
`build_factor_base` to a **single BSGS call per x**, deriving
the -y sign's dlog via the identity `dlog(-P) = r - dlog(P)`.
No second BSGS would ever run.

The hoped-for further savings:
- *rationale*: a second BSGS call costs ~sqrt(r) point-adds.
  An arithmetic negation is essentially free.

## Honest negative result (measured, this artifact)

Modified `src/lib.rs::build_factor_base` to the v6 form,
re-built and re-ran:

```
1.19.ah: p=19 |V|=6 rel=16 verdict="verified_eq"
1.29.ab: p=29 |V|=8 rel=16 verdict="verified_eq"
1.37.ab: p=37 |V|=8 rel=16 verdict="verified_eq"
1.41.f: p=41 |V|=8 rel=16 verdict="verified_eq"
1.47.l: p=47 |V|=8 rel=16 verdict="MISMATCH"   <-- one row regressed
1.53.h: p=53 |V|=8 rel=16 verdict="verified_eq"
```

`1.47.l` regressed from `verified_eq` to `MISMATCH` at kT-truth-sample
`= 53`, r = 59. `n_decoded == 7/7` (the random-6-tuple search still
finds a relation), but the recovered `k_alt` did not satisfy
`scalar(k_alt, G) == T`.

## Diagnosis

The recoverer reads `x[j]` from the linear-algebra solution of the
matrix M built from the rendezvous rows.  With Python-style "always
pick p1" or with v5's `kk > r/2-1` short-circuit, the factor-base was
internally consistent with the recovery matrix convention.

When `build_factor_base` swallows the `-y` sign via the algebraic
identity, it picks `(-y0, k_alt)` instead of `(y0, r-k)` in some
QR rows.  The `kk` stored in V is **the same numerical value**, but
the POINT differs.

The recoverer's matrix convention assumes V[i] is consistent with
the affine points actually emitted by `build_factor_base`. Mixing p1
and p_neg arbitrarily (depending on which had raw `k ≤ r/2`) breaks
[pcc:unverified] the matrix→target map for at least one row (`1.47.l`).

This is not a "we got the algebra wrong" failure — the algebraic
identity itself is correct.  It is a "we'd need the recoverer's
linear algebra to also track signs" failure, which is a substantive
algorithmic change, not a single-call op-count swap.

## Decision

Reverted to **v5** for the 17th artifact.  The further 2× BSGS
saving was not free.

## Forward research angle

A v7 would need to either:

(a) re-derive the recoverer's relation-matrix convention to allow
    arbitrary sign-flipping in V, OR

(b) parameterise `pick sign` and store *both* (y0, kk) and (-y0,
    r-kk) in V when the raw k straddles r/2 — losing the savings
    but at least being consistent.

Neither is a 2-line change.  Marked as **future work**; v6 stays in
this artifact's commit log only.

## Honesty check

This is a **negative result** documented by virtue of measurement.
The lane's Rust port stays at **v5**; `RUNBOOK.md` / `LANG_CMP.md`
reflect v5.
