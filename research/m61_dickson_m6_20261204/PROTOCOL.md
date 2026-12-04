# Frozen local protocol: six-column Dickson section and triple table

Date: 2026-12-04 UTC. Draft PR #6748 is a separate lane under the
existing E40 `p^(2/5)` goal. This is an exact toy reference and a cost
test, not a complete ECDLP method or a PCC claim.
Pre-run amendment 1 (after independent audit, before any scientific run):
the first source freeze only checked a corrupted target in memory. The
replacement source prints every witness and a deterministic first
witness; a separately compiled native verifier parses the raw TSV,
reconstructs all signed six-tuples by an independent group law, and
rejects a one-field corrupted raw row. Keep both source commits in
history. No result was measured under the first source freeze.

## Question and identity

On `E/Fp: y²=f(x)=x³−3x+40`, let the coordinate target be affine
`R=(r,s)`, outside the Dickson base. A section in `L(7O)` through `−R`
has the normalized form

```
F(x,y)=A(x)+U(x)y,
A(x)=a x³+b x²+c x+d, U(x)=x²+u x+v,
d=s U(r)−a r³−b r²−c r.
Q6(x)=[f(x)U(x)²−A(x)²]/(x−r).
```

`Q6` is monic sextic. A section through six distinct rational Dickson
columns summing to `R` has a nonzero `x²y` coefficient: otherwise its
pole order is at most six but it has seven zeros. Thus it admits this
unique normalization. Conversely, if `Q6` divides squarefree split
`D_B`, each of its six roots is a base x-column, and `U` cannot vanish
there: a common root of `U,A` would be a repeated root of `Q6`.
Recover `y=−A/U` and independently check all curve equations, distinct
columns and group sum. This identity checks supplied parameters in
`O(log B)` fixed-width field operations. It does not find `(a,b,c,u,v)`.

## Frozen exact toy reference

- Prime `p=131071`, degrees `B=16,32`, Cayley seed `a=5` in
  `Fp[i]`, `i²=−1`; use the norm-one generator
  `g=((a²−1)+2ai)/(a²+1)` and `z=g^((p+1)/(4B))`.
- Enumerate the `B` roots `x_j=z^(2j+1)+z^(−2j−1)`, retaining rational
  columns and both ordinate signs. Require all roots distinct and
  `D_B(x_j)=0`; scan all field x-values only in the independent audit.
- Base generator `G=(0,81538)`, independently check `#E=131017`,
  `[131017]G=O`, `[131017/37]G≠O`, `[131017/3541]G≠O`.
- Query exactly the 128 known-log coordinate targets `[k]G`,
  `k=1,...,128`, for each degree. No scalar may be supplied to the
  relation-query routine; the scalar is solely for target preparation
  and downstream known-log equations.
- Index all signed, three-distinct-column sums, then query each target
  by complementary lookup. Count only pairs where every index in the
  left triple is smaller than every index in the right triple. This
  canonical partition gives every signed six-distinct-column tuple
  exactly once. Record all triple entries, complementary candidates,
  valid tuples, wall time and a deterministic first witness per target.
- Independently enumerate all signed six-distinct-column tuples and
  compute their sums using a separate point-addition path. Compare
  exact target counts, complete miss decisions, all relation witnesses
  and deterministic first witnesses. The producer uses Jacobian
  addition for this direct cross-check; the separate verifier uses
  Euclidean-inverse affine addition and a full-field x-scan. Require
  exactly the B16/B32 × k1..128 rows, one summary per degree and all
  matching relation/descent receipts. Reject malformed, missing and
  duplicate records.
  For a found tuple derive the normalized section, divide its norm,
  check `Q6|D_B` and replay all six points. Corrupt one reported target
  x coordinate in a copy of raw TSV, leaving all other fields
  byte-identical, and require the independent verifier to reject it.
- Treat each relation to `[k]G` as a row in the base-log system. Report
  rank modulo both prime factors `37,3541` of `N`. If both ranks
  cover all columns, solve each system, combine with CRT, and verify
  every recovered log by scalar multiplication of `G`. Then take
  `Q=[257]G` as a held-out coordinate target, try deterministic shifts
  `Q+[t]G` for `0≤t<128`, and verify any recovered log against
  `257` only after the coordinate descent. Charge every failed shift.
  A target already in the base takes an explicit direct-lookup branch.

Freeze one release binary built from the committed source, with its
SHA-256. Use a 2 GiB address-space cap and 120 s wall cap for the native
toy run; timeout, allocation failure, missing audit or partial table is
a censor, never a certified miss. Keep raw stdout/stderr and source/binary
hashes. The audit's `O(p)` base/order scan is validation work and cannot
be reused as algorithmic setup.

## Cost and decision gate

Let `L` be rational x-columns, `N=#E(Fp)`, and
`M=8*binom(L,3)` signed triple entries. The reference has `Theta(M)`
setup and `Theta(M+matches)` query work for each coordinate target,
plus memory `Theta(M)`, with arithmetic explicitly counted. Direct
six-tuple enumeration has `64*binom(L,6)` candidates. Under a
uniform-sum model, fixed-target relation supply is
`lambda6≈64*binom(L,6)/N≈B^6/(720N)` when `L≈B/2` and no zero
ordinates. At `B≈p^(1/5)`, supply is `Theta(B)` per residual, but the
triple table is `Theta(B^3)`, already above the desired `Õ(B²)`
total. An `Õ(B²)` multi-output method would still need measured
coordinate witness/miss completeness, setup, independent row rank,
sparse solve, known-log residual work and arbitrary-target descent.

Success for this bounded test means exact producer/audit agreement and
a measured relation/rank profile. It does **not** admit an exponent
claim. A proposed fast extractor advances only if it outputs `Theta(B)`
independent rows for one or a constant number of honest residuals in
`Õ(B²)` total, with these other costs charged. If the table remains
cubic, report that precise failure without reclassifying supply as an
algorithmic speedup.
