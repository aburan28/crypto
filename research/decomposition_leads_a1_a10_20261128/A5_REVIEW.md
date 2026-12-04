# Independent adversarial review of the A5 determinant/VFDOPI reduction

Date: 2026-11-29. Every conclusion here is `[pcc:unverified]`.

## Verdict

The exterior-algebra reduction is algebraically sound for **pairwise-distinct
leaves**, and its conversion from an `M^q` VFDOPI query with `M=Theta(N^2)` to
the literal exponents

```text
s = 2,
t = m - 4 + 2q,
s + t = m - 2 + 2q
```

is correct. Thus `q<1/2` crosses the bare inequality `s+t<m-1`.

It does **not**, as currently written, construct the exact unrestricted oracle
specified in `A5_WORKSTREAM.md`, and the bare inequality is not the applicable
Theorem-20 sub-rho criterion for most of these parameters. Two obligations are
material: the repeated-leaf/Hermite construction and the theorem's branch
condition. Consequently the reduction is a useful distinct-leaf intermediate
problem, not yet a sufficient A5 construction. `[pcc:unverified]`

## Check 1: evaluation determinant

Put `d=m+1` and `V=L(d O)`. On a genus-one curve, `dim V=d`. For `d`
distinct affine points `R_1,...,R_d`, rank loss of the evaluation matrix is
equivalent to a nonzero `f in L(d O)` vanishing on all `R_i`. The `d` distinct
zeros exhaust the degree-`d` pole allowance, so

```text
div(f) = R_1 + ... + R_d - d O.
```

The divisor is principal exactly when `R_1+...+R_d=O` under the usual
`Pic^0(E) ~= E` identification. With `R_d=-T`, this is exactly
`P_1+...+P_m=T`. The sign, dimension, and number of columns in the workstream
are correct. `[pcc:unverified]`

## Check 2: exterior split and quotient dimension

For `m-4` explicitly enumerated leaves, the query wedge `u` has degree
`1+(m-4)=m-3`. Two stored pair wedges have degree two each, and

```text
(m-3) + 2 + 2 = m+1 = dim V.
```

Hence `u wedge a wedge b` is a scalar top form and vanishes exactly when the
corresponding distinct evaluation rows are dependent. Quotienting by the
`m-3` dimensional span represented by nonzero `u` leaves dimension four.

The phrase "two projected two-planes intersect" needs one qualification:
one projected pair can degenerate to a line or zero. The wedge test still
handles those cases exactly, but the projected objects are not always
two-planes. An implementation must retain the degenerate cases rather than
assuming two full-rank planes. `[pcc:unverified]`

## Finding 1: repeated leaves are not covered

The ordinary evaluation determinant is identically zero when a point is
repeated, independently of the group sum. For example, with `m=5` and a tuple
`(P,P,P,P,P)`, five equal evaluation rows force determinant zero even when
`[5]P != T`. This is a false positive for the claimed unrestricted oracle.

Distinct-colour coding does not repair this: one source vertex receives one
colour, so the same factor-base index cannot occupy two distinct colour
classes. A deterministic perfect-hash family can cover every tuple of
**distinct** indices with only an `N^{o(1)}` factor (typically logarithmic for
fixed `m`), but it cannot cover multiplicities. Random colouring has constant
success probability for a fixed distinct tuple, yet cannot certify exact
`none` after a bounded number of trials.

Hermite jets are a plausible repair, but the repair has not been supplied.
It must enumerate the constant number of multiplicity patterns, replace the
repeated evaluation rows at a point by local derivatives of orders
`0,...,e-1`, handle the case that `-T` itself equals a factor-base point, and
redefine pair records and source-disjointness for deliberate repetitions.
The present VFDOPI interface explicitly demands source-disjoint records, so it
cannot represent those cases as stated. Fixed `m` suggests this repair need
not change exponents, but exactness and witness recovery require a proof and
an executable finite control. `[pcc:unverified]`

If the intended oracle is deliberately restricted to distinct-index
relations, that restriction must instead be stated in the interface and in
the relation-yield hypothesis; `none` then means no distinct decomposition,
not no decomposition at all. `[pcc:unverified]`

## Finding 2: the Theorem-20 branch condition changes the threshold

The committed statement of Theorem 20 is piecewise. After the conventional
linear-algebra floor, it says:

```text
if s_0 - t >= 1:  sub-rho iff s_0 + t < m - 1;
if s_0 - t <  1:  sub-rho iff t < m/2 - 1.
```

For this reduction, `s_0=2` and `t=m-4+2q`. Therefore:

- `m=5, q=0` lies on the first-branch boundary `s_0-t=1` and gives exponent
  `2/5`.
- `m=5, q>0` is in the second branch, where sub-rho requires
  `1+2q<3/2`, namely **`q<1/4`**, not merely `q<1/2`.
- For every `m>=6` and `q>=0`, it is in the second branch and cannot be
  sub-rho: at `m=6,q=0`, `t=2=m/2-1`, already the strict boundary; larger
  `m` or `q` is worse.

Equivalently, the relation exponent produced by the theorem is

```text
m=5, q=0:       E_rel = 2/5;
m=5, q>0:       E_rel = (2+2q)/5;
m>=6, q>=0:     E_rel = (m-3+2q)/m >= 1/2.
```

Thus `q<1/2` really does satisfy the user's *literal* inequality
`s_0+t<m-1` for all fixed `m`, but that inequality is a valid Theorem-20
sub-rho test only when `s_0-t>=1`. The workstream should not call it a
Theorem-20 construction for every `m=5..9` without this qualification.
`[pcc:unverified]`

## Cost audit

Subject to a valid VFDOPI primitive, the exponent ledger itself is complete at
the coarse level:

- `Theta(N^2)` pair construction and storage gives preprocessing exponent two;
- `Theta(N^(m-4))` remaining-leaf choices are explicit;
- each `M^(q+o(1))` query costs `N^(2q+o(1))`;
- constant-dimensional evaluations, wedges, tuple recovery, and one elliptic
  point-sum verification do not change the exponents;
- ordered choices, fixed colour patterns, and the fixed number of
  multiplicity partitions affect only `N^{o(1)}` or constant factors.

This accounting assumes VFDOPI returns an exact source witness or an exact
negative result. A reporting-only incidence detector, a randomized sampler
that can miss a unique witness, or a data structure that returns arbitrarily
many overlapping/degenerate candidates does not meet the ledger. The output
size and all rejected candidates remain charged. `[pcc:unverified]`

## Revised discriminating obligations

Before treating VFDOPI as a sufficient A5 reduction:

1. either restrict the relation oracle explicitly to distinct indices and
   justify its yield, or give the confluent/Hermite construction for every
   fixed multiplicity pattern and a finite false-positive control;
2. state whether the goal is only the literal `s+t<m-1` screen or the full
   piecewise Theorem-20 sub-rho criterion;
3. for a full Theorem-20 result, focus first on `m=5` and require
   `q<1/4` for positive `q`; the proposed `q<1/2` lemma is insufficient;
4. retain the bilinear wedge predicate itself as the exact core, including
   degenerate projected-pair cases.

No VFDOPI data structure was constructed in this review, so A5 remains open
and its no-experiment rule remains in force. `[pcc:unverified]`
