# P-192 fixed-base quartic line closure protocol — 29 November 2026

## Question and fixed decision rule

Starting from the accepted 10,000-vertical-candidate run in
`p192_quartic_transfer_scale_20261128`, search the resulting fixed set of
9,978 affine quartic points for **every line section whose full degree-four
intersection divisor is supported in that set**. Transport every newly found
principal relation through the retained back-map `B=f_*`, independently check
the quartic and P-192 relations, and measure whether the combined row rank
exceeds the accepted vertical rank 428.

The primary positive result is at least one nonvertical closed line section
whose transported row raises the rank above 428. Any exact dependency in the
combined matrix is verified and passed to scalar recovery. If the exhaustive
bounded family contains no rank-raising row or no recoverable dependency, that
negative result is preserved; the base, search family, and decision rule are
not changed after observation. A manufactured difference of already known
vertical rows is a control, not success.

This is a finite line-family closure experiment. It is not an asymptotic
Diem factor base, a complete relation matrix for a P-192 attack, or a speedup
claim.

## Immutable input and prior evidence

The sole relation input is
`p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json`
with required SHA-256

```
2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
```

It records 9,978 affine points on the retained smooth plane quartic, 9,977
canonical projected P-192 columns, 429 split vertical fibres, and 428
non-reference rows of exact rank 428. The prior run checked all 428 divisor
classes with actual Khuri--Makdisi arithmetic and all transported rows in a
separate OpenSSL `prime192v1` implementation. Its 387.501-second relation cost,
the 578.098-second fresh map replay, and the retained 1,072.613-second upstream
construction receipt remain charged inputs; none is silently rerun or made
free.

The earlier `closed_rank_20261127` experiment exhausted its different
652-point/225-column pool and its specified line, conic, norm, residual-graph,
and ramification domains. Those domains are not rerun. This protocol's new
domain is the full line closure of the later 9,978-point pool.

## Complete bounded line enumeration

Let `S` be the 9,978 affine points in the accepted input and let `C` be the
retained plane quartic over

```
p = 6277101735386680763835789423207666416083908700390324961279.
```

The producer performs three exact enumerations.

1. It reconstructs all vertical coordinate groups. Every complete vertical
   section must agree exactly with the accepted 429 split fibres.
2. For each point `P_i`, it forms the exact field slope to every later point
   with different x-coordinate, sorts the full 192-bit residues, and records
   every repeated slope. Thus every nonvertical line containing at least
   three distinct points of `S` is found. Candidate lines are normalized and
   deduplicated before restriction checking.
3. It evaluates the unique tangent line at every point of `S`. This covers
   the remaining multiplicity patterns with fewer than three distinct support
   points, including bitangents `(2,2)`, flexes `(3,1)`, and hyperflexes `(4)`.

For every candidate, the degree-four restriction of `C` to the line is
reconstructed exactly. The candidate is accepted only if its complete root
multiset, including multiplicities and any point at infinity, consists of
points in `S`. The full product of linear factors is multiplied back to the
restriction. Singular points are forbidden by the retained smooth model.

This enumeration is complete for the declared family: a non-tangent
degree-four line section with four supported points has at least three
distinct collinear points, while every section with a repeated point is found
by the tangent scan. Vertical sections are handled separately. Lines whose
support includes a point outside `S` are deliberately out of the fixed-base
family.

## Actual relation, transfer, and rank checks

Fix the accepted reference vertical section `H_ref`. Each newly accepted line
section `H_L` represents the principal divisor

```
H_L - H_ref = div(L / L_ref).
```

The producer constructs the actual Khuri--Makdisi class and requires zero; a
formal incidence identity is not enough. It then replaces every support point
by its accepted canonical image under `B=f_*`, builds the sparse row over the
P-192 subgroup order

```
r = 6277101735386680763835789423176059013767194773182842284081,
```

and requires its elliptic-curve sum to be the identity. Sparse elimination is
run on the union of the 428 accepted vertical rows and every new nonvertical
row. It reports exact rank, left nullity, pivot count, column coverage, private
columns, maximum intermediate support, and verified left-kernel witnesses.
Every witness is multiplied into the original matrix. Recovery is attempted
only from a genuine verified dependency containing the target information
required by the retained construction; otherwise it is `not reached`.

## Independent checker and controls

The checker shares typed JSON only. It independently uses GMP field and
polynomial arithmetic for geometry and OpenSSL's named `prime192v1` group for
transport. It repeats the complete vertical-group, exact-slope, tangent,
restriction-factor, row-sum, rank, and dependency checks. Producer and checker
must agree byte-for-byte on normalized candidate lines and their complete
support multisets.

Frozen positive and negative controls are:

- recover all 429 accepted split vertical fibres and baseline rank 428;
- recover an injected collinear-triple fixture in a separate toy field,
  excluded from the research matrix;
- reject a changed pool point, omitted slope anchor, changed tangent, changed
  support multiplicity, changed transported coefficient, and changed
  dependency coefficient when applicable; and
- construct a dependency from a difference of accepted vertical relations,
  verify it, and label it control-only so it cannot satisfy the primary gate.

The run stops at the first disagreement or non-rejecting mutation.

## Cost accounting and interpretation

For builds, producer, checker, and every called Jacobian verifier, the wrapper
records command, source/input/binary SHA-256, compiler and library versions,
exit status, wall/user/system seconds, and peak RSS. Producer stage clocks
separate input validation, vertical reconstruction, secant enumeration,
tangent enumeration, restriction verification, KM checks, transport, sparse
elimination, dependency verification, recovery, and controls.

The complete ledger is

```
C_new = accepted construction + new enumeration + quartic verification
      + transfer + destination verification + sparse linear algebra
      + recovery + independent verification.
```

Nested clocks are never added twice. A zero recovery cost is allowed only if
recovery actually completes; otherwise it is reported as not reached. The
native comparison remains the ideal negation-aware Pollard-rho expectation
`sqrt(pi*r/4)` group operations, not a measured wall-clock baseline. No
advantage claim is permitted without completed recovery and a matched native
measurement.

## Literature and evidence boundaries

The factor-base/full-relation/elimination structure follows Claus Diem,
*On the discrete logarithm problem for plane curves*, J. Théorie des Nombres
de Bordeaux 24 (2012), DOI <https://doi.org/10.5802/jtnb.815>. In particular,
Diem generates relations by intersecting a plane curve with lines and requires
enough full relations for elimination. The partial-relation graph context is
Gaudry--Thériault--Thomé, *A double large prime variation for small genus
hyperelliptic index calculus* (2004),
<https://cacr.uwaterloo.ca/techreports/2004/corr2004-29.pdf>. This bounded
9,978-point base is not the asymptotic factor base of those analyses.

`scripts/research-kb status` found no executable in this checkout. Conductor
is unavailable. No repository-KB novelty claim is made. All outputs remain
`[pcc:unverified]` and unsigned separate-arithmetic evidence unless an
independent signed verdict is later supplied.

## Execution envelope

Run on one allowed CPU with a 1 GiB virtual-memory cap per worker and explicit
timeouts. The complete fixed family is one accepted invocation; development
failures are retained separately and cannot be substituted for it.
