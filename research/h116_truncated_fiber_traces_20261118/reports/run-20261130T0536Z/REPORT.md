---
title: "H116 rational-two-torsion compatibility census"
date: "2026-11-30"
geometry: margin=0.75in
fontsize: 10pt
---

Status: replay-qualified finite census; all claims remain `[pcc:unverified]`.

# Result

The rational-two-torsion compatibility screen did not collapse the frozen
`AGL(2,Z/4)` collision. Of 33 exact affine conjugacy classes, 18 occur as the
restriction of some `F in GL(2,Z/8)` fixing a nonzero two-torsion vector. Five
quotient-decorated signatures still contain multiple exact classes, giving 11
unordered class pairs. The preregistered order-three classes `3/6/9` have no
compatible lift, exactly as predicted.

![Compatibility screen and successor](compatibility.png)

The exact producer result is
[`result.json`](../../evidence/h116-r2t-46360683864/result.json); the full
artifact manifest, replay and independent-verifier receipt are in the same
directory.

# Method and controls

For every matrix in `GL(2,Z/8)` and each nonzero `T in (Z/8)^2[2]`, the
producer retained `F*T=T`, enumerated every `beta` with `4*beta=T`, and checked
pointwise that

```text
F(beta+2u) = beta + 2((F mod 4)u + (F beta-beta)/2)
```

for all `u in (Z/4)^2`. All sixteen origins had to give one exact affine
conjugacy class. A separately written verifier used canonical-minimum
conjugates rather than the producer's class-partition walk.

The qualified GitHub workflow executed three byte-identical producers and two
complete verifier matches. It checked 1,536 linear elements, 4,608 marked
torsion tests, 24,576 origins and 393,216 restricted fiber points. The
verified ZIP [pcc:unverified] is artifact `15350530441`, digest
`399523a8558de211ede2943b8b2cacc8902706684c68122a3984d6c0f4d7788f`.

# Algebraic interpretation

The frozen first survivor is classes 17 and 22 with shared signature

```text
full=1x8,2x4|parents=q1[1x4];q1[1x4];q1[2x2];q1[2x2].
```

Their linear determinants are respectively 3 and 1 modulo 4. Since elliptic
Frobenius on `E[4]` has determinant `p mod 4`, the pair cannot vary within one
base prime. This is a useful realization control but not a within-curve scalar
feature.

The first collision that remains after conditioning on both linear trace and
determinant is classes 16 and 25. Both have trace 2 and determinant 1 modulo
4 and the same full parent-decorated cycle signature. Their linear fixed
subgroups differ: the identity fixes all 16 elements of `E[4]`, while
`[[1,0],[2,1]]` fixes exactly the eight vectors with even first coordinate.
Thus the count of rational `E[4]` points supplies a concrete finite-field
classifier not present in the cycle control.

# Sources and novelty boundary

The typed affine object is established in Jones--Rouse,
<https://arxiv.org/abs/0706.2384>; Cerchia--Rouse,
<https://arxiv.org/abs/1909.07468>; and the rational-two-torsion setting of
Liang--Rouse, <https://arxiv.org/abs/1810.10583>. These sources do not supply a
generic scalar decoder from the class distinction. The search record is not a
novelty proof.

# Next experiment

Protocol `H116-CHIRAL-FROBENIUS-AFFINE-CLASS-FINITE-FIELD-004` retains 17/22
as a determinant control and freezes 16/25 as the first same-characteristic
candidate. It will reuse the unchanged five-curve, 1,520-target panel, classify
the eight ordered marked fibers using their cycle signature, trace,
determinant and rational `E[4]` count, and compare the resulting class bit to a
signature-only control under 4,096 within-curve shuffles.

# Claim boundary

This is fixed finite-group and replay evidence. It does not establish a
scalar-label predicate, ECDLP recovery, generic construction cost,
subexponential runtime or any speed improvement. [pcc:unverified] Independent replay is not a
signed PCC verification.
