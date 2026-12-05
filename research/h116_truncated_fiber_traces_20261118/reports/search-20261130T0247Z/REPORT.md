# H116 return-phase literature and algebraic screen

Search round: `search-20261130T0247Z`

Status: source-linked derivation and prior-art screen; no scalar labels and no
finite-field experiment were evaluated. [pcc:unverified]

## Question and scope

The preceding H116 result retained parent-decorated Frobenius cycle counts but
not a named kernel-valued return displacement.  This round asked whether an
individual return map on a four-child `[2]`-division fiber supplies a new
conjugacy invariant, and, if not, what larger algebraic object first can.

The exact object is a marked division torsor on
`E: y^2=x^3+A*x^2+B*x` over an odd prime field, with marked `T=(0,0)`.
No new curve facts, subgroup transports or ECDLP timings were used.

## Method and sources

The repository research-KB MCP tools were not exposed and the checked-in
`scripts/research-kb` wrapper reported that no `research-kb` executable was
available.  Four exact/negative/application/adjacent web searches and a local
Mathlib theorem search were used instead.  The primary sources inspected were:

1. R. Jones and J. Rouse, *Galois theory of iterated endomorphisms*,
   <https://arxiv.org/abs/0706.2384>, especially Definition/Proposition 3.1
   and the affine Frobenius action in the proof of Theorem 3.2.
2. M. Cerchia and J. Rouse, *Uniform bounds on the image of the arboreal
   Galois representations attached to non-CM elliptic curves*,
   <https://arxiv.org/abs/1909.07468>, especially the finite-level map into
   `E[ell^n] semidirect Aut(E[ell^n])`.
3. K. Liang and J. Rouse, *The density of odd order reductions for elliptic
   curves with a rational point of order 2*,
   <https://arxiv.org/abs/1810.10583>, for the rational-two-torsion affine
   2-adic setting.
4. P. Langevin's small affine-group class tables,
   <https://langevin.univ-tln.fr/project/aglconj/aglconj.html>, which list five
   conjugacy classes for `AGL(2,2)`.
5. Mathlib,
   `Mathlib/GroupTheory/Perm/Cycle/Type.lean`, theorem
   `Equiv.Perm.isConj_iff_cycleType_eq`.

The searches found established arboreal representations, Kummer images,
density calculations and affine-group class enumeration.  They did not find
a generic prime-field ECDLP scalar-parity decoder from either the local return
cocycle or an `AGL(2,Z/4)` conjugacy signature.  This is a prior-art screen,
not a novelty proof. [pcc:unverified]

## Derived obstruction

Choosing a division point identifies a four-child fiber with the torsor
`E[2] ~= F_2^2`.  Frobenius then acts as `v |-> Mv+c`.  But

```text
|AGL(2,2)| = 4 * |GL(2,2)| = 4 * 6 = 24 = |S_4|,
```

and the natural action is faithful.  Therefore `AGL(2,2)=S_4` in its action on
the four affine points.  Conjugacy in `S_4` is completely determined by the
five possible cycle types.  The proposed individual-fiber kernel return phase
is consequently a relabelling of the cycle census, not a new invariant.
[pcc:unverified]

This is narrower than a claim about the whole depth-two tree.  The complete
16-point torsor is one affine action on `E[4] ~= (Z/4)^2`; simultaneous
translation data across quotient fibers is constrained by a common matrix
and common coordinate change.  Its affine conjugacy class need not be
determined by quotient-decorated leaf cycle counts.

![From local return phase to the full torsor](return-phase.png)

Editable vector rendering: [return-phase.svg](return-phase.svg); source:
[return-phase.dot](return-phase.dot).

## Next discriminating experiment

Protocol `H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-001` freezes an exhaustive native
Rust census of all 1,536 elements of `AGL(2,Z/4)`.  The control is the complete
quotient-decorated cycle signature; the candidate is exact affine conjugacy.
Any signature containing multiple conjugacy classes supplies a concrete new
finite invariant to carry into the unchanged five-curve panel.  If no such
collision exists, the same test moves to modulus `8` without reading labels.

## Evidence boundary

The obstruction is derived from standard group actions and will be mirrored
by a Lean theorem.  The modulus-4 collision question is still preregistered,
not measured.  No source here establishes scalar decoding, a generic ECDLP
algorithm or subexponential runtime. [pcc:unverified]

