# Tensor-framing ECDLP leads — proposals, 2026-12-17

Four leads, raised in conversation on 2026-12-16/17 under the question "can an
elliptic curve be carried into a tensor that still adheres to the group law?".
Each is stated as mechanism, exact claim, preregistered prediction, cheapest
discriminating test, and falsification criterion.

**Status of this file: proposals only.** No experiment has been run, no
`PCC-*` id is minted, no claim here has standing. Every in-repo number quoted
is that producer's assertion `[pcc:unverified]`.

**The framing itself, stated honestly up front.** Point addition is a rational
map; tensor contraction is multilinear. The group law does not become a
contraction. The faithful construction — the group algebra's structure
constants `T_ijk = 1` iff `P_i + P_j = P_k` — is the Cayley table in tensor
clothing: `n x n x n`, sparse, and it discards exactly the geometry that makes
the curve interesting. So no lead below rests on "the curve is a tensor". Each
rests on a specific multilinear object that already exists in the theory.

---

## L1 — `LEAD-TEN-pairing-transfer-independent-point`

**Status: CLOSED in scope. Do not re-propose.** Recorded here so it is not
re-raised.

**Mechanism.** The Weil pairing is bilinear, hence genuinely a tensor, and
Galois-equivariant — but alternating, so `e(P,P) = 1` and it is blind on the
cyclic subgroup where ECDLP actually lives. Pairing against a point independent
of `P` escapes the collapse and carries the DLP into `F_(q^k)`, where index
calculus is subexponential. This is MOV / Frey-Ruck.

**Why it is closed here.** `research/transfer_audit_20261011/` already prices
this route per curve against matched rho, with controls that show the
instrument detects a win where one exists `[pcc:unverified]`:

| curve | route | priced gap vs matched rho | verdict |
|---|---|---|---|
| B-163 | `pairing:tate_mov_frey_ruck` | +253.4 bits | no weakness found in scope |
| BN254 *(boundary control)* | `pairing:tate_mov_frey_ruck` | +3.2 bits | no weakness found in scope |
| BLS12-638 *(boundary control)* | `pairing:tate_mov_frey_ruck` | **-7.1 bits** | no weakness found in scope |

The negative figure on BLS12-638 is the calibration that matters: on a
pairing-friendly curve the transfer does price below rho, so the route is not
mis-instrumented — it simply does not reach curves whose embedding degree
`k = ord_r(q)` is of the order of `r`.

**Falsification of the closure.** A standard-curve instance whose `k` is small
enough that `L[1/3]` in `F_(q^k)` prices below matched rho across the §5a
0 / 0.1 / 1 GAE band. None is expected; the deployed curves are chosen against
exactly this.

**Action.** Record as refuted-with-evidence in the lead atlas for
high-embedding-degree curves. No work scheduled.

---

## L2 — `LEAD-TEN-summation-macaulay-tensor-rank`

**Status: live, with a relabelling risk flagged up front.**

**Mechanism.** The degree-`d` Macaulay matrix of the Semaev summation system is
a flattening of a structure tensor. Tensor and border rank of a flattening bound
its rank profile, and the rank profile is what the solving degree reads off. So
"tensor rank" and "solving degree" are not analogies here — they are two
readings of the same matrix.

**Exact claim.** Border rank of the symmetrized Semaev structure tensor at
degree `d` predicts the measured Macaulay rank profile at least as well as the
current controlling invariant (the degree of regularity of the affine Semaev
ideal).

**Preregistered prediction.** On the frozen block-split panel
(`src/cryptanalysis/pdp_split_fp.rs`), rank-based prediction and measured
profile agree to within one degree on at least 80% of cells.

**Cheapest discriminating test.** Reuse the corrected instrument from the
pinned goal and compute flattening ranks on cells that are *already measured*.
No new execution environment, no new benchmark record.

**Falsification.** Disagreement by two or more degrees on a third or more of
cells, **or** agreement no better than the existing invariant.

**Risk flag.** This is the lead most likely to be an accounting change rather
than a substantive one, and the success criterion excludes relabelling. It earns
its place only through the measured prediction above — not through the
reformulation being elegant. It is further constrained by
`LEAD-ICP-digit-presentation-solving-degree`, which forecloses a bounded fall
degree for the digit-presented prime-field system, and by
`MEAS-GB-CG-SUMMATION-DREG-UNDEFINED`.

---

## L3 — `LEAD-TEN-isogeny-class-contraction-structure`

**Status: live. This is the Tier 2 question in tensor language.**

**Mechanism.** A horizontal isogeny class carries the CM action of `Cl(O)`; the
"tensor" is that action's structure constants. Distinct orders `O' ⊂ O` in one
class have distinct class groups, so any asymmetry must live in the **vertical**
(order-changing) direction, not the horizontal one.

**Why horizontal is already excluded.** Jao-Miller-Venkatesan give, under GRH,
expander mixing and random self-reducibility of ECDLP *within a fixed
endomorphism ring* `[pcc:unverified]` — which is precisely an argument that no
gap exists horizontally. Pointer:
`docs/ic/RESEARCH_ISOGENY_CONDUCTOR_GAP_20261007.md`.

**Standing in-repo constraint.** `research/class_group_bridge_lemma_20261202/`
Lemma D(b): under H7 (`r ∤ h(O)` for every `O`) every homomorphism
`G -> Cl(O)` is trivial `[pcc:unverified]`. Any mechanism proposed here must
either violate H7 or not factor through `Cl(O)`. Stating which of the two it
does is a precondition for scheduling work on it.

**Exact claim.** There exist `O' ⊂ O` in one isogeny class and a target order
`r` such that ECDLP on a curve with `End = O'` costs a super-polylog factor less
than on `End = O`, with the vertical isogeny fully charged.

**Cheapest discriminating test.** The transfer graph already specified in this
thread: for small `p`, build the graph of orders in one class, price every
vertical step, and measure whether any order-pair shows a gap that survives the
charge, across the §5a band.

**Falsification.** No order-pair shows a gap exceeding the charged cost of the
vertical isogeny connecting them.

---

## L4 — `LEAD-TEN-tate-module-frobenius-nonalternating`

**Status: reframed from a search into a closure target.**

**Mechanism as originally raised.** Find a Galois-equivariant bilinear form on
the Tate module `T_l(E)` that is *not* alternating, so that it fails to vanish
on the diagonal and therefore sees `⟨P⟩`.

**Why the search is likely empty.** `T_l(E)` is rank 2 over `Z_l`. The Weil
pairing is the Galois-equivariant alternating form on it, with determinant the
cyclotomic character. On a cyclic prime-order subgroup `⟨G⟩`, a bilinear form
compatible with the group law and equivariant under Frobenius is pinned up to
scalar and vanishes on the diagonal. The blindness is a theorem about rank-2
representation theory, not a gap in anyone's construction.

**Reframed objective.** Aim at the closure rather than continue the search: no
nondegenerate Galois-equivariant bilinear form exists on `⟨G⟩`. A closure is
worth more here than another failed construction, it is theorem-shaped, and it
matches the Lean formalisation objective already standing in this thread.

**Discharge criterion.** Either exhibit such a form, or settle non-existence.
Either settles it; the second is the expected outcome and the one worth the
effort.

---

## Relationship between the four

L1 is closed and recorded only to stop it recurring. L2 is the current lane,
and its risk is that it renames what is already measured. L3 is the Tier 2
lane and carries a named in-repo constraint it must answer first. L4 should
stop being a search and become a theorem. If only one is scheduled, L3 is the
one whose answer is not already partly known.
