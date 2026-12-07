# PROTOCOL: LEAD-TRF-nongalois-rcf-tnfs-base

Frozen 2026-12-02, before any mod-p or norm computation. PR #6619.
Standing of every number in this directory: [pcc:unverified].

## Question

Can non-Galois ray class fields of K = Q(√−3) serve as TNFS/exTNFS **base fields**
(R = Z[t]/h(t)) for the GF(p¹²) pairing target of BN254 (EIP-197 alt_bn128) and BLS12-381,
and do they improve α / Murphy-E / norm size over the current best Galois/CM choices?
Source of the suggestion: an external chat naming H_39 = Q[y]/(y⁸ − 2y⁶ − 3y⁵ + 3y⁴ + 3y³ − 2y² + 1).

## Prior art that this lead must not repeat

- MP-number_theory-2 (`research/ic_mega_pass_20261031/report/REPORT.md` §5): killed, relabelling. It concerns the ECDLP read as an Artin symbol, not NFS norms.
- IDEA-20261109-5c783a (PR #3243): barrier class.
- LEAD-TRF-pairing-target-field-recost (`research/lead_sweep_20261110/`): SexTNFS cost model.

## Gates (in order; a failure stops the lead before any arm is scored)

- **G1 (field certificate).** Degree, signature, discriminant, automorphism count,
  Galois-closure degree, subfields, and L/K abelian with its conductor (`gp/certify_h39.gp`).
- **G2 (TNFS admissibility).** A base polynomial h of degree η needs η | 12 (k = 12 = ηκ)
  and h **irreducible mod p** (p inert in Q[t]/h). Test every candidate field and each of its
  subfields of degree dividing 12 against both primes (`gp/admissible.gp`).
- **G3 (scoring).** Only fields that pass G2: α, Murphy-E and log₂ norm product at matched
  η, κ, sieve region and seed, against the published baseline pairs. The arm wins only if its
  log₂ norm product (or its Murphy-E) beats the baseline by more than the A/A spread.

## Preregistered prediction for G2 (derived before computing)

Both primes satisfy p ≡ 1 (mod 3), so p splits in K. Hence for every field F ⊇ K the
residue degree of every prime above p is at most [F:K]. So p is never inert in F, and
no defining polynomial of F is irreducible mod p. Every ray class field of K contains K.
**Prediction: H_39 (degree 8, and 8 ∤ 12 in any case), its quartic subfield if it contains K,
and K itself all fail G2 for both primes.** Only subfields of the ray class fields that do not
contain K can pass. Those are fields like the quartic subfields of the Galois closure, and
they lie outside the proposal's own construction.

Falsification of this prediction: any candidate field ⊇ K whose defining polynomial is
irreducible mod p for either prime.

## Not in scope

No sieve, no linear algebra, no attack-cost or speed claim. No Python: GP scripts only.
