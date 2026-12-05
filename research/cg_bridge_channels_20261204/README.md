# cg_bridge_channels_20261204 — the non-generic channel census

**Closed lane. `REPORT.md` is the closure document**: the question, the
escape criterion, the six-channel census with final statuses, the four
rounds' measurements with their frozen numbers, the residual (a
transparent non-homomorphic encoding of the challenge group into
ray-class fiber data — named, no candidate), what is open, and the
ledger. The files below are the per-round record.

Founding round of the bridge lane (LEAD-STR-class-group-ecdlp-bridge,
atlas PR #3569): after the corrected simulation lemma was machine-checked
end-to-end (`research/p192_cg_simulator_20261204/`, crypto PRs
#6872–#6880), the bridge lead's question — an explicit sub-√N bridge or
a proof none exists — reduces to a precise search: THEORY.md's **escape
criterion** (the model is linear in the challenge scalar; a bridge must
be a non-linear interaction of D-carriers) and CHANNELS.md's **census**
of the six candidate channels with their statuses.

This round's measurement (`pairing_price.sage`, frozen in
PAIRING_PRICE_RESULTS.json, deterministic seeds): the bilinear/pairing
channel (C2, the canonical escape) is **dead at every measured
instance** — the four real-class toys and a pinned generic 61-bit
prime-order instance whose embedding degree is **exactly k = r−1**
(maximal; the transfer field is ~10^20 bits). Toy disclosures frozen in
the same results: the p = 61 toy is anomalous (trace 1, Smart-trivial,
pairings degenerate) and p = 149 is special-trace (−1) — the toys
measure the model's label algebra, not instance security. The lab's
K-163 transfer-audit record (MOV + Frey–Rück at +243.9 bits over
matched rho) is cited as the real-curve anchor.

Round 2 (`ray_class_audit.sage`, frozen in RAY_CLASS_AUDIT_RESULTS.json,
deterministic): the C1 linear branch and the C4 reduction are MEASURED
at the toys. Parallel edges between the same curve pair are different
ideal representatives of the same crater class; their difference
A = phihat_2 o phi_1 is the conductor-n level datum. At all 6 parallel
groups (p = 61 and p = 907, self-loop and cross-curve), at both
conductors n = 2 and n = 5 (12/12): A acts on n-torsion by an
invertible Frobenius-commuting matrix (a genuine (O/n)^x unit) and on
labels by the SCALAR mu_1 * mu_hat_2 — the ray-class refinement of the
computable move set is scalar/matrix-linear, so the machine-checked
bound covers it. The cross-curve pairing reduction e(phi U, phi V) =
e(U, V)^deg(phi) holds at all four toys (checked numerically):
pairing-type quantities carry no more than the C2-priced channel.
[pcc:unverified]

Round 3 (`C3_DICHOTOMY.md`, `c3_capacity.sage`, frozen in
C3_CAPACITY_RESULTS.json): C3 is DECOMPOSED — an encoding must write d
into a class-side alphabet of capacity >= N; conductor r means the
C2-priced r-division field, conductor coprime to r means a D-free
alphabet whose writing map is a computable invariant of Q (the Lane-1
selector world). Measured: subgroup quotients are D-free (the
quotient by the challenge subgroup is the endomorphism pi - [1]
itself, j(E/<[d]G>) = j(E_0) for all d at all toys); the capacity
ladder (Frobenius-algebra units — inert/split/ramified) puts the
conductor needed to host r values at ~ sqrt(r) (measured
11/17/19/37 vs sqrt(r) ~ 8/12/19/31); the branch-(a) prices refrozen
(k = 30/176/966, generic61 r-1). Round 4 (`SELECTION_AUDIT.md`, `selection_audit.sage`, frozen in
SELECTION_AUDIT_RESULTS.json): the residual is NAMED — a writing map
is useless without a reading, so the bridge is a PAIR (write
W: <G> -> fiber, read R: oracle-answer -> d) = a TRANSPARENT ENCODING
of the challenge group into an oracle-solvable alphabet. Homomorphic
W reduces to branch (a) (computing W(Q) = w^d without d is a
conductor-N torsion correspondence); selector-structured W is Lane
1's screened world; unstructured W is birthday-limited — measured by
full enumeration at each toy: x mod n* saturates at n* slots with
2.7-9.1% of d-pairs colliding, hashes 5.3-18.7%, Kummer 24-50%, the
only near-injective cheap map being x itself (reading = the DLP);
n-division degrees at capacity conductors (40/136/360/36 at
n = 11/17/19/37) put capacity-conductor level data at Ω(√N)
representation size. The whole bridge question is now: does a
transparent encoding of the challenge group into ray-class fiber
data exist? Its existence for any DLP-hard group would be a transfer
attack per se. Observations only, no verdict; no leaderboard or
performance-graph change. [pcc:unverified]

## Reproduction

```
sage pairing_price.sage   # ~5 s, writes PAIRING_PRICE_RESULTS.json
```

## Contents

- `THEORY.md` — the escape criterion against the machine-checked
  simulator; the organization of the bridge search into three classes.
- `CHANNELS.md` — the census (C1–C6): status, evidence, and the
  discriminating experiment per channel.
- `pairing_price.sage` — the C2 measurement (embedding degrees,
  transfer-field sizes, trace/anomaly flags), deterministic.
- `pairing_price.sage` / `PAIRING_PRICE_RESULTS.json` — round 1 (C2).
- `ray_class_audit.sage` / `RAY_CLASS_AUDIT_RESULTS.json` — round 2
  (C1 linear branch + C4 reduction).
- `C3_DICHOTOMY.md` / `c3_capacity.sage` / `C3_CAPACITY_RESULTS.json`
  — round 3 (the C3 decomposition and capacity audit).
- `SELECTION_AUDIT.md` / `selection_audit.sage` /
  `SELECTION_AUDIT_RESULTS.json` — round 4 (the transparent-encoding
  residual and the birthday/representation measurements).
- `REPORT.md` — the lane's closure document (start here).
- `RESULTS_HASHES.txt` — SHA-256 hashes.
