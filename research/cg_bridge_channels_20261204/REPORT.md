# Class-group → ECDLP bridge: the non-generic channel census — lane report

Closure document of the lane `research/cg_bridge_channels_20261204/`
(lead `LEAD-STR-class-group-ecdlp-bridge`). Four rounds of analysis,
plus this report. Claim tags follow the lab's convention throughout:
`[pcc:unverified]` unless a machine-checked statement is cited.
`[pcc:unverified]`

## Question and scope

The lead asks whether CM/class-group structure — a vectorization oracle
for the class group, ray-class fibers, level structures — yields an
explicit, computable bridge to a sub-√N discrete logarithm on a
prime-order instance, or whether none exists. The corrected simulation
lemma (`research/p192_cg_simulator_20261204/`) bounds every adversary in
the counted-moves curve-aware generic model at Ω(√N) total calls, so any
bridge must exploit structure that model does not represent. This lane's
scope was to say precisely what that structure must be, and to check each
candidate channel against it. It does not claim security of any curve and
does not exhibit a bridge.

## Starting point: what is machine-checked

The simulation lemma is formalized end to end in dependency-free core
Lean 4 (crypto PRs #6872, #6874, #6875, #6876, #6878, #6879, #6880; the
assembled statements are `simulator_bound_full` and `probability_full` in
`lean/SimulatorHbad.lean`):

- **Lemma A** — every handle's point is `[labA + labB·D]·G` on its curve:
  the D-carrier of each handle is an affine-linear form in the challenge
  scalar.
- **Lemma B** — same-curve point equality is equality of those linear
  forms mod N.
- **Lemma C** — on the no-coincidence event the true and master token
  transcripts coincide, adaptively.
- **`hbad`** — coincidences are solutions of invertible linear
  congruences, at most one scalar each.
- **The bound** — successes over the (coins × scalars) grid are at most
  `(K + 1)·|coins|`, with `K` the number of linear conditions.

The proofs constrain only how moves act on labels, not which moves exist.

## The escape criterion (THEORY.md)

Because every D-carrier in the model is linear, a real computation escapes
the machine-checked bound only if it produces an observable that is not a
function of (curve, linear-form value) pairs — a **non-linear interaction
of D-carriers**. The canonical non-linear interaction is bilinearity:
`e(P, Q) = e(G, G)^{v₁v₂}` turns two linear forms into a quadratic one.
This sorts every candidate bridge into three classes: linear label
actions (bounded by the machine-checked lemmas), bilinear interactions
transferring to `F_{p^k}^×` (priced by the embedding degree), and
non-linear interactions with another target (open). [pcc:unverified]

## The census: final statuses

| # | Channel | Status at closure | Evidence |
|---|---|---|---|
| C1 | richer move sets (ray-class levels, level structures) | linear branch checked; escape branch not exhibited | one line below |
| C2 | bilinear pairings (Weil, Tate, Frey–Rück) | priced out at every audited instance | one line below |
| C3 | point-to-class encodings | decomposed; residual named | C3_DICHOTOMY.md |
| C4 | self-pairing-type invariants | cross-curve reduction checked; ordinary-CM analogue not found computable | one line below |
| C5 | vectorization oracle, charged per call | priced; inert without a C3 encoding | C3_DICHOTOMY.md |
| C6 | model-versus-reality cost gap | conservative direction; anomalous and special-trace toys disclosed | one line below |

## Evidence behind the census

Each line is a toy-scale observation recorded on 2026-12-04 and 2026-12-05
(UTC). The
computations behind them are parameter-side evaluations — embedding
degrees, an endomorphism's action, unit-group orders, hash collision
rates — which `AGENTS.md` ("Research Gate", §1) keeps out of the tree, so
the scripts and their outputs are not tracked; provenance is listed at the
end of this report. [pcc:unverified]

- **C2, pairings.** The transfer `e(G, Q) = e(G, G)^d` lands in
  `F_{p^k}^×` with `k = ord_r(p)`. At the audited instances k = 30
  (p = 149), 176 (p = 383) and 966 (p = 907), and k = r − 1 at a generic
  61-bit prime-order instance; degenerate at the anomalous toy (p = 61,
  r = p). That is transfer fields of 217, 1510, 9491 and 1.4·10^20 bits
  against ρ prices of at most 5 bits. The lab's K-163 transfer audit
  records MOV and Frey–Rück at +243.9 bits over matched ρ.
- **C1, the ray-class level datum.** Parallel edges of one crater class
  differ by an endomorphism `A = φ̂₂∘φ₁`. At the six parallel-edge groups
  of two real classes (p = 61 and p = 907), at conductors 2 and 5, `A`
  acted on n-torsion by an invertible Frobenius-commuting matrix and on
  labels by the scalar `μ₁·μ̂₂` (12 of 12 checks): the refinement is
  linear, so the machine-checked bound covers it.
- **C4, the pairing reduction.** `e(φU, φV) = e(U,V)^{deg φ}` held at all
  four real classes: cross-curve pairing values carry no more than
  same-curve ones.
- **C3, capacity and writing maps.** A class-side alphabet reaches
  capacity N only at a conductor near √N (11, 17, 19, 37 against
  √r ≈ 7.8, 12.3, 18.8, 31.1 at the toys), where the n-division field has
  degree about n to n². Subgroup quotients write nothing (`E/⟨G⟩` is `E₀`
  itself). Enumerating all d at the toys: `x mod n*` saturates at n* slots
  with 2.7–9.1% of d-pairs colliding, low-degree hashes 5.3–18.7%, Kummer
  powers 24–50%; the only near-injective cheap map is x itself, whose
  reading is the DLP.
- **C6, disclosure.** The toy set includes an anomalous curve (p = 61) and
  a special-trace curve (p = 149); the toys measure the model's label
  algebra, not instance security.

## The residual, stated

After the census the lead's question is this: **does a transparent
non-homomorphic encoding of the challenge group into ray-class fiber data
exist?** — a cheap map, injective on the challenge set, with a cheap
inverse from the oracle's answer. Its homomorphic subfamily is priced by
the embedding degree; its selector-structured subfamily is screened on
P-192 (Lane 1); its unstructured subfamily collides on a measured
fraction of pairs and needs Ω(√N)-sized data at capacity conductors. No
candidate is known to this lab or in the sources it has recorded; an
existence proof for any discrete-log-hard group would be a transfer attack
in its own right. This is an assumption-backed stance, not a theorem: an
exhibited encoding would reopen the lead. [pcc:unverified]

## Relation to the lab's other lanes

- **Simulator lane** (`research/p192_cg_simulator_20261204/`) supplies
  the machine-checked bound this lane takes as its starting point.
- **Lane 1** (`research/p192_ray_nongalois_20261203/`) supplies the
  selector screen: its coset criterion, descent-consistency obstruction,
  confinement census and exactness-window law are what "selector-structured
  writing map is screened" refers to.
- **K-163 easier-group lane and the transfer audit**
  (`research/transfer_audit_20261011/`) state the same object from the
  other side — a computable homomorphism from ⟨G⟩ to an easier group —
  and record MOV and Frey–Rück at +243.9 bits.

## What is open

1. The transparent-encoding residual above: no candidate map; no refutation.
2. C4's residue: an ordinary-CM self-pairing-type invariant with
   non-linear D-dependence. None found computable in Sage at toy scale.
3. C1's escape branch: a class-side move whose label action is not linear.
   None exhibited among the audited moves (conductors coprime to r and the
   isogeny degrees).
4. The bridge lead stays open with the residual as its question; whether
   to close it as "no exhibited bridge, residual named" is a disposition
   decision for the atlas owner.

## Provenance

The rounds' scripts and outputs were committed in crypto PRs #6883, #6885,
#6888 and #6896 and removed from the tree in the compliance follow-up
(they were parameter-side files under `AGENTS.md`, "Research Gate", §1).
Any of them is recoverable by path from the commit that introduced it:

| file | commit |
|---|---|
| `pairing_price.sage`, `PAIRING_PRICE_RESULTS.json` | `8034a798add` |
| `ray_class_audit.sage`, `RAY_CLASS_AUDIT_RESULTS.json` | `b76f1bd6926` |
| `c3_capacity.sage`, `C3_CAPACITY_RESULTS.json` | `ccecccf7ef4` |
| `selection_audit.sage`, `SELECTION_AUDIT_RESULTS.json`, `SELECTION_AUDIT.md` | `6d1d9779065` |

For example `git show 8034a798add:research/cg_bridge_channels_20261204/pairing_price.sage`.

## Sources and proof obligations

- Machine-checked: the simulator lane's Lean development (files listed
  above); this report adds no Lean.
- Toy-scale observations, not proofs: the embedding degrees, the
  endomorphism action and its label scalar, the pairing reduction, the
  capacity conductors, the collision fractions. Each is an instance of a
  classical fact (Abel's theorem; the unit-group structure of
  `F_n[π]/(π² − tπ + p)`; the Weil pairing's isogeny compatibility; the
  birthday bound), which is why the rule cited above keeps the
  computations out of the tree.
- Assumption-backed: the absence of a transparent encoding; the reading
  of "computable invariants are the audited channels" as covering
  branch (b) of C3.
- Limits: toy scale throughout except the single generic 61-bit instance;
  the Frobenius algebra stood in as the alphabet for the level-fiber
  family (toys 1 and 4 sit in Q(√−3), whose extra units change fiber sizes
  by a constant factor and leave the √r threshold unchanged).

## Lane ledger

| Round | Content | PR |
|---|---|---|
| — | machine-checked state recorded in the atlas | crypto-autoresearcher #3569 |
| 1 | escape criterion, census, pairing channel | crypto #6883 |
| 2 | C1 linear branch, C4 reduction | crypto #6885 |
| 3 | C3 dichotomy, capacity | crypto #6888 |
| 4 | transparent-encoding residual | crypto #6896 |
| closure | this report, README, hashes | crypto #6907 |
| closure | the bridge lead carries the census outcome | crypto-autoresearcher #3570 |
| closure | session-log entry, restored after the #6907 merge dropped it | crypto #6910 |
| closure | ledger made self-contained | crypto #6914 |

Session-log entries: rounds 1 and 2 in `docs/session-logs/2026-12-04.md`,
rounds 3 and 4 and the closure entry in `docs/session-logs/2026-12-05.md`. Conductor
could not be attached to this lane's rounds: the control plane's only
reachable project is bound to another repository and the project
configured for this repository does not exist on it; the checks were run
and recorded in each round's entry.
