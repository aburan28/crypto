# Class-group → ECDLP bridge: the non-generic channel census — lane report

Closure document of the lane `research/cg_bridge_channels_20261204/`
(lead `LEAD-STR-class-group-ecdlp-bridge`). Four rounds, each with a
frozen measurement, plus this report. Claim tags follow the lab's
convention throughout: `[pcc:unverified]` unless a machine-checked
statement is cited. `[pcc:unverified]`

## Question and scope

The lead asks whether CM/class-group structure — a vectorization oracle
for the class group, ray-class fibers, level structures — yields an
explicit, computable bridge to a sub-√N discrete logarithm on a
prime-order instance, or whether none exists. The corrected simulation
lemma (`research/p192_cg_simulator_20261204/`) bounds every adversary in
the counted-moves curve-aware generic model at Ω(√N) total calls, so any
bridge must exploit structure that model does not represent. This lane's
scope was to say precisely what that structure must be, and to measure
each candidate channel. It does not claim security of any curve and does
not exhibit a bridge.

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
| C1 | richer move sets (ray-class levels, level structures) | linear branch measured; escape branch not exhibited | round 2: 12/12 |
| C2 | bilinear pairings (Weil, Tate, Frey–Rück) | measured dead at every audited instance | round 1: 5/5 |
| C3 | point-to-class encodings | decomposed; residual named | rounds 3, 4 |
| C4 | self-pairing-type invariants | cross-curve reduction verified; ordinary-CM analogue not found computable | round 2: 4/4 |
| C5 | vectorization oracle, charged per call | priced; inert without a C3 encoding | round 3 |
| C6 | model-versus-reality cost gap | conservative direction; anomalous and special-trace toys disclosed | round 1 |

## Measurements

All instances are the simulator lane's real-class toys, recovered by the
same deterministic scan (p = 61, 149, 383, 907), plus one pinned generic
61-bit prime-order instance. Scripts and frozen results are in this
directory; SHA-256 hashes in `RESULTS_HASHES.txt`.

### Round 1 — the pairing channel (`pairing_price.sage`)

| instance | p | r | trace | k = ord_r(p) | bits(p^k) | verdict |
|---|---|---|---|---|---|---|
| toy1 class | 61 | 61 | 1 (anomalous) | degenerate | — | Smart-trivial; pairings degenerate (r divides p) |
| toy2 class | 149 | 151 | −1 | 30 | 216.6 | dead |
| toy3 class | 383 | 353 | 31 | 176 | 1510.3 | dead |
| toy4 class | 907 | 967 | −59 | 966 | 9490.9 | dead |
| generic61 | 2^61 − 1 | 2305843008797402729 | 416291239 | r − 1 | 1.41·10^20 | dead |

The transfer field exceeds the ρ price (bits(r)/2) by 212.6, 1505.8,
9485.9 and 1.41·10^20 bits respectively. The generic instance has the
maximal embedding degree. The lab's K-163 transfer audit records MOV and
Frey–Rück at +243.9 bits over matched ρ at a standard curve.
Disclosure frozen in this round: the p = 61 toy is anomalous and p = 149
has trace −1; the toys measure the model's label algebra, not instance
security. [pcc:unverified]

### Round 2 — the ray-class level datum and the pairing reduction (`ray_class_audit.sage`)

Parallel edges between the same pair of curves are different ideal
representatives of one crater class; their difference
`A = φ̂₂∘φ₁` is the conductor-n level datum.

| instance | group | degrees | n = 2 matrix | n = 5 matrix | label | unit | commutes with Frobenius |
|---|---|---|---|---|---|---|---|
| toy1 | 0 → 0 | 3, 7 | [[1,1],[1,0]] | [[0,1],[4,1]] | `A(G) = [μ₁μ̂₂]G` | yes | yes |
| toy1 | 0 → 1 | 3, 3 | [[0,1],[1,1]] | [[0,2],[3,2]] | same | yes | yes |
| toy1 | 1 → 1 | 7, 7 | [[1,1],[1,0]] | [[0,2],[3,3]] | same | yes | yes |
| toy4 | 0 → 0 | 3, 7 | [[1,0],[0,1]] | [[4,1],[4,0]] | same | yes | yes |
| toy4 | 0 → 1 | 7, 7 | [[1,1],[1,0]] | [[3,2],[3,0]] | same | yes | yes |
| toy4 | 0 → 2 | 7, 7 | [[1,1],[1,0]] | [[3,2],[3,0]] | same | yes | yes |

Twelve of twelve measurements (six groups, two conductors): the level
datum acts on n-torsion by an invertible Frobenius-commuting matrix and
on labels by the scalar `μ₁·μ̂₂`; the chain over the division field was
checked against the F_p endomorphism on the generator at every group.
The ray-class refinement of the computable move set is scalar- and
matrix-linear, so the machine-checked bound covers it. The
dual-compatibility reduction `e(φU, φV) = e(U,V)^{deg φ}` holds at all
four toys (4/4): cross-curve pairing values carry no more than
same-curve ones. [pcc:unverified]

### Round 3 — the encoding dichotomy and the capacity ladder (`c3_capacity.sage`)

An encoding must write d into a class-side alphabet of capacity at least
N. The conductor splits it: conductor r puts the level arithmetic in the
r-division field (the C2 price: degenerate, 30, 176, 966); a conductor
coprime to r gives a D-free alphabet whose writing map is a computable
invariant of Q.

| instance | capacity conductor n* | √r | ladder types (prime conductors ≤ 61) | M1: quotient by the challenge subgroup |
|---|---|---|---|---|
| toy1 | 11 | 7.8 | inert 9, split 6, ramified 1 | `E/⟨[d]G⟩ = E₀`, all d |
| toy2 | 17 | 12.3 | inert 7, split 7, ramified 3 | same |
| toy3 | 19 | 18.8 | inert 7, split 10 | same |
| toy4 | 37 | 31.1 | inert 9, split 6, ramified 2 | same |

The alphabet at conductor n is the unit group of the Frobenius algebra
`F_n[π]/(π² − tπ + p)`: cyclic of order n² − 1 when inert, of order
(n − 1)² when split, n(n − 1) when ramified. Hosting r values needs a
conductor near √r. Subgroup-level constructions write nothing: at prime
order `π − [1]` is an endomorphism of degree r with kernel E(F_p), so
`E/⟨G⟩` is `E₀` itself and `j(E/⟨[d]G⟩) = j(E₀)` for every d at all four
toys. [pcc:unverified]

### Round 4 — writing maps and readings (`selection_audit.sage`)

A writing map is useless without a reading, so the bridge is a pair
(write `W: ⟨G⟩ → fiber`, read `R: oracle answer → d`), a **transparent
encoding** of the challenge group into an oracle-solvable alphabet.
Homomorphic `W` reduces to the conductor-r branch; selector-structured
`W` is the Lane-1 selector world (screened non-exact on P-192);
unstructured `W` is birthday-limited. Full enumeration over `d ∈ Z/r`:

| family | toy1 (r = 61) | toy2 (151) | toy3 (353) | toy4 (967) |
|---|---|---|---|---|
| x itself (control; reading is the DLP) | 31, 1.6% | 76, 0.7% | 176, 0.3% | 484, 0.1% |
| x mod n* | 11, 9.1% | 17, 5.9% | 19, 5.3% | 37, 2.7% |
| degree-2 hash mod n* | 6, 17.5% | 9, 11.0% | 10, 10.2% | 19, 5.3% |
| degree-3 hash mod n* | 7, 18.7% | 11, 11.1% | 13, 9.3% | 25, 5.4% |
| Kummer `x^((p−1)/2)` | 3, 49.5% | 3, 49.1% | 3, 49.1% | 3, 49.9% |

Each cell is (image size, fraction of d-pairs that collide). The only
near-injective cheap map is x itself. Division-field degrees at and above
the capacity conductors: 40 and 12 (n = 11, 13); 136 and 45 (17, 19);
360 and 22 (19, 23); 36 and 280 (37, 41) — about n to n² at every
measurement, so capacity-conductor level data is an object of size
Ω(√N) before any arithmetic. [pcc:unverified]

## The residual, stated

After four rounds the lead's question is this: **does a transparent
non-homomorphic encoding of the challenge group into ray-class fiber data
exist?** — a cheap map, injective on the challenge set, with a cheap
inverse from the oracle's answer. Its homomorphic subfamily is priced by
the embedding degree; its selector-structured subfamily is screened on
P-192; its unstructured subfamily collides on a measured fraction of
pairs and needs Ω(√N)-sized data at capacity conductors. No candidate is
known to this lab or in the sources it has recorded; an existence proof
for any discrete-log-hard group would be a transfer attack in its own
right. This is an assumption-backed stance, not a theorem: exhibiting one
encoding would reopen the lead. [pcc:unverified]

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

## Reproduction

```
cd research/cg_bridge_channels_20261204
sage pairing_price.sage      # round 1, about 5 s
sage ray_class_audit.sage    # round 2, about 15 s, 12/12 checks pass
sage c3_capacity.sage        # round 3, about 8 s
sage selection_audit.sage    # round 4, about 7 s, full enumeration
shasum -a 256 -c RESULTS_HASHES.txt
```

All four scripts are deterministic and write their frozen JSON files.

## Sources and proof obligations

- Machine-checked: the simulator lane's Lean development (files listed
  above); this report adds no Lean.
- Checked numerically here; no proof is claimed for: the embedding degrees (exact
  orders), the level-datum matrices and their label scalars, the pairing
  reduction, the quotient identification `E/⟨G⟩ = E₀`, the capacity
  ladder, the collision fractions, the division-field degrees.
- Classical facts relied on without re-derivation: Abel's theorem for the
  evaluation-minor biconditional; the unit-group structure of
  `F_n[π]/(π² − tπ + p)`; the conductor–fiber size relation.
- Assumption-backed: the absence of a transparent encoding; the reading
  of "computable invariants are the audited channels" as covering
  branch (b) of C3.
- Limits: toy scale throughout except the single generic 61-bit instance;
  the Frobenius algebra is the representative alphabet for the level-fiber
  family (toys 1 and 4 sit in Q(√−3), whose extra units change fiber sizes
  by a constant factor and leave the √r threshold unchanged).

## Lane ledger

| Round | Content | PR |
|---|---|---|
| — | machine-checked state recorded in the atlas | crypto-autoresearcher #3569 |
| 1 | escape criterion, census, pairing channel | crypto #6883 |
| 2 | C1 linear branch, C4 reduction | crypto #6885 |
| 3 | C3 dichotomy, capacity audit | crypto #6888 |
| 4 | transparent-encoding residual, birthday and representation floors | crypto #6896 |
| closure | this report, README, hashes | crypto #6907 |
| closure | the bridge lead carries the census outcome | crypto-autoresearcher #3570 |
| closure | session-log entry, restored after the #6907 merge dropped it | crypto #6910 |

Session-log entries: `docs/session-logs/2026-12-04.md`, 17:00, 19:00,
21:00 and 23:00 UTC; the closure entry in `docs/session-logs/2026-12-05.md`. Conductor could not be attached to this lane's
rounds: the control plane's only reachable project is bound to another
repository and the project configured for this repository does not exist
on it; the checks were run and recorded in each round's entry.
