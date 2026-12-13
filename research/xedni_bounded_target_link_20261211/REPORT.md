# A path past the xedni lifting obstruction for relation finding: the bounded independent target-link relation

Date: 2026-12-11. Conductor: T-183. Branch: `research/xedni-bounded-target-link-20261211`. PR: #7826.
Tier: **toy**. Synthetic/toy parameters and the frozen source curve's historical control pair only.
No attack, no speed, no rho comparison, no `PCC-*` claim (no coordinate-input evaluator exists for
this lane; scoped research per AGENTS.md §4). Every number below is `[pcc:unverified]` until an
independent replay certifies it.

## 1. The question

> Figure out a path past this obstacle for relation finding using lifting. The missing object is a
> bounded independent target-link relation.

This note (a) names the obstacle precisely, (b) defines the missing object, (c) gives the path,
and (d) demonstrates the mechanism end to end in exact native Rust on toy instances, with controls.

## 2. The obstacle

Relation finding by lifting to characteristic zero (xedni) is blocked by three recorded facts:

1. **JKSST conditional obstruction.** Jacobson–Koblitz–Silverman–Stein–Teske, *Analysis of the
   Xedni Calculus Attack* (DCC 20 (2000) 41–64), give a strong **conditional asymptotic
   obstruction** for classic prime-field xedni: a selected-lift height/discriminant comparison,
   Lang's conjecture, a random-relation model, and repeated-trial bridges. The kernel-checked
   scoped audit `research/jksst_xedni_audit_20261101/README.md` separates what survives from what
   does not and lists **eight remaining proof obligations** (lift-selection height comparison,
   Lang for the family, Mordell–Weil instantiation, good-reduction/subgroup instantiation,
   bounded-scalar-relation certification, cofactor bounds, adaptive hazard recurrence, cubic
   evaluation full-row-rank).
2. **Signed-square independence lemma.** `H-XEDN-0ea2b6` (crypto-autoresearcher ledger): on
   `E: y^2 = x(x^2+Ax+B)` over Q with `B = ±r` a positive prime and prescribed
   `P = (s^2, yP)`, `Q = (−t^2, yQ)`, if `f_plus = A + 2s^2 + 2yP/s` and
   `f_minus = A + 2s^2 − 2yP/s` are **distinct positive primes**, then `P, Q` are independent
   modulo torsion. Inside the lemma's domain no relation exists at all — the search domain must
   escape it.
3. **Compositionality of the naive lift.** `H-PFDR-e0988d`: the naive integer-x lift lacks a
   compositional identity because the x-line addition law is two-valued; it does **not** exclude
   a different relation-preserving statistic.

The lead record
`crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-char0-lifting-xedni-smoothness.yaml`
disposition is `open_next_step`, with `revisit_when`: "*Separately implement and freeze the bounded
H-XEDN-4a5b50 prescribed-lift search. An exact dependent lift advances the construction, while
finite exhaustion closes only the declared domain.*" This note implements that search engine and
freezes the contract for the frozen-corpus run.

## 3. The missing object

**Definition (bounded independent target-link relation).** For a faithful ECDLP pair
`P, Q ∈ E(F_p)` with `Q = [m]P` in an odd-order subgroup of prime order `q`, a
*bounded independent target-link relation* is a pair of integers `(a, b)` with

- **bounded**: both coefficients nonzero and `max(|a|, |b|) ≤ 8` (the frozen domain of
  `H-XEDN-4a5b50`);
- **independent**: the two prescribed rational lifts `P̂, Q̂` of `(P, Q)` to `Ē(ℚ)` are certified
  non-torsion (so the relation is a genuine rank dependence, not torsion noise), and `(a, b)` is
  primitive (`gcd(a, b) = 1`);
- **target-link**: `a·P̂ + b·Q̂ = O` exactly over ℚ (certified by exact rational group law), and
  its reduction mod `p` links target and base: `a·P + b·Q = O` in `E(F_p)`, hence
  `a + b·m ≡ 0 (mod q)`, i.e. the discrete log is extracted as `m ≡ −a·b⁻¹ (mod q)` and verified
  by `[m]P = Q`.

The three adjectives are exactly the three failure modes of the obstacle: *bounded* (JKSST says
unbounded heights are the obstruction), *independent* (the lemma certifies independence inside its
domain, so a relation must live outside it), *target-link* (a relation must involve the target, not
just the factor base, to move the DLP).

## 4. The path

### 4.1 Eligibility funnel (why the (+,+) arm is the only arm)

`IDEA-20261016-633cb1` (F1–F5), on the frozen source curve
`E: y^2 = x(x^2 − x + 16)` over the five primes `{31, 43, 59, 83, 353}`:

- faithful = both targets of odd order (where a prime-order DLP lives);
- **F1**: every odd-order point has square `x`;
- **F2**: at `p ≡ 3 mod 4` a faithful pair is `(+,+)` only — the opposite-sign and `(-,-)` arms
  are empty (`p = 353 ≡ 1 mod 4`: both signs open);
- **F3**: no torsion-shift lift (`Q = P + T`) and no torsion-term relation is faithful;
- **F4/F5**: the residues force the opposite-sign independence lemma (`H-XEDN-0ea2b6`) to apply to
  **no faithful target at `p ≡ 3 mod 4`**; there the question is the `(+,+)` one
  (`IDEA-20261016-a16fa4`).

So for the ECDLP-relevant (faithful) targets at the four frozen `3 mod 4` primes, the lemma's
sufficient conditions are vacuous: the `(+,+)` arm has **no independence certificate**, which is
exactly where a relation is allowed to exist. The census controls of `EXP-XEDN-0c0182` (C1–C4)
cover the eligibility classification; §5.5 re-derives them at `p = 353` natively.

### 4.2 Escape mechanism: silent cells

`IDEA-20261016-3fe347` (G1–G4) identifies the explicit escape: the **silent event**
`f_minus = c^2` (a square, not a distinct prime pair) removes the lemma's sufficient condition.
Then G1 gives the halving: the two halves of `P` are `S` and `S+T` with integral
`x(S) = s^2 − w + cs`, `x(S+T) = s^2 − w − cs`, `y(S) = ±c·x(S)`, `B = x(S)·x(S+T)`,
`A = c^2 − x(S) − x(S+T)`. G2: when `|B|` is prime, `{x(S), x(S+T)} = {±1, ±B}`, giving the
two-parameter family

- family 1: `A = B + c^2 + 1`, `S = (−1, c)`, requires `2c | B − 1`;
- family 2: `A = c^2 − 1 − B`, `S = (1, c)`, requires `2c | B − 1`,

with `P = 2S = (s^2, s·w)`, `s = ±(B−1)/(2c)`, and `Q = 3S` satisfying the bounded dependency

```
3P − 2Q = O,   coefficients (3, −2),  max(|a|, |b|) = 3 ≤ 8,  gcd(3, 2) = 1.
```

The hand-verified fixture of that note — `(A,B) = (5,3)`, `S = (−1,1)`, `P = 2S = (1,3)`,
`Q = 3S = (−4,2)`, `f_minus = 1`, `f_plus = 13 = D` — is re-derived and certified by exact rational
group law in §5.1–5.2, and the whole family is enumerated in §5.4 (41 cells, all dependent).

### 4.3 The bounded prescribed-lift search (the engine)

For each accepted cell of the frozen prescribed-lift search:

1. **Prescribed-lift construction** (frozen corpus; `EXP-XEDN-0c0182` inputs): for each of the 32
   frozen pairs (`analysis/xedni-cheon/20261007-certificates/targets.json`,
   sha256 `55cfa8826a8c3eedcb599a5a6a0871e74ea49f68a41c806b7284230b627b5452`) and each eligible
   sign arm, the t-rule (`t_max = 64`, 4 representatives per point) and ordinate-shift rule
   (`w = w0 + p·j`, `z = z0 + p·k`, `j, k ∈ [−8, 8]`) from `parameters.json` produce candidate
   cells; the acceptance filter is `s_P·w^2 ≡ s_Q·z^2 (mod |n|)` with `n = s_P·s^2 − s_Q·t^2`
   (same-sign arm), because `s^4 − t^4` is divisible by `n` on every arm.
2. **Bounded dependence search**: for the accepted cell's `(P, Q)`, enumerate every `(a, b)` with
   both coefficients nonzero and `max(|a|, |b|) ≤ 8`; certify `a·P̂ + b·Q̂ = O` by **exact rational
   group law** (no floating point). Engine: modular pre-filter modulo two ~2^31 primes (reject
   early; sound because a relation over ℚ reduces modulo every good prime), then exact bignum
   confirmation of the survivors. Non-primitive multiples are reported but the primitive relation
   is the certificate.
3. **Non-torsion certification** ("independent"): when the lemma's hypotheses hold on a
   sub-configuration, the signed-square lemma certifies it directly; otherwise a height
   certificate is required — audit obligation 3 of `research/jksst_xedni_audit_20261101/`
   (Mordell–Weil finite generation, projection, separation, rank, torsion fibers for the selected
   lifts). The engine's toy non-torsion evidence is the exact-rank-1 structure `P = 2S, Q = 3S`
   with `S` of infinite order on the generated family; the rigorous certificate for the frozen run
   is obligation 3, still open.
4. **Target-link extraction**: reduce the certified relation modulo a good prime `p` (good
   reduction: `p ∤ 16·B^2·D`), compute `q = ord(P̄)` in `E(F_p)`, extract `m ≡ −a·b⁻¹ (mod q)`
   and verify `[m]P̄ = Q̄`. §5.7 runs this pipeline: `m = 94`, verified.

### 4.4 Why this is a path, not a closure

- An **exact dependent lift** in the frozen corpus advances the construction (one certified
  unplanted dependency at toy scale); **finite exhaustion** closes only the declared domain
  (`H-XEDN-4a5b50` falsification: "Zero exact dependencies after every eligible cell and
  coefficient tuple in the frozen domain is checked; this falsifies only bounded existence").
- A clean finite grid leaves the number-theoretic bridge unproved (lead `revisit_when`).
- The JKSST obstruction is **conditional**; this path neither assumes nor refutes it — it produces
  certified relations where the lemma's sufficient conditions fail, which is the only place a
  relation can live for faithful targets at `p ≡ 3 mod 4`.

## 5. What this study executes (evidence)

Native Rust, exact arithmetic (`research/xedni_bounded_target_link_20261211/native/`,
`cargo test --release`: 14/14 pass; `cargo run --release`: all hard checks pass). Output:
`runs/raw-result.json` and `runs/run-output-20261211.txt`.

### 5.1 Fixture (hand-verified, `IDEA-20261016-3fe347`)

`(A,B) = (5,3)`: `S = (−1,1)` on curve; `P = 2S = (1,3)`; `Q = 3S = (−4,2)`; `3P − 2Q = O`
certified by exact rational group law. `f_minus = 1` (silent: square `c^2`, not prime → lemma
inapplicable), `f_plus = 13 = D` prime. An independent Python `fractions` recomputation of every
intermediate (2P, P+2P, λ, λ², x3) matched the Rust values exactly during development.

### 5.2 Bounded search on the fixture

Bound 8 finds exactly the relations `(3,−2)`, `(−3,2)` (primitive) and their non-primitive
multiples `(6,−4)`, `(−6,4)` — 4 relations, 2 primitive. No other `(a,b)` in the cube.

### 5.3 Planted control (`H-XEDN-4a5b50` reproduction_check)

`Q = [2]P` is recognized as dependent: the search finds `(2,−1)`/`(−2,1)`. ✓

### 5.4 Silent-cell family (the escape is non-empty and computable)

Generator over `c ≤ 6`, `B ≤ 61` (primes, `2c | B−1`): **41 cells, 41 certified dependent** with
`(3,−2)` found by the bounded search in bound 8, each `f_minus = c^2`, each curve nonsingular.
Examples: `(A,B,c,s,w) = (5,3,1,1,3)` (D=13), `(7,5,1,2,7)` (D=29), `(9,7,1,3,13)` (D=53),
`(13,11,1,5,31)` (D=125), `(15,13,1,6,43)` (D=173), `(19,17,1,8,73)` (D=293), …
These are constructed dependencies (the family *is* the mechanism), not unplanted discoveries;
the unplanted test is the frozen-corpus run (§6).

### 5.5 Lemma domain is free of small relations (negative control)

Lemma-configuration box (`B = ±primes ≤ 13`, `s ≤ 8`, `w ≤ 30`, `f_±` distinct positive primes):
**53 configurations**. For each, prescribed `Q = (−t^2, t·z)` with `z^2 = A t^2 − t^4 − B` a
square, `t ≤ 30`: **18 prescribed (P,Q) pairs checked, 0 relations within bound 8** — consistent
with the signed-square independence certificate (the lemma's domain really has no small relation;
the engine would have found one if it existed, §5.2–5.4 show it finds them when they exist).

### 5.6 Frozen source curve census at p = 353 (`EXP-XEDN-0c0182` controls, re-derived natively)

`E: y^2 = x(x^2 − x + 16)` over `F_353`: `#E(F_353) = 344 = 2^3 · 43` (odd part 43).

- **C1**: historical pair `(9,63)`, `(17,183)` on curve; `χ(9) = χ(17) = +1` and (p ≡ 1 mod 4)
  `χ(−9) = χ(−17) = +1`. ✓
- **F1**: odd-order points with nonsquare `x`: **0 violations** (42 odd-order affine points, all
  with square `x`). ✓
- **C3**: even-order points with nonsquare `x`: **172 > 0** — the χ test can fail. ✓
- Faithful ordered pairs (both odd order, distinct x ⇒ P+Q affine, y ≠ 0 automatic for odd
  order): **1680** = 42·41 − 42 (the 42 same-x ± pairs removed). Descriptive; the frozen manifest
  selects 8 specific pairs per prime, which stay in the vault corpus.

### 5.7 Target-link pipeline end to end

Fixture curve mod 353 (good reduction: `Δ = 16·B^2·D = 16·9·13 = 1872`, `353 ∤ 1872`):
relation `3P = 2Q` survives reduction (`reduced_relation_ok: true`); `ord(P̄) = 185 = 5·37`
(odd, so 2 invertible); `m = 3·2^{-1} mod 185 = 94`; **`[94]P̄ = Q̄` verified**. This is the
complete pipeline: bounded relation over the lift → reduction → target-link scalar → verification.

### 5.8 Implementation notes (for the reviewer)

- Exact rational arithmetic: sign-magnitude bignum (`src/big.rs`: schoolbook mul, shift-subtract
  division, binary gcd), rational EC group law on `y^2 = x^3 + Ax^2 + Bx`.
- Search: modular pre-filter modulo `2147483647`, `2147483629` (u64-safe primes), exact bignum
  confirmation for survivors; the filter only prunes — the returned set is exactly the true
  relation set.
- Bugs found and fixed during development, each with a regression test: long-division bring-down
  off-by-one; Legendre exponent `p−2` → `(p−1)/2`; **top-limb carry loss in `shift_left_1`**
  (gcd returned `2172780800` instead of `70892257536` on the fixture-cell pair; the regression
  test `gcd_top_limb_overflow_regression` pins it).
- Suite: 14/14 tests pass in 0.16 s; the driver's hard checks (fixture, planted control, all 41
  cells, negative control 0 relations, C1, F1 = 0, C3 > 0, reduced relation, `[m]P = Q`) all pass.

## 6. Falsification conditions and the frozen-corpus EXP contract

From `H-XEDN-4a5b50` (test_boundary, falsification_conditions):

- **Instances**: the 32 frozen pairs, eight per prime, `analysis/xedni-cheon/20261007-certificates/targets.json`
  (sha256 `55cfa882…`), read-only; `parameters.json` frozen t-rule and ordinate-shift rule,
  recomputed and checked by the runner against `targets.json` (mismatch → exit 3, implementation
  failure, not evidence).
- **Search domain**: eligible sign arms per pair; coefficient cube `max(|a|,|b|) ≤ 8`, both
  coefficients nonzero; exact rational group-law certificate for every claimed dependency.
- **Controls**: planted `Q = [2]P` must be recognized as dependent (§5.3 ✓); the two historical
  certified pairs (`(9,63)`, `(17,183)` at p=353) must remain independent (0 relations in the
  declared domain — §5.5–5.6 cover the curve-side controls; the pair-specific independence run is
  part of the frozen run).
- **Budget**: 600 s wall, 1 GiB, 1 worker (`H-XEDN-4a5b50` test_boundary).
- **Falsification**: zero exact dependencies after every eligible cell and coefficient tuple in the
  frozen domain → falsifies only bounded existence (the declared domain is closed negative).
  Incomplete or timed out → inconclusive, never mathematical failure.
- **Outcome routing**: one exact unplanted dependency → H-XEDN-4a5b50 advances (construction
  evidence at toy scale); clean exhaustion → the frozen grid is closed negative and the
  number-theoretic bridge (why faithful `(+,+)` targets admit no small relation, or where the
  first one appears) is the next open thread; no route closure without independent review.
- **Blocker for the frozen run**: `targets.json`/`parameters.json` are vault-encrypted in the
  local checkout (the KB holds decrypted text of the YAML records but not the JSON data files);
  the runner in this PR is corpus-independent (self-constructed instances + the controls above).
  Executing on the frozen corpus needs vault decryption in the run environment — recorded as an
  access limit, not a mathematical one.

## 7. Open obligations after this path

1. **Non-torsion certification** for frozen-corpus lifts (audit obligation 3: Mordell–Weil
   instantiation for the selected lifts; the signed-square lemma covers only its own domain).
2. **Bounded scalar relation + nonzero denominator** (audit obligation 5): the `(q−1)/q^2`
   useful-relation bound needs the relation-selection certificate.
3. **Compositionality**: this study's lifts are full-point `(x, y)` rational lifts whose group law
   over ℚ is single-valued — the `H-PFDR-e0988d` two-valued x-line problem does not arise here;
   an x-only lift route would still owe the compositional identity.
4. **Vault access** for the frozen corpus (§6).
5. Independent review before any hypothesis status move (producer artifacts are not independent
   review; `H-XEDN-4a5b50` interpretation_limits).

## 8. Sources checked (KB)

`kb_status`: revision `d47bbc4827ae4884b5df841f6110b2f2`, last_refresh 2026-11-20, ready.
Queries: "xedni lifting relation finding obstacle missing bounded independent target-link
relation"; "missing object bounded independent relation target link"; "relation finding obstacle
lifting elliptic curve discrete logarithm"; "H-XEDN-4a5b50 prescribed lift search bounded";
"H-PFDR-e0988d compositional identity x-line addition two-valued"; "EXP-XEDN-0c0182 specification
runner bounded lift search sign pattern"; "H-XEDN-0ea2b6 independence lemma signed square
discriminant squareclass non-torsion"; "prescribed lift construction A integral s_P w z ordinate
shift t representative Cheon section 4 discriminant accepted cell"; "targets.json p31-pair00
faithful x_P y_P x_Q y_Q frozen 32 pairs".

Accepted sources (all `crypto-autoresearcher` unless noted):

- `source:93777f878ea9578e31b951b83b110fb7` — `knowledge/leads/ecdlp/ic-prime/LEAD-ICP-char0-lifting-xedni-smoothness.yaml`
  (obstruction statement, revisit_when, evidence paths).
- `source:05e93dff6321d2f8068626d8f7e02654` — `ledger/hypotheses/H-XEDN-4a5b50.yaml` (the escape
  conjecture, frozen domain ≤ 8, test boundary, falsification).
- `source:aef2e2f75f5789b226f0b40b00070f5f` — `ledger/hypotheses/H-XEDN-0ea2b6.yaml` (signed-square
  independence lemma, exact hypotheses).
- `source:ab97c6941b8e8e1c32204ab2e78504e2` — `ledger/proposals/IDEA-20261016-633cb1.yaml`
  (F1–F5 eligibility funnel).
- `source:3965ed124f9abde0b3b3ee4f692a1f1e` — `ledger/proposals/IDEA-20261016-3fe347.yaml`
  (silent cells G1–G4, the `(5,3)` fixture).
- `source:d41bdedf2869a9746b5f0db4b229c427` — `experiments/EXP-XEDN-0c0182/specification.yaml`
  (frozen inputs, controls C1–C5, invalidation rules).
- `crypto:research/jksst_xedni_audit_20261101/README.md` (local, kernel-checked audit; eight
  remaining proof obligations; the "conditional asymptotic obstruction" label).

## 9. Claim boundary

Toy tier only: synthetic/toy curve parameters and the frozen source curve's historical control
pair at `p = 353`; no cryptographic-scale statement; no deployed curve; no speed, no rho
comparison, no attack. The silent-cell dependencies of §5.4 are **constructed** (the family is the
mechanism), not unplanted discoveries. The unplanted-dependency question is the frozen-corpus run
of §6, which is specified, priced, and blocked only on vault access.
