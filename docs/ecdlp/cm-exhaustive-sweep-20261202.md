# Exhaustive CM-discriminant search for ECDLP reductions over prime fields

Campaign `cm-ecdlp-campaign-20261202` (2026-12-02). Tool:
`examples/cm_exhaustive.rs` (self-contained, no crate dependencies — also
compiles standalone with `rustc -O --edition 2021`). Full campaign
artifacts (records, per-D atlas, analysis) live in the campaign directory.

## Question

Every ordinary E/F_p has CM in the broad sense: End(E) is an order in
Q(√D) with D·f² = t² − 4p (D fundamental, f the conductor). Does the CM
structure — discriminant, conductor, class number, volcano position —
ever yield an ECDLP reduction beyond the standard attacks? **Answer:
no**, established exhaustively over the complete universe of small
prime-field curves, with three sharp positive by-products.

## Detectors (complete list for prime fields)

1. **Smart/SSSA** — anomalous (t = ±1, order p): linear time.
2. **MOV/Frey–Rück** — small embedding degree k_r = ord_r(p) for a prime
   r | n, transferring to F_{p^k}^* (includes supersingular k = 2 and the
   degenerate k = 1, r | p−1).
3. **Pohlig–Hellman** — smooth n.
4. **GLV folding** — extra automorphisms: D_f = −3 (|Aut| = 6),
   D_f = −4 (|Aut| = 4); constant factor only.
5. **Isogeny transfer** — a non-detector: all of the above are
   isogeny-class invariants (same t, same n).

## Theorems

- **T1.** Every φ ∈ End(E) acts on E(F_p) as an integer scalar (π ≡ 1 on
  E(F_p), φ = a + bπ). No CM eigen-structure exists on E(F_p).
- **T2 (folding cap).** Orbit folding by endomorphisms is capped at
  |Aut(E)| ≤ 6; by T1 any non-unit endomorphism acts as a scalar, costs a
  scalar multiplication per folded image, and is a **net loss**.
  Measured: speedups 1.47 / 2.02 / 2.48 for m = 2 / 4 / 6
  (theory √2 / 2 / √6); scalar-map nets 0.73 / 0.50 / 0.41.
- **T3 (anomalous parity law).** t = 1 ⇒ D_full = 1−4p ≡ 5 (mod 8), so
  the fundamental discriminant satisfies D_f ≡ 5 (mod 8) with f odd.
  Corollaries: no j = 1728-anomalous curves exist; anomalous families
  D = −7, −23, −31, … (|D| ≡ 7 mod 8) are impossible. Confirmed over
  1,639,722 census classes below 2^32 with |D| ≤ 10^6: zero violations.

## Exhaustive results

| Universe | Size | Runtime |
|---|---:|---:|
| All isogeny classes, all p < 2^24 (all Hasse traces) | 11,494,746,971 | 377 s |
| Small-CM universe, all \|D\| ≤ 2000, p < 2^28 | 1,246,520,330 | 626 s |
| Anomalous CM census, p < 2^32, \|D\| ≤ 10^6 | 1,639,722 | 12 s |

Reduction incidence by |D_f| bucket (p < 2^24, r ≥ 4096):

| \|D_f\| | classes | smart | k≤6 | k≤12 | prime n |
|---:|---:|---:|---:|---:|---:|
| ≤ 8 | 7,542,771 | 1,080 | 754 | 2,224 | 211,005 |
| 9–64 | 9,101,057 | 1,128 | 956 | 2,339 | 262,822 |
| 65–512 | 29,212,576 | 4,118 | 3,259 | 7,582 | 1,359,603 |
| 513–4096 | 85,183,697 | 11,982 | 9,151 | 21,764 | 3,439,711 |
| 4097–65536 | 390,220,143 | 54,086 | 58,127 | 117,788 | 15,706,129 |
| 65537–2^20 | 1,496,134,039 | 208,692 | 287,876 | 519,007 | 62,747,953 |
| > 2^20 | 9,477,352,688 | 1,874,652 | 2,232,543 | 3,695,303 | 639,127,599 |

**Incidence is flat across seven orders of magnitude of |D_f|**
(smart ≈ 1.4×10⁻⁴, k≤6 ≈ 1.0–2.4×10⁻⁴ in every bucket): no CM regime is
enriched. The k histogram is flat (~295k) for k = 3..12 above the
supersingular k = 2 bump (697,344 — every supersingular class has
embedding degree 2 for the odd part of p+1). Every prime has exactly one
supersingular (trace 0) isogeny class — Waterhouse case (ii)(a): for odd
k, t = 0 is realizable; the often-quoted "p ≡ 3 (mod 4)" condition only
characterizes the j = 1728 model. Total 11,494,746,971 classes over
1,077,869 primes (supersingular 1,077,869). *Erratum:* an earlier version
of the tool skipped the trace-0 class for p ≡ 1 (mod 4), omitting 538,763
classes (4.7×10⁻⁵ relative; the smart, GLV and prime-order columns were
unaffected); the omission was caught by an independent cross-check against
the LMFDB `av_fq` isogeny-class index (dimension 1, complete for q ≤ 500),
which now agrees with the tool on all 93 primes in its complete range and
on all 52 census instances with p ≤ 499. Pairing-friendly proper (prime order, k ≤ 6):
524 of 722,854,822 prime-order classes. Every one of the 611 fundamental
discriminants ≤ 2000 realizes k ≤ 6 classes in the p < 2^28 sweep; the
proper pairing-friendly instances there (16, spread over 12
discriminants) include an MNT-style k = 3 curve with CM by the Heegner
order D = −163 (p = 1,529,387, n = 1,527,247), constructed and solved
end to end via Weil-pairing transfer to F_{p³}^*.

## End-to-end controls (all verified)

- **Smart's attack** on: the j = 0 anomalous family (D = −3,
  p = 18,847,627), the D = −19 family (p = 118,987,619), and a generic
  anomalous curve — each solved in milliseconds vs √p group operations.
- **MOV transfers**: supersingular k = 2 (p = 67,109,323) and MNT-style
  k = 3 / D = −163 (above), with the discrete log solved in F_{p^k}^*.
- **Folding cap** simulation: √m scaling exact; scalar folding a net loss.

## New implementation-level findings

1. **Naive-lift Smart fails silently on j = 0 anomalous curves.** Every
   short-Weierstrass lift with a₄ = 0 has j = 0 exactly — pinned at the
   canonical-lift j — so the formal parameter of p·P̃ has valuation 2
   (measured, for all such lifts) and the standard p²-precision
   extraction degenerates (ψ ≡ 0). Fix: check the valuation and perturb
   a₄ → a₄ + c·p (c = 1, 2). Note a₄ = p³ is again degenerate — always
   use the valuation check, not a fixed "large" perturbation.
2. **Supersingular pairing-transfer cofactor trap.** E(F_{p²}) ≅
   (Z/(4r))², so a cofactor containing r annihilates every point; the
   cofactor must be the *prime-to-r part* of #E(F_{p²}).
3. Walk-design artifacts for simulations: fixed multi-branch additive
   walks degenerate to arithmetic progressions (deterministic branch
   evolution); same-function two-walk simulations trap in disjoint
   cycles. Use keyed-hash steps / the random-walk birthday model.

## Extremes in the universe (p < 2^24)

k = 1 classes exist (r | p−1 ⇒ the DLP transfers into F_p^* itself):
largest example p = 16,777,199 (r = 493,447). A "twin" pair:
p = 16,455,193 with n = 16,451,137 (k = 4) and p = 16,451,137 with
n = 16,455,193 (k = 6) — each curve's group order is the other's field.

## Relation to prior work

`endosweep` (research/endosweep_20261005 in crypto-autoresearcher)
enumerated endomorphism-based *scalar-multiplication* speed-ups; this
sweep answers the complementary hardness question and explains (via T2)
why those constant-factor gains cannot translate into search speedups
beyond the |Aut| ≤ 6 folding factor. Literature: Waterhouse 1969 (trace
existence), Smart 1999 / SSSA, MNT 2001 and the Freeman–Scott–Teske
taxonomy (this census is a toy-scale exhaustive instance of that
program), Jao–Miller–Venkatesan (class random-reducibility),
Wiener–Zuccherato / GLV (orbit folding).

## Reproduce

```sh
cargo run --release --example cm_exhaustive -- --mode selftest
cargo run --release --example cm_exhaustive -- --mode classes --pmax 16777216 --out out/classes_p2p24      # 377 s, 14 threads
cargo run --release --example cm_exhaustive -- --mode cm --pmax 268435456 --dmax 2000 --out out/cm_p2p28   # 626 s
cargo run --release --example cm_exhaustive -- --mode anomcens --pmax 4294967296 --dmax 1000000 --out out/anomcens  # 12 s
```

The tool prints aggregate summaries (JSON) and per-class records
(JSONL) for flagged classes: Smart, embedding degree ≤ 12 per prime
subgroup r ≥ rmin, GLV flags, supersingular, prime order, and the
factorization of n. `--mode selftest` asserts the D-splitting (−27 =
−3·3², −36 = −4·3², −48 = −3·4²), the anomalous parity law on known
primes, supersingular k = 2 at p = 11, Heegner class numbers, and
deterministic Miller–Rabin.
