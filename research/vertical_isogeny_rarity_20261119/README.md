# How rare is a large-prime vertical direction? (conductor distribution over random E(F_p))

> **Provenance (transplanted 2026-12-02).** Built on 2026-11-19 in a workspace
> session that could only read this repository, staged in
> `isogeny-labs/workspace` `outbox/crypto/research/vertical_isogeny_rarity_20261119/`,
> and copied here unchanged apart from this note, `REPORT.pdf` and `SHA256SUMS`
> (workspace PR #261, crypto PR #6493). The drivers are **Python** (historical
> evidence, kept as written; AGENTS.md "Implementation language: no Python"):
> the engine of record is the native census tool
> `research/fp31_whole_field_census_20261111/tool`, and any continuation of this
> study replaces the Python drivers with native code first. Standing: the two
> propositions in `NOTE.md` are elementary proofs; every measured number here is
> an unverified assertion [pcc:unverified] (no PCC claim was minted).

Study of 2026-11-19, on prime fields. Classification: a descriptive,
controlled measurement plus two elementary propositions
([`NOTE.md`](NOTE.md)). No security statement about any deployed curve.

## Lead

Follow-up to the owner's isogeny synthesis (2026-11-19) and companion to
[`deep_volcano_prime_gap_20261022`](../deep_volcano_prime_gap_20261022/README.md).
The synthesis isolates the one genuinely hard isogeny in the ordinary
world — a **vertical** step at a large prime `ell` (a change of
`v_ell(conductor)`), which no smooth product of small-degree steps can
replace — and names two caveats that stop it from hiding a cross-stratum
ECDLP gap:

- **(a)** its construction cost is capped at `poly(f)` with `f <= 2 sqrt(p)`
  (rho scale);
- **(b)** random curves have small conductor `f`, so deep volcanoes at
  large primes are rare — "a cross-stratum gap could only ever concern a
  thin set of classes."

[`NOTE.md`](NOTE.md) proves (a) (Proposition A) and states (b)
(Proposition B). This file is the measurement behind (b), with an
end-to-end control that also pins the constant in (a).

## Question

Over random ordinary `E/F_p`, what is the distribution of the Frobenius
conductor `f` (`t^2 - 4p = D_0 f^2`, `D_0` fundamental), and in particular

   `m(L) := P( f has a prime factor >= L )`  — the fraction of curves with
   *any* vertical direction at a prime `>= L`?

A random ECDLP target has a reachable large-prime vertical direction only
if it lies in this stratum.

## Method (no point-counting)

For `p > 3` prime, the number of `F_p`-isomorphism classes with trace `t`
(`p` does not divide `t`, `t^2 < 4p`; all ordinary), weighted by
`1/|Aut|`, is the Hurwitz class number `H(4p - t^2)` (Deuring; Schoof
1987). The Deuring mass is therefore a measure on traces.

**Engine of record: the lab's own census instrument**, not new code —
`isogeny-labs/crypto` `research/fp31_whole_field_census_20261111/tool`
(`fp31-class-census`), pinned at commit `ad2a014c`. Its `census` subcommand
emits, for every trace of a field, the exact class order, the Frobenius
conductor `f` with `D = f^2 * D_K`, the **volcano strata** (`volcano` =
factorisation of `f` — the vertical directions), and the exact Hurwitz
class number `H` (as `H_num/H_den`); it self-checks `sum_t H = 2p`. This
study's driver [`census_rarity.py`](census_rarity.py) runs `census` over a
**family of primes** per scale and pools the Deuring mass — the only
study-specific step, because single-field conductor densities swing with
the splitting of each `ell` and with `p mod ell^2`, so the universal law
appears only after p-averaging. The driver does no number theory; every
`f`, `volcano` and `H` comes from the tool.

**Independent second engine.** [`conductor_rarity.py`](conductor_rarity.py)
recomputes the same measure from scratch with PARI (`qfbhclassno`,
`coredisc`) — the same idiom as the lab's existing
`research/ghs_ipsec_isogeny_class_20261023/.../class_size.gp`. It agrees
with the census engine **to every digit** (max abs difference 0 over all
headline quantities, scales `2^16..2^26`; identical `max prime | f`), which
is the cross-validation reported in the controls.

Primary measure: the Deuring mass (`1/|Aut|`-weighted class count). It
equals the uniform-over-classes measure up to `O(1/p)` corrections at
`j = 0, 1728`.

## Controls (frozen before the run)

1. **End-to-end point-count control** — the tool's own `bruteforce`
   subcommand brute-forces every Weierstrass model `y^2 = x^3 + ax + b` over
   a small `F_p`, tallies the trace, and checks `N(t) = (p-1)/2 * H(4p -
   t^2)` for every ordinary `t`. This validates that `H` is exactly the
   curve-class count used as the weight. **Pass: 0 mismatches at
   p = 101 (10100 curves), 103 (10506), 211 (44310).**
2. **Deuring mass identity.** The tool self-checks `sum_t H(4p - t^2) = 2p`
   per field (reported as `sum_H_equals_2p`); pooled `mass/2p` rises to
   `0.9999` as `p` grows.
3. **Cost-cap check (Proposition A).** No `f` may have a prime factor
   exceeding `2 sqrt(p)`; `sup f / sqrt(p)` must approach
   `2/sqrt 3 = 1.1547`. **Pass: no violation at any scale; `sup f/sqrt p =
   1.1547`.**
4. **Two independent engines.** The Rust census and the pari second engine
   agree with **max absolute difference 0** over all headline quantities
   (`2^16..2^26`), with identical `max prime | f` at every scale.

## Predictions / falsification

- If `m(L)` did **not** tend to 0 as `L -> infinity`, caveat (b) would be
  false and the hard-isogeny stratum would have positive density. The
  measurement is designed to see this: a flat tail would refute it.
- If any `f` exceeded `2 sqrt(p)`, Proposition A (hence caveat a) would be
  false. Algebraically impossible; checked as a consistency control.

## Results

See [`RESULTS_TABLES.md`](RESULTS_TABLES.md) (generated from
[`results.json`](results.json) by [`make_tables.py`](make_tables.py)).
Headline, pooled over 64 primes per scale at `2^16, 2^20, 2^24`
(whole-field census) plus a lighter `2^26` census scale (`2^28` in the pari
second engine):

- **The conductor is small with constant probability.** `P(f = 1)`
  (maximal order; crater at every prime) is `~0.44`, stable across the four
  octaves covered by the 64-prime scales. The `ell = 2` density is the
  cleanest anchor: `P(2 | f) = 0.4167 = 5/12` at every scale. The
  Deuring-mass measure of `f` converges to a fixed distribution on the
  positive integers as `p -> infinity`.
  *(The `2^26` and `2^28` rows use only 16 and 6 primes, so their small-`ell`
  density columns — `P(f=1)`, `P(3|f)`, ... — are noisy by exactly the
  few-prime/splitting swing this design p-averages away; they are shown for
  the cap and tail, which aggregate over all traces and stay robust. Read
  densities off the 64-prime scales.)*
- **Large-prime vertical directions are rare and the tail vanishes.**
  `P(largest prime factor of f >= L)` falls off like `Theta(1/(L log L))`:
  `~2e-2` at `L = 20`, `~3e-3` at `L = 50`, `~1.7e-3` at `L = 100`,
  dropping further for larger `L`. The fraction of curves with any
  vertical direction at a prime `>= L` tends to 0.
- **Even those rare steps are rho-scale.** The largest prime dividing any
  `f` grows with `p` (up to `~ sqrt p`), but `f_max / sqrt p` never exceeds
  `2/sqrt 3 = 1.1547...` — the Proposition A cap — so constructing the
  hardest vertical step is `poly(sqrt p)`, at most polynomially related to
  Pollard rho.

- **"Deep" is even stronger than "large".** A height-`>= 2` volcano at `ell`
  needs `ell^2 | f`, so by the cap `ell <= (2/sqrt3)^{1/2} p^{1/4} =
  1.0746 p^{1/4}` (`NOTE.md` Corollary A') — a `p^{1/4}` ceiling, not
  `p^{1/2}`. The census confirms it tightly: the largest prime carrying a
  deep volcano over the whole field is `17` at `2^16` (ceiling `17.2`),
  `19, 23, 31` at `2^20, 2^24, 2^26`, every value under `1.0746 p^{1/4}`.
  `P(a deep volcano at any prime >= 20)` is `~ 1e-5` and falls with `L`;
  below `p^{1/4}` it is identically 0. So the literal reading of the lead —
  *deep* volcanoes at *large* primes — is nearly a contradiction: depth
  confines the prime to `<= p^{1/4}`.

![Rarity tail P(lpf ≥ L), log-log, vs 0.8/(L ln L)](figures/rarity-tail.svg)
![Conductor cap f_max/√p vs 2/√3](figures/conductor-cap.svg)
![Deep (height ≥ 2) volcanoes confined below 1.0746·p^¼](figures/deep-ceiling.svg)

Together the two caveats are confirmed and interlock: a random ECDLP
target almost never has a large-prime vertical direction, and on the thin
stratum where one exists, building it is still only rho-scale. The
large-prime vertical step provides no super-rho ordinary-ECDLP barrier.

## Relation to the companion study and the literature

- The companion study measured `rho.negation` cost equivalence *across* an
  explicit degree-`631409` conductor gap and found it equivalent within
  ±5%. This study explains why such a large-prime gap is atypical for a
  random curve (density of the stratum) and bounds the cost of moving
  along the vertical direction that defines it.
- Galbraith, *Climbing and descending tall isogeny volcanoes* (ePrint
  2024/924): the across-gap representation at `q^{1/4} < N < q^{1/2}` is
  `O~(N^{1/2}) = O~(q^{1/4})` — horizontal/transfer. Proposition A here is
  the complementary vertical bound; Proposition B bounds how often such `N`
  occurs at all.
- Robert, *Some applications of higher dimensional isogenies* (2022),
  Remark 4.5: moving in the `ell`-volcano in `poly(log ell)` is open. The
  cap shows that question lives entirely below rho scale, so closing it
  would not threaten ordinary ECDLP.

## Reproduce

Engine of record (the lab census tool):

```
# in a crypto checkout (sparse is fine):
cd research/fp31_whole_field_census_20261111/tool && cargo build --release
BIN=$(pwd)/target/release/fp31-class-census
# in this study dir:
python3 census_rarity.py --bin "$BIN"   # writes results_census.json
python3 make_tables.py                  # writes RESULTS_TABLES.md
python3 plot.py .                        # figures/ (needs matplotlib)
```

Independent second engine (pari, optional cross-check):

```
pip install cypari2           # PARI 2.17.2
python3 conductor_rarity.py   # writes results.json (agrees to every digit)
```

The 64-prime scales `2^16, 2^20, 2^24` are the authoritative density
backbone; `2^26` extends the cap/tail with 16 primes (census engine). The
pari file additionally carries a 6-prime `2^28` row for one more octave.
`fp31-class-census` computes exact `h(D_K)` in `O(sqrt|D_K|)` per trace, so
whole-field census past `~2^26` is costly; the pari enumeration (no class
number per trace, only `coredisc`) is what reaches `2^28` cheaply.
