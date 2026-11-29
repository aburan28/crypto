# Implicit Kummer factor-base labels: cold component result

Producer derivation and deterministic native public-toy check, 2026-11-29. This changes how a known Kummer leaf would be named; it does not solve the summation-polynomial system or produce new relations. [pcc:unverified]

## Implicit column map

Let `n=2^t | p−1`, `g∈F_p*`, and `ζ` have exact order `n`. For any Kummer abscissa `x=gζ^j`, the exponent `j∈[0,n)` is a unique column name. Test membership with `(x/g)^n=1`. Given membership, recover `j` one bit at a time: after removing the lower `k` bits from a residual `r`, `r^(n/2^(k+1))` equals `1` or `−1` according to bit `k`; subtract `ζ^(2^k)` for a one bit. Finally verify `ζ^j=x/g`. This takes `O(t²)` field products with repeated squaring, and `O(t)` working words. A point's sign is measured against the canonical smaller root of `y²=f(x)`; `y=0` has one sign. The exponent columns are a permutation of the existing sorted on-curve abscissa columns, with unused labels for coset elements that do not lift to the curve. Thus any fixed matrix of authentic relation rows has the same rank after relabeling; no such matrix was produced here. [pcc:unverified]

For cold setup, a uniformly sampled `h∈F_p*` gives `ζ=h^((p−1)/n)` uniformly in `μ_n`, so the exact-order test `ζ^(n/2)=−1` succeeds with probability `1/2`; expected trials are two. Each trial uses `O(log p)` field products, with unbiased sampling charged. Inverting `g` and verifying `ζ` also cost `O(log p)`. This is an **expected randomized** polylogarithmic setup bound for primes where the public `n | p−1` condition is already satisfied. The existing `primitive_two_power_root` instead scans small bases deterministically and has no proven polylogarithmic worst-case trial bound. Lifting a recovered abscissa to a signed point requires a modular square root; an expected-polylogarithmic algorithm such as randomized Tonelli–Shanks can perform it with its nonresidue search charged. The native checker below uses an exhaustive square table only as a small-field control, never as part of the proposed cold decoder. [pcc:unverified]

## Frozen public-toy parity

`PROTOCOL.md` fixed four cells before the native run. `verify.rs` checked every field abscissa in each cell against an independently sorted explicit coset and curve-lift table. Implicit membership, exponent, canonical sign, and the column permutation matched throughout; the checker exited 0 without random streams. Its deterministic first-small-base root search took 6 or 10 trials, which are finite observations and do not support a worst-case search bound. [pcc:unverified]

| `p,t,g` | Coset roots | On-curve columns | Signed points | Off-curve roots | Largest decoder field-product count |
|---|---:|---:|---:|---:|---:|
| `769,3,1` | 8 | 5 | 10 | 3 | 27 |
| `769,5,2` | 32 | 17 | 34 | 15 | 50 |
| `12289,4,1` | 16 | 10 | 20 | 6 | 38 |
| `12289,7,2` | 128 | 62 | 124 | 66 | 77 |

The count includes each abscissa's coset division, membership exponentiation, bit extraction, and final exponent verification, but excludes curve square-root work. JSON and source hashes are in `evidence/SHA256SUMS`. [pcc:unverified]

Build: `rustc --edition=2021 -O research/pdp_implicit_kummer_20261129/verify.rs -o /tmp/pdp_implicit_kummer_verify`, using Rust 1.98.0 (`88d9e12ae`). The checked source SHA-256 is `f0df53aa5d0cb89dd7ea5290921b5cf68f4f3a7cad8bc63ef10fa7301c17ed0e`, binary SHA-256 `d42160c00fcc9a08ee473394d4636d52ebf7ce0b8f961b198f2521195e6f07ab`, and JSON SHA-256 `4aa8a5e8c3e40e45803d44ffb6ea6a1dc756ae144b2cbccd595bade0599c92c2`. [pcc:unverified]

## Scope of the gain and remaining rank work

The present `PrimeKummerBase::build` materializes all `n` roots, sorts them, tries curve lifts, and builds point/column indices on every cold attempt (`src/cryptanalysis/ic_framework/prime_tower.rs`). The implicit map can replace that `Θ(n)` *setup step* for a decoder that handles a bounded number of leaves per attempt, under the randomized root-selection and square-root assumptions above. It does not erase the `Θ(B)` total output needed for `B` independent relation rows or reveal which of the `n` possible labels correspond to the `B` on-curve columns. A full-rank certificate must account for those active columns or produce an exact target dependency by another route. The already retained q-only pair-lift panel has zero uncensored F4 relations and rank 0/5; changing labels cannot repair that solver censoring. No complete `p^{o(1)}` per-attempt relation oracle or required-rank collector has been established. [pcc:unverified]

Sources checked: Petit–Kosters–Messeng PKC 2016 §§3.2–3.3, https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf; Pohlig–Hellman 1978, https://ee.stanford.edu/~hellman/publications/28.pdf; FLINT Pohlig–Hellman and modular-square-root documentation, https://flintlib.org/doc/algorithms/number-theory/discrete-log.html and https://flintlib.org/doc/algorithms/number-theory/sqrt-mod-p.html; the repository's `prime_tower.rs` and prior pair-lift results. KB wrapper unavailable (`research-kb: no executable found`); no KB MCP tool loaded. No novelty claim is made. [pcc:unverified]
