# Mod-ℓ width audit for the extension-IC ladder (cube-root goal 4, round 1)

Precondition named by the task: *"lift the p ≤ 1511 caps and the l < 2^62 guard
**after a mod-ℓ width audit**."* This is that audit. It is static analysis of the
counted `l1c1-cost` pipeline (count-only, local; no EKS, no measurement run). It
settles which caps can be lifted and what, if anything, must change in the
integer arithmetic before the ladder is rerun at p1777/p2027. Every quantitative
statement is `[pcc:unverified]`, derived from the source files cited by line.

## 1. The ℓ-width growth law for the target family

The targets are the `jv-weak-cover-fp6` family (generator
`leads-20261118/fresh-scaling/gen/`), which selects curves by `order_4_prime`:
the group order is `#E(F_{p^6}) = 4·ℓ` with ℓ prime (cofactor exactly 4). So

```
ℓ = #E(F_{p^6}) / 4,   and by Hasse (q = p^6)   ℓ ≤ (p^3 + 1)^2 / 4,
log2(ℓ) ≈ 6·log2(p) − 2.
```

The p1009 production target (`nagao-e2e/public.json`) has
`ℓ = 263807419614139553` = 2^57.872, against the Hasse-upper
`(1009^3+1)^2/4 = 263807420206078225` = 2^57.872 — i.e. the family sits within
one part in 10^9 of the Hasse maximum, so the worst-case `l_max` below is the
operative width.

| p    | log2(p⁶) | ℓ_max = (p³+1)²/4 | log2(ℓ_max) |
|-----:|---------:|-------------------:|------------:|
| 1009 | 59.872   | 263807420206078225 | 57.872 |
| 1511 | 63.368   | 2975272820621143056 | 61.368 |
| 1777 | 64.771   | 7871628249812675089 | 62.771 |
| 2027 | 65.911   | 17340535338922772964 | 63.911 |
| 2069 | 66.088   | 19611145090317035025 | 64.088 |

Reference thresholds: `2^62 = 4.612e18`, `2^63.5 = 1.304e19`,
`2^64 = 1.845e19`.

## 2. Storage width (does ℓ, and a residue mod ℓ, fit u64?)

ℓ and every residue in `[0, ℓ)` must fit `u64` (the fixture format stores `l`
and `expected_scalar` as `u64` — `nagao-e2e/native/prepare.rs` rejects a fixture
whose `expected_scalar` is not `as_u64`). This holds iff ℓ < 2^64.

- p1009, p1511, p1777, p2027: ℓ_max < 2^64 → **fits u64**. ✓
- p ≳ 2069: ℓ_max ≥ 2^64 → **does not fit u64**; the fixture format and all
  `u64` scalar storage would have to widen to `u128`/bigint. This bounds the
  ladder reachable without a storage rewrite at **p ≤ ~2063**.

So storage is not a blocker for p1511/p1777/p2027; it is the wall just beyond
p2027.

## 3. Arithmetic width (integer overflow in the mod-ℓ sites)

All mod-ℓ scalar arithmetic goes through `mulm` (`l1-steps-2-3/ffield.rs:10`):

```rust
pub fn mulm(a: u64, b: u64, p: u64) -> u64 { ((a as u128 * b as u128) % p as u128) as u64 }
```

`powm`/`invm` iterate `mulm`. A single product `a·b` with `a,b < ℓ` is
`< (2^64−1)² < 2^128`, so **one product is u128-safe for every u64 ℓ**. The
width question is therefore only about expressions that combine products
*before* reducing. Every `as u128`/`as i128` mod-ℓ site in `l1c1_cost.rs`:

| line(s) | expression | operand sizes | safe while |
|--------:|------------|---------------|-----------|
| 683–684, 2082–2083 | `(a + al) % l` | two residues `< ℓ` | ℓ < 2^127 (always) |
| 700 | `rhs − (t·d % l)` (i128) | product reduced first | ℓ ≤ 2^64 (always, u64) |
| solve_two 1479–1484 | `(mulm + l − mulm) % l` | each `mulm` already `< ℓ` | ℓ ≤ 2^64 (always, u64) |
| **750** | **`(me.k·k + me.t·d) % l`** | **two un-reduced products** | **2·(ℓ−1)² < 2^128 ⟺ ℓ < 2^63.5** |
| 630,634,648,1403,1408 | `c[bi] += coef·sm` (i128) | small **relation** coeffs, reduced by `red(·,l)` only at the end | not ℓ-sized (safe) |

The i128 accumulators (630–648, 1403–1408) build the affine relation
`R = Σ eᵢBᵢ − Σ coefⱼ D_keyⱼ` from **small integer relation coefficients**
(`e`, `coef`, `sm`), and are reduced mod ℓ only inside `build`/`red(x,l)`
(line 638). Their operands are not ℓ-sized, so they do not scale with ℓ width.

The library projection `jv_homogeneous_quotient.rs:97` reduces each product
before accumulating (`product = a·h % m; dot = (dot + product) % m`, lines
109–110), so it is u128-safe for any ℓ < 2^64 — it is not a concern.

**The single binding site is `l1c1_cost.rs:750`**: it is the only place in the
pipeline that sums two un-reduced mod-ℓ products in u128. It overflows once
`2·(ℓ−1)² ≥ 2^128`, i.e. ℓ ≥ 2^63.5 = 1.304e19.

Applying the ℓ_max of §1:

| p    | ℓ_max | line 750 (ℓ < 2^63.5) | storage/one-product (ℓ < 2^64) |
|-----:|------:|:---------------------:|:------------------------------:|
| 1009 | 2^57.9 | safe | safe |
| 1511 | 2^61.4 | safe | safe |
| 1777 | 2^62.8 | safe | safe |
| 2027 | 2^63.9 | **OVERFLOW** | safe |
| 2069 | 2^64.1 | overflow | **OVERFLOW (u64)** |

## 4. Cost-model width (does the bitop pricing track ℓ?)

`jv_bitops::widths(p, l)` (`src/cryptanalysis/jv_bitops.rs:229`) derives both
widths at runtime from the actual arguments:
`field bits = 64 − p.leading_zeros()`, `r_bits = 64 − l.leading_zeros()`. Mod-ℓ
hooks (`hook_muls(l,·)`, `hook_inv(l)`) are priced at `r_bits`, mod-p ops at
`field bits`. The width test `widths_follow_p_and_l` (line 663) pins this. So
**the cost model already scales to larger p and ℓ with no change**; the reported
per-phase bitops and the total-exponent / distance-to-rho numbers remain
apples-to-apples across the ladder.

## 5. Conclusions and the cap-lift plan

The guard is `l1c1_cost.rs:1501`:
`if p != 1009 || l >= 1u64 << 62 { return Err("domain: ... p = 1009 and l < 2^62 only"); }`.

Both clauses are artificial relative to the arithmetic:

1. **p1511** — ℓ_max = 2^61.4 is already **below the current 2^62 ℓ-bound**; it
   is blocked *only* by the `p != 1009` clause. Admitting it needs no arithmetic
   change and no cost-model change: **drop the `p != 1009` clause**.
2. **p1777** — ℓ_max = 2^62.8 is above 2^62 but below both 2^63.5 (line 750) and
   2^64 (storage/one-product). Admitting it needs the `p != 1009` clause dropped
   **and** the ℓ-bound raised; no arithmetic change. Safe ℓ-bound for the
   current code: **`l < 1u64 << 63`** (≈ 2^63 < 2^63.5, keeps line 750 safe with
   margin). This admits p1009/p1511/p1777 with zero code change beyond the guard.
3. **p2027** — ℓ_max = 2^63.9 exceeds the 2^63.5 line-750 limit. Admitting it
   requires a one-line, identity-preserving fix at line 750: reduce each product
   mod ℓ before summing,
   `let lhs = ((mulm(me.k,k,l) as u128 + mulm(me.t,d,l) as u128) % l as u128) as u64;`
   (or a shared `mulm`-based helper). After that, the ℓ-bound can go to
   **`l < 1u64 << 64`** (i.e. drop it: any u64 ℓ is then safe). This changes no
   counted result — `mulm(x,y,l)` returns exactly `x·y mod ℓ`, so the value is
   identical; only the intermediate width changes.
4. **p ≳ 2069** — ℓ_max ≥ 2^64; ℓ and residues no longer fit u64. This needs a
   u128/bigint storage + fixture-format rewrite and a Montgomery/128-bit modmul,
   out of scope for this ladder. The ladder is cleanly reachable to **p ≤ 2027**.

### Recommended staging for the rerun round

- **Step A (no arithmetic change):** replace the guard with a width-keyed check
  `if l == 0 || l >= 1u64 << 63 { Err(...) }` and remove the `p != 1009` clause.
  Rerun the counted `l1c1-cost` ladder at **p1511 and p1777**. Both are
  provably u128-safe at line 750 (§3). Add the resume checkpoint and the
  benchmark record; report the per-phase exponents and the §5a distance to
  matched rho at the two new ℓ.
- **Step B (one-line identity-preserving fix):** apply the line-750
  reduce-before-add, raise the guard to admit any u64 ℓ, add a dev assertion
  `debug_assert!(l < 1u64 << 64)`, and extend the ladder to **p2027**.
- Each step must keep the existing identity gates (chain, rows, scalar) and the
  PC1 Run50 reproduction; a counted result only moves if the gates pass.

No cost-model change, no storage change, and no arithmetic change are required
for p1511/p1777; p2027 needs only the single reduce-before-add at line 750.

`[pcc:unverified]`
