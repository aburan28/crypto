# Equivariant F4: the d ≤ 40 cap, the F_{2^130} kill test, and go/no-go

**Date.** 2026-12-02. **Worktree.** `/Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130`,
git `d31dc8a857d`, clean. **Scratch.** `/Volumes/SSD990/llm/tmp/opencode/equivcap/`.
**Host.** Apple M4 Pro, arm64, 14 cores, 48 GiB RAM (`sysctl -n hw.memsize` = 51,539,607,552 B).
No repository file was modified. No release build was attempted (the worktree volume had
628 MiB free; the cargo target volume 5.8 GiB).

Labels used below: **[M]** measured here or recorded in a cited run, **[D]** derived by
computation from measured inputs, **[P]** proposed (not run).

---

## 1. The cap site and what actually fires

### 1.1 The quoted guard

`src/cryptanalysis/equivariant_f4.rs:482-484` in `CharField::new`:

```rust
if d > 40 {
    return Err(EquivariantError::FieldTooLarge { d });
}
```

with `d = ord_n(2)` computed just above (l. 476-481) and the field doc at l. 309-310:

```rust
/// `F_{2^d}`, `d ≤ 40`, elements as bit-polynomials in a `u64`; log tables
/// for `d ≤ 16`, bit-serial multiplication above.
```

The error variant is documented at l. 146-147 (`/// ord_n(2) exceeds the 40-bit field the module
implements.`). Failure mode: `orbit_decompose` calls `CharField::new(n)?` at l. 622-623, so
`equivariant_f4` returns `Err(FieldTooLarge { d })`; `equivariant_f4_or_trivial` (l. 1002-1014)
catches only `NotInvariant` and re-raises this error, so there is no automatic fallback.

The 40 is a conservative self-limit, not the width of the type: the `u64` code is still correct at
`d = 63` (`a < 2^63`, `a << 1` may reach bit 63 and is reduced by `poly`), and at `d = 64` the
`1u64 << d` sites (l. 330, 486, 457) overflow.

### 1.2 The cap that fires first for every barrel cell

`src/cryptanalysis/equivariant_f4.rs:181-184`:

```rust
let nv = perm.len();
if nv > 64 {
    return Err(EquivariantError::BadAction("more than 64 variables".into()));
}
```

The barrel system needs `5n + 2l` variables (`barrel_system`, l. 1396-1401). With `l = 3`:
`n = 11` → 61 variables (fits); `n = 13` → 71 (already over). So **every** `n ≥ 13` cell is
rejected by the 64-variable monomial-mask cap before the field cap is reached. Conversely, the
field cap only binds when `ord_n(2) > 40`, which requires `n ≥ 53`, hence `nv ≥ 271`:

| n | d = ord_n(2) | vars (l=3) | first guard to fire |
|---:|---:|---:|:--|
| 11 | 10 | 61 | none (both pass) |
| 13 | 12 | 71 | `nv > 64` (l. 182) |
| 23 | 11 | 121 | `nv > 64` |
| 31 | 5 | 161 | `nv > 64` |
| 41 | 20 | 211 | `nv > 64` |
| 53 | 52 | 271 | `nv > 64` |
| 61 | 60 | 311 | `nv > 64` |
| 131 | 130 | 661 | `nv > 64` |

The `d > 40` list for prime `n ≤ 131` (computed by the awk one-liner in §1.4) is
n = 53, 59, 61, 67, 83, 97, 101, 103, 107, 131 — all with ≥ 271 variables.

**Consequence.** Lifting `d ≤ 40` to `d ≤ 63` (u64) or `d ≤ 191` (`WideGf2x3`) unlocks **zero**
barrel cells by itself. The enabling change is the monomial-mask width, not the field type.
The prototype for that exists only as `examples/g2_wide_probe.rs` with 3-word (192-bit) masks
(l. 6-7, 25 `const WORDS: usize = 3`), measured at n = 13-23 in
`RESEARCH_G2_EQUIVARIANT_F4_SCOPE.md` §3.3.

### 1.3 The stated blocker, triaged

The lead card names two blockers: the `d` cap and the "missing hyperoctahedral flips". They are
not on the same axis. The flips `(Z/2)^m ⋊ S_m` (module doc l. 36-38: "the hyperoctahedral flips
and summand permutations of the leads assessment are not") are an extra symmetry that would shrink
the *F_2* side and the trivial block; they are orthogonal to the field degree and are not needed
to lift the cap. Wide arithmetic is already provided by `WideGf2x3` (§2). The blocker that actually
binds is the 64-variable mask cap (§1.2) plus the dense-block memory at the target sizes (§4).
The recorded "95× at n = 11" is a *ratio* measured on a 17k × 35k matrix; it says nothing about
whether the n = 131 matrix exists in memory.

### 1.4 Reproduction of the cell list

```
awk 'function isp(n,i){if(n<2)return 0; for(i=2;i*i<=n;i++) if(n%i==0) return 0; return 1}
BEGIN{for(n=3;n<=131;n+=2){if(!isp(n))continue; v=2%n; d=1; while(v!=1){v=(v*2)%n; d++}
if(d>40) printf "n=%d d=%d vars(l=3)=%d\n", n, d, 5*n+6}}'
```
(scratch, re-runnable; output as in the table above).

---

## 2. Wide-arithmetic state

### 2.1 What exists

`src/cryptanalysis/wide_gf2m.rs`:

- `WideGf2` — `u128`, `2 ≤ n ≤ 127` (l. 1-3, 104-108). Karatsuba over three 64-bit
  carry-less products, sparse-term fold (`reduce`, l. 166-186).
- `WideGf2x3` — `[u64; 3]` (`Fe3`, l. 288-290), `2 ≤ n ≤ 191` (assert l. 419-422). Six
  carry-less multiplies (`mul_unreduced`, l. 495-511), a general sparse fold
  (`reduce_general`, l. 514-533) and a **hand-folded** `z^131 + z^13 + z^2 + z + 1`
  reduction (`reduce_ecc2k130`, l. 537-557); `mul` l. 569-571, Itoh–Tsujii `inv` l. 594,
  `trace` l. 637-645, `mask`/`ZERO`/`ONE` l. 468-473.
- The pinned ECC2K-130 constants are at l. 292-300; `ecc2k130()` l. 400-402.

So the widest type is 3 words / 191 bits. `d = 130` fits with 62 bits of headroom. `Fe3` is
24 bytes per element.

### 2.2 Measured kernel costs on this host

Compiled with `rustc -O --edition 2021 -C target-cpu=native`, including `wide_gf2m.rs`
verbatim via `#[path = "..."]` and stubbing only `IrreduciblePoly`
(`/Volumes/SSD990/llm/tmp/opencode/equivcap/wgf_bench.rs`, `f130.rs`):

```
baseline: dependent 64-bit XOR 0.336 ns/op
n=131 pinned pmull: mul 13.9 ns (41.3 xor-units), sqr 10.4 ns
n=130 dense Phi_131 (130 low terms) general: mul 29032.2 ns (86428.9 xor-units)
n=130 sparse 4-term (timing proxy) general: mul 31.4 ns (93.5 xor-units)
n=127 u128 pmull: mul 13.5 ns (40.3 xor-units)
n=131 WideGf2x3::trace 994.9 ns/call
row XOR (contiguous 64 KiB rows): 0.4252 ns/word (2.35 words/ns, 18.8 GB/s)
```
(`/usr/bin/time -l ./wgf_bench`, `./f130`, `./xor_tp`; raw log `equivcap/bench.log`). Two runs
agree to ~2%; ranges over both: n=131 pinned mul 13.8-13.9 ns, n=130 trinomial 25.7-26.2 ns,
dense Φ_131 29.0-29.3 µs, dependent XOR 0.334-0.336 ns, row XOR 0.418-0.425 ns/word.

The repository's own recorded numbers for the same pinned field are 24.0/24.7/33.9 ns mul and
23.1/24.4/28.4 ns sqr on a Xeon at 2.80 GHz (`wide_gf2m.rs:23-27`, release test
`wide_gf2m::tests::bench_x3_131_vs_u128_127`, l. 972-1020). The M4 Pro is ~1.7× lower per-mul cost;
the *ratio* to a word XOR is what the kill test needs.

### 2.3 What a port to `Fe3` would have to touch

All in `equivariant_f4.rs`, all currently `u64`:

- `Gf` (l. 312-317) and `CharField` (l. 463-471): element, `poly`, `tr_mask`, `zeta_pows`.
  `Gf::new` (l. 329-341) *searches* for an irreducible by scanning odd `low` and testing
  `Gf::irreducible`; at d = 130 that is not usable, so the modulus must be hard-coded.
  `inv` uses `1u64 << d` (l. 457) — needs `WideGf2x3::inv`.
- `Decomposition::character_matrix` (l. 785-800) returns `Vec<Vec<u64>>`; `BlockRows::Field`
  (l. 823-826) stores `Vec<Vec<u64>>`; `rref_gf_counted` (l. 844-883) takes `&Gf` and `u64` rows.
- `inverse_dft` (l. 1063-1073): `lambda = 1u64 << bit` for `bit in 0..f.d`, then
  `gf.mul(lambda, wk)` and `f.trace(gf.mul(lw, zeta_pows[...]))` per nonzero entry per bit.
  With `d = 130` this is 130 basis rows per reduced row, each with 2 field muls + 1 trace per
  entry.
- `CharField::trace` is O(1) today (mask parity, l. 524-527). It **must stay O(1)**: the
  built-in `WideGf2x3::trace` costs 995 ns/call (130 squarings), i.e. 38× a mul. The port needs
  a 3-limb `tr_mask` computed once exactly as l. 492-501 does it for `u64` (130×130 squarings
  ≈ 0.4 ms at 26 ns).

Estimated port size **[P]**: 3-5 days for a `Fe3`-generic field/block path, plus tests that
reproduce the n = 11 counts and the `row_space_agrees` check.

---

## 3. The F_{2^130} representation and the kill test

### 3.1 Representation

`d = ord_131(2) = 130`, so the splitting field is `F_{2^130}`: **130 bits = 3 words**, one `Fe3`
per element (24 B), 62 bits of the third limb unused.

The natural modulus `Φ_131(z) = z^130 + … + z + 1` is a trap: its 130 low terms make the generic
fold reduce only one bit per pass. Measured: **29.0-29.3 µs per multiply** (86,400-87,500
xor-units), ~2,100× the pinned 131-bit field and ~1,120× the trinomial. `reduce_general` (l. 514-533) terminates because each pass strips the
top bit, but at 130 terms × ~130 passes it is hopeless.

Instead use the **trinomial**

```
F_{2^130} = F_2[z] / (z^130 + z^3 + 1)
```

checked irreducible by the standard test (`x^(2^130) ≡ x` and
`gcd(x^(2^(130/q)) − x, f) = 1` for q = 2, 5, 13), program
`/Volumes/SSD990/llm/tmp/opencode/equivcap/irr130.rs` (it also passes sanity checks at degree 8:
`x^8+x^4+x^3+x+1` irreducible, `x^8+1` reducible). Output:

```
trinomial: x^130 + x^3 + 1
trinomial: x^130 + x^127 + 1
pentanomial: x^130 + x^3 + x^2 + x^1 + 1
```

A primitive 131st root in that field, found as `g^((2^130−1)/131)` with g = 2
(`f130.rs`, exponent by long division since 2^130−1 does not fit `u128`):

```
zeta from g=2 : limbs 1b65000001b35b67 e5000000001b6500 0000000000000001
order(zeta) = 131
Frobenius orbit of zeta has 130 distinct elements
```

So `ζ` has exact order 131 and its minimal polynomial is `Φ_131` (degree 130), as required.
The forward/inverse DFT and the `(n−1)/d = 1` character-block count are unchanged; only the
element type and the modulus change.

### 3.2 The kernel

A field mul-add is `mul` (six `PMULL`/`PCLMULQDQ` plus the fold) followed by a 3-word XOR. The
general fold with 2 low terms measures 26.2 ns; the hand-folded 131-degree field measures
13.9 ns, so a hand-fold for `z^130 + z^3 + 1` (`x^130 = x^3 + 1`, one fold per high bit, three
limbs) should land near 14-16 ns **[P]**.

Note the reduction identity if `Φ_131` is preferred for other reasons: in
`F_2[z]/Φ_131`, `z^130 = z^129 + … + 1`, so folding a high bit at `130 + j` is a run of 130
consecutive ones starting at bit `j` — an O(words) shift/prefix-XOR, not 130 XORs. Either
representation is fine; what is not fine is handing `Φ_131`'s full term list to
`reduce_general`.

### 3.3 Kill test: command and bar

Command (scratch only; includes the repo's `wide_gf2m.rs` verbatim, `rustc -O`, no cargo
release):

```
cd /Volumes/SSD990/llm/tmp/opencode/equivcap
rustc -O --edition 2021 -C target-cpu=native f130.rs -o f130
/usr/bin/time -l ./f130
```

Output (this host): `mul 25.7-26.2 ns` (75.2-82.3 xor-units), `order(zeta) = 131`,
`Frobenius orbit ... 130 distinct elements`; peak RSS 2.0 MB, 0.13 s wall. Raw log:
`/Volumes/SSD990/llm/tmp/opencode/equivcap/bench.log`.

**Pricing convention.** The module counts one `u64` XOR as one `OpUnit::WordXor`
(`equivariant_f4.rs:810-815`). The bar "at d words" means one `F_{2^130}` mul-add may cost up
to d = 130 word ops.

| unit | measured mul | vs 130-word bar |
|:--|--:|:--|
| dependent 64-bit XOR, 0.334-0.336 ns | 25.7-26.2 ns = 77-78 units | **pass, 1.67×** |
| dependent 64-bit XOR, 0.318-0.342 ns | 75-82 units | pass, 1.6-1.7× |
| contiguous row XOR, 0.418-0.425 ns/word | 61-62 units | pass, 2.1× |
| hand-folded (projected 14 ns) | 33-44 units | pass, 3-4× |

**Verdict on the literal test: PASS**, but the margin is 1.6-2.1×, not orders of magnitude. It is
sensitive to the word-op unit; anyone re-running this should state the unit. The pathological
`Φ_131` term list would fail the literal test by ~670× (86,429-87,515 units) — so the modulus
choice is part of the kill test, not an implementation detail.

**Application-level bar.** At n = 131 the character block is 1/n of the symmetric matrix in each
dimension, and `n_vars/64 ≈ 10.3` words per `F_2` row. Scaling the measured n = 11 margin
(164,522,573 / 475,613 = 345.9 word-ops per field mul-add, `equivariant_f4.rs:121`) by
`(131/11)² × (130/10) × (661/64)/(61/64)` gives **≈ 6.9 × 10^6 word-ops removed per field
mul-add**. Measured 61-82 units → margin ≈ 8 × 10^4. So at n = 131 the arithmetic is not the
question at all; even the 29 µs `Φ_131` fold leaves ~80×. This is the number that matters, and
it says the field cap is the wrong scapegoat.

---

## 4. d = 41..64 feasibility

### 4.1 Which cells exist

Only n = 53 (d = 52), 59 (58), 61 (60), 97 (48), 103 (51) are in `41 ≤ d ≤ 64` among primes
≤ 131. `5n + 2l ≥ 271` for all of them, so all need > 64-bit masks (§1.2). The first cell in
this set is n = 53. (The `d > 64` cells — 67, 83, 101, 107, 131 — are out of reach for the same
mask reason and are treated in §4.2.)

### 4.2 Dense-block storage at degree 3

Derived by exact combinatorial counting of the Macaulay box
(`rows = n + (2n + 3·C(n,2))(nv+1) + 3·C(nv+1,2)`, `cols = C(nv+3,3)`), times the measured
n = 11 column density 34,606/41,664 = 0.831; the row formula reproduces the measured n = 11 cell
to 0.02% (17,278 vs 17,281) and the n = 23 block rows/cols to 0.3%/0.0% against
`RESEARCH_G2_EQUIVARIANT_F4_SCOPE.md` §3.3. Program:
`/Volumes/SSD990/llm/tmp/opencode/equivcap/sizes.rs`, `./sizes`.

| n | vars | plain F_2 matrix | one character block (Fe3) |
|---:|---:|---:|---:|
| 11 | 61 | 75 MB | 0.1 GiB (measured: 1631 × 3166) |
| 31 | 161 | 0.02 TB | 3.8 GiB |
| 41 | 211 | 0.10 TB | 10.6 GiB |
| 53 | 271 | 0.44 TB | 28.0 GiB |
| 61 | 311 | 1.0 TB | 47.9 GiB |
| 73 | 371 | 2.8 TB | 95.5 GiB |
| 131 | 661 | 89.1 TB | **928 GiB** |

On this 48 GiB host: n = 41 fits (10.6 GiB); n = 53 does not (28 GiB block plus the
decomposition's `rep_cols` for a 1.26M × 2.79M sparse matrix). n = 61 needs 64-128 GiB; n = 131
needs ~1 TB for the block and 89 TB for the plain control.

Also note the **control** is the larger object: `plain_f4` materializes the symmetric matrix
(`equivariant_f4.rs:1127-1133`), so a timed A/B at n = 53 would need 0.44 TB — impossible. At
n ≥ 53 the comparison can only be *counted* (ops), not wall-clocked.

### 4.3 The u64 lift to d ≤ 63

Cheap **[P]**: change the guard at l. 482 from 40 to 63, and the `Gf::new` scan is still fine
(it returns at the first irreducible, and `mul_slow` is correct at d = 63). This is ~1 day
including tests. It unlocks only synthetic single-block cyclic systems at n = 53/59/61 with
nv ≤ 64; no barrel cell fits, and its matrices are tiny enough that orbit bookkeeping dominates.
It is not a useful measurement of the d-scaling of the block kernel.

### 4.4 What the d = 41..64 question would actually cost

The first measurable d > 40 barrel cell is n = 53 (d = 52): 28 GiB block, 0.44 TB control, and
5-word masks (271 bits). So the honest prerequisite list is: (i) 5-word mask engine,
(ii) u64 field guard to 63, (iii) a ≥ 64 GiB host, (iv) counted (not timed) A/B. Steps (i) and
(iv) are the work; the field change is trivial. n = 131 additionally needs (v) `Fe3` + tr_mask +
the trinomial modulus and (vi) ~1 TB RAM — which no host in this lab has.

---

## 5. Go / no-go

**NO-GO** on T19 as worded ("lift the cap with `WideGf2x3` so the blocks reach n = 131").
Reasons, in order of bindingness:

1. The 64-variable mask cap (l. 182) excludes every barrel cell with n ≥ 13; the d cap never
   fires for a reachable barrel cell. `WideGf2x3` alone changes nothing.
2. n = 131 at degree 3 is 928 GiB *per character block* and 89 TB for the plain control — a
   memory wall ~20× beyond a 48 GiB host; the block alone needs ~1 TB of RAM. The scope note's
   ≈300× (`RESEARCH_G2_EQUIVARIANT_F4_SCOPE.md:118-121`) is a ratio between two matrices that
   cannot be stored.
3. The literal arithmetic kill test passes (25.7-26.2 ns = 61-82 word ops vs the 130-word bar), so
   the lead is not killed by arithmetic; it is killed by the object size.

**GO** on a re-scoped, cheaper ladder (no `WideGf2x3` needed for the first two rungs):

1. **Immediate, no new code:** run `examples/g2_wide_probe.rs` at n = 31 (161 vars ≤ 192) and
   n = 37 (191 vars) at degree 3, extending the measured ratio table past n = 23. The probe
   builds the full 275k × 588k symmetric matrix at n = 31 (~20 GB of bitsets), so it needs
   ≥ 32 GiB free; the dense `F_2` control at n = 23 already took 232 s, and cubic scaling
   suggests ~40 min at n = 31. Feasible on a 48 GiB host, not on a small one.
2. **Small port:** move the 3-word mask path from the probe into `equivariant_f4.rs`, then run
   n = 31 and n = 41 block-only at degree 3 (3.8 / 10.6 GiB blocks) on this host. This measures
   whether the block ratio survives past the 64-variable wall — the actual open question.
3. **Only then:** u64 d ≤ 63 (1 day) + 5-word masks, and n = 53 (d = 52) on a ≥ 64 GiB host,
   counted A/B only. That is the first and only feasible d > 40 barrel cell.
4. **Defer** `Fe3`/191-bit work until an 11-word mask engine exists; even then n = 131 is a
   1 TB block. If it is built anyway, hard-code `z^130 + z^3 + 1`, the ζ constant in §3.1, and
   a 3-limb `tr_mask`; never call `WideGf2x3::trace` per entry and never pass `Φ_131`'s full
   low-term list to `reduce_general`.

T22 (rank-indexed elimination inside blocks) is orthogonal: it reduces time, not memory, and
does not change any verdict above.

---

## 6. Measured / derived / proposed

**Measured (this host, commands in §2.2/§3.3, log `equivcap/bench.log`):** mul 25.7-26.2 ns at
n = 130 (trinomial, general fold); 13.8-13.9 ns at n = 131 (pinned); 29.0-29.3 µs with Φ_131's
dense term list; sqr 10.3-10.4 ns; `trace` 995-1000 ns; dependent XOR 0.318-0.336 ns; row-XOR
throughput 0.418-0.425 ns/word; peak RSS 2 MB.
**Recorded (not re-run):** 164,522,573 plain word ops vs 1,722,562 at 1 word / 6,003,079 at
d words for n = 11, D = 3 (95.5× / 27.4×, `equivariant_f4.rs:119-122`); 31-128× on rank at
n = 11-23 (`RESEARCH_G2_EQUIVARIANT_F4_SCOPE.md` §3.3); 24-34 ns per n = 131 mul on the Xeon
(`wide_gf2m.rs:23-27`).
**Derived:** the d > 40 cell list and variable counts; the block/plain storage table (exact
combinatorial box × measured n = 11 density); ≈6.9 × 10^6 word-ops per mul-add at n = 131; the
"mask cap binds first" argument.
**Proposed:** the `Fe3` port shape, the trinomial/ζ constants, the hand-fold, the ladder in §5.

## 7. Gaps

- No release build and no crate test run: the 95×/27× figures are cited from the module's
  recorded table, not reproduced. A dev `cargo test --lib` would recompile a 1.9 GB rlib on a
  volume with 5.8 GiB free; not attempted.
- The n = 131 block sizes are extrapolations from the exact monomial box times the n = 11/23
  density, not an actual matrix. The density could drift by a few percent; it cannot close a
  928 GiB vs 48 GiB gap.
- Elimination *time* at n ≥ 41 is not projected: the measured n = 11 field-op count is ~10^4
  below the dense-cube model because Macaulay rows are sparse, and fill-in at n = 41+ is unknown.
  Memory is the hard wall; time would need its own run.
- Whether a production n = 131 relation search would use this 5n + 2l barrel formulation at all
  is a separate modeling question. The 300× projection is relative to that formulation; no
  other n = 131 equivariant cell is specified in the records.
- I did not verify the `WideGf2x3` claim that `n = 163`/`191` exercise the general path beyond
  the source (l. 20-23); only the 130/131 paths were run here.
