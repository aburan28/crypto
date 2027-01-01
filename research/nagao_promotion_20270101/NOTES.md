# Promoting the Nagao law into the crate: what it actually buys (2027-01-01)

Companion to PR #34. Everything here is `[pcc:unverified]`: producer-run, no replay, no signed
claim.

## 1. The promotion

`research/rho_audit_row8_20261231/genus_ladder_nagao.rs` is a genus-generic hyperelliptic group
law, checked exactly equal to Cantor on 960,000 random pairs and 1,344 degenerate cases in that
study. It is now `src/cryptanalysis/genus_ladder_nagao.rs`, reachable through the existing
`--group-law` switch with three explicit values:

| value | law | genus | measured against Cantor |
|:--|:--|:--|:--|
| `fast` | `FastJ` | 3 and 4 only | 2.51x at g3, 2.31x at g4 |
| `nagao` | `NagaoJ` | every genus `JCurve` accepts | 2.30x at g3, 2.10x at g4; 1.06x-1.87x at g6-10 |
| `auto` | `FastJ` at g3-g4, `NagaoJ` elsewhere | every genus | the better of the two, per genus |

`auto` is a value rather than the default on purpose: `FastJ` beats `NagaoJ` at both genera where
both apply, so routing everything through the generic law would make g3 and g4 *slower*
[pcc:unverified].

## 2. The limitation, stated plainly

**The crate cannot reach the genus range where this law was measured to pay.**
`src/cryptanalysis/genus_ladder.rs` sets `MAX_GENUS = 5` and stores divisors in fixed-size
`[u32; MAX_GENUS]` arrays. The study's 1.06x-1.87x is a g6-g10 result, obtained with `MAX_GENUS`
raised to 16 by a study-local patch. In the crate as it stands, g6-g10 is not representable.

So inside the crate the promoted law applies at genus 1-5, and of those:

- g1, g2: no fast path (the module's own test asserts `fast_ops == 0` at g1) [pcc:unverified];
- g3, g4: `FastJ` is faster, so `auto` does not choose `NagaoJ`;
- **g5: `NagaoJ` is the only faster-than-Cantor option.**

The in-crate value of this promotion therefore rests on a single genus.

## 3. The gap that leaves

Audit row 8 measured g3, g4, g6, g7, g8 and g10. **It never measured g5.** The one genus that
carries the in-crate case is the one genus with no measured factor behind it
[pcc:unverified].

`examples/nagao_g5_cost_20270101.rs` fills that gap. It reuses the study's own unit and shape
(`FPM_1 = mul + 10*inv`, 3 curve seeds x 20,000 generic additions per cell, fallback work
included, `RESULTS.md` §11 and `PROTOCOL_PHASE2.md` §4) and measures g3 and g4 as controls: a
sound harness has to land near the study's published 2.30x and 2.10x before its g5 number means
anything. Both arms divide by the same denominator, which is the defect `ADDENDUM.md` §20 found
in the study's own analysis script.

## 4. Correction carried in this PR

The genus 6-10 range is **1.06x-1.87x** (1.060 at g10 p11 to 1.866 at g6 p211; `RESULTS.md`
§§11, 13). The 1.28x-1.87x that this lead session quoted while promoting the law is the span over
audit row 8's *at-risk* cells only (§5) and is not the law's measured range. The audit revision,
the ACTIVE line and the benchmark errata are corrected on the row-8 branch; the errata had gone
further and "corrected" the bench record's already-correct 1.06-1.87 to the wrong figure, which is
retracted in place.

## 5. What is not claimed

- No speed claim is made for the promotion itself: it is a move, and the factors are row 8's.
- Nothing here changes row 8's verdict, which remains UNRESOLVED on one cell.
- Raising `MAX_GENUS` is not attempted. It touches fixed-size arrays across the genus ladder and
  belongs in its own change, with its own controls.

## 6. Verification status in this container: blocked, with evidence

The module carries seven identity controls (`src/cryptanalysis/genus_ladder_nagao.rs`, `mod
tests`), including equality with `JCurve::cantor` on random generic pairs at every genus the
crate accepts, on the identity element, and on degenerate inputs where `deg u` falls below the
genus. **None of them has been seen to pass in this container.** `cargo test --lib` builds the
whole `crypto` crate as one test binary, and every attempt was killed by the kernel:

```
Memory cgroup out of memory: Killed process 22768 (rustc) total-vm:17884624kB, anon-rss:13895940kB
Memory cgroup out of memory: Killed process  9453 (rustc) total-vm:20225036kB, anon-rss:13884936kB
```

Three attempts: `--release` with default parallelism, debug with `-j1`, and debug with `-j1` and
debug info off. All OOM at roughly 13.9 GB resident against this container's limit; the third
also drove the volume to 2.6 GB free. `cargo check --lib` succeeds, so the code compiles — what
cannot be built here is the test harness.

This is the same limit `research/rho_audit_row8_20261231` recorded. It is an environment
constraint, not evidence about the law: the study's own equality evidence (960,000 random pairs,
1,344 degenerate cases) came from a study-local binary with a much smaller link.

Consequences, stated rather than glossed:

- the promotion's correctness rests on the study's equality evidence plus `cargo check`, not on
  a test run observed here;
- `examples/nagao_g5_cost_20270101.rs` is **written but unrun**, so there is still no measured g5
  factor, and section 3's gap stays open;
- the route for both is the repository's sanctioned one for heavy work (AGENTS.md §9a,
  `isolab-eks` on EKS), or any host that can link this crate's test binary.
