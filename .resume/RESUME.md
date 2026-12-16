# Resume: crypto @ aburan28/charming-clarke-qfc2gp

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone. -->

## Goal

Settle the first unchecked `docs/ACTIVE.md` item: **re-measure the prime-field
fast-rho step rate on an idle host, and settle whether the negation map pays.**
Tracking: `docs/ACTIVE.md` line 76 and draft PR #8439. Branch
`aburan28/charming-clarke-qfc2gp`, based on `main` @ `57f7cdc974`.

This is the prime-field rho *reference* every IC comparison divides by, so its
true cost is upstream of every prime-field IC claim.

## Key decomposition (the main analytical result so far)

The item bundles two questions with different dependencies:

- **(A) Does the negation map pay its √2?** This is a question about **step
  counts**, which are **host-independent**. It does NOT need an idle host. It
  is settled by an A/B of step counts with the map on vs off on identical
  curves and seeds, compared as a *ratio* (expected 1/√2 ≈ 0.707 if the map
  pays). The ratio form also sidesteps the literature's constant-convention
  ambiguity (√(πn/4) vs √(πn/2) for "the rho expectation") entirely.
- **(B) Why is the 56-bit rate 1.3e7 steps/s when §1's 106 ns batched add
  implies ~1e8/s?** This is a question about **steps per second** and does
  need an idle, uncontended host.

## State of the evidence

Verified against primary sources this session, all `[pcc:unverified]`:

1. `RESEARCH_PRIME_FAST_ECDLP.md:97` on `main` still reads "the step counts
   match `√(πn/4)` ... so the negation map is delivering its √2".
2. **PR #8045, which `docs/ACTIVE.md` says corrected that line, is OPEN and
   UNMERGED.** The correction is not on `main`.
3. That file's last touch is `1e85fdf181` "Restore main content deleted by
   sparse branch merges" — the same commit `docs/ACTIVE.md` item 78 blames for
   the `reproduction.lock.json` mismatches.
4. Recomputed the table's own 11 rows independently (deterministic
   Miller–Rabin for `p`, `p` = largest prime below `2^bits` with `p ≡ 3 mod 4`;
   `n ≈ p` within Hasse, which matters only at 16–20 bits). Reproduces
   `docs/ACTIVE.md`'s figures exactly: **10/11 rows above the discounted
   `√(πn/8)`, geometric mean 1.574**.
5. Sharper than the item states: restricted to the **walk-dominated rows**
   (≥ 36 bits, per the doc's own set-up caveat) the geometric mean is
   **1.98× the discounted prediction and 1.40× the undiscounted one** — i.e.
   on exactly the rows where walking dominates, step counts sit ~40% *above*
   plain rho, the opposite of a √2 gain.
6. Outlier to explain: the **32-bit row** is the only one below both
   predictions (0.448 undiscounted / 0.633 discounted) — it would beat plain
   rho by 2.2×, which no correct implementation should.

## Hypothesis under test

The negation map as implemented does not pay its √2; the most likely mechanism
is **fruitless cycles** (the map's known pathology — Bernstein–Lange–Schwabe)
plus the cost of the "deterministic fruitless-2-cycle escape" the doc mentions,
which together can exceed the √2 the map buys.

Discriminating test (host-independent, arm 3 isolates the mechanism):
an independent from-scratch r-adding walk, three arms on identical curves and
seeds — **plain**, **negation-naive** (no escape), **negation-escape** —
reporting step-count ratios and a fruitless-cycle counter.

## Where the work is

- `research/prime_rho_negation_audit_20261216/` (evidence dir for this task).
- Scratch analysis script reproducing item 4/5:
  `/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad/rho_out.txt`
  (regenerable; the script is inlined in the session log entry).

## Blockers

- **Native Rust A/B is not runnable in this container.** The full `crypto_lib`
  build needs ~1.5 GB of target/; this container has ~0.9 GB free (97% full).
  The same wall stopped the g3 round-2 run. A native map-on/map-off A/B of the
  repo's own `rho_parallel` needs a disk-capable host.
- **(B), the steps/s re-measure, needs an idle host** and, per CLAUDE.md §9a,
  the `isolab-eks` route with an owner-frozen task card. Not authorized here;
  loading instructions alone does not authorize an experiment.
- S3 checkpoint push may fail: `pcc/README.md` records the credentials as
  invalid since 2026-11-25 (`docs/ACTIVE.md` item 79).

## Next step

Run the three-arm step-count A/B locally in pure Python (no timing claim, no
`benchmarks/` row, no leaderboard row — a local development check), at bit
sizes where it is cheap (24/28/32 bits, many seeds), and report the measured
map-on/map-off ratio against the 0.707 the √2 claim predicts.
