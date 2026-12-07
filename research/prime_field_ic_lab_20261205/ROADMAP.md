# prime-field-ic-big — support-everything roadmap

Status: `done` = measured/working today; `next` = the immediate build; `todo` =
required for the full claim. One checkbox per deliverable, so the list is also
the work queue.

## A. Arithmetic and curve layer

- [x] Arbitrary-precision field (`num-bigint`), add/double/mul, selftest.
- [x] Jacobian coordinates (one inverse per conversion, not per add).
- [ ] Windowed scalar multiplication.
- [ ] Batch inversion.
- [ ] Point compression, hashing to a curve, deterministic generator.
- [ ] Optional endomorphism (GLV) hook for j0/j1728 curves.

## B. Curve sources (the “everything” requirement)

- [x] `secp256k1`, `p256` presets with selftest `[n]G = O`.
- [x] `p384`, `p521` presets (selftest `[n]G = O`; 3.46 and 7.26 µs/add).
- [x] `--p/--a/--b/--gx/--gy/--n` custom curve input (any prime, any size).
- [x] Known-order generator: CM j0 at 20–48 bits (`--gen-j0`), validated.
- [ ] Known-order generator: standard/NIST/Curve25519 family table.
- [ ] Known-order generator: import from the `crypto` roster and archives.
- [ ] Curve validation: discriminant ≠ 0, `G` on curve, `[n]G = O`, n prime.

## C. Baselines and counters

- [x] Counted rho walk (Floyd, no table), 16-way hashed partition, 5-salt
      median, fitted alpha = 0.5160 (R² = 0.9944) over 20–44 bits.
- [ ] Distinguished-point rho, negation folding, parallel workers.
- [x] BSGS baseline at matched table size (alpha = 0.5407, R² = 0.9958).
- [ ] Operation counters split by add/double/inverse/mul; CPU-time and wall-time
      modes; load recorded with every receipt.

## D. Candidates

- [x] Pair-table MITM m=2, native 20–26 bits, every log verified, alpha = 0.6889 [pcc:unverified]
      (no win; see `RESULTS.md`).
- [x] 3-sum k-sum, native 20–26 bits, every log verified, alpha = 0.7672 [pcc:unverified]
      (no win; worse than the pair table).
- [ ] Pair-table MITM m=3, k-sum 3–7 (the library `KSumOracle` exists but is not
      in `ic bench`).
- [x] Semaev S_3 exhaustive root search, native 20–23 bits, every log verified, [pcc:unverified]
      alpha = 1.0439 (no win; the F4/SAT arm is separate and still unbuilt).
- [ ] Lifting to Q / number fields (xedni screen already FAIL; attach receipt).
- [ ] Isogeny factor bases (measured 0.7279 in the lab; native version needed
      above 40 bits).
- [ ] Weil descent (ruled out for prime fields; record the scope proof).

## E. Measurement and claims

- [x] Log-log fit `log2 s = (alpha-1/2) log2 r + c`, R², ≥4 sizes. [pcc:unverified]
- [ ] Bootstrap CI on alpha; median-of-repeats; per-size verification.
- [ ] Independent re-run by a second binary/build.
- [ ] `RESULTS.md` row per candidate including censored/wall outcomes.
- [ ] Win rule enforced in code: alpha < 0.5, ≥4 sizes, all verified, rerun.

## F. Infrastructure

- [x] Offline build from the local cargo cache.
- [x] CLI: `--curve`, `--selftest`, `--bench-adds`, `--rho-steps`.
- [ ] JSONL receipt schema shared with `prime-field-ic-lab`.
- [ ] `fit` command that reads receipts and writes the panel table.
- [ ] Tests: small-curve exhaustive DLP, `[n]G=O`, add associativity sample.
- [ ] `cargo test` + a 3-command smoke script in CI.

## Immediate order

1. Jacobian + batch inversion (makes 256/384/521 usable, not just correct).
2. Custom `--p … --n …` input and `p384`/`p521` presets.
3. DP-rho and BSGS baselines with CPU-time counters.
4. Import known-order curves, then run the pair-table and k-sum candidates.
5. Wire receipts into the existing fit and enforce the win rule.
