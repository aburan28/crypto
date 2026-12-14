# EXP-AMO-L2 toy exactness run: results

**Status:** `[pcc:unverified]`. Toy exactness only. No PCC claim, leaderboard
entry, exponent, sub-rho or security claim, and no timing or speed claim.

**Method note:** this is an **enumeration-based exact representation-membership
parity run**. It is NOT the F4 solver and NOT a cost comparison to
Split4/Expanded4.

## 1. What was run

Crate `/Volumes/SSD990-2/amadori-runs/L2` (dependency-free Rust, `src/main.rs`,
`src/arith.rs`, `src/l2.rs`). Raw record: `out/l2_raw.json` (400 KB).
Commands: `commands.sh`. Pre-run hashes: `out/SHA256SUMS_pre_run.txt`.
Stdout: `out/final_run_stdout.txt`. Raw JSON sha256:
`9d415f8627ad967216d21ad512af8abe5cb6725c7aaff5ba7f07150cfaed195d`.
Two independent runs of the final binary gave byte-identical JSON.

Test status: `cargo test --release` gives 5/5 pass. The release build has 0 warnings.

## 2. Fixtures (validated before use)

| Fixture | p | r | counted #E(F_p) | dlog of Q (base G) | matches public log | pass |
|:--|--:|--:|--:|--:|:--|:--|
| T101 | 101 | 107 | 107 | 37 | yes | yes |
| T211 | 211 | 227 | 227 | 73 | yes | yes |
| T1009 | 1009 | 1013 | 1013 | 701 (exhaustive search; no public log) | n/a | yes |

Each fixture checks: p and r prime; discriminant nonzero; G and Q on the curve;
counted order = r; rG = O; Q = [d]G.

## 3. Base sampling (per fixture x seed)

- Master seed: SHA-256 of `isogeny-labs/crypto/prime-field-amadori-leads/2026-12-14/v1`
  equals `master_seed_hex` in SEED_MANIFEST.json (checked at run start).
- Child stream: SHA-256 over domain, 0x00, master, fixture, replicate u8,
  phase `base-selection`, logical index 0 (u32 BE). The first 8 bytes seed SplitMix64.
- Draw u, v uniform below r with the manifest rejection rule. Reject pair
  duplicates, infinity, and duplicate x. Partition the 16 accepted points in draw order into 4 parts of 4.

| Cell | Seed | Derived seed (u64) | Pair dup | Infinity | x-dup | Rejected u64 draws |
|:--|:--|--:|--:|--:|--:|--:|
| T101 | 0 | 13089462025665241738 | 0 | 0 | 2 | 0 |
| T101 | 1 | 12177538825415724738 | 0 | 0 | 3 | 0 |
| T101 | 2 | 7542329708342055106 | 0 | 0 | 2 | 0 |
| T211 | 0 | 13458956902049231032 | 0 | 1 | 1 | 0 |
| T211 | 1 | 15616499985569955937 | 0 | 0 | 4 | 0 |
| T211 | 2 | 6732071619145616786 | 0 | 0 | 2 | 0 |
| T1009 | 0 | 10797802897349777543 | 0 | 0 | 0 | 0 |
| T1009 | 1 | 11116606023297032063 | 0 | 0 | 0 | 0 |
| T1009 | 2 | 3436777525570719900 | 0 | 0 | 0 | 0 |

## 4. Parity: oracle vs L2 over all V (1820 subsets) and cross-part (256)

The oracle is affine group addition over all C(16,4)=1820 subsets and the
8 sign patterns with eps_0=+1. Each zero-sum record checks `[d]G=Q` when
informative. L2 is the chart membership arm. Its counts are exact:
alpha candidates = 1820 x (p-1). Each accepted alpha is replayed as
`[A]G+[B]Q=O` on the label sums.

| Cell | Seed | Oracle zero-sum subsets | Oracle canonical patterns | Informative | B0 trivial | Cross-part zero-sum subsets | L2 accepted alpha | L2 alpha candidates | Omitted | Extra | Cross mismatch | Replay pass |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| T101 | 0 | 141 | 141 | 140 | 1 | 16 | 282 | 182000 | 0 | 0 | 0 | 282/282 |
| T101 | 1 | 159 | 159 | 158 | 1 | 19 | 318 | 182000 | 0 | 0 | 0 | 318/318 |
| T101 | 2 | 146 | 146 | 144 | 2 | 18 | 292 | 182000 | 0 | 0 | 0 | 292/292 |
| T211 | 0 | 62 | 62 | 62 | 0 | 6 | 124 | 382200 | 0 | 0 | 0 | 124/124 |
| T211 | 1 | 57 | 57 | 57 | 0 | 6 | 114 | 382200 | 0 | 0 | 0 | 114/114 |
| T211 | 2 | 62 | 62 | 62 | 0 | 5 | 124 | 382200 | 0 | 0 | 0 | 124/124 |
| T1009 | 0 | 24 | 24 | 24 | 0 | 4 | 48 | 1834560 | 0 | 0 | 0 | 48/48 |
| T1009 | 1 | 11 | 11 | 11 | 0 | 2 | 22 | 1834560 | 0 | 0 | 0 | 22/22 |
| T1009 | 2 | 13 | 13 | 13 | 0 | 2 | 26 | 1834560 | 0 | 0 | 0 | 26/26 |

Per-cell checks, all passing in all 9 cells:

- L2 accepted alpha count = 2 x oracle canonical pattern count, the expected
  identity from the +-q pair per sign vector.
- No inconsistent sign. No ambiguous accept in V, since no point has y=0.
- Every informative oracle and L2 recovery gives `[d]G=Q`.
- Informative recovery matches the public log for T101 and T211.
- Label/sign control passes in all 9 cells. Reversed point order and global
  negation both leave the zero-sum set unchanged.

Parity outcome: **PASS on all 9 cells**. Zero omitted and zero extra zero-sum
coordinate sets, including the cross-part subsets. Every accepted tuple replays.

## 5. Boundary classification (counted separately, never dropped)

| Class | Count in V (all cells) | Handling |
|:--|:--|:--|
| alpha=0 degree-drop chart | 1820 per T101/T211/T1009 cell, i.e. one per subset | Structural: N_f has X^3 coefficient -1 and X^4 coefficient 0, so no monic quartic matches. The explicit (s,t) enumeration was run for T101 and T211 (p^2 <= 50000) with 0 accepts. T1009 was structural only. |
| B=0 trivial label relation | T101 1,1,2; T211 0,0,0; T1009 0,0,0 (oracle). L2 also accepted these, each with A=B=0 | Zero-sum, but uninformative. Not counted as recovery. |
| Vertical pair / repeated root (duplicate x) | 0 in V (duplicate x is rejected at sampling) | Only in control C3. |
| Ordinate-zero / 2-torsion | 0 in V (prime-order fixtures have no 2-torsion) | Only in control C5. |

Degree-2 vertical support: the protocol phrase was ambiguous. I read it as
"vertical-pair boundary". Its only occurrence is control C3, handled below.

## 6. Controls (pre-declared expectations)

| Control | Expectation | Result |
|:--|:--|:--|
| C1 planted informative zero-sum on T101 (R4 = -(R1+R2+R3), v4=1) | all-plus zero-sum present, informative, recovered d = 37 | PASS. oracle {0}, L2 {0}, replay pass, d=37 |
| C2 non-zero-sum subset (labels (1,1),(2,3),(4,7),(8,15)) | no zero-sum in oracle or L2 | PASS. both empty |
| C3 duplicate abscissa, two-pair {P,-P,R,-R} | oracle masks {0, 0b1100}, both B=0 | PASS on oracle. **L2 found 0 accepted charts**, so the L2 set is empty against oracle {0,12}. Classified as a repeated-root boundary, not a distinct-x parity case. See finding F1. |
| C4 B=0 trivial relation, labels (1,2,3,-6) on H=G+Q | all-plus zero-sum with (A,B)=(0,0), found by oracle and L2 | PASS. oracle {0}, L2 {0}, replay pass |
| C5 2-torsion T=(0,0) on y^2=x^3+x over F_101, tuple {T,P,Q,R} | oracle canonical set equals L2 canonical set, with ambiguous accepts > 0 | PASS. oracle {0,14}, L2 {0,14}, 2 ambiguous accepts |
| C6 non-zero-sum 4-tuple on the 2-torsion curve | L2 accepts nothing | PASS |

Controls-run JSON records every planted tuple, label, sign, A, B, and recovered d.

## 7. Operation counters (deterministic; whole run)

Totals over the run: field_add 28,967,030; field_mul-or-sq 68,721,060;
field_inv 1,243,694; group_add 1,600,932; group_double 54,488;
SHA-256 calls 17; SplitMix64 draws 318; rejected u64 draws 0. Per-cell and
per-arm counters are in `out/l2_raw.json` under `cells[].counters`.

Note: squarings are counted as multiplications (`field_mul_or_sq`). The
inverse table is charged in setup as `p-1` inversions. Table lookups are not
charged.

No timing, wall, CPU, or peak-memory measurement was taken. Those fields are null.

## 8. Findings

- **F1 (boundary, not a V failure):** for the duplicate-abscissa two-pair
  tuple (control C3), L2 accepts nothing, but the affine oracle finds two
  zero-sum patterns with B=0. The y-q chart cannot represent a vertical pair,
  which is expected. This is a silent-omission risk, so it is now reported
  explicitly. The base sampler rejects duplicate x, so it does not affect V.
  Any use of L2 on sets with duplicate abscissas needs a separate vertical-chart handler.
- **F2:** in the three toy cells, L2 and the oracle agree exactly, including
  cross-part. This is consistent with the membership equivalence: a zero-sum
  sign vector with distinct abscissas corresponds one-to-one to a quadratic q
  with N_f proportional to P_S.

## 9. Deviations and limits

1. **Split4 and Expanded4 arms were not run.** The existing native arms are
   in the crypto repo and I was not allowed to edit it. The required
   comparison in this task was L2 vs the affine oracle over V and cross-part,
   which was done. No cost ratio is reported, by design.
2. **Solver is enumeration, not F4.** L2 is an exhaustive alpha enumeration
   over F_p^* with exact checks of the four coefficient equations. It is not the
   F4 solver and makes no cost claim.
3. **Replay is not a separate arithmetic library.** It uses label-sum scalar
   multiplications `[A]G+[B]Q`. The protocol's `aps_single_relation::replay`
   was not reused (no repo edits).
4. **SHA-256 and SplitMix64 are implemented in this crate.** The master seed
   check and the reference test vectors are verified. The domain string is
   read from SEED_MANIFEST `domain_namespace`. I used the first 8 bytes of the
   digest as the SplitMix64 initial state, as the manifest specifies.
5. **alpha=0 enumeration limited** to T101 and T211 by cost. T1009 alpha=0 is
   structural only, which is an exact argument.
6. **T1009 log 701** is from exhaustive search. No public log exists for it. It
   is used only for recovery checks, not for sampling.
7. **Commit state:** crypto repo HEAD `d1d8ae68352b9c6e72c93120d58962bb1a840263`.
   Its working tree has other sessions' uncommitted changes. This run did not
   touch the repo. The crate and outputs are outside the repo.
8. Nothing is committed or pushed from this run, per the subagent instruction.
   Under the owner's PR rule the research output should eventually land in a
   PR; that step is not done here.
9. All numbers and predictions are `[pcc:unverified]`. No threshold, cost, or
   exponent claim follows from these toy cells.

## 10. Source and file hashes

Source and protocol hashes (pre-run) are in `out/SHA256SUMS_pre_run.txt`:

- `src/main.rs` `a6174e813106fcdff501c705f49a627c52e7ffe06e4a1284983d59175c1a43c0`
- `src/arith.rs` `44fed89a131ae10942dd69a1ab1317e831aaf2c1c659ca5e3d5c04c8a8e98f6d`
- `src/l2.rs` `59a905d7dcdae9c783156840fc95e60eb02623cc8abf0eafc9b8ceb80fdda23c`
- `Cargo.toml` `e8a8824b86fbc057ca3de9baa27d5690d61b36a7980fcf70d1f813663c9fea67`
- `EXP-AMO-L2-PROTOCOL.md` `4ea5d4b7a07a95c8846483193c78c2af7e826faa7ae854adebe421a688ca8ab3`
- `EXPERIMENTS.md` `06cc48c70d64999b9c46e0182fe09aaffe67df470f8de33234d16ad91532e484`
- `SEED_MANIFEST.json` `284a18478ac8442abafa66dc0b09264fed612a21e5df12d860ca6ecfa1fba73e`

The raw JSON also records these hashes from inside the binary. The binary
embeds the three sources with `include_str!`, so the raw `source_sha256`
matches the crate on disk.
