# P1 native replay: genus-3 point counts at p = 47 [pcc:unverified]

Validator replay of prediction P1 of `research/g3_affine_isogeny_points_20261202`
(2026-12-02). Every number in this file is `[pcc:unverified]`; no pcc claim
was created. Toy, public, synthetic instance; pure point counting, no attack code.

## 1. What was checked

The P1 claim (dispatch; `research/g3_affine_isogeny_20261123/RESULTS.md` lines 80-86;
producer record `data/verify_p47.json`):

- `C : y^2 = f(x)`, `f = x^7 + 16x^6 + 38x^5 + 29x^4 + 5x^3 + 21x^2 + 20x + 33` over `F_47`,
  odd model with one point at infinity: `#C(F_{47^k}) = 41, 2267, 103469` for `k = 1, 2, 3`.
- `X : z^4 + 32 y z^3 + 21 y^2 z^2 + 10 y^3 z + 8 y^4 + 42 x z^3 + 24 x y z^2 + 22 x y^2 z
  + 25 x y^3 + 6 x^2 z^2 + 14 x^2 y z + 5 x^2 y^2 + 31 x^3 z + 41 x^3 y + 42 x^4 = 0`,
  a smooth plane quartic: `#X(F_{47^k}) = 41, 2267, 103469` (projective points).
- Frobenius data from `N_1, N_2, N_3`: L-key `(-e1, e2, -e3) = (-7, 53, -375)`;
  `#J(F_47) = 90523`, prime; the same for `Jac(X)`, so `P_X = P_J`.

Frozen artifact set. The validated commit is `84f87b88d1680fcdd802cb4e92a515f1dacd43b8`
(HEAD and clean tree at dispatch). The binary read all three input artifacts from the
git object store at that commit (`git show <sha>:<path>`), not from the worktree:

| artifact | SHA-256 (at `84f87b8`) | worktree copy identical at run |
|---|---|---|
| `research/g3_affine_isogeny_points_20261202/data/verify_p47.json` | `b6f00b709b8a4536f48bad76487e15f42d1098f87be2cbc36f8c7f338cc7bcd7` | yes |
| `research/g3_affine_isogeny_points_20261202/reports/run_p47.log` | `6c964d20415d979fadc7c324f0adad8c6e482dfc2f766e44a72f1bb090553727` | yes |
| `research/g3_affine_isogeny_20261123/RESULTS.md` | `5a3cdb78641279a9c2f1d792b8a78a3fe2d9011b0757faeddabc1e50df745ed2` | yes |

The binary computed these hashes with its own SHA-256, checked against the `abc`
test vector, and they agree with `sha256sum` and with `git show 84f87b8:<path> | sha256sum`.

The binary parses `f` and `X` from the published RESULTS.md text and asserts
that they equal the dispatch transcription (both true). It also asserts that the
producer's `lab.f` equals them (true).

## 2. Method, and how it differs from the producer's

I did not read the producer's `src/*.py`. Their file names appeared only in a
directory listing. The producer's method below is as the dispatch describes it.

| step | producer (per dispatch) | this replay |
|---|---|---|
| `F_{47^k}` | lexicographically first monic irreducible with nonzero constant term; polynomial-basis arithmetic | lexicographically **last** monic irreducible (`(c_{k-1},...,c_0)` as base-47 digits, largest first): `k=2: t^2+46t+46`, `k=3: t^3+46t^2+46t+44`, `k=4: t^4+46t^3+46t^2+46t+38`; every element held as its discrete log to a primitive element (`k=1: 5`, `k=2: t+3`, `k=3: t+2`, `k=4: t`), Zech-logarithm arithmetic. The exp table is checked to be a bijection onto `F_q^*`, which also proves the modulus irreducible. 20000 SplitMix64-sampled triples (seed `20261202+k`) check Zech add/mul/neg/inv/distributivity against polynomial-basis arithmetic. |
| `#C`, method A | Euler criterion | square-count table `sq[v] = #{y : y^2 = v}` built by squaring every `y`; `N = 1 + sum_x sq[f(x)]` |
| `#C`, method B | (none) | parity of `log_g f(x)` (nonzero `v` is a square iff its log is even); `f(x)` evaluated by packed-digit (SWAR) sums of exp-table terms, **no Zech table** |
| `#X`, method A | for each `x`, distinct roots in `y` of `G(x,y,1)` via `deg gcd(G, y^q - y)`, plus points on `z = 0` | projection from `[1:0:0]` (off `X`, since `G(1,0,0) = 42`): for each `[y0:z0]` in `P^1(F_q)`, distinct roots in `x` of `h = G(x,y0,z0)` via `deg gcd(h, x^q - x)`. Fibres are over `y`, not `x`, and the line `z = 0` is the fibre `[1:0]` |
| `#X`, method B | (none) | exhaustive enumeration of every affine `(x, y)` (outer `x`, inner `y`) with packed-digit sums, **no Zech table**, plus `[1:y:0]` for every `y` and `[0:1:0]`. `O(q^2)`, about `1.08e10` evaluations at `k = 3` |
| Frobenius | Newton from `N_1..N_3` | the same formulas, exact `i128`, with divisibility checks, plus extra exact checks (section 4) |

Methods A and B decompose `P^2` differently: A uses `{[x:y0:1]} ∪ {[x:1:0]} ∪ {[1:0:0]}`,
B uses `{(x,y,1)} ∪ {[1:y:0]} ∪ {[0:1:0]}`. A mistake at infinity would show up as a disagreement between them.

## 3. Commands

```
cd /home/user/crypto/research/g3_affine_isogeny_points_20261202/validation/p1-native-replay
cargo clean
cargo build --release
./target/release/p1-native-replay --repo /home/user/crypto \
    --commit 84f87b88d1680fcdd802cb4e92a515f1dacd43b8 \
    --out /home/user/crypto/research/g3_affine_isogeny_points_20261202/validation/p1_replay.json
```

Full stdout of the build and run, with `time`: `validation/p1_replay_build.log`,
`validation/p1_replay_run.log`. From the repository root the same run is
`cargo build --release --manifest-path research/g3_affine_isogeny_points_20261202/validation/p1-native-replay/Cargo.toml`
followed by `.../target/release/p1-native-replay --repo . --commit 84f87b88d1680fcdd802cb4e92a515f1dacd43b8 --out <path>`.
The binary wrote `validation/p1_replay.json`; I did not edit it by hand.

## 4. Results

Point counts. Methods A and B were computed independently in the same run.
"Producer" means `computed.*_counts` and `lab.X_counts` in `verify_p47.json`.

| k | q | #C (A) | #C (B) | #X (A) | #X (B) | claimed | producer C | producer X computed / lab |
|---|---|---|---|---|---|---|---|---|
| 1 | 47 | 41 | 41 | 41 | 41 | 41 | 41 | 41 / 41 |
| 2 | 2209 | 2267 | 2267 | 2267 | 2267 | 2267 | 2267 | 2267 / 2267 |
| 3 | 103823 | 103469 | 103469 | 103469 | 103469 | 103469 | 103469 | 103469 / 103469 |
| 4 (supplementary) | 4879681 | 4881515 | 4881515 | 4881515 | not run (`O(q^2)`) | none; predicted from L: 4881515 | none | none |

For `k = 1..3`, every point of `X(F_{47^k})` is affine (`z = 0` contributes 0 in both
methods). At `k = 4`, method A finds 4881511 affine points plus 4 on `z = 0`.

Frobenius data (identical for C and X; `s_k = p^k + 1 - N_k`):

| quantity | C | X | claim |
|---|---|---|---|
| `s_1, s_2, s_3` | 7, -57, 355 | 7, -57, 355 | none |
| `e1, e2, e3` (Newton, exact division by 2 and 3) | 7, 53, 375 | 7, 53, 375 | none |
| L-key `(-e1, e2, -e3)` | (-7, 53, -375) | (-7, 53, -375) | (-7, 53, -375) |
| `det(T - Frob)`, `T^0..T^6` | [103823, -15463, 2491, -375, 53, -7, 1] | same | lab `P_J` = same list |
| `#J = P(1) = 1 - e1 + e2 - e3 + p e2 - p^2 e1 + p^3` | 90523 | 90523 | 90523 |
| 90523 prime (trial division to `sqrt`) | yes | yes | prime |
| Weil `s_1^2 <= 36 p` (i.e. `|s_1| <= 6 sqrt 47`) | 49 <= 1692 | 49 <= 1692 | none |
| Weil `s_k^2 <= 36 p^k`, `k = 2, 3` | 3249 <= 79524; 126025 <= 3737628 | same | none |
| all Frobenius eigenvalues have absolute value `sqrt p` (exact) | yes | yes | none |
| `N_4` predicted (`s_4 = e1 s3 - e2 s2 + e3 s1 - 4 p e2 = -1833`) vs counted | 4881515 = 4881515 | 4881515 = 4881515 | none |

Notes:
- The eigenvalue check is exact. With `h(u) = u^3 - 7u^2 - 88u + 283` and `P(T) = T^3 h(T + p/T)`,
  the discriminant is `4469121 >= 0`, so all roots `u_i` are real. `k(v + 4p)` with
  `k(w) = -h(sqrt w) h(-sqrt w)` has coefficients `[1, 339, 33138, 812911]`, all `>= 0`, so every `u_i^2 <= 4p`.
- Independently of the binary, coreutils `factor 90523` gives `90523: 90523` (prime).
- `P_X = P_J`: the replay's characteristic polynomials of C and X are equal, and equal
  to the published `P_J` listed `T^0..T^6`. By Tate's theorem [lit], equal L-polynomials
  imply that `J(C)` and `Jac(X)` are `F_47`-isogenous. The replay does **not** construct the
  isogeny or check that its kernel is the affine `(2,2,2)` subgroup `K` (that is P2's subject).

Premises:
- C: `f` is monic of odd degree 7 and squarefree over `F_47` (`gcd(f, f') = 1`), so the odd model is smooth with one point at infinity.
- X smooth. Every singular point of a plane quartic over `F_p` is `F_{p^k}`-rational for some `k <= 4`:
  an absolutely irreducible quartic has at most 3 singular points; in the reducible cases, Frobenius orbits on component
  intersections have size at most 4; a non-reduced quartic has singular `F_p`- or `F_{p^2}`-points. On the fibre
  `[x : y0 : z0]` of the projection from `[1:0:0]`, `G_x = h'(x)`, so a singular point is an `F_q`-root of
  `gcd(h, h')`. At each such root the replay evaluates `G, G_x, G_y, G_z`.

  | k | fibres with `deg gcd(h,h') >= 1` | candidate roots | singular points |
  |---|---|---|---|
  | 1 | 1 | 1 | 0 |
  | 2 | 3 | 3 | 0 |
  | 3 | 1 | 1 | 0 |
  | 4 | 3 | 3 | 0 |

  Positive control: X with the `z^4, x z^3, y z^3` coefficients set to 0, which is singular at `[0:0:1]`. The search finds exactly 1 singular
  point at each of `k = 1, 2, 3`, so it can fail. Conclusion: X is smooth.

## 5. Negative controls

Each control reruns the same counters on one perturbed coefficient.

| control | perturbation | k=1 (A/B) | k=2 (A/B) | k=3 (A/B) | changed vs original | formal L-key; formal `#J` |
|---|---|---|---|---|---|---|
| C' | `f` constant 33 -> 34 (still squarefree) | 36/36 | 2222/2222 | 103254/103254 | all three k | (-12, 78, -550); 80498 = 2·11·3659 |
| X' | `y^4` coefficient 8 -> 9 | 51/51 | 2237/2237 | 102780/102780 | all three k | (3, 18, -303); 111015 = 3²·5·2467 |

Both counters respond to a single-coefficient change at every `k`, and methods A and B
still agree on the perturbed inputs. The formal Frobenius data of the controls are
reported only to show that their `#J` differ. The replay does not check whether X' is smooth.

## 6. Comparison with the producer record, and findings

Every key below is read with strict access (a missing key aborts the run). Each matches the replay:
`p`, `lab.f`, `lab.J_order`, `lab.P_J`, `lab.X_counts.N1..N3`, `computed.C_counts.1..3`,
`computed.X_counts.1..3`, `computed.charpoly.{s,e,order,Lpoly}`,
`computed.X_charpoly.{s,e,order,Lpoly}`, `computed.J_order`, `computed.J_order_prime`.
The producer's `e = [7, 53, 375]` uses the same sign convention as here, and its `Lpoly` is
`L(T) = T^6 P(1/T)` listed `T^0..T^6`, which equals the replay's.

Findings:

- **F1 (provenance; values unaffected).** The committed run log and the committed JSON disagree on one
  check. The `CHECKS:` line of `reports/run_p47.log` has `"Lpoly_matches_P_J": false`, while `checks` in
  `data/verify_p47.json` has `"Lpoly_matches_P_J": true` and a `_Lpoly_note`. Both record the same wall time (285.63 s).
  So the JSON's `checks` block is not the direct output of the logged run: either it was edited after the run or the
  log is stale. The underlying values are right. The lab `P_J` listed `T^0..T^6` equals
  `det(T - Frob)` exactly, and the producer's `Lpoly` is the reverse listing, which PROTOCOL G1 allows.
  The record should either be regenerated so that log and JSON come from one run, or carry an ERRATA note.
  The validator does not edit it.
- **F2 (moving worktree).** HEAD moved during validation, from `84f87b8` to `57a7f09757db9318b66045d7fe0df0c7d4871d4a`
  (another session, 17:41:30Z). That commit added `REPORT.md`, `REPORT.typ` and `figures/`, and edited `README.md`.
  It did not touch the three artifacts above. The replay read them from git objects at `84f87b8`, and the worktree copies
  were byte-identical at run time. The post-dispatch files are outside this validation.
- **F3 (instrument language).** The producer's P1 instrument is pure Python (`src/*.py`); AGENTS.md
  "Implementation language: no Python" forbids that for verifiers. This crate is a native replay of P1 only.
- No count, L-key, order or primality mismatch was found.

Not applicable: certificate discipline (no discrete-log solve, relation or closure is claimed);
§5a band and the one-table/ratio contract (P1 is a correctness claim with no cost or speed comparison); m=83 / ECC2K-130 rules.

## 7. Build, run, environment

- Toolchain: `rustc 1.97.0 (2d8144b78 2026-07-07)` (commit-hash `2d8144b7880597b6e6d3dfd63a9a9efae3f533d3`, LLVM 22.1.6, host `x86_64-unknown-linux-gnu`); `cargo 1.97.0 (c980f4866 2026-06-30)`.
- Host: Intel(R) Xeon(R) Processor @ 2.10GHz, 4 threads used.
- Clean release build: 5.47 s wall (5.41 s cargo-reported). No dependencies (`Cargo.lock` lists only this package).
- Run: 49.76 s wall (`time`: real 49.758 s, user 183.0 s); binary-internal total 49.755 s, exit 0.
  Largest phases: k=3 X method B 13.41 s; k=3 controls 13.37 s (mostly X' method B); k=4 X method A 17.68 s;
  k=4 C method A 1.57 s; k=4 field build 1.15 s; k=4 singular search 1.13 s; everything at k <= 3 except method B is under 0.13 s each.
  These timings are not comparable with the producer's 285.63 s: the work is different (two methods, `k = 4`, controls).
- Run log: 50 PASS, 0 FAIL.

## 8. Hashes (SHA-256)

| file | SHA-256 |
|---|---|
| `validation/p1-native-replay/src/main.rs` | `7f0e2d46177a31db3fedd2076e2992b9586d077169768958cdd586fba208e50c` (embedded at compile time = on disk at run) |
| `validation/p1-native-replay/Cargo.toml` | `fde0675c6680545df94aa868249d7808c017955334226098156f094fadb42588` |
| `validation/p1-native-replay/Cargo.lock` | `399e6af57c9c698c20e4e44171087e4f7247067368b34d7b521b76ceb1a5798b` |
| `validation/p1-native-replay/.gitignore` | `b53ee26e6ff1da219b0563333a76d2c9ec19eec713d6ee54e11a1edacb0e9f3d` |
| `target/release/p1-native-replay` (gitignored build product) | `6847576a559c5344876f0078bff3f8c83f9f6dfb5d676e1cd2d8c7a870ace69e` |
| `validation/p1_replay.json` | `619547db8e4fc5963ef013be3f1a4b066c52ae54809d61b0f44bfaaabe71e16c` |
| `validation/p1_replay_run.log` | `badb6c75bb72a415a880c88289e7f1695d3bf427aceec72045b040bb54e0696f` |
| `validation/p1_replay_build.log` | `b3e1b594c6bd0c5a6e800f33f9adfeb4d5c543e33883dc3648fb5aa670fd8992` |
| producer `data/verify_p47.json` (compared against) | `b6f00b709b8a4536f48bad76487e15f42d1098f87be2cbc36f8c7f338cc7bcd7` |

Superseded run: an earlier source version without the singular-point search (`main.rs`
`93f4d9428e2fc1fcb3a260d80014475ae7b4a4d2299de0a4750ed6d0a9897693`, binary
`b3611ce3ef6e6a704fc693c1ba0483987dadf2ff2baf70e64d1d5a49be918da7`, reproduced bit-for-bit by a clean
rebuild) gave the same counts and verdict (48 PASS, 0 FAIL, 51.14 s). The final run above overwrote
its `p1_replay.json` in this directory.

## 9. Requirement status

| requirement | status | evidence |
|---|---|---|
| Independence: producer `src/*.py` not read or reused | done | section 2; `p1_replay.json` `binding.producer_src_read` |
| Rust, standalone crate, no external dependencies, `.gitignore` with `target/` | done | `validation/p1-native-replay/` |
| Method differs from the producer's (modulus, C route, X route) | done | section 2 |
| Exact integer arithmetic; `cargo build --release`; wall time recorded | done | sections 3, 7; logs |
| `#C`, `#X` for k = 1..3 match the claim | done | section 4; `p1_replay.json` `C`, `X`, `checks` |
| L-key, `#J` for both curves, primality, Weil bound, integral charpoly | done | section 4 |
| Negative controls change the counts | done | section 5; `negative_controls` |
| `p1_replay.json` written by the binary | done | `validation/p1_replay.json` |
| No commit, push or edit of existing files | done | `git status --porcelain` shows only `?? research/g3_affine_isogeny_points_20261202/validation/` |

## Verdict

**REPRODUCED** [pcc:unverified]. At the frozen commit `84f87b8`, two independent counting methods give
`#C(F_{47^k}) = #X(F_{47^k}) = 41, 2267, 103469` for `k = 1, 2, 3`. From these, L-key `(-7, 53, -375)`;
`#J(F_47) = #Jac(X)(F_47) = 90523`, prime; `P_X = P_J` equal to the published list. X is smooth.
The counts and orders match the claim and the producer record. The one provenance finding (F1) does not change any value.
Validator disposition: `validated` for the P1 numbers. Out of scope: the isogeny `J(C) -> Jac(X)` itself and its kernel (P2).
