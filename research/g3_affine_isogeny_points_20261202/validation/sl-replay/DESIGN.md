# Design and seed note: independent S_L replay (frozen before the first full run)

Study `research/g3_affine_isogeny_points_20261202`, draft PR #6949, branch `claude/g3-sl-replay-179649394520234`.
Role: validator. Date: 2026-12-05. Standing of every number produced from this note: `[pcc:unverified]`.
Public toy parameters only (primes 53 to 97 and 17 to 47). No isogeny evaluation on points, no explicit quartic
model, no exponent or speed statement. This note is committed before any full run of the new crate; the base commit
at the time of freezing is recorded by `git log` of this file.

## 1. Requirement being validated

The previous validator (`validation/census-replay/REPORT.md` section 2.1) stopped because `S_L` was not defined by
the study documents it was allowed to read. The owner has now authorised, as the SPECIFICATION:

- `research/g3_affine_twist_20261121/fpeval.py`, `derive.py`, `run.py`, `formulas/`;
- `validation/CHI18_REPLAY.md` (of this study);
- the PLAN file: there is no `PLAN*` in `research/g3_affine_twist_20261121/`; the only `PLAN*` file in either study is
  `PLAN_NATIVE_CHI18.md` of this study. I take that as the intended file. It defines no formula beyond pointing at the
  four items above (ambiguity A1).

Not opened by this validator, for independence: `native/chi18/src`, `validation/chi18-replay/src`,
`validation/census-replay/src`. Not run: any of those binaries. Other files read as data or context only:
`data/census_main.jsonl`, `data/census_aa.jsonl`, `native/PROTOCOL_CHI18_CENSUS.md` (data layout, label sign),
`data/census_manifest.json`, `validation/census-replay/REPORT.md` (the blocker statement), and the earlier study's
`data/main.jsonl` (its own recorded run.py output, used only as a known-answer arm, section 6).

Task: write a new no-dependency Rust crate `validation/sl-replay/` that evaluates `S_L` from `(f, t, L)` as the
specification defines, and compare with the recorded `val` and `label` on every kernel of `census_main.jsonl`
(1000 rows, 2000 kernels) and `census_aa.jsonl` (100 rows, 200 kernels).

## 2. The definition of S_L implemented (from the specification, nothing else)

Input row: `p`, `f` (8 integers, low to high, monic, degree 7, irreducible over `F_p`), `t` in `[0, p)`, kernel index `L`.

1. `Kb = F_p[z]/(f)`, degree 7. Roots `r_i = z^(p^i)`, `i = 0..6` (`z` is the class of `x`).
2. Odd-to-even model (`run.py` lines 107-122): `u_i = (r_i - t)^(-1)` for `i = 0..6`, `u_7 = 0`.
3. Tower (`fpeval.py` class `Tower`): `K2 = Kb[s]/(s^2 - n)`, `n` the smallest quadratic non-residue of `F_p` (the A/A
   runs draw another non-residue); `K4 = K2[w]/(w^2 - m)`, `m` a random non-square of `K2`. `i4 = sqrt(-1)` in `K4`;
   `zeta8` a fourth root of `-1` in `K4` (primitive 8th root of unity). The value is claimed invariant under every
   free choice here; the A/A runs of section 5 vary them.
4. Kernels (`fpeval.py` `normset`, `lag_key`, `sigma_table`; `run.py` `stable_keys`, `main_arm`): the formula file's
   `report.L_subsets` define a Lagrangian class; the 8! permutations `sigma` are grouped by
   `lag_key(sigma(L_subsets))` (30 classes of 1344 expected). The Frobenius acts on the 8 labels as
   `perm = [1,2,3,4,5,6,0,7]`; the two classes whose key is fixed by `perm` are the stable kernels, ordered by
   `sorted(sorted(s) for s in key)` (Python list order). Kernel `L = 0, 1` is the first, second stable key.
5. `sigma` = the first permutation of the class in lexicographic order (`sigs[0]` of `itertools.permutations(range(8))`).
   Branch values `es[i] = u_{sigma[i]}`.
6. For each of the 28 pairs `(i, j)`, `i < j`, in lexicographic order (the file's `pairs`): `rho_ij` = a fourth root of
   `es[j] - es[i]` in `K4` (via two square roots, Tonelli-Shanks; the root is checked `rho^4 = d`).
7. `S_L = prod over the 18 entries of "formula" of ( sum over terms [k, v] of zeta8^k * prod_ij rho_ij^v_ij )`.
8. `val` = the integer `a` with `S_L = a` if `S_L` lies in `F_p`, else flagged "not in F_p". Degenerate iff `val = 0`.
9. Label (`CHI18_REPLAY.md` Result 2; sign naming from `native/PROTOCOL_CHI18_CENSUS.md`): `c = f(t) mod p`,
   `kappa_p = chi_p(-1)`, `s = kappa_p * chi_p(c) * chi_p(val)`; `s = +1` is "jac", `s = -1` is "twist", `val = 0` is
   "degenerate".

## 3. Ambiguities and the resolution chosen (all declared before running)

- A1. No `PLAN*` file exists in the earlier study; `PLAN_NATIVE_CHI18.md` of this study is used (contains no definition).
- A2. Mapping of kernel index `L` to a class: the census documentation does not state it. `run.py` (`for li, key in
  enumerate(stab)`, `stab` sorted as above) is the specification and is used. If the data disagree, section 7 tests the
  swap.
- A3. Direction of `sigma`: the docstring of `sigma_table` says "real label -> target label" while the code builds the key
  from `[sig[i] for i in s]` over the formula's subsets and later uses `es[i] = us[sig[i]]`. The code is followed.
- A4. `fpeval.eval_formula` multiplies an exponent only when it equals 1 or 2 and silently ignores any other value.
  The replay asserts every exponent is in `{0,1,2}` and every `k` in `0..8` (so nothing is ignored).
- A5. The label sign convention (+1 = Jacobian) is taken from `PROTOCOL_CHI18_CENSUS.md`, not from the listed
  specification. The primary comparison is on `val`, which does not depend on it; the label comparison is secondary.
- A6. `m`, the choice of fourth roots (multiplication by `i^a`), the power of `zeta8`, `n` and the choice of `sigma` inside
  its class are free in the specification; they are drawn from the seeded stream (section 4) and varied in the A/A runs.
- A7. Irreducibility of every recorded `f` is re-checked (no root in `F_p`, `x^(p^7) = x mod f`, degree 7 prime), because
  the specification builds the field from `f` without checking.

## 4. Seeds and streams (SplitMix64, explicit, frozen)

PRNG: SplitMix64 (state += 0x9E3779B97F4A7C15; z = (z ^ z>>30) * 0xBF58476D1CE4E5B9; z = (z ^ z>>27) *
0x94D049BB133111EB; z ^ z>>31). One stream per row, state0 = `seed ^ ((row_index + 1) * 0x9E3779B97F4A7C15)` (wrapping
u64), `row_index` the 0-based line number within its panel. The same row therefore gets the same stream whatever order
rows or kernels are processed in. Within a row, the stream is consumed in this order: (a) `m` (random element pairs
until a non-square), (b) for `n` random in A/A runs, before (a), (c) per kernel in `L` order: the 28 `i^a` draws,
(d) for sigma-random runs, the sigma index, before (c).

| run id | seed | zeta8 power | sigma in class | `n` | fourth-root phase `i^a` |
|:--|--:|--:|:--|:--|:--|
| R1 (primary) | 20261205 | 1 | first (lexicographic) | smallest non-residue | random |
| R1b (rerun of R1) | 20261205 | 1 | first | smallest | random |
| AA1 | 20261251 | 3 | last of the class | random non-residue | random |
| AA2 | 20261252 | 5 | random in the class | random non-residue | random |
| AA3 | 20261253 | 7 | random in the class | random non-residue | random |

Negative controls (section 6) use seed 20261261 and the R1 settings otherwise. The recorded `t` is used unchanged.

## 5. Panels and acceptance criteria (frozen)

Panels: P_MAIN `data/census_main.jsonl` (1000 rows, 2000 kernels); P_AA `data/census_aa.jsonl` (100 rows, 200 kernels);
P_OLD (known-answer arm, not part of the requested comparison) `research/g3_affine_twist_20261121/data/main.jsonl`
(1600 rows, 1680 recorded evaluations at p in {17,...,47}); its `L_subsets` field also tests the kernel ordering (A2).
Every run covers every row of every panel; there is no sampling.

Criteria, all evaluated on every kernel:

- C1 every recorded `f` passes A7; recorded `c` equals `f(t) mod p`.
- C2 `S_L` lies in `F_p` on every kernel.
- C3 replay `val` equals recorded `val` on every kernel of P_MAIN and P_AA (the requested comparison).
- C4 replay label (kappa = chi_p(-1)) equals recorded label on every kernel of P_MAIN and P_AA.
- C5 AA1, AA2, AA3 each satisfy C2 to C4 (they then agree with R1 value for value).
- C6 R1b output is byte-identical to R1 (sha256 of the per-kernel output file).
- C7 P_OLD: replay `val` equals recorded `val` on 1680/1680 and the ordering of the two stable keys equals the recorded
  `L_subsets` (A2).
- C8 self-tests pass (section 8).
- C9 each negative control produces at least one mismatch, and every control except NC-K mismatches on at least 90% of
  the kernels (a mismatch includes "not in F_p"); NC-K must mismatch on every non-degenerate kernel at p = 3 mod 4 and
  on no kernel at p = 1 mod 4.

Disposition: C1 to C9 all met means "S_L reproduced under the specification" (`validated` for the replay, with the
shared-specification caveat of section 9). A failure of C3 or C4 is reported verbatim and localised (section 7) before
any conclusion. A failure of C6, C8 or of the A/A agreement is an instrument failure of this replay, not a finding about
the census.

## 6. Negative controls (frozen before the run)

Each control re-runs the P_MAIN and P_AA kernels with one input perturbed and compares with the recorded `val`:

- NC-F1 `k -> k+1 (mod 8)` on factor 0, term 0.
- NC-F2 `k -> k+4 (mod 8)` (sign flip) on factor 0, term 0.
- NC-F3 delete the last term of factor 0.
- NC-F4 set the first non-zero exponent of factor 0, term 0 to 0.
- NC-S1 use the sigma of the other stable kernel (L swapped).
- NC-S2 use the sigma of a class that is not Frobenius-stable (the first non-stable key in sorted order).
- NC-S3 use a uniformly random permutation of the 8 labels.
- NC-U `t -> t + 1 (mod p)` in the odd-to-even model only (c and the label arithmetic unchanged).
- NC-f `f[0] -> f[0] + 1` repeated until `f` is irreducible, same `t`, same `L`.
- NC-K label with `kappa = +1` instead of `chi_p(-1)` (label level only, on the R1 values).

## 7. Localisation plan if C3 or C4 fails (order frozen)

(1) Tabulate mismatches by prime, by `L`, by recorded label, by row. (2) Test whether the replay value of the OTHER
kernel equals the recorded value (kernel index swap, A2). (3) Test sigma variants inside the class and the other class
(NC-S1 data). (4) Test model variants: `t` sign, inverse Frobenius order of the roots. (5) Evaluate the second frozen
formula `f_110111` on the same kernels. (6) Check whether P_OLD still matches (separates a replay defect from a
census-versus-specification difference). No mismatch is explained away before step (6) is read.

## 8. Self-tests (run before and recorded with every full run)

SHA-256 known-answer vectors (empty string, "abc", 448-bit and million-"a"); JSON parser round trips on the formula
file; `normset`/`lag_key` unit cases; 8! permutation count and 30 classes of 1344 for the formula; exactly 2 stable
classes; modular `pow`/`inv`/Legendre against brute force for small `p`; field axioms (associativity, distributivity,
inverse) on random elements of `Kb`, `K2`, `K4`; `a^(p^28) = a`, and `a^(p^14) != a`, `a^(p^7) != a` for a random
`a in K4` (the tower has degree 28); `i4^2 = -1`, `zeta8^4 = -1`; Tonelli-Shanks on known squares; `rho^4 = d` for
every root actually used (counted).

## 9. Shared-specification caveat (stated in advance)

This replay reads the same formula file, the same `u_i = 1/(z^{p^i} - t)` model, the same `sigma` rule, the same stable
kernel ordering and the same label rule as the producer's instrument. If any of these is wrong, a replay that matches
proves nothing about it. A match shows that an implementation written from the specification, sharing no code with the
producer's Rust, computes the same function on the recorded inputs. It does not validate the derivation of the formula
(`derive.py`), the `kappa_p` calibration, the criterion that the square class decides Jacobian versus twist, or that the
census labels are correct. The recorded labels have no ground truth above p = 47 in this replay.

## 10. Reproducibility and output policy

Commands (frozen): `cargo build --release`; `target/release/sl-replay selftest`; `target/release/sl-replay run <study_dir> <out_dir>`
(runs R1, R1b, AA1-AA3 and the controls); `sh run.sh`. Per-kernel output files (`out/*.jsonl`) are larger than 64 KiB
and are NOT committed (`.gitignore`); their sha256 are in `out/HASHES.txt` and the report. Committed outputs are small
text summaries only. Wall-clock times go to stderr, never into hashed output. The binary hashes its inputs with its own
SHA-256 (self-tested) and refuses to run if a pinned input hash differs. Toolchain: rustc 1.97.0, cargo 1.97.0.

Pinned inputs (sha256, computed with `sha256sum` before freezing):

```
3d250f60b7dae88fb957f5152f912cc04fe759cc63c020a8275479b02c4ac3b2  research/g3_affine_twist_20261121/fpeval.py
2de49d8827c85dadff3793a5888efa188449a3347148945dfe7d88ebaf445011  research/g3_affine_twist_20261121/derive.py
d4e855eb988e984b4f572b5cd7941a62072707fd6551765d06095cff36867db5  research/g3_affine_twist_20261121/run.py
548ddebb57813fc4f5ce589e9581a3e4cb3df669b60941f57246c73e0c4e0f62  research/g3_affine_twist_20261121/formulas/f_001000.json
e9d19b0a4489e2ff5fb11fed4c060f340304ebf526a43360963f5b5f81364e1a  research/g3_affine_twist_20261121/formulas/f_110111.json
3df1c091266d81721caf3cfb2107408c45c4bc7aa4074a1711775c2183556721  research/g3_affine_twist_20261121/data/main.jsonl
f729649f1e634a7b250b669d32e78f9144b54aacdd8588fd43f9f42ddd537860  research/g3_affine_isogeny_points_20261202/validation/CHI18_REPLAY.md
6724d34b6104fb0abe2ea362cdd6c7d05c4a0f8b5c586213584cf47c7e689584  research/g3_affine_isogeny_points_20261202/data/census_main.jsonl
020fe39f8374b1b657bb124fbaf2641edee59f97de2e5913805165517dffc343  research/g3_affine_isogeny_points_20261202/data/census_aa.jsonl
70934c8a9df4bf4f94a3e18c184ef72303a232e389fb5a42f3c9faa8e92b1ff9  research/g3_affine_isogeny_points_20261202/native/PROTOCOL_CHI18_CENSUS.md
79ea7f94fd9e28185d0362e3d8903c06ade8550c7a433afa9a7e0e40f419bdad  research/g3_affine_isogeny_points_20261202/PLAN_NATIVE_CHI18.md
```

The first five census and formula hashes equal `data/census_manifest.json` and `frozen.sha256` of the earlier study.
