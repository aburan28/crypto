# Independent replay of the chi_18 evaluator S_L (gate G3)

Standing: every number in this file is `[pcc:unverified]`. One validator session, one host (4 cores), no
pcc claim filed. Toy size (p in {17,...,47}), public data, pure finite-field arithmetic, a classification
statistic. No attack code.

## Verdict

**REPRODUCED** `[pcc:unverified]`.

For all 1680 recorded evaluations of `data/main.jsonl` (1600 rows, p in {17,19,29,31,37,41,43,47}) my own native
program computes a value of `S_L` that lies in `F_p` and equals the recorded `val`: 1680 equal, 0 mismatches,
0 values outside `F_p`. The labels `s = chi_p(-1) * chi_p(c) * chi_p(val)` over the first evaluation of each row
give **803 Jacobian / 753 twist / 44 degenerate**, equal to `summary.json`, to the `RESULTS.md` main-arm table
(every prime and the total) and to the dispatch. The negative controls fail as they must and the A/A runs
are identical.

## Binding (what was validated, from what)

| item | value |
|---|---|
| repo | `/home/user/crypto`, branch `aburan28/zen-curie-krcrbw` |
| HEAD when the dispatch was read | `e9f796b388190d0d76470810b265761063ad25d0` |
| HEAD when the final run executed | `6c83e68a4c545bd82473cf6da49f4ec1b7c700b2` (see note 1) |
| last commit touching `research/g3_affine_twist_20261121/` | `d33939479cfdcb81ba111bb2add61456ff99d806` (PR #6694 merge), the same at both HEADs |
| `git diff e9f796b..6c83e68 -- research/g3_affine_twist_20261121` | empty |
| `git status --porcelain -- research/g3_affine_twist_20261121` | empty (clean), at start and at the final run |
| input files tracked | `data/main.jsonl`, `formulas/f_001000.json`, `formulas/f_110111.json` are in `git ls-files` |
| rustc / cargo | `rustc 1.97.0 (2d8144b78 2026-07-07)`, `cargo 1.97.0 (c980f4866 2026-06-30)` |
| source of the replay | `validation/chi18-replay/src/main.rs`, 2,142 lines, no dependencies |
| `src/main.rs` sha256 | `c53e0b49287180da2ded18bfb3b4e8e22c13413954f0ba295c61e5bc7cd695d7` (the binary hashes its own source via `include_bytes!` and writes the same value into the JSON) |
| release binary sha256 | `9e7f9731b2dc7712a35b8d5dc57de92da225a28138d17db7d8cebcb71bb06ac0` (the final source was built once, after `cargo clean`; an earlier version of the source built before and after `cargo clean` gave one and the same binary hash, `60b0d268a000a8697abe0c446e48bed45e642c8e54b00e0fa6e8d980463df744`, so builds on this host are reproducible) |
| `Cargo.toml` / `Cargo.lock` sha256 | `0980793556c0b9465746cdf84e496b6843579fafc14f849533d9d138dff42080` / `80bc5d80fa9b2e3b5e3549955771b1d647d1555be32f0fe1cb4627aa7819a56f` |

Input files read (sha256 computed by my binary with my own SHA-256, self-tested on two known vectors, and
re-computed with `sha256sum`; both agree):

| file (under `research/g3_affine_twist_20261121/`) | sha256 | pinned in |
|---|---|---|
| `data/main.jsonl` | `3df1c091266d81721caf3cfb2107408c45c4bc7aa4074a1711775c2183556721` | `data.sha256`, matches |
| `data/summary.json` | `75a304eab801e5869115a9f6ea6b427609c30a32ab61d913b255578353b5ed9c` | `data.sha256`, matches |
| `formulas/f_001000.json` | `548ddebb57813fc4f5ce589e9581a3e4cb3df669b60941f57246c73e0c4e0f62` | `frozen.sha256`, matches |
| `formulas/f_110111.json` | `e9d19b0a4489e2ff5fb11fed4c060f340304ebf526a43360963f5b5f81364e1a` | `frozen.sha256`, matches |
| `fpeval.py` | `3d250f60b7dae88fb957f5152f912cc04fe759cc63c020a8275479b02c4ac3b2` | `frozen.sha256`, matches |
| `run.py` | `d4e855eb988e984b4f572b5cd7941a62072707fd6551765d06095cff36867db5` | `frozen.sha256`, matches |
| `derive.py` | `2de49d8827c85dadff3793a5888efa188449a3347148945dfe7d88ebaf445011` | `frozen.sha256`, matches |
| `RESULTS.md` | `f6b06926bca5265641f1c49c7b31c4c76d4e03987f6f0c8fafd1f7f572749a5d` | not pinned by either file |
| `data.sha256` | `c09537499200660a24b264598c2b4cce025ef18023fe71ca935a57b3b8cefabc` | (pin file) |
| `frozen.sha256` | `35271a6880d4e1d069c3413c0f32e43a8c10292e30df069517ccfe218ecfb581` | (pin file) |

Note 1. The worktree is shared. During this session another agent committed `6c83e68` ("g3: replay crate WIP
snapshot"), which contains an earlier snapshot of my `.gitignore`, `Cargo.toml` and `src/main.rs`. That
snapshot is not the source that produced the results; the source hash above is. I did not commit, push or
edit any existing file. `chi18_replay.json`, the logs, `values_main.jsonl` and `crosscheck.*` are untracked
at the time of writing. The study directory did not change between the two HEADs.

## What I did not read

I did not read or run the producer's native code under `research/g3_affine_isogeny_points_20261202/native/`, [pcc:unverified]
nor the producer's reports, nor the earlier validation in `research/g3_affine_twist_20261121/validation/`.
So I did not look at the producer's own output file; what I verified is the substance of its claim: that an
independent implementation reproduces every recorded `val` and the counts. The only specification used is
the Python study (`fpeval.py`, `run.py`, `derive.py`), the frozen formulas, the recorded rows and summaries.

## How my method differs from the study (and so, presumably, from a straight port)

| component | the Python study (`fpeval.py`) | this replay |
|---|---|---|
| field | `K = F_p[z]/(f)`, `K2 = K[s]/(s^2-n)` with a non-square `n` of `F_p`, `K4 = K2[w]/(w^2-m)` with a random non-square `m` of `K2` | `K = F_p[z]/(f)` and ONE extension `K4 = K[w]/(g)`, `g` a random monic quartic over `K`, accepted by a Rabin-style test (`x^(q^4) = x` and `gcd(g, x^q - x) = gcd(g, x^(q^2) - x) = 1`, `q = p^7`). No non-square parameter. Each tower also passes `a^(p^28-1) = 1` for a random `a` and `i^2 = -1`, `zeta8^4 = -1` |
| fourth roots | two Tonelli-Shanks square roots | `p^28-1 = 2^s Q`; `d = d1^4 c^(-m)` with `d1 = d^(1/4 mod Q)`, `c = d^Q` in the 2-Sylow subgroup `H`, `m` in {1,3}; discrete log of `c` read from a table `zeta^k` (`k < 2^s`, `s <= 7`), root `d1 zeta^(-mk/4)`. Every root checked `r^4 == d` in `K4` (47,040 roots per full run) |
| 8th root of unity | fixed derived root | `zeta8 = zeta^(j 2^(s-3))` from the random generator, `j` in {1,3,5,7}, varied |
| choice of fourth roots | optional random `i^a` | random `i^a` in the A/A, NC and formula-2 runs; none in the main run |
| exponents | Python integers | own 155-bit integer code (mul/add/sub by small, shift, remainder, bits) |
| permutation table | `itertools.permutations` and `normset` | my own `next_permutation` over all 8! = 40320 and my own `normset`; 30 classes of 1344, as the study asserts |
| JSON, SHA-256 | `json`, `hashlib` | hand-written reader and hash |
| language | Python | Rust, native |

Shared with the study by necessity (the specification): the formula file, the odd-to-even model
`u_i = 1/(z^{p^i} - t)`, `u_8 = 0`, the rule "sigma is the first permutation in lexicographic order mapping the formula's
`L_subsets` to the row's key", and the labelling rule. A replay cannot detect an error in these.

## Commands

```
cd /home/user/crypto/research/g3_affine_isogeny_points_20261202/validation/chi18-replay
cargo clean && cargo build --release 2>&1 | tee build.log
./target/release/chi18-replay /home/user/crypto \
    /home/user/crypto/research/g3_affine_isogeny_points_20261202/validation/chi18_replay.json \
    /home/user/crypto/research/g3_affine_isogeny_points_20261202/validation/chi18-replay/values_main.jsonl \
    > run.stdout.log 2> run.stderr.log
python3 -I crosscheck.py | tee crosscheck.out
```

Seeds (SplitMix64, per row `seed ^ (row+1) * 0x9E3779B97F4A7C15`): main 1001; A/A 2002, 3003, 4004, 5005,
5555; formula 2: 6006; negative controls 7007, 8008, 9009.

Wall time of the final full program (all runs below, one thread): **77.5 s** (shell 77.47 s; JSON field
`wall_seconds_total` 77.46 s). The main run alone: 7.1 s. The build: 4.4 s.

## Result 1: every evaluation compared

| p | evaluations | equal | mismatches | values not in `F_p` |
|--:|--:|--:|--:|--:|
| 17 | 210 | 210 | 0 | 0 |
| 19 | 210 | 210 | 0 | 0 |
| 29 | 210 | 210 | 0 | 0 |
| 31 | 210 | 210 | 0 | 0 |
| 37 | 210 | 210 | 0 | 0 |
| 41 | 210 | 210 | 0 | 0 |
| 43 | 210 | 210 | 0 | 0 |
| 47 | 210 | 210 | 0 | 0 |
| **all** | **1680** | **1680** | **0** | **0** |

Full coverage: no sample. The recorded `val` is never null (checked). 1600 rows = 1520 rows with one
evaluation plus 80 rows with two (the gate rows).

`values_main.jsonl` holds my 1680 values. `crosscheck.py` (Python, run with `-I`, every key indexed with `[]`)
re-compared them with `data/main.jsonl` without using any Rust comparison code: 1680 compared, 0 mismatches;
its self-test (one value changed by +1 mod p) gives exactly 1 mismatch.

## Result 2: labels and counts

Rule: `s = chi_p(-1) * chi_p(c) * chi_p(val)`, first evaluation of each row, `val = 0` degenerate. `c` is also
recomputed from `f` and `t` for all 1680 evaluations and equals the recorded `c` every time.

| p | Jacobian | twist | degenerate | recorded (`summary.json` and `RESULTS.md`) | equal |
|--:|--:|--:|--:|---|:-:|
| 17 | 99 | 93 | 8 | 99 / 93 / 8 | yes |
| 19 | 100 | 89 | 11 | 100 / 89 / 11 | yes |
| 29 | 104 | 92 | 4 | 104 / 92 / 4 | yes |
| 31 | 105 | 93 | 2 | 105 / 93 / 2 | yes |
| 37 | 106 | 86 | 8 | 106 / 86 / 8 | yes |
| 41 | 89 | 109 | 2 | 89 / 109 / 2 | yes |
| 43 | 92 | 106 | 2 | 92 / 106 / 2 | yes |
| 47 | 108 | 85 | 7 | 108 / 85 / 7 | yes |
| **all** | **803** | **753** | **44** | 803 / 753 / 44 | yes |

Further recomputed and equal to the recorded values (all in `chi18_replay.json`,
`comparison_with_recorded_summary_and_results_md`):

- `r = 803/1556 = 0.5161`, Wilson 95 `[0.4912, 0.5408]`, and `r` with Wilson interval at each prime (4 decimals);
- curves with at least one Jacobian codomain 606/800; both codomains twisted 174/800;
- two-kernel table `++ 197`, `+- 188`, `-+ 197`, `-- 174`, curves with a degenerate kernel 44;
- the `RESULTS.md` main-arm table parsed from the markdown (8 primes and `all`) equals my counts;
- labels from my values equal labels from the recorded values, row by row.

## Result 3: decoded permutation table

My enumeration gives 30 Lagrangian classes of exactly 1344 permutations each (formula `f_001000`), and the same
30 keys for `f_110111`. Exactly 2 keys are stable under the Frobenius permutation `[1,2,3,4,5,6,0,7]`; every
row's key is one of them; each of the 800 curves has its two rows `L = 0, 1` on the two distinct stable keys.
Stable keys as subset bitmasks: `[23,57,75,101,141,163,209]` and `[29,39,83,105,139,177,197]`. Every recorded
`L_subsets` is already normalised (each subset contains 0).

## Result 4: negative controls (all rows, all 1680 evaluations, compared with the recorded `val`)

| control | mismatches / 1680 | equal | my value not in `F_p` |
|---|--:|--:|--:|
| NC1: constant coefficient of `f` raised by 1 (repeated until `f` is irreducible; total 11,062 steps) in a copy of each row, same `t`, same Lagrangian | **1583** | 97 | 0 |
| NC2: sigma taken from the OTHER Frobenius-stable Lagrangian of the curve (the other codomain) | **1608** | 72 | 0 |
| NC3: sigma taken from a Lagrangian key that is not Frobenius-stable | **1680** | 0 | 1680 |

The comparison therefore detects wrong inputs. If the values were uniform on `F_p`, about 57.6 equalities
would be expected by chance for NC1 and NC2; NC1 shows 97 and NC2 shows 72. I did not analyse why NC1 is above
that figure (the values need not be uniform, and 2.75% are 0). NC3 behaves like the study's G1 gate: a
non-stable kernel gives a value outside `F_p` on every evaluation.

## Result 5: A/A (all identical to the main run and to the recorded values)

| run | what changes | evaluations | mismatches vs recorded | values identical to main run |
|---|---|--:|--:|:-:|
| AA1 | seed 2002; zeta8 index 3; random `i^a` on each root; sigma = LAST permutation of the class (differs from the main run in 1600 of 1600 rows) | 1680 | 0 | yes |
| AA2 | seed 3003; zeta8 index 5; random `i^a`; sigma random in the class (differs in 1600 rows) | 1680 | 0 | yes |
| AA3 | seed 4004; zeta8 index 7; random `i^a`; sigma first | 1680 | 0 | yes |
| AA4 | seed 5005; zeta8 index 1; random `i^a`; sigma random in the class (differs in 1597 rows) | 1680 | 0 | yes |
| AA5 | seed 5555; in ONE tower every evaluation is repeated with all four primitive 8th roots (`zeta8` to `zeta8^1, ^3, ^5, ^7`) and fresh random `i^a` (6,720 extra evaluations; 235,200 roots verified) | 1680 | 0; **0 disagreements** among the four 8th roots | yes |

Each run draws a new quartic `g` and a new generator of the 2-Sylow subgroup for every row (the quartic search
needed 6364 to 6532 trials per run over 1600 rows, about 4 per row, as expected for an irreducibility probability of about 1/4). The invariance under
`zeta8 -> zeta8^k` is therefore checked for all four primitive 8th roots, not only for `k = 3` as the study did.

## Extra gate: the second independent affine formula

For the 80 gate rows (160 evaluations) I evaluated the second frozen formula `f_110111` with its own decoded
table and compared with the recorded `formula2_val`: 0 mismatches, and the values equal `val`.
The recorded G2 booleans (`inv_roots`, `inv_zeta8`, `inv_sigma`) are all true on 160/160; I counted them, I did not
recompute them as such (A/A above covers the same invariances independently).

## Data sanity checks (17, all pass; `data_sanity_checks` in the JSON)

Hash pins (7 files, listed above); 1600 rows, 1680 evaluations, 80 two-evaluation rows; prime set; the 80 gate rows are exactly the rows carrying
the gate keys (presence tested with `has()`, values read with `get()` that fails on a missing key); recorded `c`
equals `f(t)` mod `p` on all 1680; recorded subsets normalised; no null `val`; the permutation table facts of
Result 3. Every recorded `f` is checked irreducible of degree 7 (no root in `F_p` and `z^(p^7) = z`) before use. The 25
comparison checks against `summary.json` and `RESULTS.md` also all pass.

## What this does NOT validate

- The derivation of the formula (`derive.py`: duplication, Thomae, the 8th roots of unity `eps_c`, the partition
  matching) and the universal constant. I evaluate the frozen formula; I do not re-derive it.
- The calibration `kappa_p = chi_p(-1)`; I applied it as given in the dispatch. The positive control (Smith pair
  type, 1569 kernels) was not replayed here.
- The Lachaud-Ritzenthaler-Zykin / Meagher criterion itself (square class of `chi_18` decides Jacobian or twist),
  and the "degenerate implies hyperelliptic" argument.
- Anything about the producer's native code, which I deliberately did not read or run.
- Shared-specification errors: the formula file, the `u_i` model, the sigma convention and the labelling rule are
  common to the study and to this replay.
- The data were produced at `p <= 47` only; nothing here says anything about larger `p`.

## Files

All under `/home/user/crypto/research/g3_affine_isogeny_points_20261202/validation/`:

| file | sha256 |
|---|---|
| `chi18_replay.json` (written by the binary, verdict `REPRODUCED`) | `017e338c085b5aea3bad80a7092a7e3665cbbda84f11543fffc3d16a81738e42` |
| `CHI18_REPLAY.md` (this file) | not hashed (it cannot contain its own hash) |
| `chi18-replay/Cargo.toml`, `.gitignore` (`target/`), `Cargo.lock` | see Binding |
| `chi18-replay/src/main.rs` | `c53e0b49287180da2ded18bfb3b4e8e22c13413954f0ba295c61e5bc7cd695d7` |
| `chi18-replay/crosscheck.py` | `bbf426fc3dcb19b49ef0795ac9a782bea95bcb197c1c88c8123ab0511aacbb29` |
| `chi18-replay/crosscheck.out` | `a8b4fef8ef69499b814707de5870e2288a0221dd70bf0d8f04ce08af843737ae` |
| `chi18-replay/values_main.jsonl` (1680 lines, my main-run values) | `332b4cc2e2ef0c050ba76cff7292f61775f7e1153fa870a651e51b276aad08c4` |
| `chi18-replay/build.log` | `4da478481c0ce57cc4ac7abba930e0c3aea41a502968a9707e5a26133e5eb927` |
| `chi18-replay/run.stdout.log` | `e96d64308bedf7395e1ca1878d2974d01cd086bb3704f6eb447e2474db91a746` |
| `chi18-replay/run.stderr.log` | `8aae17a25760097c2d26f4787dfa27c3b3d34f042779ed5338cf3c9f0efd0947` |

The per-evaluation comparison, all 25 recorded-value checks, the A/A runs, the negative controls and the
hashes are in `chi18_replay.json`.

## Verdict (repeated)

**REPRODUCED** `[pcc:unverified]`: 1680/1680 recorded evaluations equal, all in `F_p`; 803 Jacobian / 753 twist /
44 degenerate; negative controls fail (1583, 1608 and 1680 of 1680 mismatch); five A/A runs identical;
second formula agrees on 160/160; wall time 77.5 s.
