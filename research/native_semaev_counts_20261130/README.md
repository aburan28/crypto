# Native record: Semaev polynomial supports and degrees (run of 2026-11-30)

**Date.** 2026-11-30 (local). **Kind.** correctness run of two committed examples; nothing
here is timed or claimed as a performance result. **Source.** `isogeny-labs/crypto` at
`fe3f6f4a8dff684596a04ba38033590563d452d7` (`commit.txt`). **Why.** The survey
`research/summation_polynomial_alternatives_20261130/` could only cite recorded values and
labelled the rest scratch; `AGENTS.md` (section on tooling before scratch
arithmetic) and the trunk tooling skill (named in the session log) ask for a native run at a named commit before a number is
`[NATIVE-RUN]`.

## What ran

Both commands were run from a sparse checkout of the commit above, with the cargo target
directory on another volume (`CARGO_TARGET_DIR=/Volumes/SSD990-2/llm/tmp/opencode/target-spa`)
and the rustup toolchain (`cargo 1.100.0`). The doc headers say `--release`; the examples
were built in the **dev profile** instead, because the cold release build did not finish
within 60 minutes at 10 jobs and these outputs do not depend on optimisation.

```sh
cargo build -j 10 --example semaev_higher_demo --example lit2026_w10_coppersmith_bound   # dev profile, 37 min 16 s wall
target/debug/examples/semaev_higher_demo                                                    # semaev_higher_demo.txt
target/debug/examples/lit2026_w10_coppersmith_bound --part support --json support.json     # support.txt, support.json
```

## Results `[NATIVE-RUN]`

`lit2026_w10_coppersmith_bound --part support` (`support.txt`, `support.json`; p = 2^61 − 1,
random curve and target):

| polynomial, target specialised | m | degree per variable | support | box vertices | total degree | e-encoding monomials | checks |
|:--|--:|--:|:--|:--|--:|:--|:--|
| `S_3` | 2 | 2 | 9 of 9 | 4 of 4 | 4 | 6 | off-grid = direct 8/8; vanishes at 8/8 decompositions; at 4/4 planted |
| `S_4` | 3 | 4 | 125 of 125 | 8 of 8 | 12 | 35 | 8/8; 8/8; 4/4 |
| `S_5` | 4 | 8 | 6,561 of 6,561 | 16 of 16 | 32 | 495 | 8/8; 8/8; 4/4 |

This is the table recorded in `research/lit2026_w10_s5_coppersmith_20261011/README.md` §2,
reproduced by a fresh run: every sectioned polynomial is dense on its Newton box and symmetric.

`semaev_higher_demo` (`semaev_higher_demo.txt`; `y² = x³ + 2x + 3` over `F_271`): it prints
the degree in the **last** variable with the other variables specialised, and the number of
coefficients of that univariate extraction: `S_3` 2, `S_4` 4, `S_5` 8, `S_6` 16, matching
the theoretical `2^{m-1}`. **It does not print multivariate monomial counts.**

## What this changes

- The sectioned supports and e-encoding counts the survey quoted as `[RECORDED]` are now
  also `[NATIVE-RUN]` at a named commit.
- The registry row that offered `semaev_higher_demo` for "monomials and degrees" was wrong
  about monomials; it is corrected in the trunk skill. The full-variable counts in
  circulation (13 / 439 / 54,777 in `x`; 5 / 43 / 1,100 in `e`) and the reconciliation with
  FHJRV Table 2 (5 / 36 / 940) stay a registry gap, now card
  `XP-20261130-semaev-full-counts`: no checked-in tool computes them.

## Build notes, for whoever runs the tools next

- Use the rustup toolchain. The locked AWS crates require rustc 1.94.1 or newer; Homebrew's
  `cargo` 1.93.1 is first on `PATH` on this machine and fails.
- The minimal sparse profile of `scripts/sparse-checkout.sh` omits the path dependencies
  (`crates/*`, `isogeny_algos`, `research/pencil_large_prime_20261029`,
  `tools/factor-base`, `tools/volcano-cli`); add them before building.
- A cold release build did not finish in 60 minutes at 10 jobs; the dev build took 37 minutes;
  both profiles together occupy about 10 GB of target. This cost is why agents reach for a
  CAS instead; a prebuilt or standalone route for the polynomial tools would make the native
  path the fast one.
- `.resume/RESUME.md` is tracked on `main` (commits `1ff459b2b07`, `b68a3fcaeff`) although
  `.gitignore` lists `.resume/`, so every fresh checkout inherits another session's
  "complete" checkpoint note and `scripts/checkpoint.sh gate` passes vacuously. It was
  replaced locally for this run and restored from git; it is reported, not fixed, here.
- The checkpoint could not be pushed (upload token: HTTP 403; AWS profile: InvalidAccessKey),
  the open blocker of `problems/quotient-target-calibration-checkpoint-gate.md`. This run
  used `CHECKPOINT_SKIP` with its reason, as `AGENTS.md` allows for a command that is not an
  experiment run; everything needed to reproduce it is in this directory.

## Files

`commit.txt`, `semaev_higher_demo.txt`, `support.txt`, `support.json` (raw outputs, with the
command line and exit status in each text file).
