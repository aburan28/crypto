# Preregistration: the NC-U coincidence excess (written and committed before any NC-U analysis is run)

Study `research/g3_affine_isogeny_points_20261202`, draft PR #6952, branch `claude/g3-nc-u-quartic-1796498611250`.
Role: validator. Date: 2026-12-05. Toy public parameters only (p = 53..97, the 2200 census kernels). Every number
produced under this note is `[pcc:unverified]` (one validator session, no pcc claim, no second reader).

## 0. What the author knew before writing this note (disclosure)

From `REPORT.md` section 3 and `out/SUMMARY.txt` only: NC-U (S_L evaluated at `t+1` in the odd model, `c` and the label
arithmetic unchanged) gives 2097 mismatches of 2200 (equal 103, which includes the 28 recorded-zero kernels if they stay
zero); 75 non-zero values coincide against "about 29 expected"; the label recomputed at `t+1` equals the recorded label
on 2172/2172 non-zero kernels (`out/extra_t_invariance.out`). No per-kernel NC-U value, ratio, or any statistic of this
note has been looked at. A hand calculation from the per-prime kernel counts (300, 300, 200 x 8) suggested that a
weight `e = 9` in H1 below would give about 75 coincidences. That is a one-parameter fit to one number, so it is a hint,
not evidence; the evidence required is exactness on every kernel (section 3).

## 1. Frozen inputs (reused by hash, nothing regenerated unless the hash fails)

Per-kernel files are on disk in `validation/sl-replay/out/` (gitignored, hashes in `out/HASHES.txt`, whose own sha256 is
`475c4c52938e3cd5a587d889db498e139d176e96a0a5a148ed788d5430d4ca0a`): `R1_P_MAIN.jsonl`
`7586cd08ff27dbd7f7cd5f9a29c4bece7b58e309440975a43d81d93e71ff357e`, `R1_P_AA.jsonl`
`a4db71ce6a1be725c5b933e2c6d4f02664d95371be406419112c608c4f925d92`, `NC-U_CENSUS.jsonl`
`c777cd79c21f03f07e1ce4329191c6f474ef7367ed58ee42a2b19f7dceb69fc8` (all three checked against HASHES.txt before use). If a hash differs the files are regenerated with
`sh run.sh` and the difference is reported. Census data: `data/census_main.jsonl`, `data/census_aa.jsonl` (pinned in
`sl-replay/DESIGN.md` section 10). The sl-replay sources and binary are not edited (their pins stay valid).

## 2. Definitions

Kernel `k` = (panel, row, L), 2200 in all. Recorded value `v` = R1 value (equals the census `val`), NC-U value `w`. `a =
f(t)`, `b = f(t+1)` (mod p, both non-zero since `f` is irreducible), `s = b/a`. Eligible kernel: `v != 0` and `w != 0`.
For eligible kernels `q = w/v` in `F_p^*`. Primary statistic `X` = number of eligible kernels with `w = v` (reported as 75).
Secondary `X'` = number of kernels with `w = v` including zero-zero (reported as 103). `g_p(m) = gcd(m, p-1)`.

## 3. Candidate explanations, predictions, refutation criteria

- H0 chance: given the zero pattern, the eligible `w` are independent uniform on `F_p^*`, so `X` is Poisson-binomial with
  per-kernel probability `1/(p-1)`. Decision: the excess is significant if the exact upper tail `P(X >= 75) < 0.001`
  (one pre-set test); per-prime exact binomial upper tails use Holm correction over the 10 primes at family level 0.05.
- H1 covariance (the mechanism tested directly): `val(t') = eps_p * h(f,L) * f(t')^e` for one integer `e` common to all
  primes and a sign `eps_p` that may depend on p only; hence `q = s^e` up to `eps_p`. Predictions: (a) for one `(e, eps_p)` with
  `|e| <= 60`, `q = eps_p s^e` on every eligible kernel at every prime (2172/2172 or the actual eligible count); (b) `q`
  equal for L = 0 and L = 1 of a row; (c) every recorded-zero kernel has `w = 0`, and no eligible one has `w = 0`; (d)
  `X` equals `#{k : eps_p s_k^e = 1}` exactly, with mean `sum n_p g_p(e)/(p-1)` for uniform `s`; (e) label invariance in
  `t` forces `e` odd; (f) the t-scan of section 4 (every `t'` in `F_p`, all 2200 kernels) satisfies `val(t') = val(t)
  (f(t')/f(t))^e` with the same `(e, eps_p)`. `e` is read per prime modulo `p-1` from the scan and combined by CRT.
  Refuted if no single `(e, eps_p)` reaches 100% on the one-shift data or on the scan; then the best match fraction per
  prime is reported against the chance rate `g_p(e)/(p-1)` and the excess stays "not explained".
- H2 sign/norm identity: `w = +-v` on every eligible kernel. Predicts `q` in `{1, -1}` on all of them. Chance rate `2/(p-1)`.
- H3 square class only: `chi_p(q) = chi_p(s)` on all eligible kernels (recomputes the label invariance from raw values),
  `q` otherwise uniform in its class. Its expected `X` is `sum over eligible with chi_p(s)=1 of 2/(p-1)`, at most twice
  the H0 mean; H3 alone cannot explain 75 if that expectation plus three standard deviations is below 75.
- H4 small subgroup: the per-prime coincidence rate is `g_p(m)/(p-1)` for one fixed `m`, `m` in 1..60. Poisson-binomial
  log-likelihood per `m`; the best `m` is reported with a Bonferroni factor 60. Also the distribution of the multiplicative
  order of `q` (coinciding versus not). H1 predicts the best `m` equals `|e|` up to factors coprime to every `p-1`.
- H5 kernel dependence: `X` for L = 0 versus L = 1, and concordance (both kernels of a row coincide) against the
  independence expectation; H1 predicts concordance on every coinciding row.
- H6 zero kernels: `w = 0` exactly on the recorded-zero kernels (t-invariant zero locus). The 28 zero-zero pairs are then
  structural and are excluded from `X`; they are reported only inside `X'`.
- H7 instrument artifact: the scan at `delta = 0` reproduces `v` on 2200/2200 and at `delta = 1` reproduces `w` on
  2200/2200; a second scan with another seed returns identical values on every `(kernel, t')`. Failure of either is an
  instrument defect and no explanation is claimed.

Not preregistered as hypotheses (will be reported only if observed): anything about `kappa_p`, the quartic model, speed.

## 4. Procedures and seeds (frozen)

1. `tools`: new no-dependency crate `validation/sl-replay-ncu/` includes the unmodified sl-replay modules (`field`, `json`,
   `rng`, `sha256`, `spec`) through `#[path]` and adds subcommands `scan`, `analyze`, `null`. Rust and cargo 1.97.0.
2. `scan <repo_root> <out_dir> <seed>`: for every census kernel and every `t'` in `0..p`, S_L at `t'` with `c`
   unchanged. One SplitMix64 stream per row, `state0 = seed ^ ((row+1) * 0x9E3779B97F4A7C15)`, row index within its panel
   (as in DESIGN.md section 4), consumed in order: tower draws, then kernels in `L` order, then `t'` ascending. Scan A
   seed 20261272, scan B seed 20261273. The scan files are larger than 64 KiB and are not committed; sha256 is recorded.
3. `analyze`: reads the R1 and NC-U per-kernel files and the census, writes small text tables (counts, expectations,
   exact tails, ratios, per-prime breakdown, per-L, concordance, order of `q`, the `(e, eps_p)` search table, CRT).
4. `null <pairs> <reps>`: null simulation of H0. Per replicate `r` (0-based) a stream `state0 = 20261271 ^ ((r+1) *
   0x9E3779B97F4A7C15)`; for each eligible kernel in file order (P_MAIN rows then P_AA rows, `L` ascending) draw
   `u = below(p-1) + 1` (`next_u64 % (p-1)`, the frozen convention) and count `u == v`. Zero pattern of `w` and of `v` is copied
   as is. Replicates: 1,000,000. Report mean, sd, max, `#{X_r >= 75}` and, if zero, the bound `3/R`. A second simulation
   with the same seed redraws uniform on `F_p` (including 0, rate `1/p`) for the same eligible kernels, to cover the
   "about 29" reading. The simulation must agree with the exact Poisson-binomial within Monte Carlo error.
5. Independent check: a Python script (`ncu_crosscheck.py`, exact `Fraction` / integer arithmetic, every key read with
   `[]`) recomputes the eligible count, the expectations, the exact tails, `q`, `s` and the `(e, eps_p)` match counts
   from the raw files without the crate; the two must agree.
6. Commands and outputs are kept in `validation/sl-replay-ncu/run.sh` and `validation/sl-replay/out_ncu/`.

## 5. Outputs and limits

Report: `validation/sl-replay/NC_U_ANALYSIS.md`, verbatim counts, `[pcc:unverified]` on every number, `pcc.py
lint-prose` clean. This analyses a negative control of a replay of a function under a shared specification. It does not
validate the formula, the model, `kappa_p` or the census labels, and states no exponent, speed or breakthrough claim.
No resume checkpoint or bench record: a deterministic offline analysis of existing outputs, not a benchmark.
