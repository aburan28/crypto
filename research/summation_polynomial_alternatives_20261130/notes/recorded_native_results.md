# Recorded native results that supersede scratch numbers (coordinator note, 2026-11-30)

Source of every item below: `git show origin/main:<path>` in `isogeny-labs/crypto`, commit `0758d84bcb3` (main, 2026-11-30). These are the repository's own recorded study outputs, produced by checked-in Rust tools. Where a scratch number in the other notes disagrees with a value here, **this file wins**; quote the scratch value only as "superseded by the recorded value".

Labelling used below (and to be used in the report):
- **[RECORDED]** committed study output with a run id or README path.
- **[NATIVE-DOC]** command taken from a checked-in tool's doc header; the tool was not executed in this survey.
- **[SCRATCH-UNCERTIFIED]** one-off CAS/script number computed in this survey (sympy, Sage, node). Never the basis of a conclusion.

## 1. The IC next-10 campaign (`research/ic_next10_20261014/README.md`) — all ten "unexecuted" items of the October report were run on 2026-10-14

The October report `reports/Index calculus leads next steps.md` lists ten unexecuted experiments. `research/ic_next10_20261014/` holds a frozen `PROTOCOL.md`, `README.md`, graph and PDF for each. Its summary table (verbatim figures):

| Item | Component | Incumbent → candidate | Result |
|:--|:--|:--|:--|
| 7 | genus-3 IC after cubic GHS transfer, whole solve | full-factor-base IC q^1.650 → double large primes q^1.300 (q^1.377 over q = 2^11–2^15) | exponent −0.35 (−0.27 at larger sizes); 24/24 + 18/18 solves verified, q = 2^8–2^15, 3 curves per size |
| 6 | m = 4 Weil-descent decomposition oracle, solving degree | XL/Macaulay refutation degree 5, 6, 7, ≥7 (ℓ = 1–3) → msolve F4 degree 4 (some draws 3) through (11,4); m = 3 (15,5) also 4 | 1 to ≥3 degrees lower, gap widening in ℓ; n = 131 cost model: decomposition price +21 / +112 bits → +7.6 bits (model result, conversion K unmeasured) |
| 1 | k = 4 IC on E(F_{p^4}), linear algebra | plain #E^0.495 → double large primes #E^0.420 [0.405, 0.440] | exponent −0.075 on linear algebra, but relation phase worsens 0.238 → 0.333 |
| 1 | k = 4 IC whole solve | plain S4 → D4-symmetrised | 18.2× [16.4, 20.8]; later annotated MEASURED-UNMATCHED (plain arm lacked the sparsest-pivot fix) |
| 1 | k = 4 IC whole solve | plain → double large primes | regression 2.31× [2.10, 2.62]; would win only from about 2^219 |
| 3 | PKM tower F4 engine | `f4_fp_tower` (N = 20 needs > 14 GB) → msolve (three productive degree-8 rounds within 5 GB) | ≥ 2.8× memory reach; **the degree plateau at 7 breaks (D ≥ 8)** |
| 9 | relation collection, Koblitz n = 61 | collect every relation → free relations from existing pair tables | 49 independent free relations at K = 600 = 8.2 % of the 599 needed |
| 8 | binary decomposition oracle, m = 2 | full refutation → trace-zero pre-filter | refutes about 50 % of targets at degree 2, against degree > 4 otherwise; end-to-end gain not costed |
| 5 | Coppersmith reach δ* | single polynomial → shared-target systems | S5 1.12× (0.0125 → 0.0140); S3 pair 1.05–1.08× per ℓ; LLL gain not significant |
| 2 | decompositions per target | random factor base → Kummer, subgroup, Dickson, torus, small-x | 0.93–1.03× (none) |
| 4 | decomposition predictability | random relabelling → any character of the exponent group | none above the null (0/31 cells); planted bias detected |
| 8 | factor base | random subspace → quasi-subfield polynomial bases | yield 0.214 vs 0.204–0.230 (n = 31, k = 15) (none) |

Item 10 (Torelli toy ladder) measured no improvement and found that Weil-restriction carriers exist at n = 7.

"What to build on" (verbatim headings): (1) double large primes in genus-3 IC (item 7), largest measured exponent gain; (2) F4 instead of XL for Weil descent (item 6): measure conversion K, then cells (4,5) and (4,6) on a ≥ 32 GB host; (3) wire the equivariant pass into `koblitz_groebner::reduce_system` and measure in ecbench; (4) D4 with double large primes (stacked arm not run); (5) integrate the trace-zero pre-filter and free relations (items 8, 9) and measure with a paired ecbench spec.

Caveats stated by the campaign: shared 4-vCPU/15 GB container, load average up to about 25, isolation L0; all sizes toy or small; exponent fits rest on 5–8 sizes; "items 4, 5, 7 and 10 compute results in Python, which AGENTS.md disallows for research results"; Conductor control plane unreachable.

## 2. Item 05 in detail (`research/ic_next10_20261014/05-multipoly-lattice/README.md`, run `reports/run-20261014T1905Z/`)

**Verdict: NEGATIVE.** Code: `examples/ic_next10_05_multipoly_lattice.rs` (Rust: exact min-cut optimiser and LLL runs); also `milp_multi.py`, `asymptotic_box.py`, `plot_05.py` (Python, flagged by the campaign README).

- S5 (m = 4): best variant three targets sharing two summands, **δ* ≈ 0.01398** = 1.12 × the single-polynomial 1/80. Best two-target variants 0.01361 (s = 3) and 0.01313 (s = 1).
- "Every variant whose leading monomials are top corners stays below the unchanged ceiling 1/32 = 0.03125. That ceiling, proved in §3, holds for every monomial set, every multiplicity ℓ and every sublattice."
- Shared-target economics: relation collection beats rho only when `(r − ½)/(n − 1) < δ < 1/4`; at m = 4 every sharing pattern (k ≥ 2 targets, s ≥ 1 shared summands) gives `(r − ½)/(n − 1) ≥ 1/4`, so the window is empty.
- Curve equations: "exactly no gain"; the exact MILP picks the bare S3 lattice for every leading-vertex choice (9/100 at ℓ = 1; 13/112 at ℓ = 2).
- Semaev chain with large intermediate unknowns: no lattice at all (δ* = 0).
- Shared S3 pair: at 56 bits, δ = 0.13, pair recovered the root in 7/12 trials vs 2/12 for single S3; at 40 bits 17/24 vs 11/24; Fisher p = 0.09 and 0.14.
- Positive control reproduces W10 exactly (S3 ℓ = 1…12: 9/100, 13/112, 29/225, 3/22, 90/637, 335/2312, 959/6498, 22/147, 1761/11638, 229/1500, 407/2646, 202/1305; S4 ℓ = 1, 2: 1331/70875, 79/3087; box limits 1/6, 1/24, 1/80 to 1e-12). Null control: two disjoint S3 give the single-S3 rational at every ℓ = 1…6.
- `lp.md` exact values for the shared S3 pair "V3 S3 pair s=1": ℓ = 1…12 → 0.094737, 0.123810, 0.137853, 0.146485, 0.152137, 0.156179, 0.159265, 0.161666, 0.163564, 0.165153, 0.166449, 0.167558, against single 0.090000 … 0.154789 (ratio about 1.082 at ℓ = 10–12, finite ℓ). "V3 S3 triple s=1" reaches 0.158323 at ℓ = 6.

**Consequences for `slot_coppersmith.md`:** its scratch table (two-target 1/8 and 17/96 ≈ 0.177; S5 families ≤ 0.0136; "sublattices unresolved") is superseded: the recorded S5 best is 0.01398 (1.12×), the two-target 0.01361/0.01313, the ceiling 1/32 covers sublattices for top-corner leading monomials, and the scratch 17/96 limit is consistent with the recorded finite-ℓ ratios (≈1.08 decreasing) but is itself uncertified. What the recorded study still leaves open, per its own §1 list and §3 scope: Gröbner-optimal shifts (cuso), non-top-corner leading monomials, unravelled linearisation. The scratch claim of an over-count in Mefenza–Vergnaud's chain bound remains an unestablished suspicion (it compares a box-lattice model with a published bound obtained by another construction).

## 3. Monomial supports (`research/lit2026_w10_s5_coppersmith_20261011/README.md` §2) — **[RECORDED]**, computed by `examples/lit2026_w10_coppersmith_bound.rs --part support` (tensor interpolation over a 61-bit prime, random a, b, z)

| polynomial, **target specialised** | unknowns m | degree per variable | support | Newton polytope | total degree | e-encoding monomials (weighted degree) |
|:--|--:|--:|:--|:--|--:|:--|
| S3 | 2 | 2 | 9 of 9 | box [0,2]^2 | 4 | 6 (4) |
| S4 | 3 | 4 | 125 of 125 | box [0,4]^3 | 12 | 35 (12) |
| S5 | 4 | 8 | 6561 of 6561 | box [0,8]^4 | 32 | 495 (32) |

Checks recorded with them: interpolant equals the direct resultant at 8/8 off-grid points; vanishes at 8/8 random genuine relations and 4/4 planted decompositions; symmetric reduction to G(e1..em) ends with zero remainder.

W10 verdict (same README): δ*(S3) = 1/6, δ*(S4) = 1/24, δ*(S5) = 1/80; family ceiling 1/(m·d) = 1/4, 1/12, 1/32; "closed for full-rank triangular single-polynomial lattices … in both the x-encoding and the elementary-symmetric e-encoding". The 1/80 is a derived Jochemsz–May limit, not a measurement; only S3 was measured (Howgrave–Graham holds to δ = 0.10; heuristic criterion fades at 0.12–0.16).

**Object-precision consequence:** the "125" in an internal record is the target-specialised S4 (dense 5^3 box); "439" is the full 4-variable S4 (**[SCRATCH-UNCERTIFIED]**, consistent with the Beyond-Semaev report's 439); "13" is the full 3-variable S3. "6491" (Beyond-Semaev, Sage) vs "6561" (recorded): the recorded tool finds the target-specialised S5 dense on its box, so a 6491 count is either the Sage run's own object or a Sage artifact; it is not evidence against 6561. FHJRV Table 2's "36 / 940" and the scratch "43 / 1100" count objects that no native tool has recorded; report them as unreconciled, with the object stated.

## 4. Native tools that cover the quantities the researchers computed in scratch **[NATIVE-DOC]** unless marked

| Quantity | Native tool (doc-header command) | Tests / record |
|:--|:--|:--|
| S_n, n ≤ 6, prime field; monomial counts and degrees | `cargo run --release --example semaev_higher_demo` (`src/cryptanalysis/semaev_higher.rs`) | 6 unit tests in module |
| Symmetrised S3 and symmetric reduction of any symmetric MPoly | `src/cryptanalysis/symmetrized_semaev.rs` (`symmetrise_s3`, `decompose_symmetric`); tests include `s3_symmetrisation_reduces_monomial_count` | unit tests |
| Support, Newton polytope, e-rewriting of S_{m+1}(·, z); single-polynomial lattice reach | `cargo run --release --example lit2026_w10_coppersmith_bound -- [--part known\|support\|families\|closure\|lattice\|all] [--json out.json] [--max-ell N]` | W10 study run `reports/run-20261011T2118Z/` |
| Multi-polynomial / shared-target reach, exact optimiser | `cargo run --release --example ic_next10_05_multipoly_lattice -- --part lp --json lp.json` (also `--part lll --bits 40 --ell 1 --json lll.json`) | item 05 run `reports/run-20261014T1905Z/` |
| Planted-root Coppersmith falsifier on S3 | `examples/coppersmith_s3_theta2_falsifier.rs` | `research/coppersmith_s3_theta2_20261023/` |
| Binary Koblitz S_{m+1} symbolically over F2[a6] | `src/cryptanalysis/semaev_leading_form.rs` (`semaev(m)`), `examples/semaev_symbolic_cost.rs` | 16 unit tests in module |
| Kummer / Edwards / Frobenius-auxiliary model checks on binary curves | `cargo run --release --example lit2026_w8_summation_models -- {eg\|wu\|frob\|lucas} --rounds 5 --out X.json` | example doc header |
| Symmetrised Koblitz decomposition systems (u = 1/(x+1), w = u² + u, invariants) | `src/cryptanalysis/koblitz_symmetrised.rs`; `cargo run --release --example koblitz_symmetrised_gate -- …` | 17 unit tests |
| Degree-reduction crossover of symmetrisation by arithmetic (no Gröbner run) | `cargo run --release --example degree_reduction_symmetrise [seed]` | example doc header |
| Gröbner systems exported for msolve / Singular / Magma cross-checks | `cargo run --release --example gb_cas_export -- fp <outdir> [repeats]` | AGENTS.md §15 comparison |
| Algebraic identity claims | `src/cryptanalysis/identity_certificate.rs` (`identity.certificate/v1`); emitters `examples/identity_certificate_*.rs`; `docs/identity-certificates/README.md` | 9 unit tests; committed certificates pinned by tests |
| Curve names and identities | `scripts/curve_id.py`, `src/cryptanalysis/curve_id.rs`, `scripts/check_curve_names.py` | `tests/curve_id.rs` pins Rust to Python vectors |

Not executed in this survey: none of the cargo commands above was run (both local volumes are about 99 % full: 16 GiB and 33 GiB free; a cold release build of the crate is about 8 GB of target). The recorded study outputs above are cited instead.
