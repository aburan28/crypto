# The twist-only quarter: structure in the data, and which routes could reach it

Study `research/g3_affine_isogeny_points_20261202`, 2026-12-04. Standing of every number and every derivation: `[pcc:unverified]`.
Public toy parameters only (`53 <= p <= 97`); no algorithm, exponent or speed claim is made anywhere in this note.
Tool: `native/twist-only/` (Rust, no dependencies); its full output is `native/twist-only/results.txt` (28 KB).
Inputs read: `COVERAGE.md`, `OBSTRUCTION.md`, `LITERATURE_CHECK.md`, `REPORT_CHI18.md`, `data/census_main.jsonl`
(sha256 `6724d34b...c689584`, equal to the hash in `data/census_manifest.json`).

## Summary

- Part A: none of 17 cheap invariants is associated with twist-only status [pcc:unverified]. Across three outcome definitions
  (51 omnibus tests) no permutation p-value is below 0.05, and none survives a Bonferroni correction. The smallest is `p mod 8`
  at p = 0.080 (not significant). The test could see an effect of about 0.10 in the twist-only rate (power 0.94 uncorrected, 0.66
  Bonferroni) but not one of 0.05 or less. This is a negative result with limited power.
- Part B: the routes that need new mathematics are mostly dead for exponent 1: other `(2,2,2)` kernels (field degree 7),
  Smith pair-type kernels (do not exist in the odd model), the twist codomain used directly with Diem's line sieve (the sieve
  lives in the wrong subgroup), and everything over `F_{p^2}` (cost `p^2`) [pcc:unverified]. Odd `ell` is alive but covers a few
  percent at best. One route is not dead and is not in the lab's records: iterating `(2,2,2)`-type steps along the two rational
  edges of the isogeny graph (section B6). Whether it reaches the twist-only quarter depends on one untested statistic.
  It is a hypothesis with a falsifiable test, not an algorithm.

## Definitions and scope

Twist-only (S1) means neither of the two kernels is labelled `jac` in the census: 252 curves with labels (twist, twist) plus 12
with (degenerate, twist); there are 0 (degenerate, degenerate). So 264/1000 = 0.264 [Wilson 0.238, 0.292] [pcc:unverified].
Labels use the frozen `kappa_p = chi_p(-1)`, an extrapolation above `p = 47` (`REPORT_CHI18.md`). To avoid depending on it, the analyzer also
tests S2 (labels flipped for `p = 3 mod 4`, the `kappa = +1` convention; 260/1000 = 0.260) and AGREE (the two kernels carry the same sign,
non-degenerate rows only, 493/973 = 0.507; kappa-independent).

Scope caveat: every census curve has `f` a monic irreducible septic with `f(0) != 0`, sampled from random such `f` and kept if `#J` is prime.
Prime order only forces `f` to have no root in `F_p`, so other factorisation patterns (2+5, 3+4, ...) are outside the data. The "26%" is a
statement about irreducible-`f` curves. Also: ten primes, 100 curves each, one random tower parameter `t` per curve.

## Part A: structure from the data

### A.1 Method (all in `native/twist-only/src/main.rs`, no dependencies)

- Parser, Wilson intervals, Newcombe hybrid intervals for rate differences, two-sided Fisher exact tests, and permutation tests are written in the crate.
  `cargo build --release && ./target/release/twist-only ../../data/census_main.jsonl > results.txt`; a second run is byte-identical.
- Seeds (policy `isogeny-labs/experiment-seeds/v1`): master seed 20261205, every stream `SplitMix64(20261205 XOR fnv1a(stream name))`, stream names
  in the source. The seed was chosen before any output was seen. No data were generated; only the frozen census is read.
- Feature tests are omnibus chi-square statistics with permutation p-values. Row-level features: the outcome is shuffled within each prime (20000
  permutations), which keeps per-prime heterogeneity of the base rate in the null. Prime-level features (`p mod 3, 4, 8`): the level assigned to each of the 10
  primes is shuffled (200000 permutations); effective sample size is 10, not 1000. Continuous features (`e1/sqrt(p)`, `#J/p^3`): difference of means, same shuffle.
- Level-versus-rest Fisher tables with intervals are in `results.txt`; those row-level p-values ignore per-prime heterogeneity and are anti-conservative for the prime-level features.
- Sanity gates on the input: `f` irreducible 1000/1000 (Rabin test); `c = f(t) mod p` 1000/1000; `#J` prime 1000/1000; the characteristic polynomial rebuilt from
  `N1, N2, N3` satisfies `P(1) = #J` on 1000/1000; `e1 = p + 1 - N1` is odd on 1000/1000.

### A.2 Features tested

| Group | Features | Notes |
|:--|:--|:--|
| `p` | `p mod 3`, `p mod 4`, `p mod 8` | cluster test over 10 primes |
| trace | sign of `e1 = p+1-N1` (that is `N1` vs `p+1`), `e1 mod 2, 3, 5, 7`, `e1/sqrt(p)` | `e1 mod 2` is constant, see below |
| group order | `#J mod 3`, `#J mod 8`, `#J/p^3`, Legendre `(#J/p)`, `(p/#J)` | `#J` is prime, so `#J mod 3` has two levels and `#J mod 8` four |
| root structure of `f` | none usable | `f` is irreducible in all 1000 rows, so the pattern is constant (7) |
| Part B link | for `l = 3, 5, 7`: does `P = Q Q^dagger mod l` have a solution (necessary for an F-stable Lagrangian in `J[l]`) | see B3 |
| controls (not in the Bonferroni family) | `chi(-f(0))`, `chi(f(1))`, `chi(f(-1))`, `f[6] = 0`, `t mod 2`, `chi(c)` | model-dependent or random nuisance; status is an isomorphism invariant, so these should be null |

Derived facts that remove features: `f` has no root in `F_p`, so the affine points of `y^2 = f(x)` come in pairs `+-y`, `N1` is odd, `e1 = p+1-N1` is odd
and `N1 = p+1` never happens (data: 1000/1000). The discriminant of an irreducible septic over `F_p` is a square (Stickelberger, memory), so a discriminant
feature is constant. Both statements are derived, not checked in a source.

### A.3 Results

Per prime (S1): 25, 18, 26, 20, 37, 33, 28, 25, 26, 26 twist-only out of 100 at `p = 53, 59, 61, 67, 71, 73, 79, 83, 89, 97`. Heterogeneity across primes:
chi-square 14.12 on 9 df, permutation p = 0.122. So the per-prime spread is compatible with binomial noise.

Omnibus tests, 17 non-control features per outcome (smallest p-values):

| Outcome | smallest non-control p | feature | raw p < 0.05 | Bonferroni threshold (17 tests) |
|:--|:--|:--|:--|:--|
| S1 | 0.080 | `p mod 8` | 0 of 17 | 0.00294 |
| S2 | 0.099 | `e1 mod 5` | 0 of 17 | 0.00294 |
| AGREE | 0.140 | `p mod 8` | 0 of 17 | 0.00294 |

Level-versus-rest (S1, 41 non-control tests): smallest Fisher p = 0.0122 (`p mod 8 = 3`: 63/300 = 0.210 [0.168, 0.260] against 0.287 for the rest, difference -0.077
[-0.132, -0.018]), threshold 0.05/41 = 0.00122. Next: `p mod 8 = 7` at 0.0315 (0.325 [0.264, 0.393]). The two are on opposite sides of the base rate, and the omnibus
for `p mod 8` over 10 primes is 0.080. The `p mod 4`, `p mod 3`, `#J mod 3`, `#J mod 8`, trace-sign and Legendre features have differences within +-0.03.

Which findings survive a Bonferroni correction: none, at the level of 17 tests (one outcome), 51 tests (three outcomes) or 41 level-wise tests. Which would not survive but
were nominally interesting: `p mod 8` (omnibus 0.080; level 3 at row-level 0.012) and `e1 mod 3 = 1` (0.304 against 0.244, row-level 0.048, omnibus 0.097). With 17 features
about 0.9 raw p-values below 0.05 are expected under the global null, and 0 were seen in the omnibus table, so there is no excess.

Controls and calibration: 2 of the 18 control tests (6 controls x 3 outcomes) have raw p < 0.05 (`chi(-f(0))` on S1, p = 0.030; `chi(c)` on AGREE, p = 0.045), about
0.9 expected by chance; this is a reminder that p-values near 0.03 to 0.05 are what noise produces here. A negative control of 100 random three-level features run through the
same stratified pipeline gave p < 0.05 in 4/100 and p < 0.01 in 2/100 (nominal 5 and 1). The label formula contains `chi(c)` with `c = f(t)`; its (non-)association with
status (p = 0.94 on S1) is a small consistency check of the census statement that the label does not depend on `t`; it is not a proof.

Power (positive controls, planted effects, same pipeline): for a binary feature split 500/500 with base rate 0.264, Fisher detection probability is 0.17, 0.38, 0.81, 0.94,
0.98, 1.00 at differences 0.03, 0.05, 0.08, 0.10, 0.12, 0.16 (uncorrected), and 0.03, 0.09, 0.42, 0.66, 0.86, 0.99 at the Bonferroni level 0.05/17. An end-to-end plant on the real
outcome (rows with `e1 mod 3 = 0` re-drawn at 0.264 + delta, 40 seeds, full omnibus) was detected in 29/40 at delta = 0.10 and 40/40 at 0.20 (13/40 and 40/40 under Bonferroni);
0/40 detected under Bonferroni at delta = 0. So effects of 0.10 or more in a half-sized group would likely have shown; effects of 0.05 or less would not. For the three `p`-features the
effective sample is 10 primes, and per-prime rates already range from 0.18 to 0.37 by chance, so only large effects could be seen.

Part B link (computed here, charpoly-only): for `l = 3`, the necessary condition holds on 217/500 = 0.434 [0.391, 0.478] of curves with `p = 1 mod 3` and 122/500 = 0.244 for `p = 2 mod 3`;
among twist-only curves 56/133 = 0.421 and 36/131 = 0.275. No association with status (omnibus on S1: p = 0.70 for `l = 3`, 0.48 for `l = 7`, 0.94 for `l = 5`).

Bottom line of Part A [pcc:unverified]: in this data the twist-only status looks like two independent fair coin flips (twist-twist share 0.259 against the independence value 0.256 = q^2
with q = 0.506 per non-degenerate kernel; AGREE 0.507) with no detectable dependence on the invariants listed. A mechanism that makes the quarter "structured" would have to act through
quantities not tested here, and any true effect of 0.05 or smaller is not excluded.

### A.4 Limits of Part A

Many tests and one dataset (the multiplicity correction above is the only protection). One random `t` per curve. Primes 53 to 97 only. `kappa` extrapolated, so S1 mixes the label
rule with the status. Row-level Fisher p-values for `p`-features are anti-conservative. The necessary condition for `l`-Lagrangians is eigenvalue-level only; see B3.
The analyzer reads labels; it does not recompute them, and the labels share the instrument and its assumptions with `REPORT_CHI18.md`.

## Part B: could any known mechanism reach these curves?

Notation. `J = J(C)(F_p)` group of prime order `r = #J`. `P(x)` the Frobenius characteristic polynomial (degree 6, `P(1) = #J`). The two affine-type kernels are `K_1, K_2`.
"Derived" means I derived it here from stated facts and did not find it in a source; "memory" means recalled and not checked; "checked" means seen in a source during this study or in `LITERATURE_CHECK.md`.

### B1. Other `(2,2,2)` kernels, over `F_{p^k}`: DEAD for exponent 1

Derived. `J[2]` has 135 Lagrangians (`3*5*9`). Frobenius acts on `J[2]` through a 7-cycle on the roots of `f` (infinity fixed), an element of order 7, so each Lagrangian orbit
has size 1 or 7. `135 = 2 + 7*19`, so at least 2 are rational. Independent derivation: data show `P mod 2 = x^6+x^5+x^4+x^3+x^2+x+1 = (x^3+x+1)(x^3+x^2+1)` on 1000/1000 rows; the
two cubics are coprime, so `J[2] = V_1 + V_2` with `V_1 != V_2` irreducible, the only 3-dimensional submodules are `V_1, V_2`, and both are isotropic (the Weil pairing is Frobenius-invariant, which
identifies the dual of `V_1` with `V_2`, not `V_1`). Exactly 2 rational Lagrangians, matching the lab's "exactly two". All other 133 have field of definition exactly `F_{p^7}`.
A transfer needing points over `F_{p^7}` costs at least `p^7` against `p^{3/2}` for rho (derived arithmetic). Dead. Falsifiable test of this claim (not run): list the 135 Lagrangians at a toy `p` and
count Frobenius orbits; prediction 2 fixed and 19 orbits of size 7 for every row.

Corollary (derived): Smith pair-type kernels need a Frobenius-stable partition of the 8 Weierstrass points into pairs. In the odd model infinity is rational and no finite root is, so infinity
cannot be paired with a stable partner. Pair-type kernels never occur here, which is why the lab used affine-type kernels, and Smith's 18.57% [checked in `LITERATURE_CHECK.md`: a heuristic for
random curves] is irrelevant to this population.

### B2. Twisting: of the curve (DEAD) and of the codomain (the codomain is not the obstruction, the subgroup is)

Twisting the curve. `J(C^tw)(F_p)` has order `P(-1)`. In the data `#J` divides `P(-1)` on 0 of 1000 rows (as expected for a prime of size about `p^3` dividing a different number of that size).
`G` lives in the Frobenius-invariant part of `J(C)(F_{p^2})` and `J(C^tw)(F_p)` in the anti-invariant part; the groups are different and no map moves the discrete logarithm from one to the other. Smith's
complementarity (twist bits are complementary, the paragraph after Remark 4, [checked]) concerns `C` and `C^tw` together and gives nothing for `J(C)`. Dead, as `COVERAGE.md` section 4 already says.

Twisting the codomain (derived, and it corrects a sentence in `COVERAGE.md`). `COVERAGE.md` section 4 says a twist codomain "has no plane model over `F_p`, so Diem's line sieve has no `F_p`-lines".
That is imprecise. For a twist label, Serre's result [checked: LRZ Theorem 1.1.1, in `LITERATURE_CHECK.md`] says the quadratic twist `B^tw` of the codomain `B` is the Jacobian of a plane quartic `X` over
`F_p`; so `X` exists over `F_p`, has `F_p`-lines, and its Jacobian is `B^tw`. The obstruction is a different one: `Jac(X)(F_p)` has order `P(-1)`, coprime to `r` on the whole census, while
`B(F_p)`, which contains the image of `G`, is the `-1` eigenspace `{D in Jac(X)(F_{p^2}) : phi(D) = -D}` (`phi` = `p`-Frobenius of `X`). Relations produced by `F_p`-rational lines on `X` are relations in the
`+1` eigenspace `Jac(X)(F_p)`, where the `r`-part is trivial, so they carry no information about `G`. Falsifiable test (not run; needs a native quartic builder, the lab's is Python): at a toy `p`, for a twist-labelled
kernel, build `X` from the twist and check `#Jac(X)(F_p) = P(-1)` and `#Jac(X)(F_{p^2}) = P(1) P(-1)` up to the 2-part. A failure falsifies this paragraph.

### B3. Odd `ell` kernels: ALIVE, small coverage, harder evaluation

Facts from the lab (not re-derived): rational `ell = 3` Lagrangians with kernel field degree `<= 4` in 35 of 540 (about 6.5%) at `p = 1 mod 3` and 0 of 660 at `p = 2 mod 3` (`COVERAGE.md`, table).
Facts derived here: a rational Lagrangian `K` in `J[ell]` has `P = Q Q^dagger mod ell` where `Q` is the characteristic polynomial of Frobenius on `K` and `Q^dagger` has roots `p/lambda_i` (Weil duality).
Checking that necessary condition on the census gives 0.434 for `p = 1 mod 3` and 0.244 for `p = 2 mod 3`, so it is far from sufficient and it does not reproduce the lab's zero at `p = 2 mod 3`. I cannot reconcile
the two from the data; the lab's "theorem" may include a shape restriction (field degree, or a pairing constraint) that I did not use. It is a necessary condition only, and I do not claim an upper bound from it.
Geometric part (derived, standard): the locus of hyperelliptic Jacobians and products has positive codimension in `A_3`, so a generic codomain is geometrically a quartic Jacobian; the `F_p` criterion is again the `chi_18` square class, roughly one coin per kernel.
If the 6.5% were independent of twist-only status and each rational `l = 3` Lagrangian were a fair coin, the extra coverage is about `0.065 * 0.264 * 0.5`, below 1% of curves. The census shows no association between the `l = 3` necessary condition and twist-only status (A.3), which does not contradict independence.
Since `gcd(3^3, r) = 1` the two-point reduction still applies, but evaluation (P2) is harder than for `ell = 2` and the codomain model needs theta functions (Milio, `LITERATURE_CHECK.md`, odd `ell` only, [checked as an abstract and sections]).
Falsifiable test: native `J[3]` Frobenius module computation on the 264 twist-only curves at `p = 1 mod 3`; count curves with a rational Lagrangian and label their codomain. Prediction under independence: at most a few percent have one.

### B4. Extensions and Weil descent: DEAD for exponent 1, at best level with the existing 4/3

Over `F_{p^2}` every non-degenerate kernel gives a quartic Jacobian, because the `F_p` square class becomes a square in `F_{p^2}` (derived from the criterion [checked]; Smith's Prop 5 says the codomain is a Jacobian over
`F_q` or `F_{q^2}` [checked]). Diem's sieve over `q = p^2` has cost exponent 1 in `q`, that is `p^2`, against rho at `p^{3/2}` (derived arithmetic; Diem's `Otilde(q)` for plane quartics is [checked as an abstract]). Dead.
The only way to use the anti-invariant structure is to treat `B` itself as a 3-dimensional abelian variety over `F_p` and sieve with a one-dimensional factor-base curve (the image of `Q -> [Q - phi(Q)]` restricted to `x` in `F_p`).
Gaudry's index calculus for abelian varieties of dimension `n` is stated with heuristic exponent `2 - 2/n` [memory; a search summary of the abstract agrees, the paper itself was not opened], which is `4/3` for `n = 3`, the same as GTTD. So even a perfect
version of this descent would sit at the existing floor; it does not give exponent 1. Using the dimension-6 Weil restriction instead gives `5/3 > 3/2`, worse than rho (derived arithmetic from the same formula). Smith's descent for irrational trigonal
maps (31.13% instead of 18.57%, [checked in `LITERATURE_CHECK.md` from the slides]) is about pair-type kernels and so does not apply (B1 corollary). Falsifiable test of the 4/3 statement: measure relation yield and solving degree of the dimension-3 factor-base scheme
at toy sizes against `p^{4/3}`; a yield better than the formula would falsify "no gain". Not run.

### B5. Diem's split-line hypothesis: not the binding constraint

Diem's exponent-1 statement for plane quartics requires a line whose divisor splits into four distinct `F_p`-points [checked in `LITERATURE_CHECK.md`, abstract only, as is its note that our notes omitted it]. Heuristically a plane quartic over `F_p` has about
`p^2/24` such lines, so the hypothesis fails only for structurally poor quartics; at `p = 53` the Hasse-Weil bound `#X(F_p) >= p + 1 - 6 sqrt(p)` can be as small as 11, so toy sizes could fail it by accident. Asymptotically it holds with overwhelming probability, so it does not decide whether the
twist-only quarter is reachable: B2 shows the obstruction is the eigenspace, not the lines. Falsifiable test (not run): for the explicit quartics of the lab's 803 Jacobian-labelled kernels at `p <= 47`, count lines with four distinct rational points and report any quartic with none.

### B6. Iterating the rational edges of the isogeny graph: NOT DEAD, untested

Derived. Let `A` be any principally polarised variety in the `F_p`-isogeny class of `J` (the class is determined by `P`). `P mod 2` is squarefree, so `A[2]` is the same module `V_1 + V_2`, and by the argument of B1 every vertex has exactly two
rational `(2,2,2)` edges, one for `V_1` and one for `V_2`. The graph on rational `(2,2,2)` steps is 2-regular: a union of cycles through each vertex, with `J` on one of them. Because `P mod 2` is squarefree, `Z[F]` is maximal at 2, and in the language of ordinary abelian varieties
the two edges are the two primes `p_1, p_2` above 2 of the CM field, with `p_1 p_2 = (2)` and complex conjugation swapping them, so the walk along `p_1^k` is a sequence of isogenies with kernels `(Z/2^k)^3`, each kernel isotropic and coprime to `r`. Ordinary case only for that language [memory for
Brooks-Jetchev-Wesolowski, "Isogeny graphs of ordinary abelian varieties", ePrint 2016/947, which a search confirmed only as an abstract-level description: graphs of `l`-isogenies for absolutely simple ordinary varieties are volcano-like]; the census has `a_3 != 0 mod p` on 985 of 1000 rows, so 15 curves are not ordinary at toy size.

Why it matters. The target of a transfer need not be reached in one step. If the codomain `B_1` of `K_1` is a twist (not an `F_p`-Jacobian), its other neighbour `B_1'` (kernel `J[p_1^2]`, of type `(Z/4)^3`) can still be an `F_p`-quartic Jacobian; the same holds for `B_2'`. Under the model
"each new vertex is an independent fair coin, as the two neighbours of `J` are in the census (AGREE 0.507 [0.475, 0.538])", the chance that at least one of the two vertices at distance 2 is a Jacobian given twist-only is 3/4, and it tends to 1 with the number of steps. That would turn the 26% into about
`0.264 * 0.25 = 6.6%` after two steps and smaller afterwards (heuristic arithmetic under an untested independence model). Competing model: the label is a character of the ideal class (it changes by a fixed sign along each edge). Then labels along the cycle are determined by the label of `J` and two signs,
twist-only curves could stay twist-only for every step, and the route gains nothing. The census alone cannot separate the two: independent kernels and a character with `psi(2)` varying pseudo-randomly both give agreement near one half.

Costs and open problems. Every step needs the explicit isogeny on points (P2, open already), and for the second step the domain is a twisted quartic Jacobian `B_1`, with the same 2-torsion module as the quartic Jacobian `Jac(X_1)` (twisting by `-1` is trivial on 2-torsion), so the second step is an isogeny from a plane quartic Jacobian that I do not know to be available in the literature
(I did not search for it). It also does not remove the Diem hypothesis. The class group argument says nothing about the length of the cycle. No claim is made that the composite is cheap.

Falsifiable test (not run; needs a native codomain-label evaluator for a second step, which does not exist in `native/chi18`): for 20 to 50 twist-only curves at `p = 53`, compute the `chi_18` label at the two distance-2 vertices and compare with the independent-coin prediction (at least one Jacobian in 75% of curves) and the character prediction (0%
beyond what the first step already gave, or a fixed pattern). A rate near 0.75 supports the coin model, near 0 the character model. A cheaper partial test: whether any invariant predicts AGREE (A.3: none of 17 does, which is mild evidence against a simple character model, within the power limits above).

### B7. Status table

| Route | Verdict | Reason | Test that could overturn it |
|:--|:--|:--|:--|
| other `(2,2,2)` over `F_{p^k}` | dead (k = 7) | 133 Lagrangians have orbit size 7 | orbit count at toy `p` (B1) |
| Smith pair-type | does not apply | no stable pairing with infinity in odd model | none needed |
| twist the curve | dead | different group, order `P(-1)` coprime to `r` (0/1000) | none |
| twist codomain, line sieve on `X` over `F_p` | dead | sieve lives in `+1` eigenspace, `G` in `-1` | `#Jac(X)` check (B2) |
| anything over `F_{p^2}` | dead for exponent 1 | cost `p^2`; descent at best 4/3 | yield measurement (B4) |
| Diem split-line hypothesis | not binding | holds generically | line count (B5) |
| odd `ell` (3, 5, 7) | alive, under 1% heuristic gain | rare rational Lagrangians, harder P2 | `J[3]` Frobenius module on 264 curves (B3) |
| iterated `(2,2,2)` walk | alive, untested | two rational edges per vertex; label model unknown | distance-2 labels (B6) |

## What is not established

No new algorithm, no exponent, no speed. The data say nothing about primes above 97, other factorisation types of `f`, or labels under a different `kappa`. All derivations above are mine, unreviewed, and the literature items marked memory or "abstract only" were not read in full.
The `Gaudry` and `Brooks-Jetchev-Wesolowski` statements come from search summaries (sources: https://eprint.iacr.org/2004/073 and https://eprint.iacr.org/2016/947). Research-kb was not queried in this session.
