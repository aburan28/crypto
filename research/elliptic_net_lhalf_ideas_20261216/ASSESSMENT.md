# Assessment: the elliptic-net L[1/2] ECDLP preprint (Zhang, 2026-12-16)

Date: 2026-12-16. Runtime: OpenCode, session `ses_d82e07892ffeNqDKilxH8hLjN5`,
Conductor T-920. Scope: a reading of the imported preprint
(`research/elliptic_net_lhalf_20261216/upstream/`, Hexagon 2612.02490v1,
upstream tags `ec-dlog-sqrt12-v1`, `ec-dlog-lean-v1`) against the lab's
earlier elliptic-net and EDS record, with one new finite check (Lemma 6.1).
Everything here is a reading plus toy computation; nothing is a verified
claim. [pcc:unverified]

## 1. What is claimed, and what the evidence actually covers

| Claim | Statement | Evidence offered upstream | Independently checked here |
|---|---|---|---|
| Theorem 1.1 | some fixed deterministic single-tape TM solves ECDLP over every explicit finite field in worst-case time `L_q[1/2, c]`, `c > 0` existential; a second machine also returns `ord(P)` | 522-module Lean 4 development (`lean/ec-dlog-lean/certified`), build record lists only `propext, Classical.choice, Quot.sound` for `ECSolve.elliptic_discrete_logarithm` | **no** — the toolchain (Lean 4.30.0-rc2) is installed but the pinned Mathlib (`5450b53e`) is not cached locally; only the specification file was read (section 3) |
| Theorem 1.2 | the sphere/elliptic-net algorithm runs in `L_q[1/2, sqrt 12]` | mathematical proof, Sections 3–10 and Appendix A; conditional Lean supplements (clock algebra, tape locality); "seven groups of checks" that are explicitly *not* an implementation | Sections 3–4 (gate and sphere isolation) reproduced by the lab's Rust port (#8444); Lemma 6.1 instance-checked here; Sections 5, 7–10 and Appendix A untested anywhere |

Provenance as stated upstream: primarily AI-generated (OpenAI Codex); "no
part has been both checked and understood by a human". The same pipeline
released, within one week, a deterministic `L[1/2, 2 sqrt 6]` finite-field DLP
(Dec 13), a deterministic *polynomial-time* `F_{2^n}` DLP (Dec 14, `O~(n^14)`)
and the present ECDLP results (Dec 15–16). Each of these alone would be a
major result; the binary-field one exceeds the rigorous quasi-polynomial
state of the art (Kleinjung–Wesolowski). That is a reason for a strong prior
against, not a refutation. [pcc:unverified]

## 2. The architecture as read (six stages)

The algorithm never solves a polynomial system; it *sums* an exponentially
large weighted sum and evaluates that sum by algebraic degeneration. [pcc:unverified]

- **S1, gate (§3).** For the rank-2 net on `(P, Q)` and the index
  `v = (i, -1)`, the regularized telescoped weight `Omega(v)` is nonzero
  exactly when `[i]P = Q` (Prop. 3.2), in every characteristic, with the
  division-polynomial quotient `C_{b,v}` regularized through its zeros.
  Elementary; reproduced in Rust (#8444, 1293 toy checks upstream).
- **S2, sphere isolation (§4).** Candidate logarithms are written as
  `i = C + sum_j B^j x_j` with balanced digits; the balanced expansion is the
  unique shortest representation (Lemma 4.1), so a sum of `Omega` over the
  sphere `||x||^2 = J` around a suitable center has exactly one nonzero term
  for the solution; digits are then peeled off by restricting one coordinate
  at a time. Elementary; reproduced in Rust.
- **S3, reindexing (§4.3).** Columns `B^j e_1`, `Y^j e_2` (about `sqrt n` of
  them) rewrite every net index so that its `l1`-norm is at most
  `Y * 2^{O(sqrt n)}`, with `log_2 Y = X_n / sqrt 12`. The net value at such an
  index is a polynomial of degree `O(s^2 H^2) ~ Y^2` in the coordinates of the
  `s = O(sqrt n)` base points (Lemma 3.1). The sphere sum therefore becomes a
  polynomial `G(S)` of degree `K <= Y^2 * 2^{O(sqrt n)}` in one deformation
  parameter (eq. (5.K)). Plausible on paper, untested.
- **S4, nodal degeneration (§5).** A one-parameter family `E_S` moves the
  input curve and all base points to the nodal curve `y^2 + xy = x^3` at
  `S = 0`; there the curve is a Tate curve over `k[[S]]`, every net value is
  `(units)^{quadratic in v} * Theta(Z_v, t)` with integer-coefficient theta
  series (eqs. 5.tatenet / 5.tatequot), and `G mod S^{K+1}` is computed from
  `2^s` branch sums by two-point interpolation in each ordinate. This is the
  genuinely new idea relative to everything the lab has recorded (section 4).
  Untested.
- **S5, shells and lifting (§6–7).** Large geometric indices are expanded in
  redundant digits; Lemma 6.1 ("common weights") supplies rational weights so
  that one quadratic constraint per level replaces coordinatewise boxes; the
  weights' denominators are cleared and division by the characteristic is
  postponed to interpolated low coefficients over `Z/p^{e+1}`. Lemma 6.1 is
  now instance-checked (section 5); the rest is untested.
- **S6, arithmetic (§8–9, Appendix A).** At each of `~Y^2` interpolation
  nodes the separated sum is reconstructed as an integer through auxiliary
  primes; residue tables are expanded by finite Fourier inversion into at
  most `Y^4 * 2^{O(sqrt n)}` frequency tuples; each tuple is a lattice
  Gaussian sum with rational quadratic phase and at most `d` sharp interval
  restrictions in dimension `s = O(sqrt n)`, claimed at `2^{O(s)} n^{d/2}`
  bit operations and polynomial precision. This is the most delicate part and
  carries the constant: `Y^6 n^{d/2}` is the binding term at `d ~ sqrt(12 n /
  log n)`.

## 3. The Lean statement of Theorem 1.1, as read

`certified/ECSolve/Specification.lean` (98 lines) defines: bit codes for the
prime, modulus, curve coefficients and points; `correct D z` as the least
`j` with `j • D.P = D.Q` in Mathlib's `WeierstrassCurve.Affine.Point` group,
or `none`; `halts` over Mathlib `TM0.Machine` on a single tape starting in
state 0 and ending with exactly the output word on the tape; `rate t c` as
`log (t q) / sqrt(log q * log log q) -> c` together with the eventual bound;
`SearchAt c` as existence of finite alphabet and state counts, one fixed
machine and one clock `t` uniform over all `CurveInput`. `CurveInput`
carries the presentation, the curve, `W.Δ ≠ 0` and the two points; the
irreducibility and primality promises are `Prop` fields and cannot leak to
the machine. Nothing in the specification looked like a definitional trap on
this reading, and the recorded axioms are standard. The decisive remaining
step is a local rebuild (Idea I1 in `IDEAS.md`); until then the theorem is a
build log, not a checked result. [pcc:unverified]

## 4. Relation to the lab's earlier no-go results

None of the lab's recorded negative results covers the mechanism of S4.

- Lauter–Stange (SAC 2008): EDS problems are subexponential iff ECDLP is.
  An equivalence, so it neither supports nor excludes an `L[1/2]` algorithm
  built on nets (`RESEARCH_ECDLP_STATE_OF_THE_ART.md` §8.4).
- `RESEARCH_EDS_RESIDUE.md`: Legendre-symbol statistics of EDS values are
  "information-tight but algorithmically inert". That is about residues and
  their finite statistics; S4 uses exact algebraic values summed over the
  index with a degeneration, not residues.
- `KN-FIND-002` (GGM simulability of an elliptic-net oracle) and Shoup's
  bound: inapplicable, since the algorithm uses coordinates and curve
  coefficients explicitly (the paper says so, §1.3).
- `EXP-NET-001` (Somos-collision sieve, random-oracle-equivalent): a
  collision/statistical mechanism, not summation.
- Semaev/summation polynomials: the lab's note already records that index
  calculus via nets is equivalent to Semaev's systems; S4 does not solve a
  system at all. See PR #8504 for the precise relationship.

So the lab's prior "no advantage over generic `sqrt n` on prime fields"
rests on the failure of statistical and system-solving mechanisms; the
summation-by-degeneration mechanism has simply not been examined. That is
exactly why it deserves a targeted toy test rather than dismissal or
acceptance. [pcc:unverified]

## 5. New finite check: Lemma 6.1 (common weights)

`shell_weights_check.py` enumerates `a_j(z) = #{(v,w) in Z^{2h} : v + A w = z
(mod B), |v|^2+|w|^2 = j}` exactly and tests solvability of
`sum_j c_j a_j(z) = 1` for all `z` (transcript in `shell_weights_transcript.txt`):

| A | B | h | H_h (lemma) | distinct label rows | consistent | least H that works | exact rational solution |
|---|---|---|---|---|---|---|---|
| 2 | 5 | 1 | 33 | 2 | yes | 1 | `c_0 = c_1 = 1` |
| 2 | 5 | 2 | 66 | 3 | yes | 2 | `c_0 = c_2 = 1` (paper's `1, -15, 1/3` also verified on all 25 labels) |
| 2 | 5 | 3 | 100 | 4 | yes | 3 | `c_0=1, c_1=2, c_2=-1, c_3=1` |
| 4 | 17 | 1 | 385 | 5 | yes | 5 | support `{0,1,2,5}`, all weights 1 |
| 4 | 17 | 2 | 770 | 15 | yes (3 primes) | 10 | not computed exactly |
| 6 | 37 | 1 | 1825 | 10 | yes | 13 | support `{0,1,2,4,5,8,9,13}`, all weights 1 |
| 6 | 37 | 2 | 3650 | 55 (rank 54) | yes (3 primes) | 40 | not computed exactly |
| 8 | 65 | 1 | 5633 | 17 | yes (3 primes) | 29 | not computed exactly |

Findings. (i) The lemma holds at every instance tried, so the Weil
representation / valence-formula argument is not contradicted at small
parameters. (ii) The structure is much simpler than the proof suggests: the
row `a_.(z)` depends on `z` only through a small orbit type (2–55 distinct
rows against `B^h` labels), because the lattice `{v + A w = 0 mod B}` is the
ideal `(A - i)` in `Z[i]` and `A^2 = -1 mod B`. (iii) The truncation `H_h =
floor(h N_0^2 / 12)` is far from tight: the least working `H` is of order
`B` to `B^{1.3}`, not `B^2`. This only touches `2^{O(sqrt n)}` factors (table
lengths `m_i + 1`), so it changes no exponent and no constant in Theorem
1.2; it does make the shell step cheaper in any implementation. [pcc:unverified]

## 6. Risk ranking: where a flaw would most likely hide

1. **Appendix A and §9 (highest).** The claim that an `s`-dimensional lattice
   Gaussian sum with rational quadratic phase is computable to polynomial
   precision in `2^{O(s)} * poly` time, and that `d` sharp interval
   restrictions cost `n^{d/2}`. For a Siegel-reduced imaginary part the
   number of lattice terms needed for `P` bits of precision is generically
   `P^{O(s)}`, i.e. `n^{O(sqrt n)}`, which is itself `L[1/2]`-sized; the
   doubling recursion of §A.1 and the "one recursive child per level" device
   are what the paper offers against this, and they are untested. If this
   step costs `n^{O(sqrt n)}` instead of `2^{O(s)}`, the exponent `1/2`
   survives but `sqrt 12` does not. The analytic extrapolation in ε (§9.2,
   Lagrange weights of total size `2^{10 l_0}` compensated by `P = 16 l_0`
   bits) is numerically brutal and should be exercised.
2. **§5 with §7.** Polynomiality and degree of `G(S)`, correctness of the
   branch interpolation `G = sum_eps W_eps H_eps`, and the shared-lift rule
   over `Z/p^{e+1}`; a toy end-to-end (Idea I2) would catch an error here at
   negligible cost.
3. **§10 and the single-tape accounting** (formal gaps G8–G10 of #8448).
   Affects only the constant.
4. **§6, Lemma 6.1.** Now instance-checked; low risk.
5. **§3–4.** Reproduced; negligible risk.

Nothing read here refutes the exponent. The explicit constant `sqrt 12` is
fragile. The appropriate posture is: treat as unverified, run the two cheap
decisive checks (Lean rebuild; §5 toy), and do not build further theory
(cost frontiers, genus-2 extensions) on top until one of them passes.
[pcc:unverified]

## 7. Sources checked (KB)

`research-kb` queries on 2026-12-16 (`elliptic nets ECDLP elliptic
divisibility sequences discrete logarithm`; `elliptic net algorithm fails / no
speedup / equivalence hardness ECDLP`; `ecdlp-net novel algorithm net ranks
periodicity`; `summation polynomials elliptic nets Frobenius-Stickelberger`)
returned `crypto:research/notes/cm-isogeny/RESEARCH_EDS_RESIDUE.md`,
`crypto:research/notes/ecdlp-general/RESEARCH_ECDLP_STATE_OF_THE_ART.md`
(§8.4), `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-elliptic-net-eds.yaml`,
`crypto-autoresearcher:knowledge/findings/KN-FIND-002.md` (via the lead),
`crypto-autoresearcher:experiments/EXP-NET-001/analysis.md`,
`crypto-autoresearcher:knowledge/literature/KN-LIT-018.md`,
`crypto:research/notes/ecdlp-general/fs_wronskian_corrective_20261205/REVIEW.md`.
The KB catalog predates the preprints; the imported paper and its Lean
sources are the primary sources. The lab's own follow-ups #8446 (constant
frontier), #8447 (genus-2 obstruction) and #8448 (Lean bridge, gaps G1–G11)
were read from their branches. [pcc:unverified]
