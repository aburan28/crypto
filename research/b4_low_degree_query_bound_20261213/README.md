# B4: the low-degree-query lower bound — desk attempt at the description-length / local-work extension (2026-12-13)

**What this is.** The desk step the atlas names for lead **B4** /
`LEAD-EXO-low-degree-query-lower-bound` (Tier B of the 2026-12-12 ledger,
`mythos-run-rho/LEADS.md`): "formulate and attempt a bound that charges the
test's description length or local work, not only queries" (atlas record,
recovered below). The ledger's framing — "a lower bound for algorithms
restricted to low-degree algebraic queries would convert the program's
empirical negatives into a theorem" — is answered here with a precise
resolution: the extension is attempted, its two candidate currencies are
analyzed, and the outcome is a named gap rather than a new bound.

**Classification.** Desk note. No compute, no new measurement, no PCC claim.
Every step is tagged `[derived]` (checkable from this text), `[measured]`
(a recorded repo/KB number, cited by path) or `[literature]`. Numbers quoted
from the repository stay `[pcc:unverified]`.

**Sources checked (KB).** research-kb revision
`d47bbc4827ae4884b5df841f6110b2f2` (last refresh 2026-11-20, lexical only).
Queries: "two x-queries free local work log up to sign GGM", "low-degree
algebraic query lower bound ECDLP description length", "H1 bound O(T^2/N)
T D p^(-1/2) polylog withdrawn", "LOWDEG-RANK rank check monomials
multipliers rank deficit two-term relation", "lowdeg rank check evaluation
matrix monomials encodings candidates full rank 39 cells". Accepted for the
lead record: `source:5e4bbe20aa262c90613d8befd6906ce8`
(crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-low-degree-query-lower-bound.yaml,
recovered through the KB because the on-disk YAML is vault ciphertext, VLT1,
ledger G4.2) and `source:a22c6a02b84bdfa1f94d76e9e616d6c2`
(the sibling lead `LEAD-EXO-coordinate-revealing-oracles`). The on-disk desk
report `docs/reports/ecdlp-leads-desk-20261104/low-degree-desk.md` is also
vault ciphertext; its content was recovered through the KB passages of the
lead record above. Readable primary sources in this checkout:
`research/lead_sweep_20261110/LEAD-EXO-low-degree-query-lower-bound/PROTOCOL.md`
and `RESULT.md` (the 2026-11-10 exact-rank re-derivation),
`research/prime_field_lead_assessment_20261107/atlas_survey.md` (A6) and its
`README.md`.

**Coordination.** Independent of the radix-vs-levels discriminator (A1/G3,
owned by another session), the B1 note (crypto#8052, merged) and the G2.3
note (crypto#8067, open). PR crypto#8098 on
`opencode/b4-lowdeg-query-bound-20261213`, conductor T-677.

---

## 1. The record, recovered

The atlas lead (KB source above) records the model and its history `[measured]`:

**Model.** The solver holds encodings of group elements, may add and compare
them, and may also ask whether `f(coordinates of X_1..X_t) = 0` for any `f`
of degree at most `D`, with no auxiliary variables. Scope note from the
record: small-x membership `x(P) < B` is a degree-B condition in this model,
so it enters only at `D ≈ B`, "where the bound below is weaker than sqrt(N)
for any useful B"; the lead "does not address index calculus on small-x
bases" and targets genuinely low-degree statistics (low-degree curves through
tuples, cross-ratios, bounded-degree relations among coordinates of related
points).

**H1 (withdrawn).** The original conjecture — a bound
`O(T^2/N) + O(T·D·p^(-1/2)·polylog p)` in terms of `D` — is withdrawn. It
fails whenever the degree-≤D monomials on `t` encodings `[b_i]Q` have full
rank: interpolation in free local work then answers "k ∈ S?" for any `S`.
The rank premise holds at p = 251–2039 (LOWDEG-RANK-20261104): full rank in
39 of 39 random-multiplier cells at monomials/candidates ≈ 2
`[pcc:unverified]`. The failure is only asymptotic: at those sizes the
attack costs 180–490 group operations, above sqrt N `[pcc:unverified]`.

**H1′ (the record carries this as a proof [pcc:unverified]).**

`Pr[success] ≤ (C(T_g + 2, 2) + Σ_j (Δ_j + t_j) + 1) / N`,

with `Δ_j = Σ_i (2 d_x + 3 d_y) b_i^2` the pulled-back degree of test `j`
(Bézout on E; desk note ecdlp-leads-desk-20261104). The record: "H1′ is
meaningful only for small multipliers." The single-point case (t = 1) is the
counting behind `LEAD-ICP-algebraic-membership-factor-base` (a degree-d locus
holds O(d) points); the multi-point step would need joint equidistribution of
adaptively chosen tuples `((a_i + b_i k)P)` — character-sum bounds of
Kohel-Shparlinski type, which the record marks as covering t = 1 only
[measured, record] (ANTS-IV, LNCS 1838, 2000, pp. 395–404).

**The full-rank attack.** If the degree-≤D monomials on the t encodings have
full rank N, interpolation in free local work makes each test answer
"k ∈ S?" for any S, and binary search finds k with `O(t·log N) + log2 N`
queries `[measured, record]`. Side thread: two-term multiplier relations
(`b_i = ±b_j` or `±2 b_j mod N`) account for about 70% of the rank deficits
seen below ratio 1.5; the rest are unexplained (round-2 check D2 and
validation) `[pcc:unverified]`.

**Sibling context.** `LEAD-EXO-coordinate-revealing-oracles`: "The GGM gives
no bound for this class. Two x-queries plus free local work give log_P Q up
to sign on any curve" (holant-h1-ggm-lemma-20261103 Lemma 3; KN-FIND-194294);
C_t and degree-D tests are non-simulable (KN-FIND-982fdf). The open question
is time-bounded advantage from coordinate access on prime-order prime-field
curves, "i.e. index calculus itself" (KN-OPEN-001) `[measured, record]`.

**2026-11-10 re-derivation (readable here).** The x-degree-basis evaluation
matrix of `L(D·O)` on the N−1 affine points of E(F_p) has rank exactly
`min(D, N−1)` — the known theorem that a nonzero function in `L(D·O)` has at
most D zeros — re-derived at p = 2039–4001, D ∈ {8, 16, 32, 48}, 12/12 cells,
controls passed
(`research/lead_sweep_20261110/LEAD-EXO-low-degree-query-lower-bound/RESULT.md`)
`[pcc:unverified]`.

---

## 2. The attempted extension: currency analysis

The atlas asks for a bound charging the test's **description length** or
**local work** instead of (or in addition to) the query count. This section
analyzes both currencies. Notation as in §1: `N` = prime order, target
`Q = kP`, solver makes `T_g` group operations and `s` algebraic tests; test
`j` is a degree-≤D polynomial `f_j` in the coordinates of `t_j` encodings
`[b_{j,i}]Q + [a_{j,i}]P`; its pullback `g_j` to E is a rational function
with pole order at O equal to `Δ_j = Σ_i (2 d_{x,i} + 3 d_{y,i}) b_{j,i}^2`
(x has pole order 2, y pole order 3 at O; multiplication-by-b pulls the
O-pole order back by b^2). A nonzero `g_j ∈ L(Δ_j·O)` has a zero divisor of
degree at most `Δ_j`, so at most `Δ_j` zeros on E — the single-test lemma
behind H1′.

### Observation 1 — H1′'s per-test charge is a loose a priori bound; description-length charging does not repair it [derived]

H1′ charges each test the a priori pole bound `Δ_j`. The actual zero count
can be far smaller: the pullback `x([b_1]Q) − c` has pole order `2 b_1^2`
but, for `gcd(b_1, N) = 1` (so multiplication-by-b_1 is a bijection of
E(F_p)), exactly `|x^{-1}(c)| ≤ 2` zeros — a per-test probability `2/N`,
independent of `b_1`, against H1′'s charge `2 b_1^2/N`. So H1′ is loose
per test, and the tight per-test quantity is the actual zero count, which is
test-dependent — no a priori currency sees it.

Description-length charging is not a repair. Let `L_j` be the number of
monomials in `f_j` and consider the DL-charged analogue of H1′,
`Pr[success] ≤ (C(T_g+2,2) + Σ_j (c·L_j + t_j) + 1)/N`. With `c = 1` it is
**false** for `s ≥ 3`: take the single test `f = x_1·x_2·…·x_s`
(`L_j = 1`, `t_j = s`, `gcd(b_i, N) = 1`, the `b_i` distinct); its pullback
zero set is the union of `s` size-2 sets, generically pairwise disjoint, so
the success probability against a random target is up to `2s/N`, while the
charge reads `c·L_j + t_j = s + 1`, giving `(s + 2)/N < 2s/N`. With the
correct constant the bound is true but trivial where it matters: each linear
factor `α·x_i + β·y_i + γ` of a factored test pulls back to a function with
pole order `≤ 3 b_max^2`, hence `≤ 3 b_max^2` zeros, so a degree-`D`
factored test has zero count `≤ 3 b_max^2·D = O(b_max^2)` independent of
`L_j`; a DL-charged bound valid for all tests needs `c ≥ 3 b_max^2·D`, and
at the attack's multipliers (Observation 2) that constant is `≈ N`, making
the bound trivial again. So the DL currency is either false (`c = 1`),
true-but-trivial (`c ≈ N`), or — in its tight form — test-dependent (the
actual zero count); it carries no useful information beyond H1′.

### Observation 2 — the full-rank attack is trivial in every query/DL-charged bound, and only work-charging can capture it [derived]

The full-rank attack of §1 runs `O(log N)` rounds; in round `i` it asks about
a set `S_i` with `|S_i| ≈ N/2^i` (halving). Two consequences:

1. **Degree currency.** The round-`i` test must answer "k ∈ S_i?" correctly,
   so its pullback zero set contains `S_i`: `Δ_i ≥ |S_i|` (zero count ≤ pole
   bound). Summing over the `≈ log N` rounds, `Σ_i Δ_i ≥ Σ_i N/2^i ≈ N`, so
   the H1′ bound `(C(T_g+2,2) + Σ_i (Δ_i + t_i) + 1)/N ≈ 1` — trivial. This
   is exactly the record's "meaningful only for small multipliers": full rank
   forces the multipliers (hence Δ) to be large, because the zero-set bound
   `Δ_i ≥ |S_i|` is what makes an informative test exist at all.
2. **Description currency.** The interpolant for `S_i` lives in a basis of
   ≈ 2N monomials (the record's "monomials/candidates ≈ 2") and generically
   uses them all, so `L_i ≈ 2N` per round and `Σ_i L_i ≈ 2N log N` — any
   DL-charged bound is also trivial (≈ 2 log N) for the attack. A bound
   charging only the solver's *strategy* description (the halving rule,
   `O(log N)` bits per round) would be false: the attack succeeds with
   probability ≈ 1 on `O(log N)` queries.

So no query-charged or description-charged bound can be both true and
non-trivial for the full-rank attack. The attack's real cost is concentrated
in **construction** — the interpolation that produces each round's test
(`≈ N^ω` field work per round: a rank-N system over an ≈ 2N-monomial basis;
at toy sizes the recorded cost is 180–490 group operations, above sqrt N).
A bound that charges construction work is the only currency that captures
it — and proving such a bound requires showing that each adaptive round
needs a fresh high-degree interpolant, which requires the round's set `S_i`
(not chosen adversarially in the solver's favor) to be equidistribution-
resistant: the joint character-sum question for adaptively chosen tuples
`((a_i + b_i k)P)` with `t ≥ 2`, which Kohel-Shparlinski does not cover
(t = 1 only, per the record).

### Conclusion of the attempt [derived]

The atlas next-step resolves negatively with a precise diagnosis: H1′'s
per-test charge is a loose a priori pole bound whose tight version is
test-dependent (Observation 1); description-length charging is either false
or trivial (Observations 1–2); local-work charging is the only currency
that captures the full-rank attack, but it is a complexity statement no GGM
argument decides, blocked on t ≥ 2 joint equidistribution (Observation 2).
H1′ remains the only bound of the family with a recorded proof [pcc:unverified]; it is informative exactly
where the zero-set bound limits each test to `|S| ≤ Δ_j` "yes" points
(small multipliers) and trivial where the attack lives.

---

## 3. Bearing on the program's empirical negatives

The ledger's promise — the bound "would convert the program's empirical
negatives into a theorem" — is answered by scope, not by the bound itself:

- **Out of scope: the program's main IC negatives.** The model's own scope
  note excludes index calculus on small-x bases (small-x membership enters
  only at `D ≈ B`, where the bound is weaker than sqrt(N) for any useful B).
  So the recorded negatives — no IC arm with a fitted cost exponent below
  rho (`docs/status/IC_STATUS_REPORT_20261031.md` §3.2, as cited in
  `mythos-run-rho/LEADS.md` §A5); ENC-0.2 arms at 29–94× rho (LEADS.md §A5);
  the E′-engine check (P2/P4 failed as frozen, F4 cost neutral,
  `mythos-run-rho/LEDGER.md`) — are **not** convertible by this lead. They
  remain empirical, or conditional on the k-SUM conjecture via the sibling
  lead `LEAD-EXO-ksum-conjecture-s5-oracle` (its recorded next step: write
  the conditional reduction as a cost-model/literature obstruction).
- **In scope: low-degree coordinate statistics.** The family the lead does
  target — low-degree curves through tuples, cross-ratios, bounded-degree
  relations — is the `LEAD-EXO-coordinate-statistic-leakage` census
  (atlas A6: every structured additive statistic PGL_2-unstable; every stable
  multiplicative coset statistic at random level). *If* H1′ extends to
  t ≥ 2 (the character-sum gap), the null results of that census become
  theorems in scope; until then they stay empirical.
- **What would change the picture.** (a) t ≥ 2 joint equidistribution for
  adaptively chosen tuples — the named gap; (b) the optional exact-rank test
  the record lists: whether full rank persists at `t ≈ N^(1/D)` for D ≥ 3 at
  larger N, "where the query count would beat sqrt(N)/D" [pcc:unverified]. The LOWDEG-RANK
  instrument is vault ciphertext (KEY unavailable, G4.2); it must be
  recovered from the vault or re-stated as a fresh preregistered protocol
  before that test runs.

---

## 4. Verdict and ledger effect

- **B4 desk attempt: complete, negative resolution.** H1′'s per-test charge
  is a loose a priori pole bound (Observation 1); the description-length
  extension is either false or trivial (Observations 1–2); the local-work
  extension is blocked on t ≥ 2 joint equidistribution (Observation 2). The
  full-rank attack uses `O(log N)` queries but pays ≈ N^ω construction work
  per round — above sqrt(N) at every size measured — so it comes in under no
  query/DL-charged bound except by evading them.
- The lead stays `open_next_step` with the gap named: t ≥ 2 character sums,
  or a local-work model; plus the vault-recovery caveat on the optional
  rank test.
- `mythos-run-rho/LEADS.md` §B4 status updated accordingly. No GOALS.md node
  exists for B4 (Tier B lead without a goal-tree node), so none is created.
- No change to the rho-parity picture (B1, crypto#8052), the A2 verdict
  (G2.3, crypto#8067), or the G3 discriminator (owned by another session).

No PCC claim is minted; this is scoped desk currency-analysis over the
recovered atlas record and the readable sweep artifacts.