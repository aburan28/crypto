# Unconditional index calculus for ECDLP over prime fields: what can be proved (2026-11-29)

**Verdict: no break was obtained.** No deterministic algorithm with a uniform
saving `N^{1/2−δ}`, `δ > 0`, over all prime-order `E/F_p` is proved here, and
no subexponential bound is claimed. What follows separates (i) lemmas that are
proved, (ii) a barrier that rules out the standard certification route even
under the strongest hypotheses, (iii) conjectures, and (iv) failed approaches,
and names the precise obstacles. Every number is `[pcc:unverified]` (no pcc
claim filed; this is an analysis note, not a lab result, benchmark or
leaderboard row).

Owner goal text: `/goal` of 2026-11-29 (unconditional IC breaking generic
hardness over `F_p`). Tracking PR: isogeny-labs/crypto#5754.

## 0. Model, target, and the trivial parts

- **Model.** Word-RAM with `O(log p)`-bit words (equivalently multitape TM up
  to a `polylog p` factor, which the target suppresses). Field operations cost
  `M(log p) = O(log p · log log p)` bit operations; curve operations `O(1)`
  field operations.
- **Target.** Deterministic `A`, constants `C, c, δ > 0`, `p₀`, such that for
  all `p > p₀`, all `E/F_p` with `N = #E(F_p)` prime, all `P ≠ O`, `Q`:
  `T_A ≤ C (log p)^c N^{1/2−δ}`. Equivalently `s < 1/2` where `s` is the
  deterministic time exponent.
- **The "Q ∉ ⟨P⟩" verdict is free.** `E(F_p)` has prime order `N`, so it is
  cyclic and every `P ≠ O` generates it. Hence `Q ∈ ⟨P⟩ ⇔ Q ∈ E(F_p) ∪ {O}`,
  decided by evaluating the Weierstrass equation: `O(M(log p))`. Only the
  logarithm itself is hard.
- **Unconditional state of the art.** Shanks BSGS is deterministic with
  `O(√N)` group operations and `O(√N)` words: `s ≤ 1/2`. Shoup (EUROCRYPT'97)
  gives `Ω(√N)` only for *generic* algorithms. No non-generic lower bound beyond
  input length is known, so unconditionally `s ∈ [0, 1/2]`. Nothing in this
  note moves either end.

## 1. Proved lemmas

### Lemma 0 (Semaev degrees; exact)

`S_{m}` has degree `2^{m−2}` in each variable and is symmetric (Semaev 2004,
Thm. 1; for `m ≥ 3`). Recomputed here (`semaev_degrees.py` →
`semaev_degrees.json`): `S_3` per-variable degree 2, total degree 4; `S_4` per
variable 4, total 12, 439 monomials, symmetric under `x1↔x3`; `S_5` degree 8 in
`x1` after specialising `x2..x5, a = −3, b = 40` mod `q = 1000003`. So the
`m`-decomposition polynomial `S_{m+1}(x_1..x_m, x_R)` has degree `2^{m−1}` in
each unknown and total degree `m·2^{m−1}` (`S_3`: 4, `S_4`: 12, matching the
computation). The script builds `S_4` and `S_5` exactly by the split identity
of §3.1, `S_{j+k−2}(X, Z) = Res_Y(S_j(X, Y), S_k(Z, Y))`, so it also checks
that identity at `m = 4, 5`.

### Lemma 1 (m = 2: every target decomposes over a `p^{3/4}` interval; proved)

Let `p ≥ 5`, `E/F_p` any elliptic curve, `R ∈ E(F_p) \ {O}`, `I = {0,…,B−1}`
with `1 ≤ B ≤ p`, and
`D(R) = #{P ∈ E(F_p) \ {O, R} : x(P) ∈ I, x(R−P) ∈ I}`. With `L = 1 + ln p`,

    | D(R) − (B/p)^2 (N − 2) |  ≤  6 √p (L² + 2L).

*Proof.* Write `1_I(t) = Σ_h α_h e(ht/p)` with
`α_h = p^{-1} Σ_{t∈I} e(−ht/p)`; `α_0 = B/p` and, for `1 ≤ |h| ≤ (p−1)/2`,
`|α_h| ≤ 1/(p |sin(πh/p)|) ≤ 1/(2|h|)`, so `Σ_{h≠0} |α_h| ≤ L`. Then
`D(R) = Σ_{h1,h2} α_{h1} α_{h2} S(h1,h2)` with
`S(h1,h2) = Σ_{P ∉ {O,R}} e(f(P)/p)`, `f = h1·x + h2·(x∘τ)`, `τ(P) = R − P`.
`S(0,0) = N − 2`. For `(h1,h2) ≠ (0,0)`, `f` is a nonconstant function on `E`
whose poles are at `O` (order 2, iff `h1 ≠ 0`) and at `R` (order 2, iff
`h2 ≠ 0`), distinct because `R ≠ O`; pole orders `< p` exclude
`f = g^p − g + c`. Bombieri's form of Weil's bound (Bombieri 1966) on a genus-1
curve gives `|S| ≤ (2g − 2 + deg(f)_∞ + #poles)√p ≤ (0 + 4 + 2)√p`. Summing,
the error is at most `6√p((α_0 + L)² − α_0²) ≤ 6√p(L² + 2L)`. ∎

*Corollary 1.* `D(R) > 0` for every curve and every `R ≠ O` once
`B ≥ √6 · p^{3/4} (L + 1) · (p/(N−2))^{1/2}`, i.e. `B = Θ(p^{3/4} log p)`.
This is a genuine worst-case (every `E`, every `R`) decomposition guarantee,
not an average. The factor base `F_B = {P : x(P) ∈ I}` then has
`|F_B| = B + O(√p log p) = Θ(p^{3/4} log p)`, and any IC that computes the
logs of `F_B` needs at least `rank ≈ |F_B|` relation rows, so its cost is
`≥ N^{3/4 − o(1)}`: **exponent 3/4, worse than BSGS.** Full rank is not proved
here and is not needed for this conclusion.

*Census check (positive control on the derivation).* On every prime-order
isomorphism class (non-anomalous) for `p ∈ {101, 211, 503, 1009, 2003, 4001}`
(964 classes, all `R ≠ O`, `B ∈ {p^{0.5}, p^{0.6}, p^{0.75}, p^{0.9}}`), the
measured `max_R |D − main|` never exceeded 1.1 % of the Lemma-1 bound; it is
`0.2–2.5 √p` and scales like the Poisson fluctuation `√(main)`, not like `√p`
(figure, middle panel).

### Lemma 2 (counting necessity; proved)

If every `R ≠ O` is a sum of `m` elements of `F`, then `|F|^m ≥ N − 1`
(ordered tuples). If a fraction `θ` is, `|F| ≥ (θ(N−1))^{1/m}`. Trivial, but it
fixes the target regime: a saving needs `|F| = N^{1/m'}` with `m' ≥ 3`.

### Lemma 3 (linear-algebra cost; exact)

A relation matrix over `F_N` with `r ≥ |F|` rows and `≤ m + 1` nonzeros per
row: randomized Wiedemann/Lanczos uses `≤ 3|F|` sparse products, i.e.
`O(m |F|² M(log N))` bit operations. Deterministically, dense Gaussian
elimination costs `O(|F|^ω M(log N))` (`ω < 2.372`); I do not claim a
deterministic `Õ(|F|²)` sparse solver. At `|F| = N^{1/m}` the dense bound
`N^{ω/m}` is `< N^{1/2}` iff `m > 2ω`, i.e. `m ≥ 5`; the randomized sparse
bound `N^{2/m}` is `< N^{1/2}` for `m ≥ 5` too, and at the heuristic balance
`|F| = N^{1/(m+1)}` (§3) for `m ≥ 4`. This phase is not the binding obstacle.

### Lemma 4 (generic template; known)

An IC whose decomposition step touches the group only through group operations
and equality tests on encodings is a generic algorithm, so Shoup's bound
applies (`Ω(√N)`), and with `S` words of advice the Corrigan-Gibbs–Kogan bound
`S T² = Ω̃(N)`. In-repo statement and table: `RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` §1.
A saving therefore *must* use the integer structure of coordinates in `F_p`.

## 2. The completion barrier (why the certification route cannot work)

**Proposition 3.** Fix `m ≥ 2`. Suppose one certifies decompositions over an
interval factor base by completing the box count and bounding the exponential
sums on the variety `{(P_1..P_{m−1}) ∈ E^{m−1}}` with
`f = Σ h_i x(P_i) + h_m x(R − ΣP_i)`, *granting* optimal square-root
cancellation `|S| ≤ C_m p^{(m−1)/2}` for every nonzero `h` (a Deligne-type
statement that is **not** established here for `m ≥ 3`; it needs
nondegeneracy of `f` and is false for exceptional `h` in general — Fouvry–Katz
stratification). Then the main term `(B/p)^m · #E(F_p)^{m−1} ≈ B^m/p` exceeds the
error `C_m p^{(m−1)/2} L^m` only if

    B  ≥  p^{(m+1)/(2m)} · L · C_m^{1/m}      ( > p^{1/2} for every m ),

so `|F| ≥ N^{1/2 + 1/(2m) − o(1)}` and the IC template costs more than `√N`.
For `m = 2` this is exactly Lemma 1, proved; for `m ≥ 3` it is the best the
method could give. The census shows the *true* deviation is `≈ √(main)`, so
the heuristic densities are almost certainly right (§4, C1); the failure is in
what can be proved, not in what is true. Figure, right panel: necessary
`N^{1/m}` vs certifiable `N^{(m+1)/(2m)}`.

Replacing the interval by an algebraic set (a multiplicative subgroup
`H ≤ F_p^*`, the image of a low-degree rational map, roots of a sparse
polynomial) changes the character sums but not the barrier for
Weil/Deligne-type tools: square-root cancellation over the ambient `F_p^{m}`
gives error `p^{(m−1)/2}` against main term `|H|^m/p`. Sum–product estimates
(Bourgain–Glibichuk–Konyagin) beat `√p` for subgroups of size `p^ε`, but only
for *linear* equations in `H`; nothing comparable is known for the degree-
`2^{m−1}` equation `S_{m+1}(x, x_R) = 0` on `H^m`. That is open problem O1.

## 3. Approaches tested and why each fails to give the target

| approach | what fails | status |
|:--|:--|:--|
| Interval (small-x) factor base, `m = 2` | Lemma 1 proves coverage only at `|F| = p^{3/4}`; cost ≥ `N^{3/4}` | proved negative |
| Interval base, `m ≥ 3`, Semaev + completion | Prop. 3: certifiable `|F| ≥ N^{1/2+1/(2m)}` even granting Deligne | barrier |
| Interval base, decomposition as small-root problem of `S_{m+1}` (Coppersmith) | lattice reach falls short of IC needs by a factor in the exponent growing with `m` (`RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` §2.2, measured Probes A–C) | known negative |
| Gröbner/resultant solving of `S_{m+1}` over `F_p` | `F_p` has no proper subfield, so there is **no Weil descent**: the factor-base constraint is not polynomial of low degree, and the system has no finite-dimensional algebraic encoding of "x ∈ F" except a degree-`|F|` polynomial `Π(x − f)`; the only unconditional solving-degree bound (Macaulay/Lazard `Σ(d_i − 1) + 1`, needing no solutions at infinity, itself unverified here) costs more than enumeration | no unconditional bound |
| Algebraic factor bases over `F_p` (Petit–Kosters–Messeng 2016; Amadori–Pintore–Sala 2018), incl. split `S_3`/`S_4` systems with auxiliary variables (§3.1) | cost rests on degree-of-regularity / first-fall heuristics (Petit–Quisquater 2012) and the `T ≈ T′` assumption; experiments only to 22 bits, compared to Petit et al. rather than rho | conditional, and negative in practice |
| Weil descent / covers `C → E` over `F_p` | no subfield; a cover moves the problem into `J(C)/F_p` where the best IC is `Õ(p^{2−2/g})` (Gaudry, Diem, Enge–Gaudry), `≥ p` for `g ≥ 2` | negative (`2 − 2/g ≥ 1 > 1/2`) |
| Extension-field results (Gaudry 2009, Diem 2011/2013) | apply to `E/F_{q^n}` only; **not transported** to `F_p` (firewall respected) | out of scope |
| Hashed-factor-base tensor contraction (Akshima et al.) | conditional on an unproved contraction theorem (`research/prime_ic_lead_review_20261031/`) | conditional |
| In-repo machine-checked retry theorem (ACTIVE.md, `A = 0`, density `1/(6D)`) | its own record says it does not establish growing-arity subexponential cost; not re-audited here | not a break |

### 3.1 Split systems (auxiliary variables) for m > 3

In practice nobody hands `S_{m+1}` to a Gröbner engine for `m ≥ 3`: following
Faugère et al. and Petit et al., Amadori–Pintore–Sala (2018, §3.3) replace
`S_4(X_1..X_4) = 0` with `{S_3(X_1,X_2,Y) = 0, S_3(X_3,X_4,Y) = 0}`, and
`S_5 = 0` with `{S_3(X_1,X_2,Y) = 0, S_4(X_3,X_4,X_5,Y) = 0}`. In general a chain
`S_3(X_1,X_2,Y_1), S_3(Y_1,X_3,Y_2), …, S_3(Y_{m−2},X_m,x_R)` has `m − 1`
equations of degree 2 in each variable (total degree 4) in `2m − 2` unknowns,
instead of one equation of degree `2^{m−1}` per variable. Each auxiliary
`Y_j` is the x-coordinate of a partial sum. Adding the factor-base equations
`f_i(X_i) = 0` closes the system.

What this changes, and what it does not:

- **Solution set: unchanged.** Eliminating the `Y_j` gives back `S_{m+1}`
  (resultant identity, checked at `m = 4, 5` in `semaev_degrees.py`). Over
  `F_p`, the projection is onto exactly the decompositions with every partial
  sum in `E(F_p)`. Those are all of them, because partial sums of rational
  points are rational. So decomposition density, Lemma 1, Lemma 2 and the
  completion barrier (Prop. 3) are untouched: they are about which `R`
  decompose, not about how a solver finds the decomposition.
- **Solving cost: lower degree, still no proof.** The split system is much
  sparser, with lower degrees, and it is what makes the
  Amadori–Pintore–Sala / Petit et al. experiments feasible. But the
  factor-base equations `f_i` have degree `|F| = N^{1/m}`, so any Macaulay-
  or Lazard-type unconditional solving-degree bound is at least `|F|`. That
  costs at least `|F|^{ω}`-type work per relation attempt, which is more
  than enumeration. The paper says it plainly (§3.2): proving their
  assumption `T(E,m,V) ≈ T′(E,m,V)` "is a challenging issue", and their
  experiments only give it "heuristic evidence".
- **Their evidence does not reach the target.**
  - The experiments use `p` of 11–22 bits and `m ∈ {3,4,5}`.
  - Each figure is the worst of ten curves, each curve's figure being an
    average over ten instances. That is an average-case measurement on
    sampled curves, not a worst-case one.
  - The comparison is against Petit et al.'s system-solving time, not
    against rho. Their crossover table (`m = 3..8` against bit sizes
    `7, 14, 24, 37, 52, 70`) says where they beat Petit et al.
  - It is conditional on the same heuristic.

So the split trick is the right engineering for O2 (solving). It does not
touch O1 (density), and it does not turn C2 into a theorem.

**Measured (2026-11-30, [`split/`](split/README.md), in-house Rust F4, single thread):**
- **m = 3:** the S_3 chain is 2.0–2.8× *slower* than full S_4 on every ladder rung (b = 11–16). This
  meets the preregistered "split slower" rule.
- **m = 4:** the balanced S_3 tree is faster than full S_5. It meets the frozen "split faster" rule on
  b = 13–15 (quicker 4/4 each; median ratios 0.12, 0.08, 0.05). At b = 16 only the tree finishes (about
  30 s); full exceeds 12 GiB. Planted instances: tree 3.3–14× quicker.
- **Solver note:** `f4_fp` against msolve, like for like, is 1.8–2.9× apart with the same F4 trace;
  the difference is cache behaviour ([`f4_vs_msolve/`](f4_vs_msolve/README.md)).
- **Scope:** a constant-factor gain per attempt; O1, O2 and C2 are untouched. `[pcc:unverified]`

### 3.2 Balance

Relation collection vs linear algebra balance (heuristic, C1 assumed): a
random target decomposes with probability `≈ |F|^m/(m! N)`, so `|F|` relations
cost `≈ m! N/|F|^{m−1}` oracle calls; sparse linear algebra costs `≈ |F|²`.
Balancing gives `|F| = N^{1/(m+1)}` and total `N^{2/(m+1)} × (oracle cost)`:
`N^{1/2}` at `m = 3`, `N^{2/5}` at `m = 4`. Those exponents need *both* C1 and an
`N^{o(1)}` oracle; the oracle is precisely what is unavailable (in-repo
`research/m61_p25_ic_20261129/`: every group-generic `m = 4` oracle costs
`≳ p^{1/5}` per query, which restores `≥ N^{3/5}`).

## 4. Conjectures (not used as proved)

- **C1 (smoothness heuristic).** The number of undecomposable targets is
  `≈ N e^{−λ}`, `λ = |F|^m/(m! N)`. Census: mean uncovered fraction matches
  Poisson within sampling error for `m = 2, 3` at every `p` and `B` (table).
  The seven `m = 3` rows above `5 × e^{−λ}` each have 1–7 uncovered pairs
  `±R`; since `F = −F`, `D(R) = D(−R)`, so uncovered targets come in pairs and
  the per-curve count is not Poisson in `R` but in `{±R}` — not a structural
  anomaly. Strong empirical support; **not a theorem** for `m ≥ 3`.
- **C2 (degree of regularity / first fall).** Polynomial or `2^{O(m²)}`
  solving degree for Semaev decomposition systems (Petit–Quisquater 2012).
  Unproved; and over `F_p` there is no descended system for it to apply to.
- **C3 (algebraic factor base).** There exists an explicit `F ⊂ E(F_p)`,
  `|F| = N^{1/m}`, with provable decomposition density *and* an
  `N^{o(1)}`-time decomposition procedure. Nothing known.

## 5. Census (exhaustive, deterministic)

`census.py` enumerates every prime-order, non-anomalous isomorphism class
(`k`-family `y² = x³ + 3kx + 2k` and its quadratic twist, plus all `j = 0,
1728` twists) and every `R ≠ O`; `D_m(R)` is computed exactly by cyclic
convolution of `log_G(F_B)` in `Z/N`. No randomness: seed policy
`isogeny-labs/experiment-seeds/v1` is satisfied trivially (no PRNG; the
enumeration order is fixed and the output is a pure function of the prime
list). Raw rows: `census.json` (sha256 in §7); summary: `census_summary.md`,
`census_summary.json`; figure: `census.svg`; raw rows `census.json` are not tracked (artifact-store policy; regenerate with `census.py`, verify with `SHA256SUMS`).

Key rows (full table in `census_summary.md`):

| p | m | B | curves | worst `min_R D` | curves with an undecomposable R | mean uncovered | Poisson |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 4001 | 2 | 63 (`p^{0.5}`) | 456 | 0 | 456 | 0.596 | 0.601 |
| 4001 | 2 | 503 (`p^{0.75}`) | 456 | 18 | 0 | 0 | 4.7e-13 |
| 2003 | 3 | 45 (`p^{0.5}`) | 221 | 0 | 89 | 0.0045 | 0.0048 |
| 2003 | 3 | 96 (`p^{0.6}`) | 221 | 111 | 0 | 0 | 4.2e-18 |

Reading: below the counting threshold some target always fails on every curve
(no worst-case guarantee is possible there, Lemma 2); a little above it every
target decomposes on every tested curve — but "every tested curve at six small
primes" is evidence for C1, not a proof for all `p`.

![census](census.svg)

## 6. Strongest justified result and the precise obstacles

**Theorem (what is proved here).** For every prime `p ≥ 5`, every `E/F_p` and
every `R ∈ E(F_p) \ {O}`, the number of decompositions `R = P_1 + P_2` with
`x(P_i) ∈ [0, B)` is `(B/p)²(N − 2) + θ · 6√p((1+ln p)² + 2(1+ln p))`,
`|θ| ≤ 1` (Lemma 1). Consequently interval-factor-base index calculus with
worst-case-certified relations has factor base `Θ(p^{3/4} log p)` and cost
`≥ N^{3/4 − o(1)}`; and (Prop. 3) Weil/Deligne completion cannot certify any
`m`-term interval base smaller than `N^{1/2 + 1/(2m)}`.

**No break.** The unconditional deterministic exponent remains `s ≤ 1/2`
(BSGS), with no proved `δ > 0` and no subexponential bound.

**Obstacles, precisely:**

- **O1 (density below the square-root barrier).** Prove that for some fixed
  `m` and an explicit `F ⊂ E(F_p)` with `|F| ≤ N^{1/2−δ}`, *every* `R` (or every
  `R` in an explicit deterministic sequence `a_iP + b_iQ`) has an
  `m`-decomposition. Character-sum methods stop at `N^{1/2+1/(2m)}`; a proof
  needs sum–product-type cancellation for the Semaev variety, which does not
  exist.
- **O2 (finding decompositions in sub-enumeration time).** Even granting O1,
  find a decomposition in `N^{o(1)}` (or `≪ |F|^{m−1}`) deterministic time.
  Over `F_p` there is no Weil descent; a provable degree-of-regularity /
  first-fall bound for `S_{m+1}` restricted to `F` is unknown; small-root
  lattices fall short.
- **O3 (rank and derandomization).** Prove that the deterministic relation
  sequence reaches rank `|F|` and charge a deterministic sparse solver
  (Lemma 3). Secondary: open but not binding while O1–O2 stand.

## 7. Reproduce, sources, provenance

```
cd research/unconditional_ic_fp_20261129
python3 semaev_degrees.py > semaev_degrees.json      # ~1 min (sympy)
python3 census.py 101,211,503,1009,2003,4001        # ~3 s, writes census.json
python3 summarize.py && python3 figure.py
sha256sum -c SHA256SUMS
```

Development check on the shared container only; no benchmark, no timing
claim, no isolab run (none is warranted: the deliverable is a proof and an
exact enumeration).

**Sources checked.** research-kb MCP, ecdb and the lead atlas were not
reachable from this runtime (no such tools in the session); recorded as a gap.
In-repo records read: `RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md` (§0–§2),
`research/first_fall_closure_20261111/README.md`,
`research/prime_ic_lead_review_20261031/README.md`, `docs/ACTIVE.md` (the
prime-order machine theorem lane and `research/m61_p25_ic_20261129/`).
Literature (cited from standard statements, not re-fetched): Shoup 1997;
Semaev 2004; Bombieri 1966 (exponential sums on curves); Gaudry 2009; Diem
2011, 2013; Petit–Quisquater 2012; Petit–Kosters–Messeng 2016;
Amadori–Pintore–Sala 2018; Corrigan-Gibbs–Kogan 2018;
Bourgain–Glibichuk–Konyagin 2006; Fouvry–Katz 2001.
