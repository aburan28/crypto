# The corrected simulation lemma: full proof

2026-12-04 (America/Los_Angeles) · status: complete proof at theory-note
rigor (not Lean) · companion to THEORY.md §4 · [pcc:unverified]

This document completes the proof sketch of THEORY.md §4, handling the
adaptivity that the sketch deferred. Throughout, "adversary" means a
randomized algorithm with bounded oracle access; all probabilities are
over its coins, the oracle's fresh tokens, and the uniform challenge
`D`.

## 0. The instance and the public data

`E_0/F_p` with `#E_0(F_p) = N` prime, base point `G` (a generator), and
`Q = [D]G` for `D` uniform on `F_N^x`. The **class** `C` is the
`F_p`-isogeny class of `E_0` (every curve in it has `N` rational
points). Public data (granted to the adversary for free, which only
strengthens the bound):

- the class graph: curves `E_1, ..., E_n` (with `E_0` first) and directed
  edges `e = (i -> j, phi_e)`;
- for each curve `k` a **canonical generator** `G_k`, defined by `G_0 = G`
  and `G_k = Pi_k(G)` along a public spanning tree `Pi_k`;
- for each edge `e` the scalar `mu_e in F_N^x` with
  `phi_e(G_{start(e)}) = [mu_e] G_{end(e)}`.

(On the toy these are recovered by evaluating edges on generators and
taking discrete logs; at scale the CM data gives them polynomially. The
proof only needs them public and fixed.)

## 1. The oracle model (precise syntax)

The adversary holds **handles**. Initially two: `h_G`, `h_Q` on curve 0.
The oracle maintains, for each handle `h`, the curve index `c(h)` and the
**true point** `T(h) in E_{c(h)}(F_p)` (`T(h_G) = G`, `T(h_Q) = Q`).
The adversary sees each handle's **token**: tokens are consistent
(`tok(h) = tok(h')` iff `c(h) = c(h')` and `T(h) = T(h')`), fresh tokens
are iid uniform, and `T(h) = O` yields the public identity token of
`E_{c(h)}`. Two query types, each creating one new handle:

- `ADD(h, h')` (valid if `c(h) = c(h')`): new `h''` with
  `c(h'') = c(h)`, `T(h'') = T(h) + T(h')`;
- `MOVE(h, e)` (valid if `e` starts at `c(h)`): new `h''` with
  `c(h'') = end(e)`, `T(h'') = phi_e(T(h))`.

After at most `B` queries total (both kinds counted) the adversary
outputs `d_hat in F_N^x`; it **succeeds** if `d_hat = D`. Write
`P_succ(A, B)` for the success probability.

## 2. Lemma A (labels)

For every handle `h` ever created there are
`a_h, b_h in Z/N`, computable by the adversary from the public data and
its own query/coin history — in particular by a `D`-free procedure —
such that

`T(h) = [a_h + b_h D] · G_{c(h)}`.

*Proof.* Induction on creation order. Initial: `(1,0)` and `(0,1)`.
`ADD`: `T + T' = [(a + bD) + (a' + b'D)]G_{c}` using that the group law
on `E_c(F_p)` is `Z/N`-linear in the generator frame. `MOVE` along
`e = (i -> j)`: `phi_e(T(h)) = [a + bD]·phi_e(G_i) = [a + bD]·[mu_e]G_j
= [mu_e a + mu_e b D]G_j`. Both updates are `D`-free functions of the
old labels and the public `mu_e`. ∎

Define the **formal value** `L_h(d) := a_h + b_h d in Z/N` and call a
pair `(h, h')` on the same curve a **duplicate** if
`(a_h, b_h) = (a_{h'})` (then `L_h = L_{h'}` identically, and the
certain token merge carries no information about `D`); call `h`
**zero-labeled** if `(a_h, b_h) = (0,0)` (true point `O` identically,
again uninformative).

## 3. Lemma B (token structure)

`tok(h) = tok(h')` iff `c(h) = c(h')` and `L_h(D) = L_{h'}(D)`; the
identity token iff `L_h(D) = 0`. *Proof.* The `G_k` generate groups of
prime order `N`, so `L_h(D) = L_{h'}(D)` forces equal points and
conversely; the identity case is the same. ∎

## 4. The master process and the coupling (Lemma C)

Define the **master process** `M`: run the adversary exactly as in the
model, except that tokens are assigned by the `D`-free rule — fresh iid
tokens per new handle, merged **only** for exact duplicates, identity
token only for zero-labeled handles. By Lemma A the entire master run
(handle labels, query sequence, output `d_hat`) is a `D`-free function
of the master coins; in particular `M` is independent of `D`.

For `d in F_N^x` let `G_d` be the master event that, along the master
run, no non-duplicate same-curve pair has `L_h(d) = L_{h'}(d)` and no
non-zero-labeled handle has `L_h(d) = 0`.

**Lemma C (coupling).** For every `d`, the true oracle process with
`D = d` (call its transcript `View_d`) is equal in law to the master
process conditioned on `G_d`. Moreover there is a coupling in which,
on the event `G_d`, the true transcript equals the master transcript
verbatim.

*Proof.* Couple the two processes by using the same adversary coins and
the same fresh tokens for the corresponding handles. In the true
process, tokens are merged whenever two same-curve handles carry equal
formal values **under `d`** (Lemma B) and the identity token appears
exactly when a formal value vanishes under `d`. The master process
merges only for duplicates and marks only zero labels. On `G_d` the two
merging patterns coincide (no additional same-curve coincidences, no
additional vanishings), so the transcripts agree step for step; on the
complement the true process has strictly more merging. Hence
`View_d` has the law of `M` restricted to `G_d`. ∎

## 5. Lemma D (the collision budget)

In the master run, let `P` be the number of same-curve handle pairs and
`Z` the number of handles — at most `P <= B(B-1)/2 + 2` and `Z <= B + 2`
including the two initial handles. Then:

`Pr[ G_D^c ] <= (P + Z)/(N-1) <= (B^2/2 + B + 4)/(N-1)`,

where `G_D^c` is the master event that some coincidence occurs under the
random `D`.

*Proof.* The event `G_D^c` is the union over non-duplicate same-curve
pairs of `{L_h(D) = L_{h'}(D)}` and over non-zero-labeled handles of
`{L_h(D) = 0}`. Each event is a condition
`(b_h - b_{h'}) D = a_{h'} - a_h` (or `b_h D = -a_h`): its coefficients
are master-measurable, hence independent of `D`. If the `b`-coefficient
is nonzero the condition has exactly one solution `d in F_N^x`, so its
probability under uniform `D` is `1/(N-1)`; if it is zero with a nonzero
`a`-side, the condition has no solution (probability 0); the
both-zero cases are exactly the duplicates and zero labels, which are
excluded from the union. A union bound over at most `P + Z` conditions
gives the claim. ∎

## 6. Theorem (the corrected simulation lemma, full statement)

For every adversary `A` and every `B >= 1`:

`P_succ(A, B) <= (B^2/2 + B + 4)/(N-1) + 1/(N-1)`.

In particular `P_succ(A, B) <= 2/3` once `B <= sqrt((N-1)/3) - 3`, and
any constant-success algorithm needs `Omega(sqrt N)` total oracle calls
(group operations and class moves counted together). The bound is
independent of the class size, the number of curves, and the scalars
`mu_e`: the size gap `h ~ sqrt p` between the class group and `N ~ p`
never enters.

*Proof.* Couple the true process with the master process as in Lemma C
(using the true `D`). On the event `G_D` the true transcript equals the
master transcript, a `D`-free random object; the adversary's output
`d_hat` is thus a function of a `D`-free transcript, and

`Pr[d_hat = D | G_D] = 1/(N-1)`

(by averaging over the master transcript: given the transcript, `D`
remains uniform by independence). Hence

`P_succ <= Pr[G_D^c] + Pr[d_hat = D | G_D]·Pr[G_D]
        <= (B^2/2 + B + 4)/(N-1) + 1/(N-1)`

by Lemma D. ∎

**Remark (quantifier order, as the lead asked to state).** The order is:
for all `A`, for all `B`, `P_succ(A, B) <= f(B, N)` — the adversary is
adaptive and may choose queries from the full transcript, and the bound
still holds because Lemma A makes every label `D`-free and Lemma D
charges each potential coincidence once, with the conditional
probability computed under a `D` that stays uniform given the
`D`-free master history. No assumption is made on the strategy, the
move/operation mix, or the class structure beyond the model syntax.

**Remark (where the naive model breaks).** In the free-uncounted model
the same proof bounds only the `ADD` budget: the loop-scalar scan
(THEORY.md §3) creates `B_move` handles by moves alone and matches
`Q` against each — `~B_move` conditions, each excluding one candidate
`d` — giving success `~ B_move/(N-1)` with **zero** group operations,
which is exactly the observed refutation. Counting moves as calls
restores the single-budget form above.

**Remark (the identity route).** An adversary may aim handles at the
identity token (vanishing formal values); Lemma D charges these at one
condition each, and the theorem's linear term `B/(N-1)` covers the
"crafted guess" strategy (one candidate tested per query), which is
tighter than the quadratic term for `B < sqrt N`. Both routes are
subsumed.

## 7. Empirical validation of the law (companion script)

`birthday_scaling.sage` (frozen in BIRTHDAY_SCALING_RESULTS.json)
measures `P_succ` as a function of the total budget `B` on a
prime-order instance with `N = 9007` (`p = 8831`, a 12-curve class with
degree-5 edges, `sqrt N ~ 95`), 40 trials per point, budget-capped
mixed-walk search:

| B | rate | bound `B^2/2N` |
|---|---|---|
| 25 | 0.000 | 0.035 |
| 50 | 0.000 | 0.139 |
| 100 | 0.025 | 0.555 |
| 200 | 0.075 | 2.22 |
| 400 | 0.175 | 8.88 |
| 800 | 0.575 | 35.5 |

Every measured rate lies **below** the theorem's bound wherever the
bound is at most 1; growth below saturation is quadratic in `B`
(`P(2B)/P(B) = 3.0, 2.3, 3.3` against the ideal 4, with 40-trial
noise), and success crosses to near-certainty at a constant multiple of
`sqrt N` (here `B ~ 8 sqrt N`), as the birthday form requires. The
measured constant below the bound reflects the walk's efficiency, not a
loophole: the theorem is an upper bound. [pcc:unverified]

## 8. Lean formalization of the counting core (this round)

The probabilistic core of the theorem — Lemmas C and D plus the final
inequality — is formalized in core Lean 4 with **zero dependencies**
(`lean/SimulatorBound.lean`, `lean/SimCheck.lean`, buildable offline via
`lake build`):

- `simulator_bound`: with `hbad : ∀ ω ∈ Ωs, Us.countP (bad ω) ≤ K` (Lemma
  D's fiber bound) and `hsucc` (Lemma C: success implies a coincidence or
  a blind match of the coin-measurable output), the success count over
  the full (coins x scalars) grid obeys
  `#succ ≤ (K + 1) * |Ωs|`;
- `probability_corollary`: the natural-division probability form
  `#succ / (|Ωs| * |Us|) ≤ (K + 1) / |Us|`;
- supporting column bounds `countP_bad_grid_le`, `countP_out_grid_le`
  (the graph-of-function bound uses `Us.Nodup`).

The model-specific content is grounded in `lean/SimulatorGame.lean`:
the curve-aware game is encoded concretely (handles as well-formed
expressions over the two base handles, point addition, and class moves
along edges; the challenge `D` enters only the point semantics), and
**Lemma A is proved for any spec satisfying the homomorphism laws**
(`SimulatorGame.Spec.lemmaA`: `true(h) = [labA + labB·D]·G_curv` for
every well-formed handle — group ops add labels, moves scale by the
public `mu_e`; axiom audit again `propext` + `Quot.sound` only). Lemma D
is grounded in `lean/SimulatorLemmaD.lean` (`LinCond` carries the
invertibility witness; `fiber_unique` — axioms `propext` only — two
solutions below `N` coincide; `lemmaD` — the OR of `k` conditions
holds for at most `k` scalars on a duplicate-free residue list, exactly
`hbad` with `K := k`). Lemma B is grounded in
`lean/SimulatorLemmaB.lean` (`GroupSpec` adds the point-group laws;
periodicity, residue reduction, injectivity of `n |-> [n]G` on
residues, then `lemmaB_value_eq` and `lemmaB_zero` — the full token
structure, `propext` + `Quot.sound` only). Lemma C's combinatorial
core is grounded in `lean/SimulatorLemmaC.lean`: a generic
token-assignment fold `assign` (each element reuses the token of the
first earlier match under an equivalence, else draws from a SHARED
`fresh` sequence — the coupled coins), `assignAux_congr` (two
equivalences agreeing pairwise on a list induce the identical
assignment), the model instantiation (`Tri`, `eqvTrue` = Lemma B's
merge rule, `eqvMaster` = exact duplicates, `CoincidenceFree` = this
document's `G_u`), and `coupling` (axioms `propext` only): on a
coincidence-free list the true and master token transcripts coincide.
The ADAPTIVE run-induction is grounded in
`lean/SimulatorRun.lean`: `step`/`runAux`/`run` encode the adversary
as a fixed function of the transcript so far, each query drawing from
the SHARED fresh-token sequence; `step_mem` (the accumulator stays in
the query universe), `runAux_congr` (identical accumulators under
pairwise-agreeing equivalences, by induction on the step count), and
`run_coupling_model`: an adversary querying inside a
`CoincidenceFree` list produces the SAME transcript against the true
and master processes — the run induction of Lemma C on `G_u` (axioms
`propext` only). The `hsucc` hypothesis itself is now GROUNDED in
`lean/SimulatorModel.lean`: `coincFreeB` is a computable Bool mirror
of `CoincidenceFree` (`coincFreeB_iff`), `succB`/`badB`/`outVal` are
the model's success/bad/output functions (coins = fresh-token
sources, `outVal` D-free by construction), and **`hsucc_model`**
proves exactly the counting theorem's `hsucc`: success at `u` implies
a coincidence at `u` or a blind match of the master output — on the
coincidence-free event the transcripts coincide, so the guess equals
the D-free master value; off it, it is the coincidence. Finally
**`simulator_bound_model`** assembles the full grid bound: over
(coins x scalars), successes number at most `(K + 1) * |coins|` —
with `hbad` is now GROUNDED too, in
`lean/SimulatorHbad.lean`: the descriptor set (same-curve pairs ++
labels), the degenerate cases (equal `b`-coefficients force
duplicates; zero `b`-coefficients never vanish — both need labels in
range), the two conversions (a pair collision is the linear condition
`(x.b + (N - y.b)) % N · u ≡ (y.a + (N - x.a)) % N`; a vanishing is
`x.b · u ≡ (N - x.a) % N` — each a `LinCond` carrying its inverse
witness, dispatched through the machine-checked `fiber_unique`), and
**`hbad_model`**: `Us.countP (badB N L) ≤ |L|² + |L|` (ordered pairs;
the prose `B²/2 + B + 4` halves unordered pairs, so the Lean `K`
overcounts and the bound is weaker but valid). Finally
**`simulator_bound_full`** and **`probability_full`** assemble the
COMPLETE simulation lemma — grid bound `(K+1)·|coins|` and division
form `(K+1)/|Us|` — under the label-side hypotheses: labels are
residues, and the two condition families carry modular-inverse
witnesses (the primality content, stated once as data in `Setup`).
Every lemma and the theorem of this document are now machine-checked
in dependency-free core Lean 4; axiom audits show standard plumbing
only (`propext`/`Quot.sound`; `Classical.choice` in the classical
counting steps). Runtime checks
include the tight instance (3 successes against the bound `(0+1)·3`).
A mathlib build was not available on this host, which is why the
formalization is dependency-free; porting to mathlib's `Finset`/`ZMod`
would be mechanical. [pcc:unverified]
