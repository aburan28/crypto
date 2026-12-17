# Assessment — the December 2026 AI-claimed number theory results

**Date:** 2026-12-16  ·  **Type:** read-only literature assessment  ·  **New measurements:** none

## 0. Scope and epistemic status

On 2026-12-13 John Baez posted a summary of claims published by OpenAI on
2026-12-11: AI-generated preprints asserting proofs of several long-open
problems in number theory, some reported as Lean-verified `[pcc:unverified]`. This note assesses
what, if anything, those claims imply for the work in this repository.

Every claim below is **an unverified external assertion** `[pcc:unverified]`.
No `PCC-*` id is minted here. Baez himself records that he is not sure the
underlying theory makes sense; the unifying framework ("arithmetic tensor
geometry") has no refereed exposition, the only introduction is itself
AI-written and is not recommended by the person citing it; and commenters
raised the possibility of a Lean exploit. Under this repository's standing
rule that sabotage is assumed, these are assertions with no standing, not
results.

**Bottom line: one of the seven claims touches this lab's work, and it changes
no exponent, no benchmark and no leaderboard row. Nothing in the pipeline
should be reorganised around any of this.**

## 1. The claims as reported

| # | Claim | Reported verification |
|---|---|---|
| C1 | $e+\pi$, $e-\pi$, $e\pi$, $e^e$, $\ln\pi$, $\ln\ln 2$, $\sin e$, $\pi^\pi$, $\pi^{\pi^\pi}$ are transcendental | consequence of C2 |
| C2 | Schanuel's conjecture | Lean reported |
| C3 | $e^{i\pi}=-1$ is the only nontrivial relation among $e,\pi,i$ (Terza 2008, conditional on Schanuel) | prior published work |
| C4 | abc conjecture, "effective" with a tower-of-twos threshold | Lean reported |
| C5 | $\zeta(3),\zeta(5),\zeta(7),\dots$ algebraically independent | — |
| C6 | Extended Riemann hypothesis for Dedekind zeta functions, via a Stepanov-method variant | — |
| C7 | $O(n^{9/4})$ multiplications for $n\times n$ matrix product, described in the post as a *lower* bound | — |

## 2. Bearing on this lab, claim by claim

| # | Bearing | Why |
|---|---|---|
| C1 | **none** | Characteristic-0 transcendence. ECDLP here is over $\mathbb{F}_p$ and $\mathbb{F}_{p^k}$. |
| C2 | **none mathematically** | As above. Of narrow *tooling* interest only — see §5. |
| C3 | **none** | As C1. |
| C4 | **none** | A threshold given by a tower of twos has no computational content at 256 or 1024 bits. The abc $\Rightarrow$ Szpiro route bounds discriminant against conductor asymptotically over $\mathbb{Q}$; the curve-selection question in `nist-curve-selection` is about curves over a *fixed* $\mathbb{F}_p$, which Szpiro does not address. |
| C5 | **none** | Analytic, characteristic 0. |
| C6 | **the only one that matters** | GRH is load-bearing in at least two places here. See §3. |
| C7 | **thin channel, not a lever** | See §4. |

## 3. C6 — ERH for Dedekind zeta functions

### 3.1 Where GRH is currently load-bearing in this repository

`GRH` appears 164 times across `docs/` and `research/`. Two uses are
substantive rather than bibliographic:

1. **The Jao–Miller–Venkatesan expander bound.**
   `research/class_group_bridge_lemma_20261202/THEORY.md` (row `GRH` of the
   hypothesis table, and §"Under GRH") takes from JMV that with
   $B=(\log|D|)^{2+\delta}$, every class is a product of $O(\log|D|)$ primes
   of norm $\le B$, giving $O(\log|D|)$ oracle calls of degree $\le B$ plus
   $2\lceil\log_2 r\rceil$ group operations. The same dependency is recorded in
   `docs/ic/RESEARCH_ISOGENY_CONDUCTOR_GAP_20261007.md` (horizontal isogeny
   graph is an expander, so ECDLP is random self-reducible within a fixed
   endomorphism ring) and cited in
   `research/split_prime_ecdlp_20261107/README.md`.
   The note's own §"Known gaps" item 5 records that Cor. S2's GRH smoothing
   step is **unpriced**, and that the *unconditional* variant instead needs
   degrees of order $\sqrt q$.

2. **The P-256 class number interval.** `docs/guides/P256_PROPERTIES.md`
   quotes $123.74 \le \log_2 h \le 131.54$ under GRH
   (Lamzouri–Li–Soundararajan 2015), against a Euler-product estimate
   $\log_2 h \approx 126.87$ truncated at $10^7$.

### 3.2 What a proof would and would not change

**Would:** remove the hypothesis. The JMV smoothing bound becomes
unconditional, so the $(\log|D|)^{2+\delta}$ degree bound no longer needs its
asterisk and the $\sqrt q$ unconditional fallback is no longer the honest
statement to fall back to. The P-256 interval becomes an unconditional bound.
For the Lean formalisation objective in the endomorphism/isogeny thread, a
GRH-free statement is materially cleaner to formalise than a conditional one.

**Would not:** change any exponent, any measured cost, or any row. Conditional
complexity results already assume GRH and already state their complexity;
discharging the hypothesis does not reduce any measured cost. Specifically:

- No `benchmarks/` record, IC leaderboard row or matched-rho band moves.
- The bridge lemma's **lower** bound does not use Cor. S2 at all
  (`THEORY.md` §"Known gaps" item 5), so it is untouched either way.
- The GRH dependency is classified in that note's own hypothesis table as
  **"overhead only"**. Removing an overhead-only hypothesis leaves the result
  where it was.

In short: this is hypothesis discharge, not a cost reduction, and it is confined to
the expander/class-number scaffolding rather than to any relation-finding,
Gröbner, or linear-algebra phase.

### 3.3 Scope caveat

ERH for Dedekind zeta functions is not literally the same statement as the GRH
that JMV and Lamzouri–Li–Soundararajan invoke, which is GRH for Hecke
characters of imaginary quadratic orders. For an abelian extension $K$,
$\zeta_K$ factors as $\prod_\chi L(s,\chi)$ over the characters of
$\mathrm{Gal}(K/\cdot)$, and a zero of any factor is a zero of the product, so
ERH for $\zeta_K$ across the relevant ring class fields does deliver RH for the
abelian $L$-functions appearing there — which is what these two applications
need. It would **not**, without Artin's conjecture, deliver GRH for general
non-abelian Artin $L$-functions. Any future result here that reaches for a
non-abelian case does not get to cite C6 even if C6 is real.

## 4. C7 — matrix multiplication

As reported, $O(n^{9/4})$ is called a *lower* bound, which is a category error:
$O(\cdot)$ is upper-bound notation. Both readings are suspect and neither helps
much here.

- As an **upper** bound, $n^{2.25}$ would sit below the current $\omega\approx2.371$
  and be a major advance — but fast dense matrix multiplication is already not
  what this lab's linear-algebra phase uses.
- As a **lower** bound, $\Omega(n^{9/4})$ would be a far more extraordinary
  separation (the best known is around $2n^2-o(n^2)$) and would refute
  $\omega=2$.

Either way the index-calculus linear algebra here is **sparse**: cost is driven
by SpMV passes, as this lab's own records show (`docs/ACTIVE.md`, R3-L4:
Beckermann–Labahn $b=4$ Block Wiedemann cutting sequential SpMV passes
$5.07\times$–$5.90\times$, $1498\to254$ at $p=4099$) `[pcc:unverified]`. The one
genuine channel is that the Beckermann–Labahn / Berlekamp–Massey coefficient
step is dense polynomial-matrix arithmetic where $\omega$ does enter — but at
the dimensions in use the SpMV passes dominate, so a better $\omega$ is a
constant-factor question on a non-dominant phase. **Record it; do not chase
it.**

## 5. Verification posture

The reported Lean verification is the only part of this worth any of the lab's
time, and the concern is the same one raised in the post's comments: an
AI-generated Lean development can typecheck and still be worthless if it
introduces an axiom, leaves a `sorry` in a dependency, or exploits the
elaborator. The canary Baez suggests — see whether the same machinery also
derives $0=1$ — is exactly the shape of this repository's own
`tools/pcc/pcc.py canary`.

If anyone here wants to engage at all, the cheap bounded check is: pull the
claimed Lean artifacts for C2 and C4 and run an axiom audit
(`#print axioms <thm>`), looking for `sorryAx`, added axioms, or dependencies
that do not reduce to the standard three. That settles the question for this
lab's purposes without reading the mathematics, and it is a day's work at most.
Nothing else here warrants effort.

## 6. Recommended actions

1. **No pipeline change.** No lead, benchmark, leaderboard row, factor-base
   choice or solver choice is affected. Do not reopen any closed lead on this.
2. **Do not discharge any GRH hypothesis.** Every GRH-conditional statement in
   `class_group_bridge_lemma_20261202`, `RESEARCH_ISOGENY_CONDUCTOR_GAP_20261007`
   and `P256_PROPERTIES.md` stays conditional and stays labelled. C6 is an
   unverified assertion; treating it as discharged would be precisely the kind
   of unevidenced relabelling the success criterion excludes.
3. **Optional, bounded:** the axiom audit in §5, if anyone wants certainty.
4. **Carry the scope caveat forward.** If a future result here is conditional on
   GRH for a *non-abelian* Artin $L$-function, note in that result that C6 would
   not cover it even if real.

## 7. Sources checked

See [SOURCES.md](SOURCES.md). Research-kb was **unavailable in this runtime**
(no `research-kb` MCP server in session); the repository was searched directly
instead, and that substitution is recorded there.
