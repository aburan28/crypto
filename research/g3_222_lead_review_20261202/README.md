# Independent review: genus-3 affine-(2,2,2) isogeny-on-points lead

2026-12-02. Read-only review of `research/g3_affine_isogeny_points_20261202/`
(the "lead"). Nothing in the lead's directory was edited or run. Every number
here is `[pcc:unverified]`: one session, no independent replay, no pcc claim.
Toy and public parameters only. This note makes no speed or exponent claim.

**Ownership.** The lead is owned. It is the open line in `docs/ACTIVE.md` (line
53, `[ ]`, Claude Code, branch `aburan28/zen-curie-krcrbw`, PR #6501, round 1
done, P2 open), and the 2026-12-02 session log lists P2 as that session's next
step. This review does not claim it. `isogeny-labs/docs/ACTIVE.md` has no
genus-3 line.

## Question

What exactly does the lead claim? What does its cost model charge? Which steps
are proven and which are assumed? What is the cheapest check that would
discriminate? Is there a small toy check that can run here?

## What the lead claims

| # | Claim | Standing in the lead | Review finding |
|---|---|---|---|
| C1 | Prop 1 (two-point reduction): an `F_p`-isogeny `Φ` with `ker Φ ⊆ J[2]` is injective on an odd prime-order `G`, so `D2 = [k]D1 ⇔ Φ(D2) = [k]Φ(D1)` | theorem; Lean, proof-gate PASS; the geometric inputs are hypotheses | Correct but elementary. It is the standard fact that a prime-to-`r` isogeny preserves the DLP. It does not move the open problem. |
| C2 | A prime-order **odd-model** Jacobian has exactly 2 `F_p`-rational affine-type Lagrangians | exact computation (1,200/1,200 curves) plus a derivation | Confirmed independently. Exact enumeration of `S_8` gives 2 stable AG(3,2) structures for every permutation of type `(1,7)` (`raw/s8_enumeration.tsv`). |
| C3 | Each kernel gives an `F_p` plane-quartic Jacobian with probability 0.516; at least one of the two does on 0.758 [0.727, 0.786] of curves | measured at `p ≤ 47`, prime order, odd model | Not re-measured. Asymptotic density: isogeny-labs proves pair density 1/2 for odd `ℓ`; at `ℓ = 2` the lead cites none. |
| C4 | "≈75.8 % of prime-order curves" are covered (README; COVERAGE §5: "exponent 1 for about three quarters of curves") | headline | **Overstated denominator.** It holds only for type `(1,7)`, i.e. curves with a rational Weierstrass point. Type `(3,5)` curves are about one third of prime-order genus-3 hyperelliptic Jacobians. They have **no** rational Lagrangian of either type (theorem, and the table below). Over all prime-order curves the coverage is about **0.51**. |
| C5 | Coverage rises from 18.6 % (Smith) to 75.8 % | THEORY §0 table, README | **Different denominators.** 18.57 % is Smith's figure for all curves. On prime-order Jacobians, Smith's pair-type route covers 0 % (lab theorem, `smith_even_census_20261115`; 0 stable pairings for `(1,7)` and `(3,5)` below). The like-for-like statement is 0 % → about 51 %, and only if P2 succeeds. |
| C6 | The plane-quartic model `X` over `F_p` with `P_X = P_J` (311/311 kernels; P1 at `p = 47`) | exact computation plus a native replay | Not re-run here. The `C` side of the `p = 47` instance reproduces exactly (`raw/control47.txt`). |
| C7 | Φ on points (the crux: class `D + K` → effective divisor on `X`) | **open**; P2 not started | No construction. Route A puts theta coordinates of genus-3 hyperelliptic curves (level 4) into the 2-isogeny formulas, then needs a theta-to-divisor step on a plane quartic; that last step is the hard part. Route B needs an `F_p` tetragonal correspondence that no known paper constructs explicitly. |

## Cost model, as charged

| Phase | Charged in the lead | Review |
|---|---|---|
| Find the affine kernel | implicit, poly(log p) | Fine: factor `f` and pick the 2 stable AG(3,2) structures. |
| Build `X` over `F_p` | implicit | Works in `F_{p^56}`, a constant extension degree, so poly(log p) for fixed genus. Not measured. |
| Evaluate `Φ(D1), Φ(D2)` | "poly(log p)", **assumed** | Not constructed, so not charged. Asymptotically this is the only term that could break the claim. |
| DLP on `Jac(X)` | Diem, `Õ(p)` | Plane curve of degree `d`: `2 − 2/(d−2) = 1` at `d = 4`; non-hyperelliptic genus `g`: `2 − 2/(g−1) = 1` at `g = 3` (Diem; Diem–Thomé). Heuristic or conditionally rigorous, with a large hidden constant. |
| Baselines | GTTD `Õ(p^{4/3})`, rho `p^{3/2}` | GTTD is `2 − 2/g` at `g = 3`. |

The "probability of success" is per curve. It is about 0.51 over all
prime-order curves: 0.671 for type `(1,7)` × 0.758. The other ≈ 49 % of curves stay
at 4/3 on this route. The task brief's "≈ 18/63" appears nowhere in the sources;
the literature figure is Smith's 18.57 %. For comparison, the bare combinatorial
condition (Frobenius fixes some pairing) holds for 0.5016 of `S_8`. Smith's
18.57 % therefore includes rationality conditions beyond that stability (the lab
measured 0.174 for all curves).

## Toy check run here

**Question.** Among random prime-order genus-3 hyperelliptic Jacobians over
small `F_p`, which fraction has Weierstrass cycle type `(3,5)`? Those curves get
no affine-(2,2,2) kernel and no Smith kernel.

**Method.** The instrument is native Rust in `census/` with no dependencies.
It takes random squarefree binary octics `y² = f(x)`, `deg f = 8`, over `F_p`
for `p ∈ {11, 13, 17, 19, 23, 29}`, 4,000 curves per prime and arm. For each
curve it finds the cycle type by distinct-degree factorisation and gets `#J`
from exact `N_1, N_2, N_3` (square-table character sums over
`F_{p^k}`, `k ≤ 3`). Seeds were frozen before any data
(`seed_manifest.json`, SHA-256 `406bdfcb…9e25`, policy
`isogeny-labs/experiment-seeds/v1`). Arms A and B are an A/A pair on
independent streams. One throwaway timing call (seed `0x1`, 50 curves, output
discarded) preceded the panel.

**Controls.**
- Positive control 1: the lab's published `p = 47` curve gives
  `N = (41, 2267, 103469)`, `#J = 90523` (prime) and type `(1,7)`. PASS.
- Positive control 2: the theorem that `#J` is odd exactly when the type is
  `(1,7)` or `(3,5)`. It held with 0 violations in 48,000 curves.
- `S_8` sanity: the instrument found 105 matchings and 30 affine structures.
  Type `(1,7)` gives 2 stable affine structures, matching C2.
- A/A: arms A and B agree.

| arm | curves | share (1,7) | share (3,5) | prime `#J` | (3,5) among prime-order [95 % Wilson] |
|---|---:|---:|---:|---:|---|
| A | 24,000 | 0.150 | 0.072 | 1,032 | 0.332 [0.304, 0.362] |
| B | 24,000 | 0.150 | 0.072 | 987 | 0.326 [0.298, 0.356] |
| pooled | 48,000 | 0.150 | 0.072 | 2,019 | **0.329 [0.309, 0.350]** |
| Chebotarev (uniform `S_8`) | — | 1/7 = 0.143 | 1/15 = 0.067 | — | 7/22 = 0.318 |

Each prime separately is in `raw/analysis.tsv` (range 0.27–0.39). The lab's
earlier census found 62/168 = 0.369, which is consistent. The exact `S_8`
table, `raw/s8_enumeration.tsv`, confirms 0 stable pairings and 0 stable affine
structures for `(3,5)`, and 2 stable affine structures and 0 pairings for
`(1,7)`.

**Corrected coverage.** Over all prime-order genus-3 hyperelliptic Jacobians,
the share is `(1 − 0.329) × 0.758 ≈ 0.51`, with a crude bound-product interval
of [0.47, 0.54]. Two caveats: it reuses the lead's 0.758 measured at `p ≤ 47`
on odd models, and it assumes the octic-model and odd-model populations weight
`(1,7)` curves alike.

## Proven vs assumed

- **Proven or exact:** C1 (with geometric hypotheses), C2, the zero coverage of
  `(3,5)` and of Smith's route on prime-order curves, and the P1 orders at
  `p = 47`.
- **Empirical at toy `p`:** C3 (0.516 and 0.758), the share of `(3,5)` (here),
  and a generically non-hyperelliptic codomain (0/48 over `C`).
- **From the literature, not re-read here:** Diem's `Õ(q)` for plane quartics,
  GTTD 4/3, Smith 18.57 %, and the χ₁₈ criterion of Lachaud–Ritzenthaler–Zykin.
- **Assumed and unconstructed:** C7, the evaluation of Φ on points in
  poly(log p). The whole exponent gain depends on it.

## Protocol gaps (for the owning session; not edited here)

1. **G4, the Smith positive control, cannot run on a prime-order instance.**
   Prime-order curves have no stable pairing. The control needs a curve of
   non-prime order (an even type such as `(8)` or `(2,6)`) and a transport of
   its odd prime subgroup. The protocol does not say this.
2. **G3 custody of `k`.** `k` is recorded in `seed_manifest.json`, where the
   transport code could read it. Under "sabotage is assumed", `k` should stay
   with the evaluator. Otherwise an implementation that computes `[k]Φ(D1)`
   passes trivially.
3. **Cheaper G3 field.** `p = 47` works, but a prime-order `(1,7)` curve with a
   good kernel at `p = 11–19` gives `#J ≈ 1.3k–7k`. Every check there, the
   brute-force DLP included, costs milliseconds.

## Related route not cited by the lead

isogeny-labs `crates/hyperelliptic/results/asymptotic-genus3.md` (2026-11-26,
derived, unreviewed) states a coverage theorem for a fixed odd `ℓ`, via Tian's
`(ℓ,ℓ,ℓ)` quotient. By the claimed `S_8 × Sp_6(F_ℓ)` independence, that route
is not blocked by the Weierstrass cycle type, so it could reach the `(3,5)`
third. It has the same "evaluation on points" gap: the Tian pipeline is not
implemented. The lead's COVERAGE.md §4 discusses odd `ℓ` only through the
`k ≤ 4` census.

## Verdict: NARROWED

The construction gap (C7, P2) is untouched and still open. The scope is cut:

- The best this route can reach is about half (≈ 0.51) of prime-order genus-3
  hyperelliptic Jacobians, not "three quarters".
- The Smith comparison should read 0 % → ≈ 51 %, not 18.6 % → 75.8 %.
- The positive control G4 needs a non-prime-order curve.

## Single cheapest discriminating check

Gate G3 at the smallest `p` (11–19) that has a prime-order `(1,7)` curve with a
good affine kernel. The planted `k` stays with the evaluator. Compute
`Φ(D1), Φ(D2)` on `X` and brute-force the DLP in `Jac(X)(F_p)`. A wrong
transport passes with probability `1/r`.

Two filters cost almost nothing and come first. For Route B, check the
2-torsion dictionary that the model builder already outputs. For any route,
check additivity, `Φ(D+E) = Φ(D) + Φ(E)`, on random pairs.

## Next action

For the owning session:

1. Fix the denominators in C4 and C5 in README, THEORY §0 and COVERAGE §5.
2. Add the G4 field note and evaluator custody of `k` to PROTOCOL.
3. Run P2 at `p ≤ 19`.
4. Compare with the odd-`ℓ` Tian route as the way to reach the `(3,5)` third.

## Sources checked

- Lead: `research/g3_affine_isogeny_points_20261202/{README,THEORY,COVERAGE,PROTOCOL}.md`.
- `research/g3_transfer_gates_20261120/{LITERATURE,RESULTS}.md`: `(1,7)`/`(3,5)`
  derivation and Tian arXiv 2007.03172 (S4).
- `research/smith_even_census_20261115/{PROTOCOL,RESULTS}.md`: Smith 0/168 on
  prime order, 106 `(1,7)` / 62 `(3,5)`.
- `docs/ACTIVE.md` (lines 24, 36, 38, 47, 51, 53) and
  `docs/session-logs/2026-12-02.md` (P2 ownership).
- isogeny-labs `crates/hyperelliptic/results/asymptotic-genus3.md` and
  `genus3-lagrangian-coverage.json`; `isogeny-labs/docs/ACTIVE.md` (no genus-3
  line).
- `workspace/docs/ic-thesaurus/structure-generic.md`: no genus-3 or affine-(2,2,2)
  entry (grep for genus, hyperelliptic, quartic, Smith, Diem).
- `leads.log`: no hit for `g3_affine`, `affine-type` or `(2,2,2)`.
- research-kb MCP: **not available in this session**, so no `search_knowledge`
  receipt. Literature statements above come from the cited lab notes and memory.

## Files and reproduction

```
census/            Rust instrument (s8 | control47 | census | analyze)
seed_manifest.json frozen seeds (+ .sha256)
raw/               s8_enumeration.tsv, control47.txt, census_{A,B}_p*.tsv (+ .log),
                   analysis.tsv, SHA256SUMS
```

```
cd census && cargo build --release
B=target/release/g3-222-census
$B s8; $B control47
$B census <arm> <seed from manifest> 4000 <p>     # one call per (arm, p)
$B analyze ../raw/census_*.tsv
```

Wall time: about 66 s for the census on 4 threads, under 1 s for `s8`.
Memory: under 10 MB.
