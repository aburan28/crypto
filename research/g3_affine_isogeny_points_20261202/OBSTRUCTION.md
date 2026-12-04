# What an Õ(q) algorithm for prime-order genus-3 hyperelliptic Jacobians would have to evade

2026-12-03. Goal item 2 of 5. Standing `[pcc:unverified]`; the lab results cited are from earlier
studies at small `p`, and the literature statements are as checked in `LITERATURE_CHECK.md`.
No algorithm is proposed here.

Setting: `C/F_p` hyperelliptic of genus 3, `G ⊂ J(C)(F_p)` of prime order `r ≈ p^3`. Target: cost `Õ(p)`.

| # | Obstruction | Source | What an algorithm must do | Kill test |
|:--|:--|:--|:--|:--|
| O1 | Simplicity. Prime order forces `J(C)` simple, so every isogeny codomain is a simple threefold; split, cover and Weil-restriction routes are closed. | `research/hec_breakthrough_search_20261120/REPORT.md` | Use a non-splitting model change (to a plane quartic) or no model change. | A construction that needs a split codomain on a prime-order `J` is dead on arrival. |
| O2 | Degree-1-place index calculus has exponent floor `2 - 2/g = 4/3` at `g = 3` with two large primes; `t = 1` and `t ≥ 3` are no better there. | same report, unifying-theorem paragraph; `docs/notes/hyperelliptic-ic-20261122/` | Beat the floor by a different relation source, not by tuning large primes. | Any proposal that only changes large-prime counts or linear algebra stays at `4/3`. |
| O3 | `k = 3` large primes fail at `g = 3, 4`: 3-XORSAT 2-core elimination costs `Θ(q^2)` fill (measured slope `+0.307` at `g = 4`). | `docs/notes/hyperelliptic-ic-20261122/` | Avoid hypergraph fill, or use structure that kills it. | A rerun of the same `k = 3` harness with the fill unchanged. |
| O4 | Transfer coverage. Smith pair-type about 18.6% (heuristic, random curves); affine-type about 75.8% at `p ≤ 47`; the rest has twist-only codomains with no `F_p` plane model. | `COVERAGE.md`; `LITERATURE_CHECK.md` | Handle the twist-only quarter, or a larger class of kernels. | A measured twist-only fraction at larger `p` (goal item 3) that does not shrink. |
| O5 | Even in the covered cases the isogeny must be evaluated on the two target classes as divisors on the quartic (P2). Open. | `THEORY.md` Prop 1 and sections 2-3 | Supply `Φ(D_1), Φ(D_2)` on `X` at cost `p^{o(1)}`. | A toy-size end-to-end check (two points, brute-force DL on `Jac(X)`) that fails. |
| O6 | Diem's exponent for plane quartics needs a totally split rational line (JTNB 2013, abstract read only). | `LITERATURE_CHECK.md` | Check the hypothesis on the actual transferred quartic. | A quartic with no totally split line. |
| O7 | Pricing. The lab's genus-3 rows flip sign across the `w ∈ {0, 0.1, 1}` band and rho corrections. | `research/hec_breakthrough_search_20261120/REPORT.md` | Win under every charged cost model, not one. | Any row whose order depends on `w`. |

## Falsifiable prediction

If the 75.8% coverage at `p ≤ 47` persists at `p ≈ 10^3 .. 10^4`, the best available route covers about
three quarters of prime-order curves; the rest stay at `4/3` unless a new mechanism appears. If the
twist-only fraction shrinks with `p`, the route covers more. Test: goal item 3, native with independent
replay. Item 3 is blocked: the lab's `χ_18` and descent machinery is Python plus flint, and AGENTS.md
forbids Python for results, so it needs a native rewrite first.
