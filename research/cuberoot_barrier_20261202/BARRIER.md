# BARRIER — what a cube-root prime-field ECDLP algorithm would require

Date: 2026-12-02. Scope: classical algorithms, prime-field short-Weierstrass
curves, general curves (not special embedding degree).

## 1. Index-calculus accounting

Coverage needs `|FB|^m ≈ r`, so `|FB| = r^{1/m}`; the linear algebra needs
`|FB|` relations. Total cost:

    total = |FB| · T(m) = r^{1/m} · T(m).

For a cube-root total (`≤ r^{1/3}`):

    T(m) ≤ r^{1/3 - 1/m}.

Values: `m=2: r^{-1/6}` (impossible); `m=3: O(1)` (impossible);
`m=4: r^{1/12}`; `m=6: r^{1/6}`; `m=12: r^{1/4}`; `m→∞: r^{1/3}`.

## 2. Treewidth frontier

The prior campaign established a **fixed-target technique cap**: the
fooling-set/protocol argument gives `tw ≥ b/4` at the balanced input split,
and the separator-rank argument gives the universal (target-free) bound
`tw ≥ b/3` (machine-checked `rank_cap` in `research/barriers_20261201/`).
The `b/4` is the best fixed-target bound the technique yields, not a universal
lower bound on every network; the fixed-target relation is sparse, so the rank
technique is vacuous there. Exact contraction at treewidth `t` costs `T = 2^t`;
at the `b/4` cap that is `r^{1/4}`.

The constructions are far above the cap: the full relation networks measure
`~1.94b` (xonly-smallx, slope 1.94/bit over b = 8..24) to `~2.25b` (chained
S3), i.e. `T ≈ r^{1.94}`–`r^{2.25}`; the per-product gadget lower bound is
`1.25b`. Against the `r^{1/4}` target the exponent gap is ≈ 1.7–2.0.

Combining the frontier (not a universal theorem) with the budget: a cube-root
total needs

    T(m) ≤ r^{1/3 - 1/m},   and the frontier cap is T ≥ r^{1/4},

so the two meet only in the window `m ≥ 12`, and at `m = 12` the required `T`
is *exactly* the cap `r^{1/4}`; for larger `m` the slack
`r^{1/3-1/m} / r^{1/4} = r^{1/12 - 1/m}` grows slowly, while the relation
degree `2^{m}` grows exponentially.

**Consequence.** A cube-root algorithm via index calculus must find relations
at the `b/4` frontier — the exact bound the fixed-target technique caps at,
and roughly 8× below the measured relation networks (`~2b`, i.e. `T ≈ r²`).
No construction approaches it; the direct `S_m` polynomials grow as degree
`2^{m-1}` per variable.

## 3. Multi-target tradeoff

With `N` targets and a shared distinguished-point table of size `S`: table
build `S`, per-target walk `r/S`. For the optimal `S = sqrt(N r)`:

    per-target walk = r / S = sqrt(r/N),      table build = sqrt(N r).

For `N = r^{1/3}` (freely created targets `Q_i = Q + [t_i]P`):

    per-target walk = r^{1/3},      table build = r^{2/3}.

The time to a *first* solution is dominated by the table build, `r^{2/3}` —
not `r^{1/3}`. The per-target `r^{1/3}` is an amortized figure that only pays
off after `r^{2/3}` of precomputation. A pure-time cube-root algorithm needs
to eliminate the table (an absolute anchor), and collisions among the `N`
targets' walks give only *relative* logs (`k_i - k_j`), not an anchor.

## 4. No-quotient barrier

Birthday / k-tree / Wagner-style algorithms need a non-trivial homomorphic
image (a quotient) of the group to filter partial sums. A prime-order group
has none; measured: the low-bits filter is additive only at the random rate
(0.244 vs 0.25, 0.069 vs 0.0625). This family cannot deliver `r^{1/3}` for
prime-order groups.

## 5. Known `r^{1/3}` routes and why they do not apply

- **BHT quantum walk**: `r^{1/3}`, quantum only.
- **MOV / Frey-Rück with embedding degree 3**: the DLP lands in `F_{p^3}^*`
  and index calculus applies — but only for curves of embedding degree 3, not
  general prime-field curves (for which the embedding degree is huge).
- **Small-characteristic extension fields**: subexponential algorithms exist,
  but they do not apply to prime fields.

## 6. What would have to be built

Either (i) index calculus with `m ≥ 12` at/near a `b/4` treewidth — achieving
the floor the prior campaign proved unreachable; (ii) a new absolute-anchor
mechanism turning the `r^{2/3}` multi-target build into `r^{1/3}`; or (iii) a
non-index-calculus structure exploiting the cubic (3rd-order) geometry of the
curve. These are the three doors; the backlog attacks them in order.
