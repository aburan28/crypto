# Exact tensor crossing and ECDLP reduction: bounded independent audit

2026-11-29 · tracking PR #5582 · result PR #5587 · [pcc:unverified]

![Dependency chain and verification boundary](chain.svg)

## Result

The independent native integer check agrees with the claimed row and column crossing factorizations at string lengths 1–3: **34,368 piece entries**, **8,736 direct crossing entries**, zero mismatches, and a deleted-column mutation rejected. The two elementary asymptotic substitutions also agree: the proposed grouping recurrence yields a positive logarithmic saving exponent `alpha = 0.0997133823…`, and a linear-size `O(mb)` relation encoding would turn a uniform `2^{O(s/(log s)^alpha)}` exact counter into expected ECDLP time `2^{O(b/(log b)^(alpha/2))}` after optimizing `m`. This is an audit of an already recorded proposal, not a new algorithm or a formal proof. The uniform counter and its composition remain paper-level obligations. [pcc:unverified]

| Link in the chain | This audit's evidence | Status |
|---|---|---|
| Integral crossing pieces | Independent `rustc -O` qualifier, all entries at lengths 1–3, source/binary hashes and direct stdout | Bounded exact check |
| Width inequality | Re-derived from `A_j <= 6^lambda / 3^j`, `A_(lambda-j) <= 6^lambda / 3^(lambda-j)`; sum of bit widths <= `lambda log2 12 + 2` | Elementary paper algebra |
| Grouped clique recurrence | Checked substitution `K_(i+1)=K_i^3`, `g=K_i^(3/2)`, `N=g^4 lambda=K_(i+1)^2 lambda`, and `rho=log2(12)/4` | Structural paper argument, no independent theorem |
| Arbitrary-ring exact counter | Depends on all grouping, query-oracle, rounding, and bit-cost bounds in `EXACT.md` | Unverified full proof |
| Signed coordinate-input ECDLP | Bochum Lemmas 11–13 use an `O(mb)` network, target coordinates, relation collection and elimination; earlier lab desk audit checked size and finite implementation receipts | Conditional on uniform exact counter; not re-executed end to end |

## Frozen native evidence

The checker directly constructs `T_j=[z^j](I+z(F-I))^tensor(lambda)`, without importing a tensor library. It independently constructs `B`, `B^-1`, their tensor powers and retained factors for the two matrix flattenings. It compares all factor products to `T_j`, then sums pieces and compares to the crossing predicate. Its deliberate deletion of one needed column must produce a mismatch. The widths at `lambda=3` are `(64,37,10,1)` in the row cut and `(1,10,37,64)` in the column cut, matching the binomial support count. Evidence: [`PROTOCOL.md`](PROTOCOL.md), [`native/crossing.rs`](native/crossing.rs), [`build-manifest.txt`](build-manifest.txt), [`post-call-manifest.txt`](post-call-manifest.txt), [`evidence/crossing-stdout.txt`](evidence/crossing-stdout.txt). The first successful run returned stdout only; a second deterministic run captured the raw output. Both used the same immutable binary SHA-256 `56cc5828…`.

## Exact recurrence calculation

The integral bases in [`EXACT.md`](../../docs/leads/2026-11-18/novel-decomposition-oracle/EXACT.md) retain at most `A_j` row and `A_(lambda-j)` column basis words. Their total boundary bits obey

`ceil(log2 A_j)+ceil(log2 A_(lambda-j)) <= lambda log2 12 + 2`.

For a `g x g` grid, each diagonal edge belongs to one rectangle. Taking the smaller of the row and column total makes the main ordered boundary contribution at most `rho N`, where `rho=log2(12)/4=0.89624062518…` and `N=g^4 lambda`. Straight edges and rounding are charged by `4 epsilon_i N + O(g^4+K_i^2)` in the existing note. The proposed recurrence is

`e_(i+1)=(rho+4 epsilon_i)e_i+3/K_i`, `K_(i+1)=K_i^3`.

If the asserted grouping and error bounds hold uniformly, `e_i=O(rho^i)`. Choosing the largest level with `K_i^64<=s` gives `3^i=Theta(log s)`, hence `rho^i=(log s)^(-alpha)` with `alpha=log_3(1/rho)=0.09971338233…`. The root table-query cost and other prefactors must still fit `2^{O(s/(log s)^alpha)}`; this report does not certify their machine-level bounds. The finite check cannot establish this asymptotic conclusion.

## ECDLP cost substitution

The pinned [Bochum ECDLP manuscript](https://github.com/bochum-crypto/subexponential-ecdl/blob/1ee44e562b1b9a50ea339f3b8f81112b5a24b96f/subexponential-ecdl.pdf), Theorem 4 and Lemmas 11–13, gives `O(m^2 b r^(1/m))` network calls on `s=O(mb)` edges, plus `O(m^3 r^(3/m)b^2)` elimination bit operations. Its network accepts target coordinates, and the scalar is recovered from a verified relation dependency. The earlier [`AUDIT.md`](../hashed_ecdl_tensor_audit_20261107/AUDIT.md) checked the encoding size and reduction in more detail. Substituting a uniform exact counter with exponent `s/(log s)^alpha` yields log-cost `O(b/m+mb/(log b)^alpha)`; choosing `m=(log b)^(alpha/2)` gives `O(b/(log b)^(alpha/2))`, with `alpha/2=0.04985669117…`. This is `o(b)` but its constants and admission threshold are unknown. The manuscript's own contraction theorem is [claimed and formally supported for its stated setting](https://github.com/anthropics/formal-math/blob/16a5ce41304fcdaea4e0be7c132e1c361dc26da5/eth/README.md); the integral arbitrary-ring route in `EXACT.md` is separate and was not formally checked here. [pcc:unverified]

## Sources and remaining obligation

Sources checked: pinned [Anthropic paper](https://github.com/anthropics/formal-math/blob/16a5ce41304fcdaea4e0be7c132e1c361dc26da5/eth/paper.pdf), especially crossing/grid and clique recursion; pinned Bochum manuscript above; repository `EXACT.md`, `FOLLOWUP.md`, the prior tensor `AUDIT.md`, and `research/subexp_routes_20261125/ROUTE_SYNTHESIS_20261125.md`. The research KB MCP tools were absent and `scripts/research-kb status` failed with exit 127, so this is not a KB novelty search.

The next discriminating step is a machine-checked arbitrary-ring crossing and grouping lemma with explicit table-query cost, followed by a separate check that the signed point-addition encoding's count stays within the exact modulus under prefix pins. No asymptotic or practical speedup should be inferred from the bounded run alone. The prior audit's literal parameter threshold already rules out the published contraction at writable cryptographic sizes; this report does not change that measured feasibility result. [pcc:unverified]
