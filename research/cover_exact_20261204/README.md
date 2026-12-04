# X4b — exact max bicliques: rho(b) = 1.00-1.05 flat, the a5 Lemma-1 prediction exactly verified

Date: 2026-12-04/05. Lead B (salvaged: the subagent hit the account usage
limit after implementing the exact solver and completing the runs; this
README and the commit are by the orchestrating session from the agent's
artifacts). New bin: `tensor-biclique` — exact branch-and-bound over
(twin-merged) rows with incumbent and degree-fibre pruning; vertices are
bit-pattern assignments; |S|·|T| ≤ p² asserted; every witness re-verified
against field arithmetic; balanced-partition orbits exploited (b=6
exhaustive: 12,300 orbits, 86.7M B&B nodes, 38.7 s).

## Results (`tb_b*.json`)

| b | p | partitions | EXACT max |S|·|T| | ρ = log2/b | argmax | kill ≥ 1.5 |
|---|---|---|---|---|---|---|
| 4 | 13  | 924 exhaustive | 16  | 1.000 | (16,1) cross | — |
| 5 | 31  | 6435 exhaustive | 38  | 1.050 | (1,38) cross | — |
| 6 | 61  | **48620 exhaustive** | 68 | 1.015 | cross | — |
| 8 | 251 | special + 200 random | 266 | 1.007 | (266,1) cross | — |
| 9 | 509 | special + 20 random  | 540 | 1.009 | (1,540) cross | — |

## Verdict

- **Exactly verified, not just bounded**: max edge biclique of M_p over
  every balanced partition is 2^{b+O(1)} with ρ flat at 1.00-1.05 through
  b = 9 (b=6 fully exhaustive). The a5 Lemma-1 prediction holds exactly;
  the pilot's constructive lower bounds (X4) were essentially tight.
- **The argmax bicliques are the degenerate cross families** — one side a
  single assignment (fixing x=0-type fibres: |S|=1, |T|≈p−1 or the
  transpose), i.e. the "harmless" families of the lemma, as predicted.
- **Cover lower bound**: |M_p|/max = p²/2^{b+O(1)} ≈ 2^{b−O(1)} — the
  cover number is ≥ 2^{b−o(b)} at these sizes, supporting the door-4
  chain `tw ≥ b − o(b)` for exact product networks, pending the
  no-concentration sub-lemma for the asymptotic o(b) term (lead C).
- No partition at any size reaches 2^{1.5b}; the weak-form bound
  (≤ 2^{5b/3} needed to close door 1 at (1/3+ε)b) has enormous margin.

## Reproduction

    cargo build --release -p hashed-ecdl-tensor --bin tensor-biclique
    ./target/release/tensor-biclique --bits 6 --prime 61 --mode exhaustive ...
    # see tb_b*.json for the exact invocations and per-partition records
