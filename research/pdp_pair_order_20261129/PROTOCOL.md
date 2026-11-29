# Free-order screen for the balanced q-only projective PDP

Frozen 2026-11-29 before implementation and measurement. This is an adaptive local finite diagnostic, not an independent holdout or an asymptotic solver theorem. [pcc:unverified]

## Prior work and question

The q-only lift has free variables `(u0,u1,q0,q1)`, with `q_i=x_(2i)x_(2i+1)` and the same two projective chart selectors as the balanced `m=4` S3 presentation. The native F4 monomial order is grevlex with free slot 0 largest. Under the prior 2M/4M cap screen, every p769 and p12289 t3 call stopped at a degree-six dense reducer; uncensored rank remains 0/5 (`research/projective_pairlift_cap_20261129/RESULTS.md`). Faugère's original F4 paper, https://wstein.org/129-05/refs/faugere_f4.pdf, describes degree-reverse-lexicographic F4 and sparse matrix reduction. Petit–Kosters–Messeng PKC 2016 §§2–4, https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf, does not establish this family's solver scaling. The repository KB wrapper reported no executable and no KB MCP tool was loaded. No novelty claim is made.

Test these exact free-variable slot orders, keeping all polynomial equations, tower rules, projective selectors, target construction and witness extraction unchanged:

- `uuqq`: `(u0,u1,q0,q1)` (prior control);
- `qquu`: `(q0,q1,u0,u1)`;
- `uquq`: `(u0,q0,u1,q1)`.

The source must expose the order in the prepared-system artifact. Before the screen, check the three orders on finite and identity-chart witness assignments and reject unsupported order strings or order use outside the q-only balanced Kummer presentation.

## Frozen screen and conditional rank

- Public toy cells: `(p,a,b,r)=(769,2,5,751)` and `(12289,2,28,12373)`, `t=3,m=4,g=1`, q-only balanced projective F4, descent, `grid_crossover=0`, degree cap 12, 250 ms cooperative solver budget. Run all three orders with `max_nnz=2,000,000` and `4,000,000` on p769 cancellation and fixed-scalar targets (12 cells), and all three orders at 2M on p12289 cancellation (3 cells). The p769 scalar uses the prior fixed scalar `20261129 mod (r−1)+1`. No randomized stream or reroll. Preserve each order/cap cell even if censored or failed.
- Each cell is a fresh process rebuilding its factor base and oracle, on one CPU, 4 GiB address space, 30-second process deadline. Preserve stdout, stderr, exit, wall/resource observations, source/binary hashes, full F4 stop fields, extraction work, exact group-law reachable-set check, and signed witness re-addition. A process failure or invalid record is a failed cell. F4 work at a stop is partial work only.
- Qualification: a p769 cancellation cell qualifies only with a correct signed witness, status `exact`, `budget_exceeded=0`, no timeout, oversize or above-degree pair, and valid prepared order. Select the first qualifying cell in order of cap 2M then 4M and within each cap `uuqq`,`qquu`,`uquq`. If none qualifies, do not run rank. If one qualifies, run 64 fresh p769 rank targets `[k]G`, `k=1..64` at the selected cap/order; independently replay coordinates and signed rows and compute total and F4-uncensored rank over `F_751`.
- Report all cold per-phase ledgers, local process cost, stop sizes, raw hashes, and exactness separately from any solver-completion or rank inference. A finite completion and rank would still require an asymptotic argument for `p^{o(1)}` cold per-attempt cost. This protocol does not reuse the prior labels as new holdout evidence.
