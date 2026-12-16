# B3: CDCL scaling on the direct double-and-add CNF of prime-field ECDLP (2026-12-13)

**What this is.** The measurement lead **B3** / `IDEA-20261109-fec899` of the
2026-12-12 prime-field ledger (`mythos-run-rho/LEADS.md`): "Does solver time
scale like `2^{s b}` with s ≈ 1 against the `2^{b/2}` generic cost? Cheap at
small b, decides whether CDCL stays an engineering baseline or becomes a
science arm." The encoding: prime-field ECDLP `[k]P = Q` on toy curves over
F_p, encoded as one CNF by the MSB-first double-and-add chain in Jacobian
coordinates, bit-blasted (Tseitin), and handed to CDCL solvers across the
scalar bit count b.

**Classification.** Measurement. Preregistered protocol
(`PROTOCOL.md`, decision rule frozen before the runs), native Rust tool
(`b3cdcl.rs`, std-only per the repo no-Python rule; the Python prototype in
`gen_cnf.py` is design-validation evidence only), external reference solvers
(cadical 2.1.3 primary, CryptoMiniSat 5.11.21 A/A arm — the fastest available
SAT solvers, §15 rule), 12 cells, 120 s timeout, every k the solver returned checked
against the ground-truth chain. No PCC claim is minted.

**Sources checked (KB).** research-kb revision
`d47bbc4827ae4884b5df841f6110b2f2` (last refresh 2026-11-20, lexical only).
Queries: "IDEA-20261109-fec899 CDCL double-and-add CNF solver scaling",
"double-and-add CNF prime field scalar multiplication CDCL exponent b bits
scaling", "CDCL scaling exponent conflicts bits Koblitz double-and-add prime
field solve time". Accepted for context: the barrier map's recorded verdict
("CDCL(T)/SAT at m = 3 as a scientific arm: bounded by k-SUM; keep only as an
engineering baseline",
`research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_BARRIER_MAP_20261104.md`
closed-list) — that is the arity-3 relation-decomposition question; B3 is the
different, more direct one (the scalar-multiplication problem itself as one
CNF). The repo's existing SAT tooling (`src/bin/icprog/sat_source.rs`,
`binary_semaev_chain_sat.rs`, ...) is IC/binary-field specific; no reusable
prime-field CNF generator exists, so the tool was built (repo rule: "if a
tool is missing, build it").

**Coordination.** Independent of A1/G3 (radix-vs-levels, owned by another
session), B1 (crypto#8052, merged), G2.3 (crypto#8067, open) and B4
(crypto#8098, open). PR crypto#8111 on `opencode/b3-cdcl-scaling-20261213`,
conductor T-678.

---

## 1. Encoding and validation

**Encoding.** Curve `y² = x³ − 3x + b_c (mod p)`, p = 127 = 2^7 − 1
(Mersenne: fold reduction `x = hi·2^m + lo ≡ hi + lo`, one or two conditional
subtractions). Base point P of prime order N ≥ 2^b. Chain: MSB-first
double-and-add from O in Jacobian coordinates (Z = 0 is O; O-ness read off
the Z bits, no separate flag), `R ← 2R` then `R ← R + P` iff bit `k_j`, with
an O-mux so `O + P = P`; final constraint: projective equality
`X_b = x_Q·Z_b²`, `Y_b = y_Q·Z_b³` (inversion-free) and `Z_b ≠ 0`. The k bits
are free variables; Q is pinned per instance by unit clauses, so one template
per b serves all seeds.

**Validation (all passed before the panel).** Mod-p add/sub/mul/neg batteries
at p = 65537 and p = 127 including carry and borrow edge cases; Jacobian
ground truth vs naive affine scalar multiplication (30/30 at p = 65537,
20/20 at p = 127, both fields); CNF-level isolation of the doubling (O and
non-O), the addition (O-mux, generic, `add_P(2P) = 3P`, `add_P(8P) = 9P`);
pinned-k tests at every panel b (true k → SAT, k = 0 → UNSAT); 4/4 Rust
tests (`jacobian_matches_naive_p127`, `jacobian_matches_naive_p65537`,
`cnf_no_tautologies`, `unit_clauses_present`).

**Design revision (recorded in PROTOCOL.md).** The original plan was a panel
over p = 65537 with b in {8..16}. The smoke test exposed that the CNF is a
*relation* between the k bits and the internal circuit variables: CDCL may
branch on internal state (point space ~N) instead of the k bits (2^b
candidates). At p = 65537 the state space (~65537) is ~1000x the k space at
b = 6 (64), and the free b = 6 instance ran 90 s without a solution while
pinned-k instances solve in ~1.5 s. The panel therefore moved to p = 127,
where the state space (~139 points) is comparable to the k space, isolating
the b-scaling of the encoding; b in {4,5,6,7} (N ≥ 2^b keeps k unique for
b ≤ 6; the b = 7 cells with N < 128 admit a second solution k + N, which the
verification handles — both k and k + N are valid). The p = 65537 wandering
is recorded as a secondary finding (§3).

## 2. The measurement

12 cells: b in {4,5,6,7}, 3 seeds each (frozen manifest: seed = b·1000 + j;
curve, point and k derived deterministically in the tool). Per-cell results in
`panel-RESULT.json`; verification in `panel-VERIFY.json` (12/12 k_found ==
k_true, all_verified=true); hint controls 12/12 (true k pinned: solve < 10 s).

Least-squares fit of log2(conflicts) vs b over the cells the solver
completed (the exponent-clean metric; wall time is secondary and noisier):

| solver | fit s | SE | points | 95% interval |
|:--|--:|--:|--:|:--|
| cadical 2.1.3 | 2.724 | 0.612 | 11 | ≈ [1.5, 3.9] |
| CryptoMiniSat 5.11.21 | 1.810 | 0.405 | 10 | ≈ [1.0, 2.6] |

(One cadical cell — b=4, k=1, the trivial instance Q = P — emitted no
conflicts line and is excluded; two CMS b=7 cells censored at 120 s and are
excluded, recorded as lower bounds. All numbers in this section are
[pcc:unverified].)

**Decision rule (frozen):** s < 0.45 → science arm; s > 0.55 → engineering
baseline; else inconclusive. Both intervals lie wholly above 0.55:
**CDCL stays an engineering baseline** on the direct encoding.

**The prediction s ≈ 1 is not confirmed either.** The measured exponent is
*steeper* than 2^b: the encoding is worse than exhaustive search over the k
bits. The mechanism is the wandering diagnosed in §1 — the solver branches on
internal circuit variables (the bit-blasted Jacobian state) before the k bits
are fixed, and propagation only forces the circuit once the k bits are
assigned. Even at p = 127, where state space ≈ k space, the branching
inefficiency of the bit-blasted circuit costs ~2^b extra work.

## 3. Secondary finding: point-space wandering at realistic field sizes

At p = 65537 (a realistic toy size) the free b = 6 instance ran 90 s of
cadical without a solution (local-search phase thrashing: 86M violated clauses
per flip [pcc:unverified]), while 5-of-6 pinned-k instances solve in ~1.5 s. The direct
encoding at realistic field sizes lets the solver wander in point space
(~N points) rather than searching the 2^b k candidates — a second,
field-size-dependent reason the direct encoding is not a science arm. The
p = 127 panel isolates the b-scaling from this effect; the wandering is the
dominant cost at larger p.

## 4. Verdict and ledger effect

- **B3 closes: engineering baseline.** CDCL on the direct double-and-add CNF
  scales like 2^{sb} with s ≈ 1.8–2.7 (both solvers, intervals above the
  0.55 threshold), against the 2^{b/2} generic cost — it does not come in
  under rho at any size measured. This is consistent with the barrier map's
  recorded verdict on CDCL(T)/SAT as a scientific arm (bounded by k-SUM) and
  with the program's IC negatives (no fitted IC exponent below rho).
- A science arm would need a different encoding — one that forces the k-bit
  search first (branching priorities, a k-determined shadow encoding, or an
  algebraic solver with degree falls, which the k-SUM bound does not
  obviously apply to) — or a different solver strategy. Not proposed here;
  recorded as the next step if the lead is reopened.
- `mythos-run-rho/LEADS.md` §B3 status updated: "measured: s ≈ 1.8–2.7 >
  0.55; engineering baseline; encoding worse than exhaustive k-search;
  p = 65537 point-space wandering recorded."
- No GOALS.md node exists for B3 (Tier B lead without a goal-tree node), so
  none is created.
- No change to the rho-parity picture (B1, crypto#8052), the A2 verdict
  (G2.3, crypto#8067), the B4 resolution (crypto#8098), or the G3
  discriminator (owned by another session).

No PCC claim is minted; this is a scoped measurement over frozen seeds with
external reference solvers. Results labelled `[pcc:unverified]`.