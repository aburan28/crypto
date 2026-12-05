# A10 workstream: solver formulations after the degree-law gate

Date: 2026-11-29. Status: desk analysis only; the A3/A4 prerequisite is not
yet satisfied. Every conclusion below is `[pcc:unverified]`.

## Scope and evidence boundary

The frozen parent protocol says: "No A10 solver engineering is launched before
A3/A4 provide the requested degree law." No SAT, XL, MinRank, F4, or msolve
benchmark was launched in this workstream. Resource-killed A3/A4 cells remain
`INCOMPLETE`, so they cannot release this gate.

Sources inspected:

- `research/decomposition_leads_a1_a10_20261128/{README.md,PROTOCOL.md,HIGHMEM_JOBS.md}`;
- `research/sat_smt_prime_ic_design_20261030/DESIGN.md`;
- `research/prime_ic_lead_review_20261031/{README.md,PROTOCOL.md,protocol.draft.json}`;
- workspace `docs/ic-thesaurus/engines-measurement.md`;
- workspace `docs/notes/pdp-measurement-20261122/VERDICT.md`; and
- research-control record `H-D4-S5-COEFFSPAN-20261118`, already accepted by
  the parent workstream as a tentative, unexecuted D4/S5 lattice hypothesis.

The research-KB executable was unavailable in this runtime. A scoped repository
search found no implemented or measured `MinRank` arm; that is a search receipt,
not evidence that the literature or the full repositories contain none.

The current evidence already distinguishes three differently scoped facts:

1. On prime-field direct SAT/SMT, the three 20-bit cvc5 encodings reached their
   120-second limit while exact lookup used 146 probes. The LQ-CDCL proposal
   moves the congruence into a lattice theory, but then inherits the already
   bounded Coppersmith reach. `[pcc:unverified]`
2. Plain XL degree is not an ideal invariant. The lab's Boolean evidence says
   MutantXL closure refuted tested unsatisfiable systems at degree 3--4 where
   plain XL reported 5--7, so a plain-Macaulay "degree law" must not be reused
   as the A3/A4 law. `[pcc:unverified]`
3. The binary CryptoMiniSat result (629 times slower per target than inherited
   F4) is not a prime-field PKM comparison and cannot decide A10 here.
   `[pcc:unverified]`

## Exact formulations

All arms must consume one byte-identical canonical polynomial IR for the exact
A3 or A4 system selected after the gate. No arm may regenerate an equivalent-
looking system.

### SAT: CDCL with a checked finite-field theory

Let `G = {g_1,...,g_s} subset F_p[x_1,...,x_n]` be the canonical system. The
candidate is not a pure bit-blast of field multiplication. Boolean decisions
encode the discrete tower/divisor choices and any bounded selectors. A source-
bound `F_p` theory owns evaluation of `G`, field inversions, exceptional charts,
and polynomial consequences. Every theory propagation or conflict must return
a Boolean explanation whose finite-field implication is checked independently.

- A SAT result returns coordinates, which are re-evaluated in every `g_i` and
  replayed through the elliptic-curve group law.
- An UNSAT result is eligible only when both the Boolean proof and every
  admitted finite-field theory lemma replay. The inspected cvc5 QF_FF source
  has no finite-field proof checker, so QF_FF remains a SAT/model diagnostic;
  an `unsat` from that arm is `unknown` for this experiment.
- A pure schoolbook CNF encoding is retained only as an encoding-size control.
  It is not the slope candidate.

This formulation becomes exponent-relevant only after a separately checked
bound on a structural SAT parameter such as target-independent treewidth,
branch count, or complete theory work per rung. A faster solve at one rung is
an engineering result only. `[pcc:unverified]`

### XL: exact Macaulay/MutantXL closure

For degree cap `D`, form rows `u*g_i` for every monomial `u` satisfying
`deg(u)+deg(g_i) <= D`, linearise the monomials, and reduce over `F_p`.
MutantXL additionally reinserts every lower-degree element produced during
reduction, multiplying it upward until the row space at `D` saturates.

The recorded observable is not just `D`: retain generated rows, distinct
columns, nonzeros, field operations, peak resident memory, and extraction work.
For an unsatisfiable instance, closure requires an independently replayed
derivation of `1`. For a satisfiable zero-dimensional instance, the arm must
extract all solutions (for example through multiplication matrices/FGLM after
the closure step) and match the canonical model set at the enumerable control.

If the number of variables is `n(r)` and a genuine closure cap is `D(r)`, the
dense column ceiling is `binom(n(r)+D(r),D(r))`. A bounded `D` can therefore
make implicit/sparse XL worth testing, but does not by itself establish a cheap
end-to-end decomposition oracle: row generation, rank, extraction, the number
of targets, and relation probability remain charged. A rising `D` transfers
the same combinatorial pressure to XL; it does not prove that every sparse or
implicit linear-algebra algorithm has the same exponent. `[pcc:unverified]`

### MinRank: rank-one affine lifting

After quadratizing higher-degree terms with explicitly linked auxiliary
variables, write `z=(1,x_1,...,x_q)` and `X=z*z^T`. Each quadratic equation is
an affine linear constraint on the entries of the symmetric matrix `X`:

```text
<A_i, X> = b_i,   X_00 = 1,   rank(X) = 1.
```

The MinRank instance is the affine slice defined by all these constraints,
including every quadratization link. A returned matrix is accepted only if it
is symmetric rank one, its first row recovers `z`, all links hold, every
original polynomial evaluates to zero, and the group-law replay succeeds.
At the smallest control, the projected solution set must equal the canonical
model set; a relaxation with extra rank-one points is invalid.

This is an exact reformulation, not a reduction in difficulty by itself. It is
actionable only if a new certificate bounds the lifted dimension, affine
codimension, or an exploitable displacement/block rank along the A3/A4 ladder.
Without such a bound, generic determinantal solving merely re-encodes the same
polynomial system and supplies no exponent claim. `[pcc:unverified]`

## Dependency decision tree

1. **Any requested A3/A4 cell is OOM, timed out, or otherwise unfinished.**
   A10 remains blocked. Do not benchmark a favorable completed subset.
2. **Every requested cell finishes and the frozen strict-rise rule passes.**
   Record a growing degree on that finite ladder and kill the bounded-degree
   premise at that scope. SAT/XL/MinRank may still be tested as backends, but
   only for engineering unless one of them brings a separately preregistered
   structural-parameter bound. F4 degree growth alone is not a universal lower
   bound for all proof systems. `[pcc:unverified]`
3. **Every requested cell finishes but the strict-rise rule fails through a
   plateau or mixed sequence.** A finite flat prefix is not a bounded-degree
   law under the parent protocol. Extend the A3/A4 ladder or prove a family
   bound; do not release A10 merely because the kill criterion did not fire.
4. **A checked family theorem plus finished controls gives bounded degree.**
   Test MutantXL first, because the claimed bound maps directly to its Macaulay
   cap. Admit CDCL(T) only with the checked explanation/proof route. Admit
   MinRank only after the rank-one lift passes exact small-model equality and
   its structural parameter is frozen.
5. **A3 and A4 disagree.** Keep presentation-specific laws. Run A10 on the
   exact IR of each family separately; do not transfer a SAT/XL/MinRank result
   from a raw/tower-quotient system to `fulldiv`/`blockdiv4`, or conversely.

Thus no currently specified A10 arm changes the exponent merely by changing
syntax. A bounded closure/treewidth/rank parameter could change that conclusion;
no such parameter certificate is currently in the inspected evidence.
`[pcc:unverified]`

## Frozen smallest post-law experiment: A10-P0

This experiment is specified now but is not admitted until the dependency tree
releases it.

### Deterministic cell selection

From the first family in owner order (`A3`, then `A4`) that has all requested
cells finished and a classified law, choose the lexicographically smallest
`(m, presentation/builder, seed)` series. Select the first rung `r_1` for which
the finished degree differs from its predecessor `r_0`; if the law is a proved
plateau, select the first rung to which that proof applies. This rule is frozen
before seeing new A3/A4 outcomes and prevents choosing an unusually easy cell.

Run four source-identical instance classes at `r_1`: one natural target, one
planted decomposition, one exact-UNSAT control, and one incidence/degree-matched
curve-free null. First establish complete model-set equality at `r_0` when
enumeration fits. Derive all seeds from the hash of the final protocol and keep
the inputs paired across arms.

### Arms

1. the exact native F4 producer used to establish the degree law;
2. msolve `v0.6.5` / `5e72b9d`, grevlex, one thread, reduced DRL basis and
   solution extraction, consuming the same exported polynomial bytes;
3. MutantXL closure at caps through `D_F4`, with exact extraction;
4. CDCL(T)/`F_p` only if its explanation and UNSAT checker are present; and
5. MinRank only if its exact affine lift and small-control equivalence checker
   are present.

Missing candidate prerequisites make that candidate `NOT ADMITTED`, not slow
or failed. F4 and msolve are both required reference arms; an msolve crash is
retained and makes a speed ranking incomplete.

### Measurements and controls

Record cold setup, online solve, certificate/extraction/replay, total retired
instructions, field operations, solver-native work, wall time, peak process-
tree RSS, exit status, and every proof/witness artifact. Use fresh processes,
one thread, identical monomial order and resource limits, plus a byte-identical
A/A rerun. Mutations must corrupt one coefficient, one range/link constraint,
one witness coordinate, and one proof step; the appropriate checkers must
reject all four.

### P0 decision

- Any semantic mismatch, accepted mutation, failed witness replay, or unproved
  UNSAT makes that arm `INVALID`.
- OOM/timeout/crash is `INCOMPLETE`, never evidence of mathematical failure.
- A candidate advances as engineering only if every paired class completes and
  verifies, its complete work is below both F4 and msolve outside the A/A
  interval, and peak RSS does not exceed the smaller completed baseline.
- Even a P0 win is not an exponent result. A slope claim requires a prospective
  continuation over at least three finished rungs, complete setup and query
  accounting, and a bound on the candidate's own structural parameter.

## Current disposition

A10 remains prerequisite-blocked because A3/A4 do not yet have all requested
finished cells or a degree law. The useful work completed here is the exact
three-formulation contract, the outcome-dependent decision tree, and the
frozen A10-P0 matched F4/msolve experiment. `[pcc:unverified]`

## Non-benchmark verifier infrastructure

`a10_verifier/` now carries a versioned canonical finite-field polynomial IR,
solver-result schema, independent standard-library checker, and deterministic
synthetic fixtures. It binds every arm to identical raw IR bytes and exact
source bytes; re-evaluates models and quadratization links; checks rank-one
MinRank recovery; and replays a short-Weierstrass group relation. An UNSAT
status is `NOT_ADMITTED` unless proof bytes, an independently bound checker,
and a matching `PASS` replay receipt are all supplied. `[pcc:unverified]`

The positive F17 fixture and all six declared mutations pass their expected
checks under `python3 -m unittest`; the proofless UNSAT fixture is rejected as
`NOT_ADMITTED`. This is verifier development, not solver execution or a
performance comparison, and it does not release the A3/A4 gate.
`[pcc:unverified]`
