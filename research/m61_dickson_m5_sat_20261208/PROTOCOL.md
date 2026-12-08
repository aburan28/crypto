# Frozen protocol: five-column E40 selector SAT

Date: 2026-12-08 UTC. Status: prospective; no formula from this study has
been given to a solver. All outcomes remain `[pcc:unverified]`.

This is the next representation experiment for the unresolved
[five-column complete-query problem](../../problems/m61-dickson-five-column-complete-query.md).
It reuses the public E40 controls and exact 2+3 truth from the
[parent protocol](../m61_dickson_m5_20261204/PROTOCOL.md). It follows the
negative [compact-chain result](../m61_dickson_m5_residue_chain_20261207/RESULTS.md)
but does not change that result or rerun its F4 arm.

## 1. Question and scoped hypotheses

Can an exact Boolean selector and elliptic-curve arithmetic circuit decide the
five-distinct-column relation on the frozen B8/B16 controls where the expanded
and compact F4 representations stopped?

- **H-SAT:** after quotienting permutation symmetry with strictly ordered
  selectors, the 13-bit B8/B16 circuit is small enough for both a
  proof-producing CNF solver and an XOR-aware solver to complete the planted
  and absent controls under the frozen cap.
- **H-circuit:** finite-field multiplication and exceptional EC branches
  dominate even at 13 bits, so at least one required backend times out, runs
  out of memory, or cannot supply a checked negative verdict.

This experiment can reject the registered circuit/backends. A toy completion
does not establish near-linear query work, an index-calculus exponent, or an
M61 result.

## 2. Canonical semantic IR

For `E40/Fp: y^2=x^3-3x+40` and dyadic Dickson degree B, independently scan
all `x in Fp` satisfying `D_B(x)=0`. Retain the rational columns, sort by x,
and store one canonical point `P_i=(x_i,min(y_i,p-y_i))` per column. Let L be
the resulting public column count.

The only unknown semantic values are five indices and five signs:

```text
0 <= i0 < i1 < i2 < i3 < i4 < L
e0,...,e4 in {0,1}
sum_j (-1)^ej P_ij = R.
```

Strict ordering enforces five distinct x columns and removes all `5!`
permutations. The canonical IR contains `(p,a,b,B,R)`, the public ordered
points, and the predicate above. It contains no expected label, supplied
witness, secret scalar, discrete logarithm, pair table, half table,
precomputed subset sum, or target-specific branch hint.

For the frozen cells, `(B,L)` is `(8,5)`, `(16,9)`, `(16,8)`, and `(32,11)`.
The complete signed semantic spaces therefore contain 32, 4,032, 1,792, and
14,784 assignments. These counts are truth controls, not data available to
the candidate solver.

## 3. Typed Boolean circuit and renderings

The implementation must generate one typed acyclic gate IR with semantic
inputs allocated before auxiliary gates. Gate kinds are functional AND and
XOR plus asserted literals. Both solver renderings come from that same IR.

1. Encode each index in `ceil(log2 L)` little-endian bits. Add exact range and
   pairwise adjacent strict-order comparators.
2. Select public x and canonical y through deterministic constant mux trees.
   A sign bit selects y or `-y`.
3. Represent `Fp`, where `p=2^q-1`, by canonical q-bit words. Addition uses
   end-around carry; multiplication uses AND partial products, carry-save
   compression and Mersenne folding. The all-ones residue is canonicalized to
   zero. Every gate receives a full Tseitin definition.
4. Start from the first selected affine point and perform four mixed Jacobian
   additions. Infinity, equality, inverse, doubling and zero-y branches are
   explicit. Assert non-infinity and compare the final projective point with R
   without inversion.
5. Export ordinary DIMACS CNF and CryptoMiniSat-compatible CNF-XOR. Hash the
   semantic IR, gate IR, rendering metadata and formula bytes.

The source may adapt the repository's generic Mersenne selector circuit in
`research/prime31_shared_coefficient_membership_20261118/native/src/circuit.rs`,
but the new five-slot/distinct-order implementation must be owned and tested
inside this study. The earlier eight-slot weighted formulas are prior evidence,
not candidate inputs.

## 4. Equivalence and adversarial controls

Before a scientific solver call, native tests must pass:

1. exhaustive canonical addition and multiplication for `p=31`, with
   deterministic samples at `p=127`, `p=8191`, and `p=131071`;
2. exhaustive circuit/direct-EC agreement for every signed five-distinct
   assignment of a small `p=31` relation and every reachable target;
3. exhaustive circuit/direct-EC agreement over both p8191 B8 and B16 semantic
   spaces for the registered planted and absent targets;
4. exact reproduction of the four public column censuses and inherited
   planted/absent truth labels without reading parent witnesses;
5. deterministic byte-identical IR, CNF and CNF-XOR rendering;
6. refusal of out-of-range, repeated, unordered and malformed selectors;
7. refusal after flipping one semantic bit, one gate-output bit, one point
   coordinate, one target coordinate, or one formula literal in a positive
   control;
8. strict DIMACS/XOR parsing, complete-model circuit reevaluation and
   independent affine EC replay.

The isolated truth grader may enumerate assignments and recover labels. The
candidate generator and solver process must record all forbidden counters as
zero and may receive only the public IR/formula.

## 5. Frozen solver arms and negative custody

The required primary arms are:

- **C-CNF:** CaDiCaL 3.0.1 on ordinary CNF, one thread, with a DRAT proof for
  every UNSAT result;
- **C-XOR:** CryptoMiniSat 5.8.0-rust1 on CNF-XOR, one thread;
- **C-CMS:** the same CryptoMiniSat build on ordinary CNF, retained to isolate
  the effect of native XOR rows.

The repository native CNF and CNF-XOR solvers may run as named diagnostics on
the identical formulas, but they cannot substitute for either primary solver.
The prior expanded and compact F4 receipts are immutable structural
references and are not rerun.

Toolchain source archives, patches, compiler versions and executable hashes
must be frozen in a committed receipt before G0. Pin `drat-trim` by commit and
hash its source and executable. An UNSAT row is complete only if the formula
hash matches, CaDiCaL exits UNSAT, the proof checker accepts the proof against
those exact bytes, and the independent finite truth agrees. CryptoMiniSat
UNSAT is accepted only as a backend result after the corresponding C-CNF proof
passes. SAT models must be fully re-evaluated gate by gate and replayed on E40.

## 6. Frozen cells, order and resource limits

Use the inherited public coordinates:

| gate | `p,B,L` | planted target | absent target | role |
| --- | --- | --- | --- | --- |
| G0 | `8191,8,5` | `(7706,1806)` | `(0,2791)` | exact/no-choice-column control |
| G1 | `8191,16,9` | `(1283,3333)` | `(1,1857)` | first selector discriminator |
| G2 | `131071,16,8` | `(79498,55590)` | `(0,81538)` | held field-width control |
| G3 | `131071,32,11` | `(48707,113968)` | `(0,81538)` | held support-size control |

For each gate, generate both formulas once, then run planted and absent in
alternating backend order. G0 must complete correctly in all three primary
arms. Admit G1 only after G0; admit G2 only after both G1 rows complete in
C-CNF and C-XOR; admit G3 only after G2. A failed proof check, wrong model,
wrong label, or replay mismatch invalidates the implementation and stops all
later gates.

Each solver and proof-checker child receives one thread, a 2 GiB address-space
cap and 120 seconds. Formula and proof files each have a 2 GiB hard cap. Stop
an arm after two consecutive timeouts or one memory refusal. Preserve the
first bounded outcome; do not retry, change branching, change preprocessing,
raise a cap, or tune the encoding after observing a registered row.

## 7. Accounting and decision rules

Record per formula: semantic bits, Boolean variables, AND/XOR/mux/comparator
gates, field additions/multiplications/zero tests, assertions, CNF clauses,
XOR rows, bytes and generation work. Record per solver: status, exit/signal,
wall/user/system time, peak RSS, conflicts, decisions, propagations, restarts,
learned clauses where exposed, model/proof bytes, checker work and replay work.
Unavailable counters are null, never zero.

Also record the exact semantic-assignment count and the parent's complete 2+3
field/group ledger. Do not convert clauses, propagations or conflicts into
group additions. Shared-host wall time is diagnostic only.

- **Encoding rejection:** a required G0/G1 row times out, runs out of memory,
  returns UNKNOWN, fails proof/model checking, or disagrees with exact truth.
- **Finite SAT candidate:** C-CNF and C-XOR complete the G1 planted/absent pair
  with checked outputs and zero forbidden counters. This admits G2; it is not
  a scaling result.
- **Held-panel candidate:** all G0--G3 rows complete with checked outputs and
  solver-native work growth materially below exhaustive signed assignment
  growth on the declared finite panel. This justifies a separately frozen
  larger-B study; it does not establish an asymptotic bound.
- **Not competitive:** all rows complete but solver-native work grows at least
  as fast as the transparent assignment frontier or is already decisively
  larger at the held rungs. Record the units separately and stop this encoding.

No outcome here establishes M61 relation yield, rank, sparse linear algebra,
arbitrary-target descent, an ECDLP exponent, or a matched-rho comparison.

## 8. Prior repository evidence and sources

- The Prime31 eight-slot selector campaign produced roughly 861,000 variables
  and 2.99 million CNF clauses at 31 bits and stopped every backend at B4. The
  present arm has five ordered distinct slots, four additions and 13/17-bit
  fields; that is the material distinction being tested.
- The Prime31 Kummer selector reduced formula size but its registered B2 rows
  still stopped unknown. It is not the same E40 predicate.
- `research/sat_smt_prime_field_m3_leads_20261206/` proposes m3 AllSAT but
  records no executed harness. The existing `prime_field_smt.rs` work covers
  a different m2 decomposition predicate.
- Petit--Kosters--Messeng, PKC 2016, and Semaev ePrint 2004/031 supply the
  prime-field relation context. Soos--Nohl--Castelluccia, SAT 2009, supplies
  the native-XOR solver context.

The repository KB executable is unavailable in this runtime, so this review
is bounded to repository evidence and the cited primary sources. It makes no
novelty assertion.

A planned cell is not an executed experiment. Generator, grader, runner,
toolchain receipt and proof checker must be committed before G0.
