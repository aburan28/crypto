# Frozen protocol: prime-field m3 projected-AllSAT screen

Date: 2026-12-08 UTC. Draft PR: #7281. Status: prospective. No formula,
candidate solver call, or experiment result exists under this protocol. Every
statement about the proposed experiment is `[pcc:unverified]`.

## 1. Question and corrections to the inherited proposal

This study asks whether incremental SAT can return and exhaust canonical
three-point prime-field relations cheaply enough to remain a relation-oracle
lead after exact comparison with a native 2+1 table. It is a bounded
representation screen, not a complete ECDLP or speedup claim.
`[pcc:unverified]`

The inherited note
`research/sat_smt_prime_field_m3_leads_20261206/README.md` cannot be executed
as written:

1. Three factor-base points and a fixed target obey
   `S4(x1,x2,x3,xT)=0`, with compatible point lifts, not a four-argument
   `S3`. The candidate predicate here is the stronger exact group equation
   `s1 P_i + s2 P_j + s3 P_k = T`.
2. The number of satisfying models is intrinsic relation yield. It is not a
   SAT trial count and cannot be compared to native 2+1 probes as though the
   units were equal.
3. An AllSAT blocker must mention only the canonical index and sign bits.
   Blocking the complete Boolean model would enumerate auxiliary gate
   assignments rather than relations.
4. The existing cvc5 m2 panel returned `unknown` on all frozen 20-bit QF_BV,
   QF_FF and S3 encodings. This successor does not retry cvc5 or add Z3.

The tracking line initially named `p=8191`. That curve has
`#E=8024=136*59`; its order-59 subgroup has only 29 nonzero classes modulo
sign, so a B32 prime-subgroup factor base is impossible. The registered
ladder instead uses the already certified Mersenne field `p=131071`, where
`#E=131017=37*3541` and all three base sizes fit without signed duplicates.
This correction precedes source and measurement. `[pcc:unverified]`

## 2. Prior work and fixed interpretation

Sources checked before choosing this design:

- `research/sat_smt_leads_20261114/07-homogeneous-allsat/` and
  `09-solution-rich-regime/`: binary-field AllSAT had 4.4x--7.2x more
  conflicts per curve relation than per-target SAT and lost to the native
  linear scan.
- `research/prime_field_smt_20261005/` and `src/bin/prime_field_smt.rs`:
  prime-field m2 cvc5 controls, including the frozen `unknown` outcomes.
- `research/ic_m3_sweep_window_20261118/REPORT.md`: the improved native m3
  rootfind-subtract arm retained the `r^(2/3)` balance and remained 91x/107x
  its matched rho reference on the two reported cells. `[pcc:unverified]`
- `research/m61_dickson_m5_sat_20261208/` and
  `research/m61_dickson_m5_cnf_b16_20261208/`: typed Mersenne-field Boolean
  arithmetic, exact selector models, and the direct m5 CNF rejection at B16.
- `research/m61_root_relation_20261126/triple_intersection.md` and
  `toy_relation_rank.md`: certified E40 toy parameters, cofactor projection,
  exact triple inventories, and rank handling over `F_3541`.
- The repository lead note's Semaev/Petit and finite-field SMT references.
  A read-only search of the connected cryptography research ledger found no
  later prime-field m3 projected-AllSAT result or correction.

The proposed novelty is narrow: exact projected enumeration and rank-aware
costing on this prime-field predicate. Summation polynomials, selector SAT,
AllSAT blocking, and 2+1 lookup are established methods. No priority or
asymptotic novelty is asserted. `[pcc:unverified]`

## 3. Static asymptotic ceiling

Let the prime subgroup have order `r` and the factor base have `B` variables.
A random target has expected signed-triple yield `Theta(B^3/r)`. Collecting
`Theta(B)` independent rows therefore needs `Theta(r/B^2)` target queries,
even if each query is answered perfectly in constant time. Sparse linear
algebra costs `Theta(B^2)`. Balancing

```text
r / B^2 = B^2
```

gives `B=Theta(r^(1/4))` and total work `Theta(r^(1/2))`. A perfect m3 query
oracle can at best meet the generic square-root exponent before setup,
recovery and target descent; it cannot produce the program's `r^(2/5)` goal.
The measured report must retain this ceiling regardless of the finite SAT
outcome. `[pcc:unverified]`

## 4. Frozen curve and nested factor bases

Use only the public synthetic curve

```text
E/Fp: y^2 = x^3 - 3x + 40
p = 131071 = 2^17 - 1
#E(Fp) = 131017 = 37 * 3541
h = 37
r = 3541
```

The root source is the certified order-102 multiplicative subgroup generated
by `z=37206`. In exponent order `t=0,...,101`, try `x=z^t`, take the
canonical finite lift `(x,min(y,p-y))` when it exists and `y!=0`, project it
by `[h]`, discard infinity, canonicalize the projected sign, and discard a
projected point if its x-coordinate has appeared before. The resulting list
must contain exactly 52 canonical signed classes: 54 source x-values lift,
the lift at exponent 29 (`x=121510`) is killed by `[37]`, and the finite
projections at exponents 57 and 90 are negatives with shared `x=66764`.
The earlier count of 53 referred only to finite survivors and did not fold
that signed duplicate. The nested factor bases are the first 8, 16 and 32
canonical classes. Any count, order, on-curve, subgroup, zero, or
signed-duplicate mismatch invalidates the implementation before a candidate
call. `[pcc:unverified]`

Choose `G` as the lexicographically first canonical nonzero point obtained by
scanning ordinary curve lifts in increasing x, projecting by `[37]`, and
excluding every signed B32 base point. Since `r` is prime, the required checks
`[r]G=O` and `G!=O` establish order `r`. This rule fixes `G` without using a
factor-base logarithm.

For base size `B`, the canonical semantic domain is

```text
0 <= i < j < k < B
e1,e2,e3 in {0,1}
(-1)^e1 P_i + (-1)^e2 P_j + (-1)^e3 P_k = T.
```

It contains exactly 448, 4,480 and 39,680 assignments at B8, B16 and B32.
Repeated indices, unordered indices, infinity terms and noncanonical base
signs are outside the domain. `[pcc:unverified]`

## 5. Targets and truth quarantine

Each rung has two complete-enumeration controls:

- **planted:** `P_0 + P_1 - P_2`, after checking it is finite and nonzero;
- **absent:** the first nonzero scalar target `[k]G`, scanning the deterministic
  SplitMix64 scalar stream below, for which the isolated exhaustive grader
  finds no canonical triple.

The rank stream uses the first 16 distinct nonzero scalars from SplitMix64
state `0x6d33a11520261208`; each output maps to
`k=1+(word mod 3540)`, with duplicates rejected. Selection is independent of
relation presence. The exact scalar list and coordinates are written to the
fixture manifest before any formula is built.

The planted witness and absent-label search stay in an isolated fixture/grader
binary. A candidate relation file contains only schema, curve, ordered public
base points and target coordinates. It contains no scalar, expected label,
witness, factor-base logarithm, pair table, half table, truth inventory or
rank state. The formula builder and solver process may read only that relation
file. Forbidden-input counters for every excluded category must remain zero.
The exhaustive truth sets are disclosed to the analyzer only after the
matching candidate children exit. `[pcc:unverified]`

## 6. Canonical Boolean IR and model projection

The candidate is a typed acyclic Boolean circuit over the relation file:

- three binary index words and three sign bits are allocated first;
- each index is in range and the indices are strictly increasing;
- constant-time mux trees select affine base coordinates;
- signs select canonical y or its field negation;
- two complete Jacobian mixed additions handle equality, inverse, tangent,
  infinity and `y=0` branches explicitly;
- projective equality constrains the result to the public affine target;
- all field operations use exact 17-bit Mersenne reduction modulo `2^17-1`.

Ordinary Tseitin CNF is rendered once per target. A SAT model is independently
reevaluated gate by gate, decoded, and replayed with separate affine group
arithmetic. Its blocking clause is the negation of exactly the semantic prefix
(the three index words and three signs). It has no auxiliary literals. The
next solve reuses the same incremental solver and learned clauses. Full
enumeration ends only at `UNSAT`; timeout, resource stop or unknown is not a
negative verdict.

Before release build, tests must establish:

1. field and complete-addition agreement on deterministic p127 and p131071
   samples, including every exceptional branch;
2. exact circuit/direct-group agreement on every B8 semantic assignment and
   deterministic samples at B16/B32;
3. on p127, existential sign agreement between exact triples and the
   four-abscissa S4/common-S3-root diagnostic;
4. deterministic IR/CNF bytes and strict DIMACS parsing;
5. one-to-one semantic decoding and projected blocking, including a mutation
   proving that changed auxiliary bits cannot create another relation model;
6. rejection of malformed order, repeated index, off-curve point, wrong
   subgroup, target mutation, model mutation and forbidden-input mutations.

The S4 diagnostic is a test oracle only; it does not replace exact signed EC
semantics or enter a candidate formula. `[pcc:unverified]`

## 7. Arms and charged work

### A. CaDiCaL projected AllSAT (primary)

Use the pinned `cadical-sys 0.8.0` wrapper (CaDiCaL 3.0.1), one thread,
incremental ordinary CNF, and one projected blocker after each checked model.
Record cumulative and per-solve conflicts, decisions, propagations, restarts,
models, blockers, blocker literals/bytes, model-output bytes, formula build
operations/bytes, replay additions, process CPU, wall and peak RSS.

### B. CryptoMiniSat projected AllSAT (G0 cross-check)

Use the repository-patched `cryptominisat 5.8.0-rust1` wrapper in ordinary-CNF
mode, one thread, with the identical projected blockers. Run it only on the
two B8 full-enumeration controls. It is an encoding/backend cross-check, not a
second scaling ladder.

### C. Native exact 2+1 reference

Build one signed-pair hash table per B, then scan signed third points for each
target, normalize every hit to the same `i<j<k` signed row and deduplicate it.
The table never enters SAT. Record setup and query group additions, pair
entries, probes, equality checks, table bytes, duplicate removals, row replay,
process CPU, wall and peak RSS. It must return exactly the grader's canonical
set.

### D. Isolated exhaustive grader and incremental rank

Enumerate all 448/4,480/39,680 canonical assignments only after candidate
exit. Record assignments and affine additions. Insert checked coefficient
rows into deterministic incremental elimination over `F_3541`; record field
operations, dependent rows, rank after each target, and the cost to the first
rank-increasing row. SAT and native rank collectors receive the same target
stream but may choose different first independent rows.

The final cost model additionally reports the unavoidable
`Theta(r/B^2)` query count, `Theta(B^2)` sparse linear algebra, witness
extraction/replay, and generic target descent. No finite timing may omit those
phases or be called an end-to-end attack. `[pcc:unverified]`

## 8. Registered order, limits and gates

Every solver control has a cumulative 120-second wall limit, 2,147,483,648
byte address-space limit and 2,147,483,648-byte formula/output limit. A rank
stream target has a 30-second cumulative candidate limit. All children use
null stdin and fixed locale/thread variables. Calls are at most once; there
are no changed seeds, raised caps, phase retries or post-outcome encoding
changes.

The order is:

1. commit this protocol;
2. commit source, tests, lockfile and a release executable receipt;
3. generate and commit the fixture/relation manifests and pre-call custody;
4. run all four B8 complete controls: CaDiCaL planted/absent, then
   CryptoMiniSat planted/absent;
5. run the isolated B8 grader/native comparison;
6. only if G0 passes, run the 16-target CaDiCaL/native rank stream;
7. only if its gate passes, repeat the two full controls, grader/native
   comparison and rank stream at B16 with CaDiCaL;
8. only if the B16 gate passes, repeat at held-out B32.

Global invalidators are a source/receipt mismatch, malformed formula, rejected
model, replay failure, candidate/native/grader set mismatch, nonzero forbidden
counter, duplicate projected model, or a claimed `UNSAT` without complete
projected exhaustion. Preserve artifacts and make no scientific
classification after an invalidator.

A rung is **solver-complete** only when every required full-enumeration row
reaches checked `UNSAT` after all checked models, and every required rank
stream target returns a checked verdict within its cap. G0 additionally
requires agreement of both solvers. Any timeout, resource stop or unknown
rejects this direct projected-AllSAT representation at that rung and stops
advancement.

B16 advances to held-out B32 only if it is solver-complete and either:

- candidate CPU per independent rank gain is at most 32 times the native 2+1
  reference; or
- both candidate CPU growth and conflicts-per-rank growth from B8 to B16 are
  strictly below the native pair-setup frontier of 4x.

The same ratios are reported at B32 but do not establish an asymptotic result.
If the candidate is slower by more than 32x and does not beat the 4x growth
frontier, the lead is exhausted as a direct relation collector. A passing
finite panel permits only a separately frozen larger-field experiment; it
does not permit an M61 run or a PCC claim. `[pcc:unverified]`

## 9. Custody and reporting

All source, formulas, models, blockers, manifests, command records, raw
outputs, analysis, reports and benchmark records remain in Git. No S3 action
is attempted. The protocol/source/receipt commit must predate fixture
generation and every candidate call. The final package must include raw and
normalized costs, exact hashes, a result PDF, one decision-relevant visual,
an independent replay summary, a benchmark record and the complete PR run
metadata. `[pcc:unverified]`
