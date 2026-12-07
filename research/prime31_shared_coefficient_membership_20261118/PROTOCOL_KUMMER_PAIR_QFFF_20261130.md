# Prime31 pair-domain finite-field theory experiment

Frozen 2026-11-30 before candidate implementation, query generation, solver
download, or solver execution. This is a local, Git-only experiment under the
owner's instruction to ignore S3 storage. All prospective findings are
`[pcc:unverified]`; this protocol mints no PCC claim.

## Question and bounded hypothesis

The exact pair quotient from PR #5887 reduced the direct B2 Kummer bit-blast to
141,460 Boolean variables, 73,151 AND gates, 68,202 XOR rows, and 219,464
ordinary XNF clauses. Both the source-linked DPLL(XOR) solver and
CryptoMiniSat stopped `unknown` on their first independently satisfiable B2
target in every frozen arm. The pair quotient itself passed exhaustive toy and
Prime31-B2 equivalence; the remaining monolithic field-bit graph failed.

This successor keeps the same four public pair domains but changes the
relation representation. Each pair class is one Kummer state `(infinity,x)`.
Two existential Kummer states `u,v` and the public finite target satisfy

```text
AddK(r01,r23,u)
AddK(r45,r67,v)
AddK(u,v,target).
```

The primary candidate sends these six state abscissae directly to cvc5's
prime-field theory over `F_(2^31-1)`. It does not bit-blast field arithmetic.
The falsifiable hypothesis is:

> Native finite-field reasoning over four exact `O(B^2)` pair domains solves
> the frozen planted ladder with charged work growing below the generic
> eight-leaf `B^4` meet-in-the-middle frontier, without constructing a
> four-slot support or using hidden labels.

A finite small rung is diagnostic, not an exponent certificate. Timeout, OOM, or
`unknown` is an engineering outcome, not a theory lower bound. Domain
polynomials of degree `Theta(B^2)` are charged in full and do not themselves
establish an improvement. [pcc:unverified]

## Frozen arms

All arms consume the same typed pair-domain IR and exact five-case `AddK`.

1. `product-gb`: each finite pair domain is constrained by
   `prod_(a in D_i)(x_i-a)=0`, represented as a deterministic balanced product;
   cvc5 1.4.2 uses `--ff-solver=gb`.
2. `product-split`: byte-identical query, cvc5 1.4.2 uses
   `--ff-solver=split`.
3. `disjunction-split`: replace each product equation only with the exact
   disjunction of domain equalities; use `--ff-solver=split`. This distinguishes
   high-degree polynomial cost from finite-domain branching.
4. `lazy-support`: only if all three cvc5 arms fail to return independently
   replayed SAT at
   B2, use the repository CDCL lazy-clause interface. Three selected pair
   classes and the target trigger an exact scan of the fourth public pair
   domain. The callback returns globally valid guarded support clauses. Every
   scanned entry, group operation, emitted literal, retained clause, and byte
   is charged. It may not return a witness outside the SAT model.

The fallback is preregistered now so a negative cvc5 result cannot tune its
predicate or stop rule. Its worst-case `Theta(|D|^4)=Theta(B^8)` search is an
explicit rejection risk; only measured sub-`B^4` leaf growth could advance it.

## Exact state and relation encoding

For each pair domain, finite states have distinct abscissae and the infinity
state is unique. The product arm asserts exactly one of:

```text
infinity and x = 0
not infinity and product(x-a for finite a in domain) = 0.
```

The disjunction arm substitutes an OR of exact `(infinity,x)` equalities. Each
hidden state asserts `infinity implies x=0`. For states `A,B,C`, `AddK(A,B,C)`
is the disjunction of the same five cases used by the independently tested Rust
predicate:

```text
A=O, B=O, C=O
A=O, B!=O, C!=O, xB=xC
A!=O, B=O, C!=O, xA=xC
A!=O, B!=O, C=O, xA=xB
A!=O, B!=O, C!=O, S3(xA,xB,xC)=0.
```

`S3` is emitted from the frozen short-Weierstrass formula, with all constants
reduced canonically in `F_p`. The target is always finite. Product factors are
sorted by canonical state and built by a fixed balanced recursion. Record
unexpanded factors, normalized monomials if exposed, maximum degree,
multiplication depth, term count, query bytes, and hashes.

No pair-of-pair Cartesian product, four-slot message, half table, complete
assignment table, secret scalar, planted word, known index, or known sign may
enter an encoder, solver, or theory callback.

## Frozen inputs and order

- Curve, subgroup, generator, canonical factor base, eight odd slot weights,
  pair construction, and target stream are unchanged from the pair-incremental
  protocol.
- Development sizes are `B = 2,3,4,6,8`.
- Held-out sizes are `B = 12,16,31`; they remain unopened until every
  development gate passes.
- Existing panel seed is `0x7738423442383231`.
- At each B, use the lowest four finite planted targets in trial order
  `0..32`, followed by `Natural(0)`. Only the public relation and positive
  control label cross the producer boundary.
- Arm order is product-gb, product-split, disjunction-split. Query order is
  ascending planted trial, then natural-00. There are no retries or seed/order
  changes.

The machine-readable contract and target order are in
`protocol-kummer-pair-qfff-v1.json` and `kummer-pair-qfff-seeds-v1.json`.

## Tool and resource freeze

- Candidate solver: official cvc5 1.4.2 Linux x86-64 static GPL archive,
  release asset `cvc5-Linux-x86_64-static-gpl.zip`. Record archive SHA-256,
  executable SHA-256/BLAKE3, ELF Build ID, `--version`, and all arguments before
  the first formula is generated.
- One solver thread, 60,000 ms cvc5 per-query limit, 65,000 ms outer kill,
  4 GiB address-space limit, and no more than 100 million reported resource
  steps where cvc5 exposes them.
- Formula construction has a separate 60 s / 4 GiB bound and is charged even
  if solving never begins.
- Enable stable cvc5 statistics. Missing conflict, GB, learned-clause, or memory
  counters are recorded as unavailable with a reason, never as zero.
- Process wall and RSS are L0 diagnostics. Deterministic construction counts,
  solver statistics, exact status, and independent replay are primary.

The historical cvc5 1.4.1 result at commit `014a4835b91` is context only: its
20-bit, B4096 two-summand bit/trie encodings all returned `unknown` at 120 s.
It is neither byte-identical nor a matched performance control for this compact
pair-domain system.

## Correctness gates before Prime31 solving

1. Exhaust all Kummer triples on `y^2=x^3+2x+3` over `F_31` and compare each
   five-case `AddK` result with independent affine lifts.
2. For an independent toy B2 eight-slot fixture, enumerate every index/sign
   assignment and demonstrate equality of direct, pair-domain, product-domain, and
   disjunctive-domain target sets.
3. On Prime31 B2, independently enumerate all 65,536 index/sign assignments.
   Each frozen planted target must be classified SAT before a solver runs.
4. For every solver SAT model, independently check field equations, domain
   membership, all three `AddK` relations, decode four pair entries, enumerate
   the 16 representative negation masks, and replay the exact eight-leaf affine
   target.
5. Reject one mutation in each pair state, each infinity flag, `u`, `v`, target,
   curve coefficient, domain factor, model field value, recovered index, and
   recovered sign.
6. Product and disjunction encodings must agree on exhaustive toy truth and all
   terminal Prime31 answers. A solver `unsat` is not accepted without a separate
   exact oracle at that size.
7. Two formula generations must be byte-identical after timing/resource fields
   are removed.

## Metrics and full accounting

Record, by B/target/arm:

- pair probes, additions, negations, retained classes, duplicates, witness bytes;
- finite roots per domain, infinity entries, product factors, degree, depth,
  disjuncts, SMT terms/assertions/variables, query bytes and content hashes;
- setup CPU/wall/RSS and solver CPU/wall/RSS;
- cvc5 result, resource steps, decisions, conflicts, lemmas, GB calls,
  reductions, splits, basis/monomial maxima, and memory when exposed;
- lazy callback invocations, partial patterns, support scans, scanned entries,
  field/group operations, clauses/literals, CDCL work, and retained storage;
- model parse, 16-mask recovery, affine replay, mutation work, and verifier cost;
- forbidden four-slot, half-table, full-enumeration, secret-label, and fallback
  counters, all of which must remain zero in candidate processes.

Setup plus every failed query is included. Witness extraction and verification
are never omitted from a positive row.

## Advancement and stop rules

- Run all three cvc5 B2 arms even if an earlier arm fails. Stop an arm after its
  first planted `unknown`, timeout, OOM, malformed model, or rejected model; do
  not run its later B2 targets.
- Advance a cvc5 arm to B3 only if all four B2 planted targets return replayed
  SAT. Advance the lazy arm only under the same rule.
- At every development B, all four planted controls must return replayed SAT,
  product/disjunction terminal answers must agree, forbidden counters must be
  zero, and independent replay must pass.
- Keep a candidate open only if deterministic charged work against B has an
  upper confidence slope below 4 in leaf-base units and no setup component is
  already `Omega(B^4)`. Fewer than three completed sizes cannot establish this
  gate.
- Open B12/B16 only after all five development sizes pass. Open B31 only if the
  held-out slope remains below 4 and memory is below the explicit `B^4` table
  comparator.
- Only a replayed B31 result may replace the oracle in the complete
  rank-31/1,024-target pipeline. Then compare cold, 64-target, and 1,024-target
  complete costs with explicit MITM/shared BSGS and matched rho.

If every arm closes at B2, the bounded conclusion is only that compact
pair-domain cvc5 1.4.2 and the frozen lazy-support propagator failed under these
resources. It does not reject other finite-field solvers, unrestricted solver
engineering, or a new representation.

## Sources checked before freeze

- cvc5 1.4.2 finite-field theory reference and official release: native prime
  fields, `gb` and `split` solvers, and experimental `ff.bitsum`.
- Ozdemir et al., *Satisfiability Modulo Finite Fields*, IACR ePrint 2023/091.
- The repository's exact two-summand QF_FF implementation and frozen negative
  result at commit `014a4835b91`.
- Repository `examples/koblitz_s5_sat_instance.rs`: an unmeasured binary-field
  `lazy_s3` root/final-theory ancestor using guarded clauses.
- Repository `src/cryptanalysis/sat.rs`: tested lazy-clause installation at the
  current trail and conflict backjumping.
- PR #5887 complete pair-incremental report and raw B2 evidence.
- The owner-private research ledger was read at revision current on 2026-11-30;
  it contained no Prime31 pair-domain QF_FF or lazy-Kummer record.

The repository KB wrapper and lead atlas remain unavailable in this checkout.
The source review is therefore bounded and makes no novelty claim.
