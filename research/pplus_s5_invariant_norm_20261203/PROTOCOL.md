# Protocol: explicit symmetric-invariant S5 norm admission

Date frozen: 2026-12-03 UTC. Branch:
`codex/pplus-s5-invariant-norm-20261203`. Draft PR: #6698. Standing:
prospective deterministic structural certificate, `[pcc:unverified]`.

This protocol is frozen before certificate source, a certificate execution, or
an outcome exists. It tests whether an **explicit** symmetric-invariant-ring
formulation can supply the requested strictly subquadratic exact zero/miss
query. It is not a speed benchmark, an ECDLP solver, a Prime31 target run, or a
universal lower bound on all non-enumerative arithmetic circuits.

## 1. User requirements and admission boundary

| Requirement | Frozen treatment |
|---|---|
| continue the Prime31 `p+1` / S5 workstream | start from the merged block-Krylov result in `research/pplus_s5_block_krylov_20261202/` |
| Rust | producer, independent verifier, replay, and any result-generating renderer are native Rust |
| subquadratic pair-spectrum query | both exact retained field state and charged field work must be `o(n^2)` by a proved recurrence, not a finite-size fit |
| Dickson-substituted PKM/Semaev elimination | retain the actual Dickson quotient and target-specialized S5 definition; do not substitute a generic factor-base experiment |
| `m>3`, especially `m=7` | this round addresses the S5 kernel needed before a larger arity can be justified; it makes no `m=7` claim |
| no S3 | `s3_oracle=0`; no object-store input or output |
| no cross-target amortization | every conditional target process is cold and independent; `cross_target_cache=0` |
| no pair tensor or root grid | neither may be built, retained, or used as an oracle |
| seeds and zero knowledge | deterministic, `seed_manifest=null`; public inputs, `zkp=0` |
| exact witness and miss | mandatory if and only if an algorithm passes the structural admission stage and a target run becomes authorized |
| big speedup | no performance wording is permitted unless a later protocol admits and measures a complete matched algorithm |

The broad requirement remains open if this explicit representation stops. A
theorem-scoped stop is not evidence that a non-enumerative cyclic-resultant,
transfer-matrix, or other straight-line circuit cannot exist.

## 2. Literature and repository receipt

The repository KB wrapper was queried with `status` and searches for quotient-
algebra norms, special resultants, power projection, modular composition, and
the negative form of a subquadratic pair-spectrum query. Every command returned
exit 127 because no `research-kb` executable is configured. **KB unavailable**;
no novelty or absence claim follows.

Committed evidence read first:

- `research/pplus_s5_block_krylov_20261202/{PROTOCOL.md,REPORT.md}`. Its actual
  S5 first resultant has trace degrees `1,3,10` at `n=1,2,4`, matching the
  unordered-pair orbit count, while its block and off-diagonal states saturate
  the full ordered-pair dimension. `[RECORDED] [pcc:unverified]`
- The source and replay records under that study's `evidence-local/`. This
  round does not recompute or rewrite them.

Primary sources read before design:

- Bostan--Flajolet--Salvy--Schost, *Fast Computation of Special
  Resultants*, especially the quotient algebra with its `mn` monomial basis:
  <https://cs.uwaterloo.ca/~eschost/publications/BoFlSaSc05.pdf>.
  `[pcc:unverified]`
- Poteaux--Schost, *Modular composition modulo triangular sets and
  applications*, especially the representation of a triangular quotient on
  its complete monomial basis and the near-linear dependence on total quotient
  dimension:
  <https://cs.uwaterloo.ca/~eschost/publications/mulmodcomp.pdf>.
- Kedlaya--Umans, *Fast Modular Composition in any Characteristic*, section
  5.2 on modular power projection:
  <https://users.cms.caltech.edu/~umans/papers/KU08b.pdf>.
- Neiger--Salvy--Schost--Villard, *Faster Modular Composition*:
  <https://arxiv.org/abs/2110.08354>, and their 2026
  *Faster modular composition using two relation matrices*:
  <https://arxiv.org/abs/2601.17422>.
- van der Hoeven--Lecerf, *Fast modular composition using spiroids*:
  <https://www.texmacs.org/joris/fftcomp/fftcomp.html>.
- Villard, *Elimination ideal and bivariate resultant over finite fields*,
  especially the quotient-algebra dimension and randomized/genericity
  conditions:
  <https://perso.ens-lyon.fr/gilles.villard/BIBLIOGRAPHIE/PDF/vil23.pdf>.

These sources provide fast algorithms measured in the degree or total
dimension of the represented quotient. Substituting a quotient of degree
`N=Theta(n^2)` does not itself provide an `o(n^2)` algorithm in the side
length `n`. This is a prior-art boundary, not a lower bound against a circuit
which avoids that quotient representation. `[FT]`

The workspace `verified-tooling`, `report-evidence`, `research-visuals`, and
`experiment-protocol` skills were read from their primary repository. The
canonical encrypted `experiment-protocol` skill body was inaccessible in this
runtime (`VLT1` payload), so this deterministic theorem/certificate round uses
the frozen Markdown contract below and does not claim an
`experiment.protocol/v1` export. `[pcc:unverified]`

## 3. Exact algebraic object

Use the same public field, curve, target abscissas, Dickson polynomials, and
target-specialized fifth Semaev polynomial as the prior study:

```text
p = 2147483647
E: y^2 = x^3 + 2147483644*x + 21
G     = (1391443431, 177979044)
[17]G = (1960828035, 1167167028)

D_0(X)=2
D_1(X)=X
D_(j+1)(X)=X*D_j(X)-D_(j-1)(X)

A_n = Fp[X]/(D_n)
B_n = A_n tensor_Fp A_n
q_(n,r) = Norm_X4(S_5(a_n,X2,X3,X4,r)) in B_n.
```

Let `sigma` exchange the two tensor factors and define

```text
C_n = (B_n)^sigma.
```

Because S5 is symmetric in `X2,X3` and the eliminated `X4` algebra is the
same in both cases, `q_(n,r)` is fixed by `sigma`; this identity must be cited
from the prior native transcript or certified separately before use.

For any basis `e_0,...,e_(n-1)` of `A_n`, an explicit basis of `C_n` is

```text
e_i tensor e_i                                      for 0 <= i < n
e_i tensor e_j + e_j tensor e_i                    for 0 <= i < j < n.
```

The central proof obligation is therefore

```text
U(n) = n + n(n-1)/2 = n(n+1)/2
U(2n) + n = 4 U(n).
```

The readable proof must establish linear independence, spanning, and the
count. A Lean theorem must check the exact all-`n` counting recurrence and its
quadratic sandwich. The Lean arithmetic theorem alone is not allowed to stand
in for the invariant-basis argument.

## 4. Algorithm classes tested

The certificate distinguishes three classes rather than conflating them.

### A. Explicit invariant coordinates

An algorithm represents a general member of `C_n` by coefficients on the
basis above. Its representation dimension is exactly `U(n)`. This says
nothing by itself about a special compressed circuit for the single element
`q_(n,r)`.

### B. Unordered-factor enumeration

An algorithm computes a symmetric norm by streaming one diagonal factor for
each `i` and one squared off-diagonal factor for each `i<j`. It need retain no
pair list, but it emits exactly

```text
n diagonal + n(n-1)/2 off-diagonal = U(n)
```

distinct factors. The scoped lower bound is one emission per factor **inside
this enumeration model**. It is not a lower bound on a resultant or circuit
which combines factors without enumerating them.

### C. General quotient algorithms from the cited literature

The literature receipt records each algorithm's input dimension, randomness
or genericity assumption, output, and asymptotic cost after substituting the
explicit pair-quotient dimension. A fast univariate modular-composition
algorithm at degree `N` is not relabeled as subquadratic in `n` when
`N=Theta(n^2)`.

## 5. Native certificate and independent verifier

Create a standalone Rust crate in this study with no dependency on the main
cryptographic library.

The producer must:

1. use checked `u128` arithmetic;
2. emit canonical TSV for `n in {1,2,4,8,16,32,64,128,256}`;
3. record `ordered_slots=n^2`, diagonal and off-diagonal counts,
   `invariant_slots=U(n)`, `four_u_minus_u2=n`, and the exact adjacent-ratio
   numerator and denominator;
4. compute the counts from closed forms without enumerating roots, S5 values,
   or root pairs; and
5. emit the forbidden-operation counters in section 8 as zero.

The verifier must be a separate Rust binary with no shared source module. It
must:

1. parse the producer transcript strictly;
2. recompute `U(n)` by the independent recurrence
   `U(0)=0, U(k+1)=U(k)+k+1`;
3. stream the index predicate `0<=i<=j<n` only for the frozen bounded sizes,
   count it without retaining pairs, and match the recurrence and transcript;
4. check the all-row doubling identity and quadratic sandwich; and
5. reject a transcript whose middle `invariant_slots` field is incremented by
   one.

The bounded streamed index check is a verifier control, not the proposed
algorithm. Its operations are excluded from candidate work and reported
separately.

## 6. Formal and identity checks

Before reporting a structural stop:

- add a standalone Lean 4 module proving the recursive count formula,
  `U(2n)+n=4U(n)`, and bounds placing `U` between fixed positive multiples of
  `n^2` for `n>=1`;
- run `tools/lean/proof-gate.sh` on the actual module and retain `#print
  axioms`; no `sorry`, custom axiom, or unlisted `native_decide` is allowed;
- state in `PROOF_MAP.md` exactly which part is formalized and which invariant-
  basis argument remains a readable proof; and
- use the repository's native `identity.certificate/v1` tooling for the exact
  doubling identity if its schema can faithfully express the recursive
  sequence. If it cannot, record the schema mismatch rather than minting a
  misleading certificate.

No `PCC-*` claim is registered because the coordinate-input evaluator gate is
not met. All prose remains `[pcc:unverified]`.

## 7. Strict asymptotic decision rule

Apply exactly one outcome after the producer, verifier, Lean check, replay, and
corruption control agree:

- `EXPLICIT_INVARIANT_NORM_THETA2_STOP`: the exact invariant-coordinate
  dimension and factor-emission count are `U(n)`, the doubling identity is
  checked for all `n`, and every algorithm actually specified in classes A--C
  is costed in `Theta(n^2)` state, emissions, or total quotient dimension.
  This closes only those explicit classes. `[pcc:unverified]`
- `NONENUMERATIVE_DIRECT_NORM_LEAD`: an exact algorithm is written down which
  does not instantiate classes A--C and comes with machine-checked work and state
  recurrences having a fixed exponent below two (equivalently, for the
  power-of-two ladder, a fixed eventual adjacent factor `rho<4`). The circuit
  must include zero decision and witness/miss recovery. This outcome only
  authorizes a new target protocol; it is not an algorithm or speed pass.
- `INDETERMINATE_PROOF_GAP`: the counting identity checks, but a claimed class
  assignment or asymptotic recurrence cannot be proved. Retain the gap without
  a stop verdict.
- `INVALID_CERTIFICATE`: parsing, arithmetic, formal proof, replay, corruption,
  or forbidden-operation checks fail.

Finite ratios below four do not satisfy `NONENUMERATIVE_DIRECT_NORM_LEAD`.
Lower peak memory with `Theta(n^2)` factor emissions does not satisfy it.

## 8. Conditional Prime31 target stage

No Prime31 target process is authorized under
`EXPLICIT_INVARIANT_NORM_THETA2_STOP`. A target run becomes eligible only
after `NONENUMERATIVE_DIRECT_NORM_LEAD` is frozen in a new protocol which
specifies:

- fresh one-thread processes for `G` and `[17]G`, with no shared cache;
- exact actual-query zero decisions;
- a planted S5 zero with direct witness verification;
- a complete miss with a checkable inverse or equivalent finite certificate;
- source and binary hashes, caps, complete work/state ledgers, and independent
  replay; and
- at least three growing sizes with a theorem-backed asymptotic recurrence.

This conditional boundary preserves the requested witness/miss requirement
without running another algorithm that has already failed its asymptotic
admission test.

## 9. Custody, replay, and proof model

Before the first certificate execution, commit and push the protocol and all
source to PR #6698. The user has explicitly excluded S3, so Git is the only
resume and source-custody channel; no checkpoint upload is attempted. Record
the exact commit, Rust/Lean versions, commands, stdout, stderr, exit status,
and SHA-256 digests under `evidence-local/`.

Build and run locally with one thread and a 1 GiB RSS / 10 minute per-process
cap. This is a correctness certificate, not a timing measurement; wall time
and RSS are operational observations only. Rebuild from a clean target
directory, reproduce primary transcripts byte-for-byte, and execute the
corruption rejection.

All inputs are public and deterministic. `seed_manifest=null`, `zkp=0`.
Independent replay and Lean kernel checking are not zero-knowledge or a trusted
execution proof. Every result is `[pcc:unverified]`.

## 10. Required result artifacts

The result PR must contain:

- native producer and independent verifier source plus focused tests;
- immutable raw transcripts, hashes, replay, and corruption evidence;
- `PROOF.md`, the Lean module, `PROOF_MAP.md`, and proof-gate receipt;
- `REPORT.md` with a requirement-to-evidence table and exact scope;
- an editable explanatory diagram, a quantitative SVG generated only from the
  native transcript, and an inspected `REPORT.pdf` containing both; and
- if the stop outcome fires, a problem record naming the non-enumerative
  circuit and recurrence that would reopen the route.

No leaderboard, benchmark, or canonical performance graph changes unless a
later run measures a performance result. This structural certificate alone
does not qualify.
