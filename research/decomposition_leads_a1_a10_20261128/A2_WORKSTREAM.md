# A2 workstream: auxiliary-isogeny factor bases

Status on 2026-11-29: **open**. The next discriminating experiment is the
source-certified PKM isogeny degree ladder, beginning with the already sealed
`P2_isogeny_m4_t4` cell. A4 supplies the decision rule and matched cardinality
schedule; its measured degrees cannot be copied to A2 without an ideal- and
presentation-equivalence certificate. All findings below are
`[pcc:unverified]`.

## Typed correspondence correction

PKM Section 3.4 does **not** transport the target ECDLP from the target curve
to an isogenous curve. It chooses an unrelated auxiliary curve over the same
field and uses an auxiliary isogeny only to describe a structured set of field
elements. The correct graph is

```text
R' + H in E_aux(F_p)
  -- x-coordinate / fibre of phi:E_aux -> E_aux/H --> V subset F_p
  -- lift x through y^2 = f_target(x) --> F subset E_target(F_p)
  -- Semaev relation + sign recovery --> relation columns on E_target
  -- relation matrix / target descent --> target discrete logarithm
```

Here `H` is the deliberately killed kernel of the auxiliary isogeny. Therefore
`ker(phi) intersect G_target = {0}` and a dual recovery map on `G_target` are
not applicable: `phi` is not defined on the target curve. Target-log
preservation instead requires exact factor-base membership, recovery of point
signs and column identities, re-addition of every relation on `E_target`, and
final scalar verification. The existing `EXP-ISO-2ISOG-20261118` control is a
valid adjacent test of actual target-group transport, but it is not the typed
map used by PKM A2. `[pcc:unverified]`

The primary-source basis is Petit--Kosters--Messeng, PKC 2016, Sections
3.1--3.4, PDF SHA-256
`a53030a6cde720c354aebfb65b1eb01e07766ce2d26e543d77f2516c0a49ef5b`.
It defines `F = {(x,y) in E_target(F_p) : L(x)=0}` and writes `L` as a
composition of the rational x-coordinate maps of low-degree Velu isogenies on
`E_aux`; its Lemma 1 obtains a fibre of the required size when the terminal
image point is not 2-torsion. `[pcc:unverified]`

## Obligation ledger

| Obligation | Current state | Exact scope and remaining evidence |
|:--|:--|:--|
| Existence | supported for the published family | PKM Section 3.4 gives the auxiliary-isogeny construction. This is not a statement that a cheap suitable auxiliary curve exists for every requested parameter. `[pcc:unverified]` |
| Executable construction | supported on bounded instances; open at scale | The repository has generated and exhaustively checked concrete Velu chains and fibres. The search for `E_aux`, its smooth subgroup, failed candidates, coefficient work and repeated construction must remain charged. `[pcc:unverified]` |
| Map correctness | supported on tested fibres; certificate incomplete for the sealed degree cell | Current map sweeps checked all recorded fibre points through the composed rational map. The sealed `P2` msolve file pins the polynomial ideal, but its companion artifact does not yet expose `E_aux`, kernel generators, every Velu numerator/denominator, the terminal point and exceptional cases in one replayable certificate. `[pcc:unverified]` |
| Target subgroup/log preservation | not applicable to `phi`; relation recovery remains open | The auxiliary map does not act on `G_target`. Require root membership, target-curve lifting, sign/column reconstruction, relation re-addition and final discrete-log verification instead. `[pcc:unverified]` |
| Computational advantage | component evidence only | A degree-32 map produced repeated small-instance F4 component wins on a fresh opposite-order replication, but a later source replay changed equal-size selection and no full-rank cold pipeline was established. The held-out X1(2,8) signed-pair screen had mixed directions and no consistent two-rung multi-row gain. `[pcc:unverified]` |
| Scaling support | open | The finished isogeny `m=4,t=3` cell has degree 7; `m=4,t=4` reached only degree at least 7 before OOM. No finished `t=4,5,6` isogeny ladder exists. `[pcc:unverified]` |

The component evidence above supersedes treating the p=1009 degree-2 transport
control as the only laboratory evidence, but it still does not establish A2's
degree law or complete advantage. The strongest bounded negative screen so far
tested 56 placements, cosets and distinct chains at p=1000003 without a
confirmed relation-yield/cost gain; the later degree-32 component result shows
why that finite screen is not a family-wide closure. `[pcc:unverified]`

## Why A2 cannot inherit A4's measured degree

A4's `fulldiv` ideal represents a radical divisor constraint
`f(z) | (z^N-c)` after symmetric reduction. The PKM isogeny ideal represents a
chain of rational x-coordinate maps on an auxiliary elliptic curve, with
cleared denominators and a terminal fibre constraint. Equal `m` and equal
root-set cardinality `N` do not make these ideals equal. Groebner solving degree
also depends on generators, auxiliary variables, saturation, monomial order and
symmetrization. `[pcc:unverified]`

Consequently A2 may inherit only:

- A4's cells `m=4, N=16,32,64` and `m=5, N=8,16,32`;
- its one-process, kill-on-OOM resource semantics; and
- its rule that bounded degree is killed only by **finished** degrees rising by
  at least one at every successive doubling.

It may inherit A4's observed degree values only after an explicit
degree-preserving change of variables or a checked elimination equivalence
between the two ideals. No such certificate is present. `[pcc:unverified]`

## Strongest next discriminating construction and run

### 1. Attach a map certificate to the sealed system

Regenerate the existing p=786433, seed 1347112276 isogeny cells from the pinned
generator and emit a machine-readable certificate containing:

1. equations and orders of `E_aux` and `E_target`, the subgroup/coset point and
   kernel order;
2. for every Velu step, its degree and rational x-map numerator and
   denominator;
3. the terminal image x-coordinate, its non-2-torsion check, every exceptional
   denominator and the saturation convention used after clearing
   denominators;
4. the complete root fibre, proof/check that it has `N=2^t` distinct
   abscissae, the target-curve lift/sign table and stable factor-base column
   identifiers; and
5. a deterministic regeneration hash for the exact msolve input.

The archived files already fix useful identities. At workspace revision
`824c2f28d2764e3fd65e1d2e5265e0d6f4ed4fa2`, the isogeny `m=4,t=3` system
has 14 variables, 15 polynomials and SHA-256
`0c99d470ecad056b41ded9f51284920edabe9f59fd8122c162aa81979f613a0b`;
the `m=4,t=4` system has 18 variables, 19 polynomials and SHA-256
`833e9b07a4237ec9829c5eb0ec49c92f194d6ba7d9ab53b5287bb2ce647d5cb6`.
The certificate must reproduce these bytes or explicitly version an amended
system. `[pcc:unverified]`

### 2. Finish the existing high-memory frontier

Replay control `C2_isogeny_m4_t3` and require degree 7 and 21,736 maximum
columns. Then run the sealed `P2_isogeny_m4_t4` input with msolve 0.6.5 under
the published 58-GiB RSS and 10-hour wall limits. The prior run was incomplete:
it reached degree at least 7, 176,786 rows by 210,227 columns, 3,562.4 seconds
and 13.27 GiB before the memory-cgroup kill. An OOM or timeout remains
`INCOMPLETE`. `[pcc:unverified]`

This cell distinguishes the original `t=3 -> t=4` flat-step question, but it
does not alone satisfy A4's stricter multi-doubling kill rule. If it finishes,
export the same certified family at `m=4,t=5,6` and `m=5,t=3,4,5`, preserving
field/target selection, generator, monomial order and denominator handling.
Run the six A4-matched cardinalities sequentially. Kill A2's bounded-degree
claim only if every required finished doubling rises by at least one; otherwise
keep it open and report the exact finite prefix. `[pcc:unverified]`

### 3. Separate the degree verdict from an algorithm-cost verdict

Even a flat degree prefix is not a speedup. Any surviving map must next enter a
paired cold pipeline against an equal-size interval base and the current PKM
control on independently selected curves and targets. Charge auxiliary-curve
search, rejected maps, Velu construction, coefficient work, transfer/evaluation,
every failed relation system, relation verification, rank, sparse linear
algebra, target descent, recovery and final source-group verification. A
component F4 win is reported only at component scope. `[pcc:unverified]`

## 2026-11-29 certificate implementation progress

`a2_certificate/` now contains a versioned JSON schema, a standard-library
validator that imports no producer code, and a deterministic public fixture at
`p=127,t=2,m=2`. The fixture binds cryptanalysis revision
`a250e07c6c4258adcc7766196469f93901e72402`, source and Cargo-lock hashes, the
release binary hash, the exact producer row, raw polynomial solution and `.ms`
SHA-256. `[pcc:unverified]`

On the bounded fixture the validator independently recounts the 128 auxiliary
points, checks the order-four kernel and coset, reconstructs both Velu maps and
codomains, exhausts the terminal fibre backwards over `F_127`, checks every
denominator, classifies every target-curve lift, reconstructs stable signed
columns, re-adds a two-column relation on the target curve, and evaluates all
five exported msolve polynomials and checks that they are exactly the certified
S3-plus-tower system. It passed 40 checks with source custody and
rejected eight focused mutations (terminal point, map numerator, duplicate
fibre, column identity, `.ms` hash, variable-to-summand semantics, pole policy
and source hash).
`TEST_RESULTS.json` freezes the exact artifact hashes and commands.
`[pcc:unverified]`

This is a checked **partial** certificate, not completion of the sealed
p=786433 map obligation. The current `pkm-system-export/v1` producer row omits
per-step maps/codomains, the full terminal point, pole policy, target lifts and
sign columns, semantic solution layout, and source/toolchain bindings. The
validator reconstructs those fields only for degree-two bounded fixtures;
mixed odd-degree chains and the old sealed P2 input still require producer
support or a source-pinned reconstruction artifact. `[pcc:unverified]`

## Sources and retrieval boundary

- Petit, Kosters and Messeng, *Algebraic Approaches for the Elliptic Curve
  Discrete Logarithm Problem over Prime Fields*, PKC 2016, Sections 3.1--3.4.
- `workspace:docs/notes/e2locms45-20261125/{PROTOCOL.md,a1-run/RESULTS.md}`
  at `824c2f28d2764e3fd65e1d2e5265e0d6f4ed4fa2`.
- `crypto:research/pkm_adaptive_sweep_20261123/{REPORT.md,COST_GATE_MAP_RELATIONS_20261128.md,z2xz8_pair_support_20261128/REPORT.md}`
  at `9e7cf31e5a80eba4742a11c6ddc3947e860a1b76`.
- Research-control record `EXP-ISO-2ISOG-20261118` (status
  `needs-verification`) as the adjacent target-transfer control.

The research-kb executable was unavailable in this runtime. This source review
therefore does not establish novelty or completeness of the literature search.
