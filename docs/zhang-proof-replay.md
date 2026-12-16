# Zhang's elliptic-net result and the limits of proof replay

**The exported proof passed local replay.** The con-leche checker shipped
with Lean 4.36.0 accepted 78,383 declarations in verified mode, exactly
the count predicted for this version. This checks the linked search and
single-tape theorems with an unspecified positive constant. It supplies
no measurement of the algorithm on a curve. [pcc:unverified]

**Does the release demonstrate practical key recovery on P-256?** No. The
[formal statement](https://github.com/kzoacn/math/blob/90fe9f2/lean/ec-dlog-lean/checks/Expected.lean)
covers a uniform machine on valid inputs. Its bound holds eventually, for
some positive constant. It gives neither the threshold nor a finite resource
budget for a particular field. P-256 is a concrete example from
[NIST SP 800-186](https://csrc.nist.gov/pubs/sp/800/186/final). The theorem's
scope includes such prime-field curves, but its rate alone cannot determine
their security margin. [pcc:unverified]

A clock could take arbitrarily many extra steps at any one fixed field size
without changing its asymptotic rate. Even a specified leading constant
leaves this problem. The [second paper](https://github.com/kzoacn/math/blob/90fe9f2/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/README.md)
reports a different algorithm with constant √12. Its formal supplements
assume stage costs and tape confinement. The seven finite checks cover
components. For a practical assessment we would need a finite resource
bound or reproducible end-to-end measurements including preprocessing,
peak memory, precision, hardware and independent output checks. No such
P-256 measurement appears in the reviewed release. [pcc:unverified]

## Does the theorem give sixth-root time for j = 0?

Yes as an asymptotic upper bound in the **field size** q. It gives the
same bound for all smooth curves in the specification. Page 1 of
[Zhang's machine-checked paper](https://github.com/kzoacn/math/blob/ec-dlog-lean-v1/preprints/A-machine-checked-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-16-2026/paper.pdf)
and the [single_tape theorem](https://github.com/kzoacn/math/blob/ec-dlog-lean-v1/lean/ec-dlog-lean/certified/ECSolve/Verification.lean#L48-L58)
give T(q)/q^ε → 0 for **every** fixed ε > 0. Set ε = 1/6. This gives
T(q) = o(q^(1/6)). Setting ε = 1/7 works just as well. There is no
distinguished power at 1/6. [pcc:unverified]

Three distinctions matter for interpreting this result.

1. The curve invariant j(E) = 0 selects a subfamily. The clock is chosen
   before the input curve. Restricting the same clock to that subfamily
   establishes coverage. A speedup peculiar to the subfamily would need
   a separate comparison. In §3 the j in A + jB is an integer index.
2. A power of q and the index in L-notation measure different things.
   The theorem gives L_q[1/2,c]. An L_q[1/6,c′] bound would require a
   stronger result. Indeed the ratio of the two log scales grows as
   (ln q / ln ln q)^(1/3), ignoring fixed positive constants.
3. Replacing q by a subgroup order r requires a relation between the two.
   For example, if r ≥ κq for a fixed κ > 0, then
   T(q)/r^(1/6) ≤ κ^(−1/6) T(q)/q^(1/6). This still gives no cutoff
   at which the ratio falls below one. [pcc:unverified]

The v1 PDF matched its [SHA-256 manifest](https://github.com/kzoacn/math/blob/ec-dlog-lean-v1/preprints/A-machine-checked-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-16-2026/SHA256SUMS.txt).
The linked export manifest, Verification.lean and Expected.lean each
matched byte for byte by digest between ec-dlog-lean-v1 and 90fe9f2.
This comparison covers those three files only. [pcc:unverified]

### What can the extra symmetry explain?

In characteristic above three, the origin-preserving geometric
automorphism group of a j = 0 curve has order six
([Sutherland, Theorem 26.11](https://math.mit.edu/classes/18.782/2023sp/LectureNotes26.pdf#page=4)).
Fewer symmetries may be defined over the base field. On any nonempty
invariant finite set of N objects, each orbit has at most six members. If M counts
orbits, then N/6 ≤ M ≤ N. In particular, ln M differs from ln N by at
most ln 6. This counting observation alone cannot turn a power of N
into a different power. It places no lower bound on methods that use
other algebraic information. [pcc:unverified]

## What the archive covers

The [linked export](https://github.com/kzoacn/math/blob/90fe9f2/lean/ec-dlog-lean/checks/Links.lean)
binds independently elaborated propositions to the search and single-tape
theorems. Both concern the existential constant. Checking this stream
does not execute the machine, measure its speed, certify the √12 algorithm,
or independently regenerate the stream from source.

I also traced the final two theorem records in the decompressed stream.
Both types point to propositions already defined in the statement prefix.
Each proof value is a direct constant reference. The numbers below are
specific to the stream with digest `9ec8e4e7…`. [pcc:unverified]

| Link under ECSolve.Links | Type expression → name ID | Proof expression → name ID | Referenced theorem under ECSolve |
| --- | --- | --- | --- |
| search | 12063978 → 177891 (Expected.search) | 12063236 → 491951 | elliptic_discrete_logarithm |
| single | 12063979 → 177892 (Expected.single) | 12063980 → 491980 | single_tape |

To inspect these references, read the last eight lines of solve.ndjson.
Resolve each theorem's `type` and `value` through the records with matching
`ie` indices. The proof expression for search occurs earlier on line
12,636,545. Follow the corresponding `const.name` indices through the
`in` records and their `pre` parents. This checks the identity of the
referenced constants. Type checking is a separate step.

## Why the totals differ

Local census of the [v1 archive](https://github.com/kzoacn/math/releases/tag/ec-dlog-lean-v1)
compared with the [independent report](https://github.com/kzoacn/math/issues/2)
and [published linked log](https://github.com/kzoacn/math/blob/90fe9f2/lean/ec-dlog-lean/checks/logs/linked.log).
All counts below concern the linked stream unless labeled raw. [pcc:unverified]

| Unit | Total | Accounting |
| --- | ---: | --- |
| Declaration records | 78,387 | 61,392 theorems + 15,689 definitions + 1,242 inductive blocks + 57 opaque + 4 quotient + 3 axioms |
| Expanded constants | 81,097 | Each block has one type here. Add 1,466 constructors and 1,244 recursors. |
| Local 4.36.0 replay | 78,383 | The older parser folds four quotient records and one axiom into one record. |
| [Raw log](https://github.com/kzoacn/math/blob/90fe9f2/lean/ec-dlog-lean/checks/logs/raw.log) | 78,373 | The raw stream has two fewer definitions and eight fewer theorems. |

Compare the [old census](https://github.com/leanprover/con-leche/blob/b46cb0e6/scripts/stream-census.py)
and [new census](https://github.com/leanprover/con-leche/blob/b3998526/scripts/stream-census.py).
The difference in totals is fully accounted for by units and export mode.
Matching counts alone cannot establish that proofs type-check. [pcc:unverified]

## Reproduction record

Download ec-dlog-lean-proof.zip from the v1 release. Check its SHA-256
against the release list, decompress proof/solve.ndjson.zst and compare
the stream and its first 169,758,701 bytes with the pinned
[linked manifest](https://github.com/kzoacn/math/blob/90fe9f2/lean/ec-dlog-lean/checks/logs/linked-exports.sha256).
Local SHA-256 results matched. [pcc:unverified]

| Object | SHA-256 |
| --- | --- |
| ZIP | `37213e501ae6136bf46f6b45fd1b6e15b1fe8b55b1f57a36755b0b269a3b357f` |
| Stream | `9ec8e4e727cb78c4f54355247d0fa53e0b2e96f1da54b1da8c4c60fe865ebdf9` |
| Prefix | `a0a9ca9b79c7cf7ebbc5c5102301bbd0358e1afe3882faf00ca9544620f8ef79` |
| Lean 4.36.0 con-leche | `a6380d68b4fb364189821dd4692569c11536de0a1e3aaefea06028c0d67bb193` |

Run the following with the matching checker and decompressed stream.

```sh
exp build -- con-leche --verified --jobs=1 solve.ndjson
```

The local process exited with status 0 on 2026-12-15 Pacific time.
The following line records its verdict. [pcc:unverified]

```text
con-leche: accepted 78383 declarations (--verified)
```

The checker separately reported modeling one inductive block,
`Lean.Syntax`, in process. It checked 30 generated records as declarations
and excluded them from the file count. The stream and checker digests
above were checked again after the run. This was a replay of the published
export. The from-source rebuild and the other kernels described in
[issue 2](https://github.com/kzoacn/math/issues/2) remain third-party
results here. [pcc:unverified]

## Two other uses of the sixth root in lab comparisons

Two lab references use a sixth root for a **ratio**. Neither supplies
evidence for a sixth-root running time on a single target. [pcc:unverified]

- The [CM-orbit comparison](https://github.com/isogeny-labs/crypto/blob/a116cadc958f337d333ee78d24c3f3fa2031fe10/research/prime_field_ic_closure_20261112/chase-synthesis.md#L26-L51)
  reports a cost ratio growing roughly as n^(1/6) on 16–22 bit examples.
  The direction matters. The tested index calculus method cost 4.6 to
  7.9 times as much as the comparison method. The authors report a timeout
  regenerating the summary. These are their figures, without a new replay.
- In [the comparison of variants](https://github.com/isogeny-labs/cryptanalysis/blob/4581225ab38d6f75d4ba8692759ca66ef0086e3b/papers/ecdlp-constant/sec-rho-variants.tex#L59-L81),
  n^(1/6) describes a relative gain after preprocessing. The adjacent
  j = 0 experiment reports a constant factor of 1.71 against a baseline
  already using negation. [pcc:unverified]

These toy comparisons concern different methods from Zhang's theorems.
They cannot be combined with the asymptotic clock to price a deployed curve.
