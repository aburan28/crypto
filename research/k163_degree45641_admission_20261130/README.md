# K-163 degree-45,641 public forward/dual reconstruction

This lane reconstructs an explicit degree-45,641 isogeny and its dual for the
public NIST sect163k1 curve without mounting `KEY`, reading an encrypted
producer, or using a private target. It turns the retained public x-coordinate
from CryptoLean PR #47 into an executable kernel line, constructs both
endpoints, evaluates signed point maps, checks both compositions, and recovers
a transported public subgroup target.

The result is a construction/correctness/transfer certificate. It does not
show that the endpoint DLP is cheaper and does not establish a weak curve.
No PCC claim is minted.

## Result

The source-exact Rust run in
`standalone/evidence/forward-dual.json` (SHA-256
`d0b2049ae4aa7f2217cb0f5d0f27f187a6398cb040c7c5cbe4731823a2437523`)
records:

| check | observed result |
|---|---|
| retained x-coordinate | nonzero, exact order 45,641 |
| big Frobenius | `x(pi(P)) = x([7196]P)`, exact relative x-period 20 |
| forward kernel | 22,820 nonzero abscissae |
| forward kernel sum | `0x7e8ebeca048c24cc9fce0bd6e5c0947c75dc1cd50` in GF(2^163) |
| forward endpoint | `a6 = 0x7b575404640ce600978ba371e5885cb908ded72c4` |
| complementary line | `tau(P)` is independent of `P`; its forward image has exact order 45,641 |
| dual kernel | 22,820 nonzero abscissae; sum is the same base-field value |
| dual endpoint | exactly `a6 = 1`, the original sect163k1 model |
| compositions | forward-dual and dual-forward equal signed `[45641]`, not only up to sign |
| wrong endpoint | the certified generator image is off the source-shaped `a6 = 1` mutation |
| NIST subgroup | the mapped generator retains order `n` |
| known-log control | scalar 12,345,678 transports unchanged |
| recovery | dual gives `[45641]Q`; multiplication by `45641^-1 mod n` recovers `Q` |

The recovery scalar is
`0x2df3a0667cccd1651742c675d44e79534fe888ce7`.

The raw result's final `scope` string is stale: it was written before the same
run reached the signed-composition and subgroup-recovery fields and still says
those checks are open. The Boolean fields and coordinates above are the actual
observations; this typed admission record corrects the scope label without
rewriting the frozen raw bytes.

The initially attempted predicate, “the retained point lies on a small-tau
eigenline,” was false and is preserved in
`standalone/evidence/rejected-small-tau-predicate.json`. That failure supplied
the complementary line: because the only tau eigenvalues modulo 45,641 are
19,683 and 25,959, failure of both equalities proves `tau(P)` is independent
of `P`. Both roots raised to 163 equal 7,196, so the big Frobenius is scalar
on every line even though small tau is not.

## Evidence chain

- CryptoLean revision `81b0391`, PR
  [#47](https://github.com/aburan28/crypto-lean/pull/47):
  - `K163BinaryTower.lean` SHA-256
    `b23b83f0b0a2eeb20a8a26b0169fb394f9c4cd241c2f0cf3ec54959e20cdce3e`;
  - `K163RetainedWitness.lean` SHA-256
    `c360c2eda882f2475b2db4c897d1576fcd682a261c3023ccbd603ebdf05558ed`;
  - `K163ConductorGap.lean` SHA-256
    `b02fb59877687e6963175fa1081d9f3e967bf06148153e956fefef380c62d4df`.
- Lean theorem names used at the transfer boundary:
  `gapDegree_coprime_subgroupOrder`, `map_generator_order_eq`, and
  `dlog_transfer_degree45641`.
- Degree-73 positive/wrong-endpoint control: crypto PR
  [#5782](https://github.com/isogeny-labs/crypto/pull/5782), merged head
  `f7252ec78f8e25da5feda69be22c010837aaa091`, merge commit
  `58baee40fe369d996eb96bd3a8d6905e5e99f0b4`.
- Producer: `src/cryptanalysis/k163_isogeny_admission.rs`.
- Repository CLI: `src/bin/k163_isogeny_preflight.rs`.
- Source-exact isolated driver and checker: `standalone/`.
- Source-linked visual record: [`REPORT.md`](REPORT.md), editable
  [`map-certificate.svg`](map-certificate.svg), and rendered
  [`REPORT.pdf`](REPORT.pdf).

Rebuild the rendered visual from this directory with:

```sh
XDG_CACHE_HOME=/tmp/k163-report-cache \
  inkscape map-certificate.svg --export-filename=map-certificate.png --export-width=1800
XDG_CACHE_HOME=/tmp/k163-report-cache \
  pandoc REPORT.md --pdf-engine=xelatex --resource-path=. \
    -V mainfont='DejaVu Sans' -V geometry:margin=18mm \
    -V colorlinks=true -V linkcolor=blue -V urlcolor=blue -o REPORT.pdf
```

The checker validates exact endpoints, all correctness booleans, operation
counts, the 20-coefficient forward-image digest, and three known-false
mutations (wrong endpoint, failed signed composition, changed image). Its
self-test passes on the frozen result.

The repository cost-study fixture can be reconstructed without rerunning the
degree-45,641 producer. `k163_endpoint_cost prepare-retained` binds the frozen
`forward-dual.json` bytes to the SHA-256 above, forms the curve-equation cubic
for its retained generator y-coordinate, and requires
`gcd(f, X^(2^163) + X)` to have degree one before accepting the recovered
base-field x-coordinate. It then applies the ordinary on-curve, wrong-model,
and subgroup-order checks. This is deterministic certificate extraction, not
a cost experiment or weakness result.

For low-footprint independent replay of that extraction boundary, the
standalone crate also provides `k163-retained-fixture-check`. It imports the
repository field, polynomial, and curve sources directly, rather than linking
the monolithic library, and applies the same digest, degree-one gcd,
wrong-model, and subgroup gates.

The native checker reconstructs
`x = 0x457fab51168db11117dc1614ced7e56c07ba0d957`; the degree-one gcd,
endpoint equation, wrong-`b=1` rejection, and multiplication by the NIST
subgroup order all pass. [pcc:unverified] This coordinate is a deterministic
fixture value, not evidence that the endpoint DLP is cheaper.

## Cost boundary

The accepted single run reports 772,441,690 GF(2^163) additions,
503,048,058 multiplications, 1,361,004 squarings, and 122.173554854 seconds
of process-internal elapsed time on this shared development container. These
counts include forward/dual construction, multiple full point evaluations,
both compositions, subgroup-order checking and recovery.

This is one correctness run, not a benchmark panel. The complete comparison
remains:

`C_new = C_construction + C_transfer + C_destination + C_recovery + C_verification`.

`C_construction`, sampled transfer, recovery and verification now have an
executable ledger. `C_destination` and matched native-versus-endpoint ECDLP
measurements are unmeasured. No timing confidence interval or speed claim is
therefore reported.

## Artifact and replay policy

- Every replay uses a fresh output directory; `run-fresh.sh` refuses an
  existing path and a `KEY`-bearing environment.
- The checked-in JSON is small. Derived `target/` trees and build stderr are
  excluded. Any future root lists, kernel polynomials, or output above 10 MiB
  go to the artifact store with a checked-in SHA-256 manifest, not Git.
- Never overwrite the frozen evidence. A new source revision receives a new
  output directory and schema/manifest receipt.
- Future scientific reruns require `scripts/checkpoint.sh gate`. The current
  host lacks the upload token/profile; the final packaging checker was run,
  but no further mathematical run was launched after that gate failed.
- Preserve failures. The rejected small-tau predicate and the monolithic
  build/disk failures remain disclosed; they are not recast as curve results.

## Remaining obligations

1. Reimplement the construction independently (PARI/Magma/Sage or a disjoint
   Rust field backend) and compare both endpoints, the mapped generator and
   both signed compositions.
2. Bind the concrete retained-point order and Frobenius scalar action, then
   bind the resulting 1,141 degree-20 orbit factors and degree-22,820 kernel
   polynomial to the reported Hasse aggregates in Lean.
   The generic theorem now proves that the producer's literal three-register
   fold equals `h^[j](x)/h(x)` for `j = 1, 2, 3`; the endpoint equation, three
   signed point-evaluation formulas, source-side equality
   `dual(forward(G)) = [45641]G`, and endpoint-side equality
   `forward(dual(forward(G))) = [45641]forward(G)` are also checked. The
   concrete retained-line-to-polynomial identity, its exported evaluations,
   and arbitrary-input additive-homomorphism obligation remain open.
3. Run repeated, interleaved native-versus-endpoint scalar arithmetic and
   matched ECDLP controls with setup, map, recovery and verification charged.
4. Only an endpoint arithmetic or solver reduction surviving that complete
   cost comparison could support a weakness assertion. The conductor gap by
   itself cannot.

Sources checked: the repository's `binary_torsion_walk` and `binary_velu`
derivations (Lopez--Dahab x-only arithmetic and characteristic-two Velu), the
retained CryptoLean certificate, the merged degree-73 control, and the prior
K-163 transfer classification. `research-kb` was unavailable (`no executable
found`), so no novelty claim is made.

## Independent degree-73 forward/dual control

The successor lane adds a disjoint GF(2^37) backend under `degree73-control/`.
Starting only from the archived forward kernel, it reconstructed the monic
degree-36 dual kernel by resultant interpolation, checked that it divides the
endpoint `psi_73`, and returned the endpoint to the source `b = 1` model. Both
signed compositions equalled multiplication by 73 on eight deterministic
prime-subgroup points; seven adjacent homomorphism pairs and the known scalar
12,345,678 passed; the wrong-`b=1` endpoint rejected 8/8 forward images. The
dual-kernel coefficient commitment is
`8eee83b3e91d960164c50f62560a3918f53f7f455b941d0c7b5c50ee39ff3db3`.
[pcc:unverified]

This closes the small control gate only. It does not independently reproduce
the degree-45,641 K-163 kernel or establish a destination ECDLP advantage.

## Concrete signed evaluation chain

A fresh KEY-free v1 rerun passed the standalone checker and matched the frozen
certificate in every non-timing field. Its 126.007-second wall time was 1.031×
the prior single run, while the three field-operation counts were identical;
these correctness runs are not a benchmark. The repaired runner now names its
binary explicitly after an added fixture binary made bare `cargo run`
ambiguous. [pcc:unverified]

The v2 producer additionally freezes the three signed point evaluations as
base-field values of `h'/h`, `h^[2]/h`, and `h^[3]/h`. The checker binds their
digest (`2d361690...77aa56`), their forward→dual→forward coordinate links, and
two new mutations. CryptoLean revision `8234494` checks both coordinate
formulas for all three evaluations, proves the links, and lifts the mask
equalities into the concrete K-163 field. It also replays a 21-step binary
chain with 15 doublings, six generator additions, every denominator inverse,
and every intermediate source-curve equation. The theorem
`dualForward_output_eq_degree45641` binds the exact exported `dual_forward`
point to `[45641]G` in Mathlib's source elliptic-curve point group. A separate
21-step endpoint chain proves `forwardDual_output_eq_degree45641`, binding the
exact exported `forward_dual` point to `[45641]forward(G)`; its endpoint
discriminant and nonzero `a6` are also explicit. The local 2,139-job target
passed; both final theorems use only
`[propext, Classical.choice, Quot.sound]`. [pcc:unverified]

CryptoLean revision `d2ff008` adds
`producerInverseAggregates_eq_hasseDeriv_div`. It proves, over an arbitrary
field and finite root list, that the producer's literal left fold

`e1 += z; e2 += old_e1*z; e3 += old_e2*z`, with `z = 1/(x+x_i)`,

equals `h^[1](x)/h(x)`, `h^[2](x)/h(x)`, and `h^[3](x)/h(x)` for
`h(T) = product_i (T+x_i)`, provided the input is not a listed root. Lean also
proves adjacent updates commute, so traversal order is immaterial. The
same revision proves that 7,196 has exact signed period 20 modulo 45,641 and
that `22,820 = 1,141 * 20`. These facts justify a 1,141-factor orbit
certificate once the concrete retained-line Frobenius action is bound; they
do not establish that action by themselves. The 2,096-job target passed; the
source SHA-256 is
`9d66bb242447bb2da0e3f84673c078502e3483e9d1e4d550fcffb568dcd16f80`,
and the public theorem uses only
`[propext, Classical.choice, Quot.sound]`. [pcc:unverified]

This is a concrete composition certificate plus a generic aggregate bridge,
not yet a full formal isogeny: Lean does not yet certify that the concrete
degree-22,820 polynomial is exactly the retained kernel product, check its
three exported evaluations, or prove that the evaluator is an additive
homomorphism on arbitrary inputs.
[pcc:unverified]
