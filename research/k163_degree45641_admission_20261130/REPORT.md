# K-163 degree-45,641 map certificate

**Status:** producer-observed, checker-bound, independently unverified. This
report documents an explicit public construction; it is not an ECDLP speed or
weak-curve claim.

![The certified construction and the remaining cost boundary](map-certificate.png)

## What the construction establishes

Let

$$
E_0/\mathbb F_{2^{163}}:\quad y^2+xy=x^3+x^2+1
$$

be NIST sect163k1, and let $d=45{,}641$. The public retained tower
x-coordinate selects a cyclic $d$-torsion line. The Rust producer enumerates
its 22,820 nonzero abscissae, applies the characteristic-two Velu sums, and
obtains

$$
\phi:E_0\longrightarrow E_1,
\qquad
E_1:\ y^2+xy=x^3+x^2+\mathtt{0x7b5754\ldots d72c4}.
$$

The small Koblitz action $\tau(P)$ does not lie on either candidate
$\tau$-eigenline of the retained point. The producer uses that failed
predicate as a complementary torsion line. Its image supplies the dual kernel
and returns to the exact source model under
$\widehat\phi:E_1\rightarrow E_0$.

For the public sect163k1 generator and the retained torsion controls, the
producer records both signed identities

$$
\widehat\phi\circ\phi=[d]_{E_0},
\qquad
\phi\circ\widehat\phi=[d]_{E_1}.
$$

The source-exact checker binds the endpoint, kernel sum, recovery scalar, all
correctness Booleans, and a digest of the 20 tower coefficients. Its mutation
controls reject a source-shaped wrong endpoint, a false signed-composition
bit, and a changed tower coefficient.

## What remains open

The diagram separates geometric degree from computational advantage. This run
observed construction, transfer, recovery, and verification work, but did not
measure a destination ECDLP solver. The comparison that could support a
weakness assertion remains

$$
C_{\rm new}=C_{\rm construction}+C_{\rm transfer}+C_{\rm destination}
            +C_{\rm recovery}+C_{\rm verification}.
$$

The single correctness run observed 503,048,058 base-field multiplications,
772,441,690 additions, 1,361,004 squarings, and 122.173554854 seconds on a
shared development container. It is not a benchmark panel and supplies no
timing confidence interval. The next evidence gate is an independent
implementation replay, followed by repeated interleaved native-versus-endpoint
measurements and a matched destination solver.

## Evidence and sources

- Frozen producer output:
  [`standalone/evidence/forward-dual.json`](standalone/evidence/forward-dual.json).
  Its SHA-256 is the concatenation of
  `d0b2049ae4aa7f2217cb0f5d0f27f187` and
  `a6398cb040c7c5cbe4731823a2437523`.
- Typed admission record: [`ADMISSION.json`](ADMISSION.json).
- Source-exact checker:
  [`standalone/src/bin/k163-degree45641-check.rs`](standalone/src/bin/k163-degree45641-check.rs).
- Conditional formal transfer theorem: CryptoLean PR
  [#47](https://github.com/aburan28/crypto-lean/pull/47), revision `81b0391`.
  The bound declarations are `gapDegree_coprime_subgroupOrder`,
  `map_generator_order_eq`, and `dlog_transfer_degree45641`.
- Degree-73 positive and wrong-endpoint control: crypto PR
  [#5782](https://github.com/isogeny-labs/crypto/pull/5782). The merge commit is
  `58baee40fe369d996eb96bd3a8d6905e5e99f0b4`.
- Standard curve parameters: SECG,
  [SEC 2, version 2.0](https://www.secg.org/sec2-v2.pdf), section 3.2.1.
- Arithmetic implementation sources: repository modules `binary_torsion_walk`
  and `binary_velu`, using Lopez--Dahab x-only arithmetic and
  characteristic-two Velu evaluation.

No PCC claim or official status change is made. The result must be treated as
unverified until a disjoint verifier recomputes the maps and signs a verdict.
