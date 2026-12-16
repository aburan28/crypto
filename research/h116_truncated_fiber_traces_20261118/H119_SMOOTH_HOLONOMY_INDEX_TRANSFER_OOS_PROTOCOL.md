# H119 smooth holonomy-index transfer OOS protocol

Protocol ID: `H119-SMOOTH-HOLONOMY-INDEX-TRANSFER-OOS-001`

Status: frozen before the structural panel scan, before producer/verifier
implementation and before any holonomy index is compared with a target scalar.
This is a bounded coordinate-selector experiment on small prime-field curves.
It is not an ECDLP algorithm or a complexity result. [pcc:unverified]

## Distinct question

H117 identified the complete quadratic trace fiber with a translate of the
Frobenius anti-fixed subgroup and established [pcc:unverified]

```text
h(Q) = F(s(Q)) - s(Q) = -2(s(Q)-R(Q)).
```

H118 retained one character of `h(Q)`. Its bit had the correct negation law,
but its best polarity scored at the minimum allowed by that law. H119 retains
the complete discrete-log index of `h(Q)` in a coordinate-canonical generator
of a smooth cyclic anti-fixed group. It tests whether that additional index and
generator orientation supply either a stable scalar-parity phase or an exact
affine scalar transfer.

For each frozen curve let `r=#E(F_p)` be prime and let
`m=p+1+trace(E)` be the odd, cyclic, smooth anti-fixed order. In the basis
`F_(p^2)=F_p[u]/(u^2-nu)` for the least quadratic nonresidue `nu`, choose `U`
as the lexicographically least affine anti-fixed point of exact order `m`.
Recover the unique complete index

```text
h(Q) = [a(Q)]U,       0 <= a(Q) < m.
```

The evaluator receives only `(p,A,B,r,G,x(Q),y(Q))`. The scorer alone retains
the witness `d` for `Q=[d]G`.

## Sources and overlap boundary

The scoped review checked:

- Pohlig--Hellman, *An Algorithm for Computing Logarithms over
  GF(p) and Its Cryptographic Significance* (1978), repository source
  `S-POHLIG-HELLMAN-1978`, for prime-power DLP decomposition and CRT;
- Gorla--Massierer, [point compression for trace-zero
  subgroups](https://arxiv.org/abs/1403.0126) and [trace-zero
  varieties](https://arxiv.org/abs/1405.1059), for extension-field subgroup
  representations;
- the repository quadratic-twist tracker, especially the fixed/anti-fixed
  decomposition and target-preservation constraint;
- H116 anti-fixed experiments and H117--H118 complete-fiber holonomy results;
  and
- 330 owner-private research-ledger records, with 11 H116--H118 title/ID
  matches and no recorded complete holonomy-index transfer experiment.

The shared `research-kb` wrapper was unavailable in this runtime
(`research-kb: no executable found`), so the committed source corpus, cited
primary-source receipts and private ledger were the fallback. Smooth-group
index recovery, twists, trace-zero groups and the negation identities are
standard and are not novelty claims. The scoped new work is the frozen
complete-index coordinate experiment, exact transfer attempt, controls,
separate replay, mutation refusals and formal conditional obstruction. A
negative search is not a priority or absence proof. [pcc:unverified]

## Structural panel selector

Before candidate implementation or scoring, compile and run
`h119_smooth_holonomy_panel_select.rs` with its fixed defaults. Scan in the
following total order:

1. primes `599 <= p <= 1199` with `p = 3 mod 4`, ascending;
2. `A=1,...,8`, ascending; and
3. `B=1,...,p-1`, ascending.

Reject singular curves and the H117/H118 primes. For a curve to qualify:

- `r=#E(F_p)` is an odd prime;
- `trace(E)=p+1-r` is positive, so `m=p+1+trace(E) > r`;
- every prime factor of `m` is at most 13;
- the explicitly enumerated anti-fixed group has exactly `m` points and a
  point of exact order `m`;
- its `j` invariant differs from every earlier selected curve; and
- the lexicographically least affine base point has exact order `r`.

Take only the first eligible curve for each prime and stop after four curves.
The selector prints all frozen coordinates, orders, factorization, `j`, `nu`,
`G` and the canonical `U`. Panel selection uses no trace-fiber selector,
holonomy index, candidate bit or scalar-label score. Append the exact first
four outputs and their digest to this protocol in a source-gate commit before
implementing or running the candidate.

The frozen selector at source-gate commit `fb7b79e226` emitted the following
first eligible rows twice, byte for byte:

```text
slug             p    A  B    r    trace  m    factors  j    nu  G        U=(x,c*u)
h119-599-1-318   599  1  318  563  37     637  7^2*13   346  7   (0,133)  (4,41*u)
h119-643-1-84    643  1  84   613  31     675  3^3*5^2  584  2   (1,27)   (0,148*u)
h119-683-1-33    683  1  33   653  31     715  5*11*13  110  2   (1,214)  (2,276*u)
h119-691-1-26    691  1  26   691  1      693  3^2*7*11 305  2   (0,59)   (3,277*u)
```

The SHA-256 of the exact TSV header and rows is
`99ca2143a3ae8853e7c265be5038519cf945f3d138fab086a43418cd57e3b747`.
The separately structured `h119_smooth_holonomy_panel_verify.rs` uses direct
affine arithmetic on the base curve and on `nu*c^2=x^3+A*x+B`; it independently
re-enumerates both groups, checks every displayed invariant, verifies exact
orders and least generators, and binds this digest before candidate
implementation. [pcc:unverified]

## Fiber section and complete index

For every target `Q=[d]G`, `1<=d<r`, compute the rational half
`R=[(r+1)/2]Q` and enumerate the complete trace fiber

```text
X_Q = {R+T : T in K^-}.
```

Require exactly one rational point. Remove it, serialize every remaining
affine point as `(x0,x1,y0,y1)`, and choose the lexicographically least tuple
as `s(Q)`. Require throughout:

```text
F(s(Q))-s(Q) = -2(s(Q)-R),
s(-Q) = -s(Q),
h(-Q) = -h(Q),
a(-Q) = m-a(Q),
1 <= a(Q) < m.
```

Construct a complete table `[a]U -> a` for `0<=a<m` and use it for index
recovery. Record the table construction, lookup and verification cost. The
implementation may use exhaustive indexing because the panel is small; its
cost ledger also reports the Pohlig--Hellman factorization implied by the
frozen smooth orders. No cost or success of that standard subroutine is
presented as a new result.

## Frozen candidates

The public calibration pair `{G,-G}` is excluded from every candidate score
and null replicate. It supplies only the phase of each bit.

1. **Index-LSB decoder (primary 1).** Let `b0(Q)=a(Q) mod 2` and
   `phase0=b0(G) xor 1`. Predict `d mod 2` as `b0(Q) xor phase0`.
2. **Centered-index decoder (primary 2).** Let
   `bc(Q)=0` for `1<=a(Q)<=floor(m/2)` and `bc(Q)=1` otherwise. Set
   `phasec=bc(G) xor 1` and predict `d mod 2` as `bc(Q) xor phasec`.
3. **Exact affine-index transfer.** From the coordinate evaluations at the
   public setup targets `G` and `2G`, set
   `alpha=a(2G)-a(G) mod m` and `beta=a(G)-alpha mod m`. If `alpha` is a unit
   modulo `m`, a query returns
   `d_hat=alpha^(-1)(a(Q)-beta) mod m` only when `1<=d_hat<r` and
   `[d_hat]G=Q`; otherwise it returns failure. The two calibration targets are
   reported separately. Score exact held-out scalar recovery for all
   `3<=d<r`; do not refit `alpha`, `beta`, an exceptional rule or another
   modulus after outcomes.

The two primary bits are a single preregistered family. Report their separate
pair-null p-values and Holm correction at family alpha `0.05`: the smaller
p-value must be at most `0.025`, and the larger at most `0.05`, for both to be
called family-wise associated. Exact recovery remains an all-target criterion,
not a fitted significance test.

## Frozen controls and invalidation rules

1. **Pair-preserving null.** For each non-calibration pair `{d,r-d}` and each
   of 4,096 replicates, a frozen child seed decides whether to exchange the two
   candidate bits. The calibration phases remain fixed. Recompute each decoder
   score; use plus-one empirical p-values.
2. **Pair laws.** Every LSB and centered bit must complement on `Q,-Q`. Any
   exception invalidates the run.
3. **H118 signed coefficient.** Recompute its oriented coefficient character
   with both global polarities. Because `p=3 mod 4`, it must complement on
   target pairs. It is a closed control, not a replacement candidate.
4. **H117 x-character.** Recompute the holonomy x-character. It must be equal
   on target pairs and score exactly half per curve.
5. **Complete spectrum.** The sorted complete holonomy spectrum and complete
   index multiset must be target-independent within each curve.
6. **Rational section.** Selecting `R` forces zero holonomy and a constant
   index; it must score exactly half on the non-calibration pairs.
7. **Pair placebo.** Rotate pair orientations within each curve by the frozen
   nonzero seed-derived offset and rescore both primary decoders.
8. **Planted scorer.** A supplied scalar-parity fixture must score every
   non-calibration target. It does not enter candidate selection.
9. **Basis covariance.** Re-express the same points using the least alternative
   quadratic nonresidue and reconstruct the geometric `h(Q)`. The raw index
   against the original geometric generator must remain unchanged.

No bit, subgroup, generator, tuple order, phase, affine model, curve filter or
exception may change after the source gate.

## Seeds, costs and replay

Use [`H119_SMOOTH_HOLONOMY_INDEX_TRANSFER_SEEDS.json`](H119_SMOOTH_HOLONOMY_INDEX_TRANSFER_SEEDS.json).
The panel scan and all algebraic enumeration are deterministic. Materialize
every pair-null and placebo child stream and retain its digest. Two producer
runs must be byte-identical.

Record setup, input, coordinate-query, statistics and verifier buckets,
including base/quadratic field operations, point additions/doublings, scalar
bits, enumerated points, selector comparisons, index-table insertions and
lookups, factorization/CRT bookkeeping, label comparisons, pair swaps and seed
derivations. Report cold total and per-target query cost without omitting the
canonical-generator search or complete index table.

A separately structured Rust verifier must rebuild curves in reverse order,
reconstruct every target by repeated addition, rebuild each index table without
calling producer code, and recompute selectors, indices, bits, pair laws,
spectra, seeds, scores and affine recovery. It must reject:

1. one index replaced by its adjacent residue while holonomy is unchanged;
2. the canonical generator replaced by its negative;
3. one selected tuple replaced by the next sorted nonrational fiber point; and
4. one affine recovery witness changed while its point-check flag is retained.

## Formal obligations

Add one imported H119 Lean module, without a standalone gate, proving:

- for odd `m`, if `a(-Q)=m-a(Q)` with `0<a(Q)<m`, then both frozen index bits
  complement under negation; and
- for an exact cyclic affine index with period `r`, the slope satisfies
  `r*alpha=0 mod m`; when `r` and `m` are coprime, that slope is zero.

Concrete finite-field enumeration, selector equivariance and affine-model
premises remain explicit. The module may use no `sorry`, `native_decide` or
new axiom and must pass the exact auditor.

## Decision rule and claim boundary

- If a frozen primary passes its pair null after the family correction,
  preregister a fresh larger panel before changing or recursively using it.
- If the exact affine decoder recovers every held-out scalar, preregister a
  fresh panel and growing-size test before an algorithm claim.
- Otherwise retain the exact scores, null distribution and structural failure;
  do not fit a replacement to these labels.
- Any panel, pair-law, fiber, index-table, basis, planted, replay or mutation
  failure invalidates the run.

The smooth anti-fixed order is a structural selection condition on this
bounded panel. Nothing here establishes generic-prime applicability,
subexponential runtime, a speedup or a new `PCC-*` claim. [pcc:unverified]
