# Degree-311 transfer follow-up

**Date:** 2026-11-29  
**Status:** exact arithmetic and typed-transfer follow-up; producer evidence pending independent review. [pcc:unverified]

This is an additive correction to the assessment in this directory. That report
said no retained degree-311 source was located inside its inspected subtree. A
durable source exists outside that boundary: the exact P-192 class-group package
merged in PR #3813. The earlier bounded statement remains historically accurate,
but it is no longer the best repository-wide account.

## Narrow result

The degree-five phenomenon is real, but it belongs to the Galois action on one
311-kernel, not to a five-edge cycle in the CM isogeny graph and not to the
order-five ECDLP carrier.

For P-192, the Frobenius polynomial modulo 311 is

```text
X^2 - 96 X + 229 = (X-6)(X-90) mod 311.
```

The two root orders in `(Z/311Z)^*` are 5 and 155. Thus a generator of the
eigen-kernel for `lambda=6` is defined over `Fp5`. The same split/root/order row
was retained earlier by PR #1606 in `p192-screen.json`, but 311 was not among
that study's attempted explicit isogeny degrees. Independently, the retained
class-group result gives

```text
h = 20328816342330880337248986744,
ord([p_311]) = 847034014263786680718707781 = h/24.
```

The retained producer record therefore assigns the degree-311 ideal class an
order other than five. The native control independently checks `24*order=h`,
the retained factorization of `h`, and `h mod 5 = 4`; it does not recompute the
class group or form order. Subject to that producer record, traversing the same
horizontal 311 edge five times does not return to `E`. [pcc:unverified]

## Restriction to the DLP subgroup

Let `phi:E->E'` be either separable degree-311 quotient and let `r` be the
prime P-192 group order. Since `gcd(311,r)=1`, `ker(phi)` has trivial
intersection with `E(Fp)[r]`. The restriction of `phi` is a bijection onto the
corresponding `r`-subgroup, with exact recovery

```text
[311^-1 mod r] phi_hat,       because phi_hat phi = [311].
```

Consequently `phi(P)=phi(mu P)` implies `P=O` for the saved nontrivial
order-five scalar `mu`; the isogeny does not quotient the five- or ten-element
ECDLP orbit.

There is a tautological commuting control. If `Psi_mu` is the four-coordinate
carrier and `C_mu Psi_mu(P)=Psi_mu(mu P)`, then

```text
T = Psi_mu o [mu * 311^-1] o phi_hat
```

satisfies `T phi = C_mu Psi_mu` on `E[r]`. This is not an acceleration: `T`
performs the dual recovery and the `mu` action that the proposed composition was
supposed to avoid.

Separately, applying `phi` coordinatewise gives the generic square
`phi^4 Psi_E = Psi_E' phi` and commutes with the integer companion matrix. This
transports the carrier to `E'^4`; it neither returns to the original carrier nor
reduces the DLP state space.

![Typed degree-311 correspondence](degree311-followup.png)

## Evaluator lead

The useful surviving lead is narrower. Banegas, Gilchrist, Le Devehat, and
Smith's *Fast and Frobenius* (ePrint 2023/995, Algorithm 6 and Table 2) evaluates
a base-field isogeny whose kernel generator is defined over a small extension by
enumerating Galois-orbit representatives and taking norms.

Here `M_311=(Z/311Z)^*/{+-1}` has size 155. The class `lambda=6` has order 5,
so `c_F=31`; the class of 2 has order 155, giving `a=31,b=1`. Substitution into
Table 2 for one evaluation point gives the following formula counts:

| model | M | S | C | additions | Frobenius |
|---|---:|---:|---:|---:|---:|
| Algorithm 6 + kernel enumeration | 138 | 62 | 94 | 246 | 8 |
| Costello-Hisil + sequential enumeration | 924 | 310 | 313 | 1574 | 0 |

These are **modeled heterogeneous operation counts**, not a measured ratio.
The paper's displayed formulas and table counts are for Montgomery x-only
arithmetic. P-192 has odd prime `#E(Fp)=r`, hence no rational 2-torsion and no
`Fp`-rational Montgomery model. Although the paper states the method extends to
short Weierstrass models, the exact adaptation, codomain construction, full-point
or y-coordinate recovery, normalization, memory, and verification costs remain
unimplemented and unmeasured here.

A second conditional evaluator route comes from Robert's higher-dimensional
embedding lemma (ePrint 2022/1704). The identity
`311 + 2^2 + 3^2 = 18^2` fits its dimension-four sum-of-squares pattern for an
already-known `phi`, on a product involving `E^2` and `E'^2`. It may replace a
subsequent evaluation by a smooth higher-dimensional isogeny after the required
torsion setup. It does not construct the missing P-192 kernel, does not identify
that product with the existing `E^4` order-five carrier, and has no charged
single-evaluation advantage here.

## Reproduction

The native control is in `round72-p192/native`. It verifies the trace and roots,
root orders, class order, carrier-scalar separation, dual inverse, and both Table
2 substitutions. The retained JSON is compared byte-independently as parsed
data during execution.

```sh
RUSTUP_HOME=/workspace/.rustup-degree311 \
CARGO_HOME=/workspace/.cargo-degree311 \
CARGO_BUILD_JOBS=1 \
/workspace/.cargo-degree311/bin/cargo test --offline --locked \
  --manifest-path research/cm-isogeny-attack-20261107/round72-p192/native/Cargo.toml

RUSTUP_HOME=/workspace/.rustup-degree311 \
CARGO_HOME=/workspace/.cargo-degree311 \
/workspace/.cargo-degree311/bin/cargo run --offline --locked --quiet \
  --manifest-path research/cm-isogeny-attack-20261107/round72-p192/native/Cargo.toml \
  --bin degree311-certificate
```

Observed development check: one Rust test passed and the executable matched the
retained certificate. No isogeny evaluation or timing experiment was run.

## Requirement status

+---------------------------+--------------------------------------------------+
| Obligation                | Status and evidence / gap                        |
+===========================+==================================================+
| Degree-five kernel field  | Verified exact arithmetic: `lambda=6` has order  |
|                           | 5.                                               |
+---------------------------+--------------------------------------------------+
| Five-edge CM cycle        | Refuted conditional on the retained producer     |
|                           | record. The native check establishes arithmetic  |
|                           | consistency, not an independent form-order       |
|                           | computation.                                     |
+---------------------------+--------------------------------------------------+
| Subgroup preservation and | Supported by the dual identity and exact inverse |
| recovery                  | scalar; the explicit P-192 map is absent.        |
+---------------------------+--------------------------------------------------+
| Carrier composition       | Correctness-only controls exist; a return to the |
|                           | original carrier requires full dual recovery.    |
+---------------------------+--------------------------------------------------+
| Fast evaluator            | Supported at the algorithm-interface level: the |
| applicability             | kernel is Galois-stable, `k=5`, and the          |
|                           | generation condition holds.                     |
+---------------------------+--------------------------------------------------+
| P-192 operation advantage | Not established: the short-Weierstrass           |
|                           | implementation and matched benchmark are absent. |
+---------------------------+--------------------------------------------------+

The next falsifiable step is a bounded native `Fp5` short-Weierstrass evaluator
that constructs the kernel/codomain, compares every output with a direct
degree-311 evaluator, and charges setup, norms, Frobenius, full-point recovery,
verification, and memory. The indexed Round-72 extractor remains an independent
workstream; this lead does not discharge it.
