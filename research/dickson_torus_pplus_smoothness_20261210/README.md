# Dickson polynomials and the norm-one torus for `p+1` smoothness

**Date**: 2026-12-10

**PR**: https://github.com/isogeny-labs/crypto/pull/7630

**Status**: scoped mathematical assessment and unrun protocol;
`[pcc:unverified]`.  Historical repository reports are treated as untrusted
claims, not as verified evidence.

## Short answer

For a large-prime-order ECDLP subgroup, smoothness of `p+1` does not by itself
supply a useful smoothness representation.  The norm-one torus

```text
T_2(F_p) = { z in F_(p^2)* : z^(p+1) = 1 }
```

is cyclic of order `p+1`, and Dickson polynomials give a trace representation
of its exponentiation.  Neither fact changes the order of the prime subgroup
under attack.

The useful cases split as follows:

| Situation | Consequence |
|---|---|
| The elliptic group order itself is fully smooth | Pohlig–Hellman already applies directly on E; no Dickson/torus mechanism is needed |
| `p+1` is fully smooth and an explicit MOV/Frey–Rück map lands in `T_2` | Pohlig–Hellman applies in the torus, but this is a special embedding-degree-two transfer, not a generic prime-field method |
| `p+1 = h*r` with small smooth `h` and a large prime `r` | Smooth `h` removes only the small cofactor; the order-`r` DLP remains |
| A Dickson factor base is substituted into an existing index-calculus loop | Substitution supplies no new solver or query by itself; any historical performance claim requires independent replay |
| Dickson traces replace explicit `F_(p^2)` values | This can change constant-factor arithmetic and sign handling, but does not change the group or its generic DLP lower bound |

Thus this is **not a new generic smoothness route**.  It is an applicability
control for special curves and, at most, a possible engineering representation
inside an independently useful torus transfer.

## Derivations used instead of historical verdicts

The norm map `N:F_(p^2)* -> F_p*`, `N(z)=z^(p+1)`, is a surjective
homomorphism: for a generator `g` of `F_(p^2)*`, `N(g)` has order `p-1`.  Its
kernel therefore has `(p^2-1)/(p-1)=p+1` elements.  It is cyclic because it is a
subgroup of the cyclic group `F_(p^2)*`.

Pohlig–Hellman decomposes a finite-group DLP according to the prime-power factors
of the known group order.  Consequently a fully smooth order permits direct
small-subgroup computations, while a factorization `h*r` with a large prime `r` leaves
an order-`r` problem.  Replacing the representation of that subgroup does not
remove its largest prime factor.

These standard derivations, the embedding/Hasse argument below and the Dickson
functional identity carry the assessment.  No historical producer report is
needed for them.

## Exact Dickson/torus identity

For nonzero `z`, the Dickson functional identity is

```text
D_n(z + z^(-1), 1) = z^n + z^(-n).
```

On `T_2(F_p)`, inversion is Frobenius: `z^(-1)=z^p`.  Therefore the trace
`x=z+z^p` satisfies

```text
D_n(x,1) = z^n + z^(np).
```

This computes the trace of a torus power.  The trace identifies `z^n` only up to
inversion, so a full DLP implementation must account for the sign/inversion bit.
The representation does not reveal the exponent `n`.

## Embedding and Hasse restrictions

An MOV/Frey–Rück transfer of an order-`r` subgroup into `F_(p^2)*` requires
`r | p^2-1`; landing in the norm-one torus uses `r | p+1`.  The map, pairing,
subgroup membership and final `[k]G=Q` check are separate obligations.

If `r` also divides `#E(F_p)=p+1-t`, then `r | t`.  For nonzero trace `t`, Hasse
forces `r <= |t| <= 2 sqrt(p)`.  A cryptographically large `r` therefore needs
`t=0`, the supersingular `#E(F_p)=p+1` case, within this divisibility pattern.
If that order is fully smooth, direct Pohlig–Hellman already applies to the
composite-order toy group.  If it retains a large prime `r`, the torus transfer leaves that
same hard factor.

## Relation to factor-base smoothness

Index-calculus smoothness is a cheap section from a dense set of targets into a
free relation module.  Arithmetic smoothness of `p+1` is a different notion.
Following `research/smoothness_fp_20261205/NOTE.md`, a Dickson selector remains
branch (C): it still needs a decomposition algorithm, witness recovery, density
and rank.  A norm-one label alone is not a section.

## Untrusted repository reports used only to design controls

None of the following reports is assumed correct or used as proof for the
assessment above.  Each remains `[pcc:unverified]` and requires independent
source review and replay before its claim could be used:

- `research/norm_one_torus_base_compare_20261126/REPORT.md` **claims** identical
  retained table sizes and full-scan operation vectors for equal-cardinality
  torus and ordinary bases in its streamed `2+3` solver.
- `research/pkm_dickson_torus_20261015/README.md` **claims** equal torus and
  split-Dickson F4 solving degrees in its recorded cells and derives a shared
  degeneracy at infinity.
- `research/pplus_torus_binomial_support_20261127/REPORT.md` **claims** full-box
  S5 Laurent support and a quadratic norm/resultant intermediate after its
  inversion and swap reductions.
- `research/pplus_dickson_displacement_20261129/REPORT.md` **claims** full rank
  for five tested displacement operators.
- `research/pplus_s5_dickson_transfer_20261203/REPORT.md` **claims** base-four
  work or state obstructions for its specified implicit-PRS and packing
  architectures.

These claims motivate negative controls and replay obligations; they do not
establish even a scoped negative result here.  The mathematical assessment does
not depend on them.  A future execution must independently reconstruct every
input and output rather than importing a historical verdict.

## Remaining discriminating question

Can an exact Dickson trace implementation lower the **fully charged cold cost**
of a valid special-curve transfer below direct Pohlig–Hellman, explicit-torus
arithmetic and matched rho on the same subgroup, including sign recovery,
pairing, factorization and verification?  `PROTOCOL.md` freezes that comparison.
A fully smooth toy success is only a Pohlig–Hellman applicability control, not a
new ECDLP advance.
