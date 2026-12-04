# Readable proof: the explicit swap-invariant representation is quadratic

Date: 2026-12-03. Standing: `[pcc:unverified]`.

This note supplies the linear-algebra argument that is deliberately outside
the arithmetic Lean module. It proves an exact dimension statement for an
**explicit representation**. It does not prove a lower bound for every
straight-line circuit that evaluates the one special S5 norm.
`[pcc:unverified]`

## Object and swap action

Let `F` be the public base field and let `A` be an `n`-dimensional
`F`-algebra with basis `e_0,...,e_(n-1)`. The tensors
`e_i tensor e_j`, for `0 <= i,j < n`, form a basis of
`B=A tensor_F A`. Let `sigma` exchange the two tensor factors:

```text
sigma(e_i tensor e_j) = e_j tensor e_i.
```

Write an arbitrary tensor uniquely as

```text
x = sum_(i,j) c_(i,j) (e_i tensor e_j).
```

Uniqueness of the tensor-product basis gives

```text
sigma(x)=x  if and only if  c_(i,j)=c_(j,i) for every i,j.
```

This coefficient criterion is valid in every characteristic. The concrete
Prime31 field is odd, but the argument does not divide by two.

## Basis of the fixed subspace

Consider

```text
d_i     = e_i tensor e_i                         (0 <= i < n)
s_(i,j) = e_i tensor e_j + e_j tensor e_i       (0 <= i < j < n).
```

Each tensor is fixed by `sigma`. They span the fixed subspace: if
`sigma(x)=x`, then `c_(i,j)=c_(j,i)` and

```text
x = sum_i c_(i,i) d_i + sum_(i<j) c_(i,j) s_(i,j).
```

They are linearly independent. In a vanishing linear combination, the
coefficient of `e_i tensor e_i` is exactly the coefficient on `d_i`, and the
coefficient of `e_i tensor e_j` for `i<j` is exactly the coefficient on
`s_(i,j)`. Uniqueness in the tensor-product basis forces every coefficient to
zero.

Consequently they form a basis of `C=(A tensor_F A)^sigma`, and

```text
dim_F C = n + n(n-1)/2 = n(n+1)/2 =: U(n).
```

## Why the retained S5 norm is fixed

The target-specialized fifth Semaev polynomial is symmetric in the retained
variables `X2,X3`. Swapping them commutes with reduction modulo the identical
Dickson ideals in both tensor factors. It also commutes with the norm in the
eliminated variable `X4`, because that norm is the determinant of
multiplication in the same `X4` quotient before and after the coefficient
automorphism. Hence

```text
q_(n,r) = Norm_X4(S_5(a_n,X2,X3,X4,r))
```

is fixed by `X2 <-> X3` and lies in `C_n`. This locates `q_(n,r)` in the
fixed subspace; it does not show that this one element has no smaller circuit.

## Exact growth and scoped stop

Direct arithmetic gives

```text
U(2n) + n = 4 U(n),
U(2n)/U(n) = 4 - 2/(n+1),
n^2 <= 2 U(n) <= 2 n^2        for n >= 1.
```

The Lean declarations in [`lean/InvariantNorm.lean`](lean/InvariantNorm.lean)
kernel-check the recurrence, the division-free closed form, the doubling
identity, and the quadratic sandwich for every natural `n`. The proof gate
reported `PASS 5 thm 0 trusted`. Lean does not formalize the tensor basis
argument above; [`PROOF_MAP.md`](PROOF_MAP.md) records that boundary.

Two algorithm classes therefore stop:

1. A general explicit coordinate vector for `C_n` has exactly `U(n)` field
   slots.
2. An unordered-factor stream emits `n` diagonal factors and `n(n-1)/2`
   off-diagonal factors, hence exactly `U(n)` factors, even if it retains no
   pair list.

The same conclusion does **not** extend automatically to a cyclic resultant,
a transfer recurrence, a Dickson-specific straight-line program, or another
non-enumerative circuit. Such a construction is the remaining algorithmic
lead, not a contradiction of this proof.
