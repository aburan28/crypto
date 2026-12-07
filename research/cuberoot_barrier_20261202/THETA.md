# Theta / trilinear coordinates — closure

Date: 2026-12-03. Question: does a theta-coordinate (or other alternative-model)
representation of the group law give a 3-way relation with fewer b-bit products
than the x-only Semaev S3, enough to beat the `b/4` treewidth floor?

## 1. The invariant is the per-variable degree, not the total degree

The m-th summation correspondence `S_m` lives on `(E/±)^m`, and `E/± ≅ P¹`.
In the x-coordinate (a degree-2 quotient coordinate) `S_m` has per-variable
degree `2^{m-2}`: `S_3` is degree 2 in each `x_i` (total 4), `S_4` degree 4 in
each, etc.

A change of coordinate on the quotient is a Möbius transformation
`x = (p y + q)/(r y + s)` — an automorphism of `(P¹)^m` — so it preserves the
per-variable degree. It does **not** preserve the total degree: clearing the
three denominators turns `S_3` (total 4) into a degree-`(2,2,2)` polynomial of
total degree 6. Total-degree comparisons across models are therefore
misleading; the invariant that matters is the per-variable degree.

Symbolic check (`theta_mobius_check.py`, 5/5 instances): after substituting a
random Möbius map in each variable and clearing denominators, the unique
degree-`(2,2,2)` factor survives; its total degree is 6, confirming the
distinction.

## 2. Theta-null / Kummer coordinates are quotient coordinates

The level-2 theta-null coordinates used for the Kummer-line model are the four
squares `θ_i²`; they are even functions on `E`, hence functions on `E/±`, and
the four of them span the degree-2 functions on `P¹`. Each is therefore a
Möbius function of `x`, so the theta S3 has the same per-variable degree 2 as
the Weierstrass S3.

Corroboration (internal KB note `EXP-028`, level-2 theta/Kummer model): the
m = 2 theta relation has total degree 4 and per-variable degree 2, identical to
S3; the chained m = 3 form is two biquadratic blocks (degrees 4 and 4). The
`A3-7` catalogue note predicts the same per-variable degrees for Edwards and
theta models, with the degree set by the degree-2 quotient map. We checked its
premise for the Kummer model above (the theta-null squares are quotient
coordinates), so the prediction applies here.

If instead one uses the full 4-coordinate theta embedding of `E` (not the
quotient), the factor-base condition is degree 1 on `E`, but the addition law
is bidegree (2,2), so the 3-way relation still has per-variable degree 2. More
coordinates per point, not lower degree.

## 3. Degree 2 forces a b-bit product; the floor applies

Per-variable degree 2 means the relation contains a term with `x_i²` or
`x_i x_j`; evaluating it on b-bit buses computes a product of two b-bit
values. The machine-checked floor for any network containing such a product is
`tw ≥ b/4` (`research/barriers_20261201`), i.e. `T ≥ r^{1/4}`. Theta
coordinates do not avoid the product — the group law is not linear in any
coordinate system — so they inherit the floor.

## 4. The best-case 3-way relation is already measured

The collinearity relation `P1 + P2 + P3 = O` in affine coordinates is the
lowest possible per-point degree: degree 1 in each point (`det[[x_i,y_i,1]]`).
Measured lower bounds (`DOORS.md`): 20 at b = 8 and 26 at b = 12, versus
x-only S3 21/29 and x-only identity 18/25. Even the degree-1 best case stays
in the ~2.2b family and does not beat the x-only exponent. A theta relation of
per-variable degree 2 cannot do better than the degree-1 case.

The chained theta m-fold relation is the chained S3 (biquadratic blocks);
measured chained widths are 24/25/26 at b = 8 for m = 3/4/5 (`chained_sweep`),
slope ~2.25/bit.

## Verdict

Theta/trilinear coordinates are **closed**: the per-variable degree is 2 (same
as S3), the b-bit product is unavoidable, the machine-checked `b/4` floor
applies, and the best-case degree-1 relation is measured no better than the
x-only family. No exponent gain; no new door.

Artifacts: `theta_mobius_check.py` and its output, plus the KB cross-checks
(`EXP-028`, `A3-7`). The reduction from "per-variable degree 2" to "contains a
b-bit product" is a clearly labelled informal step; the floor it feeds is
machine-checked in `research/barriers_20261201`.
