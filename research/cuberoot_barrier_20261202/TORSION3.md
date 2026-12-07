# 3-torsion and 3-isogenies — closure

Date: 2026-12-03. Scope: prime-field short-Weierstrass `E/F_p` with
`#E(F_p) = r` prime, `r ≠ 3`. The class: use the 3-torsion, the 3-descent,
the 3-isogeny graph, or the Weil pairing `e_3` to decompose the DLP or the
relation.

## 1. There is no rational 3-torsion

If `T ∈ E(F_p)` and `3T = O`, then `T` has order 1 or 3. By Lagrange the order
divides `#E(F_p) = r`; since `r` is prime and `r ≠ 3`, the order is 1, so
`T = O`.

Lean: `CubeRootBarrier.torsion3_trivial` — in a finite group of cardinality
`r` prime, `r ≠ 3`, every `g` with `g^3 = 1` is trivial.

Measured (`torsion3_check.log`): no nonzero `P` with `3P = O` among 50 random
points at b = 8/12/16; `gcd(3, r) = 1` in every sample.

## 2. 3-descent extracts no digit of the r-log

Any ℓ-descent computes `k mod ℓ` for a small prime ℓ (here ℓ = 3). Since
`ℓ ∤ r`, the residue `k mod ℓ` is *independent* of the residue `k mod r`:
for every prescribed pair `(a mod ℓ, b mod r)` there is a `k` realizing both.

Lean: `descent_no_digit` (natural CRT: `∃ k, k ≡ a [MOD l] ∧ k ≡ b [MOD r]`)
and `descent_no_digit_zmod` (the same for `ZMod` residues).

Consequence: even a free oracle for `k mod ℓ`, for every `ℓ ∤ r`, tells you
nothing about `k mod r`. The only descent that yields a digit is
Pohlig–Hellman with `ℓ ∣ r`; `r` prime leaves only `ℓ = r`, i.e. the full DLP.

## 3. A 3-isogeny preserves the instance

A rational 3-isogeny `φ : E → E'` has kernel `{O, T, -T}` with `3T = O`,
stable under Galois (the points may live over `F_{p^2}`, the subgroup is
defined over `F_p`). The `F_p`-points in the kernel are 3-torsion of
`E(F_p)`, hence trivial by §1. Therefore `φ` is injective on `E(F_p)`; the
codomain has order `r` (the only alternative `3r` exceeds the Hasse bound),
so it is bijective on the DLP group and the instance transfers verbatim:
`kP = Q ⟹ k φ(P) = φ(Q)`, the same `k`.

Lean: `injective_of_ker_pow_three` — if every kernel element satisfies
`x^3 = 1`, then `φ` is injective.

Measured: b = 12, `p = 2053`, `a4 = 1429`, `a6 = 1247`, `r = 1993`
(non-anomalous), `ψ_3` factors as `(linear)(cubic)`, exactly one rational
3-isogeny, codomain order `1993`, transfer check true. (The b = 8/16 samples
have no rational 3-isogeny at all; `ψ_3` is irreducible of degree 4.)

## 4. Walking the 3-isogeny graph changes nothing that matters

The graph's vertices are curves over the same `F_p` with the same prime order
`r`; a walk of length `L` costs `poly(L, b)` and changes only the
coefficients `(a4, a6)`. It does not change `p`, `r`, or the degree of the
Semaev relation (degree 2 in each abscissa). The relation network still
contains b-bit products, so the machine-checked floor `tw ≥ b/4` applies
identically. Finding the endomorphism ring via the isogeny volcano buys at
most constant-factor scalar-multiplication speedups (GLV), not an exponent
change: no anchor, no quotient, no width reduction.

## 5. The 3-torsion field is small but disjoint from the r-part

`ψ_3` has degree 4, so the x-coordinates of the 3-torsion lie in extensions
of degree ≤ 4 and the points in degree ≤ 8. Measured factorization patterns:
`[4]` (point degree 8), `[1,3]` (degree 6), `[2,2]` (degree 4). The Weil
pairing `e_3` takes values in `μ_3 ⊂ F_{p^2}` and pairs 3-torsion with
3-torsion; it says nothing about the r-torsion, which is disjoint from it.

## Verdict

The 3-torsion / 3-isogeny class is **closed**, at theorem level (Lean cores
above) plus toy verification of the geometric inputs. The only ℓ whose
descent could reveal a digit is `ℓ ∣ r`; `r` is prime, so that is the DLP
itself. Isogeny walks preserve `(p, r)` and the relation degree; the b/4 floor
is unchanged.

## Measured table

| b | p | a4 | a6 | r | ψ_3 degrees | rational 3-isogenies | codomain order | transfer |
|---|---|---|---|---|---|---|---|---|
| 8 | 131 | 41 | 115 | 139 | [4] | 0 | — | — |
| 12 | 2053 | 1429 | 1247 | 1993 | [1, 3] | 1 | 1993 | yes |
| 16 | 32771 | 7732 | 11700 | 32561 | [4] | 0 | — | — |

Anomalous curves (`r = p`) were excluded from the sample: they are separately
weak (Smart's p-adic attack) and not representative.

Artifacts: `torsion3_check.sage`, `torsion3_check.log`, and the Lean theorems
in `CubeRootBarrier.lean` (`torsion3_trivial`, `injective_of_ker_pow_three`,
`descent_no_digit`, `descent_no_digit_zmod`, `no_small_quotient`; axiom audit
`[propext, Classical.choice, Quot.sound]`, no `sorryAx`).
