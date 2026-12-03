# Hyperelliptic-cover theorem audit

This note audits the claim that every elliptic curve in characteristic other
than `2` and `3` admits a hyperelliptic cover of genus at most `5`.  It is a
source assessment, not an implementation, subgroup, solver, or performance
certificate.

## Primary result

The exact source is Xavier Xarles, *Hyperelliptic curves covering an elliptic
curve twice*, arXiv:1303.4220v1 (18 March 2013),
[Corollary 3](https://arxiv.org/html/1303.4220v1#Thmthm3), statement on printed
page 2 and proof on page 3.  The archival DOI is
[`10.48550/arXiv.1303.4220`](https://doi.org/10.48550/arXiv.1303.4220).  The
author's publication list identifies the work as a preprint; no journal
version was identified.

The corollary states that, for any field `K` with `char(K) != 2,3` and any
elliptic curve `E/K`, there is a hyperelliptic curve `H/K` of genus at most
`5` and **two independent morphisms** `H -> E`, both defined over `K`.  The
consequence recorded in the paper is a `K`-isogeny factorization

```text
Jac(H) ~_K E^2 x A.
```

This is not the trivial genus-one identity interpretation.  “Covering twice”
means two independent maps, not one degree-two map.  In the Mestre framework
used by Xarles, independence is linear independence of the pulled-back regular
differentials in `H^0(H, Omega^1)`.

## Exact hypotheses and constructivity

| Question | Audited answer |
| --- | --- |
| Base field | Any field `K` with `char(K) != 2,3` |
| Field extension required by the conclusion | None: `H`, `E`, and both maps are defined over `K`; the proof may use a quadratic extension to identify twists |
| Genus | At most `5`; genus `5` in the displayed generic family and genus `2` is cited for the exceptional `j` values |
| Number of maps | Two independent morphisms `H -> E` |
| Separability | The generic maps have degree `3`, hence are separable because `char(K) != 3`; the exceptional map degrees are not supplied in this note |
| Rational point on `H` | Neither assumed nor guaranteed; after twisting, the two geometric points at infinity may be nonsplit |
| Constructive scope | Explicit formulas for `j != 0,1728`; exceptional cases are existence-by-citation, not a uniform executable construction |

For `j != 0,1728`, [Theorem 2](https://arxiv.org/html/1303.4220v1#Thmthm2)
sets

```text
A = 3^3*j / (2^2*(j-1728)),
E_j: y^2 = x^3 - A*x + A,
H_j: y^2 = A*(x+1)^4*(x^2+1)^4 - 2^6*x^3*(x^2+x+1)^3.
```

The displayed `H_j` has genus `5` and two degree-three maps to `E_j`.  The
proof passes through

```text
D: y^2 = x^4 + x^3 + A/2^6
```

and the genus-zero parametrization

```text
x = -(t^3-1)/(t^4-1),
z = -t*(t^3-1)/(t^4-1).
```

Corollary 3 obtains an arbitrary nonexceptional `K`-form by simultaneous
quadratic twisting.  For `j=0` or `1728`, Xarles says genus `2` is known and
cites Stewart--Top, *J. Amer. Math. Soc.* 8 (1995), 943--973,
[`10.1090/S0894-0347-1995-1290234-5`](https://doi.org/10.1090/S0894-0347-1995-1290234-5).
The note does not provide exceptional-case equations, map formulas or degrees,
twist normalization for every `K`-form, or a separability certificate.  Those
remain implementation obligations.

The paper's genus-three construction is also narrower than a casual summary.
Theorem 1 constructs a geometrically hyperelliptic normalization with quotient
conic

```text
x^2 + x*z + z^2 = A.
```

That conic need not be `P^1_K` without a `K`-point.  Over finite fields of
characteristic greater than `3` it splits, but that is an additional inference,
not the theorem's literal global statement.

## Correction for a single cover

If the requirement is only one genuine higher-genus morphism `H -> E`, the
genus-five bound is not sharp.  Write a short-Weierstrass curve as

```text
E: y^2 = f(x)
```

with `f` a separable monic cubic.  For `s in K` with `f(s) != 0`, set

```text
H: v^2 = f(u^2+s),
pi_s(u,v) = (u^2+s,v).
```

Then `f(u^2+s)` is squarefree: a common root with its derivative
`2*u*f'(u^2+s)` would imply either `f(s)=0` or a common root of `f` and `f'`.
Thus `H` is genus `2`, and `pi_s` is a separable degree-two `K`-morphism.  This
is the family implemented by the bounded direct-prime transfer core.

The corrected claim is therefore:

> Xarles proves that every `E/K`, for `char(K) != 2,3`, receives two
> independent `K`-maps from a hyperelliptic curve of genus at most `5`.  For a
> single higher-genus cover, genus `2` already suffices under the explicit
> squarefreeness condition above.

Neither statement by itself establishes implemented Jacobian arithmetic,
pullback/pushforward correctness, preservation of a named subgroup, a faster
destination computation, or a full Jacobian index-calculus solver.  A
degree-three implementation would still need, among other conditions, a
checked identity `pi_* pi^* = [3]` and a trivial kernel intersection on the
claimed subgroup.
