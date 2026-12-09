# Structural no-go: associative bilinear group laws need dimension ≥ 525,165

Date: 2026-12-03.

## The theorem

Let `G` be a finite abelian group of prime order `n`, let `V` be a
`d`-dimensional vector space over `F_p`, and suppose there is an associative
bilinear map `B : V × V → V` and an injective map `f : G → V` with

`f(g + h) = B(f(g), f(h))`.

Then multiplication by `f(g)` is an invertible linear operator on the span of
`f(G)`, so `G` embeds in `GL_d(F_p)`. By Lagrange,

`n ∣ |GL_d(F_p)|`.

Since `n` is prime and `n ≠ p`, this forces `n ∣ p^i − 1` for some `1 ≤ i ≤ d`,
hence

`ord_n(p) ≤ d`.

So the minimal dimension of any associative bilinear representation is the
multiplicative order of `p` modulo `n` — not a small constant.

## The harness curve

For `p = 0xFFEE3 = 1048291`, `n = 0x1006DB = 1050331`:

- `n` is prime, `n − 1 = 2 · 3 · 5 · 157 · 223`;
- `ord_n(p) = 525165 = (n − 1)/2`;
- `gcd(n, |GL_6(F_p)|) = 1`;
- `n ∤ p^i − 1` for every `i = 1..6`.

Therefore:

- **No associative bilinear group law in dimension 6 exists.**
- **No associative bilinear group law in any dimension `d < 525165` exists.**
- The Veronese `T^m` / associative-algebra route would need an algebra of
  dimension ~`n/2`, so its contraction cost is exponential, not subexponential.

## Lean artifact

`/Volumes/SSD990/llm/tmp/opencode/fast-ecdlp/lean/ECDLP/GLNoGo.lean`

- `GLNoGo.glCard p d = ∏ i : Fin d, (p^d − p^i)`.
- `GLNoGo.order_dvd_card_GL` — the general Lagrange step.
  Axiom audit: `[propext, Classical.choice, Quot.sound]`.
- `GLNoGo.not_dvd_gl6` — the numeric certificate `n ∤ |GL_6|`.
- `GLNoGo.card_gl6` — `|GL_6(F_p)| = glCard p 6`.
- `GLNoGo.no_gl6_embedding` — no injective hom from the order-`n` group into
  `GL_6(F_p)`.
- `GLNoGo.ord_20bit` — `ord_n(p) = 525165`, proved by the [pcc:unverified]
  `orderOf_eq_of_pow_and_pow_div_prime` certificate.

The group-theory theorem `order_dvd_card_GL` is axiom-clean. The concrete
numeric certificates (`not_dvd_gl6`, `ord_20bit`, and the prime checks) use
`native_decide`, so their audit lists native-decision axioms in addition to the
three standard ones. The mathematical content is kernel-checked; the numeric
certificates are native-evaluated.

## What this rules out

This is a structural obstruction, not a finite-sample nullity:

- It rules out **every** associative bilinear representation (Veronese, theta
  with a trivial cocycle, any low-dimensional algebra) for the harness curve.
- It explains why the Veronese fit was projectively bilinear but not
  associative: associativity would force a 525,165-dimensional algebra.
- It does NOT rule out a genuinely non-associative/projective construction with
  a non-trivial cocycle; that is the remaining open door, and the naive theta
  and Veronese tests show the cocycle is not trivial.

The measured executable frontier still stands: rho 0.5160, BSGS 0.5407,
pair-table 0.6889, k-sum 0.7672, Semaev 1.0439. No subexponential attack.
