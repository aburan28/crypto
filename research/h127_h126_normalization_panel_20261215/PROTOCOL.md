# H127 H126 normalization proof and fresh multi-curve panel

Protocol ID: `H127-H126-NORMALIZATION-FRESH-PANEL-001`

Status: frozen before the H126 observable is evaluated on any selected H127
curve. Every research statement is `[pcc:unverified]`. This is a structural
generalization experiment. It creates no scalar-label stream, fitted rule,
decoder, complexity claim, or ECDLP algorithm.

## Requirements and evidence contract

| Requirement | Frozen evidence |
| --- | --- |
| Coordinate-only inputs | Every nonidentity target is supplied to the evaluator only as `(curve_id,x,y)` |
| Fresh curves | Deterministic selector excludes the exact H124 and H125/H126 models before feature code reads the panel |
| Frozen observable | H126 `phi_j(Q)=ind_3(f_(3,Q)([j]G)/a_Q)` for `j=1,...,8`, with `B/P` symbols |
| Controls | exact `u=2,3` coordinate scalings, raw-class ablation, negation pairs, branch/pole locations |
| Accounting | setup, primary evaluation, both scale arms, field/group/marker/class counters |
| Reproducibility | non-random seed manifest, exact panel/source hashes, byte-identical replay |
| Independent check | separately coded verifier plus semantic mutations of phase, symbol, coordinate, cost, and panel identity |
| Formal scope | conditional quotient-scaling and cubic-class invariance in Lean; geometric scaling premises remain explicit |

## Prior-work boundary

The shared research-KB MCP tools are not loaded and `scripts/research-kb`
reports no executable in this runtime. The bounded fallback review checked the
merged H124 cyclic-cubic Miller-cover protocol and proof, H125 integral Prym
protocol and even-feature obstruction, H126 derivation source/result/custody,
and their cited primary sources:

1. Victor Miller, *Short Programs for Functions on Curves* (1986),
   <https://crypto.stanford.edu/miller/miller.pdf>.
2. Katherine Stange, *Elliptic nets and elliptic curves*, Algebra & Number
   Theory 5 (2011), <https://doi.org/10.2140/ant.2011.5.197>.
3. Eisenträger, Lauter and Montgomery, *The Weil Pairing, and Its Efficient
   Calculation*, Journal of Cryptology 21 (2008),
   <https://doi.org/10.1007/s00145-004-0315-8>.

This receipt supports continuity with the exact H126 mechanism. It is not a
publication-novelty or absence claim.

## Formal statement and boundary

For a regular marker, work in the multiplicative group of nonzero field
elements. The executable H124/H126 coordinate convention supplies the two
premises

```text
f' = u^2 f,
a'_Q = u^-4 a_Q.
```

Then

```text
f'/a'_Q = u^6 (f/a_Q),
u^6 = (u^2)^3.
```

The Lean file proves these two group identities and packages the second as
cubic-class equivalence. It does not formalize the elliptic curve, the Miller
divisor, the local expansion, or the premises themselves. Those remain exact
native checks on every evaluated row.

## Fresh structural panel

The selector starts at the smallest prime `p >= 211` with `p = 1 mod 3` and
continues upward. For each field it takes the lexicographically first
`1 <= A,B < p` satisfying all of:

1. `4 A^3 + 27 B^2 != 0 mod p`;
2. `j(E)` is neither `0` nor `1728`;
3. `#E(F_p)=r` is prime and `r > p/2`;
4. the exact `(p,A,B)` is absent from the H124 and H125/H126 panels;
5. the `(p,j)` identity has not already been selected.

The generator is the lexicographically first affine point. Stop after five
curves. The selector reads no H126 phase, trace, scalar label, or target
feature. Its output and SHA-256 become frozen inputs before the generalized
producer and verifier are written.

The frozen selector output is `H127_FRESH_PANEL.json`, SHA-256
`01ecd8251a8c1b21697e449f7fb40cf2d0da51dc4556bcde6b089a0acc0ccf7e`:

```text
F_211: y^2=x^3+x+1,   r=223, G=(0,1)
F_223: y^2=x^3+x+25,  r=199, G=(0,5)
F_229: y^2=x^3+x+44,  r=239, G=(0,68)
F_241: y^2=x^3+x+22,  r=227, G=(1,54)
F_271: y^2=x^3+x+19,  r=281, G=(3,7)
```

## Frozen evaluation

For each selected curve, enumerate all affine points in coordinate order. The
prime-order condition makes these exactly the nonidentity targets. For every
target `Q`, evaluate the existing H126 Miller convention

```text
f_(3,Q)=l_(Q,Q) l_(2Q,Q)/(v_(2Q) v_(3Q))
```

and the exact leading unit `a_Q` from the H124 local formula. Evaluate the
eight markers `R_j=[j]G`, `j=1,...,8`. Emit `B` when `R_j=Q`, `P` when
`R_j=3Q`, and the exact derivative limit at cancelled finite `0/0` values.
For every regular marker record normalized and raw cubic classes relative to
the least cubic nonresidue of the field.

Repeat the complete row under coordinate scalings `u=2,3`. Require the exact
native laws for `f`, `a_Q`, every normalized class, and every `B/P` position.
No failed marker is dropped and no curve, scale, target, or threshold is
replaced.

## Frozen statistics and decision

Report per curve and in aggregate:

- targets, negation pairs, complete and regular-marker distinguished pairs;
- regular entries compared on both sides;
- unique normalized vectors and `B/P` entries;
- rows whose raw phase changes under at least one scale;
- exact scale-law failures, independently verified rows, and operation counts.

The candidate passes the fresh structural screen only if all five curves
finish, all exact scale and verifier checks pass, every curve has at least two
normalized vectors, and every curve has at least one `Q,-Q` pair distinguished
at a marker regular for both. Any failure is reported under this same protocol.

## Execution and stopping rule

The computation is deterministic and has no random stream. Development
self-tests may run locally. The scientific panel executes exactly once after
the panel, protocol, producer, verifier, mutator, source revision, and build
closure are committed. The repository default isolated backend is EKS Spot,
with two vCPUs, 4 GiB, 900 seconds, zero automatic retries, and a USD 0.25
attempt ceiling. If that backend is unavailable, the scientific run remains
open rather than being silently replaced by a local result.

## Lean inheritance table

| Research object | Lean structure/theorem | Status |
| --- | --- | --- |
| Nonzero field values | generic `CommGroup G` | instantiated abstractly |
| Coordinate-scaled quotient | `normalized_scale` | proved from explicit scaling expressions |
| Sixth-power multiplier | `sixth_power_is_cube` | proved generically |
| Cubic residue class | `CubicEquivalent` | defined as multiplication by a cube |
| Class-value invariance | `class_invariant_of_cube_rule` | proved for any class map constant on cube multiplication |
| Miller/local-unit scaling | native H124/H126 formulas | explicit unformalized premise boundary |

No stronger crypto-lean theorem was found through the unavailable KB surface.
The reusable generic content is elementary `CommGroup` algebra, so this scoped
project instantiates Mathlib directly and introduces no curve-specific axiom.

