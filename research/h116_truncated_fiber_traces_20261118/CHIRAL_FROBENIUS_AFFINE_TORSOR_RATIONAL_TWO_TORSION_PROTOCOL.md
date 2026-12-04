# H116 rational-two-torsion affine-lift screen

Protocol ID: `H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-R2T-003`

Filed after the replay-qualified modulus-four census and before enumerating any
modulus-eight lift or reading any scalar label. All predictions and thresholds
below are frozen obligations. [pcc:unverified]

## Question

Which collided classes in the full `AGL(2,Z/4)` census can actually be the
Frobenius action on `[4]^-1(T)` when `T` is a rational nonzero two-torsion
point, as it is on every marked H116 source and dual model?

The parent census intentionally ranged over all affine elements. The geometric
model is narrower: Frobenius is linear on `E[8]`, fixes `T`, and its restriction
to the sixteen-point fiber is affine only after a division point is chosen as
origin. This screen imposes that missing compatibility exactly.

## Literature and prior-art boundary

Jones--Rouse, <https://arxiv.org/abs/0706.2384>, defines the finite-level
arboreal action as a torsion translation semidirect the ordinary torsion
representation. Cerchia--Rouse, <https://arxiv.org/abs/1909.07468>, writes the
same map in `Z_l^2 semidirect GL_2(Z_l)`. Liang--Rouse,
<https://arxiv.org/abs/1810.10583>, studies precisely the affine 2-adic image
under a rational two-torsion constraint. These sources establish the typed
object, not an ECDLP scalar decoder.

The shared research-KB wrapper was attempted on 2026-11-30 but no
`research-kb` executable was available. Four exact/negative/application web
queries, the three primary sources above, the H116 return-phase report and the
committed parent/child panels were checked instead. No source found supplies a
generic scalar-label rule from the finite class tested here; this is a search
receipt, not a novelty proof. [pcc:unverified]

## Exact finite model

Let `V8=(Z/8)^2`, and identify its nonzero two-torsion points with

```text
V8[2] - {0} = {(4,0), (0,4), (4,4)}.
```

For every `F in GL(2,Z/8)` and every nonzero `T` with `F*T=T`, enumerate

```text
B_T = { beta in V8 : 4*beta=T }.
```

The fiber has sixteen points. Its differences are `ker[4]=2*V8`, identified
with `(Z/4)^2` by `u |-> 2u`. For each `beta in B_T`, define

```text
M = F mod 4,
c = (F*beta-beta)/2 mod 4,
g_beta(u) = M*u+c.
```

Division by two is well-defined because `4(F*beta-beta)=F*T-T=0 mod 8`.
The implementation must check pointwise that

```text
F(beta+2u) = beta+2*g_beta(u) mod 8
```

for all sixteen `u`. Changing `beta` may translate the affine coordinates but
must never change the exact `AGL(2,Z/4)` conjugacy class.

## Frozen prediction and decision rule

The first census collision, classes `3/6/9`, has linear reduction
`[[0,1],[1,1]]` over `F_2`, an order-three element with no nonzero fixed vector.
It is therefore predicted to have zero rational-two-torsion lifts.

- **Compatibility survivor:** after removing classes with zero compatible
  lifts, at least one quotient-decorated signature still contains two exact
  affine conjugacy classes. Preserve the lexicographically first signature and
  two smallest class IDs as the finite-field realization target.
- **Compatibility obstruction:** no signature still collides. Record the exact
  obstruction and move the H116 family to the already named deeper modulus-eight
  or a different marked target, without reading scalar labels.

The primary statistic is the number of collided signatures among compatible
classes. Also report the compatible class count, compatible affine element
count, `(F,T)` pair count, beta-origin checks, class-ID multiplicities, the
excluded status of classes `3/6/9`, and the canonical surviving pair, if any.

## Controls

The native producer must reject unless:

1. `|GL(2,Z/8)|=1536` and every matrix has a two-sided inverse;
2. exactly three nonzero candidates for `T` are checked for every matrix;
3. every admitted `(F,T)` has exactly sixteen origins `beta`;
4. the restriction identity above holds on all sixteen fiber points;
5. all sixteen origins yield one exact affine conjugacy class;
6. every induced affine element occurs in the committed 33-class modulus-four
   partition and has the same frozen signature;
7. the reduced linear matrix fixes `T/4` over `F_2`;
8. classes `3`, `6`, and `9` have zero admitted lifts;
9. a separately written native verifier recomputes the complete result object;
10. three producer executions and two verifier executions are byte-identical
    across separate GitHub jobs.

## Cost and claim boundary

This is a fixed finite compatibility screen over at most 1,536 matrices, three
marked torsion points, sixteen origins and sixteen fiber points. Report exact
counts; wall time is transport diagnostics only. No curve target, scalar label,
ECDLP recovery, asymptotic runtime or speed comparison is evaluated.
[pcc:unverified]
