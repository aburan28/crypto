# First-order readout on anomalous Weierstrass fibers

## Family and tangent criterion

Let p>3 and let E over F_p be a smooth short Weierstrass curve
y²=x³+a x+b with exactly p rational points. Given a tangent
direction (u,v), form the elliptic curve E_ε over
R=F_p[ε]/(ε²) with coefficients a+uε and b+vε.
For a rational point P, take any lift P̃ to E_ε(R) and put

```text
L_(u,v)(P) = (-X/Y)([p]P̃) / ε ∈ F_p.
```

The argument of -X/Y reduces to the identity. Reduction has an
additive kernel with this parameter, and multiplication by p kills
that kernel over R. The map is therefore an additive homomorphism
independent of the lift.

The relative Frobenius sends E_ε to the constant Frobenius twist
of E, since raising to the p-th power kills ε. It sends every lift
of P to the same constant point in the twist. Write [p]=V∘F.
On the reduction, the rational group of order p is the kernel
of the Verschiebung V on the twist. If the readout vanishes on a
nonidentity P, then V kills the corresponding constant point over
R. Its p multiples give the full constant subgroup in ker V, since
both subgroup schemes have rank p. The quotient of the constant
twist by that constant subgroup is constant, so E_ε is a trivial
deformation. Conversely a constant deformation admits constant
p-torsion lifts and its readout vanishes.

Over R, an isomorphism of short Weierstrass models over the
identity on the reduction is a scaling by 1+sε. Its effect
on the coefficients is (u,v)=(4as,6bs). Thus the readout on
a nonidentity point is nonzero exactly when

```text
4a v − 6b u ≠ 0 in F_p.
```

This criterion also applies at exceptional j-invariants, where a
derivative of the coarse j-invariant can vanish. For a=0, the
b-direction is a scaling and the a-direction is nontrivial.

In particular, for p≡11 modulo 12 consider the two surfaces
y²=x³±x+t. Every anomalous fiber in either surface has a nonzero
readout in the t-direction. This family is nonempty for every
such p. The trace-one isogeny class exists by Waterhouse's theorem.
The j=0 curve has trace zero because the cube map is bijective,
and b=0 would give rational two-torsion. Thus a≠0 and b≠0.
Fourth powers are squares when p≡3 modulo 4, so rescaling puts
the nonzero a coefficient in {1,−1}. The family concerns a
given anomalous fiber. The offline selection of synthetic fixture
parameters is separate from evaluating the readout.
[Waterhouse, Abelian varieties over finite fields](https://www.numdam.org/item/ASENS_1969_4_2_4_521_0/)

## Coordinate relation and cost

For an affine P=(x,y), the group of odd order p ensures y≠0.
A lift can keep x constant and set the y-coordinate to
y+ε(ux+v)/(2y). To evaluate the identity parameter without dividing
by an infinitesimal, compute U=[(p−1)/2]P̃ and V=U+P̃. Their
reductions are opposites. If β=x(V)−x(U) is infinitesimal and
α=y(V)−y(U) is a unit, the projective chord formulas yield
-X/Y=β/α modulo ε². This gives L directly from the
first-order x difference and the reduced y difference.

With nontrivial direction and Q=[k]G the exact scalar relation is
L(Q)=kL(G). Calibration at G, inversion of its nonzero readout, and
one readout at Q require O(log p) elliptic additions over dual
numbers. A nonzero input generator can be certified by a base
field [p] multiplication. For p≥7 the Hasse bound lies below 2p,
so this also certifies the anomalous order. Field arithmetic and
inversions therefore give polylogarithmic bit cost on the stated
family. Generic square-root recovery needs order sqrt(p) group
operations. Semaev already gives logarithmic arithmetic complexity
for characteristic-p torsion. The result here describes the
deformation direction that realizes a readout in that established
case. [Semaev, Evaluation of discrete logarithms in a group of p-torsion points of an elliptic curve in characteristic p](https://doi.org/10.1090/S0025-5718-98-00887-4)

For a subgroup of order r prime to p, the same construction with
[r] does depend on the lift. Multiplication by r acts invertibly
on the additive kernel. In the negative control, shifting the
lift by a unit tangent changes the coefficient by exactly r in F_p.

## Comparison with a lift modulo p²

Fix the integer representatives a and b. Let M_j(P) be the identity
parameter divided by p after multiplying a lift of P by p on the
curve with coefficients a and b+pj over Z/p²Z. The affine
intermediate calculations have unit denominators and the final
identity parameter has the same formula as for dual numbers.
Varying b by pj changes the first-order digits by the derivatives
of those rational formulas. Hence

```text
M_j(P) − M_0(P) = j L_(0,1)(P) modulo p.
```

When a≠0, the unique coefficient lift with zero readout has
j = −M_0(G)/L_(0,1)(G). Both maps are additive, so the same j
vanishes for the whole rational p-subgroup. The replay checks the
finite difference and zero lift on 928 toy inputs. This relates
the surface tangent to the coefficient choice in the classical
anomalous-curve method.

## Bounded native replay

Run from this directory.

```sh
set -e
build_dir=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -Werror tangent_replay.cpp -o "$build_dir/tangent_replay"
sha256sum -c SHA256SUMS
"$build_dir/tangent_replay" < tangent.tsv > "$build_dir/tangent.out"
cmp "$build_dir/tangent.out" tangent.expected
```

The fixture contains synthetic p, a, b, subgroup order, generator
coordinates, and a mode. Mode 0 is an anomalous fiber in the stated
family, mode 1 is the exceptional j=0 anomalous control, and mode 2
is the prime-to-characteristic control. The output begins with p,
a, b, subgroup order, mode, target count and recovered count.
It then gives the readout setup, readout queries, baby-step
giant-step setup and baby-step giant-step queries, with two
counts per phase for point-addition calls and base-field inversion
calls. The next two columns are the number of tangent directions
checked exhaustively and the number with a zero readout. The final
two fields count the mixed-characteristic tests and give the
coefficient jet with zero readout, or −1 when untested. The
prime-to-characteristic control reports only the target count.

The replay verified 1,078 nonidentity characteristic-order inputs
on 17 synthetic fibers and 30 prime-to-characteristic controls.
It tested all 170 tangent directions on the fields of orders 7
and 11, with exactly 18 zero directions as predicted. It checked
a second lift, a different scalar split, the coordinate-scaling
direction, and recovery by multiplication for each positive input.
On p=100019, the 24 bounded queries used 576 readout
point-addition calls and 600 inversions, after 24 setup point
additions and 26 inversions. Baby-step giant-step used 3,167
query additions and inversions, after 317 setup addition calls
and 316 inversions. These are operation counts. Dual-number and
base-field additions have different arithmetic costs.
