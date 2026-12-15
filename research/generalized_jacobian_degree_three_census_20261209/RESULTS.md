# Degree-three smoothness in a complete cuspidal rigidification fiber

For a uniformly chosen degree-three divisor above a fixed nonzero odd-order class, the fully split fraction is **0.166666666675** on the Rosetta S59 curve and **0.166666666082** on the archived F4 S59 curve. The fractions are exact counts divided by the fiber size, rounded here to twelve decimal places. Both use the same prime and differ from exactly 1/6. The selected torsion section has a separate finite counting constraint when its degree shift is invariant under point negation. Its actual split frequency remains open. [Selected-section parity bound](SECTION_SYMMETRY.md) [pcc:unverified]

## Criterion and population

An effective divisor is **B-smooth** if each closed point in its support has residue degree at most B. Over a finite field this degree is the length of the Frobenius orbit of the geometric point. For degree three, 1-smooth means three rational points counted with multiplicity. A divisor is 2-smooth if it is fully split or has one rational point and one closed point of degree two. [Finite-field closed points](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf)

Let O be the identity, T a rational point, and L the degree-three line bundle with divisor class 2[O]+[T]. Its effective divisors have elliptic sum T. Write q for the field size. The complete projective linear system has q²+q+1 rational divisors. Those containing O form a projective line of q+1 divisors. Removing them leaves **q² divisors in every underlying class**, including the identity. These projective-space counts follow from Riemann–Roch on the elliptic curve. [Earlier projective degree-three count](../hourly/prime-field-smoothness-degree3.md)

For T different from O, evaluation on 3[O] identifies the three-dimensional section space with the three-dimensional space of jets. The kernel is the section space of L(−3[O]), a nontrivial degree-zero line bundle. The jets that generate the line bundle on 3[O], modulo constant scale, number q². Each gives exactly one of the effective divisors above. A degree shift identifies these choices with the entire generalized-Jacobian fiber, and the prime-to-characteristic torsion section then selects one choice for each torsion class. At T=O the enumeration still counts affine divisors, but the jet map has a kernel. [Degree-two treatment of rigidification](../generalized_jacobian_degree_two_census_20261208/RESULTS.md) · [Rigidified Picard groups, §1.4](https://www.cambridge.org/core/journals/compositio-mathematica/article/modular-curves-and-neron-models-of-generalized-jacobians/60031C6B9CE3CA2E79A834EB241978CF)

## The two S59 curves

Both curves have q = 288230445959117953 and **q² = 83076789977792014721265417766910209**. The table applies to every nonzero odd-order T on the indicated curve. A double plus a single means exactly two distinct rational support points. The distinct, double and triple cases together count fully split divisors. [Rosetta fixture](../ic_coordinate_rosetta_20261127/protocol.json) · [Archived F4 fixture](../s59_f4_storage_20261201/reference.jsonl)

| Quantity | Rosetta | Archived F4 |
|---|---:|---:|
| Rational group order | 288230445966535312 | 288230445453696349 |
| Three distinct rational points | 13846131663677971729459252257287581 | 13846131614406037435124719062291953 |
| One double plus one single | 288230445966535308 | 288230445453696346 |
| One triple rational point | 1 | 1 |
| One rational point plus a degree-two closed point | 41538394988896007360605200283605023 | 41538394988896007232907209483067092 |
| One degree-three closed point | 27692263325218035342970519259482296 | 27692263374489969765003043767854817 |
| 1-smooth fraction (rounded) | 0.166666666675 | 0.166666666082 |
| 2-smooth fraction (rounded) | 0.666666666675 | 0.666666666082 |

**The number of 2-smooth divisors is constant across underlying classes on each of these curves.** Both group orders are 1 modulo 3, so every rational T has exactly one rational third. As the count below shows, this fixes the number of degree-three closed points in each class. On Rosetta, the fully split count increases by exactly one for a T with no rational half. On the F4 curve every class has a rational half and the fully split count is constant as well. These statements concern the whole population of divisors over T. They do not establish independence between the torsion section's choice and the support of its selected divisor. [Counting check](check.py)

## Counting argument

Let Nⱼ count the rational points over the degree-j extension, N = N₁, and hⱼ(T) count the rational solutions of [j]P = T.

1. **Rational support.** Permuting ordered triples of rational points with sum T gives (N² + 3N + 2h₃)/6 projective split divisors by Burnside's lemma. Removing one O from a split divisor containing O identifies that subset with the (N + h₂)/2 projective split divisors of degree two and sum T. The affine split count is therefore **(N² − 3h₂ + 2h₃)/6**. The projective multisubset argument already appears in the earlier report. [Degree-three class counts](../hourly/prime-field-smoothness-degree3.md)
2. **Repeated rational support.** Write the repeated point as P. The remaining point is T−2P. Both must differ from O, so there are N−1−h₂+[T=O] choices, including triple points. Exactly h₃−[T=O] are triple points. Here [T=O] is 1 for the identity class and 0 otherwise.
3. **Closed points.** Write F for Frobenius. The map 1+F+⋯+Fʲ⁻¹ has derivative 1. Its degree is Nⱼ/N by composition with 1−F. Its fiber over a rational T lies in the degree-j extension, since (1−Fʲ)P=(1−F)T=0. For j=2,3 the fiber includes hⱼ rational points and the rest occur in orbits of length j. There are **(N₃/N−h₃)/3** closed points of degree three with trace T. For degree two, each of the (N₂−N)/2 closed points can be paired with the unique rational point making the sum T, except when that rational point is O. Hence the mixed count is **(N₂−N)/2 − (N₂/N−h₂)/2**. The five categories sum to q². [Frobenius and extension-field counts](https://crypto.stanford.edu/pbc/notes/elliptic/count.html)

## Geometric checks over the five-element field

The checker exhausts rational multisets of three affine points and constructs closed points directly as Frobenius orbits over the degree-two and degree-three extensions. It assigns divisors to classes by summing the geometric points, including multiplicity. This gives a per-class check of every formula above on two curves. The second curve includes classes with no rational half or no rational third. [Checker](check.py)

| Short Weierstrass coefficients (a,b) | Classes checked | Three distinct | Double plus single | Triple | Mixed | Degree three |
|---|---:|---:|---:|---:|---:|---:|
| (2,1) | 7 | 20 | 30 | 6 | 84 | 35 |
| (0,1) | 6 | 10 | 20 | 5 | 75 | 40 |

From this directory, run `python check.py` in a SageMath Python environment (tested with SageMath 10.10). The small-field checks enumerate all 325 divisors and check every class separately. For S59 the checker obtains the group orders using PARI, counts rational two-torsion from the defining cubics, and evaluates the exact formulas. The S59 figures supply a reference for testing a specified sampling rule. Neither a section frequency nor a solver running time was measured. [pcc:unverified]
