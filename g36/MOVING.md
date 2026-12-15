# Varying the compensating pole while keeping the actual inputs fixed

This second test allows **all cancellations**, including between different groups of prefixes. It uses a different restriction from [the fixed-reference bound](HASSE.md). Fix the actual lists, addresses, masks, requested positions and any chosen batch specialization. Vary only Q over a set S of nonrational quadratic points. Every required rational residue is independent of Q. In this test the probes and coefficients of a linear readout are **independent of Q**, which can be chosen last. There is no assumption that G35's label multiplications compose, no reweighting of the slots and no restriction to explicit candidates.

For clarity, a probe can take any coefficient of nonnegative order at a rational center of the scalar relative to η of any fixed partial or complete sum of translates of ω_Q. This includes finite parts at poles. It omits the actual principal coefficient. Use the translated parameter of the residue calculation, independent of Q. Include arbitrary joint linear processing of all such data. The same result holds for any fixed linear combinations of individual translated terms. In fact we grant all the scalar jets from **every** rational difference V. Let J be the maximum order exposed.

## Finite inequality

For any one scalar output formed linearly, let c be the required constant in Q. If the output has an additive term independent of probes, subtract it from c. For c≠0 the fraction of S on which the output is correct is at most

    min(1, r(J+1)/|S|).                                         (1)

The bound is uniform over the entire preprocessing. A direct Q-independent term equal to the correct answer already solves that coordinate. The conclusion applies to a scalar address component of a single fixed residual, even if all other outputs can be ignored. It also bounds the expected fraction correct over any preselected set of nontrivial outputs by linearity. If that set must be mostly correct, Markov applies even with postselection of the correct positions. Positions chosen only after seeing Q need this fraction bound or a separate union argument. For the entire set of quadratic points outside G, |S|=Θ(p²), so constant success needs maximum order Ω(p). A family with only Θ(p) possible references, for instance the convenient choices with x_Q rational, does not give that conclusion.

### Proof by principal parts in the second variable

Write b_{V,j}(Q) for the coefficient of order j of f_Q at V with parameter translated from O. Changing parameter mixes the initial segment by fixed linear transformations, including the constant principal residue at O for a nonlinear change of parameter. We use exactly the translated parameter for coefficients at singular centers. If a change inserts a known multiple of the principal part it must be charged as a residue input or an additional Q-independent term.

For finite rational V, the coefficient b_{V,j} as a rational function of Q has pole order **exactly j+1 at Q=V**, no other finite pole, and at most a simple pole at O. To see this, near the diagonal at V use coordinates z for the first point and w for Q, in the same local chart. The kernel is a regular unit divided by z−w since the local abscissa derivative 2y_V is nonzero. Expanding in z gives a leading nonzero multiple of w^(−j−1) with all other poles there of lower order. Near Q=−V use

    (y(X)+y_Q)/(x(X)−x_Q)
      = (x(X)²+x(X)x_Q+x_Q²+A)/(y(X)−y_Q).

The denominator on the right is a unit there. At Q=O the coefficient of the simple pole is independent of X near V. The degree-one leading term of x(X)−x_Q in the diagonal argument is used only at rational V with nonzero ordinate.

At V=O the [expansion](RESIDUES.md) gives b_{O,0}=0. For j≥1 there is only a pole of order j+1 at Q=O. For odd j=2k−1 the highest pole term is x_Q^k. For even j=2k with k≥1 it is −y_Q x_Q^(k−1). This follows since U starts with z² and is even. It also works beyond the characteristic, as it uses ordinary series coefficients.

In any linear combination that is constant as a rational function, at each finite V take the largest j used there. Its leading pole cannot be canceled by data from another V or lower coefficients. All its coefficients must therefore vanish, successively. The remaining positive orders at O also have distinct pole orders. The only possible rational constant is zero. Any purported nonzero constant minus the readout is therefore a nonzero rational function with total pole degree at most r(J+1). Counting zeros proves (1). For a partial set of differences, replace r(J+1) by the sum of one plus the maximum order per used finite V plus a bound at O, namely the maximum of 1 and one plus any order used there.

## A nonlinear consequence for a different guarantee

Suppose a scheme works unchanged if one replaces ω_Q by **any affine combination** of those base differentials with coefficients in K summing to one. This does not change a single rational residue. Take any t scalar probes of the stated kinds fixed independently of this choice. If r(J+1)<|S|, zero lies in the affine span of their joint vectors as Q varies. Otherwise a linear functional would equal one on all the vectors, contradicting (1). By elementary elimination, at most t+1 references suffice to realize zero.

Thus for this guarantee even an arbitrary nonlinear decoder of the t probes must already give the answer on zero probe data. For an adaptive deterministic decoder choose the probes along the all-zero path and apply the same argument to that finite list, including any output locations it selects. The argument concerns worst-case correctness for all these differential representatives. It does not preclude success with high probability over a single random Q for arbitrary nonlinear decoding. It also allows a decoder that solves the task from the original lists alone.

## Sharp boundaries

* The [synthetic jet test](jets36.py) on the order-five curve over F₇ gives 50 nonrational reference points. The constant raises the span dimension through order nine, but at order ten the span is the whole set of functions on those 50 choices. The boundary is about evaluations on a finite parameter set.
* At a **known** reference, regular scalar differences at Q and −Q followed by a power give the [exact projector](HASSE.md). With one unknown reference from the nonsquare family, even the finite part of one atom suffices for a nonlinear blank test. At V=O it is zero, while at finite rational V it is nonzero since y_Q lies outside F_p. For more general Q, equality y_Q=−y_V alone can occur at a different abscissa.
* One may instead expand in the parameter t=−x_Q/y_Q at Q=O after taking the finite part in X. For each finite rational V the coefficient of t⁻¹ of b_{V,0} is −1, whereas b_{O,0}=0. Thus the coefficient of t⁻¹ of the aggregate finite part at u, plus the known total weight, gives the requested residue. The two expansions are ordered. A series in Q evaluated before taking the finite part in X need not commute at their meeting pole. This is an explicit escape from a fixed linear combination of sampled values. Evaluating this iterated coefficient implicitly remains open.
