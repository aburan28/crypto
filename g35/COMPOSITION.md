# When a multiplication of labels must lose information

A proposed way of evaluating the short product in [the filter construction](ISOLATION.md) is to map group symbols into a smaller algebra, multiply there and decode selected coefficients. Here is a constraint on **approximately composable** versions. It allows arbitrary computation on the realized batch before choosing the map. A separate [batch argument](BATCH.md) is essential because near constancy on average can hide every requested answer.

## Test on actual lists

Fix the realized full pools. Sample a word I by choosing uniformly and independently within each pool. Let s(I) be its point sum. Write τ for total variation between the law of s(I) and uniform on G. With high probability τ≤1/100. Indeed the [second moment](ISOLATION.md) gives

    E mean_u |R(u)/μ−1| ≤ sqrt(1/μ+2ℓ/N).

If the inner mean is t<1, replacing μ by the actual average multiplies the total variation bound by at most 1/(1−t), giving τ≤t/(1−t). Use Markov. No sampling or indexing by a group logarithm is involved.

For each channel assign arbitrary labels a_i(X) in a group H to the actual entries of each pool. Compute the ordered product Φ(I)=a₁(I₁)⋯a_ℓ(I_ℓ). Let δ be the probability that

    Φ(I) Ψ(J) ≠ K(s(I)+s(J)),

where J is an independent word from the same lists. One may take Ψ=Φ, or choose **any** function Ψ of the second word. K is any function on sums with values in H. They may both be optimized, even using the requested batch. All functions are fixed during the test. An exact multiplicative image of the group symbols passes with zero error. Separate offsets and a different calibration on the second factor are allowed. δ is an assumption about a map, never a runtime sampling estimate. We make no claim that accurate evaluation for just one coefficient implies this test.

**Lemma.** If τ≤1/100, δ≤1/100 and H has no element of order r, there are modal labels in the individual slots with

    Σ_i Pr[a_i(I_i) differs from its mode] ≤ 4δ.

In particular at most 8Nδ actual slot entries have exceptional labels on the size event. The estimate has no additive floor in τ.

## Proof

Call a first word good if its conditional failure rate is at most 1/10. At least 9/10 of the first words are good. Their sums occupy at least 89/100 of G by total variation. For every step v one can therefore choose two good words I,I′ whose sums differ by v. With the same J both tests pass with probability at least 4/5, giving

    K(t+v)=A(v)K(t),      A(v)=Φ(I′)Φ(I)⁻¹.

Here t=s(I)+s(J) is within τ of uniform. Hence this equality holds at ≥79/100 of uniform t. The left multiplier is unique at this level of agreement by cancellation. For two steps v,w, the direct equality and both successive equalities hold together at some t since 3·21/100<1. Thus A(v+w)=A(w)A(v). Prime order and the hypothesis on H force A≡1. Averaging agreement over all v gives collision probability ≥79/100 for K of independent uniform points. Consequently K equals a fixed c on at least that fraction of G.

For every fixed I the chance over J that K(s(I)+s(J))=c is ≥78/100. Fixing a good I shows that Ψ has an atom d of probability at least 68/100. Therefore for **every** I the events Ψ(J)=d and K(s(I)+s(J))=c overlap with probability ≥46/100. Unless Φ(I)=cd⁻¹ this overlap forces failures. Thus at most 3δ of the first words disagree with a common value. This last step removes a possible error floor from the nonuniform distribution.

Each prefix product and each single label is also constant with probability ≥1−3δ, since fixing the other independent factors gives a bijection on the factor in question. For a prefix followed by a new label let the two modal deficits be x,y. Their modes multiply to the mode of the longer prefix since the probability of both modes exceeds 1/2. If just one differs their product differs. The new deficit is at least x+y−2xy≥x+(1−6δ)y. Start with the empty prefix. Summing gives ≤3δ/(1−6δ)≤4δ as claimed. Neither commutativity nor a bound on degree or expression size was used.

## Paying for torsion and errors

Use the [explicit consecutive prime family](../g34/FAMILY.md), including its density-one condition d=ord_r(p)≥√r/b⁴. For other supplied curves retain the parameter d. If H is a subgroup of GL_n(F_{p^e}) and contains an element of order r, then en≥d. Indeed a nonidentity matrix satisfying X^r=1 is diagonalizable over a splitting field since p≠r. A nontrivial eigenvalue has Frobenius orbit d/gcd(d,e) over the extension, and this orbit fits in its characteristic polynomial. A unital algebra of dimension n over that field acts faithfully on itself by left multiplication, so the same statement holds for its units. This charges the dimension of an **explicitly materialized** element in an algebra basis or of a full vector for such a representation. A compressed description of an operator need not pay for an expanded matrix. An abstract group label could itself be the original point. A change of characteristic also changes this argument.

For many channels each with δ_j≤1/100 put Δ=Σ_j δ_j. Unless a channel admits r-torsion, the union of exceptional slot entries has size ≤8NΔ. This is simultaneous over any chosen maps, including postselection, since the only common probabilistic premise is the fixed τ and size event. The scale is meaningful. Change an arbitrary fraction α of one slot from identity to a nonidentity label, keep other slots trivial and use K=Ψ=1. The defect is exactly α and the slot deficit is α for α<1/2. With Ψ=Φ and a label of order two it is 2α(1−α).

## Explicit escapes

* With an accessible order-r element a, the abstract map x↦a^x in group coordinates composes exactly and distinguishes everything. The coordinates and efficient evaluation are **not** available as inputs. This checks the necessity of the group hypothesis.
* In E[t,ε]/(t^(ℓ+1),ε²) give an entry the nonunit label t(1+ε c_i). Every full word has a distinct label t^ℓ(1+ε c(I)), yet all products of two full words are zero. Set K=0. This passes the formal pair equality at zero error in dimension 2(ℓ+1). Cancellation is indispensable. Summing the labels alone yields just the overall volume and address sum. It does not yield the selected coefficients.
* One may skip the pair equality entirely and seek a specialized functional of **one product**. Even exact correctness of a single fixed input with prescribed weights gives no reason for products of two words to factor through their combined sum. See the [scope of the decoding argument](BATCH.md).
