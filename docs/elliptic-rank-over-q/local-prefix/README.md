# Local information and the next descent after a paired prefix

Fix E/ℚ with no rational point of order two. Choose any finite set
of places Σ containing infinity, 2, all bad primes and any auxiliary
places needed for Smith II. In the
positive squarefree twists Eᵈ, ordered by d, require d to be a
square in ℚᵥ for each v in Σ. Fix k ≥ 1. Require also that the
abstract paired pure Selmer data through 2^k agree with E as in
[the paired prefix argument](../paired-prefix/README.md).
Write R_j for the pure Selmer rank at 2^j and b = R₁(E) mod 2.

**Arithmetic consequence for review.** These two requirements together
hold on a positive-density set. Among the matches the limiting fraction
with R_(2k+t) > b, for any fixed t ≥ 1, is at most

| Parity b | Upper bound | Exact fraction if R_(2k)(E) = b+2 |
| --- | --- | --- |
| 0 | (4/3) · 2^(−t) | 2^(−t) |
| 1 | (4/3) · 8^(−t) | 8^(−t) |

Thus almost every match has rank ≤ b. In even parity almost every
match has rank zero. In odd parity no lower bound on rational rank
is used. The constants in the table are independent of the fixed
prefix and places. The convergence threshold can depend on both.
No limit with a growing set of local conditions is asserted.
[pcc:unverified]

## Consequence for a rank upper estimate

Suppose a rule is always an upper bound and at E depends on only
finitely many local isomorphism classes and paired group queries.
Take Σ and k large enough to cover all queries on that run. Every
match gives the same answers, so even an adaptive rule must give
the same output on these twists. If its value at E exceeds b, the
rule overestimates on a **positive density** of twists. At an E of
rank r > b the overestimate there is at least r−b. This precludes
an everywhere valid rule of this kind that is exact on density one
in that family. Conversely, a sound lower estimate using the same
data cannot exceed b at E.

For example, take the [rank-two curve of conductor 389](../same-pairing/README.md).
Here [PARI](example.gp) gives R_j = 2 for all j by the two independent points and the
2-Selmer upper bound. In the matching family the limiting fraction
first reaching zero at exponent 2k+t is 2^(−t) for t ≥ 1, by
subtracting successive tails. The full 2-primary Sha on those
twists has type (ℤ/2^(2k+t−1))² by Kummer and cyclic decomposition.
[pcc:unverified]

The information is unmarked. It excludes the full list of bad
primes of the unknown twist, local coordinates of chosen global
classes, equations, rational point searches and height bounds.
A universal rank upper bound over ℚ remains open.

## Applying the distribution theorem

Use [Smith II, Definition 2.2, Case 2.13, Theorem 2.14 and Examples
3.2–3.3](https://arxiv.org/pdf/2207.05143#page=10) on E[2^∞].
The irreducible cubic has image C₃ or S₃. For C₃ the exceptional
automorphism condition is excluded over the totally real base ℚ
as in Example 3.2. For S₃ Example 3.3 applies directly. The only
invariant subgroups of E[2] are 0 and E[2]. In both cases the
quotient of the divisible module has the same two-torsion module
via identity or doubling, so every twist is favored.

Choose the trivial local characters at Σ, chosen as above
for the theorem. Every quadratic character is admissible. The
squarefree representative is positive, prime to the fixed finite
places and 1 modulo eight. The height away from Σ equals d.
The pool has positive density by the squarefree sieve in reduced
residue classes. The whole set Σ stays fixed. Since E[2] has no
invariants, the connecting image in Smith II contributes zero,
and the ranks there agree with the pure ranks used here. [pcc:unverified]

The parity character in (2.4) is the sign of the permutation
in additive notation, trivial for C₃. Hence parity is fixed by
the local vector and agrees with the trivial twist. By the
[paired classification](../paired-prefix/README.md) the extra
condition prescribes exactly R₁,…,R_(2k). Its model probability P
is positive. The initial distribution gives positive mass at
each dimension of the chosen parity. Each required transition
is attained by a direct sum of hyperbolic planes and a zero form.
The chain absorbs at b almost surely by the tail estimate below,
so summing the complete profile law gives these ordinary cylinder
probabilities.

In the empirical local pool let A be the matching fraction and
C the fraction both matching and surviving t further steps. If
δ bounds the sum of absolute differences in Theorem 2.14, then

    |A−P| ≤ δ,    |C−P · tail(b,t,R_(2k)(E))| ≤ δ.

Division gives the limiting conditional probability. For A > 0
the upper estimate in the table holds at finite height with an
additional 2δ/A. For each t, Kummer bounds the upper density of
rank > b by the corresponding limiting tail. Taking the infimum
over t gives zero without interchanging two limits. All arithmetic
inputs in this section are external to the Lean proof.

## Uniform tail calculation

For a uniform alternating binary matrix of size n let J denote
nullity. Each nonzero vector is killed with probability 2^(1−n)
by choosing a basis starting with it. Hence E[2^J] = 3−2/2^n.
The [border recurrence](../border-moment/Border.lean) computes
the expectation of any function of J. From dimension j of the
old radical the new column restricts to zero on it with probability
2^(−j). The nullity then rises by one, otherwise it falls by one
by eliminating the nondegenerate part. This interpretation in
odd dimensions is a paper input. The earlier
[matrix count](../alternating-forms/Forms.lean) treats even sizes.

For n of parity b set w(n) = 2^n−2^b and q = 1/2 or 1/8 respectively.
The moment gives E[w(J)] ≤ q w(n), with equality at n = b and b+2.
For larger n use E[w(J)] ≤ 3−2^b. Survival implies w ≥ 3·2^b.
Use the uniform moment bound on the first step and contract on
each later step to get

    Pr(survival after t) ≤ (3−2^b) q^(t−1)/(3·2^b) = (4/3) q^t.

At b+2 survival requires the zero matrix every time, giving q^t.
Thus the exponential rates are sharp.

## Audit

[Local.lean](Local.lean) uses the namespace `EllipticRank.Local`.
All eleven names are covered in the [log](verification.log).

| Declarations | Checked scope |
| --- | --- |
| q, weight, tail | Parity constants and iterated border averages |
| mono, scale, first | Order on parity support, scaling and first moment |
| contract, weighted, uniform | Contraction and both estimates for all dimensions and positive times |
| sharp | Exact probabilities at the two smallest states of each parity |
| conditional | Finite ratio inequality under explicit discrepancy bounds |

[controls.py](controls.py) enumerates all alternating binary matrices
through size six by row elimination. It checks 16 transitions with
rational arithmetic and rejects the odd rate used in even parity.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
