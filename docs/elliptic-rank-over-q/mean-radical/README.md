# Mean size of the Cassels–Tate radical without inertia detection

**Status.** This is a paper argument for review, with conditional
[Lean proofs](Mean.lean) of the finite steps. The global arithmetic is
unverified in Lean. No priority claim is intended.

Let E/Q have no rational point of order two. Let V = E[2],
W = Sel₂(E/Q), n = dim W and q = 2ⁿ. Fix any finite set Σ containing
infinity, 2 and every bad prime. Consider positive primes p outside Σ
that are squares locally throughout Σ and inert in the cubic root field
of E. All proportions and averages here are relative to **these primes**
ordered by size, for a fixed E and Σ. No sieve or special starting model
is required.

**Proposed formula.** Identify the Selmer spaces of the quadratic twists
Eᵖ with W. Let Rₚ be the radical of the alternating Cassels–Tate pairing
pulled back to W. Then

    mean |Rₚ| = 3 − 2/q.

This removes the detection hypothesis of the [inertia argument](../inertia-pairing/README.md)
for the first moment. It gives no general assertion of uniformity over all
alternating forms. In particular it includes the cyclic cubic case, where
the endomorphism field of the simple binary representation is F₄.

The Kummer image lies in Rₚ, and no twist has rational two-torsion. Hence

    limsup average 2^(rank Eᵖ(Q)) ≤ 3 − 2/q,
    upper relative density of rank ≥ r ≤ (2 − 2/q)/(2ʳ − 1)   for r ≥ 1.

For even n at least one third of eligible primes give rank zero in lower
relative density. For odd n at least five sixths give rank at most one.
Indeed the radical dimension has the parity of n. For even n its size
is at least one, rising to at least four when nontrivial. For odd n it is
at least two, rising to at least eight when the dimension exceeds one.
For the general tail use size at least one everywhere and at least 2ʳ
on the exceptional primes. The average of the rank statistic itself
need not be known to exist for this reasoning.

## 1. Arithmetic inputs and the finite quotient

Use [Morgan, Lemma 2.8, Definition 3.1, Remark 3.2 and Proposition 3.3](https://api.repository.cam.ac.uk/server/api/core/bitstreams/cd15c83e-4515-41c7-b6bc-daf3c3b6f2c3/content#page=13)
as in the [comparison argument](../inertia-pairing/README.md).
We use the local equality and comparison formula from §§2–3 only.
Here are the required choices.

* A prime p in the set gives a quadratic character trivial on Σ,
  ramified just at p, with Frobenius at p acting on V by a three-cycle.
  Thus the local Kummer spaces agree and Sel₂(Eᵖ/Q) = W.
* For every ordered independent pair x,y in W choose cocycles a,b.
  Their cup via the Weil pairing B is locally trivial by local Tate
  duality and Kummer isotropy, hence globally trivial by injectivity
  of the Brauer local-global map. Choose a continuous binary cochain γ
  with γ(gh) = γ(g)+γ(h)+B(a(g),g b(h)). It may be made unramified
  outside Σ by adding the quadratic character of the product of its
  extra ramified odd primes. At each such prime the two cocycles vanish
  on inertia by good reduction. The restriction of γ to inertia is
  therefore a character, and the unique nonzero binary inertia character
  is the tame one killed by this adjustment. Only finitely many primes
  intervene because the continuous finite-valued data factor through
  finite quotients.
* Take one finite Galois quotient Γ carrying all this data, the action
  on V and the compositum of Q(ζ₈) and Q(√ℓ) for all odd ℓ in Σ.
  By quadratic reciprocity the eligible Frobenius elements X act trivially
  on this latter field and as three-cycles on V. This subset is nonempty
  because a three-cycle acts trivially on any common quotient of exponent
  two. Outside finitely many primes the criterion is exact.
* If σ belongs to X the comparison gives the value
  Pσ(x,y) = P₀(x,y) + γ(σ) + B((σ−1)⁻¹a(σ), b(σ)), where P₀ denotes
  the pairing for E. The inverse exists on V. Each value is a class
  function. For dependent pairs take zero by alternation, using the
  rational origin divisor. Chebotarev realizes every conjugacy class
  in X, so these tables are alternating bilinear forms. Relative means
  equal averages over **elements** of X, with conjugacy classes weighted
  by their sizes.

## 2. One balanced bit at a time

Write H for the kernel of the action of Γ on V. The restrictions of
a and b to H are distinct surjective homomorphisms. In detail, the image
G on V is C₃ or S₃ by irreducibility. Its normal subgroup of order three
has zero invariants on V and zero first cohomology by averaging.
Inflation-restriction gives H¹(G,V) = 0. Thus restriction to H is
injective on the cohomology classes under consideration, and on H
there are no nonzero coboundaries. The nonzero images are G-stable by
the cocycle law, so irreducibility makes each all of V.

There is h in H with a(h), b(h) distinct and nonzero. Start at g where
the values differ. If one is zero, interchange the maps if necessary so
b(g) = 0. Choose k with b(k) different from both zero and a(g).
Either k works, or a(k) equals zero or b(k). In either remaining case
gk works. The two distinct nonzero vectors of the binary plane pair to
one under B.

**Square step.** Put c = h². This kills every cocycle value on H
and acts trivially on the multiquadratic congruence field. On H the
cochain identity gives

    γ(c) = γ(h) + γ(h) + B(a(h), b(h)) = 1.

Therefore left multiplication by c permutes X, preserves the action on
V and both cocycle values, and adds one to γ(σ). It flips Pσ(x,y).
The choice of c depends on the observed pair and can change other entries.

## 3. Counting

For a fixed alternating form P the sum over y of (−1)^P(x,y) is q
if x is radical and zero otherwise by translation. Sum over x and σ.
Every independent pair contributes zero after summing over σ by the
square step. Exactly 3q−2 ordered dependent pairs remain, consisting
of the q choices with x zero and two choices of y per nonzero x. Thus

    q ∑_{σ∈X} |rad Pσ| = (3q−2) |X|.

This also handles q = 1. The rank consequences use Mordell–Weil and the
Kummer exact sequence, with no finiteness assumption on Sha.

## 4. Evidence and limits

All names below have prefix EllipticRank.Mean in [Mean.lean](Mean.lean).

| Declarations | Checked consequence |
| --- | --- |
| oneZero, separate | Distinct surjections on H admit an element with distinct nonzero values under the displayed group hypotheses. |
| squareChange | Cochain identity on H evaluated on a square. |
| cancel, rowSum, moment | Exact integer counting identity assuming a sign-flipping permutation for each independent pair. |
| evenBound, oddBound, tailBound | Numerical inequalities from the moment and the indicated minimum costs. |

[controls.c](controls.c) takes W = F₄² as a four-dimensional binary
space. For each F₄-linear functional pull back the binary plane pairing.
Their binary span has just 16 of 64 alternating forms. Every independent
pair is balanced, and every one of the 64 translates has mean 46/16.
Dropping the second coordinate leaves 114 unbalanced pairs and every
translate fails the mean check. This tests finite algebra only.

[models.gp](models.gp) starts with the 34-twist of y² = x³−3x+1,
a cyclic cubic case. It checks all eligible primes below 1000 for
Σ = {∞,2,3,17}. PARI gives ranks 0,2,0 at 409,457,769 with Selmer
dimension two throughout. The radical sizes inferred from the pairing
ranks are 1,4,1. Their finite mean is 2, whereas the proposed limiting
mean is 5/2. Three observations cannot establish a limit. See
[PARI's ellrank documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank).

Replay the [audit](verification.log) with the cached mathlib revision
pinned in [verify.sh](verify.sh).

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -

**Remaining gap.** This argument bounds a mean in a prime family depending
on the original E. The original curve can have an exceptional pairing.
The tail bound permits exceptional twists of arbitrarily high rank as E
varies. Curves with rational two-torsion also lack the required three-cycle.
Uniform boundedness over Q remains open.
