# Taking sections toward exactly one coefficient

Use the [grouped positive powers](WINDOWS.md) with g_x=(q−x)⁻¹ in F_p^*, weights c_x in K and target n=p−1. These are the terms away from infinity. Infinity contributes zero at every positive power. For this note define the constant term by summing only the finite terms too. This convention matters. Supplying that constant term is already equivalent to supplying the sought positive high power, since g_x^(p−1)=1. When the full grid is available the coefficient can be computed directly, without a recurrence. The purpose here is to price proposed **intermediate representations**.

## Exact effect of taking a stride

For any integer d≥1 let a=n mod d and j=floor(n/d). In the subsequence at a+di, collect all x with the same λ=g_x^d. Its generating function is

    Σ_λ [ λ^(−j) Σ_{g_x^d=λ} c_x ] / (1−λ T).

This follows from g_x^a=λ^(−j). Even if a is zero, the argument applies to the positive tail when using the full grid's actual zeroth power. A different constant coefficient adds a polynomial and cannot cancel a pole. This calculation permits taking a stride directly, with no obligation to materialize earlier powers.

Every nonzero grouped sum gives a distinct simple pole. Thus its count is the minimal recurrence order for the infinite positive tail, also forced by twice that many consecutive terms by Vandermonde on the Hankel matrix. For count weights every occupied group survives **for all d** on the [size event](COSTS.md), since the entire masked layer has strictly fewer than p words. With m occupied initial abscissas the denominator degree is at least

    m / gcd(d,p−1).

Here we use cyclicity of F_p^*, and g_x are distinct. All shifts along the target path are accounted for. With the two balanced address digits the same scale Ω(r/(b¹⁸ gcd(d,p−1))) holds for gcd(d,p−1)≤r^(1/2−δ) for any fixed δ>0. To see this, merge the abscissa buckets of the [square sum bound](WINDOWS.md) by the fibers of size at most D=gcd(d,p−1). Their squared sizes now sum to ≤2D r b¹⁴. Groups larger than D b¹⁸ hold ≤2r/b⁴ words. Every other group has sums below p in each digit since D b¹⁸ r^(1/2+o(1))<p. Remove the infinity bucket before the merges and the possible single zero address. Thus Ω(r/(D b¹⁸)) groups survive. Arbitrary signed weights may cancel inside a fiber. [The tests](sections37.py) include that case explicitly.

For binary sections d=2^i over a prime p≡3 modulo 4, D≤2 at **every** stage. More generally bound D by the two-part of p−1. Taking p-powers as a Frobenius step leaves each base g_x fixed. Frobenius also acts on the weights if applied to the whole scalar, an involution over K. It does not reduce the number of distinct g_x. In contrast d=p−1 collapses every finite base to one. Producing that one weight requires the very sum being requested. A representation may also bypass all positive-power recurrences, as [the alternative detector](PROJECTIVE.md) illustrates.

## Costed constructive comparison

Given actual grouped atoms, build the generating numerator and denominator by a balanced tree adding fractions. Each leaf is c_x/(1−g_x T). Keep the total finite weight separate if starting at the first positive power, when the leaf numerator is c_x g_x and the requested index is reduced by one. For a proper fraction P/Q with Q(0)=1, multiply both by Q(−T). Keep the even denominator coefficients and just the parity of the numerator matching the index. Halve the index and repeat. This is the [Bostan–Mori algorithm](https://arxiv.org/abs/2008.08822), since the new denominator is even before subsampling. It includes cancellations whether or not the produced fractions are reduced.

Using [fast multiplication](../g34/PRODUCT.md) the tree and O(b) rounds cost m poly(b) work and bits. The sections test uses schoolbook arithmetic. Initial atoms are not supplied. Enumerating the words, subtracting their sums, forming the reciprocal and sorting by abscissa cost W_ℓ poly(b) per request with W_ℓ=N^ℓ. Sorting can be replaced by an indexed table of O(p) cells, charged in full. An alternative using only power samples first needs to produce them. Given twice the support bound in scalar samples, ordinary Gaussian elimination on the Hankel equations costs cubic work and quadratic storage in that bound, with a checked recurrence sufficient for the infinite sum by Vandermonde. These implementations lose to direct point matching. The lower bounds charge **explicit reduced denominators or linear states**. They do not price an arithmetic program for a single coefficient with no such state.
