# Recovering the direction with linear storage

Use the [reduced equations and expansion records](LIFT.md). A nonzero projected vector has nonzero first coordinate. In the signed case it annihilates T and both targets are nonzero. In the positive case it annihilates both T and the all-ones vector, and any two targets are distinct. Normalize its first coordinate to one.

Form a sparse matrix C with one **column** per reduced equation. Keep all common point entries and only the first tag coordinate. A certificate is exactly a solution of

    Cw = d,       d = (0,…,0,1)ᵀ.

Recover every other tag coordinate by the original records. Write n for the number of retained coordinates, v for the number of equations and J for the number of stored nonzeros. All three are at most N poly(b) under the caps. The matrix can be rectangular, rank deficient, or even empty. The verification step alone decides whether a returned vector can be used.

Here is a scalar recurrence method in the tradition of [Wiedemann](https://ieeexplore.ieee.org/abstract/document/1057137). We include the argument for this particular rectangular system because a rank assumption or an unpriced dense operation would change the cost comparison. [The finite implementation](sparse32.py) uses ascending polynomial coefficients.

## Restricting to the image

Choose diagonal matrices D on the v columns and E on the n rows with independent uniform nonzero entries. Apply the operator

    B = C D Cᵀ E

by successive sparse products. For analysis alone factor C=LR with L having j independent columns and R having j independent rows, j=rank C. On im C the matrix of B in basis L is (R D Rᵀ)(Lᵀ E L). Each determinant expands by Cauchy–Binet as a sum of distinct squarefree monomials of degree j with squared minor coefficients, at least one nonzero. Each fails with probability at most j/(r−1) by polynomial root counting. On their joint success B restricts to an isomorphism of im C. This works even when the original image has a nonzero intersection with its orthogonal complement.

Suppose d is nonzero and consistent. Write s≤j for the dimension of its Krylov span and take its shortest monic relation

    B^s d + q₁ B^(s−1) d + … + q_s d = 0.

Here q_s≠0 by invertibility on the image. For independent uniform u in F_r^n compute a_i=uᵀ B^i d for 0≤i<2n. The s by s Hankel determinant with entries a_{i+j}, starting at index zero, is a nonzero polynomial in u of degree at most s. Indeed u can be chosen to give zeros on the first s−1 independent Krylov vectors and one on the last, giving ones on the antidiagonal and zeros above it. The extra failure probability is at most s/r.

## Recovering the recurrence without knowing s

Let S=Σ_{i<2n} a_i t^i and Q=1+q₁t+…+q_s t^s. The infinite series obeys the exact identity with numerator P of degree <s, so QS=P modulo t^(2n). The numerator is nonzero and P,Q are coprime. Canceling any nonconstant factor would give a shorter scalar recurrence from the start, contradicting the nonsingular Hankel matrix.

Run extended polynomial Euclid on t^(2n),S to the first remainder g of degree <n. Write g=a t^(2n)+e S. The multiplier e has degree ≤n. For the initial S it is one, and at each further step the multiplier degree equals 2n minus the preceding remainder degree, by adding the quotient degree to the previous multiplier degree. Thus g Q=P e modulo t^(2n) holds literally by degrees. A zero g is impossible here since P and e are nonzero. Write e=hQ and g=hP. Then a=h(P−QS)/t^(2n), so h divides both a and e. Euclidean updates are unimodular, so h is a nonzero scalar. Normalize e by its constant term to recover Q.

By Horner evaluation form

    y = −(B^(s−1) + q₁ B^(s−2) + … + q_{s−1} I)d / q_s,
    w = D Cᵀ E y.

For s=1 the polynomial in parentheses is I. Then Cw=By=d. Check Cw=d directly. Reject any failed reconstruction, forbidden division or failed check. For d=0 one can return zero immediately. For an inconsistent system no pass can verify. There is no need to certify inconsistency. On a consistent system failure per independent try is at most 2j/(r−1)+s/r≤3n/(r−1), uniformly **after** selecting the matrix. In our parameter range n/r=o(1). A constant number of tries suffices before restarting a trial.

## Cost

Generating the sequence and evaluating the inverse polynomial take O(n) operator applications at O(J+v+n) field operations and vector probes each. Plain Euclidean division and cofactor updates take O(n²) operations since quotient degrees telescope and there are O(n) divisions. Store the sparse matrix and its expansion records, a constant number of vectors and O(n) scalars for polynomial work. The field-word bounds are

    work and probes    O(n(J+v+n)),
    storage            O(J+v+n) plus the expansion records.

These count repeated reads. Sparse products also admit sequential implementations by sorting copies by index and summing runs, at polynomial-in-b overhead. Polynomial shifts, dots and updates can use sequential scans per coefficient. There is no dense product or stored Krylov basis. The output may use nearly every reduced equation.
