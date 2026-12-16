# P-256 doubling with and without normalization

In a chain of k doublings that begins and ends in affine coordinates, the Jacobian formula below costs less under a simple additive cost model exactly when

    k (I − M − 3S) > I + 3M + S.

M, S and I are the weights of one general multiplication, squaring and inversion. The result follows by subtracting the two totals. A single normalized Jacobian doubling costs more under any positive weights in this model. There is no break-even chain length if I ≤ M + 3S. [pcc:unverified]

| Stage | M | S | I |
|---|---:|---:|---:|
| Direct affine doubling | 2 | 2 | 1 |
| General Jacobian doubling | 3 | 5 | 0 |
| Final normalization | 3 | 1 | 1 |
| k affine doubles | 2k | 2k | k |
| k general Jacobian doubles, one normalization | 3k+3 | 5k+1 | 1 |

The table prices the executed formulas, excluding additions, constant multiples, memory, exceptional branches and any special first step at Z = 1. Initial embedding uses (x,y,1). Computing r = 1/Z, r², r³ and multiplying X and Y by r² and r³ accounts for the last conversion. These are arithmetic counts, with no timing, optimality or discrete-log complexity claim.

## Algebraic check for all finite P-256 points

For λ = 3(x²−1)/(2y), the affine answer is u = λ²−2x and v = λ(x−u)−y. P-256 has odd prime order so a finite rational input cannot have y = 0. Embed (x,y) as (X,Y,Z) = (xz²,yz³,z) for any nonzero z. In EFD dbl-2001-b,

    δ = Z², γ = Y², β = Xγ, α = 3(X−δ)(X+δ)
    W = (Y+Z)² − γ − δ = 2yz⁴
    U = α² − 8β
    V = α(4β−U) − 8γ².

Then α/W = λ, 4β/W² = x and 8γ²/W³ = y. Substitution gives U/W² = u and V/W³ = v. Infinity has no affine representative. Its Jacobian representative (1,1,0) doubles to (1,1,0) and bypasses normalization. [pcc:unverified]

## Deterministic regression checks

The native test uses OpenSSL's named prime256v1 group. It checks p and a, then builds G through 65536G by successive additions. For each point it compares direct affine doubling with OpenSSL EC_POINT_dbl and compares every normalized Jacobian result against the same reference. The eight scales are 1, 2, 3, 7, 2⁶⁴, 2¹²⁸+1, p−2 and p−1. Input scaling is test setup. The implementation checks the intermediate denominator and each stage's operation counts. It tests infinity separately in both OpenSSL and Jacobian coordinates.

All 65,536 affine checks, 524,288 scaled checks and the identity checks passed with G++ 14.2, GMP 6.3.0 and OpenSSL 3.5.7. The scales share a point and the points form a fixed prefix. No random streams, confidence intervals or independent sample interpretation apply. OpenSSL supplies a separate library implementation and could share the underlying formula. The algebra above covers the remaining inputs. [pcc:unverified]

Run with GMP and OpenSSL development headers installed.

    g++ -std=c++20 -O2 -Wall -Wextra -Werror check.cpp -lgmpxx -lgmp -lcrypto -o /tmp/check-coordinates
    /tmp/check-coordinates

## What the result can establish

The two representations have different per-step costs for the same group operation. Efficiently converting coordinates leaves an algorithm free to use either representation. Counts alone do not reduce the number of group operations required to solve a discrete logarithm. The generic lower bound applies to random group encodings, so it does not rule out every method that uses explicit coordinates.

- [NIST SP 800-186 §3.2.1.3](https://doi.org/10.6028/NIST.SP.800-186) specifies the curve.
- [Explicit-Formulas Database, dbl-2001-b](https://www.hyperelliptic.org/EFD/g1p/auto-shortw-jacobian-3.html#doubling-dbl-2001-b) provides the Jacobian formula.
- [MIT 18.783, Theorem 9.7](https://math.mit.edu/classes/18.783/2025/LectureNotes9.pdf) states the generic model and bound.
