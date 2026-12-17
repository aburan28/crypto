# Polynomial complexity of two elliptic curve operations

For the five encodings tested, **keeping the affine slope as a variable gives the lowest maximum equation degree** on the finite chart. The tradeoff is one more variable and one more equation. For doubling with no separate slope variable, the triangular affine form has the lowest maximum degree. These comparisons apply to polynomial presentations. They say nothing about the degree reached by an elimination algorithm. [pcc:unverified]

## Exact comparison on P-256

Each entry in the operation columns gives maximum total degree / sum of equation supports. The domain assumes input points on the curve. Every row includes an inverse witness for the denominator. Each monomial counts once per equation after collecting terms modulo the prime. [pcc:unverified]

| Presentation | Doubling | Addition | Variables, double / add | Equations |
|---|---:|---:|---:|---:|
| Homogeneous output | 6 / 15 | 4 / 31 | 5 / 7 | 3 |
| Jacobian output | 6 / 15 | 4 / 27 | 5 / 7 | 3 |
| Affine triangular | 4 / 13 | 3 / 19 | 5 / 7 | 3 |
| Affine slope inlined | 6 / 13 | 4 / 15 | 5 / 7 | 3 |
| Affine slope retained | 2 / 12 | 2 / 15 | 6 / 8 | 4 |

Adding the input curve equations changes the last row to **3 / 16** and **3 / 23** respectively. For addition this ties the triangular form on degree, with fewer terms and one more variable. For secp256k1 the zero linear coefficient changes the tradeoff further. The triangular doubling graph has nine terms on the chart, compared with eleven for the retained slope. [pcc:unverified]

The [full CSV](graphs.csv) has 100 rows. A single common equation means the guard alone. Two for doubling or three for addition include input curve membership. Maximum term count refers to the largest individual support. Ordinary total degree assigns weight one to every variable, including inverse and output coordinates. The rows are deterministic and are not statistical replicates.

## What was held fixed

Input points are (x,y) and optionally (r,s). The output is always (u,v). For doubling use N = 3x² + a, D = 2y, L = 2x. For addition use N = s−y, D = r−x, L = x+r. Include wD−1 = 0 throughout. This excludes vertical secants, equal abscissas for the addition chart and zero doubling denominators. Infinity needs a different chart.

Put A = N²−LD², B = N(xD²−A)−yD³, U = uD²−A, V = vD³−B and T = (v+y)D−N(x−u). The following lists give the other polynomials set to zero.

- Homogeneous coordinates (AD,B,D³) give DU and V.
- Jacobian coordinates (A,B,D) give U and V.
- Affine triangular uses U and T.
- Inlining uses u+L−(wN)² and v+y−wN(x−u).
- Retaining m uses mD−N, u+L−m² and v+y−m(x−u).

The guard fixes w and makes D invertible. The identity V = D²T−NU gives the same unique output in the first three forms. The last two are literal substitutions of m = N/D into the group law. The first two rows use affine input lifts of scale one, with projective outputs read back into the same affine chart. Cancelling D in the homogeneous row gives the Jacobian row exactly. Thus the raw difference in support for addition is removable. This is not an invariant ranking of coordinate systems. The symbolic expansion uses the displayed generators without reduction by input membership. [pcc:unverified]

## Checks and reproduction

The sparse GMP implementation constructs the equations in the actual prime fields. OpenSSL supplies a separate point reference for all 40,960 input cases across the two operations and five curves. The program checks every presentation on each case. For the first case of each curve and operation it perturbs each output separately and requires rejection. The zero-denominator guard has a separate negative control. See [the protocol](PROTOCOL.md) for inputs and the added inline control. [pcc:unverified]

With G++ 14.2, GMP 6.3 and OpenSSL 3.5.7 development files installed, run here

    g++ -std=c++20 -O2 -Wall -Wextra -Werror check.cpp -lgmpxx -lgmp -lcrypto -o /tmp/graph-check
    /tmp/graph-check > /tmp/graphs.csv && cmp graphs.csv /tmp/graphs.csv

The [MIT group law notes](https://math.mit.edu/classes/18.783/2025/LectureNotes2.pdf), [EFD coordinate conventions](https://www.hyperelliptic.org/EFD/g1p/auto-shortw.html) and [NIST SP 800-186](https://doi.org/10.6028/NIST.SP.800-186) give the mathematical background. The companion [chain study](https://github.com/isogeny-labs/crypto/pull/7916) tests what persists after normalization.
