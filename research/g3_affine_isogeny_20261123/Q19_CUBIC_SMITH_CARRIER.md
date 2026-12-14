# q=19 cubic-carrier Smith codomain certificate (2026-12-12)

Standing: every computational result in this note is `[pcc:unverified]` (one Codex
session, no independent replay, no PCC claim filed).  This is a toy-size fixture, not a
cryptographic-size instance or evidence for an infinite family.

## Result

The cubic-extension carrier over `F_19` and its Smith kernel 2 give the following
descended canonical plane quartic `[pcc:unverified]`:

```text
X^4 + 14 X^3 Y + 13 X^3 Z + 7 X^2 Y^2 + 4 X^2 Y Z + 9 X^2 Z^2
    + 7 X Y^3 + 16 X Y^2 Z + 17 X Y Z^2 + 16 X Z^3
    + 13 Y^4 + 4 Y^3 Z + 6 Y^2 Z^2 + 16 Y Z^3 + 12 Z^4 = 0.
```

The native checker proves `[pcc:unverified]` that the three partial derivatives generate the unit ideal on
each standard affine chart.  Euler's identity applies because the degree 4 is nonzero in
`F_19`; consequently the projective quartic is geometrically smooth.  It then counts
points exactly:

```text
#Q(F_19) = 20,  #Q(F_(19^2)) = 362,  #Q(F_(19^3)) = 6848.
```

Newton identities and the genus-three functional equation give

```text
L_Q(T) = 1 - 4 T^3 + 19^3 T^6,
#Jac(Q)(F_19) = L_Q(1) = 6856 = 8 * 857.
```

The carrier pull-push retraction is multiplication by 4, and the Smith isogeny has
2-power kernel.  Thus the order-857 subgroup survives both maps: `gcd(857,4) =
gcd(857,8) = 1`.  Since `857 > 19^2`, this finite fixture clears the plane-quartic
subgroup-size gate described by Smith.  It does not establish prevalence, an asymptotic
family, a practical crossover, or a new index-calculus algorithm.

## Provenance and prior-art boundary

The source carrier is the standard odd-characteristic cubic GHS specialization: its
genus-three Jacobian is isogenous to the Weil restriction of an elliptic curve over
`F_(19^3)`, with a power-of-two kernel.  The `(3,3,1,1)` Weierstrass orbit pattern has
three rational tractable kernels by Smith's classification.  The chosen kernel passed
Smith's two square-class gates and had no vanishing even theta null after the
`(2,2,2)`-isogeny.

The displayed equation was reconstructed with the established pipeline in this study:
theta-null duplication, a Frobenius-stable Aronhold system, Riemann's quartic, and matrix
Hilbert 90 descent.  The general affine-kernel quartic reconstruction and Frobenius
descent already live in [`fpquartic.py`](fpquartic.py) and are prior work of this lab.
This fixture applies that route to the cubic carrier; it makes no priority claim for the
general reconstruction method.  The native checker independently verifies `[pcc:unverified]` the final
base-field equation and does not rerun the theta reconstruction.

Sources:

- Gaudry--Hess--Smart, *Constructive and Destructive Facets of Weil Descent on Elliptic
  Curves*, [DOI 10.1007/s00145-001-0011-x](https://doi.org/10.1007/s00145-001-0011-x).
- Benjamin Smith, *Isogenies and the Discrete Logarithm Problem in Jacobians of Genus 3
  Hyperelliptic Curves*, [arXiv:0806.2995](https://arxiv.org/abs/0806.2995).
- Ohashi--Onuki--Kudo--Yoshizumi--Nuida, the theta-null `(2,2,2)`-isogeny algorithm and
  genus-three theta-null classification,
  [DOI 10.1007/s40993-025-00657-3](https://doi.org/10.1007/s40993-025-00657-3).
- The frozen affine-isogeny validation and its scope:
  [`PROTOCOL.md`](PROTOCOL.md), [`RESULTS.md`](RESULTS.md), and
  [`LITERATURE.md`](LITERATURE.md).

## Native replay

The checker is dependency-free Rust.  Its finite-field implementation uses `x^2+1` and
`x^3+x^2+1` for the degree-two and degree-three extensions.  For each `x`, it counts
roots of the resulting quartic in `Y` by taking a gcd with `Y^(19^d)-Y`; it does not use
the asserted counts as inputs.

```bash
cd research/g3_affine_isogeny_20261123/q19_carrier_native
cargo test --release
cargo run --release | diff -u expected.txt -
```

The expected transcript is frozen in [`q19_carrier_native/expected.txt`](q19_carrier_native/expected.txt).

## Visual report

The transport and certificate are summarized in the editable
[`carrier-flow.svg`](reports/q19-cubic-smith-carrier-20261212/carrier-flow.svg).
The source-linked two-page report is available as
[`report.typ`](reports/q19-cubic-smith-carrier-20261212/report.typ) and the inspected
[`report.pdf`](reports/q19-cubic-smith-carrier-20261212/report.pdf).  No canonical
scoreboard, performance graph, or benchmark entry changes: this is an unverified toy
structural fixture, not a timing comparison or ECDLP result.
