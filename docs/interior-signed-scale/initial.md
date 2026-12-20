# Keep the signed scale term in a row dual

Normalize the two layers to h and l. On each horizontal label
write A and B for the heavy and light sums of square-root terms
as in #8455. Give each raw layer equation a nonnegative price,
and write A' and B' for the same sums with the price of each
row inserted. For cross labels let V be the unpriced root sum
and Vh,Vl its variants priced at the two endpoints.

The weighted row output at scale U is exactly affine. Its slope is

    Σ_horizontal (B−A)(A'+B') + Σ_cross V(Vh−Vl).

This follows from the horizontal root (1−U)A+UB and cross
normalization weights U for heavy and 1−U for light.
In particular with constant prices per layer the cross term
collapses to a difference of prices times the full cross score.
For unit prices the entire slope is the difference of squared
light and heavy root norms. The next test is to bound this slope
jointly with the zero-scale intercept on each chart, keeping the
same prices across vertices and both scale endpoints.
