# Closures — the last three candidate doors (2026-12-02)

## (a) Bilinear low-width representation of the group law

Any coordinate model of the group law is bidegree (2,2) in the two summands
(Edwards: `x3(1 + d x1x2y1y2) = x1y2 + y1x2`; Weierstrass affine: `x3(dx)^2 =
(dy)^2 - (x1+x2)(dx)^2`). The relation therefore contains, for each summand,
a degree-two derived quantity, and the cross terms multiply two of them — a
product of two b-bit buses. The minimum is two such products (the x-only
identity already attains it), measured at lower bound 18/66 (b=8) and the
collinearity form at 20/69. There is no coordinate form whose relation avoids
b-bit products; the bilinear door is the same floor.

## (b) Covers/correspondences against the looser r^{1/3} budget

The prior campaign's cover negatives (Prym/gluing PRs #3558, #3560, #3561) are
*transfer* negatives: the cover's factor base does not map into the E-factor
base, and the translated-family defect scan found no compatible cover. A
transfer failure is independent of the cost budget: no `T` helps if no relation
exists. The measured cover relation cost was also worse than direct. The looser
`r^{1/3}` budget therefore does not reopen this door.

## (c) Non-algebraic anchors (p-adic / lifting)

The p-adic (Smart) attack requires `#E = p` (trace 1): the formal-group
logarithm is defined on the kernel of reduction `E1(F_p)`, of order `p`; a
point of prime order `r != p` does not lie in `E1`. The xedni/lifting route is
closed by Kiltz–Schoof. No p-adic anchor exists for general prime-order
curves.

All three close to the same obstruction: the b-bit product floor (a), the
transfer barrier (b), and the absence of a cheap absolute anchor (c).
