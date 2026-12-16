# Beyond the fourth moment in #8233

Prune both sides of a positive rectangle until each row and column
has mass at least η²/8 on the remaining opposite side. Total lost
mass is ≤ηM/4 by the original size bounds. Write A,B for survivors.

For W=1_A * 1_{A^-1} * 1_A, its Fourier mean is at most
√(|A| Energy(A)) by Cauchy. Applying (7) on the core gives

  η² Energy(A) ≪ |A|³ |B|/p + L^406 M √Energy(A).

Thus Energy(A) ≪ η^(-4)(M⁴/p + L^812 M²), and likewise B.
At M=p^(2/3) the first term alone can account for (4).
The immediate question is whether the sixth trace moment can
exclude a large singular value at a positive fraction (up to
L losses) of shifts. Expand the trace into cyclic triples of
row correlations and separate repeated rows before estimating.
