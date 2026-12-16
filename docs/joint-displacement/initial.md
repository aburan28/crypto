# Fixed-mass slices after #8303

Fix omitted mass r and continue the pair 24,35 with share b.
Append the scalar equation k'(b)=0 to the forced equations
for x,p,B. At r=0 the new column in those original equations
vanishes and the new diagonal is twice the positive quadratic
coefficient of k. The extra equation thus selects a limiting
share without introducing a singular derivative at zero.

For displacement d, apply stationarity along this surface to get

    D dB = λ dd + k(b) dr.

At fixed r, positive d_λ gives a unique budget minimum at
λ=0. The two roots of B=M+a coalesce exactly at the omission
maximum. In between, the forced tables pass with slack at
the larger budget and fill the entire displacement interval.
For competitors of equal omitted mass the lost pair mass
equals the singleton mass, simplifying the comparison of #8303.

Write B₀(r)=B(0,r), d₀(r)=d(0,r). The useful expansion at
the coalescence is in √(M+a−B₀(r)), with coefficient
√(2D(0,r)d_λ(0,r)). This avoids an error obtained by taking
the square root of a truncated approximation to the budget gap.
First test the derivative in the share direction and the
inverse bound for the enlarged two-parameter family.
