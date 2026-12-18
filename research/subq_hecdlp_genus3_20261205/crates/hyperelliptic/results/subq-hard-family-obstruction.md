# Hard-prime-family audit for genus three and four

Status: open infinite-family and explicit-model blockers, 2026-12-04. The
active acceptance target requires an explicit infinite family of curves over
`F_Q` with a prime DLP subgroup

```text
r = Q^(3-o(1))  in genus 3,
r = Q^(4-o(1))  in genus 4.
```

The weaker condition `r>=Q^(2+delta)` only proves that generic Pollard rho is
not already sub-`Q`; it is not a substitute for the active near-full-order
gate.

## A prime-order threefold theorem that stops before curves

There is an unconditional theorem showing that the number-theoretic and
abelian-variety portions are not the main genus-three obstruction on an
explicit infinite prime subsequence.

Let `q=p^2` for a sufficiently large prime
`p congruent to 3, 5, or 6 (mod 7)`.  Dirichlet gives infinitely many such
`p`, and Baker--Harman--Pintz gives a prime

```text
r in [q^3+q^(5/2), q^3+2q^(5/2)].
```

Their prime-gap exponent `0.525` is smaller than `5/6` after writing the
center as `q^3`. The prescribed-order theorem of
van Bommel--Costa--Li--Poonen--Smith, Theorem 1.7 and Remark 1.11, then gives
an ordinary abelian threefold `A/F_q` with `#A(F_q)=r`.

This `A` is simple over `F_q`. If it had a nontrivial isogeny decomposition,
its order would be a product of the orders of two positive-dimensional
factors; for `q>4`, each factor has more than one rational point, contradicting
primality of `r`.

Absolute simplicity does **not** follow merely from the off-center order.  In
fact, printed Proposition 3.4 of Arias-de-Reyna et al. cannot be used for that
step.  It claims that an ordinary simple but non-absolutely-simple threefold
over an odd finite field has

```text
P(T)=T^6+cT^3+q^3,       |c|<=2q^(3/2).
```

That conclusion has the following exact candidate `d=7` counterexample. Let
`zeta=zeta_7`,

```text
tau=zeta+zeta^2+zeta^4-zeta^3-zeta^5-zeta^6=sqrt(-7),
```

`alpha=2+tau` with norm 11, and `pi=alpha*zeta_7`. Its irreducible ordinary
11-Weil polynomial is

```text
T^6+9T^5+53T^4+211T^3+583T^2+1089T+1331.
```

The resultant with `Phi_7(zeta)` is exactly the displayed polynomial, and its
reduction modulo 3 is irreducible. All conjugates of `pi` have absolute value
`sqrt(11)`, while the middle coefficient 211 is coprime to 11; Honda--Tate
therefore gives an ordinary simple threefold. But `pi^7=alpha^7` is quadratic,
so the variety splits geometrically. The trace recurrence for `alpha` gives
`Tr(alpha^7)=8684`, and

```text
disc(T^2-8684T+11^7)=-2,536,828=-7*602^2.
```

The printed proof replaces this quadratic-order discriminant by its squarefree
field discriminant and loses the conductor square.  The displayed polynomial
is therefore a literal `d=7` counterexample.  This correction is relevant even
though the construction below no longer depends on that proposition or on the
recent Novoselov preprint.

The residue restriction on `p` gives an unconditional repair from the
published Howe--Zhu criterion.  Let `d>1` be the least degree for which
`L=Q(pi^d)` is a proper subfield of `K=Q(pi)`.  For an ordinary simple
threefold, `[K:Q]=6`; over the splitting field the geometric factor is an
ordinary elliptic curve cubed, so `[L:Q]=2`.  Howe--Zhu Proposition 3 and
Lemma 5 give two cases.

In the first case the minimal polynomial lies in `Z[T^d]`.  Ordinarity and
degree six force `d=3`, with polynomial

```text
T^6-t_3 T^3+q^3,       |t_3|<=2q^(3/2),
```

so its order is only `O(q^(3/2))` from `q^3+1` and cannot lie in the selected
interval.

In the second case `K=L(zeta_d)`.  Since `[K:L]=3`, one has
`phi(d)=6`, hence `d` lies in `{7,9,14,18}`.  The order-three automorphism in
Howe--Zhu's proof has `sigma(pi)/pi` a primitive `d`-th root with relative norm
one.  Direct cyclotomic norms exclude `d=9,14,18`; only `d=7` survives, and
then `L=Q(sqrt(-7))`.  Quadratic reciprocity gives

```text
(-7/p)=(p/7)=-1
```

for the selected residue classes.  Thus `p` is inert in `L`.  An ordinary
elliptic factor cannot have Frobenius field `L` at such a prime: the unique
prime above `p` is conjugation-stable, forcing both Frobenius conjugates, and
hence the trace, to be divisible by `p`.  This contradicts ordinarity.

Both non-absolute branches are excluded.  Every ordinary simple threefold of
the selected order is therefore absolutely simple on this infinite prime
subsequence.  Howe's odd-dimensional theorem supplies a principally polarized
member of the same isogeny class without changing its order.  Consequently
the prescribed-order route reaches an ordinary absolutely simple prime-order
PPAV threefold for every sufficiently large prime in these residue classes.
The deduction is internally audited theorem work; independent external review
of this synthesis is still pending.

This is still not a curve theorem. Arithmetic Torelli supplies a genus-three
curve over `F_q` whose Jacobian is either that PPAV or its quadratic twist.
If the Weil polynomial is

```text
P(T)=T^6+a1 T^5+a2 T^4+a3 T^3+q a2 T^2+q^2 a1 T+q^3,
```

the two orders are `P(1)` and `P(-1)`. The prescribed-order and principal
polarization theorems do not control the Serre obstruction that chooses
between them. Passing to `F_(q^2)` kills the obstruction but turns
`r~q^3` into only `r~(q^2)^(3/2)`, far below the goal. Characteristic two
does not remove this issue; its obstruction is an Artin--Schreier quadratic
character. Nor does the argument force the curve into the hyperelliptic
locus or construct equations within the sub-`q` cost budget.

There is also a coefficient-level hyperelliptic obstruction. For odd `q`,
write

```text
P(T)=T^6+sT^5+tT^4+uT^3+qtT^2+q^2sT+q^3.
```

Then `P(1)==u (mod 2)`, so a prime order forces `u` odd. Costa et al.'s
proved genus-three obstruction rules out the hyperelliptic locus when `t` is
even and `u` is odd.

There is a candidate parity repair inside the prescribed-order construction.
In Construction 8.4 of van Bommel--Costa--Li--Poonen--Smith, specialize to
dimension three and write the polynomial after Steps 1--6 as

```text
G_n(X)=X^3+c1 X^2+c2 X+c3,       G_n(q+1)=m.
```

Put `epsilon=c2 (mod 2)` in `{0,1}`. Of
`k in {epsilon,epsilon+2}`, choose one satisfying

```text
c3-k(q+1) != 0 (mod p).
```

Such a choice exists for `q=p^2` and odd `p`: `q+1==1 (mod p)`, while the
two candidates differ by `2!=0 (mod p)`. Replace the original Step-7
perturbation by

```text
G_*(X)=G_n(X)+k(X-(q+1)).
```

Then `G_*(q+1)=m` exactly, and

```text
P_*(T)=T^3 G_*(T+q/T)
      =T^6+sT^5+tT^4+uT^3+qtT^2+q^2sT+q^3

s=c1,
t=3q+c2+k,
u=2q c1+c3-k(q+1).
```

Because `q` and `k+c2` have parities odd and even, respectively, `t` is odd.
The middle coefficient is nonzero modulo `p`, so the Honda--Tate ordinarity
criterion still holds. Finally `k<=3` changes the normalized linear and
constant coefficients by `O(q^(-1))` and `O(q^(-1/2))`; the compact
distinct-root stability argument in the proof of Lemma 8.3 is unchanged.
Thus the exact prescribed order, Weil roots, integrality, and ordinarity all
survive. The off-center and inert-prime absolute-simplicity arguments are
unchanged because `m` and `p` are unchanged.

This parity-controlled variant is a candidate lemma pending external review.
It removes the known Costa parity obstruction from the constructed isogeny
class, but odd `t` is only necessary: it does not prove that a hyperelliptic
Jacobian exists.

### Why varying the principal polarization is not yet a bridge

Moving among principally polarized members of one `F_q`-isogeny class keeps
the Weil polynomial and hence keeps the prescribed prime order. If one such
member met the genus-three hyperelliptic theta-null divisor, absolute
simplicity would exclude the decomposable component, and
Beauville--Ritzenthaler Proposition 3.1 would make the Serre obstruction
character trivial. A hyperelliptic hit would therefore solve the curve and
sign problems simultaneously without changing the field or the group order.

The coefficient obstruction applies to the whole isogeny class, not just to
one polarization. The parity-controlled candidate above removes it by
constructing `t` odd. No sufficiency theorem is known, however;
Borodin--May state the resulting class-membership problem and only conjecture
that the parity obstruction is asymptotically complete. Their conjecture does
not separately control the thin prescribed-prime-order slice.

Nor is an undirected horizontal search an exponent-level substitute. The
moduli dimensions heuristically put the hyperelliptic locus at density about
`q^(-1)` among principally polarized threefolds. Thus random polarization or
isogeny walks suggest `q^(1+o(1))` theta-null tests before a hit, already at
the forbidden boundary, and Hecke-orbit density alone does not guarantee an
`F_q`-rational intersection with a divisor. This is a heuristic warning, not
an unconditional lower bound. A usable repair would have to construct a
hyperelliptic polarization in the parity-controlled prime-order class in
`q^(1-epsilon+o(1))` total work.

For `q=p^2`, prime total order at least rules out a base change from `F_p` for
large `p`: such a base change has order `P_0(1)P_0(-1)`, with both factors
greater than one. Even a successful hyperelliptic member would still require
an explicit model-level proof of the nonsquare-ratio factor-curve condition.

## Why making both twist orders prime is still open

A natural repair would make both `P(1)` and `P(-1)` prime, so whichever
arithmetic Torelli twist is the Jacobian has a hard prime order. Put
`r=P(1)` and `s=P(-1)`. The coefficient identities are

```text
r+s = 2(q^3+1+(q+1)a2),
r-s = 2((q^2+1)a1+a3).
```

Thus any candidate prime pair must satisfy

```text
r+s == 0 (mod 2(q+1))
```

and the Weil bound on `a3` forces `(r-s)/2` to lie within
`O(q^(3/2))` of the lattice `(q^2+1)Z`. The one-order prescribed-order
theorem controls neither coupled condition. Ordinary short-interval prime
theorems do not impose the growing-modulus congruence; fixing the sum becomes
a Goldbach problem in growing progressions, while fixing coefficients becomes
a uniform two-linear-forms prime-values problem.

The equal-order shortcut is impossible. For large `q`, `P(1)=P(-1)` forces
`a1=a3=0`, and then

```text
P(T)=(T^2+q)(T^4+(a2-q)T^2+q^2).
```

The class is not simple and `P(1)` is divisible by `q+1`. Distinct prime
orders are geometrically compatible, but their unconditional existence is a
new analytic-number-theory input, not a consequence of the cited theorems.
Even that input would still leave explicit curve construction and the
hyperelliptic realization gate.

## Explicit hyperelliptic geometry from the other direction

Tafazolian--Top give fixed explicit CM curves

```text
C_d: y^2=(x+2) phi_d(x)
```

with simple CM Jacobian for `d` an odd prime or a power of two. In the target
genera this gives

```text
g=3, d=7:
y^2=(x+2)(x^7-7x^5+14x^3-7x),

g=4, d=8:
y^2=(x+2)(x^8-8x^6+20x^4-16x^2+2).
```

Reduction at good primes is an unconditional explicit infinite collection of
hyperelliptic curves. Simplicity of the characteristic-zero CM Jacobian does
not make every good reduction geometrically simple; a suitable prime subset
would have to be identified as part of a hard-family theorem. In any case, no
unconditional theorem proves

```text
largest_prime_factor(#J(F_Q)) = Q^(g-o(1))
```

infinitely often. Both displayed families also have rational 2-torsion, so
prime total order is impossible. A refined higher-dimensional Koblitz
conjecture with its fixed cofactor removed would predict a near-full prime
factor, but the relevant local constant and infinitude are conjectural.
Moreover, these reductions are prime-field curves; coupling them to the
quadratic-extension factor-curve algorithm would require a non-descending
twist and a new order analysis.

Merely extending one of these curves from `F_p` to `F_(p^2)` can never meet
the active hard-subgroup gate. If

```text
P(T)=product_j (T-alpha_j),
```

then, for `Q=p^2`,

```text
#J(F_(p^2))=product_j (1-alpha_j^2)=P(1)P(-1).
```

Each factor is at most `(sqrt(p)+1)^(2g)=Q^(g/2+o(1))`, so every prime
divisor is at most `Q^(g/2+o(1))`.

There is a precise geometric near-miss. Let `F in F_p[x]` be one of the
odd-degree CM models, choose a nonsquare `delta in K=F_(p^2)`, and put

```text
F_(delta,t)(X)=delta^(-(2g+1)) F(delta(X-t)).
```

This is a monic model of the nontrivial quadratic `K`-twist. Its roots and
their `p`-Frobenius conjugates are

```text
t+delta^(-1)R,
t^sigma+(delta^sigma)^(-1)R,
```

where `R` is the root set of `F`. A common root forbids one value of the
trace-zero element `t-t^sigma`; at most `(2g+1)^2` values are forbidden.
For `p>(2g+1)^2`, a constant list of candidates therefore produces disjoint
root sets and proves `F_(delta,t)/F_(delta,t)^sigma` nonsquare. If the original
`p`-Frobenius eigenvalues are `alpha_j`, the twisted `K`-eigenvalues are
`-alpha_j^2`, so

```text
#J_twist(K)=product_j (1+alpha_j^2)=P(i)P(-i)=Q^(g+o(1)).
```

For the primitive CM types of the displayed Tafazolian--Top curves, choose
good primes splitting completely in a finite Galois field over which the CM
endomorphisms and reflex data are defined. Chebotarev gives an infinite set,
and the reductions are ordinary. If a power of Frobenius lay in a proper CM
subfield, the support of its ideal would make the primitive CM type a union
of cosets of a nontrivial subgroup. The Howe--Zhu criterion therefore makes
these reductions, and their quadratic twists, absolutely simple. This
CM-support argument is a candidate pending the same external review as the
rest of the hard-family bridge. Proving that the displayed integer has a
prime factor `Q^(g-o(1))` infinitely often is a generalized Koblitz problem,
beyond current unconditional results. This construction closes the explicit
`F_(delta,t)/F_(delta,t)^sigma` nonsquare condition required by the
factor-curve algorithm. It does not prove absence of every `F_p`-form after an
arbitrary projective coordinate change, and it does not close the hard-prime
gate.

The monomial model has two sharper limitations. Let `p!=7` and let
`u^p=-u`. For `y^2=x^7-u`, the seventh-power twist component descends to
`F_p` in every residue class:

- if `7` does not divide `p^2-1`, the seventh-power map on `F_(p^2)^*` is
  bijective;
- if `p==1 (mod 7)`, `F_p^*` surjects onto
  `F_(p^2)^*/F_(p^2)^(7)` because `p+1` is invertible modulo seven; and
- if `p==-1 (mod 7)`, Frobenius acts by inversion on the order-seven
  quotient, while `[u]^p=[-u]=[u]` because `-1=(-1)^7`; hence `[u]^2=1`
  and `[u]=1`.

Only the quadratic component can therefore be non-descending, and its
near-full factor is again the `product(1+alpha_j^2)` Koblitz problem. For
genus four in characteristic `p!=3`,

```text
y^2=x^9-u  ->  E: y^2=z^3-u,       (x,y) |-> (x^3,y),
```

so its Jacobian is isogenous over the field of definition to an elliptic
factor times a threefold. Every prime divisor of its order is at most
`Q^(3+o(1))`; this model is structurally incapable of the required
`Q^(4-o(1))` subgroup.

## Supersingular pairing controls isolate the same prime-factor blocker

Two explicit hyperelliptic families make the gap especially sharp. They are
classical pairing controls, not new attacks.

For genus three, Duursma--Lee's curves

```text
C_d/F_(7^n): y^2=x^7-x+d,    d in {+1,-1},    gcd(n,14)=1
```

have twist orders, up to the quadratic-character labeling,

```text
N_+ = (1+q)^3 + (7/n)*7^((n+1)/2)*(1+q+q^2),
N_- = (1+q)^3 - (7/n)*7^((n+1)/2)*(1+q+q^2),
N_+*N_- = Phi_14(q).
```

Every nonexceptional prime divisor has embedding degree `14`, so the
Frey--Rueck reduction is immediate. A fixed large control is `n=29`, where

```text
q=3219905755813179726837607,
N_-=113*r,
r=295427580543981044508742175251656510425218717654351011099430750210650097.
```

The displayed `r` is a 238-bit prime and `log_q(r)=2.916227...`; this is a
strong fixed instance, not an infinite-family theorem.

For genus four, Haneda--Kawazoe--Takahashi give, when
`p=5 or 13 (mod 16)` and `a` is a nonsquare, a family `y^2=x^9+a*x` with
Frobenius polynomial `T^8+p^4`, order `p^4+1`, and embedding degree eight on
every odd prime factor. At `p=317,a=2`,

```text
p^4+1=2*5049019561
```

and the second factor is prime. Again this is fixed evidence only.

More generally, a simple multiplicity-one supersingular type over a square
field `q=s^2` has an order of cyclotomic shape `Phi_m(s)` with
`phi(m)=2g`. The possible primitive indices are

```text
g=3: m in {7,9,14,18},
g=4: m in {15,16,20,24,30}.
```

Repeated or lower-dimensional Weil factors cap every prime divisor below
`q^(g-o(1))`. The remaining simple cases have constant embedding degree
`m/gcd(m,2)` but require

```text
P^+(Phi_m(s))=s^(2g-o(1))
```

infinitely often. Zsigmondy alone supplies only `q^o(1)`-scale guaranteed
divisors, and known greatest-prime-factor bounds for fixed polynomial values
remain far below `q^(g-o(1))`. Thus the pairing algorithm is classical and
decisive once a large factor is given, while unconditional subgroup coverage
remains exactly the missing number-theory theorem.

## Mixed-branch genus-three lead: force hyperellipticity with `Q(i)` CM

There is a structural way to bypass a theta-null search, but it loses the
wide prescribed-order interval. Weng's result, as summarized and corrected
algorithmically by Balakrishnan--Ionica--Lauter--Vincent, says that a simple
dimension-three PPAV with full CM by a sextic field `K` containing `Q(i)` is
a hyperelliptic Jacobian.

For a square field size `q=p^2`, this condition has an exact Cayley
parametrization away from the supersingular pole `pi=-p`. In the restricted
integral-`t` ansatz, let `F=Q(t)` be a totally real cubic field and put

```text
K=F(i),
pi=p*(1+i*t)/(1-i*t),
alpha=pi+q/pi=2p*(1-t^2)/(1+t^2).
```

Every complex conjugate of `pi` has absolute value `p`. Integrality, the
ordinary local ideal conditions, full CM, and a principal polarization still
have to be imposed. If the minimal polynomial of an integral `t` is

```text
H(T)=T^3+a*T^2+b*T+c,
```

then the denominator norm is the elementary identity

```text
Norm_(F/Q)(1+t^2)=H(i)H(-i)=(c-a)^2+(b-1)^2.
```

If `1+t^2` is a unit, `(1-i*t)^(-1)` is integral, so `pi/p` is an
algebraic-integer unit all of whose conjugates have absolute value one.
Kronecker's theorem makes it a root of unity, returning a supersingular
class.  Put

```text
U=c-a,  V=b-1,  U^2+V^2=p^3,
H(T)=T^3+a*T^2+(1+V)*T+(a+U).
```

The exact cubic for `alpha` is

```text
G_alpha(X)=X^3+A*X^2+B*X+C,
A=2*(3U^2+4Ua+V^2+4V)/p^2,
B=4*(3U^2+8Ua-V^2+4a^2+4)/p,
C=8*(U-V+2a-2)*(U+V+2a+2).
```

The Weil polynomial follows without numerical CM approximations as

```text
P(Y)=Y^6+A*Y^5+(B+3q)*Y^4+(2Aq+C)*Y^3
     +(Bq+3q^2)*Y^2+Aq^2*Y+q^3.
```

The Gaussian solutions split into two arithmetically different branches.
Write `p=u^2+v^2`.

- In the pure branch `U+iV` is associated to `(u+iv)^3`.  The integrality
  congruences force `H(T)=(T-iota)^3 mod p` for one square root `iota` of
  `-1`.  All three local signs agree, so the CM type is induced from `Q(i)`;
  this is the imprimitive, geometrically split `E^3` branch.  The earlier
  description of this choice as primitive was incorrect.
- In the mixed branch, take `U=pu`, `V=pv`.  Integrality reduces to
  `a=-v/u mod p`, and

```text
H(T)=(T-iota)*(T+iota)^2 mod p.
```

  Both local signs occur; since the real cubic field has no proper nontrivial
  subfield, this is the primitive CM-type candidate.  Moreover the middle
  Weil coefficient is `-64 mod p`, so the class is ordinary.

For the mixed branch the exact order is

```text
#A(F_(p^2)) = ((p+1)^2*(4a+u*(p+1)^2)^2
               +(p-1)^2*(v*(p+1)^2+4)^2)/p.
```

It is always divisible by `64`.  With `a=a_0+pk`, the quotient by `64` is a
positive irreducible quadratic in `k`, with negative discriminant

```text
-(((p^2-1)*(v*(p+1)^2+4))/8)^2.
```

Thus it is a Gaussian norm along a one-dimensional line, not a product of
prime-producing progressions.  Fixed-`p` Landau--Bunyakovsky would only
concern values outside the finite Weil-admissible window: the real-root
constraints give only `k=O(sqrt(p))` when `u` has its natural size.  The
actual family gate is a uniform simultaneous problem in the varying Gaussian
prime `p=u^2+v^2` and a short-window quadratic-prime value, together with
varying integral polarization and explicit-model certificates.  Known
large-factor theorems do not give `q^(3-o(1))` here.

There is nevertheless a strong exact finite class.  Take

```text
p=1993,  q=3972049,  u=43,  v=12,
U=85699, V=23916, a=-11124.
```

For this fixed `p`, write `a=834+1993k`.  The real-cubic discriminant allows
exactly `-44 <= k <= 0`, and the modulo-two irreducibility witness selects the
even values.  The quotient polynomial is

```text
r_1993(k)=1981059937*k^2 + 84974292725978*k
          +982027751716250905.
```

Within that necessary window it is prime at
`k=-32,-26,-12,-8,-6`; the polarization certificate below is for `k=-6`
only.  These five finite points are useful controls, not asymptotic evidence.

Then `H=T^3-11124T^2+23917T+74575` has the mixed local pattern, and

```text
G_alpha=T^3+9462T^2+28759516T+27631669416.
```

The resulting irreducible ordinary `q`-Weil polynomial has order

```text
62817150545795377216 = 64 * 981517977278052769,
```

with the second factor prime.  This is an `F_q`-simple Honda--Tate isogeny
class with a near-full prime factor.  For this one class, the full CM and
polarization step can now be completed exactly.  Let `F=Q(t)`.  Its maximal
order has index `1993` over `Z[t]` and squarefree discriminant

```text
disc(F)=121093254713=31*10103*386641.
```

The compositum has `O_K=O_F[i]` and
`disc(K)=-64*disc(F)^2`.  In an integral `O_F` basis the real and imaginary
parts of Frobenius have coordinates

```text
Re(pi)=(-1577,-2,0),  Im(pi)=(-254,4,-2).
```

Thus `pi,conjugate(pi) in O_K`, their product is `q`, and the minimal
polynomial is exactly the Weil polynomial above.

An exact generator `d` of the real different has signs `[-,+,-]`.  Put

```text
I=O_K,  xi=i/(2d).
```

Then `D_K=(2*i*d)`, so `(D_K I conjugate(I))^(-1)=(xi)` and
`conjugate(xi)=-xi`.  In the tensor basis the alternating trace form has
blocks

```text
E_xi = [ 0 -B ]
       [ B  0 ],
B_jk=Tr_(F/Q)(e_j*e_k/d),  det(B)=1.
```

The complete `6 x 6` form is integral and unimodular, and its integral
Frobenius matrix satisfies `M^T E_xi M=q E_xi`.  Rust derives this similitude
from the checked identity `pi*conjugate(pi)=q` and the trace form; the PARI/GP
replay also multiplies the full matrices explicitly.  Hence Deligne's equivalence,
in the polarization-preserving form of Howe--Pila Theorem 8.1, gives a
principal polarization defined over `F_q`; its Rosati involution is complex
conjugation and sends `i` to `-i`.

The primes above `p` have residue degrees `[1,1,2,2]` and Frobenius
valuations `[2,0,2,0]`.  After labeling the degree-one place by the second
real embedding, the canonical CM type has signs `[-,+,-]`, matching the
signs of `d`; consequently every type embedding of `xi` has positive
imaginary part.  This mixed type is primitive.  Absolute simplicity is also
exact: the normal closure is `S_3 x C_2`, its roots of unity are exactly
`mu_4`, and

```text
gcd(P(X),P(-X))=gcd(P(X),P(iX))=gcd(P(X),P(-iX))=1.
```

No quotient of distinct Frobenius conjugates is therefore a root of unity,
so `Q(pi^n)=K` for every `n>0`.

The remaining geometric steps are theorem-level rather than a computed
equation.  Oort--Ueno's dimension-three theorem makes the principally
polarized threefold a geometric Jacobian, and absolute simplicity forces the
curve to be smooth.  The Rosati-unitary order-four action satisfies
`i^2=[-1]`; precise Torelli rules this out for a nonhyperelliptic plane
quartic, so the curve is hyperelliptic.  The hyperelliptic Serre descent
obstruction is then trivial.  Thus this proves the **existence** of a
genus-three hyperelliptic curve over `F_(1993^2)` whose Jacobian has the
certified order `64r`.  It does not construct that curve's equation.

The proof-carrying Rust certificate is independently replayed by the
[exact PARI/GP script](../scripts/verify_mixed_cm_polarization.gp).  It uses a
direct trace form and therefore does not rely on the false arbitrary-duality
choice in the original Bergstrom--Karemaker--Marseglia Proposition 3.27; the
November 2026 correction is part of the audit boundary.

This closes principal polarization, Rosati-compatible `Z[i]`, absolute
simplicity, and existential hyperelliptic realization for **one finite
class**.  It does not close the hard-family gate.  With `a=a_0+pk`, the
prime quotient is still a positive irreducible quadratic, but fixed `p`
allows only finitely many Weil-admissible `k`; infinitude requires the
simultaneous varying-`p` short-window problem above.  No explicit curve model,
infinite prime-cofactor family, exponent improvement, or novelty claim
follows.

For comparison, the general promotion condition that was open before this
finite certificate is a Deligne module ideal `I` and generator `xi` satisfying

```text
(D_K I conjugate(I))^(-1)=(xi),  conjugate(xi)=-xi,
```

together with the CM-type positivity signs.  Howe's abstract PPAV existence
theorem alone still does not preserve the integral Rosati-compatible `Z[i]`
action in a varying family; the explicit trace-form certificate above is what
closes it at `p=1993` only.

## A genus-four Weil-restriction gluing bridge

There is a sharper genus-four realization candidate, but it misses the
sub-`Q` exponent and still has an open prime-order intersection. Let
`k=F_Q` have odd characteristic, let `K=F_(Q^2)`, choose a squarefree
degree-five `R in k[x]`, and choose `a in K-k` away from the roots of `R`.
Put

```text
D/K:          u^2=R(x)(x-a),
D^sigma/K:    v^2=R(x)(x-a^sigma).
```

The two genus-two branch loci share the five roots of `R`. On their normalized
fiber product, put `z=uv/R(x)`, so

```text
z^2=(x-a)(x-a^sigma)=x^2-sx+t,
s=a+a^sigma,       t=a*a^sigma.
```

Writing `z=x+T` gives `x=(t-T^2)/(2T+s)`. For `W=u+v` and
`Delta=s^2-4t`, direct substitution gives

```text
W^2=-Delta*R(x)/(2T+s).
```

Thus, with `Y=W(2T+s)^3`, an explicit descended hyperelliptic genus-four
model over `k` is

```text
Y^2=-Delta*(2T+s)^5*R((t-T^2)/(2T+s)).
```

The right side is generically a squarefree degree-ten polynomial. The common
Weierstrass points define a symplectic isomorphism
`J(D)[2] ~= J(D^sigma)[2]`; its graph is a maximal isotropic subgroup of
length 16. The resulting degree-16 isogeny descends to

```text
Res_(K/k) J(D)  ->  J(X).
```

Consequently `#J(X)(k)=#J(D)(K)`, and for odd prime order the isogeny is
invertible on the entire DLP group. This is the hyperelliptic branch-overlap
case characterized by Bruin--Kulkarni's `(2,2)`-decomposable genus-four
Jacobians.

The prescribed-order theorem does produce ordinary prime-order abelian
surfaces over `K`: its dimension-two prime-power variant has an interval of
width `Theta(|K|^(3/2))`, more than enough for short-interval primes. It does
not force that surface class into the codimension-two locus above, or produce
the required conjugate branch overlap. Sampling the overlap locus directly
is explicit and fixed-degree, but proving prime or near-prime order infinitely
often is again a Koblitz/parity problem; horizontal search from a prescribed
class has heuristic density `Q^(-2)`.

Nor does the transport itself give a sub-`Q` attack. The target becomes a
genus-two Jacobian over the quadratic field `K/k`, whose classical
restriction dimension is four. Nagao--Gaudry double-large-prime work is

```text
Q^(2-2/4+o(1))=Q^(3/2+o(1)),
```

equivalently `|K|^(3/4+o(1))`. Choosing `k` over a still smaller fixed
subfield can invoke the known higher-extension attack, but that is prior art.
This gluing is therefore a hard-family realization lead, not a novel
strict-sub-`Q` algorithm.

These approaches therefore meet at different sides of the same gap:

- prescribed orders give the required prime order but not a same-field curve;
- explicit hyperelliptic curves give the required geometry but not a proved
  near-full prime factor.

## Primary sources

- Baker--Harman--Pintz,
  [*The difference between consecutive primes, II*](https://doi.org/10.1112/plms/83.3.532).
- van Bommel--Costa--Li--Poonen--Smith,
  [*Abelian varieties of prescribed order over finite fields*](https://math.mit.edu/~poonen/papers/allorders.pdf).
- Arias-de-Reyna et al., the printed Proposition 3.4 (used here only to
  identify the counterexample boundary) in
  [*Large Galois images for Jacobian varieties of genus 3 curves*](https://www.impan.pl/shop/en/publication/transaction/download/product/91702#page=13).
- Novoselov,
  [*Ordinary geometrically split abelian varieties over finite fields*](https://arxiv.org/abs/2611.33638),
  as independent corroboration that the omitted `d=7` case is real; the
  repaired theorem above does not depend on this preprint.
- Howe--Zhu,
  [*On the existence of absolutely simple abelian varieties of a given dimension over an arbitrary field*](https://arxiv.org/abs/math/0002205),
  for the absolute-simplicity criterion underlying that classification.
- Howe,
  [*Kernels of Polarizations of Abelian Varieties over Finite Fields*](https://arxiv.org/abs/2001.05111),
  especially Theorem 1.2 for the odd-dimensional principal-polarization
  bridge.
- Beauville--Ritzenthaler,
  [*Jacobians among abelian threefolds: a geometric approach*](https://arxiv.org/abs/1005.3683).
- Tafazolian--Top,
  [*Explicit families of hyperelliptic curves with CM Jacobians*](https://arxiv.org/abs/2511.08422).
- Spreckels,
  [*On the order of CM abelian varieties over finite prime fields*](https://doi.org/10.1016/j.ffa.2017.01.004),
  for conjectural CM Koblitz-density machinery rather than an infinitude
  theorem.
- Costa--Donepudi--Fernando--Karemaker--Springer--West,
  [*Restrictions on Weil Polynomials of Jacobians of Hyperelliptic Curves*](https://doi.org/10.1007/978-3-030-80914-0_7),
  for the coefficient-parity obstruction.
- Borodin--May,
  [*Hyperelliptic Jacobians in Isogeny Classes of Abelian Threefolds Over Finite Fields*](https://arxiv.org/abs/2508.16885),
  for the current genus-three hyperelliptic obstructions and open membership
  boundary.
- Bruin--Kulkarni,
  [*On (2,2)-decomposable genus 4 Jacobians*](https://doi.org/10.4153/S0008414X25101557),
  for the genus-two branch-overlap gluing criterion.
- Balakrishnan--Ionica--Lauter--Vincent,
  [*Constructing genus 3 hyperelliptic Jacobians with CM*](https://doi.org/10.1112/S1461157016000322),
  for Weng's `Q(i)` CM hyperellipticity result and the full-CM construction
  boundary.
- Dina--Ionica--Sijsling,
  [*Isogenous hyperelliptic and non-hyperelliptic Jacobians with maximal complex multiplication*](https://arxiv.org/abs/2104.04919),
  for the polarization-sensitive distinction between the two genus-three
  Jacobian loci inside CM isogeny classes.
- Howe--Pila,
  [*A hyperelliptic smoothness test, II*](https://people.maths.ox.ac.uk/pila/HyperII.pdf),
  especially Theorem 8.1 for the polarization-preserving Deligne equivalence.
- Dwork--Ogus,
  [*Canonical liftings of jacobians*](https://www.numdam.org/item/CM_1986__58_1_111_0.pdf),
  for preservation of endomorphisms and polarizations by the ordinary
  canonical lift.
- Bergstrom--Karemaker--Marseglia,
  [the November 2026 correction to Proposition 3.27](https://doi.org/10.1093/imrn/rnag227),
  for the arbitrary-duality choice that the direct trace-form certificate
  deliberately avoids.
- Duursma--Lee,
  [*Tate pairing implementation for hyperelliptic curves `y^2=x^p-x+d`*](https://doi.org/10.1007/978-3-540-40061-5_7),
  for the genus-three supersingular control.
- Haneda--Kawazoe--Takahashi,
  [*Suitable Curves for Genus-4 HCC over Prime Fields: Point Counting Formulae for Hyperelliptic Curves of type `y^2=x^(2k+1)+a*x`*](https://eprint.iacr.org/2004/151),
  for the genus-four `T^8+p^4` control.

No item above proves the active hard-prime curve family. The corresponding
acceptance gate must remain false.
