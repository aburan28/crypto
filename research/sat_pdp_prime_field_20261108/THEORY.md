# Why partial choices are uninformative: the barriers, stated

This note collects the structural reasons behind the experiments in `README.md`. It states
what any decomposition method would have to have in order to be subexponential over a
prime field. The propositions are elementary; the literature results cited in §5 and §6
are described qualitatively, and the original papers should be consulted for exact
hypotheses.

## 1. The question

Let $E/\mathbb{F}_p$ have prime order $N$, let $\mathcal F \subset E(\mathbb{F}_p)$ be a factor
base of size $F$, and let $D_j \subset E(\mathbb{F}_p)$ be the set of points that are sums of
$j$ elements of $\pm\mathcal F$. A decomposition search chooses points one at a time. After
choosing $P_1, \dots, P_k$ the residual target $R' = R - \sum P_i$ is known exactly, so the
only open question is whether $R' \in D_{m-k}$. A partial choice is *informative* when some
function $f$, much cheaper than deciding $R' \in D_{m-k}$, predicts that membership better
than its density. Without such an $f$, the search can do no better than enumeration or
meet-in-the-middle: $F^{m-1}$ or $F^{m/2}$ work per target, which is exponential in
$\log p$ whenever $F$ is.

## 2. Homomorphisms: the only exact lever, and prime order removes it

**Proposition 1.** Let $\varphi : E(\mathbb{F}_p) \to H$ be a group homomorphism.
- Then $\varphi(\sum P_i) = \sum \varphi(P_i)$, so after a partial choice the value
  $\varphi(R')$ is an exact necessary condition on the rest. Partial choices whose residual
  value is not reachable are pruned, by up to $|\varphi(E)|$.
- If $N$ is prime, $\varphi$ is either trivial or injective.

*Proof.* The kernel is a subgroup of a group of prime order, so it is either trivial or
everything. ∎

An injective $\varphi$ into a group where discrete logarithms are easy is exactly a DLP
reduction: MOV/Frey–Rück for small embedding degree, Smart/Semaev/Satoh–Araki for
anomalous curves. Excluding those, an exact homomorphic lever exists only on curves with a
cofactor $h$. There it prunes by at most $h$ (Pohlig–Hellman), and it says nothing about
the prime-order part.

## 3. Generic methods

In the generic group model, any algorithm that computes discrete logarithms in a group of
prime order $N$ needs $\Omega(\sqrt N)$ group operations (Nechaev; Shoup). A decomposition
procedure that uses only group operations and equality tests is generic. So index calculus
can beat $\sqrt N$ only by using the *representation*, the coordinates of points, and the
information that makes partial choices informative must come from the coordinates.

**Proposition 2 (structured factor bases).** Suppose the discrete-logarithm relations
inside $\mathcal F$ are known: $\mathcal F \subseteq \{\sum_i c_i g_i : 0 \le c_i < L_i\}$ for
known points $g_1, \dots, g_d$, as for orbit, progression or lattice factor bases built by
the attacker. Then:
- deciding $R \in D_m$ is deciding $R \in m\mathcal F$, which is contained in a
  generalised progression of size about $m^d \prod L_i$;
- that is a small-coefficient multi-dimensional DLP, generically $\Theta(\sqrt{|m\mathcal F|})$;
- a random target decomposes only if $|m\mathcal F| \gtrsim N$, so each relation costs about
  $\sqrt N$.

Known structure moves the problem to a generic one. The automorphism-orbit and GLV-orbit
factor bases (`automorphism.py`) give constant factors, consistent with this.

## 4. Unstructured factor bases: the information lives in discrete-log coordinates

For an unstructured $\mathcal F$, $D_2 = (\mathcal F \pm \mathcal F)$ is a sumset. Write
$\kappa = \log_G$. In the coordinate $\kappa(R) \in \mathbb{Z}/N$, the indicator of $D_2$ is
correlated with the characters $k \mapsto e(tk/N)$, with coefficients governed by
$|\widehat{1_{\mathcal F}}(t)|^2$. So the set has group structure, but the structure is only
visible through $\kappa$, and evaluating $\kappa$ is the problem itself.

Measured (`fourier.py`, `fourier_null.py`): the group-character peaks of $D_2$ on 18-bit
curves equal those of the sumset of a random factor base of the same size ($z = -0.7$,
$-0.1$). The additive and multiplicative character spectra of $\mathbb{F}_p$, evaluated on
$x(R)$, are flat. That is the cheap coordinate, and it carries no detectable information.

## 5. Why cheap coordinates look random: equidistribution

For the interval factor base $\mathcal F = \{P : x(P) < 2^\ell\}$, the correlation of $D_j$ with
a character $\chi$ of $\mathbb{F}_p$ (additive or multiplicative) evaluated at $x(R)$ is a
bilinear character sum over pairs of curve points from short intervals,
$\sum_{P, Q \in \mathcal F} \chi(x(P \pm Q))$.

Bounds for sums of this type, and the equidistribution of $x(P + Q)$ for $P, Q$ from large
enough sets, are known (Shparlinski; Kohel and Shparlinski; and related work on exponential
sums along elliptic-curve points and elliptic-curve pseudorandom generators). They imply
that no character of $\mathbb{F}_p$ separates $D_j$ from a random set of the same density
by more than a power saving, which matches the flat spectra measured. The statistical
battery (`informative*.py`, 200 tests) and the learners on bits (`learn.py`) extend the
same negative to non-character function classes. That part is empirical, at 18 bits.

## 6. The dimension obstruction: why Weil descent has no prime-field analogue

Over $\mathbb{F}_{q^n}$, Weil descent chooses $\mathcal F = \{P : x(P) \in V\}$ for an
$\mathbb{F}_q$-subspace $V$ of dimension $n'$. In the Weil restriction
$\mathrm{Res}_{\mathbb{F}_{q^n}/\mathbb{F}_q} \mathbb{A}^1 \cong \mathbb{A}^n$, $V$ is a
*positive-dimensional subvariety*. Writing $x_i \in V$ in coordinates turns
$S_{m+1}(x_1, \dots, x_m, x_R) = 0$ into a polynomial system over $\mathbb{F}_q$ in $m n'$
variables. Partial choices are then algebraically informative: fixing some coordinates
specialises the system, and Gröbner-basis degrees govern the cost. This is where the
subexponential heuristics for binary and extension fields come from.

Over a prime field, $n = 1$. The only subvarieties of $\mathbb{A}^1_{\mathbb{F}_p}$ are finite
sets and the whole line, so a factor base of size $p^{1/m}$ is zero-dimensional. It carries
no coordinates to specialise, and the system has one variable per point with a degree that
grows with $|\mathcal F|$.

Petit, Kosters and Messeng give the factor base a "virtual dimension" by cutting it out with
a tower of low-degree maps ($x^{2^n} = 1$ as $n$ squarings). We measured that route under
msolve's F4 (`pkm.py`, `pkm2.py`). The solving degree stays small, but the matrices and the
time grow exponentially, because the $|\mathcal F|$ roots of the tower reappear as standard
monomials. The speedup over exhaustive decomposition falls from $10^{-3}$ to
$2 \times 10^{-6}$ as $p$ grows from 6 to 20 bits ($m = 2$).

## 6b. The lift obstruction: why $\mathbb{F}_p^*$ has an index calculus and $E(\mathbb{F}_p)$ has none

Index calculus in $\mathbb{F}_p^*$ does not use any structure of the finite group. It uses a
*lift*: the reduction map $\mathbb{Z} \to \mathbb{Z}/p$ is a ring homomorphism from a ring with
unique factorisation, so a residue that lifts to a $B$-smooth integer is a product of the
lifts of the small primes, and that product relation survives reduction. The factor base
(small primes) is cheap to test on the lift, and the lift's multiplicative structure is
*not* a discrete-log relation in $\mathbb{F}_p^*$: it is extra information that the group
alone does not carry. Condition 2 of §7 is met by $\mathbb{Z}$, and condition 3 by the fact
that smoothness is an integer property, invisible modulo $p$.

The elliptic analogue would be a lift $\tilde E / K$ to a number field with a reduction map
$\tilde E(K) \to E(\mathbb{F}_p)$ whose image is large and whose source has a structured,
cheaply searchable group: a Mordell–Weil group of rank $r$ with generators of small height,
so that the "smooth" points are the reductions of the points of height at most $H$, about
$H^{r/2}$ of them. For the image to cover a constant fraction of $E(\mathbb{F}_p)$ one needs
$H^{r/2} \gtrsim p$, while every known curve over a number field of small degree has rank
$r$ bounded by a small constant and generators of height growing with the conductor; the
heights of the points one would need are exponential in $\log p$. This is the obstruction
behind the failure of the xedni calculus (Jacobson, Koblitz, Silverman, Stein, Teske) and
of every height-based factor base. §6 is the function-field version of the same statement:
over $\mathbb{F}_{q^n}$ the Weil restriction supplies a lift with positive dimension; over
$\mathbb{F}_p$ nothing does.

## 7. What a subexponential prime-field decomposition would need

Putting §2 to §6 together, a method beating these barriers needs a family of sets
$A \subset E(\mathbb{F}_p)$ such that:
1. membership in $A$ is cheap from the coordinates;
2. $A$ has additive structure in the group (small doubling, or large Fourier coefficients),
   beyond what a random set of its size has;
3. that structure is not a known discrete-log relation (otherwise §3 makes it generic), and
4. it is not removed by the equidistribution of low-complexity coordinate conditions (§5).

Conditions 1 and 4 pull against 2. Every low-complexity condition on $x$ or $y$ that we
could test gives a set whose sums are equidistributed. No construction meeting all four is
known; finding one is the open problem behind "subexponential ECDLP over prime fields". The
experiments in this directory are consistent with none existing among the natural
candidates:
- intervals, subgroups and towers of $\mathbb{F}_p^*$;
- torsion-invariant models;
- isogeny images;
- $p$-adic lifts;
- lattice small-root sets;
- low-degree Boolean functions of the bits.
