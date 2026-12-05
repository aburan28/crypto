# Novelty requirement: where a new algorithm has to enter

The 2026 result (Akshima et al.; Liu–Zhang–Ren) is not an answer to this goal: it is
prior art, and it is conditional on the ETH-refuting Boolean tensor contraction
bound. A novel algorithm must do one of two things:

  (A) solve the decomposition problem without the contraction theorem, or [pcc:unverified]
  (B) prove a strictly better contraction theorem for these networks.

This note records the exact frontier, so that new work is aimed at the open door
and not at closed ones.

## 1. Why classical index calculus stops at rho

Factor base size L, m summands, density one means L^m = n. The only known way to
find a decomposition is to enumerate m-1 summands and test the last:

    cost >= L^(m-1) = n^((m-1)/m).

For m = 2 this is n^(1/2) (meet in the middle), i.e. exactly Pollard rho's [pcc:unverified]
exponent. For m >= 3 it is worse. So classical index calculus over a prime field
can at best *match* rho, never beat it:

    m = 2:  n^0.500
    m = 3:  n^0.667   (the programme's measured alpha = 0.716 lives here)
    m -> oo: n^1

The 2026 algorithm breaks this by replacing enumeration with a Boolean tensor [pcc:unverified]
contraction, at cost 2^{O(log n/m + m s/sqrt(log s))}, which for s = O(b) and
m = (log s)^{1/4} is 2^{O(b/(log b)^{1/4})} — below n^(1/2) for b > 2^16.

## 2. The five structures that would make the m-sum tractable, and their status

A non-enumerative decomposition needs a structure that turns "sum of m factor-base
elements equals R" into something other than a search.

1. **Small subgroups.** E(F_p) has prime order r; the only subgroups are trivial. [pcc:unverified]
   No Pohlig–Hellman, no subgroup sieve, no Wagner-style k-list (which needs a
   chain of quotient groups; Z_r has none). CLOSED (structural).
2. **Subfields / Weil descent.** F_p has no proper subfield. Extension-field
   index calculus (Gaudry, Diem) does not descend. CLOSED.
3. **Smoothness.** F_p elements have no factorisation notion, and neither do
   points. The hashed factor base replaces smoothness by a random predicate;
   that is exactly what makes decomposition a random m-sum. CLOSED.
4. **A metric on the group.** Lattice sieving needs a metric compatible with the
   group law. E(F_p) is cyclic of prime order; the only metric is on x ∈ F_p,
   which the group law does not respect. CLOSED for sieving.
5. **A small circuit / low-degree constraint system.** This is the one that
   works: point addition is verified by an O(1)-gate arithmetic circuit over
   F_p, hence a Boolean tensor network with s = O(b) edges and degree
   O(b^{3/4}). It is the only non-generic handle known over a prime field, and it
   is the 2026 paper's route.

## 3. The open door, stated precisely

Either:

  (A) an algorithm for the random m-sum over a prime-order group that runs in [pcc:unverified]
      2^{o(b)} without a contraction theorem, or
  (B) a contraction algorithm for the specific decomposition network (a chain of
      EC additions with hash predicates) that beats 2^{O(s/sqrt(log s))}.

Note what does NOT work, so it is not re-proposed:

- Algebraic factor bases do not help. A multiplicative subgroup H ⊂ F_p^* of [pcc:unverified]
  size L gives a degree-L membership polynomial; eliminating through it costs
  poly(L^2) (the resultant degree squares), and the solution count is still
  L^m/n. The search stays n^((m-1)/m). The subgroup is only a relabelling of the
  factor base.
- Coppersmith/lattice extraction is blocked at B by the pivot theorem: every
  non-zero vector of the shift lattice has a coordinate >= p^t once
  X^{nδ} >= p, so no Howgrave–Graham witness exists at B for any multiplicity
  (proved and measured in ../.delphi/tasks/pdp-lattice-20261203/proof).
- Building the full sumset table is n work, and sampling targets needs n per hit;
  the density trade-off always returns n.
- FFT/convolution over Z_r costs r log r = 2^{O(b)}, worse than rho.

## 4. What is being attempted next

1. **Chunked contraction of the EC-addition network.** Measure the primal-graph [pcc:unverified]
   treewidth of a bit-level addition-with-witness circuit as a function of b.
   If width = O(b) (expected: multiplication is the obstruction), record the
   barrier; if width = o(b), pursue a tree-decomposition contraction.
2. **Hash-pruned branch and bound.** The membership predicates are random and
   only fire on complete x-coordinates; test whether partial-sum hashing can
   prune the m-sum tree below n^((m-1)/m) at fixed density (expected: no, the
   hash is independent of the bits).
3. **Sparse-algebraic bases.** Factor bases defined by sparse polynomials of
   high degree (x^L - 1, trinomials): estimate the sparse-resultant degree and
   test whether elimination beats enumeration (analysis says no; verify on a
   small instance).

A candidate that survives (1)-(3) with a 2^{o(b)} bound would be the novel
algorithm. None is claimed yet.

## 5. Results of the three attacks (all negative)

1. **Chunked / tree-decomposition contraction** (`treewidth.sage`). The bit-level
   constraint graph of a schoolbook multiplier has min-fill width
   w = 7,9,11,14,15,17,19,22,24,26 for b = 3..12, i.e. w ~ 2.17 b. Variable
   elimination is 2^{Omega(b)}; the network is not low-treewidth.
2. **Hash-pruned branch and bound.** For a partial sum S the only completion
   test is R - S in F_m, which is the last-term membership probe: O(1) per
   pair, i.e. the enumeration itself. The hash is independent of the low bits
   of S, so no partial assignment is rejected early. No sub-enumeration oracle.
3. **Sparse-algebraic factor bases** (`sparse_base.sage`). With F = {x : x^L=1},
   eliminating x2 and x3 by resultants gives degrees 4L after one step and
   16L^2 after two (measured L=2..6: 16,36,64,100,144). Root-finding costs
   ~256 L^2 against the L^2 enumeration: strictly dominated, not a door to
   2^{o(b)}.
