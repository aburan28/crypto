# Goal engine search, round 2 (2026-11-30): no proposal reaches the engine

Goal (pinned 2026-11-30): decompose each target point faster than generic k-SUM by a factor of r^(1/5). Round 1 is `../leads/d_engine/RESULTS.md`. Three Sonnet proposers covered angles round 1 did not; every number `[pcc:unverified]`, development checks on a shared host.

| proposal | angle | best fully charged exponent | gain | toy falsifier |
|---|---|---|---|---|
| Q1 `Q1-endomorphism.md` | j = 0 / 1728 automorphism orbits, GLV maps | 2/3 at m = 4 (unchanged) | constant: about 3x at j = 0, and an endomorphism-free multiplier base gets the same 3.2x, so the gap to matched rho shrinks only 1.20x | 385/385 solves to p = 2^20; plain/orbit cost ratio flat at 3.0 to 3.6 |
| Q2 `Q2-covers.md` | covers, Jacobian embeddings, isogenous products over F_p | 4/3 (genus-2 gluing), 1 with large primes | negative: the complementary factor has at least about p^(g-1) points by Hasse-Weil | 0 nontrivial Jacobian collisions in 12/12 cells for the 2+2 split; 3+3 collisions track the extra factor (slope about 1.1) |
| Q3 `Q3-integer-structure.md` | small-height integer models, CRT sieving, lattices | no better than enumeration | none: the lift is exact only for three-point relations | pair-sum heights match random (KS 0.006 against a 0.0096 null); no model-specific residue bias |

Decision: no proposal claims a gain over generic k-SUM by any power of r, so there is nothing for the refuters to refute; each proposal's own ledger and toy check concede the point (round 1 needed the refuters because its proposals asserted untested steps). Distance to the 2/5 target is unchanged at 4/15 above it (measured slope 2/3). Every angle tried so far, across both rounds, fails for the same reason: the per-residual cost stays linear in the pair spectrum unless a membership test exists that does not read it, and only F_p coordinate structure could supply one.

Untried next steps named by the proposers: Q1's additive-hash test on the j = 0 orbit labels (about 1 CPU-minute) and a Rust ladder of the orbit arm against the multiplier control; Q3's tests at m = 5 and a second-seed recheck of one unexplained statistic that also appeared in the random control; Q2's p up to 2^20 ladder to confirm the 3+3 slope.
