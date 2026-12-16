# Toy exact implementation of Sections 3–4

End-to-end exact (unaccelerated) toy implementation of the search logic in
Sections 3–4 of the elliptic-net DLP paper, over small prime fields including
characteristics 2 and 3.

## Files

- `toy_net.py`
  - `FastNet`: exact rank-1/rank-2 elliptic net `W(v)`, regularized `X_v`,
    and quotient `C_{b,v}` (odd `b`).  Confluent determinants from the
    upstream `check_net.factory` are used only for small base vectors
    (`||v||_1 <= 4`); larger indices are evaluated by the paper's Ward-identity
    halving recursion (search.tex after (4.11)) with memoization.
  - `build_chain(M, B, g)`: base-`Y` (`Y=B^g`) chain `0=A_0<...<A_t=M`
    with odd differences, splitting even digits as `(c-1)+1`.
  - `WeightOracle`: `Omega(v)` from (3.9), including the zero-safe formula
    `C_{b,v} = b X_v^{(b^2-1)/2}` when `W_v=0`.
  - Sphere enumeration/queries (`sphere_vectors`, `sphere_sum`,
    `query_sphere`, `extract_witness`) implementing the recursive slicing
    witness extraction of Section 4.2.
  - `check_isolation`: exhaustive check of Lemma 4.1 (balanced expansion is
    the unique shortest representation, gap at least two).

- `toy_search.py`
  - `Curve`: smooth generalized Weierstrass group law over `F_p`, valid in
    characteristics 2 and 3; exact point counting by enumeration (toy
    substitute for Schoof).
  - `paper_parameters(n)`: exact integer choices (4.1).
  - `recover_order_rank1`: Section 4.2 #Order.  Tests positive multiples up
    to `8aB` directly; otherwise runs all rank-1 sphere queries
    `1 <= k0 < a`, `4a <= A <= 8aB+1`, `0 <= J <= J_*`, extracts witnesses
    from every nonzero sphere sum, and takes the least positive witness.
  - `search_log_rank2`: Section 4.2 #Logarithm.  Handles `Q=O, ±P` first;
    otherwise uses rank-2 bases `[P,Q]`, centers `C=A B^{k0}` for
    `0 <= A <= ceil(r/B^{k0})`, and extracts/verifies witnesses modulo `r`.
  - `solve_power_block`: Section 4.1 Pohlig–Hellman digit recovery in a
    prime-power block, including order finding, `[ell^b]Q=O` check, digits
    `c_j`, and rejection on missing digits/failed verification.
  - `solve_odd_block`, `solve_end_to_end`: prime-power block projection
    `[N_E/N_j]P, [N_E/N_j]Q`, solver selection (`ell=2` or `ell=p`:
    digit recovery; otherwise odd sphere solver), complete order computation
    across every block even after a log failure, and CRT assembly.

- `test_sections34.py`: test script (standard library only; imports the
  upstream `check_net.py` via relative path).  Writes captured output to
  `transcript.txt`.

## Running

```bash
cd extension/toy
python3 test_sections34.py    # ~0.6–1.1 s, 1293 checks
```

Assertions are required (do not pass `-O`).

## What is verified (see `transcript.txt`)

1. **Exact net / weight identities**
   - `FastNet.W`/`C` match the upstream confluent determinant on 150 random
     rank-1/rank-2 vectors over `F_2`, `F_3`, `F_13`, `F_17`, `F_47`.
   - Identity `W_{bv} = W_v C_{b,v}` for odd `b=1,3,5,9`, and agreement with
     upstream `C(m,v)` at `m=3,5`, including zeros of `W_v`.
   - Paper Example 3.3 reproduced exactly: `F_13`, `y^2=x^3+x+1`,
     `P=(4,2)`, endpoints `[0,1,4,9]`, `Omega(0,1,8,9) = [10,0,0,4]`.
   - Support `Omega(v) != 0 <=> R_v=O` verified over 3 periods for rank-1
     cases `F_2` order 3, `F_3` order 7, `F_13` order 9, and rank-2
     `F_47` order 49 with `Q=2P`.
   - Proposition 3.2 telescoping identity checked numerically at five
     indices.

2. **Sphere isolation**
   - Exhaustive balanced-digit isolation checks for `(B,a,k) =
     (3,2,1),(3,3,2),(5,3,2),(5,4,2),(7,3,2)` (111 balanced values).
   - Coverage of all log residues for `r=49` and `r=59` (`B=3, k0=1`);
     center interval width `2 < r`.
   - Nearest order center for `r=49` (`A=16, C=48`) has represented values
     `[47,48,49]`, exactly one multiple of 49.

3. **Rank-1 order recovery**
   - Characteristics 2 and 3: `F_2` curve order 3 (`y^2+y=x^3`) and `F_3`
     curve order 7 (`y^2=x^3+2x+1`) recover their orders via the explicit
     direct small-order branch of Section 4.2 (orders are below `8aB`).
   - Odd order prime to `p`, sphere branch: `F_47` curves of order 49
     (`y^2=x^3+x+8`, `P=(0,14)`) and 59 (`y^2=x^3+x+4`, `P=(0,2)`)
     with toy parameters `a=2, B=3, g=1` where `8aB=48` is just below the
     order.  Both recover `r` through rank-1 sphere sums.

4. **Rank-2 log search**
   - `F_47` order 49: `Q=[k]P` for `k=2,5,17,25,46`, plus special targets
     `k=0,1,48`; all recovered and verified.
   - Multi-digit (`k0=2, J=2`) sphere query extracts digits `(-1,1)` for
     `i=2`; recursive `sphere_sum` matches direct sphere enumeration on
     five test spheres.
   - `F_47` order 59: `Q=[10]P` recovered as `log=10`.

5. **No-solution / failure cases**
   - Non-member `F_17` (`y^2=x^3+x+5`, `P=(3,1)` order 3, `Q=(5,4)`
     order 5, `M=15`): `Omega((i,-1))=0` over the entire tested range,
     all sphere sums zero (`omega_nonzero=0`), and end-to-end returns
     `ok=False` with no log while still reporting the correct order `3`
     and solving both projected blocks.
   - End-to-end F17 member `Q=[2]P` succeeds with `log=2`.
   - Noncyclic `F_7` (`y^2=x^3-x`, order 8): independent 2-torsion
     `P=(1,0), Q=(6,0)` has `[2]Q=O` but no digit (`mode=missing digit`);
     end-to-end returns no solution and order 2.
   - Non-member sub-block `F_47` order 49: `P` order 7, `Q` order 49
     returns no solution and order 7.

6. **Pohlig–Hellman digit recovery and full end-to-end CRT**
   - `ell=2` with two digits: `F_2` order-4 curve (`p=2` merged 2-block)
     and `F_7` order-4 point; all `k` give correct digits.
   - `ell=p`: `F_3` order-3 block and `F_5` order-5 block; all digits.
   - Mixed blocks: `F_3` order 6 (2-block + 3-block) recovers all `k=0..5`.
   - 29 end-to-end cases across `F_2,F_3,F_5,F_7,F_17,F_47` pass; exact
     paper parameters `n=6` (`a=3,B=5`) also pass (direct branch).

## Toy substitutions and honest limitations

- Not implemented by design: theta/Gaussian-sum acceleration, polynomial-time
  net precomputation/change-of-variable columns, Schoof point counting.
  Spheres and all terms are enumerated exactly as requested; `N_E` is
  obtained by point enumeration.
- For `ell = p > 3` the paper computes digits via Semaev's logarithmic
  differential.  The toy finds the digit by direct comparison of the `ell`
  candidates (exact for small `p`; tested for `p=5`).  For `ell=2,3` direct
  comparison is explicitly allowed by the paper.
- The paper's exact parameter formula for tiny inputs gives a direct limit
  `8aB` larger than small group orders (e.g. `n=6` gives `8aB=120>49`), so
  tiny curves legitimately stay in the direct-enumeration branch.  The
  sphere branches are exercised with toy parameters `a=2,B=3,g=1`, which
  satisfy the structural conditions `B` odd, `J_* = a(B-1)^2/4`, and
  `8aB < r < 8aB^a`; the exact paper parameter path is also tested.
- Characteristic 2/3 examples have orders 3, 4, 6, 7, so rank-1 order
  recovery there uses the paper's direct positive-multiple branch; the
  rank-1 net and gate support (not order sphering) are tested directly in
  characteristics 2 and 3.

## Edge cases / observations

- **Order witness range:** for `r=49` with the literal stated loop
  `8 <= A <= 49` and centers `C=3A`, nonzero sphere sums also occur at
  `2r=98` (center 99) and `3r=147` (center 147), not only at `r`.  This
  does not contradict correctness of "least positive witness" (the minimum
  is still 49), but a literal reading of "this entire family of spheres
  lies in `(0,2r)`, only `r` can contribute" is false for the full A range;
  it appears to refer to the nearest-center family.
- **Log witnesses outside `[0,r)`:** for `r=49, Q=[2]P`, centers through
  `A=17` produce a witness at `i=51 = 2 + 49`; reduction modulo `r` and
  final verification give the correct `log=2` (as the paper prescribes).
- **Isolation gap `None`:** in the `B=3` isolation checks no alternative
  representation exists within the searched cap `J_*`, so no finite gap is
  observed there; for `B=5,7` the observed minimum gap is 2, matching
  Lemma 4.1.
- **Block failure ordering:** end-to-end code computes the order in every
  prime-power block before returning no solution, matching the paper's
  requirement to continue order recovery even when a log is already absent.
