# The range bound closes the lopsided-separator escape

Date: 2026-12-03. Result: for networks that must **compute** the decomposition
function (not merely recognize a fixed-target witness), `tw >= b/2 - O(1)`;
with a full-coverage factor base the additive constant is absorbed and
`tw >= b/2` asymptotically. The lopsided-separator escape is eliminated.

## 1. The two bounds

Let `N` be a network computing a function `f : D -> Y` for all inputs in `D`
(the decomposition function: factor-base pairs to their sum, or targets to
their decomposition). Let `S` be a separator of size `t` splitting `N` into
`A` and `B`, with the output gate in `B`. Let `iB` be the number of free input
bits assigned to `B`, and let `R = log2 |Image(f)|`.

**Range bound.** `B`'s output depends only on its `iB` free input bits and the
`t` separator bits, so it can take at most `2^{iB+t}` values. Since the image
of `f` must be contained in `B`'s output range,

    iB + t >= R.                                              (range)

**Rank bound.** The separator-rank technique (Appendix H) applied to the graph
of `f`: project the solution matrix onto the `iB` input bits of `B`. Each
column (A-inputs, output, aux) determines the `B`-inputs up to `2^c`
preimages (the group law is injective in each variable up to sign; `c = 1` for
the x-only map, `c = 0` for the full point). Hence the projected matrix has
rank `2^{iB-c}`, and rank `<= 2^t` gives

    t + c >= iB.                                              (rank)

**Two-bound theorem.** From (range) and (rank),

    R <= iB + t <= (t + c) + t = 2t + c,     so    2t + c >= R,

i.e. `t >= (R - c)/2`. The bound depends only on `iB`; it is independent of
`iA` and `iS`. Lean: `Lopsided.output_range_half_slack` (and the exact forms
`output_range_half`, `full_coverage_half`); audit `[propext, Quot.sound]`.

## 2. Why the lopsided escape fails

The escape is a separator with `iS` large (input bits inside `S`) and
`iA, iB < b/2`, so the rank bound `t >= max(iA,iB)` is below `b/2`. But:

- If `iB >= R/2`: the rank bound gives `t >= iB - c >= R/2 - c`.
- If `iB < R/2`: the range bound gives `t >= R - iB > R/2`.

In both cases `t >= R/2 - c`. The `iS` bits are counted in `t` and do not
weaken either bound; the escape would need to make both `iB` small *and* the
image small, which is exactly what "must compute for all inputs" forbids.

## 3. The image size for the decomposition function

The decomposition function's image is the set of targets that have a
decomposition. The prior campaign measured the coverage of the small-x and
structured factor bases:

| factor base | coverage | `R` |
|---|---|---|
| small-x | 24% | `b - 2.06` |
| quadratic-residue x | 39% | `b - 1.36` |
| polynomial-image x | 48.6% | `b - 1.04` |
| multiplicative x-subgroup | 50% | `b - 1` |

So `R = b - O(1)` (the coverage defect is at most a few bits). The theorem
gives `t >= b/2 - O(1)`.

With a **constant-factor larger factor base** (e.g. `B = 4 sqrt(r)` instead of
`sqrt(r)`), the sumset covers the whole group (`R = b + O(1)`); the extra
`O(1)` bits more than absorb the preimage constant `c`. Then
`t >= b/2 - O(1)` becomes `t >= b/2` asymptotically. The constant-factor
increase does not change the index-calculus exponent.

## 4. What this proves and what it does not

**Proves.** For the function model — a network that computes the decomposition
of every input (all factor-base pairs, or all targets) — every separator
satisfies `t >= b/2 - O(1)`. The lopsided-separator escape, which was the
entire gap between the b/4 floor and b/2, is closed by the range bound.

**Does not prove.** The fixed-target **predicate** relation (the network only
checks `S3(x1,x2,R)=0` for one constant `R`) has image `{0,1}`, so `R = O(1)`
and the range bound is trivial. That is the semantically trivial object of
Appendix I: its lower bound is a uniform circuit lower bound, not a statement
about a fixed network. The range bound says nothing there.

**Premises.** (i) The rank bound `t + c >= iB` is the prior separator-rank
technique; the constant `c` is the number of preimages of the output map
(`c = 0` for the full point, `c = 1` for the x-only map). (ii) The coverage
numbers are the prior campaign's measurements; the full-coverage statement
assumes a constant-factor larger factor base. (iii) The model is the
bit-level arithmetic network (each vertex one bit); for word-level vertices
the bound scales by the word width.

## 5. Reproduction

```
lake env lean Lopsided.lean
cat Lopsided.lean audit.lean > /tmp/a.lean && lake env lean /tmp/a.lean
```

Files: `Lopsided.lean` (range/rank arithmetic, audit clean), `LOPSIDED.md`
(the model and the graph counterexamples), this note. Coverage source:
`subsqrt-oracle-campaign-20261130/IDEAS.md` rows 5, 16, 17, 25, 28, 104.
