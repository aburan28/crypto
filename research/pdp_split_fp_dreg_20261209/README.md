# Prime-field split-PDP solving degree and first fall degree (2026-12-09)

**Status:** measurement in progress; everything here is `[pcc:unverified]`
(producer-run, no independent replay, no signed claim). Branch
`research/split-dreg-measure-20261209`, draft PR #7483.

**Question.** Does cutting the point-decomposition system into blocks joined by
auxiliary abscissae (*point splitting*) lower the F4 solving degree, or the
degree of regularity, against the unsplit `S_{m+1}` over a prime field? And is
the first fall degree the right invariant there?

**Instrument.** `src/cryptanalysis/pdp_split_fp.rs` (systems, slicing, gates)
and `src/cryptanalysis/ffd_fp.rs` (Macaulay rank profile against the
semi-regular Hilbert prediction, with a polytope-matched null). Both reuse the
repository's own `F4Report` fields; nothing is recomputed. Protocol:
[`PROTOCOL.md`](PROTOCOL.md).

## 1. Solving degree, `m = 3`

`p = 1009`, `a = 3`, `b = 5`, five seeds, identical `m − 1` linear slices per
instance, grevlex, `max_degree` raised to 20 to rule out censoring.

| plan | `solving_degree_max` | `solving_degree` | widest matrix | `field_ops` | truncated | projected `x`-sets |
|---|---:|---:|---:|---:|:--:|:--:|
| `[3]` unsplit `S_4` | **12** | 12 | 245 cols | 791 | no | identical, 5/5 |
| `[2,1]` split `S_3`-chain | **6** | 5 | 46 cols | 864 | no | identical, 5/5 |

Every solution of both arms lifted to `E(F_p)` and re-added to the target. The
split arm halves the solving degree and narrows the widest matrix 5.3×, at
about 9 % more `F_p` multiplications. **This is a degree and matrix-width
result, not a cost result.**

## 2. Solving degree, `m = 4`

Same curve, one instance, per-plan bounds so the reported degrees are not the
cap.

| plan | bound | vars | input degree | `solving_degree_max` | widest matrix | `field_ops` | solutions verified | truncated | extraction capped |
|---|---:|---:|---:|---:|---:|---:|---:|:--:|:--:|
| `[4]` unsplit `S_5` | 14 | 4 | 32 | — | — | — | — | **yes** | yes |
| `[3,1]` | 20 | 5 | 12 | 14 | 2179 | 183 321 | 3 | no | no |
| `[2,2]` | 20 | 5 | 12 | 14 | 208 | 8 862 | 3 | no | yes |
| `[2,1,1]` | 20 | 6 | 4 | **7** | 101 | 37 840 | 0 | no | yes |

- The unsplit `m = 4` arm is **not measurable at toy size** with this
  instrument: the sectioned `S_5` has total degree 32, so F4 forms no pair
  below that bound. Its row is reported as truncated, not as a degree.
- Among the split plans the finest split `[2,1,1]` has the **lowest** solving
  degree (7) and the **highest** operation count (37 840 against 8 862 for
  `[2,2]` at degree 14). The plan that minimises the degree is not the plan
  that minimises the work.
- Two arms report `extraction_capped`: the lexicographic solution extraction
  hit its branch cap, so their solution sets are not complete and their gate
  verdicts are not conclusive.

## 3. First fall degree

Macaulay rank profile of the leading forms against
`∏(1 − z^{d_i})/(1 − z)^n` truncated to its positive part, to degree 10, with a
polytope-matched null in every case.

| arm | sliced | unsliced | null |
|---|---|---|---|
| `[3]` unsplit | no fall, `hf = pred` throughout | no fall, `hf = pred` throughout | no fall |
| `[2,1]` split | no fall (`hf ≥ pred` from degree 6) | no fall, `hf = pred` exactly through degree 10 | no fall |

**No first fall occurs for either arm, and the null agrees.** Both systems
behave semi-regularly at these degrees, so the first fall degree does not
separate the arms here and is not reached as a `d_reg` proxy. This is
consistent with the repository's own position that the fall-degree machinery
does not port to `F_p` (`research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md`
§3.2–3.3) and that the first-fall heuristic is obstructed on summation systems
(`docs/ecdlp-hardness-corpus/WEAKNESSES.md`).

## 3a. Membership arm: the actual prime-field PDP system

The sliced systems above are nearly triangular, so they are the wrong object
for a `d_reg`-versus-first-fall question. This arm replaces the linear slices
with a factor-base membership polynomial `∏(x − a)` of degree `|FB|` on every
summand unknown, leaving the split chain's auxiliaries free over `F_p`. That is
the system whose degree the corpus bounds by `deg F = |FB|`.

`p = 1009`, `|FB| = 8`, target `x_R = fb[0]`, `max_degree = 16`:

| plan | vars | eqs | input degree | `solving_degree_max` | widest matrix | `field_ops` | solutions verified | truncated |
|---|---:|---:|---:|---:|---:|---:|---:|:--:|
| `[3]` unsplit | 3 | 4 | 12 | **16** | 504 cols | 7 764 319 | 22 | no |
| `[2,1]` split | 4 | 5 | 8 | **12** | 1 172 cols | 27 918 922 | 29 | no |

- Splitting again lowers the solving degree (16 → 12) and raises the input
  degree advantage (12 → 8), and both arms verify every solution they return.
- The split arm costs **3.6× more `F_p` multiplications** and a 2.3× wider
  matrix. The reason is structural: the auxiliary abscissa is not in the factor
  base, so it ranges over all of `F_p` and only the links constrain it. The
  degree advantage of splitting is paid for in the auxiliary's freedom.
- First fall degree: **none** for either arm to degree 12, and the
  polytope-matched null agrees. For the unsplit arm `hf = pred` exactly at
  every degree; for the split arm `hf ≥ pred` from degree 10 onward
  (`99/98`, `88/84`, `72/61`), that is, above the semi-regular prediction.

So across every configuration measured — sliced, unsliced and membership — the
first fall degree is not reached, and the systems sit at or above the
semi-regular prediction. The goal's criterion (`d_reg` equal to the first fall
degree) is therefore **not satisfied at these sizes**, and the invariant that
actually moves is the F4 solving degree.

## 4. What this does and does not establish

- Establishes, at toy size and with gates: point splitting lowers the F4
  solving degree at `m = 3` (12 → 6) with identical projected solutions, and
  at `m = 4` the finest split reaches 7 where the unsplit arm is out of reach.
- Does **not** establish a cost improvement: `field_ops` rises at `m = 3` and
  the lowest-degree `m = 4` plan is the most expensive of the three splits.
- Does **not** establish that `d_reg` equals the first fall degree for these
  systems; the measurement says the opposite at these degrees.
- The `m = 3` comparison is on the **sliced zero-dimensional** systems. The
  repository's recorded result that the chain's low `d_reg` on the
  *unspecialised positive-dimensional* system is an artefact of its elimination
  ideal being exactly `S_5` (`summation_split/FINDINGS.md`) is about a different
  object and is not contradicted here.
- The affine chain is known to miss solutions whose intermediate abscissa is
  the identity; the guarded/projective formulation is not built yet.

## 5. Next

1. Guarded (projective) chain arm: intermediates as `(U:Z)` with Boolean
   selectors and the `(1:0)` identity chart, so the identity-join solutions are
   not lost and the extraction cap stops biting.
2. Constrain the auxiliaries. The membership arm shows the split chain's cost
   is dominated by the auxiliary abscissa ranging over all of `F_p`; an
   auxiliary membership (or a tower description of it) is the lever that could
   keep the degree advantage without the 3.6x operation penalty.
3. Grow `|FB|`. The corpus bounds the prime-field degree by `deg F = |FB|`, so
   the regime where a first fall could appear is the one where `|FB|` grows;
   at `|FB| = 8` no fall occurs in either arm or in the null.
4. Re-run `m = 4` with an extraction cap large enough to make the gates
   conclusive, and record the operation counts alongside the degrees.

## 6. Reproduce

```sh
cargo test --release --lib pdp_split_fp -- --nocapture --test-threads=1
cargo test --release --lib ffd_fp -- --nocapture --test-threads=1
```

Seeds are SplitMix64 streams, so an instance is reproducible from its seed
alone. `chart.rs` renders the solving-degree panel from a TSV of the table
above.
