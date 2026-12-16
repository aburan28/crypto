# Ulmer trace and Frobenius toy replay

The fixture programs use C++17 field and curve arithmetic on small
Legendre curves. Markings use seed 20261208 and the direct control uses
seed 20261209. Run from this directory.

```sh
set -e
build_dir=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -Werror ulmer_trace.cpp -o "$build_dir/ulmer_trace"
sha256sum -c SHA256SUMS
"$build_dir/ulmer_trace" lift > "$build_dir/lift.out"
cmp "$build_dir/lift.out" lift.expected
for mode in active inactive compare; do
  "$build_dir/ulmer_trace" "$mode" < compatible.tsv > "$build_dir/$mode.out"
  cmp "$build_dir/$mode.out" "$mode.expected"
done
"$build_dir/ulmer_trace" weighted < weighted.tsv > "$build_dir/weighted.out"
cmp "$build_dir/weighted.out" weighted.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror triple_pencils.cpp -o "$build_dir/triple_pencils"
"$build_dir/triple_pencils" < pencils.tsv > "$build_dir/pencils.out"
cmp "$build_dir/pencils.out" pencils.expected
"$build_dir/triple_pencils" anchors < pencils.tsv > "$build_dir/anchor_pairs.out"
cmp "$build_dir/anchor_pairs.out" anchor_pairs.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror cross_class_rank.cpp -o "$build_dir/cross_class_rank"
"$build_dir/cross_class_rank" < cross_class.tsv > "$build_dir/cross_class.out"
cmp "$build_dir/cross_class.out" cross_class.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror cofactor_pencil.cpp -o "$build_dir/cofactor_pencil"
"$build_dir/cofactor_pencil" < cofactor_pencil.tsv > "$build_dir/cofactor_pencil.out"
cmp "$build_dir/cofactor_pencil.out" cofactor_pencil.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror pencil_splitting.cpp -o "$build_dir/pencil_splitting"
"$build_dir/pencil_splitting" < pencil_splitting.tsv > "$build_dir/pencil_splitting.out"
cmp "$build_dir/pencil_splitting.out" pencil_splitting.expected
"$build_dir/pencil_splitting" lift-certificates < pencil_splitting.tsv > "$build_dir/lift_certificates.out"
cmp "$build_dir/lift_certificates.out" lift_certificates.expected
"$build_dir/pencil_splitting" overlap-centers < pencil_splitting.tsv > "$build_dir/overlap_centers.out"
cmp "$build_dir/overlap_centers.out" overlap_centers.expected
"$build_dir/cofactor_pencil" overlap-rank < cofactor_pencil.tsv > "$build_dir/overlap_rank.out"
cmp "$build_dir/overlap_rank.out" overlap_rank.expected
"$build_dir/cofactor_pencil" collision-profile < cofactor_pencil.tsv > "$build_dir/collision_profile.out"
cmp "$build_dir/collision_profile.out" collision_profile.expected
"$build_dir/cofactor_pencil" shared-covers < shared_covers.tsv > "$build_dir/shared_covers.out"
cmp "$build_dir/shared_covers.out" shared_covers.expected
"$build_dir/cofactor_pencil" split-schedule < cofactor_pencil.tsv > "$build_dir/split_schedule.out"
cmp "$build_dir/split_schedule.out" split_schedule.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror center_descent.cpp -o "$build_dir/center_descent"
"$build_dir/center_descent" < cofactor_pencil.tsv > "$build_dir/center_descent.out"
cmp "$build_dir/center_descent.out" center_descent.expected
"$build_dir/cofactor_pencil" adaptive-calibration < cofactor_pencil.tsv > "$build_dir/adaptive_calibration.out"
cmp "$build_dir/adaptive_calibration.out" adaptive_calibration.expected
"$build_dir/cofactor_pencil" forced-joins < cofactor_pencil.tsv > "$build_dir/forced_joins.out"
cmp "$build_dir/forced_joins.out" forced_joins.expected
"$build_dir/cofactor_pencil" branch-conditioned < cofactor_pencil.tsv > "$build_dir/branch_conditioned.out"
cmp "$build_dir/branch_conditioned.out" branch_conditioned.expected
"$build_dir/cofactor_pencil" recursive < cofactor_pencil.tsv > "$build_dir/recursive_pencils.out"
cmp "$build_dir/recursive_pencils.out" recursive_pencils.expected
"$build_dir/cofactor_pencil" kummer-lifts < cofactor_pencil.tsv > "$build_dir/kummer_lifts.out"
cmp "$build_dir/kummer_lifts.out" kummer_lifts.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror embedding_panel.cpp -o "$build_dir/embedding_panel"
"$build_dir/embedding_panel" < cofactor_pencil.tsv > "$build_dir/embedding_panel.out"
cmp "$build_dir/embedding_panel.out" embedding_panel.tsv
"$build_dir/cofactor_pencil" embedding-recursive < embedding_panel.tsv > "$build_dir/embedding_recursive.out"
cmp "$build_dir/embedding_recursive.out" embedding_recursive.expected
"$build_dir/cofactor_pencil" embedding-rank-null < embedding_panel.tsv > "$build_dir/embedding_rank_null.out"
cmp "$build_dir/embedding_rank_null.out" embedding_rank_null.expected
"$build_dir/cofactor_pencil" embedding-rank-witnesses < embedding_panel.tsv > "$build_dir/embedding_rank_witnesses.out"
cmp "$build_dir/embedding_rank_witnesses.out" embedding_rank_witnesses.expected
"$build_dir/cofactor_pencil" recentered-audit < cofactor_pencil.tsv > "$build_dir/recentered_audit.out"
cmp "$build_dir/recentered_audit.out" recentered_audit.expected
"$build_dir/cofactor_pencil" embedding-recentered-audit < embedding_panel.tsv > "$build_dir/embedding_recentered_audit.out"
cmp "$build_dir/embedding_recentered_audit.out" embedding_recentered_audit.expected
"$build_dir/cofactor_pencil" bank-closure < cofactor_pencil.tsv > "$build_dir/bank_closure.out"
cmp "$build_dir/bank_closure.out" bank_closure.expected
"$build_dir/cofactor_pencil" embedding-bank-closure < embedding_panel.tsv > "$build_dir/embedding_bank_closure.out"
cmp "$build_dir/embedding_bank_closure.out" embedding_bank_closure.expected
"$build_dir/cofactor_pencil" bank-growth < cofactor_pencil.tsv > "$build_dir/bank_growth.out"
cmp "$build_dir/bank_growth.out" bank_growth.expected
"$build_dir/cofactor_pencil" embedding-bank-growth < embedding_panel.tsv > "$build_dir/embedding_bank_growth.out"
cmp "$build_dir/embedding_bank_growth.out" embedding_bank_growth.expected
"$build_dir/cofactor_pencil" embedding-seed-cost < embedding_panel.tsv > "$build_dir/embedding_seed_cost.out"
cmp "$build_dir/embedding_seed_cost.out" embedding_seed_cost.expected
"$build_dir/cofactor_pencil" embedding-active-center < embedding_panel.tsv > "$build_dir/embedding_active_center.out"
cmp "$build_dir/embedding_active_center.out" embedding_active_center.expected
"$build_dir/cofactor_pencil" embedding-quotient-center < embedding_panel.tsv > "$build_dir/embedding_quotient_center.out"
cmp "$build_dir/embedding_quotient_center.out" embedding_quotient_center.expected
"$build_dir/cofactor_pencil" embedding-fixed-center < embedding_panel.tsv > "$build_dir/embedding_fixed_center.out"
cmp "$build_dir/embedding_fixed_center.out" embedding_fixed_center.expected
"$build_dir/cofactor_pencil" embedding-fixed-quotient < embedding_panel.tsv > "$build_dir/embedding_fixed_quotient.out"
cmp "$build_dir/embedding_fixed_quotient.out" embedding_fixed_quotient.expected
"$build_dir/cofactor_pencil" seed-support < cofactor_pencil.tsv > "$build_dir/seed_support.out"
cmp "$build_dir/seed_support.out" seed_support.expected
"$build_dir/cofactor_pencil" embedding-seed-support < embedding_panel.tsv > "$build_dir/embedding_seed_support.out"
cmp "$build_dir/embedding_seed_support.out" embedding_seed_support.expected
"$build_dir/cofactor_pencil" seed-support-orders < seed_support_orders.tsv > "$build_dir/seed_support_orders.out"
cmp "$build_dir/seed_support_orders.out" seed_support_orders.expected
"$build_dir/cofactor_pencil" embedding-paired-rank < embedding_panel.tsv > "$build_dir/embedding_paired_rank.out"
cmp "$build_dir/embedding_paired_rank.out" embedding_paired_rank.expected
"$build_dir/cofactor_pencil" embedding-prescribed-splits < embedding_panel.tsv > "$build_dir/embedding_prescribed_splits.out"
cmp "$build_dir/embedding_prescribed_splits.out" embedding_prescribed_splits.expected
"$build_dir/cofactor_pencil" center-count < cofactor_pencil.tsv > "$build_dir/center_count.out"
cmp "$build_dir/center_count.out" center_count.expected
"$build_dir/cofactor_pencil" embedding-center-count < embedding_panel.tsv > "$build_dir/embedding_center_count.out"
cmp "$build_dir/embedding_center_count.out" embedding_center_count.expected
"$build_dir/cofactor_pencil" embedding-center-holdout < embedding_panel.tsv > "$build_dir/embedding_center_holdout.out"
cmp "$build_dir/embedding_center_holdout.out" embedding_center_holdout.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror exceptional_quotient.cpp -o "$build_dir/exceptional_quotient"
"$build_dir/exceptional_quotient" > "$build_dir/exceptional_quotient.out"
cmp "$build_dir/exceptional_quotient.out" exceptional_quotient.expected
"$build_dir/cofactor_pencil" joint-centers < cofactor_pencil.tsv > "$build_dir/joint_centers.out"
cmp "$build_dir/joint_centers.out" joint_centers.expected
"$build_dir/cofactor_pencil" embedding-joint-centers < embedding_panel.tsv > "$build_dir/embedding_joint_centers.out"
cmp "$build_dir/embedding_joint_centers.out" embedding_joint_centers.expected
"$build_dir/cofactor_pencil" joint-section < cofactor_pencil.tsv > "$build_dir/joint_section.out"
cmp "$build_dir/joint_section.out" joint_section.expected
"$build_dir/cofactor_pencil" embedding-joint-section < embedding_panel.tsv > "$build_dir/embedding_joint_section.out"
cmp "$build_dir/embedding_joint_section.out" embedding_joint_section.expected
"$build_dir/cofactor_pencil" embedding-intervals < embedding_panel.tsv > "$build_dir/embedding_intervals.out"
cmp "$build_dir/embedding_intervals.out" embedding_intervals.expected
"$build_dir/cofactor_pencil" embedding-trace-split < embedding_panel.tsv > "$build_dir/embedding_trace_split.out"
cmp "$build_dir/embedding_trace_split.out" embedding_trace_split.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror sparse_markings.cpp -o "$build_dir/sparse_markings"
"$build_dir/sparse_markings" < cofactor_pencil.tsv > "$build_dir/sparse_markings.out"
cmp "$build_dir/sparse_markings.out" sparse_markings.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror lift_selectors.cpp -o "$build_dir/lift_selectors"
"$build_dir/lift_selectors" < cofactor_pencil.tsv > "$build_dir/lift_selectors.out"
cmp "$build_dir/lift_selectors.out" lift_selectors.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror sampler_cost.cpp -o "$build_dir/sampler_cost"
"$build_dir/sampler_cost" < compatible.tsv > "$build_dir/cost.out"
cmp "$build_dir/cost.out" cost.expected
c++ -std=c++17 -O3 -Wall -Wextra -Werror pairing_transfer.cpp -o "$build_dir/pairing_transfer"
"$build_dir/pairing_transfer" < compatible.tsv > "$build_dir/transfer.out"
cmp "$build_dir/transfer.out" transfer.expected
"$build_dir/pairing_transfer" torus-control < compatible.tsv > "$build_dir/torus_control.out"
cmp "$build_dir/torus_control.out" torus_control.expected
```

The lift mode enumerates toy targets and their group orders for validation.
It uses only point coordinates, the odd group order and a sampled
calibration to build an Ulmer marking for each query. Its columns are
prime, smooth fibers, odd-primary points, nonidentity points, calibration
trials, maximum trials on a fiber, negative signs, and largest odd part.

The torsion modes read prime, square root of the parameter, parameter,
prime subgroup order, and curve order. Each row gives four seeded marking
samples for the specified Frobenius branch. Output columns are prime,
parameter, subgroup order, zero-based sample index, and whether the
projected torsion was the identity. These are algebraic validations on
toy inputs.

The compare mode replays the inactive samples and adds one independent
uniform point of E(F_(p⁴)) per sample. Its last column indicates whether
the direct Frobenius projection gives the identity. The summary also
reports the separate counts of marking draws, direct point proposals,
and quartic nonresidue proposals. Each type of proposal has different
arithmetic costs.

The weighted mode uses the same panel and four additional synthetic
fibers. For each active calibration A it replays the complete marking
orbit at A and A+T, where T=(0,0). The last output column indicates
whether the generator multiplier changes under this shift. The replay
checks that the new multiplier is the inverse of the original and that
both agree with translating the weighted product by one generator step.
It also evaluates a tangent-line control against a direct Miller loop.
The two evaluations agree up to a constant, and every fully reduced
generator ratio is the identity.

The triple replay uses the lowest eight distinct primes in the
compatible panel, retaining the first existing fiber at each prime.
It enumerates all rational lines and compares the function-evaluation
label with the raw marking product on every split divisor. It also
selects an ordinary companion line with a coordinate linear solve and
checks its raw product and split status against the census.

Its output gives the prime, parameter, subgroup order, and zero-based
calibration index. The remaining columns are the number of distinct
product classes, split lines, split collision pairs, ordinary split
collision pairs, split pencil lines, subgroup pencil lines, fully
anchored pencil lines, subgroup lines overall, fully anchored lines
overall, subgroup collision pairs, and fully anchored lines belonging
to a subgroup collision class. Anchors are O and the first floor(√r)
multiples of G, fixed before the target queries.

The anchors mode uses the same seeds and panel. After the initial four
columns, its output gives the number of ordered point pairs tested,
coincident pencil images, cases with zero, one or two bounded solutions,
total ordered geometric solutions, distinct subgroup line pairs, and
distinct subgroup pairs with an anchor on each line. The last two
columns deduplicate line pairs within each calibration. The verifier
uses its existing prime-field root table to solve the quadratic and
enumerates the two full pencils only for the reference check.

The shared-rank replay adds the first existing fibers for subgroup
orders 113 and 109. It uses marking seed 20261208 and control seed
20261211. Its targets exclude the fixed anchor set. After the initial
four columns it gives eligible triples, nontrivial product classes,
relation rows, carried targets, shared auxiliary rank, shared target
recoveries, recoveries from each sum alone, the two sums of control
auxiliary ranks and control recoveries, and the minimum and maximum
control recoveries. Each control sum contains 20 matched trials.

The cofactor replay uses the ten shared-rank fibers and four larger
square Legendre fibers. The fixture gives the field prime, square
root of the curve parameter, parameter, subgroup and curve orders,
and the two coordinates of a subgroup generator. It uses seeds
20261208 for the marking and 20261212 through 20261215 for the kernel,
targets, ordinary centers, and spread anchors, respectively.

Each output row begins with prime, parameter, subgroup order, cofactor,
anchor mode (0 for consecutive and 1 for spread), number of nonzero
anchors whose kernel lifts are tried, and target count. It then gives the
kernel draws, underlying point proposals, marking draws, shared setup
group-addition and square-root counts, and anchor setup additions.
The two pencil arms each report attempted distinct lines, split lines,
distinct projected rows, recovered targets, query group additions,
square-root checks, largest signed component, and recoveries that
needed multiple rows. The last two columns give baby-step giant-step
setup additions and total query additions. Shared setup and baseline
columns repeat across anchor budgets for the same fiber. Point-operation
counts exclude finite-field operations, fixture grading and independent
elimination checks.

The splitting replay adds six square Legendre fibers with j=0 to
the cofactor panel. Their input subgroup, curve order and generator
fields are zero, which selects a whole-curve check. Its seeds are
20261208 for markings and 20261216 through 20261218 for rational
offsets, kernel grading and ordinary external centers, respectively.

Its rows give the prime, parameter, subgroup order, mode (0 for active,
1 for the cyclic control, 2 for the ordinary matched center), and
calibration index. The following fields are geometric simple and
triple branch counts, unramified rational lines with three, one, or
zero rational points, and rational branch values. The last six fields
give the minimum and maximum split-point counts over large-subgroup
cosets, the minimum and maximum over cofactor lift sets, the number of
fully split lift sets, and the number of split point pairs within those
sets counted with multiplicity across sets. These fields are zero for
the whole-curve fixtures.

The lift-certificates mode uses the same seeds and subgroup fixtures.
It checks branch intersections in a quotient algebra and compares
the residual discriminant sign with the projection sign at sampled
rational points. Each row gives the prime, parameter, subgroup order,
cofactor, mode, attempt, simple branch count, and whether the quotient
certificate completed. It then gives the shifts tested, exceptional
affine coordinates, overlapping shifts, common branch points counted
with multiplicity across shifts, fully split lift sets, split point
pairs within lift sets, split lines, and the number of paired branch
x-coordinates recovered by the quadratic ordinate check.

The overlap-centers mode samples up to 256 existing rational points per
fiber without replacement using seed 20261220. Its row begins with the
prime, parameter and subgroup order. It then gives the number of tries,
valid external tangent intersections, active inversions, distinct
active centers and split lines at the first active center. Next come
completed branch certificates, cases with a singleton in a cofactor
orbit and the maximum ordered overlap count. The final four fields
count certified parity-case centers, even models, odd models and
unramified lift sets checked in those cases.

The overlap-rank mode retains the cofactor panel and target seeds. It
samples one usable center per fiber with seed 20261220 and compares it
with a fixed external center in the same projective chart. The marking
draw count becomes the count of overlap-center attempts. The additional
last column counts the point proposals for those attempts, separate
from the cofactor-kernel proposals. The center selector's group and
field work is separate from the reported query additions.

The collision-profile mode selects a fixed active overlap center
with a complete singleton branch certificate. It tests every toy
target outside the two known anchor columns. The signed graph and
independent modular elimination agree on each query. The output
gives the prime, parameter, subgroup order, cofactor, lift mode
(0 for two lifts of the identity anchor, 1 for distinct anchors),
target count, branch-target count, known-anchor coincidence count,
repeated factor-column count, size of their union, recovered count,
and the geometric coverage bound. Coincidence counts are by target
and can overlap. The target enumeration serves as grading and
is not used by the row selector.

The shared-covers panel uses the seven existing embedding-degree-four
toy fibers in the wider marking panel whose curve order is divisible
by three. It selects rational points of order three and four from
the cofactor kernel and translates the active mark by each. Eight
calibrations per fiber use seed 20261208. The output gives prime,
parameter, subgroup order, cofactor and calibration index, then
whether each of the two translated centers differs from the base
center. The remaining columns give the nonzero target count, base
split count, exact three-torsion matches, order-four split count,
its projected duplicate count and its literal translation matches.
The verifier checks equality of the signed row system after adding
the three-torsion duplicate.

The split-schedule mode uses the cofactor panel with four affine
split lines and a line tangent at the known root. It checks residual
factors by coordinates and compares the signed-column coincidences
against their affine prediction. One external point per line is
sampled with seed 20261221 and tested by the active chord inverse.
After prime, parameter, subgroup order and cofactor, the receipt gives
nonanchored target count, split rows, admitted active rows, targets
with an admitted row, full-schedule coincidence and recovery counts,
admitted-schedule coincidence and recovery counts, and admitted
tangent rows. Both rank decisions are checked by modular elimination.

The center-descent replay uses the cofactor panel and marking seed
20261208. For each calibration it compares the original and descended
centers on the subgroup and its translate by T. It evaluates each
anchor-line map for lifts O, T and G. It also checks the maps at
eight quadratic inputs [2]A+[i]G. Each row gives the prime, parameter,
subgroup order, zero-based calibration index, rational center checks,
rational line checks, quadratic inputs, and quadratic inputs where
literal point Frobenius gives a different center.
The sampler-cost replay prices the two ways the lane produces an
auxiliary point of the complementary order-r line. It reads the same
72-row compatible panel and draws in the same order as the compare
mode (marking seed 20261208, direct seed 20261209, nonresidue search
before the four samples), so its per-fiber outcomes agree with
`compare.expected` column for column. Only sampler work is counted:
the per-fiber setup and every verification of a produced point run
with the counters switched off.

Its counted unit is multiplications in F_(p^4), which is the primitive
the whole arithmetic header is built from: `pow`, `inv`, the Frobenius
map and the group law all reduce to `Field::mul`. Group additions and
Frobenius applications are reported beside it. The counters live in
`ulmer_arithmetic.hpp` and accumulate only while switched on, so every
other replay in this directory is unchanged and still matches its
expected output byte for byte.

Each row gives the prime, parameter, subgroup order and curve order,
then for the Ulmer arm its marking draws, nonidentity points, F_(p^4)
multiplications, group additions and Frobenius applications, then the
same five fields for the direct arm, then the direct arm's one-time
nonresidue trials and multiplications. The summary on standard error
gives the panel totals and the multiplications per nonidentity point.

The adaptive-calibration mode uses the cofactor panel and marking seed
20261208 with two calibrations per fiber. After the field prime,
parameter, subgroup order and cofactor, each row gives the arm index,
both multipliers, target count, marking draws and setup additions.
Next come the attempted lines and split lines (each deduplicated
within a pencil), distinct projected rows across both pencils,
targets with a branch or column coincidence, recovered targets,
and recoveries that need both pencils. The remaining columns give
query additions, square-root checks, baseline setup and query
additions, and the number of targets for which both degree-increasing
controls produce the same center. Setup counts cover calibration
draws. Baseline totals repeat across the three arms, and field
arithmetic and grading are outside the operation counters.

The forced-joins mode uses up to 24 targets per cofactor fiber without
replacement, with target seed 20261213, marking seed 20261208 and
center seed 20261222. Starting after the field prime, parameter,
subgroup order and cofactor, each row gives the target count, marking
draws, targets with a seed factor, distinct seed rows, forced lines,
admitted lines, new rows from direct arithmetic, new admitted rows,
and recoveries from the seed, direct and admitted systems.

The pairing-transfer replay prices the lane's own reference: the MOV /
Frey-Rück transfer of the order-r discrete logarithm into
`μ_r ⊂ F_(p^4)*`. For every row of the same 72-fiber panel it checks the
embedding degree independently by searching for the smallest `k` with
`p^k ≡ 1 (mod r)`, produces an auxiliary point of the complementary
order-r line with the direct `(1-π²)` sampler, and runs the transfer end
to end on a planted scalar: the pairing value of the generator, the
pairing value of the target, the discrete logarithm in `μ_r`, and the
check `[d]G = T` on the curve. It prefers the one-Miller-loop reduced
Tate value and falls back to the two-loop Weil value when the Tate value
is trivial, recording which route each fiber used.

The matched baseline is baby-step giant-step on the same subgroup and the
same target, run on an `F_p`-only group law defined in that program and
checked against the shared `F_(p^4)` law on rational points, so the
baseline is not charged for extension-field arithmetic it does not need.
Both arms are counted in exact `F_p` multiplications: the `F_(p^4)` side
at the `F_(p^2)` multiplication inside the shared header, which performs
five `F_p` multiplications. Reductions are counted separately and
reported beside the multiplications rather than folded into them.

Each row gives the prime, parameter, subgroup order, curve order, the
measured embedding degree, the route flag (1 for Tate, 0 for Weil) and
the auxiliary attempts, then the `F_p` multiplications of the auxiliary
point, the generator pairing, the target pairing and the discrete
logarithm, then the transfer total with its reductions and group
additions, then the baseline's multiplications, reductions and group
additions. The summary on standard error gives the panel totals and the
transfer-to-baseline ratio on multiplications alone and with reductions
priced at 0.1 and at 1 multiplication each.

The weighted-block replay is an optional companion requiring GMP with
64-bit limbs. From this directory, run

```sh
build_dir=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -Werror weighted_blocks.cpp -lgmp -o "$build_dir/weighted_blocks"
"$build_dir/weighted_blocks" < cofactor_pencil.tsv > "$build_dir/weighted_blocks.out"
cmp "$build_dir/weighted_blocks.out" weighted_blocks.expected
```

It uses marking seed 20261208 and shifts 0, 1 and floor(r/2) on each
cofactor fiber. Each row contains prime, parameter, subgroup order,
block width, shift, and marking draws. Next come four reusable setup
counts (group additions, extension multiplications, packed products
and their combined input limbs), two direct query counts (additions
and extension multiplications), and four corresponding blocked query
counts. The final four fields give the exact weighted product in the
quartic field basis. Setup is repeated across the three receipt rows
for each fiber. The replay checks each unreduced result against a
direct suffix product. It also verifies the weighted generator law
and prints the nonidentity multiplier count.

The sparse marking replay uses two calibrations per cofactor fiber,
marking seed 20261208 and finite-field label seed 20261223. Each row
gives the prime, parameter, subgroup order, calibration index, and
arm (0 for a sparse product, 1 for the full index weights, and 2 for
a minimum-support product). Remaining fields are exponent support,
geometric branch count, maximum character correlation times 1,000
rounded to an integer, exact character flag, the reduced label at
the first shift, valuation at τ=1, and minimum support for a
nonconstant character. The verifier enumerates the μ_r labels and
checks every shift. For the two exact-character controls the
maximum correlation is the subgroup order.

The torus-control mode uses the same seeds and 72 synthetic fibers
as the transfer replay. It forms a norm-one marking from a Miller
function on each Frobenius eigenspace. Each row gives prime,
parameter, subgroup order, arm (0 for the rational line and 1 for
the complementary line), whether the divided divisor class is
the identity, and the number of offsets checked. The final four
fields give the reduced Tate value for the target, in the
quartic field basis. Both offset ratios agree with that value
after raising the torus label ratio to the fourth power.

The lift selector replay uses marking and label seeds 20261208 and
20261223. Each row gives prime, parameter, subgroup order, calibration
index, marking draws, source genus, the shift c in w²=x−c, and geometric
Kummer branch count. The remaining columns are targets with a lift,
rational lifts over H, targets with distinct sheet labels, finite targets
with a norm comparison, the best affine agreement using the smaller
square root, the best agreement allowing either sheet, and whether
the proved bound is strictly below r.

The branch-conditioned mode uses marking seed 20261208 and
the cofactor panel. After prime, parameter, subgroup order and
cofactor, each row gives the arm (0 for residual-conditioned
centers and 1 for fixed shifts), target count, split seed count,
seed-only recoveries, marking draws, and common additions and
root checks. The remaining fields are secondary pencils, line
attempts, split lines, distinct new projected rows, fresh signed
columns, total recoveries, recoveries beyond the seed system,
and secondary additions and root checks. All targets and seeds
match between the two arms.

The recursive mode uses marking seed 20261208 and the cofactor panel.
After prime, parameter, subgroup order and cofactor, each row gives
arm (0 for fixed shifts, 1 for recursive centers and 2 for recentering),
pencil-attempt budget, target count, split seeds, seed-only recoveries,
marking draws, and shared setup, seed-query additions and seed root
checks. The following two counts are baseline setup and query additions.
Remaining fields give distinct centers, fallbacks, maximum dependency
depth, line attempts, new rows, fresh signed columns, recoveries,
recoveries after the seed, secondary additions, secondary root checks,
and attempts and recoveries within the cold baseline addition cap.
Shared setup and baseline counts repeat across arms and budgets.

The kummer-lifts mode uses marking seed 20261208 and the existing
cofactor panel. Each row gives prime, parameter, subgroup order,
cofactor, selector arm, exponent, targets, admissions, shared
admissions, marking draws, common setup and target additions,
and baseline setup and query additions. The remaining fields are
centers, line attempts, distinct rows, recoveries, shared-target
recoveries, affordable centers and recoveries within the cold
addition cap, arm additions, coordinate-lift field multiplications,
root checks, the direct factor degree floor, and composite genus.

The embedding panel builder uses seed 20261224. The rows contain the
usual seven cofactor fixture fields, followed by embedding degree,
pair index and arm (0 for the degree-four reference and 1 for the
matched large-degree control). It counts points on both arms and
checks the stated generators. The embedding-recursive mode uses the
same receipt layout as recursive, with marking seed 20261208 plus
the pair index. The replay checks the embedding degree independently.

The embedding-rank-null mode uses the same panel and full logarithmic
center budget. For each fiber, the four receipt rows give prime,
parameter, subgroup order, cofactor, pencil arm (0 fixed shifts,
1 recursive centers), conditioning flag (0 anchor and multiplicity,
1 also known residual count), nonanchored targets, seeded targets,
seed-only recoveries, distinct surface secondary rows, surface
recoveries, total secondary rows shared with the surface across
trials, transcript restarts, and 16 ordinary point-sum recovery
counts. The random stream is keyed by the fiber using base seed
20261226. The full subgroup lookup is used for the control only.

The embedding-rank-witnesses mode preserves both matched-null random
streams and audits recoveries from the surface and the stricter
control. Each row gives prime, parameter, subgroup order, pencil arm,
replication (-1 for the surface), recoveries, shortest witnesses of
one fully known row, two rows on one undoubled column, two rows with
a doubled column, two rows with two unknown columns, three rows,
and four or more rows. The last fields give recoveries requiring the
seed and the largest checked witness. Among equally short witnesses,
the replay uses the first in lexicographic order of subgroup residues.
Witnesses of up to three rows are shortest by exhaustive search.
For larger ones, the replay checks an inclusion-minimal subset.

The recentered-audit and embedding-recentered-audit modes replay
the recentered arm on the original and matched panels. The columns
are prime, parameter, subgroup order, cofactor, targets, seeded
targets, seed-only recoveries, total distinct rows including the
seed, rows with three unknown signed columns, remaining rows after
private-column removal, remaining three-column rows, transcripts
with an empty core, largest connected core row count, largest such
count on a successful transcript, full recoveries, recoveries using
rows with at most two unknown columns, recoveries using known
corrections only, recoveries with isolated correction columns, and
recoveries within the cold generic group-addition cap.

The bank-closure modes take up to 128 nonanchored targets per fiber
with shuffle seed 20261228 keyed by the fiber. The receipt starts
with prime, parameter, subgroup order, cofactor, targets, split
seeds, original seed and full pencil recoveries, seed and full
completion recoveries, and seed and full recoveries within the
cold group-addition caps. Next come original rows, completed rows,
retained rows after private-column removal, maximum component
size, seed and full exhaustive completion additions, seed and full
prefix additions, cold baseline additions on the seeded targets,
total random-bank rows, and eight random-bank recovery counts
from base seed 20261229. The last fields give summed additions
through first recovery for seed and full completion, then two
groups of five fields for the two-center and zero-correction paths.
Each group gives recoveries, recoveries within the cold cap, prefix
additions, exhaustive completion additions, and additions through
first recovery. Sums through first recovery include the generation
prefix and cover successful targets only.

The bank-growth modes replay all prefixes on the bank-closure target
sample. Each row begins with prime, parameter, subgroup order,
cofactor, targets, and split seeds. The next three groups of four
fields give recoveries, recoveries within the cold cap, and summed
additions through first recovery. Each group lists the generated
rows, the best fresh completion in hindsight, the cache started at
the seed, and the cache started after two centers. The next fields
are cold baseline additions on seeded targets, summed exhaustive
probe additions for fresh completion and each cache, their peak
pending entries, the number within the generation-only cap, and
summed generation additions on all earliest rank-capable prefixes. The final two groups are histograms for the
earliest full-rank prefix and the cheapest fresh completion prefix,
starting at stage zero through the fiber's logarithmic limit.

The embedding-seed-cost mode uses the existing 128-target sample
and the paired marking draws. Each line starts with prime, parameter,
subgroup order, cofactor, arm, agreement with the legacy marking
sign, draws, targets, split seeds, and recoveries. Arms 0 and 1 use
the legacy and optimized exact-sign calibrations with identical
downstream geometry. Arms 2 and 3 use the subfield square root and
its opposite. The next three fields count recoveries inside the
multiplication cap, group-addition cap, and multiplication cap with
cold extension construction. The next five fields give marking
multiplications and reductions, Frobenius setup multiplications,
anchor setup multiplications, and extension construction
multiplications. The next nine fields give baseline, seed path,
and fallback costs in triples of base-field multiplications,
reductions, and group additions. Fallback tries the seed path and
then runs cold baby-step giant-step on each unresolved target.

The last 15 fields describe the direct-input convention. They give
targets, seeded and recovered targets, the three cap counts, and
the baseline, seed path and fallback cost triples. Targets whose
direct scalar is already in the known anchors are excluded from
this convention. Construction is reported separately from the
three main cost triples. Timings, integer scalar elimination,
and membership tests are outside these arithmetic totals.

The embedding-active-center mode has the same 42 fields and target
cohort as embedding-seed-cost. It computes the active pencil center
from subfield coefficients and checks equality with the previous
center outside the arithmetic counter.

The embedding-quotient-center and embedding-fixed-quotient modes
compute the same center using the quotient by the rational point
of order two. After the first 42 fields they append the quotient
setup multiplications and reductions, already charged in the path
totals. The embedding-fixed-center mode uses the earlier subfield
center with the fixed basis. Both fixed modes require primes
congruent to 3 modulo 8. They append one triple per direct cold
multiplication-cap hit (field 33), giving the direct target scalar
for grading, path multiplications and baseline multiplications.

Fixed-basis draws are paired to the earlier fixture by a field
isomorphism outside the counters. Native sampling is uniform in
either basis. Arm zero uses the generic kernel in the selected
basis. Arm one retains the original sign after transport. Compare
arms two and three by the sign agreement in field six, since
the square root routine can exchange orientations. Basis constants
need no nonresidue search in the fixed modes. Field 16 includes
the Frobenius power, and field 18 is zero.

The seed-support mode exhausts the fixtures with subgroup order
at most 113 in cofactor_pencil.tsv. For every non-anchor target k
and every possible x, it compares the predicted rank for the seed
(0,x,k-x) with point-bank completion and signed elimination.
The embedding-seed-support mode checks the actual split seeds of
the frozen exact-sign matched panel. A subgroup table supplies the
residual logs for grading only. Both use the internal projected
target k, which is three times the pencil input scalar.

The first four fields are prime, curve parameter, order and number
of non-anchor targets. The next four give targets with a row
independent of x, additional targets admitted by intersections,
the number of successful ordered splits on those additional targets,
and the largest such count on one target. The last four give cases
checked, recoveries, cases with a split-independent row, and the
sum of successful ordered split counts over the checked targets.
Divide the last field by the subgroup order to get the expected
recovery count for independent uniform first residuals conditional
on these targets. An intersection may cover all splits at small
orders even if no single row is split-independent.

The seed-support-orders mode evaluates the same symbolic conditions
on the primes in seed_support_orders.tsv. It reports order, interval
radius, spread and non-anchor target count, followed by the same
four support fields. These are scalar controls for the bank rule.
Only the two curve modes run point arithmetic.

The embedding-paired-rank mode pools both signs of a single
fixed-basis root on each eligible direct input. It reports prime,
curve parameter, order, targets, inputs with at least one split,
inputs with two splits, total recoveries, and then two counts on
the double splits only. These are the union of the two individual
recoveries and the number recovered after pooling. The next fields
are multiplication-cap hits, cap hits requiring pooling, shared
setup multiplications per target, and total multiplications for
prime-field baby-step giant-step, the pooled path and the pooled
path with fallback. All earlier arithmetic exclusions apply.

The final eight pairs give individual-union and pooled counts for
conditional controls on the same double splits. Each fiber uses
mt19937_64 with seed 20261213 + 65536*p + t. For each double split
in ascending input-scalar order, draw two independent uniform first
residuals per replicate and set their partners by the same target
sum. The reference runs the same closure on these point pairs.
The scalar support test grades individual recoveries. Neither
the reference nor the grading is charged to the operational path.

The embedding-prescribed-splits mode constructs scalar-informed
balanced ternary certificates for every non-anchor projected log.
It uses the original matched marks and also tests the active inverse
on the frozen 128 inputs per fiber. Reported fields are as follows.

- Fields 1–8 give prime, curve parameter, order, ceiling of log base
  three of the order, eligible targets, recoveries, distinct required
  seed pairs summed over targets and maximum pairs on one target.
- Fields 9–14 give targets with a split at either original sign,
  matching pairs, targets with any match, targets with at least one
  unit split, both unit splits and every required split.
- Fields 15–20 give sampled targets, required pairs, inverse attempts,
  longest search, realized pairs and complete realized certificates.
- Fields 21–27 give nonterminal digits, correct choices admitted,
  alternatives admitted, positions admitting all choices, positions
  admitting only the correct choice, six times the fewest-attempts
  score with equal tie credit, and total control attempts.

The inverse draws at most 64 external points per line. Its
mt19937_64 seed is 20261214 + 65536*p + t in target order then
sorted seed order. The digit control uses 20261215 + 65536*p + t,
in target order, digit order from the most significant, then
candidate order minus one, zero and one. It receives the correct
previous prefix. The prescribed labels and digits are grading
inputs. No time or scalar-discovery claim follows from these rows.

The center-count mode uses every cofactor_pencil.tsv fiber of order
at most 113. It takes each distinct line joining the identity or
generator to a subgroup point, including tangents for coincident
points. The count from quotient chords must give the same set as
inverting every external point on the line.

The embedding-center-count mode scores the same matched positions
as embedding-prescribed-splits. The embedding-center-holdout mode
takes the complementary inputs, again excluding projected internal
targets in the anchor set. For each nonterminal digit, the procedure
receives the correct earlier prefix and tests the three possible
next points. It counts every admissible external center on the
line forced by the first sorted residual. These exhaustive counts
require a scan of half the rational quotient group per line.

All three modes give prime, curve parameter, subgroup order,
quotient points outside the isogeny image, lines tested, total
quotient visits, total accepted centers and minimum and maximum
counts on a line. The small control ends with the number of external
points checked by the original inverse.

The matched outputs append six triples. Each gives positions and six
times the score for largest and smallest count, with equal tie
credit. The groups are leading digits, interior digits, interior
digits with rotated labels, penultimate digits, earlier interior
digits and interior digits with a vertical candidate. The rotation
uses the next input at the same depth and on the same fiber, wrapping
at the end. Interior excludes the leading and terminal positions.
The vertical group overlaps the other groups. No new random draws
are used. The holdout scan can take several minutes.

The exceptional_quotient program enumerates every prime between
5 and 2,000 and every smooth square parameter t with zero quotient
j-invariant. It checks all external centers of every rational cyclic
projection line with the original inverse and the quotient count.
For every rational curve point it compares incidence with the
exceptional lines to tripling the point. When the group has a
nontrivial part of order coprime to six, the control takes the first
nonzero point after killing the two- and three-primary parts. It
checks the vertical, the tangent and the secant through its double.

Each row gives prime, parameter, group order, rational exceptional
lines, rational points killed by three, largest divisor of the group
order coprime to six, control lines and total admissions on those
controls. The last row totals the primes, fibers, exceptional lines,
external points on those lines, rational points killed by three,
fibers with a control, control lines, external points on the controls
and admitted control centers. All exceptional admissions must vanish.

The joint-centers control takes P equal to G and all subgroup lines
through minus P on the original fibers of order at most 113. It
enumerates the full norm-one parametrization including both signs.
Each ordered line pair must receive exactly four active markings
per accepted conjugate pair from the quotient scan. The fields are
prime, curve parameter, subgroup order, active markings, number of
lines and counts of ordered line pairs with zero through three hits.

The embedding-joint-centers mode takes the same interior positions
as embedding-center-count. It first forces the split for the graded
earlier prefix. For each first center, translate the corresponding
quotient point to the opposite sign and test the three possible next
lines. Report fields as follows.

- The first nine fields follow embedding-center-count for the first
  lines only. The accepted-center total counts translated points.
- The next eight fields give histograms from zero through three
  conjugate-pair hits for correct and then alternative digits.
  The last bin checks the parity exclusion independently.
- The next two count positions with exactly one admissible digit
  and positions where that digit was correct.
- The five remaining triples give the same positions and sixfold
  largest and smallest scores for interior, rotated, penultimate,
  earlier and vertical groups as the single-line replay.

This test supplies the earlier digits and uses the same selected
targets and deterministic label rotation. It adds no random streams.

The joint-section and embedding-joint-section replays use the same
inputs and leading fields as the two joint modes above. They check
each ordered pair against the scan and use the interpolated section
alone to produce the centers. Each recovered center is inverted
to an active marking. Both forward projections must hit the given
lines and yield seeds summing to the projected target. On matched
inputs they must contain the two prescribed factors.

The thirteen extra columns are, in order,

- first-line matrices, number of auxiliary trials, maximum trials
  for one matrix, and second-line sections,
- affine vertical sections and sections at infinity,
- polynomial powers and gcds in the rational and character filters,
- distinct affine rational roots and those outside the isogeny image,
- sampled double roots, square roots for the final degree-two
  polynomials, and marking representatives lifted and checked.

The last count charges one active inverse and two forward pencils
per representative. No new random choices are made. The original
scan and synthetic labels remain in the harness for comparison.
The construction itself requires a supplied pair of lines, the
field bases, and a subgroup generator of order at least 17.
See the joint section calculation in ../ULMER.md.

The embedding-intervals replay takes both signs of the first
balanced ternary digit of the centered residue of k minus one
at the two largest lengths L satisfying 3^L <= r. The group
point P is indexed by k divided by three modulo r. No inputs
are discarded within these complete blocks. Within each of the
three consecutive second-digit intervals, offsets divisible by
three starting at zero are held out. No random streams are used.

Rows begin with a kind, prime, parameter, subgroup order, length
and leading sign. For each group the 27 T rows give three counts
followed by three training frequencies and three held-out
frequencies. All triples use digit order minus one, zero, one.
The S row gives the interval width, best in-sample score on
all labels, largest-count score on held-out labels, fitted-table
score on held-out labels, and the thirteen joint-section work
columns described above. This mode uses the interpolated
centers and their forward checks without the reference scan.

Scores use sixths of a hit. For each tuple take the maximum
combined frequency times six for the optimistic score. For the
held-out scores, split six votes equally among the highest
counts or highest training frequencies and take the dot product
with the held-out frequencies. An unseen tuple splits three ways.
The in-sample denominator is 18 times the interval width per
group, and the held-out denominator is six times the width.

Aggregate the scores as percentages by length with

```sh
awk '$1=="S" {w[$5]+=$7; a[$5]+=$8; b[$5]+=$9; c[$5]+=$10}
 END {for (i in w) print i,100*a[i]/(18*w[i]),100*b[i]/(6*w[i]),100*c[i]/(6*w[i])}' \
 embedding_intervals.expected | sort -n
```

The embedding-trace-split mode uses the paired-rank targets and
the direct unit seed. Each row gives

- prime, parameter, subgroup order and projected trace coefficient,
- abscissae tested and square roots requested for offset setup,
  repeated on all three rows for a fiber,
- inputs and targets with rank from the unit seed alone,
- total offset attempts, active lifts, opposite splits and inputs
  with at least one opposite split,
- targets with rank from any single seed and from the whole pool,
  then the same two counts for each of eight replacement samples.

All three arms keep the first seed. The controls replace every
opposite split by a uniform first point and its complement with
replacement. Draws use one mt19937_64 stream per fiber seeded by
20261215 + 65536*p + t. Visit the selected input scalars in
increasing order, coefficients 3, 0 and -4 in that order, then
replicates and successful opposite splits. Each input has one
actual and eight replacement pool calls per coefficient.
The full first-line quotient scan is a separate check on every
admission. It runs once per input for all three coefficients.
The trace construction uses no prefix digits.

To sum the pooled-only counts and count fibers above the mean
of the eight matched controls, run

```sh
awk '{
  s=0
  for(i=16;i<=30;i+=2){s+=$i-$(i-1); a[$4,i]+=$i-$(i-1)}
  a[$4,14]+=$14-$13
  wins[$4]+=(8*($14-$13)>s)
}
END {
  for(c in wins){
    printf "%d %d",c,wins[c]
    for(i=14;i<=30;i+=2)printf " %d",a[c,i]
    print ""
  }
}' embedding_trace_split.expected | sort -n
```
