# Membership-system rank profiles at |FB| = 12 and 16 — protocol

Status: frozen before the first data point (commit recorded in `README.md`).
Pinned goal (docs/ACTIVE.md, 2026-12-09): the point-splitting encoding whose
degree of regularity equals its first fall degree, and which minimises it.
Development check in a cloud container; every number `[pcc:unverified]`.

## 1. Question

`research/pdp_split_fp_dreg_20261209` section 3c profiled the prime-field
membership systems to degree 16 only.  At `|FB| = 8` that reaches the predicted
`d_reg` (14).  At `|FB| = 12` and `16` the predicted `d_reg` is 20–29 (section
3b), so the published "no fall" reading there is censored below the degree
where the question is decided.  This study runs the same instrument through
the predicted degree of regularity plus two and asks:

- Q1 Does the measured Hilbert function of the leading forms stay on the
  semi-regular prediction through the predicted `d_reg` (first fall absent),
  and is the staircase extinction degree (measured `d_reg` of the leading
  forms) equal to the prediction?
- Q2 How does the measured `d_reg` scale with `|FB|` for the unsplit `[3]` and
  split `[2,1]` plans (8 from the earlier study, 12 and 16 here)?
- Q3 Does the plan order from section 3b (`[2,1]` below `[3]`) hold in the
  measured profile?
- Q4 For `[2,1,1]` (6 variables): how far does the dense instrument reach, and
  is the profile on the prediction up to that degree?  Its predicted `d_reg`
  (27, 35) is out of reach of the dense routine (about 2 × 10⁵ to 7 × 10⁵
  columns); this cell is reported as censored.

## 2. Objects and instrument

- Curve `y² = x³ + 3x + 5` over `F_1009` (the study's curve), toy parameters.
- Factor base: `|FB|` distinct rational abscissae from a SplitMix64 stream
  seeded `20261212 ^ (|FB| << 8) ^ (instance << 20)`; target `x_R` the next
  rational abscissa outside the factor base (the earlier study used
  `x_R = fb[0]`; this is the one deliberate difference, so a target in the
  factor base cannot shortcut the system).
- Systems: `pdp_split_fp::build_split_system_with_membership` for plans
  `[3]`, `[2,1]`, `[2,1,1]`; membership of degree `|FB|` on every summand,
  auxiliaries free.
- Instrument: `ffd_fp::hilbert_at_degree` on the grevlex leading forms
  (dense `u64` Gauss–Jordan over `F_p`), unchanged; the prediction is
  `ffd_fp::semiregular_prediction`; the predicted `d_reg` is
  `dreg_forecast::semi_regular_degree_field`.  Driver:
  `src/bin/pdp_split_fb_profile.rs`.
- Null: `ffd_fp::null_control`, same monomial support, random coefficients,
  two seeds per cell.
- Degree range: `0 ..= predicted d_reg + 2`, stopping early at extinction;
  a degree whose matrix exceeds the per-degree budget (1800 s, or a single
  degree over a quarter of it) censors the profile at the last completed
  degree.

## 3. Arms and controls

- Comparative claims (Q2, Q3) are read against the null arms and across the
  two instances per cell; the A/A reading is the pair of instances at the
  same `|FB|` and plan (different factor bases, same seed rule).
- Positive control: the earlier study's `|FB| = 8` cells (profile to 16,
  prediction 14) reproduced with this driver at `--fb-sizes 8` must give
  extinction at or near the predicted 14 with no fall, as section 3c did.
- Same instrument on every arm; no clock is a metric, wall time per degree is
  recorded only to document censoring.

## 4. Decision rules

- "First fall absent through `d_reg`": every degree `≤ predicted d_reg` has
  `hf ≥ pred`, in the system and in both nulls.  A system fall that the
  nulls do not share is a structural fall and is reported by its degree.
- "Measured `d_reg` equals prediction": extinction degree equals the
  predicted `d_reg` in the system arm.  A difference is reported as the
  difference.
- Scaling: the three measured extinction degrees (|FB| = 8, 12, 16) per plan
  are reported with the predicted ones; no fit is made with three points.
- Censored cells say so and make no claim beyond the last completed degree.

## 5. Seeds

Master seed `20261212`; factor base and target streams as in §2; null seeds
`20261212 ^ 0x9E37 ^ (|FB| << 8) ^ (instance << 20) ^ ((k + 1) << 40)`.
Two instances per `|FB|`, two nulls per cell.

## 6. Pre-flight estimate

Macaulay matrix at the predicted `d_reg` (columns × rows): `[3]` at 12:
300 × 312; `[2,1]` at 12: 1 771 × 2 433; `[3]` at 16: 465 × 486; `[2,1]` at
16: 3 654 × 5 458 (about 5 × 10¹⁰ elimination steps, minutes); `[2,1,1]`
at 12: 201 376 × 356 856, infeasible dense, reachable to about degree 12–13
(6 188 × 3 865 at degree 12).

## 7. Amendment A1 (2026-12-12, after the |FB| = 8 control, before the |FB| = 12 and 16 data)

The |FB| = 8 control (`rows_fb8_control.jsonl`) showed that for the split
plan `[2,1]` the Hilbert function of the leading forms exceeds the
semi-regular prediction from degree 10 and never reaches zero: it plateaus
(30 at `|FB| = 8`, degrees 30–32, `log_fb8_split_extended.txt`).  The reason
is structural: the grevlex leading forms of every split system vanish on the
line `x_1 = … = x_m = 0`, auxiliaries free (the top form of
`S_3(x_1, x_2, u)` is `(x_1 − x_2)²u² − 2x_1x_2(x_1 + x_2)u + x_1²x_2²`, and the
top form of `S_3(u, x_m, x_R)` in `(u, x_m)` is `u²x_m²`), so the leading
ideal is positive-dimensional and has no extinction degree.  The §2
"extinction" reading is therefore undefined for split plans, and the §4
"measured `d_reg` equals prediction" rule cannot be evaluated on leading
forms.  Two changes, both to the driver, none to the decision rules already
evaluable:

- A plateau stop: a profile ends when the Hilbert function has been constant
  for three degrees past the predicted `d_reg`; the row records the plateau
  value and the degree from which it holds (`plateau`, `plateau_from`).  The
  earlier runs, which would have run to the degree cap on the plateau, were
  stopped and restarted with the same seeds; their partial logs are kept
  (`log_*` files) and their partial row files were deleted before any
  reading.
- A homogenised mode (`--homogenise`): the Macaulay matrix of the homogenised
  equations in `n + 1` variables, so lower-degree terms count.  For a
  zero-dimensional affine system this Hilbert function stabilises at the
  number of projective solutions with multiplicity; the degree from which it
  is constant is the measured index of regularity and replaces "extinction"
  as the measured `d_reg`.  First fall keeps its definition (`hf < pred`,
  prediction now in `n + 1` variables); the null is the same monomial support
  before homogenisation.  Run first at `|FB| = 8` for `[3]` and `[2,1]`.

Decision rule added: "measured `d_reg` (homogenised) equals prediction" is
`plateau_from` (homogenised) equal to the predicted `d_reg` of §2; a
difference is reported as the difference.  The scaling question Q2 is read
on the homogenised `plateau_from` where it is reached, else reported as
censored.
