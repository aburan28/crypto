# Frozen CM module-divisibility screen for EC100 item 8

Frozen 2026-11-28 before execution. The original #8 proposes lifting
`F_p` elements on CM curves to number fields and using prime-ideal
factorization to predict smooth EC candidates. It provides no lift,
point-return map, or relation predicate. This screen tests one mathematically
natural **EC adaptation**: declare `P` divisible by a principal CM ideal
`(α)` when `P` lies in the image of the endomorphism `[α]` on the target
prime-order subgroup. This is not execution of the original number-field
lift or class-field-theoretic filter. `[pcc:unverified]`

Use the existing public `j=0` curve `E/F_1009:y²=x³+3`, subgroup order
`r=79`, `G=(378,580)`, and the order-three automorphism
`ω(P)=(374 x(P),y(P))`, with `ω(G)=[55]G`. Check curve membership,
`#E=948`, subgroup order, and the automorphism/eigenvalue identities.
For `α=a+bω`, calculate `[α]P=[a]P+[b]ω(P)` as an exact EC point.
Freeze two principals: `α_A=1−ω`, norm `3`, subgroup eigenvalue
`1−55≡25 (mod79)`; `α_B=24+ω`, norm `553=7·79`, eigenvalue
`24+55≡0`. Enumerate all 79 subgroup points including infinity and
count distinct images under each endomorphism, while checking the predicted
scalar action for each point. The predeclared result criterion is 79 versus
1 distinct images; any mismatch stops the run. The natural divisibility
predicate then admits all 78 nonidentity candidates for `α_A` and zero for
`α_B`. A separate modular-arithmetic replay computes the two image sizes
without point addition. No target-solving or speed claim; rho is inapplicable.

General proof obligation: on a cyclic prime-order subgroup `H=<G>` every
CM endomorphism preserves `H` here and acts as multiplication by a scalar
`m_α∈F_r`. If `m_α≠0`, its image is all of `H`; if `m_α=0`, its image is
only infinity. Thus this natural ideal-divisibility predicate has no
nontrivial selectivity on `H`. Other hypothetical number-field lifts and
ideal predicates are not ruled out; they need a computable lift and a sound
return map to checked EC relations, with full cold costs.

No randomness, external target, or cloud. GP 2.17.3, one producer and one
independent scalar replay. Preserve stderr and shell exit; require empty
stderr and completion sentinel. The checkpoint gate is checked before run;
the user's prior explicit local bypass permits the bounded public run if
the local gate remains unavailable. Source hashes and commands are appended
before execution.

## Prelaunch admission, 2026-11-28

Frozen [producer](PRODUCER.gp) SHA-256
`8fdd0ae2fc819e1d65382a9bc04c27c3d4027d82f32b67d62ca3eec0113e9eff`.
Invoke once from worktree root:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/PRODUCER.gp > research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/PRODUCER.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/PRODUCER.stderr.txt
```

Capture exit in `PRODUCER.exit.txt`. The prelaunch checkpoint gate exited
`2` for missing `.resume/RESUME.md`; no S3 checkpoint was made. The
user-authorized local-only bypass applies, not a gate pass.

## V1 parser failure and frozen V2 amendment

The first invocation had shell exit `0` but nonempty GP stderr:
`omega(P)` was parsed as GP's built-in `omega`, causing a top-level function
definition error and downstream type errors. Its completion print is invalid.
Preserve [V1 source](PRODUCER.gp), [stdout](PRODUCER.stdout.txt) (empty),
[stderr](PRODUCER.stderr.txt) SHA-256
`d8060b4085abc96ae821973d3202d7ec77a63c102ebf7501ba5b6b0ed707b2ac`,
and [exit](PRODUCER.exit.txt). No V1 arithmetic is admitted.

Frozen [V2 source](PRODUCER_V2.gp) SHA-256
`37e00c7ce95b5c18b0c667be37da265e1ce5f6df1b73c3f5a64e45d5b763094a`
changes only the function identifier from `omega` to `cmact`; the diff
changes no curve, ideal, point, predicate, cap, check, or cost. One V2 run:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/PRODUCER_V2.gp > research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/PRODUCER_V2.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/PRODUCER_V2.stderr.txt
```

Capture status immediately in `PRODUCER_V2.exit.txt`; stop on any stderr or
missing completion sentinel. Same authorized local checkpoint bypass.

## Independent scalar replay freeze

V2 exited `0`, emitted empty stderr and the completion sentinel. The
separately written [replay](REPLAY.gp) uses only CM norms and modular
scalars `a+b·55 mod79`; it neither calls EC point addition nor uses V2's
image enumeration. SHA-256
`e8de2bbc078355aa91c7883d4673d18d68e29b778a578888f2e8fca2c8dc5f3f`.
Run once:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/REPLAY.gp > research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/REPLAY.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_cm8_divisibility_20261128/REPLAY.stderr.txt
```

Capture shell status in `REPLAY.exit.txt`; require empty stderr and the
completion sentinel. Same local-only bypass.
