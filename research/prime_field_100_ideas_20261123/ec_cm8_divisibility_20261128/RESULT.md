# Item 8: CM module-divisibility cost gate

`[pcc:unverified]` The frozen [protocol](PROTOCOL.md) tests a precise EC
adaptation of the attachment's CM-lift idea: use divisibility by a principal
CM endomorphism to filter candidate points. The attachment does not specify
a number-field lift, prime-ideal predicate on lifted `F_p` elements, or a
map back to checked `E(F_p)` relations. This experiment therefore does not
execute that full proposal.

On `E/F_1009:y²=x³+3`, the public order-79 subgroup generator
`G=(378,580)` satisfies `ω(G)=[55]G` for the order-three automorphism
`ω(x,y)=(374x,y)`. For `α=a+bω`, restriction to this subgroup is the
scalar `m_α=a+55b mod79`. Its image has 79 points if `m_α≠0`, and one
point if `m_α=0`. Consequently, the predicate "P lies in `[α]H`" is
always true for nonidentity `P` in the first case and always false in the
second. This is an exact algebraic obstruction to selective smoothness
filtering by **this** natural principal-ideal divisibility test on `H`.

The [V2 producer](PRODUCER_V2.gp) enumerated all 79 subgroup points and
checked 158 exact point-action identities. For `α_A=1−ω`, norm 3 and
scalar 25, its image had all 79 points, admitting all 78 nonidentity
candidates. For `α_B=24+ω`, norm `553=7·79` and scalar zero, its image
contained only infinity, admitting zero nonidentity candidates. The
[independent replay](REPLAY.gp) computed the same image cardinalities using
only modular scalars and CM norms. Both admitted invocations had shell
exit `0`, empty stderr and completion sentinels; see [V2 stdout](PRODUCER_V2.stdout.txt)
and [replay stdout](REPLAY.stdout.txt).

The first [producer source](PRODUCER.gp) used GP's reserved name `omega` as
a function and emitted parser/type errors. Its [stderr](PRODUCER.stderr.txt),
empty [stdout](PRODUCER.stdout.txt), and shell [exit](PRODUCER.exit.txt)
remain preserved. GP's shell exit was `0` despite the errors. V2 changed
only that identifier; no first-attempt arithmetic is admitted.

For the original CM-number-field proposal to advance, specify a computable
lift of an EC candidate (or its abscissa), an ideal-factorization test whose
acceptance varies among candidates, and a sound return map producing exact
point relations without an unknown discrete logarithm. Its cold lift,
factorization, return-map, and relation-collection costs must be compared
with an identical candidate stream. The all-or-nothing subgroup predicate
cannot supply that selectivity. This is a construction gate, not a
target-solving or runtime result.

SHA-256: V2 source
`37e00c7ce95b5c18b0c667be37da265e1ce5f6df1b73c3f5a64e45d5b763094a`,
V2 stdout `99e02856c87447cbd5dec372392a81d5a85a1612edb43fcd631a9c0243c527c2`,
replay source `e8de2bbc078355aa91c7883d4673d18d68e29b778a578888f2e8fca2c8dc5f3f`,
replay stdout `bffd474035088592d472a1abea0578137441b60de277ebd40bb4d2210e23bf3e`.
The checkpoint gate exited `2` for missing `.resume/RESUME.md`; the
user-authorized local-only bypass was used and no S3 checkpoint is claimed.
