# Frozen cold EC automorphism quotient replication, item 6

Frozen 2026-11-28 before producer execution. This tests the valid order-three
origin-preserving automorphism on a second public `j=0` curve, not the proposed
full `PGL_2(F_p)` action. It is a component relation-collection comparison,
not an ECDLP algorithm or target-solving experiment. `[pcc:unverified]`

Curve choice is deterministic: scan primes in ascending order from 2017 through
3001 with `p ≡ 1 (mod 3)`, use `E:y²=x³+3`, and take the first curve whose
largest prime divisor `r` of `#E` is at least 79 and admits an order-three
automorphism eigenvalue different from 1 on the `r`-subgroup. The subgroup
cofactor is `#E/r`. Find the first liftable affine `x≥1`, choose GP's square
root, and multiply by the cofactor to get a point of order `r`; skip zero and
continue. Find the first nontrivial cube root `ζ` in `F_p` and the unique
`λ∈F_r` with `φ(G)=[λ]G`, where `φ(x,y)=(ζx,y)`. Guard all identities.

As in the first #6 protocol, select the first five positive-scalar point
orbits under `φ`; four form the same 12-point base for both arms, and the
fifth representative is the same target. Guard target exclusion up to sign.
Enumerate all 12³×8 ordered signed triples. Baseline evaluates every signed
sum; quotient evaluates one representative per simultaneous order-three
triple orbit and compares its sum against all three target preimages. Compare
the complete 13,824-bit witness masks, exact full ranks, projected ranks, and
point identities. The quotient can save signed-sum additions while preserving
13,824 target comparisons. Charge complete curve/automorphism/generator/
eigenvalue/base setup as cold common work, orbit classification as quotient
work, and both collections. Exclude equal post-collection certificate checks
from both collection timers; time them separately. GP wall and CPU clock
resolution is reported without a speedup claim.

No randomness. Curve selection, target and cap are fixed independent of
outcome. One producer invocation and one independent scalar replay. Stop on
nonempty stderr, failed guard, missing sentinel, or mismatch; preserve failures.
Use GP 2.17.3 locally. `.resume/RESUME.md` is absent, so the checkpoint gate
cannot pass; the user's explicit local checkpoint bypass permits this bounded
public calculation. No cloud or third-party target.

Producer source SHA-256 `be0525550683923a4a2f54a3884004f0ffc95b6c828f796a623774d2dd3f28ea`.
Frozen command from the worktree root:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/PRODUCER.gp > research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/PRODUCER.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/PRODUCER.stderr.txt
```

Write the shell status immediately to `PRODUCER.exit.txt`. GP 2.17.3. The
prelaunch checkpoint gate exited `2`: missing `.resume/RESUME.md`; no S3
checkpoint was made. This is an explicit local-only bypass, not a gate pass.

## Execution amendment, before retry

The first GP invocation wrote a complete stdout and empty stderr, but the
wrapper then tried to assign zsh's read-only `status` variable. The shell
exited `1` before recording GP's exit code. Preserve its bytes as
`ATTEMPT1.stdout.txt` (SHA-256 `b9b8ce2459c9cb14884b25306fe986fad15f34e49bf2f8846e639a986606ab64`)
and `ATTEMPT1.stderr.txt` (empty). This is a custody failure; no first-attempt
timing is admitted. The mathematical source and input rule remain unchanged.
One second invocation is admitted using the same command and file destinations,
with `gp_exit_code=$?` instead of `status=$?`, then writing that integer to
`PRODUCER.exit.txt`. Stop on any stderr, guard, or sentinel failure.

## Independent replay freeze

The second producer receipt has exit `0`, empty stderr, and its completion
sentinel. A separate scalar-congruence qualifier uses its fixed public point
anchors but does not use its signed point-add collector. Source SHA-256
`e7189911746d428c31b89e0b6106ec5a7c1b0c15a56f2c1ac9bcdf2988e553bc`.
It checks all 12 coordinate anchors, subgroup and automorphism, both complete
witness masks, and full/projected ranks. One invocation:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/QUALIFIER.gp > research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/QUALIFIER.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/QUALIFIER.stderr.txt
```

Write shell status immediately to `QUALIFIER.exit.txt`; require empty stderr
and the replay sentinel. Same local checkpoint bypass.

## Timing-boundary amendment, before V2 run

Inspection of V1 source showed baseline projection/rank overhead inside its
printed collection interval while quotient projection/rank was outside. The
V1 producer and qualifier remain valid for witness/rank identities; V1 times
are not comparable. Frozen V2 source SHA-256
`1d8fc143d553be734455f159d20e155b0602603a1e24a492396a3966881d88c2`
moves baseline projection after its collection clock read and moves quotient
mask comparison after its collection clock read. It changes no curve choice,
candidate, target, orbit, arithmetic, hit, or rank rule. Diff is reviewable
against `PRODUCER.gp`. One V2 invocation:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/PRODUCER_V2.gp > research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/PRODUCER_V2.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_auto6_cold_20261128/PRODUCER_V2.stderr.txt
```

Capture shell status in `PRODUCER_V2.exit.txt`. Admit only with empty stderr,
all sentinels, and agreement with the already completed scalar replay. The
`total_cpu_ms` field in this source still includes post-collection checks;
cold comparison is derived from separately printed common setup, orbit setup,
and collection intervals.
