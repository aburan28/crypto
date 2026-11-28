# Frozen item 16 coordinate-character screen

Frozen 2026-11-28 before arithmetic execution. The original proposal invokes
supersingular isogeny-graph paths to generate multiplicative relations among
target-point coordinates. This screen addresses only the literal rule that a
path-induced `x` coordinate multiplies under EC addition. It does not exclude
all possible rational-function or multi-point identities. `[pcc:unverified]`

Use the existing certified public `E/F_1019:y²=x³+x`, rational 2-torsion
kernel `K=(0,0)`, and PARI `ellisogeny(E,K)` map `φ`. Fix the previously
recorded `P=(4,219)` of order 85 and `G=[5]P` of order 17. Check all inputs,
curve orders, map additivity, and that `φ(G)` has order 17. The `x` coordinate
of every nonidentity image is then nonzero, since zero abscissa on this
codomain is a rational 2-torsion point, incompatible with order 17.

Predeclared mathematical criterion: if `f(O)=1` and
`f(T)=x(ψ(T))∈F_p×` for nonidentity `T` in an odd-order subgroup, where `ψ`
is any group homomorphism induced by a composed isogeny path, then a
multiplicative law `f(U+V)=f(U)f(V)` for all subgroup pairs forces `f=1`:
`f(-T)=f(T)` by parity of `x`, while the homomorphism law gives
`f(-T)=f(T)^{-1}`. Thus `f(T)^2=1`; odd order also gives `f(T)^r=1`, so
`f(T)=1`. This proof applies to any such path and any odd subgroup with
nonzero image coordinates. A single `f(G)≠1` refutes the law on that subgroup.

The bounded producer additionally checks all 240 ordered pairs of nonzero
`aG,bG` for which `(a+b)G≠O`, counting product-rule equalities and failures.
It records the first failing pair and all 16 nonzero image abscissae. A
second evaluator computes the same 16 image points from `[k]φ(G)` on the
codomain, independently of the rational-map evaluator, and checks the same
pair count. No random seeds, target solver, rho comparison, external target,
or cloud resource. The previous one-edge receipt is
`EC_ISOGENY_016_PROTOCOL.md`; this control adds the group-wide theorem and
full fixed-subgroup check. The checkpoint gate is expected to fail for missing
`.resume/RESUME.md`; the user's explicit local bypass admits the public run.

## Prelaunch admission, 2026-11-28

Frozen GP 2.17.3 [source](PRODUCER.gp) SHA-256
`2c34a3015ef254ebc2b3bff15a800be4eec4f76d57e071f4d8cbd3ee9baf3dbd`.
Run once from the worktree root:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_iso16_character_20261128/PRODUCER.gp > research/prime_field_100_ideas_20261123/ec_iso16_character_20261128/PRODUCER.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_iso16_character_20261128/PRODUCER.stderr.txt
```

Record shell exit immediately in `PRODUCER.exit.txt`; require empty stderr and
the exact completion sentinel. The prelaunch `scripts/checkpoint.sh gate`
exited `2` with `missing .resume/RESUME.md`; it made no S3 checkpoint. This
run uses the user's prior local-only bypass, not a gate pass. Retain any GP
failure without silent repair.

## Codomain-only replay freeze, 2026-11-28

The producer exited `0`, printed its completion sentinel, and had empty
stderr. It reported a fixed 16-entry image-x table and 240 tested pairs.
The independently written [replay](REPLAY.gp) uses only the fixed quotient
model `y²=x³−4x`, the producer's public image generator `(434,155)`, and
codomain scalar multiplication. It neither calls `ellisogeny` nor evaluates
the producer's rational map. Frozen SHA-256
`82dd46392d82195fab60792732e30b35b783a81141af7ff8d0e2dbee5b683e91`.
Run once:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_iso16_character_20261128/REPLAY.gp > research/prime_field_100_ideas_20261123/ec_iso16_character_20261128/REPLAY.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_iso16_character_20261128/REPLAY.stderr.txt
```

Capture shell exit in `REPLAY.exit.txt`; require empty stderr and exact
completion sentinel. Same authorized local bypass.

## Post-run premise clarification

The prelaunch theorem prose omitted an explicit injectivity condition on
`ψ|H`. The definition `f(T)=x(ψ(T))` for every nonidentity `T` already
requires no such `T` to map to infinity, so injectivity is implicit; the
result states it explicitly. The fixed order-17 subgroup passes the
injectivity guard because the image generator has order 17. This wording
correction does not change any source, input, cap, or observed check.
