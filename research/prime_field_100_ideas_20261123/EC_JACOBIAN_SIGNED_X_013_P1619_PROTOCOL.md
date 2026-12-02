# EC #13: signed-x relation graph on F1619

Frozen 2026-11-28 before this arm's first execution. This follows the earlier 12-candidate arm, whose five signed relations had ten distinct projected points and full row rank. The revised representation is selected from that structural observation, not from outcomes of the new stream. The user authorized local-only checkpoint bypass earlier; `.resume/RESUME.md` is absent in this checkout. Public synthetic curve only; no cloud or third-party target. `[pcc:unverified]`

## Exact graph criterion

For every cofactor-cleared point H=(x,y) of odd prime order 401, use the canonical vertex Vx=(x,min(y,1619−y)) and sign ε(H)=+1 when y is the canonical root, else −1. Then H=ε(H)Vx in the additive group. A split non-fibre divisor gives an edge e between vertices x1,x2 with signed incidence row `A[e,x1]=ε(H1)`, `A[e,x2]=ε(H2)` (sum if equal), target coefficient `t[e]=−8b`, and constant `c[e]=8a`, all modulo 401. The relation is `A z+t d=c`, where d=log_G(Q).

A target certificate exists precisely when `t` is outside the column span of `A`: equivalently, some edge-weight vector `y` satisfies `yᵀA=0` and `yᵀt≠0`, yielding `d=(yᵀc)/(yᵀt)`. A graph with no repeated vertices is a forest and has independent edge rows, so it cannot provide such a vector. More generally, leaf elimination shows that a forest component has no nonzero left kernel. On a simple cycle, a nonzero left-kernel weighting exists exactly when the product of local transition ratios `−ε(e_previous,v)/ε(e_next,v)` around the cycle is 1 in F401. Additional cycle dependencies may occur in denser components. Even when a dependency exists, its dot product with `t` must be nonzero. These are exact row-graph conditions, not a probabilistic speed claim.

## Frozen public input and work cap

Same certified p=1619 cover coefficients `[1211,1265,102,90]`, E1 `y²=x³+102x²+520x+1198`, #E1=1604, r=401, G=(416,379), Q=(177,1376). Q is supplied by coordinates only to the relation collector. E2 complement K is the first structurally valid E2 rational point in fixed enumeration. Build the natural x-base from every E1 rational point with square x after multiplying by cofactor 4, before viewing candidate outcomes. Charge all setup.

Use one fresh xorshift64 stream with state `0xC0FFE85D`, exactly 20 `a,b` pairs from consecutive `next()%401`, no retries, no candidate prefilter or seed tuning. The expected random-source birthday scale `sqrt(pi·401/2)≈25.1` draws exceeds this 20-candidate cap. Still check every source against all earlier sources; if a direct collision precedes any relation certificate, attribute the scalar to the collision. Print all candidates and failed/censored categories. For each accepted split non-fibre divisor assert exact φ1/φ2 pushforwards, `H1+H2=[8](aG+bQ)`, and subgroup membership. Record number of distinct signed-x vertices, repeated vertex slots, base rank, augmented target rank, prefix and final target solves. A target solution must pass `[d]G=Q`. Any first relation certificate must occur at a strictly earlier trial than the first source collision to qualify under the stated comparison.

Matched same-target rho uses fixed seed `12648734`; charge its cold wall and EC group ops separately. Charge cover/K/base setup, collection, rank, prefix/final solve, and full cold wall for the signed-x arm. Single-run wall figures are diagnostic, with different operation types.

Frozen Rust source `examples/ec100_jacobian_signed_x_013_p1619.rs`, SHA-256 `b8e202ed865878b8bc898dc80753b3a0602ad0d30b35a994d64d08c3d7013389`. One build/run with explicit Rust 1.99.1:

```
RUSTC="$(rustup which rustc --toolchain 1.99.1)" "$(rustup which cargo --toolchain 1.99.1)" build --release --example ec100_jacobian_signed_x_013_p1619 2> research/prime_field_100_ideas_20261123/EC_JACOBIAN_SIGNED_X_013_P1619.stderr.txt
compile_status=$?
if [ "$compile_status" -eq 0 ]; then
  target/release/examples/ec100_jacobian_signed_x_013_p1619 > research/prime_field_100_ideas_20261123/EC_JACOBIAN_SIGNED_X_013_P1619.stdout.txt 2>> research/prime_field_100_ideas_20261123/EC_JACOBIAN_SIGNED_X_013_P1619.stderr.txt
  run_status=$?
else
  run_status=not_started
fi
printf 'compile=%s,run=%s\n' "$compile_status" "$run_status" > research/prime_field_100_ideas_20261123/EC_JACOBIAN_SIGNED_X_013_P1619.exit.txt
```

Require compile/run zero, all 20 candidate records, valid exact assertions and completion sentinel. Preserve any failure raw unchanged and freeze a separate repair if needed.

## Frozen independent qualifier

After the producer completed, freeze PARI/GP source `EC_JACOBIAN_SIGNED_X_013_P1619_VERIFY.gp`, SHA-256 `0bf09f5699536364ab7d72ba83135a33ca8724b5beb5863a858d27e76b024286`. It independently computes all 20 source points from the raw `a,b` pairs and tests uniqueness, then checks all seven accepted source, split-place, cofactor, and signed group equations. It reconstructs the 14 observed signed-x vertices and modular ranks. A known scalar is used only for the final rho point check, never collection. Run `gp -q research/prime_field_100_ideas_20261123/EC_JACOBIAN_SIGNED_X_013_P1619_VERIFY.gp` once, capturing `...VERIFY.stdout.txt`, `...VERIFY.stderr.txt`, and `...VERIFY.exit.txt`. Require GP exit zero, empty stderr, and both completion lines.

## Observed outcome and exact obstruction on this stream

Producer `compile=0,run=0`, 20 candidate records, final sentinel present; stdout SHA-256 `3d2181f92eefcb17d5fa27098781345cac797d630fcdc7e6a5ea74f053c0df12`. There were seven accepted split non-fibre divisors, 13 nonsplit/ramified cases, zero source collisions, zero full fibres and zero projected collapse. The complement was the same E2 point `(1,1075)` with K Mumford `u=[749,1457,1]`, `v=[890,373]`. The signed-x natural base had 188 columns; the seven accepted edges touched 14 distinct x vertices, so the observed graph is a matching. Therefore `A` has seven independent rows, `ker(Aᵀ)=0`, and no target-column pivot can exist from these seven rows for any target coefficients. Measured base and target-augmented ranks were both seven, and every prefix/final solve returned `None`. This is an exact conditional obstruction for this capped stream, not an obstruction to the coset construction at other seeds or larger candidate budgets.

The independent GP qualifier exited 0 with empty stderr, recomputed all 20 source points as distinct, checked all seven signed group identities, and found 14 observed x vertices with ranks 7 and 7. Verifier stdout SHA-256 `a7e45b971d6def4dcb10fb9385b2b2204b03ed9b21fb0735e96afe5d0c744e95`. It checked `[375]G=Q` separately for the matched rho arm. The rho scalar was never an input to relation collection.

Cold diagnostic times in nanoseconds: cover/K/base setup 1,328,375; collection 259,292; rank 22,667; prefix/final solve 32,459; full arm 1,724,791. Matched same-target rho returned and verified scalar 375 in 847 reported EC group ops and 96,792 ns. The one-run wall times count different operations and do not establish an asymptotic comparison. To pursue a future pivot, a candidate schedule must produce a signed incidence dependence with nonzero target dot product before a direct source collision, while charging all source/cover/map evaluations used to find those candidates. The present 20-candidate result cannot be rescued by post hoc factor-base relabeling: its 14 distinct x vertices give independent rows under this natural quotient.
