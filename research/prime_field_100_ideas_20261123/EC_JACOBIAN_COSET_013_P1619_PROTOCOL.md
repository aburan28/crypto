# EC #13: capped non-fibre coset slice over F1619

Frozen 2026-11-28 before this producer's first run. This is an independent larger-subgroup follow-up to `EC_JACOBIAN_COSET_013_PROTOCOL.md`, with the same concrete complementary Jacobian coset mechanism and a stricter source-collision control. The only targets are public synthetic EC points. The user previously authorized a local-only checkpoint bypass; `.resume/RESUME.md` is unavailable in this checkout. No cloud, third-party target, or private key is involved. `[pcc:unverified]`

## Fixed instance and streams

Use the already certified V3 public cover at p=1619, C coefficients `[1211,1265,102,90]`, E1 `y²=x³+102x²+520x+1198`, group order 1604=4·401, prime subgroup order r=401, G=(416,379), Q=(177,1376). The known scalar in the old V3 certificate is verification-only and is not supplied to either collector. The new source uses only Q's coordinates. Take the first E2 rational point in the library's enumeration with nonzero `[2]B` and complementary K=φ2*(B) satisfying φ1_*K=0. Charge its construction and the natural factor-base enumeration to cold setup.

Exactly 12 candidate pairs from xorshift64 state `0xC0FFE85C`, with `a=next()%401`, `b=next()%401`; no retries, tuning, or extra candidates. The first source collision expected under generic random mapping is on the scale `sqrt(pi·401/2)≈25.1` draws, so the cap 12 is below that scale. Check every source `aG+bQ` against all earlier source points and report every collision count and first witness. A target certificate qualifies as preceding the generic collision only if it can be formed from accepted rows with trial IDs strictly earlier than the first direct source collision; if a direct collision occurs first, attribute scalar recovery to that collision. The producer prints all 12 attempts, including nonsplit and infinity cases.

For each source R, form `D=φ1*(R)+K`. Require a valid reduced degree-2 split divisor with distinct rational places `P1,P2`; independently assert `φ1_*D=[2]R`, `φ2_*D=[2]B`, and `P1+P2=[2]R`. Cofactor-clear with `[4]` to H1,H2 in order-401 subgroup and assert `H1+H2=[8]R`. Construct the natural factor base before candidates from all E1 rational points with square x; map by `[4]`. A signed row is `log(H1)+log(H2)−8b·log(Q)=8a (mod401)`. Separate split/non-fibre yield, base rank, augmented target rank, and a target solve. Any solved d must satisfy `[d]G=Q` by exact EC arithmetic. Thus the acceptance rule is a verified target column pivot and scalar witness with no earlier direct source collision. Zero or censored rows remain recorded.

Same G,Q direct rho uses frozen seed `12648734` and verifies any output by point multiplication. Report cold cover/K/base setup, candidate collection, modular rank, modular solve, full slice cold wall, and matched same-target rho cold wall and EC group ops separately. These wall measurements are one-run diagnostics, not calibrated cross-method speed ratios.

Source is `examples/ec100_jacobian_coset_slice_013_p1619.rs`, SHA-256 `3490a26bf352d1f3716544c5d6c0245b6f54ad0616f14d77ab1e1cada02d9abf`. Compile/run exactly once with explicit installed Rust 1.99.1 compiler and Cargo; preserve stdout, stderr, exit even on failure:

```
RUSTC="$(rustup which rustc --toolchain 1.99.1)" "$(rustup which cargo --toolchain 1.99.1)" build --release --example ec100_jacobian_coset_slice_013_p1619 2> research/prime_field_100_ideas_20261123/EC_JACOBIAN_COSET_013_P1619.stderr.txt
compile_status=$?
if [ "$compile_status" -eq 0 ]; then
  target/release/examples/ec100_jacobian_coset_slice_013_p1619 > research/prime_field_100_ideas_20261123/EC_JACOBIAN_COSET_013_P1619.stdout.txt 2>> research/prime_field_100_ideas_20261123/EC_JACOBIAN_COSET_013_P1619.stderr.txt
  run_status=$?
else
  run_status=not_started
fi
printf 'compile=%s,run=%s\n' "$compile_status" "$run_status" > research/prime_field_100_ideas_20261123/EC_JACOBIAN_COSET_013_P1619.exit.txt
```

Require compile/run zero, all 12 candidate lines, exact assertion checks, and a completion sentinel. A producer error is a failed attempt and remains in its raw files; a separately frozen repair would use new paths.

## Pre-run source amendment

Before any compile or result, the source was extended to report the earliest relation-certificate trial by solving each accepted-row prefix in trial order. This is needed to compare that trial directly with the first source collision under the stated acceptance rule. The final frozen source SHA-256 is `4a4fd478a308ff0fafb6945d3f296ad02dfb24b9b3d518cd7474752d4ec1eb71`; it supersedes the earlier hash in this protocol. All mathematical inputs, seeds, 12-candidate cap, and matched rho control remain unchanged. Prefix solves are charged to `solve_ns` and `slice_cold_ns`.

## Post-run independent replay protocol

After the frozen producer completed, freeze `EC_JACOBIAN_COSET_013_P1619_VERIFY.gp` SHA-256 `9715a1d58021168788ef99d01598b737b531765cc288aa107b68e417207271b4`. It independently recomputes all 12 source points in GP and tests pairwise uniqueness, then checks the five accepted point equations and cofactor images using GP EC arithmetic. It reconstructs the observed signed-row matrix over F401 and checks base and target-augmented ranks. Its scalar `[375]G=Q` check is verification-only and does not feed either collection or rank. Run once with `gp -q research/prime_field_100_ideas_20261123/EC_JACOBIAN_COSET_013_P1619_VERIFY.gp`, capturing stdout, stderr, and shell exit under `EC_JACOBIAN_COSET_013_P1619_VERIFY.*`. Require empty stderr and both completion lines; GP shell exit alone is insufficient because an earlier GP parser failure returned zero.

## Measured outcome

Producer `compile=0,run=0`; source SHA-256 `4a4fd478a308ff0fafb6945d3f296ad02dfb24b9b3d518cd7474752d4ec1eb71`; raw stdout SHA-256 `17eae2292d886fe7f39619e0668f99d9692fa6bc7dc3bd2e49b7487fda3e1065`. There are exactly 12 candidate lines: 5 accepted split non-fibre rows, 7 nonsplit/ramified, zero infinity, zero source collisions, zero projected collapse and zero full fibres. K was the pullback of E2 point `(1,1075)`, with Mumford `u=[749,1457,1]`, `v=[890,373]`. All accepted point/pushforward assertions held.

The frozen preconstructed base had 376 columns. Five signed rows had base rank 5 and target-augmented rank 5; prefix solver returned `None` throughout and final solver returned `None`. Thus no relation-based scalar certificate exists within this 12-candidate cap. The independent GP verifier exited 0 with empty stderr, checked all 12 source points distinct and all five group identities, and found 10 observed base points with ranks 5 and 5. GP stdout SHA-256 `a623e56650365f0df7ecbece5753a395c21c562ebe0714530b5420081b1b1782`; verifier source SHA-256 appears above. The old certificate's scalar was not given to the collector; matched same-target rho returned 375 and `[375]G=Q` was checked independently.

Cold times in nanoseconds: cover/K/natural-base setup 1,368,583; candidate collection 168,375; modular rank 19,250; prefix/final solve 23,834; full slice 1,670,916. Matched rho was 88,667 ns and reported 847 EC group ops. These are one-run diagnostic wall times with different operation types. The cap intentionally precedes generic source-collision scale, so the negative target-certificate result is specific to this cap, curve, and seed. It neither rules out a relation certificate at larger budgets nor establishes competitive asymptotic cost.
