# EC #13: fixed order-greater-than-two E2 complement on F1619

Frozen 2026-11-28 before this run. The certified bielliptic cover has p=1619, C coefficients `[1211,1265,102,90]`, E1 order 1604=4·401, G=(416,379), Q=(177,1376). Fix B=(1,1075) on E2, the deterministic first structurally valid E2 point used in earlier certified controls. Require `[2]B≠O`, K=φ2*(B) nonidentity, φ1_*K=O, and φ2_*K=[2]B≠O. This is the precise condition proving K lies **outside** the whole φ1*E1 image: every φ1*E1 class is killed by φ2_*, while K is not. It avoids the shared 2-torsion intersection identified in `EC_JACOBIAN_TWO_TORSION_013`. Over finite fields all rational points have finite order; “non-torsion” here means order greater than two, not infinite order. Q enters collection only by coordinates. `[pcc:unverified]`

The target source is R=aG+bQ. Form D=φ1*(R)+K and assert valid divisor plus exact quotient identities `φ1_*D=[2]R`, `φ2_*D=[2]B`. For every rational split reduced degree-2 divisor with distinct places P1,P2, assert their E1 images sum to `[2]R`, cofactor-clear by 4 to H1,H2, and assert `H1+H2=[8]R`. Build the natural signed-x factor base before candidates from all E1 rational points whose x has a rational cover preimage; multiply by cofactor 4 and identify ± points at one x vertex with opposite signs. A row `A z+t d=c` over F401 has signed incidences for H1,H2, `t=−8b`, `c=8a`. A relation-derived target pivot exists exactly when there is `y∈ker(Aᵀ)` with `yᵀt≠0`, giving `d=(yᵀc)/(yᵀt)`; any d must pass `[d]G=Q`. A direct collision among source R values also yields d without the coset and takes attribution precedence if it occurs first.

Freeze one fresh xorshift64 stream state `0xB0A1D015` and exactly 24 `(a,b)` pairs from consecutive `next()%401` outputs, no tuning, retry, or prefilter. The 24 cap is below the expected random-source first birthday collision scale `sqrt(pi·401/2)≈25.1` draws, although collisions are possible and all are counted. Print all 24 trials including failures, first direct source collision, first prefix relation certificate, full modular rank and solve. A relation win must be certified at a strictly earlier trial than any direct collision. Charge cover/B/K/base setup, collection including every map and failed candidate, rank, prefix/final solve, and total cold wall. Same-target rho uses seed 12648734, exact point check and reported EC group ops; this is a single-run diagnostic comparator. The known scalar in historical certificates is verifier-only.

Use explicit Rust 1.99.1 and local-only checkpoint bypass previously authorized by the user; `.resume/RESUME.md` remains unavailable here. No cloud or external target. Source hash, command, raw and independent verifier are appended in sequence before their respective runs. Preserve failures in separate receipts.

Frozen source `examples/ec100_jacobian_nontwo_coset_013.rs`, SHA-256 `1f3a9f42dd04900f9f416ee6480e9a69cd07b10055aaf5e23ff29618c50f4d96`. Run once and capture compile/run statuses:

```
RUSTC="$(rustup which rustc --toolchain 1.99.1)" "$(rustup which cargo --toolchain 1.99.1)" build --release --example ec100_jacobian_nontwo_coset_013 2> research/prime_field_100_ideas_20261123/EC_JACOBIAN_NONTWO_013/CONTROL.stderr.txt
compile_status=$?
if [ "$compile_status" -eq 0 ]; then
  target/release/examples/ec100_jacobian_nontwo_coset_013 > research/prime_field_100_ideas_20261123/EC_JACOBIAN_NONTWO_013/CONTROL.stdout.txt 2>> research/prime_field_100_ideas_20261123/EC_JACOBIAN_NONTWO_013/CONTROL.stderr.txt
  run_status=$?
else
  run_status=not_started
fi
printf 'compile=%s,run=%s\n' "$compile_status" "$run_status" > research/prime_field_100_ideas_20261123/EC_JACOBIAN_NONTWO_013/CONTROL.exit.txt
```

Require compile/run zero, all 24 candidate lines, nonzero E2 push of K, exact group assertions, summary plus rho verification and completion sentinel. Preserve an error and amend under a new source/raw path before retrying.

## Post-run signed-source attribution amendment and frozen qualifier

Producer `compile=0,run=0` with stdout SHA-256 `34b20280d965c98d5167ac4a77c7e3416900f7766b66d474e517154e8ded83e0`. It found a target-column pivot at trial 14 and zero **equal** source collisions. Inspection of immutable raw then revealed that trial 10 source `(764,457)` and trial 14 source `(764,1162)` are negatives. This is a direct generic **signed source collision** at the same trial as the relation pivot. The initial producer's hash map counted equality only, so the prior acceptance comparator was incomplete for a signed-x factor base. Amend attribution now, before any independent verifier: a certificate qualifies as earlier than direct collision only if it precedes both exact and negated source coincidences. The frozen result cannot claim such a win. Retain all source/raw unchanged.

Freeze independent GP verifier `VERIFY.gp`, SHA-256 `ff2c711cf514e9c622b8d69b415f7d77abeccc1f5213540a4076bb2e6f9495f9`. It recomputes all 24 source points and scans every earlier pair for equality or negation; replays all ten accepted E1 split/cofactor/signed group identities; reconstructs the signed-x matrix and earliest target pivot; checks rows 10 and 14 cancel base columns; derives scalar from their **source** coefficients `(76+46,397+348)=(122,344)`, namely `d=−122/344=375` in F401, and verifies `[d]G=Q`. Run once as `gp -q research/prime_field_100_ideas_20261123/EC_JACOBIAN_NONTWO_013/VERIFY.gp`, capturing `VERIFY.stdout.txt`, `VERIFY.stderr.txt`, `VERIFY.exit.txt`. Require exit0, empty stderr and completion sentinel. A GP parse failure is a failed verifier even if shell status is zero.

## Verified result, cost and two-row obstruction

GP returned `gp=0`, empty stderr, and completion sentinel. It independently found 24 sources with zero equal pairs and exactly one negated pair, trials 10 and 14; all ten accepted E1 point identities held. Its signed-x matrix had 18 observed vertices, base rank 9 and target-augmented rank 10, with the first pivot at trial 14. Signed-x rows 10 and 14 cancel factor-base columns, but the same two raw source points are negatives, so their coefficients already yield `122G+344Q=O` and `d=375`. This is a valid relation-derived target-column pivot and an exact same-trial direct negation collision; it is not earlier than the corrected generic control. Matched same-target rho independently returned and checked 375 with 847 EC group ops. Its 107,958 ns cold wall is diagnostic against the coset arm's 1,689,917 ns, which includes 1,223,209 ns cover/B/K/base setup, 324,750 ns collection, 28,625 ns rank and 32,916 ns prefix/final solve. No stable speed ratio follows from one run and different operation types. Raw failures: 14 nonsplit/ramified candidates; all 24 candidate records remain in stdout.

GP qualifier stdout SHA-256 `121ef7556a1a7dca5531901545b4818cf7e2e0d68634d5259784568b8fcbbd4b`; stderr is empty (SHA-256 `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855`).

There is a general two-row reason for this attribution. If two signed-x rows from this fixed-degree-2 construction have opposite incidence vectors, their projected sums satisfy `H_{i1}+H_{i2}=−(H_{j1}+H_{j2})`. The checked push identities make these `[8]R_i` and `[8]R_j`. Since 8 is invertible modulo 401, `R_i=−R_j` in the target subgroup. Thus **any two-row target pivot obtained solely by opposite signed-x edges entails a direct signed source collision at the same second row**. A cycle using three or more rows could evade this pairwise obstruction; it still must give nonzero target dot product, appear before all direct ± source collisions, and beat charged setup/collection/solve plus same-target rho. This bounded run did not supply such a cycle.
