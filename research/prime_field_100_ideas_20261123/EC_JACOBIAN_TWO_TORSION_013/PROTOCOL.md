# EC #13: two-torsion complementary coset and induced signed-x cycles

Frozen 2026-11-28 before this arm's first run. Certified cover over F1619 with C coefficients `[1211,1265,102,90]`, E1 order 1604=4·401, G=(416,379), Q=(177,1376). The E2 monic quotient is `y²=x³+1265x²+478x+1153`, order 1560. Its one rational affine 2-torsion point is B=(1535,0), from exact cubic root enumeration. Set K=φ2*(B); the run must verify K is nonzero, `[2]K=0`, and φ1_*K=0. If K fails these prerequisites, stop and report that obstruction. Q enters the collector only by its point coordinates. The known scalar in prior certificates is verifier-only.

For source R=aG+bQ, define D(R)=φ1*(R)+K. Since K=−K, `D(−R)=−D(R)` exactly in J. If D(R) is a rational split degree-2 divisor with points P1,P2, its inverse has the hyperelliptic conjugates −P1,−P2. Project and cofactor-clear by 4: the signed-x incidence row for D(−R) is the negative of the row for D(R), while its target coefficient `−8(−b)` and constant `8(−a)` are also negatives. Thus the two-edge signed-x cycle forced by this involution has left-null vector `(1,1)` but target dot product zero. It is a tautological cycle, not a target-column pivot. Additional cross-pair incidences could create another dependency and must be measured rather than ruled out by this pair argument.

Freeze eight source pairs `(a,b)` from consecutive xorshift64 draws with state `0xB0A1D013`, residues modulo 401, and interleave each with `(−a,−b)` modulo 401. Exactly 16 candidates, below the random-source birthday scale `sqrt(pi·401/2)≈25.1`; no retries or tuning. Check all 16 source points for direct collisions, preserve every failed/censored divisor, verify D(−R)=−D(R) for each pair, all quotient pushforwards and signed relation identities. Build the natural signed-x factor base before candidates. Record each pair's split status, row-negation agreement for admitted pairs, graph vertex reuse, exact base/augmented rank, first prefix target certificate, full modular solve and group check. A relation certificate qualifies only before any direct source collision. Charge cover/K/base setup, collection, rank, solve and complete cold wall. Matched same G,Q rho uses seed 12648734 and verifies any scalar. The comparator is diagnostic one-run wall and EC group-op count.

The natural B is chosen from the E2 cubic without inspecting this candidate stream. The schedule is an involution control, not a new section algorithm. The exact theorem above is conditional on K nonzero 2-torsion and generic split divisors; the run tests those hypotheses and measures whether other dependencies appear. Local-only checkpoint bypass was previously authorized; `.resume/RESUME.md` is unavailable. Public synthetic data only. `[pcc:unverified]`

Source SHA, exact command, and acceptance checks will be appended before execution. Preserve any failed attempt unchanged and use new paths for a repair.

## Frozen executable and command

Source `examples/ec100_jacobian_two_torsion_cycle_013.rs`, SHA-256 `b08ab614f45a20661569ee5b1aaee04686c8129efb3bf74313bb38791b1fa1fd`. Run exactly once with explicit Rust 1.99.1 and preserve independent raw streams:

```
RUSTC="$(rustup which rustc --toolchain 1.99.1)" "$(rustup which cargo --toolchain 1.99.1)" build --release --example ec100_jacobian_two_torsion_cycle_013 2> research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/CONTROL.stderr.txt
compile_status=$?
if [ "$compile_status" -eq 0 ]; then
  target/release/examples/ec100_jacobian_two_torsion_cycle_013 > research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/CONTROL.stdout.txt 2>> research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/CONTROL.stderr.txt
  run_status=$?
else
  run_status=not_started
fi
printf 'compile=%s,run=%s\n' "$compile_status" "$run_status" > research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/CONTROL.exit.txt
```

Require compile/run zero, all 16 candidate lines, exact K/order/inverse and quotient assertions, complete row-pair cancellation for admitted inverse pairs, full-rank and target-pivot fields, matched rho verification, and completion sentinel. A prerequisite failure itself is an admitted negative result for this chosen B, not a reason to silently switch B.

## Post-run stronger structural attribution and frozen qualifier

The producer returned no accepted non-fibre row: all eight rational split cases had identical E1 projected points. The prior conditional inverse-pair theorem remains valid, but a stronger obstruction appears for this particular rational E2 2-torsion K. Its Mumford representation is `u=t+605`, `v=0`, supported at `t=1014`. Since `x0=95` and `t=1/(x−x0)`, this is the common Weierstrass point `W=(-95,0)` in original C coordinates. Its E1 and E2 quotient images are respectively the unique rational 2-torsion points `T=(1131,0)` and `B=(1535,0)`. Both pullbacks are the divisor class `[W−∞_C]`, so `K=φ2*(B)=φ1*(T)`. Therefore for **every** E1 source R, `D(R)=φ1*(R)+K=φ1*(R+T)`; whenever its reduced divisor splits rationally, it is a whole E1 fibre, with coincident E1 place images. This proves the fixed-2-torsion coset cannot supply a non-fibre E1 relation, even with a longer source schedule. E2 has just one nonzero rational 2-torsion point on this cover, so there is no alternate rational B of order 2 within this natural family.

Freeze independent PARI/GP verifier `VERIFY.gp`, SHA-256 `ee35bea7e51c1466169232c2cea39672e3ba8163101f11db28c72f914c9bbc78`. It reconstructs both quotient curves, enumerates cubic roots, identifies the common C branch point and Mumford K support, and checks all 401 subgroup translates satisfy `[2](R+T)=[2]R`. Run once as `gp -q research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/VERIFY.gp`, capturing `VERIFY.stdout.txt`, `VERIFY.stderr.txt`, and `VERIFY.exit.txt`. Require empty stderr and both completion lines. This qualifier checks the field/point arithmetic independently of the Rust producer; the divisor-class equality follows from the shared branch-point support in the derivation.

## Observed result and limits

Rust `compile=0,run=0`, all 16 candidates printed; source SHA-256 as frozen, stdout SHA-256 `823a078f24816c36e6b99a189ff2917b3959f71f845a6d65e1ab75af4d6b7813`. The chosen B generated nonzero order-2 K (`u=[605,1]`, `v=[]`), with φ1_*K=0. Eight inverse-pair class checks passed, and all 16 source points were distinct. Eight candidate divisors were nonsplit/ramified; the other eight split but each projected to the same E1 point twice. Thus zero non-fibre rows entered the signed-x matrix, base/augmented ranks were 0/0, and the prefix/final target solves were empty. The lack of admitted two-edge cycles is explained by the stronger shared-2-torsion obstruction above; the conditional pair-cancellation argument itself was not falsified.

Cold diagnostic nanoseconds: cover/K/natural-base setup 1,234,000; collection 209,458; rank 542; solve 375; full arm 1,550,875. Matched same-target rho returned and verified scalar 375 in 847 reported EC group operations and 100,292 ns. Different operation types and one run prevent a stable speed ratio. Independent GP `gp=0`, empty stderr, stdout SHA-256 `662da42052a64960dd0e49fba7656e762bf37593473237bd45edbc5520a107a7`; it confirmed unique rational 2-torsion points on each quotient, branch support x=1524/t=1014, and all 401 doubled-translate identities.

This proves no coefficient-compatible signed-x target pivot can come from **this natural rational E2 2-torsion complement** on the certified cover, regardless of candidate schedule. It does not rule out non-torsion complements or unrelated section families; those require a prospective incidence cycle with target coefficient surviving and all cover/map/source work charged before a generic source collision.

## Urgent pullback-equality audit amendment, frozen before its run

The preceding shared-branch-support argument did **not** by itself establish `φ1*(T)=φ2*(B)`: both maps pull back full fibres, including multiplicities and basepoint corrections. Consequently the universal `D(R)=φ1*(R+T)` conclusion above is **suspended pending the direct divisor-class audit** below. The prior producer and GP receipts are retained unchanged. The earlier GP `[2](R+T)=[2]R` check is tautological for 2-torsion T and is not evidence for pullback equality.

Freeze native auditor `examples/ec100_jacobian_two_torsion_pullback_verify_013.rs`, SHA-256 `6f904b0a1345442021fea27487a58f8796d9a0d4871308c84e634e32cd7d09ff`. It prints actual Mumford `φ1*(T)` and `φ2*(B)` using the certified cover maps, compares the classes, and checks `φ1*(R)+φ2*(B)` versus `φ1*(R+T)` for all 401 subgroup sources R=aG. It separately checks `φ1*(R)+φ1*(T)=φ1*(R+T)` to isolate map-homomorphism failures. No equality is asserted in advance; any mismatch is preserved and the universal theorem must be corrected. Run once with explicit Rust 1.99.1, capturing new `PULLBACK_AUDIT.stdout.txt`, `.stderr.txt`, `.exit.txt`; require compile/run zero, both classes, counts summing to 401, and completion sentinel.

```
RUSTC="$(rustup which rustc --toolchain 1.99.1)" "$(rustup which cargo --toolchain 1.99.1)" build --release --example ec100_jacobian_two_torsion_pullback_verify_013 2> research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/PULLBACK_AUDIT.stderr.txt
compile_status=$?
if [ "$compile_status" -eq 0 ]; then
  target/release/examples/ec100_jacobian_two_torsion_pullback_verify_013 > research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/PULLBACK_AUDIT.stdout.txt 2>> research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/PULLBACK_AUDIT.stderr.txt
  run_status=$?
else
  run_status=not_started
fi
printf 'compile=%s,run=%s\n' "$compile_status" "$run_status" > research/prime_field_100_ideas_20261123/EC_JACOBIAN_TWO_TORSION_013/PULLBACK_AUDIT.exit.txt
```

## Pullback audit result and corrected proof

The frozen auditor returned `compile=0,run=0`; stdout SHA-256 `cb0020df46c0345b65b1c4a479125d9460c970127f055aa4f1308a325eef308c`. It computed `φ1*(T)` and `φ2*(B)` independently through the actual cover maps. Both are the same nonidentity Mumford class `u=[605,1]`, `v=[]`. It then checked all 401 source points `R=aG`: the divisor identity `φ1*(R)+φ2*(B)=φ1*(R+T)` held 401/401, and the φ1 pullback homomorphism check held 401/401. Thus the suspended universal conclusion is restored with the missing equality now directly established; the earlier branch-image observation alone was insufficient.

The divisor identity can also be written without relying on the audit code. The quotient 2-torsion points T and B each have the same **full** fibre on C: the two rational Weierstrass points `W_+=(x0,0)` and `W_−=(-x0,0)` over their respective x-coordinates. The quintic model chooses `W_+` as `∞_C`, so the pullback of either point class is `[W_++W_−−2∞_C]=[W_−−∞_C]`. In the quintic coordinate `t=1/(x−x0)`, `W_−` has t=1014, hence reduced Mumford `u=t−1014=t+605`, `v=0`. This accounts for the equality of both actual pullbacks, including the full fibres and basepoint corrections. The group-homomorphism property of pullback then gives `D(R)=φ1*(R+T)` for all R. The earlier GP check of doubled E1 translates is retained as a field/group sanity check only; it was never a substitute for this divisor-class equality.
