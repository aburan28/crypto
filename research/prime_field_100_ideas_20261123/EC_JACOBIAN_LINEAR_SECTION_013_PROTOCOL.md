# EC #13: an explicit Mumford-linear-section falsifier

Frozen 2026-11-28 before this producer's first run. The attached item 13 says: “intersect higher-dimensional Jacobians of hyperelliptic curves over Fp with linear subspaces to find ‘highly split’ divisors that factor entirely over the factor base.” It gives no embedding, defining equations for the subspaces, target-conditioned sampling map, or way to attach known coefficients `(a,b)` to a section point relative to `aG+bQ`. This experiment tests a concrete natural affine-linear family on the certified genus-2 cover; it does not identify the unspecified original family. Public synthetic p=1619/r=401 target only. The prior user-authorized local checkpoint bypass applies; `.resume/RESUME.md` is unavailable. `[pcc:unverified]`

## Explicit section family and exact implication

On the generic reduced degree-2 Mumford chart write `u(t)=t²+u1 t+u0`, `v(t)=v1 t+v0`; the chart lies in affine 4-space with the Jacobian validity equations `u | (g−v²)`. Affine-linear sections are intersections with hyperplanes `a u0+b u1+c v0+d v1+e=0`. Fix the candidate `L=u1−2x0 u0=0`, where `x0` is the rational Weierstrass point used by this repository's certified quintic model `t=1/(x−x0)`. This equation is fixed by the cover, independent of G, Q, and the target scalar.

For a rational split divisor with distinct nonzero roots t1,t2, `u0=t1t2`, `u1=−(t1+t2)`. The section equation gives `1/t1+1/t2=−2x0`. Therefore the original C-coordinates `x_i=x0+1/t_i` satisfy `x1+x2=0`. Since C has equation `y²=F(x²)`, the two ordinates satisfy `y2=±y1`. If equal, the two places are a whole fibre of φ1:C→E1; if opposite, they are a whole fibre of φ2:C→E2. At y=0 both descriptions coincide. Thus **every generic rational split divisor in this explicit linear section is a full quotient fibre**. Its E1 projection is either the tautological `R+R=[2]R` or is killed by the complementary quotient. This class of linear sections cannot produce a non-fibre signed E1 relation even if it yields many split divisors. Exceptional repeated-root or t=0 cases are counted separately, not promoted to relations.

This is a falsifier for the specified candidate section, not all possible projective sections. To instantiate item 13 as an E(Fp) ECDLP algorithm, one still needs an embedding/section rule, an efficient target-dependent intersection or sampler whose output carries known `(a,b)` without solving the original DLP, and a costed map from each admitted split divisor to a non-fibre signed E1 relation with target-column rank. Merely finding a split divisor in J does not supply `(a,b)`.

## Frozen complete bounded search and controls

Certified cover p=1619, C coefficients `[1211,1265,102,90]`; E1 order 1604, r=401, G=(416,379), Q=(177,1376). Search every t1 in Fp\{0}, derive the unique t2 from `L=0` as `−t1/(1+2x0t1)` when defined, retain only t1<t2, and enumerate every rational y1,y2 choice on the quintic. This covers every distinct rational split quadratic u in the section once. Build its exact reduced divisor and independently compare both quotient pushforwards to sums of the two place images. Count whole E1 fibres, whole E2 fibres, overlaps, and any non-fibre divisor; preserve the first witness in each category. A non-fibre result violates the candidate-class proof and stops the run rather than being silently discarded. Charge cover/square-root table setup and complete search wall. The section search receives no Q scalar or `(a,b)` labels. The comparator is same-target E1 rho with seed 12648734, exact scalar point verification, cold wall and reported group ops. No section-solve time is asserted because this candidate section produces no labelled target rows.

Frozen native source `examples/ec100_jacobian_linear_section_013.rs`, SHA-256 `053249bfe837efca03ab86141e2722cc63dfbb16a0bc7785c8e5685aec888593`. Run once with installed Rust 1.99.1, preserve stdout/stderr/exit:

```
RUSTC="$(rustup which rustc --toolchain 1.99.1)" "$(rustup which cargo --toolchain 1.99.1)" build --release --example ec100_jacobian_linear_section_013 2> research/prime_field_100_ideas_20261123/EC_JACOBIAN_LINEAR_SECTION_013.stderr.txt
compile_status=$?
if [ "$compile_status" -eq 0 ]; then
  target/release/examples/ec100_jacobian_linear_section_013 > research/prime_field_100_ideas_20261123/EC_JACOBIAN_LINEAR_SECTION_013.stdout.txt 2>> research/prime_field_100_ideas_20261123/EC_JACOBIAN_LINEAR_SECTION_013.stderr.txt
  run_status=$?
else
  run_status=not_started
fi
printf 'compile=%s,run=%s\n' "$compile_status" "$run_status" > research/prime_field_100_ideas_20261123/EC_JACOBIAN_LINEAR_SECTION_013.exit.txt
```

Acceptance requires compile/run zero, section summary, exact pushforward checks, nonfibre count zero, and completion sentinel. Preserve any failure exactly; a repair needs a new source and receipts.

## Frozen independent GP point qualifier

After producer completion, freeze `EC_JACOBIAN_LINEAR_SECTION_013_VERIFY.gp` SHA-256 `f957cfc2d9eb54480440e8b302389aca5d6d9dd803d730a7da5ffeee1366cbf0`. It separately enumerates the same complete split section using PARI/GP arithmetic in the original C coordinates `x=x0+1/t`, `y=Y'/t³`, checks each point on `C:y²=F(x²)`, and classifies equality of the two φ1 and φ2 quotient images from their defining formulas. It must reproduce all root-pair and divisor counts with zero non-fibre cases. Run once with `gp -q research/prime_field_100_ideas_20261123/EC_JACOBIAN_LINEAR_SECTION_013_VERIFY.gp`, preserving stdout/stderr/exit. Require empty stderr and both completion lines, since GP can return shell exit zero after parse errors.

## Results and disposition

Native producer `compile=0,run=0`, source SHA-256 as frozen; stdout SHA-256 `7722cef817c1752788f211bb5c84dbe18f55c32f8be3d9d574b862123ddf2049`. It found `x0=95`, 808 distinct rational split quadratic root pairs on the section, 385 pairs supporting rational quintic points, and 1540 valid degree-2 divisors after all ordinate choices. Exactly 770 were whole φ1 fibres and 770 whole φ2 fibres; none was a non-fibre divisor. One denominator exception and one repeated-root case were excluded from the stated generic class. First examples are retained in the raw output. Every admitted divisor passed both quotient pushforward checks. Cold cover/square-root setup was 60,042 ns; complete section enumeration and mapping 2,123,500 ns; section cold wall 2,268,875 ns. The same-target rho comparator recovered and verified scalar 375 in 847 reported EC group operations and 140,875 ns cold wall. These are one-run diagnostic times with different work; the section produces no labelled EC relation, so there is no relation rank or solve to charge or compare.

The independently frozen GP qualifier exited 0 with empty stderr. It reproduced 808/385/1540, the 770/770 whole-fibre partition, and zero non-fibre cases by computing original C points and both quotient images directly. GP stdout SHA-256 `ae8967947d2eebbf9d25978c167f48c75e49e36b73013c9dd48be578b2eeacff`.

The exact proof and exhaustive bounded check close **this** natural linear Mumford section as a source of non-fibre E1 relations. They do not disprove arbitrary linear sections in other projective embeddings. The attachment does not name such an embedding or section family, nor a target-labelled sampler; that missing algebraic specification is the next construction gate. Any proposed section must exhibit a split non-fibre divisor with a sound known `(a,b)` relation to `aG+bQ` without using the target scalar, then demonstrate a target-column pivot before direct-source collision while charging section intersection and map costs.
