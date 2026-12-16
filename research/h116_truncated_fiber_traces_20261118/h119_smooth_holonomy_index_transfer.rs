#[allow(dead_code)]
mod inherited {
    include!("h117_quadratic_trace_holonomy.rs");

    use std::collections::BTreeMap;

    const H119_PROTOCOL: &str = "H119-SMOOTH-HOLONOMY-INDEX-TRANSFER-OOS-001";
    const H119_SEEDS_SHA256: &str =
        "88c7e83328663bb01f9dc4a6f94d8344ce2f0db3c6d87cead224b206b34d7a8f";
    const H119_MASTER_HEX: &str =
        "3bd0ff4a84042fe75cd0643ec56f8775e7a59a70c71de3464f8248fecf93f1db";
    const H119_REPLICATES: u64 = 4096;

    #[derive(Clone, Copy)]
    struct H119Spec {
        slug: &'static str,
        p: u64,
        a: u64,
        b: u64,
        r: u64,
        trace: i64,
        m: u64,
        j: u64,
        nu: u64,
        gx: u64,
        gy: u64,
        ux: u64,
        uy: u64,
    }

    const H119_PANEL: [H119Spec; 4] = [
        H119Spec {
            slug: "h119-599-1-318",
            p: 599,
            a: 1,
            b: 318,
            r: 563,
            trace: 37,
            m: 637,
            j: 346,
            nu: 7,
            gx: 0,
            gy: 133,
            ux: 4,
            uy: 41,
        },
        H119Spec {
            slug: "h119-643-1-84",
            p: 643,
            a: 1,
            b: 84,
            r: 613,
            trace: 31,
            m: 675,
            j: 584,
            nu: 2,
            gx: 1,
            gy: 27,
            ux: 0,
            uy: 148,
        },
        H119Spec {
            slug: "h119-683-1-33",
            p: 683,
            a: 1,
            b: 33,
            r: 653,
            trace: 31,
            m: 715,
            j: 110,
            nu: 2,
            gx: 1,
            gy: 214,
            ux: 2,
            uy: 276,
        },
        H119Spec {
            slug: "h119-691-1-26",
            p: 691,
            a: 1,
            b: 26,
            r: 691,
            trace: 1,
            m: 693,
            j: 305,
            nu: 2,
            gx: 0,
            gy: 59,
            ux: 3,
            uy: 277,
        },
    ];

    #[derive(Clone, Copy, Default)]
    struct H119Stats {
        index_insertions: u64,
        index_lookups: u64,
        factor_divisions: u64,
        crt_components: u64,
        label_comparisons: u64,
        pair_swaps: u64,
        seed_derivations: u64,
        point_checks: u64,
    }

    impl H119Stats {
        fn json(self) -> String {
            format!(
                "{{\"index_insertions\":{},\"index_lookups\":{},\"factor_divisions\":{},\"crt_components\":{},\"label_comparisons\":{},\"pair_swaps\":{},\"seed_derivations\":{},\"point_checks\":{}}}",
                self.index_insertions, self.index_lookups, self.factor_divisions,
                self.crt_components, self.label_comparisons, self.pair_swaps,
                self.seed_derivations, self.point_checks
            )
        }
    }

    #[derive(Clone)]
    struct H119CurveBits {
        spec: H119Spec,
        lsb: Vec<u8>,
        centered: Vec<u8>,
        labels: Vec<u8>,
        phase_lsb: u8,
        phase_centered: u8,
    }

    struct H119Output {
        result: String,
        ledger: String,
        seeds: String,
    }

    fn h119_prime(n: u64) -> bool {
        n >= 2 && (2..).take_while(|d| d * d <= n).all(|d| n % d != 0)
    }

    fn h119_j(curve: Curve, ops: &mut Ops) -> Result<u64, String> {
        let a3 = curve.fp_mul(curve.fp_mul(curve.a, curve.a, ops), curve.a, ops);
        let four_a3 = curve.fp_mul(4 % curve.p, a3, ops);
        let b2 = curve.fp_mul(curve.b, curve.b, ops);
        let denominator = curve.fp_add(four_a3, curve.fp_mul(27 % curve.p, b2, ops), ops);
        Ok(curve.fp_mul(
            curve.fp_mul(1728 % curve.p, four_a3, ops),
            curve.fp_inv(denominator, ops)?,
            ops,
        ))
    }

    fn h119_master() -> Result<[u8; 32], String> {
        let mut out = [0_u8; 32];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = u8::from_str_radix(&H119_MASTER_HEX[2 * i..2 * i + 2], 16)
                .map_err(|error| error.to_string())?;
        }
        Ok(out)
    }

    fn h119_child(domain: &str, master: &[u8; 32], replicate: u64, slug: &str) -> u64 {
        let mut bytes = Vec::new();
        bytes.extend_from_slice(domain.as_bytes());
        bytes.push(0);
        bytes.extend_from_slice(master);
        bytes.extend_from_slice(&replicate.to_be_bytes());
        bytes.extend_from_slice(&(slug.len() as u16).to_be_bytes());
        bytes.extend_from_slice(slug.as_bytes());
        u64::from_be_bytes(
            sha256_impl::sha256(&bytes)[..8]
                .try_into()
                .expect("eight bytes"),
        )
    }

    fn h119_splitmix(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    fn h119_signed_bit(curve: Curve, h: Pt, ops: &mut Ops) -> Result<u8, String> {
        match h {
            Pt::A { y, .. } if y.a == 0 && y.b != 0 => Ok(u8::from(curve.legendre(y.b, ops) == -1)),
            _ => Err("H119 oriented control requires nonzero pure anti-fixed y".to_string()),
        }
    }

    fn h119_index_table(
        curve: Curve,
        u: Pt,
        m: u64,
        ops: &mut Ops,
        stats: &mut H119Stats,
    ) -> Result<BTreeMap<Pt, u64>, String> {
        let mut table = BTreeMap::new();
        let mut point = Pt::O;
        for index in 0..m {
            if table.insert(point, index).is_some() {
                return Err("H119 canonical generator repeats early".to_string());
            }
            stats.index_insertions += 1;
            point = curve.add(point, u, ops)?;
        }
        if point != Pt::O || table.len() as u64 != m {
            return Err("H119 index table has wrong order".to_string());
        }
        Ok(table)
    }

    fn h119_alt_basis(curve: Curve, ops: &mut Ops) -> Result<(u64, u64), String> {
        for nu2 in 2..curve.p {
            if nu2 == curve.nu || curve.legendre(nu2, ops) != -1 {
                continue;
            }
            let ratio = curve.fp_mul(nu2, curve.fp_inv(curve.nu, ops)?, ops);
            for lambda in 1..curve.p {
                if curve.fp_mul(lambda, lambda, ops) == ratio {
                    return Ok((nu2, lambda));
                }
            }
        }
        Err("H119 no alternative quadratic basis".to_string())
    }

    fn h119_select(
        curve: Curve,
        q: Pt,
        r: u64,
        anti: &[Pt],
        ops: &mut Ops,
    ) -> Result<(Pt, Pt), String> {
        let rational = curve.mul((r + 1) / 2, q, ops)?;
        let mut best: Option<([u64; 4], Pt, Pt)> = None;
        let mut rational_count = 0_u64;
        for &t in anti {
            let point = curve.add(rational, t, ops)?;
            let trace = curve.add(point, curve.frob(point), ops)?;
            if trace != q {
                return Err("H119 complete trace-fiber identity".to_string());
            }
            let h = curve.sub(curve.frob(point), point, ops)?;
            if h != curve.mul(2, curve.neg(t), ops)? {
                return Err("H119 relative holonomy identity".to_string());
            }
            if point == rational {
                rational_count += 1;
                continue;
            }
            let key = tuple(point)?;
            if best.map_or(true, |old| key < old.0) {
                best = Some((key, point, h));
            }
        }
        if rational_count != 1 {
            return Err("H119 trace fiber has wrong rational-section count".to_string());
        }
        let (_, selected, h) = best.ok_or("H119 empty nonrational trace fiber")?;
        if h == Pt::O {
            return Err("H119 selected zero holonomy".to_string());
        }
        Ok((selected, h))
    }

    fn h119_score(curves: &[H119CurveBits], centered: bool, stats: &mut H119Stats) -> (u64, u64) {
        let mut matches = 0_u64;
        let mut total = 0_u64;
        for curve in curves {
            let bits = if centered {
                &curve.centered
            } else {
                &curve.lsb
            };
            let phase = if centered {
                curve.phase_centered
            } else {
                curve.phase_lsb
            };
            for d in 2..curve.spec.r - 1 {
                matches +=
                    u64::from((bits[(d - 1) as usize] ^ phase) == curve.labels[(d - 1) as usize]);
                total += 1;
            }
        }
        stats.label_comparisons += total;
        let excess = (2_i64 * matches as i64 - total as i64).unsigned_abs();
        (matches, excess * excess)
    }

    fn h119_null_score(
        curves: &[H119CurveBits],
        centered: bool,
        master: &[u8; 32],
        replicate: u64,
        stats: &mut H119Stats,
        receipt: &mut String,
    ) -> (u64, u64) {
        let mut matches = 0_u64;
        let mut total = 0_u64;
        for curve in curves {
            let bits = if centered {
                &curve.centered
            } else {
                &curve.lsb
            };
            let phase = if centered {
                curve.phase_centered
            } else {
                curve.phase_lsb
            };
            let seed = h119_child(
                "h119-smooth-holonomy-index-transfer/pair-null/v1",
                master,
                replicate,
                curve.spec.slug,
            );
            if !centered {
                receipt.push_str(&format!(
                    "pair-null\t{replicate}\t{}\t{seed}\t-\n",
                    curve.spec.slug
                ));
                stats.seed_derivations += 1;
            }
            let mut state = seed;
            for d in 2..=(curve.spec.r - 1) / 2 {
                let partner = curve.spec.r - d;
                let swap = h119_splitmix(&mut state) & 1 == 1;
                let left = if swap {
                    bits[(partner - 1) as usize]
                } else {
                    bits[(d - 1) as usize]
                };
                let right = if swap {
                    bits[(d - 1) as usize]
                } else {
                    bits[(partner - 1) as usize]
                };
                matches += u64::from((left ^ phase) == curve.labels[(d - 1) as usize]);
                matches += u64::from((right ^ phase) == curve.labels[(partner - 1) as usize]);
                total += 2;
                if !centered {
                    stats.pair_swaps += u64::from(swap);
                }
            }
        }
        stats.label_comparisons += total;
        let excess = (2_i64 * matches as i64 - total as i64).unsigned_abs();
        (matches, excess * excess)
    }

    fn h119_placebo(bits: &[u8], r: u64, offset: usize) -> Vec<u8> {
        let first: Vec<u8> = (2..=(r - 1) / 2).map(|d| bits[(d - 1) as usize]).collect();
        let mut out = bits.to_vec();
        let pairs = first.len();
        for (i, d) in (2..=(r - 1) / 2).enumerate() {
            let value = first[(i + offset) % pairs];
            out[(d - 1) as usize] = value;
            out[(r - d - 1) as usize] = 1 - value;
        }
        out
    }

    fn h119_mod_inverse(value: u64, modulus: u64) -> Option<u64> {
        let (mut old_r, mut r) = (value as i128, modulus as i128);
        let (mut old_s, mut s) = (1_i128, 0_i128);
        while r != 0 {
            let q = old_r / r;
            (old_r, r) = (r, old_r - q * r);
            (old_s, s) = (s, old_s - q * s);
        }
        (old_r == 1).then_some(old_s.rem_euclid(modulus as i128) as u64)
    }

    fn h119_execute(seeds_path: &Path) -> Result<H119Output, String> {
        if file_hash(seeds_path)? != H119_SEEDS_SHA256 {
            return Err("H119 frozen seed-manifest hash mismatch".to_string());
        }
        let master = h119_master()?;
        let mut ledger = String::from("slug\td\tqx\tqy\trx\try\tsx0\tsx1\tsy0\tsy1\th\tindex\tlsb\tcentered\tsigned_control\tx_control\talt_index\taffine_d_hat\taffine_point_check\tspectrum_sha256\n");
        let mut receipt = String::from("kind\treplicate\tslug\tseed\toffset\n");
        let mut setup_ops = Ops::default();
        let mut input_ops = Ops::default();
        let mut query_ops = Ops::default();
        let mut stats = H119Stats::default();
        let mut curves = Vec::new();
        let mut curve_json = Vec::new();
        let mut selector_mismatches = 0_u64;
        let mut index_negation_mismatches = 0_u64;
        let mut lsb_pair_mismatches = 0_u64;
        let mut centered_pair_mismatches = 0_u64;
        let mut signed_pair_mismatches = 0_u64;
        let mut x_pair_mismatches = 0_u64;
        let mut basis_mismatches = 0_u64;
        let mut spectrum_checks = 0_u64;
        let mut affine_matches = 0_u64;
        let mut affine_total = 0_u64;

        for spec in H119_PANEL {
            if !h119_prime(spec.p)
                || !h119_prime(spec.r)
                || spec.p % 4 != 3
                || spec.m != (spec.p as i64 + 1 + spec.trace) as u64
            {
                return Err(format!("{} frozen structural identity", spec.slug));
            }
            let curve = Curve {
                p: spec.p,
                a: spec.a,
                b: spec.b,
                nu: spec.nu,
            };
            let mut local_setup = Ops::default();
            if least_nonsquare(spec.p)? != spec.nu || h119_j(curve, &mut local_setup)? != spec.j {
                return Err(format!("{} frozen field/j invariant", spec.slug));
            }
            let base = curve.base_points(&mut local_setup);
            let generator = Pt::A {
                x: F2 { a: spec.gx, b: 0 },
                y: F2 { a: spec.gy, b: 0 },
            };
            if base.len() as u64 != spec.r
                || base.iter().copied().filter(|p| *p != Pt::O).min() != Some(generator)
                || curve.mul(spec.r, generator, &mut local_setup)? != Pt::O
            {
                return Err(format!("{} base group/generator", spec.slug));
            }
            let anti = curve.anti_fixed(&mut local_setup)?;
            let u = Pt::A {
                x: F2 { a: spec.ux, b: 0 },
                y: F2 { a: 0, b: spec.uy },
            };
            if anti.len() as u64 != spec.m || !anti.contains(&u) {
                return Err(format!("{} anti-fixed group/generator", spec.slug));
            }
            let table = h119_index_table(curve, u, spec.m, &mut local_setup, &mut stats)?;
            let spectrum = table
                .keys()
                .map(|p| point_text(*p))
                .collect::<Vec<_>>()
                .join("\n");
            let spectrum_sha = sha_hex(spectrum.as_bytes());
            let (_alt_nu, lambda) = h119_alt_basis(curve, &mut local_setup)?;
            let lambda_inv = curve.fp_inv(lambda, &mut local_setup)?;
            stats.factor_divisions += spec.m;
            stats.crt_components += match spec.m {
                637 | 675 => 2,
                _ => 3,
            };

            let mut lsb = Vec::new();
            let mut centered = Vec::new();
            let mut signed = Vec::new();
            let mut x_control = Vec::new();
            let mut labels = Vec::new();
            let mut selections = Vec::new();
            let mut indices = Vec::new();
            let mut holonomies = Vec::new();
            let mut rows = Vec::new();
            for d in 1..spec.r {
                let q = curve.mul(d, generator, &mut input_ops)?;
                let rational = curve.mul((spec.r + 1) / 2, q, &mut query_ops)?;
                let (selected, h) = h119_select(curve, q, spec.r, &anti, &mut query_ops)?;
                let index = *table
                    .get(&h)
                    .ok_or("H119 holonomy absent from index table")?;
                stats.index_lookups += 1;
                let bit_lsb = (index & 1) as u8;
                let bit_centered = u8::from(index > spec.m / 2);
                let bit_signed = h119_signed_bit(curve, h, &mut query_ops)?;
                let bit_x = holonomy_bit(curve, h, &mut query_ops)?;
                let Pt::A { y: hy, .. } = h else {
                    return Err("H119 zero holonomy".to_string());
                };
                let alt_coefficient = curve.fp_mul(hy.b, lambda_inv, &mut query_ops);
                let reconstructed = curve.fp_mul(alt_coefficient, lambda, &mut query_ops);
                let alt_h = match h {
                    Pt::A { x, .. } => Pt::A {
                        x,
                        y: F2 {
                            a: 0,
                            b: reconstructed,
                        },
                    },
                    Pt::O => Pt::O,
                };
                let alt_index = *table
                    .get(&alt_h)
                    .ok_or("H119 alternate-basis holonomy absent")?;
                stats.index_lookups += 1;
                basis_mismatches += u64::from(alt_index != index);
                spectrum_checks += 1;
                rows.push((
                    d,
                    q,
                    rational,
                    selected,
                    h,
                    index,
                    bit_lsb,
                    bit_centered,
                    bit_signed,
                    bit_x,
                    alt_index,
                ));
                lsb.push(bit_lsb);
                centered.push(bit_centered);
                signed.push(bit_signed);
                x_control.push(bit_x);
                labels.push((d & 1) as u8);
                selections.push(selected);
                indices.push(index);
                holonomies.push(h);
            }
            let phase_lsb = lsb[0] ^ 1;
            let phase_centered = centered[0] ^ 1;
            for d in 1..=(spec.r - 1) / 2 {
                let left = (d - 1) as usize;
                let right = (spec.r - d - 1) as usize;
                selector_mismatches += u64::from(selections[right] != curve.neg(selections[left]));
                index_negation_mismatches += u64::from(indices[right] != spec.m - indices[left]);
                lsb_pair_mismatches += u64::from(lsb[right] != 1 - lsb[left]);
                centered_pair_mismatches += u64::from(centered[right] != 1 - centered[left]);
                signed_pair_mismatches += u64::from(signed[right] != 1 - signed[left]);
                x_pair_mismatches += u64::from(x_control[right] != x_control[left]);
                if holonomies[right] != curve.neg(holonomies[left]) {
                    return Err("H119 holonomy pair law".to_string());
                }
            }
            let a1 = indices[0];
            let a2 = indices[1];
            let alpha = (a2 + spec.m - a1) % spec.m;
            let beta = (a1 + spec.m - alpha) % spec.m;
            let alpha_inv = h119_mod_inverse(alpha, spec.m);
            let mut curve_affine_matches = 0_u64;
            for row in rows {
                let (
                    d,
                    q,
                    rational,
                    selected,
                    h,
                    index,
                    bit_lsb,
                    bit_centered,
                    bit_signed,
                    bit_x,
                    alt_index,
                ) = row;
                let d_hat =
                    alpha_inv.map(|inverse| ((index + spec.m - beta) % spec.m * inverse) % spec.m);
                let point_check = if let Some(value) = d_hat {
                    stats.point_checks += 1;
                    value >= 1
                        && value < spec.r
                        && curve.mul(value, generator, &mut query_ops)? == q
                } else {
                    false
                };
                if d >= 3 {
                    affine_total += 1;
                    affine_matches += u64::from(point_check && d_hat == Some(d));
                    curve_affine_matches += u64::from(point_check && d_hat == Some(d));
                }
                let Pt::A { x: qx, y: qy } = q else {
                    return Err("H119 target infinity".to_string());
                };
                let Pt::A { x: rx, y: ry } = rational else {
                    return Err("H119 half infinity".to_string());
                };
                let Pt::A { x: sx, y: sy } = selected else {
                    return Err("H119 selection infinity".to_string());
                };
                ledger.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    spec.slug, d, qx.a, qy.a, rx.a, ry.a, sx.a, sx.b, sy.a, sy.b,
                    point_text(h), index, bit_lsb, bit_centered, bit_signed, bit_x,
                    alt_index, d_hat.map_or_else(|| "-".to_string(), |x| x.to_string()),
                    u8::from(point_check), spectrum_sha));
            }
            let placebo_seed = h119_child(
                "h119-smooth-holonomy-index-transfer/pair-placebo/v1",
                &master,
                u64::MAX,
                spec.slug,
            );
            stats.seed_derivations += 1;
            let pair_count = ((spec.r - 1) / 2 - 1) as usize;
            let offset = 1 + placebo_seed as usize % (pair_count - 1);
            receipt.push_str(&format!(
                "pair-placebo\t-\t{}\t{}\t{}\n",
                spec.slug, placebo_seed, offset
            ));
            let placebo_lsb = h119_placebo(&lsb, spec.r, offset);
            let placebo_centered = h119_placebo(&centered, spec.r, offset);
            let mut local_lsb = 0_u64;
            let mut local_centered = 0_u64;
            let mut local_placebo_lsb = 0_u64;
            let mut local_placebo_centered = 0_u64;
            let mut local_signed0 = 0_u64;
            let mut local_x0 = 0_u64;
            for d in 2..spec.r - 1 {
                let i = (d - 1) as usize;
                local_lsb += u64::from((lsb[i] ^ phase_lsb) == labels[i]);
                local_centered += u64::from((centered[i] ^ phase_centered) == labels[i]);
                local_placebo_lsb += u64::from((placebo_lsb[i] ^ phase_lsb) == labels[i]);
                local_placebo_centered +=
                    u64::from((placebo_centered[i] ^ phase_centered) == labels[i]);
                local_signed0 += u64::from(signed[i] == labels[i]);
                local_x0 += u64::from(x_control[i] == labels[i]);
            }
            let local_total = spec.r - 3;
            curve_json.push(format!("{{\"slug\":\"{}\",\"p\":{},\"r\":{},\"m\":{},\"j\":{},\"nu\":{},\"generator\":\"{},{}\",\"anti_generator\":\"{},{}\",\"spectrum_sha256\":\"{}\",\"phase_lsb\":{},\"phase_centered\":{},\"lsb_matches\":{},\"centered_matches\":{},\"placebo_lsb_matches\":{},\"placebo_centered_matches\":{},\"signed_matches0\":{},\"signed_matches1\":{},\"x_matches0\":{},\"x_matches1\":{},\"affine_alpha\":{},\"affine_beta\":{},\"affine_alpha_unit\":{},\"affine_matches\":{},\"affine_total\":{}}}",
                spec.slug, spec.p, spec.r, spec.m, spec.j, spec.nu, spec.gx, spec.gy,
                spec.ux, spec.uy, spectrum_sha, phase_lsb, phase_centered,
                local_lsb, local_centered, local_placebo_lsb, local_placebo_centered,
                local_signed0, local_total - local_signed0, local_x0, local_total - local_x0,
                alpha, beta, alpha_inv.is_some(), curve_affine_matches, spec.r - 3));
            setup_ops.plus(local_setup);
            curves.push(H119CurveBits {
                spec,
                lsb,
                centered,
                labels,
                phase_lsb,
                phase_centered,
            });
        }
        if selector_mismatches
            + index_negation_mismatches
            + lsb_pair_mismatches
            + centered_pair_mismatches
            + signed_pair_mismatches
            + x_pair_mismatches
            + basis_mismatches
            != 0
        {
            return Err("H119 frozen semantic control mismatch".to_string());
        }
        let (lsb_matches, lsb_excess_sq) = h119_score(&curves, false, &mut stats);
        let (centered_matches, centered_excess_sq) = h119_score(&curves, true, &mut stats);
        let total: u64 = curves.iter().map(|c| c.spec.r - 3).sum();
        let mut lsb_exceedances = 0_u64;
        let mut centered_exceedances = 0_u64;
        for replicate in 0..H119_REPLICATES {
            let (_, excess) =
                h119_null_score(&curves, false, &master, replicate, &mut stats, &mut receipt);
            lsb_exceedances += u64::from(excess >= lsb_excess_sq);
            let (_, excess) =
                h119_null_score(&curves, true, &master, replicate, &mut stats, &mut receipt);
            centered_exceedances += u64::from(excess >= centered_excess_sq);
        }
        let mut signed0 = 0_u64;
        let mut x0 = 0_u64;
        let mut placebo_lsb_matches = 0_u64;
        let mut placebo_centered_matches = 0_u64;
        for curve in &curves {
            let seed = h119_child(
                "h119-smooth-holonomy-index-transfer/pair-placebo/v1",
                &master,
                u64::MAX,
                curve.spec.slug,
            );
            let count = ((curve.spec.r - 1) / 2 - 1) as usize;
            let offset = 1 + seed as usize % (count - 1);
            let pl = h119_placebo(&curve.lsb, curve.spec.r, offset);
            let pc = h119_placebo(&curve.centered, curve.spec.r, offset);
            for d in 2..curve.spec.r - 1 {
                let i = (d - 1) as usize;
                placebo_lsb_matches += u64::from((pl[i] ^ curve.phase_lsb) == curve.labels[i]);
                placebo_centered_matches +=
                    u64::from((pc[i] ^ curve.phase_centered) == curve.labels[i]);
            }
        }
        for line in ledger.lines().skip(1) {
            let fields: Vec<&str> = line.split('\t').collect();
            let d: u64 = fields[1].parse().map_err(|_| "H119 ledger d")?;
            let spec = H119_PANEL
                .iter()
                .find(|s| s.slug == fields[0])
                .ok_or("H119 ledger slug")?;
            if d >= 2 && d < spec.r - 1 {
                let label = (d & 1).to_string();
                signed0 += u64::from(fields[14] == label);
                x0 += u64::from(fields[15] == label);
            }
        }
        let family_pass = {
            let mut nums = [lsb_exceedances + 1, centered_exceedances + 1];
            nums.sort();
            nums[0] * 40 <= 4097 && nums[1] * 20 <= 4097
        };
        let verdict = if family_pass && affine_matches == affine_total {
            "PRIMARY_FAMILY_AND_AFFINE_EXACT"
        } else if family_pass {
            "PRIMARY_FAMILY_ASSOCIATED"
        } else if affine_matches == affine_total {
            "AFFINE_EXACT"
        } else {
            "CALIBRATED_NONEXACT"
        };
        let result = format!("{{\"schema\":\"isogeny-labs/h119-smooth-holonomy-index-transfer-result/v1\",\"protocol_id\":\"{}\",\"verdict\":\"{}\",\"curves\":4,\"candidate_targets\":{},\"affine_targets\":{},\"spectrum_checks\":{},\"selector_negation_mismatches\":{},\"index_negation_mismatches\":{},\"lsb_pair_mismatches\":{},\"centered_pair_mismatches\":{},\"signed_pair_mismatches\":{},\"x_pair_mismatches\":{},\"basis_mismatches\":{},\"lsb_matches\":{},\"lsb_excess_sq\":{},\"lsb_null_exceedances\":{},\"lsb_empirical_p_num\":{},\"lsb_empirical_p_den\":4097,\"centered_matches\":{},\"centered_excess_sq\":{},\"centered_null_exceedances\":{},\"centered_empirical_p_num\":{},\"centered_empirical_p_den\":4097,\"holm_family_pass\":{},\"affine_matches\":{},\"affine_exact\":{},\"signed_matches0\":{},\"signed_matches1\":{},\"x_matches0\":{},\"x_matches1\":{},\"placebo_lsb_matches\":{},\"placebo_centered_matches\":{},\"rational_matches\":{},\"planted_matches\":{},\"setup_ops\":{},\"input_ops\":{},\"query_ops\":{},\"statistics_ops\":{},\"ledger_sha256\":\"{}\",\"seed_streams_sha256\":\"{}\",\"curve_results\":[{}]}}\n",
            H119_PROTOCOL, verdict, total, affine_total, spectrum_checks,
            selector_mismatches, index_negation_mismatches, lsb_pair_mismatches,
            centered_pair_mismatches, signed_pair_mismatches, x_pair_mismatches,
            basis_mismatches, lsb_matches, lsb_excess_sq, lsb_exceedances,
            lsb_exceedances + 1, centered_matches, centered_excess_sq,
            centered_exceedances, centered_exceedances + 1, family_pass,
            affine_matches, affine_matches == affine_total, signed0, total - signed0,
            x0, total - x0, placebo_lsb_matches, placebo_centered_matches,
            total / 2, total, setup_ops.json(), input_ops.json(), query_ops.json(),
            stats.json(), sha_hex(ledger.as_bytes()), sha_hex(receipt.as_bytes()),
            curve_json.join(","));
        Ok(H119Output {
            result,
            ledger,
            seeds: receipt,
        })
    }

    fn h119_selftest() -> Result<(), String> {
        if h119_mod_inverse(17, 43) != Some(38) || h119_mod_inverse(6, 15).is_some() {
            return Err("H119 inverse self-test".to_string());
        }
        let curve = Curve {
            p: 11,
            a: 1,
            b: 6,
            nu: 2,
        };
        let mut ops = Ops::default();
        let anti = curve.anti_fixed(&mut ops)?;
        let u = anti
            .iter()
            .copied()
            .find(|p| *p != Pt::O)
            .ok_or("H119 self-test group")?;
        let mut stats = H119Stats::default();
        let table = h119_index_table(curve, u, anti.len() as u64, &mut ops, &mut stats)?;
        if table.len() != anti.len() || table.get(&curve.neg(u)) != Some(&((anti.len() - 1) as u64))
        {
            return Err("H119 index self-test".to_string());
        }
        println!(
            "h119 smooth holonomy index-transfer selftest: pass order={}",
            anti.len()
        );
        Ok(())
    }

    pub fn h119_entry() -> Result<(), String> {
        let args: Vec<String> = std::env::args().collect();
        match args.get(1).map(String::as_str) {
            Some("--selftest") if args.len() == 2 => h119_selftest(),
            Some("run") if args.len() == 6 => {
                let output = h119_execute(Path::new(&args[2]))?;
                fs::write(&args[3], output.result).map_err(|e| e.to_string())?;
                fs::write(&args[4], output.ledger).map_err(|e| e.to_string())?;
                fs::write(&args[5], output.seeds).map_err(|e| e.to_string())?;
                Ok(())
            }
            _ => Err("usage: h119_smooth_holonomy_index_transfer --selftest | run SEEDS RESULT LEDGER STREAMS".to_string()),
        }
    }
}

fn main() {
    if let Err(error) = inherited::h119_entry() {
        eprintln!("h119 smooth holonomy index-transfer error: {error}");
        std::process::exit(1);
    }
}
