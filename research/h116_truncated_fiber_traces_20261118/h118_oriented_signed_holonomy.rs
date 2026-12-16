#[allow(dead_code)]
mod inherited {
    include!("h117_quadratic_trace_holonomy.rs");

    const H118_PROTOCOL: &str = "H118-ORIENTED-SIGNED-RELATIVE-HOLONOMY-OOS-001";
    const H118_SEEDS_SHA256: &str =
        "534d50ad7826077361c54a931c283c0f203317138e702eea1587db1a98831807";
    const H118_MASTER_HEX: &str =
        "168c91c2c753383e85b253f938787ceff7a9725e7ae0c4af858e1409c3496ef0";
    const H118_REPLICATES: u64 = 4096;

    #[derive(Clone, Copy)]
    struct H118Spec {
        slug: &'static str,
        p: u64,
        a: u64,
        b: u64,
        r: u64,
        trace: i64,
        gx: u64,
        gy: u64,
        j: u64,
    }

    const H118_PANEL: [H118Spec; 4] = [
        H118Spec {
            slug: "h118-223",
            p: 223,
            a: 1,
            b: 25,
            r: 199,
            trace: 25,
            gx: 0,
            gy: 5,
            j: 181,
        },
        H118Spec {
            slug: "h118-263",
            p: 263,
            a: 1,
            b: 17,
            r: 241,
            trace: 23,
            gx: 0,
            gy: 65,
            j: 91,
        },
        H118Spec {
            slug: "h118-347",
            p: 347,
            a: 1,
            b: 7,
            r: 373,
            trace: -25,
            gx: 1,
            gy: 3,
            j: 228,
        },
        H118Spec {
            slug: "h118-443",
            p: 443,
            a: 1,
            b: 1,
            r: 433,
            trace: 11,
            gx: 0,
            gy: 1,
            j: 323,
        },
    ];

    #[derive(Clone)]
    struct H118CurveBits {
        spec: H118Spec,
        signed: Vec<u8>,
        x_control: Vec<u8>,
        placebo: Vec<u8>,
        labels: Vec<u8>,
    }

    #[derive(Clone, Copy, Default)]
    struct H118Stats {
        label_comparisons: u64,
        polarity_comparisons: u64,
        pair_swaps: u64,
        seed_derivations: u64,
    }

    impl H118Stats {
        fn json(self) -> String {
            format!(
                "{{\"label_comparisons\":{},\"polarity_comparisons\":{},\"pair_swaps\":{},\"seed_derivations\":{}}}",
                self.label_comparisons,
                self.polarity_comparisons,
                self.pair_swaps,
                self.seed_derivations
            )
        }
    }

    struct H118Output {
        result: String,
        ledger: String,
        seeds: String,
    }

    fn h118_prime(n: u64) -> bool {
        if n < 2 {
            return false;
        }
        let mut d = 2_u64;
        while d * d <= n {
            if n % d == 0 {
                return false;
            }
            d += 1;
        }
        true
    }

    fn h118_j_invariant(curve: Curve, ops: &mut Ops) -> Result<u64, String> {
        let a2 = curve.fp_mul(curve.a, curve.a, ops);
        let a3 = curve.fp_mul(a2, curve.a, ops);
        let four_a3 = curve.fp_mul(4 % curve.p, a3, ops);
        let b2 = curve.fp_mul(curve.b, curve.b, ops);
        let twenty_seven_b2 = curve.fp_mul(27 % curve.p, b2, ops);
        let denominator = curve.fp_add(four_a3, twenty_seven_b2, ops);
        if denominator == 0 {
            return Err("H118 singular frozen curve".to_string());
        }
        let numerator = curve.fp_mul(1728 % curve.p, four_a3, ops);
        let inverse = curve.fp_inv(denominator, ops)?;
        Ok(curve.fp_mul(numerator, inverse, ops))
    }

    fn h118_score(bits: &[u8], labels: &[u8], stats: &mut H118Stats) -> Score {
        stats.label_comparisons += bits.len() as u64;
        let matches0 = bits.iter().zip(labels).filter(|(a, b)| a == b).count() as u64;
        let matches1 = bits.len() as u64 - matches0;
        stats.polarity_comparisons += 1;
        let (polarity, matches) = if matches0 >= matches1 {
            (0, matches0)
        } else {
            (1, matches1)
        };
        let excess = (2_i64 * matches as i64 - bits.len() as i64).unsigned_abs();
        Score {
            matches0,
            matches1,
            polarity,
            matches,
            excess_sq: excess * excess,
            exact: matches == bits.len() as u64,
        }
    }

    fn h118_combine(
        curves: &[H118CurveBits],
        which: fn(&H118CurveBits) -> &[u8],
        stats: &mut H118Stats,
    ) -> Score {
        let mut bits = Vec::new();
        let mut labels = Vec::new();
        for curve in curves {
            bits.extend_from_slice(which(curve));
            labels.extend_from_slice(&curve.labels);
        }
        h118_score(&bits, &labels, stats)
    }

    fn h118_master() -> Result<[u8; 32], String> {
        let mut out = [0_u8; 32];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = u8::from_str_radix(&H118_MASTER_HEX[2 * i..2 * i + 2], 16)
                .map_err(|e| e.to_string())?;
        }
        Ok(out)
    }

    fn h118_child(domain: &str, master: &[u8; 32], replicate: u64, slug: &str) -> u64 {
        let mut bytes = Vec::new();
        bytes.extend_from_slice(domain.as_bytes());
        bytes.push(0);
        bytes.extend_from_slice(master);
        bytes.push(0);
        bytes.extend_from_slice(&replicate.to_be_bytes());
        bytes.push(0);
        bytes.extend_from_slice(slug.as_bytes());
        let digest = sha256_impl::sha256(&bytes);
        u64::from_be_bytes(digest[..8].try_into().expect("eight seed bytes"))
    }

    fn h118_alt_nonsquare(curve: Curve, nu: u64, ops: &mut Ops) -> Result<u64, String> {
        for x in 2..curve.p {
            if x != nu && curve.legendre(x, ops) == -1 {
                return Ok(x);
            }
        }
        Err("no alternate nonsquare found".to_string())
    }

    fn h118_signed_bit(curve: Curve, h: Pt, ops: &mut Ops) -> Result<u8, String> {
        match h {
            Pt::O => Ok(0),
            Pt::A { y, .. } => {
                if y.a != 0 {
                    return Err("anti-fixed holonomy y-coordinate has rational part".to_string());
                }
                if y.b == 0 {
                    return Err(
                        "nonzero anti-fixed holonomy has zero oriented coefficient".to_string()
                    );
                }
                Ok(u8::from(curve.legendre(y.b, ops) == -1))
            }
        }
    }

    fn h118_x_bit(curve: Curve, h: Pt, ops: &mut Ops) -> Result<u8, String> {
        holonomy_bit(curve, h, ops)
    }

    fn h118_complete_spectrum(
        curve: Curve,
        anti: &[Pt],
        ops: &mut Ops,
    ) -> Result<(String, String, usize, usize, usize), String> {
        let mut points = Vec::new();
        let mut coefficient_classes = Vec::new();
        let mut signed_ones = 0_usize;
        let mut x_ones = 0_usize;
        let mut zero = 0_usize;
        for &t in anti {
            let h = curve.mul(2, curve.neg(t), ops)?;
            points.push(point_text(h));
            match h {
                Pt::O => {
                    zero += 1;
                    coefficient_classes.push("O".to_string());
                }
                Pt::A { y, .. } => {
                    let bit = h118_signed_bit(curve, h, ops)?;
                    signed_ones += bit as usize;
                    x_ones += h118_x_bit(curve, h, ops)? as usize;
                    coefficient_classes.push(format!("{}:{}", y.b, bit));
                }
            }
        }
        points.sort();
        coefficient_classes.sort();
        Ok((
            sha_hex(points.join("\n").as_bytes()),
            sha_hex(coefficient_classes.join("\n").as_bytes()),
            signed_ones,
            x_ones,
            zero,
        ))
    }

    fn h118_select(
        curve: Curve,
        q: Pt,
        r: u64,
        anti: &[Pt],
        ops: &mut Ops,
    ) -> Result<(Pt, Pt, String), String> {
        let rational = curve.mul((r + 1) / 2, q, ops)?;
        if curve.add(rational, rational, ops)? != q || curve.frob(rational) != rational {
            return Err("H118 rational section identity failed".to_string());
        }
        let mut best: Option<(Pt, [u64; 4])> = None;
        let mut seen = BTreeSet::new();
        let mut spectrum = Vec::new();
        let mut rational_points = 0_usize;
        for &t in anti {
            let p = curve.add(rational, t, ops)?;
            if !seen.insert(p) || curve.add(p, curve.frob(p), ops)? != q {
                return Err("H118 trace-fiber translation check failed".to_string());
            }
            if curve.frob(p) == p {
                rational_points += 1;
                if p != rational {
                    return Err("H118 unexpected rational fiber point".to_string());
                }
            }
            let h = curve.sub(curve.frob(p), p, ops)?;
            let expected = curve.mul(2, curve.neg(t), ops)?;
            if h != expected || curve.frob(h) != curve.neg(h) {
                return Err("H118 relative holonomy identity failed".to_string());
            }
            spectrum.push(point_text(h));
            if p != rational {
                let key = tuple(p)?;
                ops.comparisons += 1;
                if best.as_ref().map(|(_, old)| key < *old).unwrap_or(true) {
                    best = Some((p, key));
                }
            }
        }
        if seen.len() != anti.len() || rational_points != 1 {
            return Err("H118 trace-fiber cardinality check failed".to_string());
        }
        spectrum.sort();
        let selected = best.ok_or("H118 non-rational fiber is empty")?.0;
        let h = curve.sub(curve.frob(selected), selected, ops)?;
        if selected == rational || h == Pt::O {
            return Err("H118 primary selector chose rational point".to_string());
        }
        Ok((selected, h, sha_hex(spectrum.join("\n").as_bytes())))
    }

    fn h118_pair_placebo(bits: &[u8], r: u64, offset: usize) -> Vec<u8> {
        let pairs = ((r - 1) / 2) as usize;
        let mut out = vec![0_u8; bits.len()];
        for i in 0..pairs {
            let source = (i + offset) % pairs;
            let d = i + 1;
            let source_d = source + 1;
            let orientation = bits[source_d - 1];
            out[d - 1] = orientation;
            out[r as usize - d - 1] = 1 - orientation;
        }
        out
    }

    fn h118_pair_null(bits: &[u8], r: u64, seed: u64, stats: &mut H118Stats) -> Vec<u8> {
        let mut out = bits.to_vec();
        let mut state = seed;
        for d in 1..=((r - 1) / 2) as usize {
            stats.pair_swaps += 1;
            if splitmix(&mut state) & 1 == 1 {
                out.swap(d - 1, r as usize - d - 1);
            }
        }
        out
    }

    fn h118_execute(seeds_path: &Path) -> Result<H118Output, String> {
        if H118_SEEDS_SHA256 != "TO_BE_FROZEN" && file_hash(seeds_path)? != H118_SEEDS_SHA256 {
            return Err("H118 frozen seed-manifest hash mismatch".to_string());
        }
        let master = h118_master()?;
        let mut ledger = String::from(
            "slug\td\tqx\tqy\trx\try\tsx0\tsx1\tsy0\tsy1\th\tsigned_bit\tx_bit\talt_raw_bit\talt_corrected_bit\tselected_rational\tspectrum_sha256\tcoefficient_hist_sha256\tspectrum_signed_ones\tspectrum_x_ones\tspectrum_zero\n",
        );
        let mut seed_receipt = String::from("kind\treplicate\tslug\tseed\toffset\n");
        let mut placebo_tail = String::new();
        let mut curves = Vec::new();
        let mut curve_json = Vec::new();
        let mut setup_ops = Ops::default();
        let mut input_ops = Ops::default();
        let mut query_ops = Ops::default();
        let mut stats = H118Stats::default();
        let mut spectrum_checks = 0_u64;
        let mut selector_negation_mismatches = 0_u64;
        let mut bit_complement_mismatches = 0_u64;
        let mut x_pair_mismatches = 0_u64;
        let mut alternate_basis_mismatches = 0_u64;

        for spec in H118_PANEL {
            if spec.p % 4 != 3 || !h118_prime(spec.p) || !h118_prime(spec.r) {
                return Err(format!(
                    "{} frozen primality/congruence mismatch",
                    spec.slug
                ));
            }
            let nu = least_nonsquare(spec.p)?;
            let curve = Curve {
                p: spec.p,
                a: spec.a,
                b: spec.b,
                nu,
            };
            let mut local_setup = Ops::default();
            if h118_j_invariant(curve, &mut local_setup)? != spec.j {
                return Err(format!("{} frozen j-invariant mismatch", spec.slug));
            }
            let base = curve.base_points(&mut local_setup);
            if base.len() as u64 != spec.r {
                return Err(format!("{} base order mismatch", spec.slug));
            }
            let generator = base
                .iter()
                .copied()
                .filter(|p| *p != Pt::O)
                .min()
                .ok_or("H118 no affine generator")?;
            let expected_generator = Pt::A {
                x: F2 { a: spec.gx, b: 0 },
                y: F2 { a: spec.gy, b: 0 },
            };
            if generator != expected_generator
                || curve.mul(spec.r, generator, &mut local_setup)? != Pt::O
            {
                return Err(format!("{} frozen generator mismatch", spec.slug));
            }
            let anti = curve.anti_fixed(&mut local_setup)?;
            let expected_anti = (spec.p as i64 + 1 + spec.trace) as usize;
            if anti.len() != expected_anti || anti.len() % 2 != 1 {
                return Err(format!("{} anti-fixed order mismatch", spec.slug));
            }
            let (
                spectrum_digest,
                coefficient_digest,
                spectrum_signed_ones,
                spectrum_x_ones,
                spectrum_zero,
            ) = h118_complete_spectrum(curve, &anti, &mut local_setup)?;
            if spectrum_zero != 1 {
                return Err("H118 complete spectrum must contain one zero".to_string());
            }
            let alt_lambda = h118_alt_nonsquare(curve, nu, &mut local_setup)?;
            let alt_inv = curve.fp_inv(alt_lambda, &mut local_setup)?;
            let alt_correction = u8::from(curve.legendre(alt_lambda, &mut local_setup) == -1);
            if alt_correction != 1 {
                return Err("H118 alternate basis did not reverse orientation".to_string());
            }

            let mut signed = Vec::new();
            let mut x_control = Vec::new();
            let mut labels = Vec::new();
            let mut selections = Vec::new();
            let mut curve_alt_mismatches = 0_u64;
            for d in 1..spec.r {
                let q = curve.mul(d, generator, &mut input_ops)?;
                let Pt::A { x: qx, y: qy } = q else {
                    return Err("H118 nonzero target is infinity".to_string());
                };
                let rational = curve.mul((spec.r + 1) / 2, q, &mut query_ops)?;
                let Pt::A { x: rx, y: ry } = rational else {
                    return Err("H118 rational half is infinity".to_string());
                };
                let (selected, h, digest) = h118_select(curve, q, spec.r, &anti, &mut query_ops)?;
                if digest != spectrum_digest {
                    return Err("H118 complete spectrum changed with target".to_string());
                }
                spectrum_checks += 1;
                let signed_bit = h118_signed_bit(curve, h, &mut query_ops)?;
                let x_bit = h118_x_bit(curve, h, &mut query_ops)?;
                let Pt::A { y: hy, .. } = h else {
                    return Err("H118 primary holonomy is zero".to_string());
                };
                let alt_coefficient = curve.fp_mul(hy.b, alt_inv, &mut query_ops);
                let alt_raw_bit = u8::from(curve.legendre(alt_coefficient, &mut query_ops) == -1);
                let alt_corrected_bit = alt_raw_bit ^ alt_correction;
                if alt_corrected_bit != signed_bit {
                    alternate_basis_mismatches += 1;
                    curve_alt_mismatches += 1;
                }
                let Pt::A { x: sx, y: sy } = selected else {
                    return Err("H118 selected infinity".to_string());
                };
                ledger.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t0\t{}\t{}\t{}\t{}\t{}\n",
                    spec.slug, d, qx.a, qy.a, rx.a, ry.a, sx.a, sx.b, sy.a, sy.b,
                    point_text(h), signed_bit, x_bit, alt_raw_bit, alt_corrected_bit,
                    spectrum_digest, coefficient_digest, spectrum_signed_ones,
                    spectrum_x_ones, spectrum_zero
                ));
                signed.push(signed_bit);
                x_control.push(x_bit);
                labels.push((d & 1) as u8);
                selections.push(selected);
            }

            let mut curve_selector_mismatches = 0_u64;
            let mut curve_bit_mismatches = 0_u64;
            let mut curve_x_mismatches = 0_u64;
            for d in 1..=((spec.r - 1) / 2) as usize {
                let partner = spec.r as usize - d;
                if selections[partner - 1] != curve.neg(selections[d - 1]) {
                    selector_negation_mismatches += 1;
                    curve_selector_mismatches += 1;
                }
                if signed[partner - 1] != 1 - signed[d - 1] {
                    bit_complement_mismatches += 1;
                    curve_bit_mismatches += 1;
                }
                if x_control[partner - 1] != x_control[d - 1] {
                    x_pair_mismatches += 1;
                    curve_x_mismatches += 1;
                }
            }
            setup_ops.plus(local_setup);
            let placebo_seed = h118_child(
                "h118-oriented-signed-holonomy/pair-placebo/v1",
                &master,
                u64::MAX,
                spec.slug,
            );
            stats.seed_derivations += 1;
            let pair_count = ((spec.r - 1) / 2) as usize;
            let offset = 1 + placebo_seed as usize % (pair_count - 1);
            placebo_tail.push_str(&format!(
                "pair-placebo\t-\t{}\t{}\t{}\n",
                spec.slug, placebo_seed, offset
            ));
            let placebo = h118_pair_placebo(&signed, spec.r, offset);
            let signed_score = h118_score(&signed, &labels, &mut stats);
            let x_score = h118_score(&x_control, &labels, &mut stats);
            let placebo_score = h118_score(&placebo, &labels, &mut stats);
            curve_json.push(format!(
                "{{\"slug\":\"{}\",\"p\":{},\"r\":{},\"nu\":{},\"alt_lambda\":{},\"j\":{},\"anti_fixed\":{},\"spectrum_sha256\":\"{}\",\"coefficient_hist_sha256\":\"{}\",\"spectrum_signed_ones\":{},\"spectrum_x_ones\":{},\"spectrum_zero\":{},\"signed_matches\":{},\"x_control_matches\":{},\"placebo_matches\":{},\"selector_negation_mismatches\":{},\"bit_complement_mismatches\":{},\"x_pair_mismatches\":{},\"alternate_basis_mismatches\":{}}}",
                spec.slug, spec.p, spec.r, nu, alt_lambda, spec.j, anti.len(),
                spectrum_digest, coefficient_digest, spectrum_signed_ones,
                spectrum_x_ones, spectrum_zero, signed_score.matches,
                x_score.matches, placebo_score.matches, curve_selector_mismatches,
                curve_bit_mismatches, curve_x_mismatches, curve_alt_mismatches
            ));
            curves.push(H118CurveBits {
                spec,
                signed,
                x_control,
                placebo,
                labels,
            });
        }

        let primary_score = h118_combine(&curves, |c| &c.signed, &mut stats);
        let x_score = h118_combine(&curves, |c| &c.x_control, &mut stats);
        let placebo_score = h118_combine(&curves, |c| &c.placebo, &mut stats);
        let labels: Vec<u8> = curves
            .iter()
            .flat_map(|c| c.labels.iter().copied())
            .collect();
        let rational_score = h118_score(&vec![0_u8; labels.len()], &labels, &mut stats);
        let planted_score = h118_score(&labels, &labels, &mut stats);
        let mut primary_exceedances = 0_u64;
        for replicate in 0..H118_REPLICATES {
            let mut null_bits = Vec::new();
            let mut null_labels = Vec::new();
            for curve in &curves {
                let seed = h118_child(
                    "h118-oriented-signed-holonomy/pair-null/v1",
                    &master,
                    replicate,
                    curve.spec.slug,
                );
                stats.seed_derivations += 1;
                seed_receipt.push_str(&format!(
                    "pair-null\t{}\t{}\t{}\t-\n",
                    replicate, curve.spec.slug, seed
                ));
                null_bits.extend(h118_pair_null(
                    &curve.signed,
                    curve.spec.r,
                    seed,
                    &mut stats,
                ));
                null_labels.extend_from_slice(&curve.labels);
            }
            if h118_score(&null_bits, &null_labels, &mut stats).excess_sq >= primary_score.excess_sq
            {
                primary_exceedances += 1;
            }
        }
        seed_receipt.push_str(&placebo_tail);

        let targets = labels.len();
        if targets != 1242 || spectrum_checks != 1242 {
            return Err("H118 frozen target count failed".to_string());
        }
        if alternate_basis_mismatches != 0 {
            return Err("H118 alternate-basis correction failed".to_string());
        }
        let pair_law_valid = selector_negation_mismatches == 0
            && bit_complement_mismatches == 0
            && x_pair_mismatches == 0;
        let verdict = if !pair_law_valid {
            "INVALID_PAIR_LAW"
        } else if primary_score.exact {
            "PRIMARY_EXACT"
        } else {
            "CALIBRATED_NONEXACT"
        };
        let ledger_sha = sha_hex(ledger.as_bytes());
        let seed_sha = sha_hex(seed_receipt.as_bytes());
        let result = format!(
            "{{\"schema\":\"isogeny-labs/h118-oriented-signed-holonomy-result/v1\",\"protocol_id\":\"{}\",\"verdict\":\"{}\",\"targets\":{},\"curves\":4,\"spectrum_checks\":{},\"selected_rational\":0,\"selector_negation_mismatches\":{},\"bit_complement_mismatches\":{},\"x_pair_mismatches\":{},\"alternate_basis_mismatches\":{},\"pair_law_valid\":{},\"primary_matches0\":{},\"primary_matches1\":{},\"primary_polarity\":{},\"primary_matches\":{},\"primary_excess_sq\":{},\"primary_exact\":{},\"primary_null_exceedances\":{},\"primary_empirical_p_num\":{},\"primary_empirical_p_den\":4097,\"x_control_matches0\":{},\"x_control_matches1\":{},\"x_control_matches\":{},\"placebo_matches0\":{},\"placebo_matches1\":{},\"placebo_matches\":{},\"rational_control_matches0\":{},\"rational_control_matches1\":{},\"planted_matches\":{},\"setup_ops\":{},\"input_ops\":{},\"query_ops\":{},\"statistics_ops\":{},\"ledger_sha256\":\"{}\",\"seed_streams_sha256\":\"{}\",\"curve_results\":[{}]}}\n",
            H118_PROTOCOL, verdict, targets, spectrum_checks,
            selector_negation_mismatches, bit_complement_mismatches,
            x_pair_mismatches, alternate_basis_mismatches, pair_law_valid,
            primary_score.matches0, primary_score.matches1, primary_score.polarity,
            primary_score.matches, primary_score.excess_sq, primary_score.exact,
            primary_exceedances, primary_exceedances + 1,
            x_score.matches0, x_score.matches1, x_score.matches,
            placebo_score.matches0, placebo_score.matches1, placebo_score.matches,
            rational_score.matches0, rational_score.matches1, planted_score.matches,
            setup_ops.json(), input_ops.json(), query_ops.json(), stats.json(),
            ledger_sha, seed_sha, curve_json.join(",")
        );
        Ok(H118Output {
            result,
            ledger,
            seeds: seed_receipt,
        })
    }

    fn h118_selftest() -> Result<(), String> {
        if sha_hex(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
            return Err("H118 SHA-256 self-test failed".to_string());
        }
        let p = 11;
        let nu = least_nonsquare(p)?;
        let curve = Curve { p, a: 1, b: 6, nu };
        let mut ops = Ops::default();
        let anti = curve.anti_fixed(&mut ops)?;
        let h = anti
            .iter()
            .copied()
            .find(|x| *x != Pt::O)
            .ok_or("H118 no nonzero self-test holonomy")?;
        let b = h118_signed_bit(curve, h, &mut ops)?;
        let nb = h118_signed_bit(curve, curve.neg(h), &mut ops)?;
        if b + nb != 1 || curve.legendre(curve.p - 1, &mut ops) != -1 {
            return Err("H118 oriented sign self-test failed".to_string());
        }
        println!(
            "h118 oriented signed-holonomy selftest: pass anti_fixed={} nu={} bits={}/{}",
            anti.len(),
            nu,
            b,
            nb
        );
        Ok(())
    }

    pub fn h118_entry() -> Result<(), String> {
        let args: Vec<String> = std::env::args().collect();
        match args.as_slice() {
            [_, flag] if flag == "--selftest" => h118_selftest(),
            [_, command, seeds, result, ledger, seed_receipt] if command == "run" => {
                let output = h118_execute(Path::new(seeds))?;
                fs::write(result, output.result.as_bytes()).map_err(|e| e.to_string())?;
                fs::write(ledger, output.ledger.as_bytes()).map_err(|e| e.to_string())?;
                fs::write(seed_receipt, output.seeds.as_bytes()).map_err(|e| e.to_string())?;
                println!(
                    "h118 oriented signed-holonomy: result={} ledger={} seeds={}",
                    sha_hex(output.result.as_bytes()),
                    sha_hex(output.ledger.as_bytes()),
                    sha_hex(output.seeds.as_bytes())
                );
                Ok(())
            }
            _ => Err(
                "usage: h118_oriented_signed_holonomy --selftest | run SEED_MANIFEST RESULT LEDGER SEED_STREAMS"
                    .to_string(),
            ),
        }
    }
}

fn main() {
    if let Err(error) = inherited::h118_entry() {
        eprintln!("h118 oriented signed-holonomy error: {error}");
        std::process::exit(1);
    }
}
