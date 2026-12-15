#[allow(dead_code)]
mod inherited {
    include!("h117_quadratic_trace_holonomy_verify.rs");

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
    struct H118Row {
        slug: String,
        d: u64,
        qx: u64,
        qy: u64,
        rx: u64,
        ry: u64,
        selected: [u64; 4],
        h: Point,
        signed_bit: u8,
        x_bit: u8,
        alt_raw_bit: u8,
        alt_corrected_bit: u8,
        selected_rational: bool,
        spectrum: String,
        coefficient_hist: String,
        spectrum_signed_ones: u64,
        spectrum_x_ones: u64,
        spectrum_zero: u64,
    }

    #[derive(Clone)]
    struct H118CurveBits {
        spec: H118Spec,
        signed: Vec<u8>,
        x: Vec<u8>,
        placebo: Vec<u8>,
        labels: Vec<u8>,
    }

    fn h118_parse_rows(text: &str) -> Result<Vec<H118Row>, String> {
        let mut lines = text.lines();
        if lines.next() != Some("slug\td\tqx\tqy\trx\try\tsx0\tsx1\tsy0\tsy1\th\tsigned_bit\tx_bit\talt_raw_bit\talt_corrected_bit\tselected_rational\tspectrum_sha256\tcoefficient_hist_sha256\tspectrum_signed_ones\tspectrum_x_ones\tspectrum_zero") {
            return Err("H118 ledger header mismatch".to_string());
        }
        let mut out = Vec::new();
        for line in lines {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() != 21 {
                return Err("H118 ledger field count mismatch".to_string());
            }
            let n = |i: usize| {
                f[i].parse::<u64>()
                    .map_err(|_| format!("H118 bad number field {i}"))
            };
            out.push(H118Row {
                slug: f[0].to_string(),
                d: n(1)?,
                qx: n(2)?,
                qy: n(3)?,
                rx: n(4)?,
                ry: n(5)?,
                selected: [n(6)?, n(7)?, n(8)?, n(9)?],
                h: parse_point(f[10])?,
                signed_bit: n(11)? as u8,
                x_bit: n(12)? as u8,
                alt_raw_bit: n(13)? as u8,
                alt_corrected_bit: n(14)? as u8,
                selected_rational: n(15)? == 1,
                spectrum: f[16].to_string(),
                coefficient_hist: f[17].to_string(),
                spectrum_signed_ones: n(18)?,
                spectrum_x_ones: n(19)?,
                spectrum_zero: n(20)?,
            });
        }
        Ok(out)
    }

    fn h118_signed_bit(model: Model, h: Point) -> Result<u8, String> {
        match h {
            Point::Zero => Ok(0),
            Point::Finite(_, Quad(y0, y1)) => {
                if y0 != 0 {
                    return Err("H118 verifier holonomy y rational part".to_string());
                }
                if y1 == 0 {
                    return Err("H118 verifier zero oriented coefficient".to_string());
                }
                Ok(u8::from(model.legendre(y1) == -1))
            }
        }
    }

    fn h118_complete(
        model: Model,
        anti: &[Point],
    ) -> Result<(String, String, u64, u64, u64), String> {
        let mut points = Vec::new();
        let mut coefficients = Vec::new();
        let mut signed_ones = 0_u64;
        let mut x_ones = 0_u64;
        let mut zero = 0_u64;
        for &t in anti {
            let h = model.add(model.neg(t), model.neg(t))?;
            points.push(point_text(h));
            match h {
                Point::Zero => {
                    zero += 1;
                    coefficients.push("O".to_string());
                }
                Point::Finite(_, Quad(_, y1)) => {
                    let b = h118_signed_bit(model, h)?;
                    signed_ones += b as u64;
                    x_ones += bit(model, h)? as u64;
                    coefficients.push(format!("{y1}:{b}"));
                }
            }
        }
        points.sort();
        coefficients.sort();
        Ok((
            sha_hex(points.join("\n").as_bytes()),
            sha_hex(coefficients.join("\n").as_bytes()),
            signed_ones,
            x_ones,
            zero,
        ))
    }

    fn h118_select(
        model: Model,
        q: Point,
        r: u64,
        anti: &[Point],
        steps: &mut u64,
    ) -> Result<(Point, Point, String), String> {
        let rational = model.repeated((r + 1) / 2, q, steps)?;
        let mut best: Option<([u64; 4], Point)> = None;
        let mut spectrum = Vec::new();
        let mut seen = BTreeSet::new();
        let mut rational_count = 0_usize;
        for &t in anti {
            let p = model.add(rational, t)?;
            if !seen.insert(p) || model.add(p, model.frob(p))? != q {
                return Err("H118 verifier trace fiber mismatch".to_string());
            }
            if model.frob(p) == p {
                rational_count += 1;
                if p != rational {
                    return Err("H118 verifier unexpected rational point".to_string());
                }
            }
            let h = model.sub(model.frob(p), p)?;
            spectrum.push(point_text(h));
            if p != rational {
                let Point::Finite(Quad(x0, x1), Quad(y0, y1)) = p else {
                    return Err("H118 verifier non-rational infinity".to_string());
                };
                let key = [x0, x1, y0, y1];
                if best.as_ref().map(|x| key < x.0).unwrap_or(true) {
                    best = Some((key, p));
                }
            }
        }
        if rational_count != 1 {
            return Err("H118 verifier rational count mismatch".to_string());
        }
        spectrum.sort();
        let selected = best.ok_or("H118 verifier empty non-rational fiber")?.1;
        let h = model.sub(model.frob(selected), selected)?;
        if h == Point::Zero {
            return Err("H118 verifier selected zero holonomy".to_string());
        }
        Ok((selected, h, sha_hex(spectrum.join("\n").as_bytes())))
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
        u64::from_be_bytes(
            sha256_impl::sha256(&bytes)[..8]
                .try_into()
                .expect("eight bytes"),
        )
    }

    fn h118_alt_nonsquare(model: Model, nu: u64) -> Result<u64, String> {
        (2..model.p)
            .find(|x| *x != nu && model.legendre(*x) == -1)
            .ok_or("H118 verifier no alternate nonsquare".to_string())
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

    fn h118_pair_null(bits: &[u8], r: u64, seed: u64) -> Vec<u8> {
        let mut out = bits.to_vec();
        let mut state = seed;
        for d in 1..=((r - 1) / 2) as usize {
            if splitmix(&mut state) & 1 == 1 {
                out.swap(d - 1, r as usize - d - 1);
            }
        }
        out
    }

    fn h118_matches0(bits: &[u8], labels: &[u8]) -> u64 {
        bits.iter().zip(labels).filter(|(a, b)| a == b).count() as u64
    }

    fn h118_json_bool(text: &str, key: &str) -> Result<bool, String> {
        let needle = format!("\"{key}\":");
        let at = text
            .find(&needle)
            .ok_or_else(|| format!("missing result key {key}"))?
            + needle.len();
        if text[at..].starts_with("true") {
            Ok(true)
        } else if text[at..].starts_with("false") {
            Ok(false)
        } else {
            Err(format!("bad result boolean {key}"))
        }
    }

    fn h118_j_invariant(model: Model) -> Result<u64, String> {
        let a3 = model.fmul(model.fmul(model.a, model.a), model.a);
        let four_a3 = model.fmul(4 % model.p, a3);
        let twenty_seven_b2 = model.fmul(27 % model.p, model.fmul(model.b, model.b));
        let denominator = model.fadd(four_a3, twenty_seven_b2);
        if denominator == 0 {
            return Err("H118 verifier singular frozen curve".to_string());
        }
        Ok(model.fmul(
            model.fmul(1728 % model.p, four_a3),
            model.finv(denominator)?,
        ))
    }

    fn h118_verify(
        seeds: &Path,
        result: &Path,
        ledger: &Path,
        receipt: &Path,
    ) -> Result<(), String> {
        if H118_SEEDS_SHA256 != "TO_BE_FROZEN" && file_hash(seeds)? != H118_SEEDS_SHA256 {
            return Err("H118 verifier seed manifest mismatch".to_string());
        }
        let result_text = fs::read_to_string(result).map_err(|e| e.to_string())?;
        let ledger_text = fs::read_to_string(ledger).map_err(|e| e.to_string())?;
        let receipt_text = fs::read_to_string(receipt).map_err(|e| e.to_string())?;
        if json_string(&result_text, "protocol_id")? != H118_PROTOCOL {
            return Err("H118 protocol mismatch".to_string());
        }
        if json_u64(&result_text, "targets")? != 1242 || json_u64(&result_text, "curves")? != 4 {
            return Err("H118 result population mismatch".to_string());
        }
        if json_string(&result_text, "ledger_sha256")? != sha_hex(ledger_text.as_bytes()) {
            return Err("H118 ledger hash mismatch".to_string());
        }
        if json_string(&result_text, "seed_streams_sha256")? != sha_hex(receipt_text.as_bytes()) {
            return Err("H118 seed receipt hash mismatch".to_string());
        }
        let rows = h118_parse_rows(&ledger_text)?;
        if rows.len() != 1242 {
            return Err("H118 ledger row count mismatch".to_string());
        }
        let master = h118_master()?;
        let mut expected_receipt = String::from("kind\treplicate\tslug\tseed\toffset\n");
        let mut placebo_tail = String::new();
        let mut steps = 0_u64;
        let mut curves = Vec::new();
        let mut row_at = 0_usize;
        let mut selector_mismatches = 0_u64;
        let mut complement_mismatches = 0_u64;
        let mut x_pair_mismatches = 0_u64;
        let mut alt_mismatches = 0_u64;

        for spec in H118_PANEL {
            let nu = least_nonsquare(spec.p)?;
            let model = Model {
                p: spec.p,
                a: spec.a,
                b: spec.b,
                nonsquare: nu,
            };
            if h118_j_invariant(model)? != spec.j {
                return Err("H118 verifier j-invariant mismatch".to_string());
            }
            let base = model.base_points();
            if base.len() as u64 != spec.r {
                return Err("H118 verifier curve order mismatch".to_string());
            }
            let generator = *base
                .iter()
                .filter(|x| **x != Point::Zero)
                .min()
                .ok_or("H118 verifier no generator")?;
            if generator != Point::Finite(Quad(spec.gx, 0), Quad(spec.gy, 0)) {
                return Err("H118 verifier generator mismatch".to_string());
            }
            let anti = model.anti_fixed_reverse()?;
            if anti.len() != (spec.p as i64 + 1 + spec.trace) as usize {
                return Err("H118 verifier anti-fixed order mismatch".to_string());
            }
            let (spectrum, coefficient_hist, signed_ones, x_ones, zero) =
                h118_complete(model, &anti)?;
            let alt_lambda = h118_alt_nonsquare(model, nu)?;
            let alt_inv = model.finv(alt_lambda)?;
            let alt_correction = u8::from(model.legendre(alt_lambda) == -1);
            let mut q = Point::Zero;
            let mut signed = Vec::new();
            let mut x_bits = Vec::new();
            let mut labels = Vec::new();
            let mut selections = Vec::new();
            for d in 1..spec.r {
                q = model.add(q, generator)?;
                steps += 1;
                let row = rows.get(row_at).ok_or("H118 verifier missing row")?;
                row_at += 1;
                if row.slug != spec.slug || row.d != d {
                    return Err("H118 ledger order mismatch".to_string());
                }
                let Point::Finite(Quad(qx, 0), Quad(qy, 0)) = q else {
                    return Err("H118 verifier target form mismatch".to_string());
                };
                if row.qx != qx || row.qy != qy {
                    return Err("H118 target coordinate mismatch".to_string());
                }
                let rational = model.repeated((spec.r + 1) / 2, q, &mut steps)?;
                let Point::Finite(Quad(rx, 0), Quad(ry, 0)) = rational else {
                    return Err("H118 verifier rational form mismatch".to_string());
                };
                if row.rx != rx || row.ry != ry {
                    return Err("H118 rational section mismatch".to_string());
                }
                let (selected, h, digest) = h118_select(model, q, spec.r, &anti, &mut steps)?;
                let Point::Finite(Quad(sx0, sx1), Quad(sy0, sy1)) = selected else {
                    return Err("H118 verifier selected form".to_string());
                };
                if row.selected != [sx0, sx1, sy0, sy1] {
                    return Err("selected tuple mismatch".to_string());
                }
                if row.h != h {
                    return Err("H118 stored holonomy mismatch".to_string());
                }
                let signed_bit = h118_signed_bit(model, h)?;
                let x_bit = bit(model, h)?;
                let Point::Finite(_, Quad(_, hy1)) = h else {
                    return Err("H118 verifier primary zero holonomy".to_string());
                };
                let alt_raw = u8::from(model.legendre(model.fmul(hy1, alt_inv)) == -1);
                let alt_corrected = alt_raw ^ alt_correction;
                if row.signed_bit != signed_bit {
                    return Err("candidate bit mismatch".to_string());
                }
                if row.x_bit != x_bit
                    || row.alt_raw_bit != alt_raw
                    || row.alt_corrected_bit != alt_corrected
                {
                    return Err("H118 control bit mismatch".to_string());
                }
                if row.selected_rational {
                    return Err("H118 selected rational flag mismatch".to_string());
                }
                if row.spectrum != digest
                    || row.spectrum != spectrum
                    || row.coefficient_hist != coefficient_hist
                    || row.spectrum_signed_ones != signed_ones
                    || row.spectrum_x_ones != x_ones
                    || row.spectrum_zero != zero
                {
                    return Err("complete-fiber digest mismatch".to_string());
                }
                alt_mismatches += u64::from(alt_corrected != signed_bit);
                signed.push(signed_bit);
                x_bits.push(x_bit);
                labels.push((d & 1) as u8);
                selections.push(selected);
            }
            for d in 1..=((spec.r - 1) / 2) as usize {
                let partner = spec.r as usize - d;
                selector_mismatches +=
                    u64::from(selections[partner - 1] != model.neg(selections[d - 1]));
                complement_mismatches += u64::from(signed[partner - 1] != 1 - signed[d - 1]);
                x_pair_mismatches += u64::from(x_bits[partner - 1] != x_bits[d - 1]);
            }
            let placebo_seed = h118_child(
                "h118-oriented-signed-holonomy/pair-placebo/v1",
                &master,
                u64::MAX,
                spec.slug,
            );
            let pairs = ((spec.r - 1) / 2) as usize;
            let offset = 1 + placebo_seed as usize % (pairs - 1);
            placebo_tail.push_str(&format!(
                "pair-placebo\t-\t{}\t{}\t{}\n",
                spec.slug, placebo_seed, offset
            ));
            let placebo = h118_pair_placebo(&signed, spec.r, offset);
            curves.push(H118CurveBits {
                spec,
                signed,
                x: x_bits,
                placebo,
                labels,
            });
        }
        let pair_law_valid =
            selector_mismatches == 0 && complement_mismatches == 0 && x_pair_mismatches == 0;
        if selector_mismatches != json_u64(&result_text, "selector_negation_mismatches")?
            || complement_mismatches != json_u64(&result_text, "bit_complement_mismatches")?
            || x_pair_mismatches != json_u64(&result_text, "x_pair_mismatches")?
            || alt_mismatches != json_u64(&result_text, "alternate_basis_mismatches")?
            || pair_law_valid != h118_json_bool(&result_text, "pair_law_valid")?
            || json_u64(&result_text, "selected_rational")? != 0
            || json_u64(&result_text, "spectrum_checks")? != 1242
        {
            return Err("H118 pair/basis summary mismatch".to_string());
        }
        let signed_all: Vec<u8> = curves
            .iter()
            .flat_map(|c| c.signed.iter().copied())
            .collect();
        let x_all: Vec<u8> = curves.iter().flat_map(|c| c.x.iter().copied()).collect();
        let placebo_all: Vec<u8> = curves
            .iter()
            .flat_map(|c| c.placebo.iter().copied())
            .collect();
        let labels_all: Vec<u8> = curves
            .iter()
            .flat_map(|c| c.labels.iter().copied())
            .collect();
        let primary = score(&signed_all, &labels_all);
        let xscore = score(&x_all, &labels_all);
        let placebo_score = score(&placebo_all, &labels_all);
        let primary_matches0 = h118_matches0(&signed_all, &labels_all);
        let primary_matches1 = signed_all.len() as u64 - primary_matches0;
        let primary_polarity = u64::from(primary_matches1 > primary_matches0);
        let x_matches0 = h118_matches0(&x_all, &labels_all);
        let x_matches1 = x_all.len() as u64 - x_matches0;
        let placebo_matches0 = h118_matches0(&placebo_all, &labels_all);
        let placebo_matches1 = placebo_all.len() as u64 - placebo_matches0;
        if primary.matches != json_u64(&result_text, "primary_matches")?
            || primary_matches0 != json_u64(&result_text, "primary_matches0")?
            || primary_matches1 != json_u64(&result_text, "primary_matches1")?
            || primary_polarity != json_u64(&result_text, "primary_polarity")?
            || primary.excess_sq != json_u64(&result_text, "primary_excess_sq")?
            || (primary.matches == signed_all.len() as u64)
                != h118_json_bool(&result_text, "primary_exact")?
            || xscore.matches != json_u64(&result_text, "x_control_matches")?
            || x_matches0 != json_u64(&result_text, "x_control_matches0")?
            || x_matches1 != json_u64(&result_text, "x_control_matches1")?
            || placebo_score.matches != json_u64(&result_text, "placebo_matches")?
            || placebo_matches0 != json_u64(&result_text, "placebo_matches0")?
            || placebo_matches1 != json_u64(&result_text, "placebo_matches1")?
        {
            return Err("H118 score mismatch".to_string());
        }
        let mut exceedances = 0_u64;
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
                expected_receipt.push_str(&format!(
                    "pair-null\t{}\t{}\t{}\t-\n",
                    replicate, curve.spec.slug, seed
                ));
                null_bits.extend(h118_pair_null(&curve.signed, curve.spec.r, seed));
                null_labels.extend_from_slice(&curve.labels);
            }
            if score(&null_bits, &null_labels).excess_sq >= primary.excess_sq {
                exceedances += 1;
            }
        }
        expected_receipt.push_str(&placebo_tail);
        if expected_receipt != receipt_text {
            return Err("H118 seed receipt content mismatch".to_string());
        }
        if exceedances != json_u64(&result_text, "primary_null_exceedances")?
            || exceedances + 1 != json_u64(&result_text, "primary_empirical_p_num")?
            || json_u64(&result_text, "primary_empirical_p_den")? != H118_REPLICATES + 1
            || json_u64(&result_text, "rational_control_matches0")? != 621
            || json_u64(&result_text, "rational_control_matches1")? != 621
            || json_u64(&result_text, "planted_matches")? != 1242
        {
            return Err("H118 calibration/control mismatch".to_string());
        }
        let expected_verdict = if !pair_law_valid {
            "INVALID_PAIR_LAW"
        } else if primary.matches == signed_all.len() as u64 {
            "PRIMARY_EXACT"
        } else {
            "CALIBRATED_NONEXACT"
        };
        if json_string(&result_text, "schema")?
            != "isogeny-labs/h118-oriented-signed-holonomy-result/v1"
            || json_string(&result_text, "verdict")? != expected_verdict
        {
            return Err("H118 result classification mismatch".to_string());
        }
        println!(
            "h118 oriented signed-holonomy verifier: pass targets=1242 repeated_add_steps={} result_sha256={}",
            steps,
            sha_hex(result_text.as_bytes())
        );
        Ok(())
    }

    fn h118_selftest() -> Result<(), String> {
        if sha_hex(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
            return Err("H118 verifier SHA self-test".to_string());
        }
        let p = 11;
        let nu = least_nonsquare(p)?;
        let model = Model {
            p,
            a: 1,
            b: 6,
            nonsquare: nu,
        };
        let anti = model.anti_fixed_reverse()?;
        let h = anti
            .iter()
            .copied()
            .find(|x| *x != Point::Zero)
            .ok_or("H118 verifier no nonzero anti-fixed point")?;
        let b = h118_signed_bit(model, h)?;
        let nb = h118_signed_bit(model, model.neg(h))?;
        if b + nb != 1 {
            return Err("H118 verifier sign self-test".to_string());
        }
        println!(
            "h118 oriented signed-holonomy verifier selftest: pass anti_fixed={} nu={} bits={}/{}",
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
            [_, command, seeds, result, ledger, receipt] if command == "verify" => h118_verify(
                Path::new(seeds), Path::new(result), Path::new(ledger), Path::new(receipt),
            ),
            _ => Err(
                "usage: h118_oriented_signed_holonomy_verify --selftest | verify SEEDS RESULT LEDGER RECEIPT"
                    .to_string(),
            ),
        }
    }
}

fn main() {
    if let Err(error) = inherited::h118_entry() {
        eprintln!("h118 oriented signed-holonomy verifier error: {error}");
        std::process::exit(1);
    }
}
