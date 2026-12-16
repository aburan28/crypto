#[allow(dead_code)]
mod inherited {
    include!("h117_quadratic_trace_holonomy_verify.rs");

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
        nu: u64,
        gx: u64,
        gy: u64,
        ux: u64,
        uy: u64,
    }

    const H119_PANEL_REVERSE: [H119Spec; 4] = [
        H119Spec {
            slug: "h119-691-1-26",
            p: 691,
            a: 1,
            b: 26,
            r: 691,
            trace: 1,
            m: 693,
            nu: 2,
            gx: 0,
            gy: 59,
            ux: 3,
            uy: 277,
        },
        H119Spec {
            slug: "h119-683-1-33",
            p: 683,
            a: 1,
            b: 33,
            r: 653,
            trace: 31,
            m: 715,
            nu: 2,
            gx: 1,
            gy: 214,
            ux: 2,
            uy: 276,
        },
        H119Spec {
            slug: "h119-643-1-84",
            p: 643,
            a: 1,
            b: 84,
            r: 613,
            trace: 31,
            m: 675,
            nu: 2,
            gx: 1,
            gy: 27,
            ux: 0,
            uy: 148,
        },
        H119Spec {
            slug: "h119-599-1-318",
            p: 599,
            a: 1,
            b: 318,
            r: 563,
            trace: 37,
            m: 637,
            nu: 7,
            gx: 0,
            gy: 133,
            ux: 4,
            uy: 41,
        },
    ];

    #[derive(Clone)]
    struct H119Row {
        slug: String,
        d: u64,
        qx: u64,
        qy: u64,
        rx: u64,
        ry: u64,
        selected: [u64; 4],
        h: Point,
        index: u64,
        lsb: u8,
        centered: u8,
        signed: u8,
        x: u8,
        alt_index: u64,
        affine_d_hat: Option<u64>,
        affine_point_check: bool,
        spectrum: String,
    }

    #[derive(Clone)]
    struct H119Curve {
        spec: H119Spec,
        lsb: Vec<u8>,
        centered: Vec<u8>,
        signed: Vec<u8>,
        x: Vec<u8>,
        labels: Vec<u8>,
        phase_lsb: u8,
        phase_centered: u8,
    }

    fn h119_parse_ledger(text: &str) -> Result<BTreeMap<(String, u64), H119Row>, String> {
        let mut lines = text.lines();
        if lines.next() != Some("slug\td\tqx\tqy\trx\try\tsx0\tsx1\tsy0\tsy1\th\tindex\tlsb\tcentered\tsigned_control\tx_control\talt_index\taffine_d_hat\taffine_point_check\tspectrum_sha256") {
            return Err("H119 ledger header mismatch".to_string());
        }
        let mut out = BTreeMap::new();
        for line in lines {
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() != 20 {
                return Err("H119 ledger field count mismatch".to_string());
            }
            let number = |i: usize| {
                fields[i]
                    .parse::<u64>()
                    .map_err(|_| format!("H119 bad numeric field {i}"))
            };
            let row = H119Row {
                slug: fields[0].to_string(),
                d: number(1)?,
                qx: number(2)?,
                qy: number(3)?,
                rx: number(4)?,
                ry: number(5)?,
                selected: [number(6)?, number(7)?, number(8)?, number(9)?],
                h: parse_point(fields[10])?,
                index: number(11)?,
                lsb: number(12)? as u8,
                centered: number(13)? as u8,
                signed: number(14)? as u8,
                x: number(15)? as u8,
                alt_index: number(16)?,
                affine_d_hat: if fields[17] == "-" {
                    None
                } else {
                    Some(number(17)?)
                },
                affine_point_check: number(18)? == 1,
                spectrum: fields[19].to_string(),
            };
            if out.insert((row.slug.clone(), row.d), row).is_some() {
                return Err("H119 duplicate ledger key".to_string());
            }
        }
        Ok(out)
    }

    fn h119_point_tuple(point: Point) -> Result<[u64; 4], String> {
        match point {
            Point::Finite(Quad(x0, x1), Quad(y0, y1)) => Ok([x0, x1, y0, y1]),
            Point::Zero => Err("H119 verifier unexpected infinity".to_string()),
        }
    }

    fn h119_select(
        model: Model,
        q: Point,
        r: u64,
        anti: &[Point],
        steps: &mut u64,
    ) -> Result<(Point, Point), String> {
        let rational = model.repeated((r + 1) / 2, q, steps)?;
        let mut best: Option<([u64; 4], Point, Point)> = None;
        let mut rational_count = 0_u64;
        let mut seen = BTreeSet::new();
        for &t in anti {
            let point = model.add(rational, t)?;
            if !seen.insert(point) || model.add(point, model.frob(point))? != q {
                return Err("H119 verifier trace-fiber mismatch".to_string());
            }
            if point == rational {
                rational_count += 1;
                continue;
            }
            let h = model.sub(model.frob(point), point)?;
            let key = h119_point_tuple(point)?;
            if best.as_ref().map_or(true, |old| key < old.0) {
                best = Some((key, point, h));
            }
        }
        if rational_count != 1 {
            return Err("H119 verifier rational section count".to_string());
        }
        let (_, selected, h) = best.ok_or("H119 verifier empty nonrational fiber")?;
        Ok((selected, h))
    }

    fn h119_index_table(
        model: Model,
        generator: Point,
        m: u64,
        steps: &mut u64,
    ) -> Result<BTreeMap<Point, u64>, String> {
        let mut out = BTreeMap::new();
        let mut point = Point::Zero;
        for index in 0..m {
            if out.insert(point, index).is_some() {
                return Err("H119 verifier generator repeats early".to_string());
            }
            point = model.add(point, generator)?;
            *steps += 1;
        }
        if point != Point::Zero || out.len() as u64 != m {
            return Err("H119 verifier index table order".to_string());
        }
        Ok(out)
    }

    fn h119_signed(model: Model, h: Point) -> Result<u8, String> {
        match h {
            Point::Finite(_, Quad(0, coefficient)) if coefficient != 0 => {
                Ok(u8::from(model.legendre(coefficient) == -1))
            }
            _ => Err("H119 verifier signed-control point form".to_string()),
        }
    }

    fn h119_x(model: Model, h: Point) -> Result<u8, String> {
        match h {
            Point::Finite(Quad(x, 0), _) => Ok(u8::from(x != 0 && model.legendre(x) == -1)),
            _ => Err("H119 verifier x-control point form".to_string()),
        }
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

    fn h119_master() -> Result<[u8; 32], String> {
        let mut out = [0_u8; 32];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = u8::from_str_radix(&H119_MASTER_HEX[2 * i..2 * i + 2], 16)
                .map_err(|e| e.to_string())?;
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

    fn h119_score(curves: &[H119Curve], centered: bool) -> (u64, u64) {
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
        let excess = (2_i64 * matches as i64 - total as i64).unsigned_abs();
        (matches, excess * excess)
    }

    fn h119_null_exceedances(
        curves: &[H119Curve],
        centered: bool,
        master: &[u8; 32],
        observed: u64,
    ) -> u64 {
        let mut exceedances = 0_u64;
        for replicate in 0..H119_REPLICATES {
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
                let mut state = h119_child(
                    "h119-smooth-holonomy-index-transfer/pair-null/v1",
                    master,
                    replicate,
                    curve.spec.slug,
                );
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
                }
            }
            let excess = (2_i64 * matches as i64 - total as i64).unsigned_abs();
            exceedances += u64::from(excess * excess >= observed);
        }
        exceedances
    }

    fn h119_placebo(bits: &[u8], r: u64, offset: usize) -> Vec<u8> {
        let first: Vec<u8> = (2..=(r - 1) / 2).map(|d| bits[(d - 1) as usize]).collect();
        let mut out = bits.to_vec();
        for (i, d) in (2..=(r - 1) / 2).enumerate() {
            let value = first[(i + offset) % first.len()];
            out[(d - 1) as usize] = value;
            out[(r - d - 1) as usize] = 1 - value;
        }
        out
    }

    fn json_bool(text: &str, key: &str) -> Result<bool, String> {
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
            Err(format!("bad result bool {key}"))
        }
    }

    fn h119_verify(
        seeds: &Path,
        result: &Path,
        ledger: &Path,
        receipt: &Path,
    ) -> Result<(), String> {
        if file_hash(seeds)? != H119_SEEDS_SHA256 {
            return Err("H119 verifier seed manifest mismatch".to_string());
        }
        let result_text = fs::read_to_string(result).map_err(|e| e.to_string())?;
        let ledger_text = fs::read_to_string(ledger).map_err(|e| e.to_string())?;
        let receipt_text = fs::read_to_string(receipt).map_err(|e| e.to_string())?;
        if json_string(&result_text, "protocol_id")? != H119_PROTOCOL {
            return Err("H119 protocol mismatch".to_string());
        }
        if json_string(&result_text, "ledger_sha256")? != sha_hex(ledger_text.as_bytes()) {
            return Err("H119 ledger hash mismatch".to_string());
        }
        if json_string(&result_text, "seed_streams_sha256")? != sha_hex(receipt_text.as_bytes()) {
            return Err("H119 seed receipt hash mismatch".to_string());
        }
        let rows = h119_parse_ledger(&ledger_text)?;
        if rows.len() != 2516 {
            return Err("H119 ledger population mismatch".to_string());
        }
        let master = h119_master()?;
        let mut expected_receipt = String::from("kind\treplicate\tslug\tseed\toffset\n");
        for spec in H119_PANEL_REVERSE.iter().rev() {
            let seed = h119_child(
                "h119-smooth-holonomy-index-transfer/pair-placebo/v1",
                &master,
                u64::MAX,
                spec.slug,
            );
            let count = ((spec.r - 1) / 2 - 1) as usize;
            let offset = 1 + seed as usize % (count - 1);
            expected_receipt.push_str(&format!(
                "pair-placebo\t-\t{}\t{}\t{}\n",
                spec.slug, seed, offset
            ));
        }
        for replicate in 0..H119_REPLICATES {
            for spec in H119_PANEL_REVERSE.iter().rev() {
                let seed = h119_child(
                    "h119-smooth-holonomy-index-transfer/pair-null/v1",
                    &master,
                    replicate,
                    spec.slug,
                );
                expected_receipt.push_str(&format!(
                    "pair-null\t{}\t{}\t{}\t-\n",
                    replicate, spec.slug, seed
                ));
            }
        }
        if receipt_text != expected_receipt {
            return Err("H119 seed receipt content mismatch".to_string());
        }

        let mut curves = Vec::new();
        let mut steps = 0_u64;
        let mut affine_matches = 0_u64;
        let mut affine_total = 0_u64;
        let mut signed_matches = 0_u64;
        let mut x_matches = 0_u64;
        let mut placebo_lsb_matches = 0_u64;
        let mut placebo_centered_matches = 0_u64;
        for spec in H119_PANEL_REVERSE {
            let model = Model {
                p: spec.p,
                a: spec.a,
                b: spec.b,
                nonsquare: spec.nu,
            };
            if model.base_points().len() as u64 != spec.r
                || spec.m != (spec.p as i64 + 1 + spec.trace) as u64
            {
                return Err(format!("{} verifier group order", spec.slug));
            }
            let generator = Point::Finite(Quad(spec.gx, 0), Quad(spec.gy, 0));
            if model.repeated(spec.r, generator, &mut steps)? != Point::Zero {
                return Err(format!("{} verifier base generator", spec.slug));
            }
            let anti = model.anti_fixed_reverse()?;
            if anti.len() as u64 != spec.m {
                return Err(format!("{} verifier anti-fixed order", spec.slug));
            }
            let u = Point::Finite(Quad(spec.ux, 0), Quad(0, spec.uy));
            let table = h119_index_table(model, u, spec.m, &mut steps)?;
            let spectrum = table
                .keys()
                .map(|p| point_text(*p))
                .collect::<Vec<_>>()
                .join("\n");
            let spectrum_sha = sha_hex(spectrum.as_bytes());
            let anti_generator_fragment = format!("\"anti_generator\":\"{},{}\"", spec.ux, spec.uy);
            if !result_text.contains(&anti_generator_fragment) {
                return Err(format!(
                    "{} canonical anti-generator result mismatch",
                    spec.slug
                ));
            }
            let mut lsb = Vec::new();
            let mut centered = Vec::new();
            let mut signed = Vec::new();
            let mut xbits = Vec::new();
            let mut labels = Vec::new();
            let mut q = Point::Zero;
            let mut indices = Vec::new();
            for d in 1..spec.r {
                q = model.add(q, generator)?;
                steps += 1;
                let row = rows
                    .get(&(spec.slug.to_string(), d))
                    .ok_or("H119 missing ledger row")?;
                let Point::Finite(Quad(qx, 0), Quad(qy, 0)) = q else {
                    return Err("H119 verifier target form".to_string());
                };
                if row.qx != qx || row.qy != qy {
                    return Err("H119 target coordinate mismatch".to_string());
                }
                let rational = model.repeated((spec.r + 1) / 2, q, &mut steps)?;
                let Point::Finite(Quad(rx, 0), Quad(ry, 0)) = rational else {
                    return Err("H119 verifier rational form".to_string());
                };
                if row.rx != rx || row.ry != ry {
                    return Err("H119 rational section mismatch".to_string());
                }
                let (selected, h) = h119_select(model, q, spec.r, &anti, &mut steps)?;
                if row.selected != h119_point_tuple(selected)? {
                    return Err("H119 selected tuple mismatch".to_string());
                }
                if row.h != h {
                    return Err("H119 stored holonomy mismatch".to_string());
                }
                let index = *table.get(&h).ok_or("H119 verifier holonomy absent")?;
                if row.index != index {
                    return Err("H119 complete index mismatch".to_string());
                }
                let expected_lsb = (index & 1) as u8;
                let expected_centered = u8::from(index > spec.m / 2);
                let expected_signed = h119_signed(model, h)?;
                let expected_x = h119_x(model, h)?;
                if row.lsb != expected_lsb || row.centered != expected_centered {
                    return Err("H119 candidate bit mismatch".to_string());
                }
                if row.signed != expected_signed || row.x != expected_x {
                    return Err("H119 closed control mismatch".to_string());
                }
                if row.alt_index != index {
                    return Err("H119 alternate-basis index mismatch".to_string());
                }
                if row.spectrum != spectrum_sha {
                    return Err("H119 complete spectrum digest mismatch".to_string());
                }
                lsb.push(expected_lsb);
                centered.push(expected_centered);
                signed.push(expected_signed);
                xbits.push(expected_x);
                labels.push((d & 1) as u8);
                indices.push(index);
            }
            let phase_lsb = lsb[0] ^ 1;
            let phase_centered = centered[0] ^ 1;
            for d in 1..=(spec.r - 1) / 2 {
                let i = (d - 1) as usize;
                let j = (spec.r - d - 1) as usize;
                if indices[j] != spec.m - indices[i]
                    || lsb[j] != 1 - lsb[i]
                    || centered[j] != 1 - centered[i]
                    || signed[j] != 1 - signed[i]
                    || xbits[j] != xbits[i]
                {
                    return Err("H119 pair law mismatch".to_string());
                }
            }
            let alpha = (indices[1] + spec.m - indices[0]) % spec.m;
            let beta = (indices[0] + spec.m - alpha) % spec.m;
            let inverse = h119_mod_inverse(alpha, spec.m);
            for d in 1..spec.r {
                let row = rows.get(&(spec.slug.to_string(), d)).expect("row present");
                let index = indices[(d - 1) as usize];
                let d_hat = inverse.map(|inv| ((index + spec.m - beta) % spec.m * inv) % spec.m);
                let q = Point::Finite(Quad(row.qx, 0), Quad(row.qy, 0));
                let point_check = if let Some(value) = d_hat {
                    value >= 1
                        && value < spec.r
                        && model.repeated(value, generator, &mut steps)? == q
                } else {
                    false
                };
                if row.affine_d_hat != d_hat || row.affine_point_check != point_check {
                    return Err("H119 affine recovery witness mismatch".to_string());
                }
                if d >= 3 {
                    affine_total += 1;
                    affine_matches += u64::from(point_check && d_hat == Some(d));
                }
                if d >= 2 && d < spec.r - 1 {
                    signed_matches +=
                        u64::from(signed[(d - 1) as usize] == labels[(d - 1) as usize]);
                    x_matches += u64::from(xbits[(d - 1) as usize] == labels[(d - 1) as usize]);
                }
            }
            let seed = h119_child(
                "h119-smooth-holonomy-index-transfer/pair-placebo/v1",
                &master,
                u64::MAX,
                spec.slug,
            );
            let count = ((spec.r - 1) / 2 - 1) as usize;
            let offset = 1 + seed as usize % (count - 1);
            let placebo_lsb = h119_placebo(&lsb, spec.r, offset);
            let placebo_centered = h119_placebo(&centered, spec.r, offset);
            for d in 2..spec.r - 1 {
                let i = (d - 1) as usize;
                placebo_lsb_matches += u64::from((placebo_lsb[i] ^ phase_lsb) == labels[i]);
                placebo_centered_matches +=
                    u64::from((placebo_centered[i] ^ phase_centered) == labels[i]);
            }
            curves.push(H119Curve {
                spec,
                lsb,
                centered,
                signed,
                x: xbits,
                labels,
                phase_lsb,
                phase_centered,
            });
        }
        let (lsb_matches, lsb_excess) = h119_score(&curves, false);
        let (centered_matches, centered_excess) = h119_score(&curves, true);
        let lsb_exceed = h119_null_exceedances(&curves, false, &master, lsb_excess);
        let centered_exceed = h119_null_exceedances(&curves, true, &master, centered_excess);
        let total: u64 = curves.iter().map(|c| c.spec.r - 3).sum();
        let checks = [
            ("candidate_targets", total),
            ("affine_targets", affine_total),
            ("spectrum_checks", rows.len() as u64),
            ("lsb_matches", lsb_matches),
            ("lsb_excess_sq", lsb_excess),
            ("lsb_null_exceedances", lsb_exceed),
            ("lsb_empirical_p_num", lsb_exceed + 1),
            ("centered_matches", centered_matches),
            ("centered_excess_sq", centered_excess),
            ("centered_null_exceedances", centered_exceed),
            ("centered_empirical_p_num", centered_exceed + 1),
            ("affine_matches", affine_matches),
            ("signed_matches0", signed_matches),
            ("signed_matches1", total - signed_matches),
            ("x_matches0", x_matches),
            ("x_matches1", total - x_matches),
            ("placebo_lsb_matches", placebo_lsb_matches),
            ("placebo_centered_matches", placebo_centered_matches),
            ("rational_matches", total / 2),
            ("planted_matches", total),
        ];
        for (key, value) in checks {
            if json_u64(&result_text, key)? != value {
                return Err(format!("H119 result metric mismatch: {key}"));
            }
        }
        for key in [
            "selector_negation_mismatches",
            "index_negation_mismatches",
            "lsb_pair_mismatches",
            "centered_pair_mismatches",
            "signed_pair_mismatches",
            "x_pair_mismatches",
            "basis_mismatches",
        ] {
            if json_u64(&result_text, key)? != 0 {
                return Err(format!("H119 nonzero semantic mismatch: {key}"));
            }
        }
        if json_bool(&result_text, "affine_exact")? != (affine_matches == affine_total) {
            return Err("H119 affine exact flag mismatch".to_string());
        }
        let mut pnums = [lsb_exceed + 1, centered_exceed + 1];
        pnums.sort();
        if json_bool(&result_text, "holm_family_pass")?
            != (pnums[0] * 40 <= 4097 && pnums[1] * 20 <= 4097)
        {
            return Err("H119 Holm flag mismatch".to_string());
        }
        println!(
            "h119 independent verifier: pass targets={} repeated_add_steps={} result_sha256={}",
            rows.len(),
            steps,
            sha_hex(result_text.as_bytes())
        );
        Ok(())
    }

    fn h119_selftest() -> Result<(), String> {
        if h119_mod_inverse(17, 43) != Some(38)
            || sha_hex(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        {
            return Err("H119 verifier arithmetic self-test".to_string());
        }
        let model = Model {
            p: 11,
            a: 1,
            b: 6,
            nonsquare: 2,
        };
        let anti = model.anti_fixed_reverse()?;
        let u = *anti
            .iter()
            .filter(|p| **p != Point::Zero)
            .min()
            .ok_or("H119 verifier self-test group")?;
        let mut steps = 0_u64;
        let table = h119_index_table(model, u, 11, &mut steps)?;
        if table.len() != 11 || table.get(&model.neg(u)) != Some(&10) {
            return Err("H119 verifier table self-test".to_string());
        }
        println!("h119 independent verifier selftest: pass order=11 steps={steps}");
        Ok(())
    }

    pub fn h119_entry() -> Result<(), String> {
        let args: Vec<String> = std::env::args().collect();
        match args.as_slice() {
            [_, flag] if flag == "--selftest" => h119_selftest(),
            [_, command, seeds, result, ledger, receipt] if command == "verify" => h119_verify(Path::new(seeds), Path::new(result), Path::new(ledger), Path::new(receipt)),
            _ => Err("usage: h119_smooth_holonomy_index_transfer_verify --selftest | verify SEEDS RESULT LEDGER RECEIPT".to_string()),
        }
    }
}

fn main() {
    if let Err(error) = inherited::h119_entry() {
        eprintln!("h119 independent verifier error: {error}");
        std::process::exit(1);
    }
}
