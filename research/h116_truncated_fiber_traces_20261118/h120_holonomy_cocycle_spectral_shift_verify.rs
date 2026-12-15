#[allow(dead_code)]
mod inherited {
    include!("h117_quadratic_trace_holonomy_verify.rs");

    use std::collections::BTreeMap;

    const H120_PROTOCOL: &str = "H120-HOLONOMY-COCYCLE-SPECTRAL-SHIFT-OOS-001";
    const H120_SEEDS_SHA256: &str =
        "e9f7b656cd4673ac5e4d71c45b9d0502a8d07b7c441ebf3d3ad78a36370eca50";
    const H120_MASTER_HEX: &str =
        "59fa9b6468e456c62ccf624c45023c2c62867519c072ce95e8bf846f1b037d7c";
    const H120_REPLICATES: u64 = 4096;

    #[derive(Clone, Copy)]
    struct Projection {
        q: u64,
        e: u64,
        vx: u64,
        vy: u64,
    }
    #[derive(Clone, Copy)]
    struct H120Spec {
        arm: &'static str,
        slug: &'static str,
        p: u64,
        a: u64,
        b: u64,
        r: u64,
        m: u64,
        nu: u64,
        gx: u64,
        gy: u64,
        primary_q: u64,
        projections: &'static [Projection],
    }
    const H120_PANEL_REVERSE: [H120Spec; 8] = [
        H120Spec {
            arm: "stress",
            slug: "h120-stress-607-1-43",
            p: 607,
            a: 1,
            b: 43,
            r: 601,
            m: 615,
            nu: 3,
            gx: 0,
            gy: 154,
            primary_q: 5,
            projections: &[
                Projection {
                    q: 41,
                    e: 600,
                    vx: 6,
                    vy: 257,
                },
                Projection {
                    q: 3,
                    e: 75,
                    vx: 107,
                    vy: 99,
                },
                Projection {
                    q: 5,
                    e: 12,
                    vx: 149,
                    vy: 186,
                },
            ],
        },
        H120Spec {
            arm: "stress",
            slug: "h120-stress-571-1-43",
            p: 571,
            a: 1,
            b: 43,
            r: 547,
            m: 597,
            nu: 2,
            gx: 0,
            gy: 155,
            primary_q: 3,
            projections: &[
                Projection {
                    q: 199,
                    e: 39,
                    vx: 2,
                    vy: 45,
                },
                Projection {
                    q: 3,
                    e: 14,
                    vx: 264,
                    vy: 66,
                },
            ],
        },
        H120Spec {
            arm: "stress",
            slug: "h120-stress-547-1-8",
            p: 547,
            a: 1,
            b: 8,
            r: 521,
            m: 575,
            nu: 2,
            gx: 1,
            gy: 253,
            primary_q: 5,
            projections: &[
                Projection {
                    q: 23,
                    e: 520,
                    vx: 29,
                    vy: 267,
                },
                Projection {
                    q: 5,
                    e: 10,
                    vx: 361,
                    vy: 22,
                },
            ],
        },
        H120Spec {
            arm: "stress",
            slug: "h120-stress-491-2-217",
            p: 491,
            a: 2,
            b: 217,
            r: 449,
            m: 535,
            nu: 2,
            gx: 1,
            gy: 165,
            primary_q: 5,
            projections: &[
                Projection {
                    q: 107,
                    e: 448,
                    vx: 5,
                    vy: 118,
                },
                Projection {
                    q: 5,
                    e: 14,
                    vx: 56,
                    vy: 136,
                },
            ],
        },
        H120Spec {
            arm: "control",
            slug: "h120-control-487-1-28",
            p: 487,
            a: 1,
            b: 28,
            r: 467,
            m: 509,
            nu: 3,
            gx: 1,
            gy: 70,
            primary_q: 509,
            projections: &[Projection {
                q: 509,
                e: 466,
                vx: 0,
                vy: 114,
            }],
        },
        H120Spec {
            arm: "control",
            slug: "h120-control-479-1-88",
            p: 479,
            a: 1,
            b: 88,
            r: 467,
            m: 493,
            nu: 13,
            gx: 0,
            gy: 137,
            primary_q: 17,
            projections: &[
                Projection {
                    q: 29,
                    e: 466,
                    vx: 6,
                    vy: 150,
                },
                Projection {
                    q: 17,
                    e: 233,
                    vx: 35,
                    vy: 199,
                },
            ],
        },
        H120Spec {
            arm: "control",
            slug: "h120-control-467-1-1",
            p: 467,
            a: 1,
            b: 1,
            r: 443,
            m: 493,
            nu: 2,
            gx: 0,
            gy: 1,
            primary_q: 17,
            projections: &[
                Projection {
                    q: 29,
                    e: 442,
                    vx: 30,
                    vy: 109,
                },
                Projection {
                    q: 17,
                    e: 221,
                    vx: 143,
                    vy: 184,
                },
            ],
        },
        H120Spec {
            arm: "control",
            slug: "h120-control-463-1-5",
            p: 463,
            a: 1,
            b: 5,
            r: 457,
            m: 471,
            nu: 3,
            gx: 2,
            gy: 101,
            primary_q: 157,
            projections: &[
                Projection {
                    q: 3,
                    e: 228,
                    vx: 255,
                    vy: 171,
                },
                Projection {
                    q: 157,
                    e: 114,
                    vx: 6,
                    vy: 34,
                },
            ],
        },
    ];

    #[derive(Clone)]
    struct H120Row {
        arm: String,
        slug: String,
        q: u64,
        e: u64,
        eligible: bool,
        primary: bool,
        d: u64,
        qx: u64,
        qy: u64,
        selected: [u64; 4],
        h: Point,
        projected: Point,
        z: u64,
    }
    fn h120_parse_ledger(text: &str) -> Result<BTreeMap<(String, u64, u64), H120Row>, String> {
        let mut lines = text.lines();
        if lines.next()!=Some("arm\tslug\tq\te\teligible\tprimary\td\tqx\tqy\tsx0\tsx1\tsy0\tsy1\tholonomy\tprojected\tz"){return Err("H120 ledger header mismatch".into())}
        let mut out = BTreeMap::new();
        for line in lines {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() != 16 {
                return Err("H120 ledger width".into());
            }
            let n = |i: usize| f[i].parse::<u64>().map_err(|_| format!("H120 number {i}"));
            let row = H120Row {
                arm: f[0].into(),
                slug: f[1].into(),
                q: n(2)?,
                e: n(3)?,
                eligible: n(4)? == 1,
                primary: n(5)? == 1,
                d: n(6)?,
                qx: n(7)?,
                qy: n(8)?,
                selected: [n(9)?, n(10)?, n(11)?, n(12)?],
                h: parse_point(f[13])?,
                projected: parse_point(f[14])?,
                z: n(15)?,
            };
            if out.insert((row.slug.clone(), row.q, row.d), row).is_some() {
                return Err("H120 duplicate row".into());
            }
        }
        Ok(out)
    }

    fn tuple(point: Point) -> Result<[u64; 4], String> {
        match point {
            Point::Finite(Quad(x0, x1), Quad(y0, y1)) => Ok([x0, x1, y0, y1]),
            Point::Zero => Err("H120 infinity tuple".into()),
        }
    }
    fn h120_select(
        model: Model,
        target: Point,
        r: u64,
        anti: &[Point],
        steps: &mut u64,
    ) -> Result<(Point, Point, String), String> {
        let rational = model.repeated((r + 1) / 2, target, steps)?;
        let mut best: Option<([u64; 4], Point, Point)> = None;
        let mut rational_count = 0;
        let mut spectrum = Vec::with_capacity(anti.len());
        for &t in anti {
            let point = model.add(rational, t)?;
            if model.add(point, model.frob(point))? != target {
                return Err("H120 verifier trace".into());
            }
            let h = model.sub(model.frob(point), point)?;
            spectrum.push(point_text(h));
            if point == rational {
                rational_count += 1;
                continue;
            }
            let key = tuple(point)?;
            if best.as_ref().map_or(true, |old| key < old.0) {
                best = Some((key, point, h))
            }
        }
        if rational_count != 1 {
            return Err("H120 verifier rational count".into());
        }
        spectrum.sort();
        let digest = sha_hex(spectrum.join("\n").as_bytes());
        let (_, point, h) = best.ok_or("H120 verifier empty fiber")?;
        Ok((point, h, digest))
    }
    fn index_table(
        model: Model,
        generator: Point,
        q: u64,
        steps: &mut u64,
    ) -> Result<BTreeMap<Point, u64>, String> {
        let mut out = BTreeMap::new();
        let mut point = Point::Zero;
        for i in 0..q {
            if out.insert(point, i).is_some() {
                return Err("H120 verifier index repeat".into());
            }
            point = model.add(point, generator)?;
            *steps += 1
        }
        if point != Point::Zero {
            return Err("H120 verifier index order".into());
        }
        Ok(out)
    }

    fn minv(x: u64, q: u64) -> Result<u64, String> {
        if x == 0 {
            return Err("H120 verifier zero inverse".into());
        }
        Ok({
            let mut a = x;
            let mut b = q;
            let (mut u, mut v) = (1_i128, 0_i128);
            while b != 0 {
                let k = a / b;
                (a, b) = (b, a - k * b);
                (u, v) = (v, u - k as i128 * v)
            }
            u.rem_euclid(q as i128) as u64
        })
    }
    fn bm(sequence: &[u64], q: u64) -> Result<Vec<u64>, String> {
        let mut c = vec![1];
        let mut old = vec![1];
        let mut l = 0;
        let mut shift = 1;
        let mut previous = 1;
        for n in 0..sequence.len() {
            let mut discrepancy = sequence[n] % q;
            for i in 1..=l {
                discrepancy =
                    (discrepancy + (c[i] as u128 * sequence[n - i] as u128 % q as u128) as u64) % q
            }
            if discrepancy == 0 {
                shift += 1;
                continue;
            }
            let saved = c.clone();
            let scale = ((discrepancy as u128 * minv(previous, q)? as u128) % q as u128) as u64;
            if c.len() < old.len() + shift {
                c.resize(old.len() + shift, 0)
            }
            for (i, &coefficient) in old.iter().enumerate() {
                let at = i + shift;
                let term = ((scale as u128 * coefficient as u128) % q as u128) as u64;
                c[at] = (c[at] + q - term) % q
            }
            if 2 * l <= n {
                l = n + 1 - l;
                old = saved;
                previous = discrepancy;
                shift = 1
            } else {
                shift += 1
            }
        }
        c.resize(l + 1, 0);
        Ok(c)
    }
    fn predict(sequence: &[u64], prefix: usize, recurrence: &[u64], q: u64) -> (u64, u64) {
        let order = recurrence.len() - 1;
        let mut generated = sequence[..prefix].to_vec();
        let mut matches = 0;
        for n in prefix..sequence.len() {
            let mut sum = 0_u64;
            for i in 1..=order {
                sum = (sum + (recurrence[i] as u128 * generated[n - i] as u128 % q as u128) as u64)
                    % q
            }
            let value = if sum == 0 { 0 } else { q - sum };
            matches += u64::from(value == sequence[n]);
            generated.push(value)
        }
        (matches, (sequence.len() - prefix) as u64)
    }
    fn trim(p: &mut Vec<u64>) {
        while p.last() == Some(&0) {
            p.pop();
        }
    }
    fn remainder(mut a: Vec<u64>, b: &[u64], q: u64) -> Result<Vec<u64>, String> {
        let mut divisor = b.to_vec();
        trim(&mut divisor);
        if divisor.is_empty() {
            return Err("H120 zero polynomial".into());
        }
        let lead_inv = minv(*divisor.last().unwrap(), q)?;
        trim(&mut a);
        while a.len() >= divisor.len() {
            let degree = a.len() - divisor.len();
            let factor = ((a[a.len() - 1] as u128 * lead_inv as u128) % q as u128) as u64;
            for (i, &coefficient) in divisor.iter().enumerate() {
                let at = degree + i;
                let term = ((factor as u128 * coefficient as u128) % q as u128) as u64;
                a[at] = (a[at] + q - term) % q
            }
            trim(&mut a)
        }
        Ok(a)
    }
    fn gcd_degree(mut a: Vec<u64>, mut b: Vec<u64>, q: u64) -> Result<usize, String> {
        trim(&mut a);
        trim(&mut b);
        while !b.is_empty() {
            let r = remainder(a, &b, q)?;
            a = b;
            b = r
        }
        Ok(a.len().saturating_sub(1))
    }
    fn cyclic_complexity(values: &[u64], q: u64) -> Result<usize, String> {
        let r = values.len();
        let mut xr = vec![0; r + 1];
        xr[0] = q - 1;
        xr[r] = 1;
        Ok(r - gcd_degree(values.to_vec(), xr, q)?)
    }
    fn floor_sqrt(n: u64) -> u64 {
        let mut z = 0;
        while (z + 1) * (z + 1) <= n {
            z += 1
        }
        z
    }
    fn spectrally_eligible(q: u64, e: u64, r: u64) -> bool {
        if e > floor_sqrt(r - 1) {
            return false;
        }
        let limit = (r as u128).pow(4);
        let mut power = 1_u128;
        for _ in 0..e {
            power *= q as u128;
            if power > limit {
                return false;
            }
        }
        true
    }

    fn h120_master() -> Result<[u8; 32], String> {
        let mut out = [0; 32];
        for (i, x) in out.iter_mut().enumerate() {
            *x = u8::from_str_radix(&H120_MASTER_HEX[2 * i..2 * i + 2], 16)
                .map_err(|e| e.to_string())?
        }
        Ok(out)
    }
    fn h120_child(domain: &str, h120_master: &[u8; 32], replicate: u64, slug: &str, q: u64) -> u64 {
        let mut bytes = Vec::new();
        bytes.extend_from_slice(domain.as_bytes());
        bytes.push(0);
        bytes.extend_from_slice(h120_master);
        bytes.extend_from_slice(&replicate.to_be_bytes());
        bytes.extend_from_slice(&(slug.len() as u16).to_be_bytes());
        bytes.extend_from_slice(slug.as_bytes());
        bytes.extend_from_slice(&q.to_be_bytes());
        u64::from_be_bytes(sha256_impl::sha256(&bytes)[..8].try_into().expect("eight"))
    }
    fn h120_splitmix(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn null_values(
        values: &[u64],
        r: u64,
        q: u64,
        h120_master: &[u8; 32],
        replicate: u64,
        slug: &str,
        receipt: &mut String,
    ) -> Vec<u64> {
        let pairs = ((r - 1) / 2) as usize;
        let pseed = h120_child(
            "h120-holonomy-cocycle-spectral-shift/pair-null-permutation/v1",
            h120_master,
            replicate,
            slug,
            q,
        );
        let oseed = h120_child(
            "h120-holonomy-cocycle-spectral-shift/pair-null-orientation/v1",
            h120_master,
            replicate,
            slug,
            q,
        );
        receipt.push_str(&format!(
            "pair-null-permutation\t{replicate}\t{slug}\t{q}\t{pseed}\n"
        ));
        receipt.push_str(&format!(
            "pair-null-orientation\t{replicate}\t{slug}\t{q}\t{oseed}\n"
        ));
        let source: Vec<u64> = (1..=pairs).map(|d| values[d]).collect();
        let mut permutation: Vec<usize> = (0..pairs).collect();
        let mut ps = pseed;
        for i in (1..pairs).rev() {
            let j = h120_splitmix(&mut ps) as usize % (i + 1);
            permutation.swap(i, j)
        }
        let mut out = vec![0; r as usize];
        let mut os = oseed;
        for d in 1..=pairs {
            let value = source[permutation[d - 1]];
            let chosen = if h120_splitmix(&mut os) & 1 == 1 && value != 0 {
                q - value
            } else {
                value
            };
            out[d] = chosen;
            out[r as usize - d] = if chosen == 0 { 0 } else { q - chosen }
        }
        out
    }

    fn json_bool(text: &str, key: &str) -> Result<bool, String> {
        let needle = format!("\"{key}\":");
        let at = text.find(&needle).ok_or_else(|| format!("missing {key}"))? + needle.len();
        if text[at..].starts_with("true") {
            Ok(true)
        } else if text[at..].starts_with("false") {
            Ok(false)
        } else {
            Err(format!("bad bool {key}"))
        }
    }
    fn displayed_start(text: &str, slug: &str, q: u64) -> Result<usize, String> {
        let needle = format!("\"slug\":\"{slug}\",\"q\":{q},");
        text.find(&needle)
            .ok_or_else(|| format!("H120 displayed sequence missing {slug}/{q}"))
    }
    fn displayed_arm(text: &str, slug: &str, q: u64) -> Result<String, String> {
        let start = displayed_start(text, slug, q)?;
        let tag = "{\"arm\":\"";
        let at = text[..start]
            .rfind(tag)
            .ok_or("H120 displayed arm missing")?
            + tag.len();
        Ok(text[at..].split('"').next().unwrap_or("").to_string())
    }
    fn displayed_string(text: &str, slug: &str, q: u64, key: &str) -> Result<String, String> {
        let start = displayed_start(text, slug, q)?;
        let tag = format!("\"{key}\":\"");
        let at = text[start..]
            .find(&tag)
            .ok_or_else(|| format!("H120 displayed {key} missing"))?
            + start
            + tag.len();
        Ok(text[at..].split('"').next().unwrap_or("").to_string())
    }
    fn displayed_u64(text: &str, slug: &str, q: u64, key: &str) -> Result<u64, String> {
        let start = displayed_start(text, slug, q)?;
        let tag = format!("\"{key}\":");
        let at = text[start..]
            .find(&tag)
            .ok_or_else(|| format!("H120 displayed {key} missing"))?
            + start
            + tag.len();
        let digits: String = text[at..]
            .chars()
            .take_while(char::is_ascii_digit)
            .collect();
        digits
            .parse()
            .map_err(|_| format!("H120 displayed {key} number"))
    }
    fn displayed_bool(text: &str, slug: &str, q: u64, key: &str) -> Result<bool, String> {
        let start = displayed_start(text, slug, q)?;
        let tag = format!("\"{key}\":");
        let at = text[start..]
            .find(&tag)
            .ok_or_else(|| format!("H120 displayed {key} missing"))?
            + start
            + tag.len();
        if text[at..].starts_with("true") {
            Ok(true)
        } else if text[at..].starts_with("false") {
            Ok(false)
        } else {
            Err(format!("H120 displayed {key} bool"))
        }
    }
    fn displayed_recurrence(text: &str, slug: &str, q: u64) -> Result<Vec<u64>, String> {
        let needle = format!("\"slug\":\"{slug}\",\"q\":{q},");
        let start = text
            .find(&needle)
            .ok_or_else(|| format!("H120 displayed sequence missing {slug}/{q}"))?;
        let tag = "\"recurrence\":[";
        let at = text[start..]
            .find(tag)
            .ok_or("H120 displayed recurrence missing")?
            + start
            + tag.len();
        let end = text[at..]
            .find(']')
            .ok_or("H120 displayed recurrence close missing")?
            + at;
        if at == end {
            return Ok(Vec::new());
        }
        text[at..end]
            .split(',')
            .map(|x| {
                x.parse::<u64>()
                    .map_err(|_| "H120 displayed recurrence number".to_string())
            })
            .collect()
    }

    fn h120_verify(
        seeds: &Path,
        result: &Path,
        ledger: &Path,
        streams: &Path,
    ) -> Result<(), String> {
        if file_hash(seeds)? != H120_SEEDS_SHA256 {
            return Err("H120 verifier seed hash".into());
        }
        let result_text = fs::read_to_string(result).map_err(|e| e.to_string())?;
        let ledger_text = fs::read_to_string(ledger).map_err(|e| e.to_string())?;
        let streams_text = fs::read_to_string(streams).map_err(|e| e.to_string())?;
        if json_string(&result_text, "protocol_id")? != H120_PROTOCOL
            || json_string(&result_text, "ledger_sha256")? != sha_hex(ledger_text.as_bytes())
            || json_string(&result_text, "seed_streams_sha256")? != sha_hex(streams_text.as_bytes())
        {
            return Err("H120 verifier binding".into());
        }
        let rows = h120_parse_ledger(&ledger_text)?;
        let expected_rows: usize = H120_PANEL_REVERSE
            .iter()
            .map(|s| (s.r - 1) as usize * s.projections.len())
            .sum();
        if rows.len() != expected_rows {
            return Err("H120 ledger population".into());
        }
        let mut steps = 0;
        let mut sequences = Vec::new();
        let mut spectrum_checks = 0_u64;
        for spec in H120_PANEL_REVERSE.iter().rev() {
            let model = Model {
                p: spec.p,
                a: spec.a,
                b: spec.b,
                nonsquare: spec.nu,
            };
            let anti = model.anti_fixed_reverse()?;
            if anti.len() as u64 != spec.m {
                return Err(format!("{} anti size", spec.slug));
            }
            let generator = Point::Finite(Quad(spec.gx, 0), Quad(spec.gy, 0));
            let mut target = Point::Zero;
            let mut spectrum_digest: Option<String> = None;
            for d in 1..spec.r {
                target = model.add(target, generator)?;
                steps += 1;
                let (selected, h, digest) = h120_select(model, target, spec.r, &anti, &mut steps)?;
                if let Some(expected) = &spectrum_digest {
                    if expected != &digest {
                        return Err("H120 target-dependent spectrum".into());
                    }
                } else {
                    spectrum_digest = Some(digest)
                }
                spectrum_checks += 1;
                for projection in spec.projections.iter().rev() {
                    let row = rows
                        .get(&(spec.slug.to_string(), projection.q, d))
                        .ok_or("H120 row missing")?;
                    if row.arm != spec.arm
                        || row.e != projection.e
                        || row.eligible != spectrally_eligible(projection.q, projection.e, spec.r)
                        || row.primary != (projection.q == spec.primary_q)
                        || row.qx
                            != match target {
                                Point::Finite(Quad(x, 0), _) => x,
                                _ => u64::MAX,
                            }
                        || row.qy
                            != match target {
                                Point::Finite(_, Quad(y, 0)) => y,
                                _ => u64::MAX,
                            }
                        || row.selected != tuple(selected)?
                        || row.h != h
                    {
                        return Err("H120 reconstructed row mismatch".into());
                    }
                    let v = Point::Finite(Quad(projection.vx, 0), Quad(0, projection.vy));
                    let table = index_table(model, v, projection.q, &mut steps)?;
                    let projected = model.repeated(spec.m / projection.q, h, &mut steps)?;
                    let z = *table
                        .get(&projected)
                        .ok_or("H120 projected index missing")?;
                    if (row.projected, row.z) != (projected, z) {
                        return Err("H120 projected row mismatch".into());
                    }
                }
            }
            for projection in spec.projections.iter().rev() {
                let mut values = vec![0; spec.r as usize];
                for d in 1..spec.r {
                    values[d as usize] = rows[&(spec.slug.to_string(), projection.q, d)].z
                }
                let prefix = (2 * floor_sqrt(spec.r - 1)) as usize;
                let recurrence = bm(&values[..prefix], projection.q)?;
                let (matches, total) = predict(&values, prefix, &recurrence, projection.q);
                let cyclic = cyclic_complexity(&values, projection.q)?;
                let order = recurrence.len() - 1;
                let exact = order > 0
                    && order == cyclic
                    && order <= floor_sqrt(spec.r - 1) as usize
                    && matches == total;
                let delta = (0..values.len())
                    .map(|d| {
                        (values[(d + 1) % values.len()] + projection.q - values[d]) % projection.q
                    })
                    .map(|x| x.to_string())
                    .collect::<Vec<_>>()
                    .join(",");
                let displayed_generator = format!("{},0,0,{}", projection.vx, projection.vy);
                if displayed_recurrence(&result_text, spec.slug, projection.q)? != recurrence
                    || displayed_arm(&result_text, spec.slug, projection.q)? != spec.arm
                    || displayed_u64(&result_text, spec.slug, projection.q, "e")? != projection.e
                    || displayed_bool(&result_text, spec.slug, projection.q, "eligible")?
                        != spectrally_eligible(projection.q, projection.e, spec.r)
                    || displayed_bool(&result_text, spec.slug, projection.q, "primary")?
                        != (projection.q == spec.primary_q)
                    || displayed_string(
                        &result_text,
                        spec.slug,
                        projection.q,
                        "projection_generator",
                    )? != displayed_generator
                    || displayed_string(&result_text, spec.slug, projection.q, "difference_sha256")?
                        != sha_hex(delta.as_bytes())
                    || displayed_u64(&result_text, spec.slug, projection.q, "B")?
                        != floor_sqrt(spec.r - 1)
                    || displayed_u64(&result_text, spec.slug, projection.q, "prefix_order")?
                        != order as u64
                    || displayed_u64(&result_text, spec.slug, projection.q, "cyclic_order")?
                        != cyclic as u64
                    || displayed_bool(
                        &result_text,
                        spec.slug,
                        projection.q,
                        "cyclic_multiple_of_e",
                    )? != (cyclic as u64 % projection.e == 0)
                    || displayed_u64(&result_text, spec.slug, projection.q, "heldout_matches")?
                        != matches
                    || displayed_u64(&result_text, spec.slug, projection.q, "heldout_total")?
                        != total
                    || displayed_bool(&result_text, spec.slug, projection.q, "exact_short")?
                        != exact
                {
                    return Err("H120 displayed sequence mismatch".into());
                }
                sequences.push((spec, projection, values, matches, total, order, cyclic))
            }
        }
        let primaries: Vec<_> = sequences
            .iter()
            .filter(|(s, p, _, _, _, _, _)| s.arm == "stress" && p.q == s.primary_q)
            .collect();
        let observed: u64 = primaries.iter().map(|x| x.3).sum();
        let exact_count = primaries
            .iter()
            .filter(|(s, _, _, matches, total, order, cyclic)| {
                *order > 0
                    && order == cyclic
                    && *order <= floor_sqrt(s.r - 1) as usize
                    && matches == total
            })
            .count() as u64;
        let h120_master = h120_master()?;
        let mut expected_streams = String::from("kind\treplicate\tslug\tq\tseed\n");
        let mut exceedances = 0;
        for replicate in 0..H120_REPLICATES {
            let mut statistic = 0;
            for (spec, projection, values, _, _, _, _) in &primaries {
                let null = null_values(
                    values,
                    spec.r,
                    projection.q,
                    &h120_master,
                    replicate,
                    spec.slug,
                    &mut expected_streams,
                );
                let prefix = (2 * floor_sqrt(spec.r - 1)) as usize;
                let recurrence = bm(&null[..prefix], projection.q)?;
                statistic += predict(&null, prefix, &recurrence, projection.q).0
            }
            exceedances += u64::from(statistic >= observed)
        }
        let mut planted_failures = 0_u64;
        let mut rational_zero_failures = 0_u64;
        for (spec, projection, _, _, _, _, _) in &sequences {
            let prefix = (2 * floor_sqrt(spec.r - 1)) as usize;
            let mut planted = vec![0_u64, 1];
            while planted.len() < spec.r as usize {
                let n = planted.len();
                planted.push((planted[n - 1] + planted[n - 2]) % projection.q)
            }
            let recurrence = bm(&planted[..prefix], projection.q)?;
            let (matches, total) = predict(&planted, prefix, &recurrence, projection.q);
            planted_failures += u64::from(recurrence.len() != 3 || matches != total);
            let zero = vec![0_u64; spec.r as usize];
            let zero_recurrence = bm(&zero[..prefix], projection.q)?;
            let (zero_matches, zero_total) = predict(&zero, prefix, &zero_recurrence, projection.q);
            rational_zero_failures += u64::from(
                !zero_recurrence.is_empty() && zero_recurrence.len() != 1
                    || zero_matches != zero_total
                    || cyclic_complexity(&zero, projection.q)? != 0,
            )
        }
        let association = (exceedances + 1) * 20 <= 4097;
        let verdict = if exact_count == 4 {
            "EXACT_SHORT_RECURRENCES_REQUIRE_SPECTRAL_RECOVERY"
        } else if association {
            "PREFIX_ASSOCIATED_NONEXACT"
        } else {
            "NO_SHORT_RECURRENCE"
        };
        if streams_text != expected_streams
            || json_string(&result_text, "verdict")? != verdict
            || json_u64(&result_text, "curves")? != 8
            || json_u64(&result_text, "sequences")? != sequences.len() as u64
            || json_u64(&result_text, "stress_primaries")? != 4
            || json_u64(&result_text, "observed_heldout_matches")? != observed
            || json_u64(&result_text, "null_exceedances")? != exceedances
            || json_u64(&result_text, "empirical_p_num")? != exceedances + 1
            || json_u64(&result_text, "empirical_p_den")? != 4097
            || json_u64(&result_text, "exact_primary_count")? != exact_count
            || json_u64(&result_text, "spectral_recoveries")? != 0
            || json_bool(&result_text, "association_pass")? != association
            || json_u64(&result_text, "basis_mismatches")? != 0
            || json_u64(&result_text, "negation_mismatches")? != 0
            || json_u64(&result_text, "spectrum_checks")? != spectrum_checks
            || json_u64(&result_text, "planted_failures")? != planted_failures
            || json_u64(&result_text, "rational_zero_failures")? != rational_zero_failures
        {
            return Err("H120 result metric mismatch".into());
        }
        println!("h120 independent verifier: pass rows={} sequences={} repeated_add_steps={} result_sha256={}",rows.len(),sequences.len(),steps,sha_hex(result_text.as_bytes()));
        Ok(())
    }

    fn h120_selftest() -> Result<(), String> {
        let fibonacci = vec![0, 1, 1, 2, 3, 0, 3, 3, 1, 4, 0, 4];
        let recurrence = bm(&fibonacci[..8], 5)?;
        let (matches, total) = predict(&fibonacci, 8, &recurrence, 5);
        let constant = vec![1; 7];
        if recurrence.len() != 3
            || matches != total
            || cyclic_complexity(&constant, 5)? != 1
            || cyclic_complexity(&vec![0; 7], 5)? != 0
        {
            return Err("H120 verifier h120_selftest".into());
        }
        println!("h120 independent verifier h120_selftest: pass");
        Ok(())
    }
    pub fn entry() -> Result<(), String> {
        let args: Vec<String> = std::env::args().collect();
        match args.get(1).map(String::as_str) {
            Some("--selftest") if args.len() == 2 => h120_selftest(),
            Some("verify") if args.len() == 6 => h120_verify(
                Path::new(&args[2]),
                Path::new(&args[3]),
                Path::new(&args[4]),
                Path::new(&args[5]),
            ),
            _ => Err("usage: h120_verify --selftest | verify SEEDS RESULT LEDGER STREAMS".into()),
        }
    }
}
fn main() {
    if let Err(e) = inherited::entry() {
        eprintln!("h120 verifier error: {e}");
        std::process::exit(1)
    }
}
