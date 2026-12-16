#[allow(dead_code)]
mod inherited {
    include!("h117_quadratic_trace_holonomy.rs");

    const MIN_P: u64 = 449;
    const MAX_P: u64 = 997;
    const CURVES_PER_ARM: usize = 4;
    const MAX_A: u64 = 8;
    const EXCLUDED_PRIMES: [u64; 12] = [
        211, 223, 241, 263, 347, 431, 443, 587, 599, 643, 683, 691,
    ];

    #[derive(Clone)]
    struct Projection {
        q: u64,
        exponent: u32,
        extension_degree: u64,
        eligible: bool,
        vx: u64,
        vy: u64,
    }

    fn prime(n: u64) -> bool {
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

    fn prime_factors(mut n: u64) -> Vec<(u64, u32)> {
        let mut out = Vec::new();
        let mut q = 2_u64;
        while q * q <= n {
            if n % q == 0 {
                let mut exponent = 0_u32;
                while n % q == 0 {
                    n /= q;
                    exponent += 1;
                }
                out.push((q, exponent));
            }
            q += 1;
        }
        if n > 1 {
            out.push((n, 1));
        }
        out
    }

    fn factor_text(factors: &[(u64, u32)]) -> String {
        factors
            .iter()
            .map(|(q, exponent)| {
                if *exponent == 1 {
                    q.to_string()
                } else {
                    format!("{q}^{exponent}")
                }
            })
            .collect::<Vec<_>>()
            .join("*")
    }

    fn point_count(curve: Curve, ops: &mut Ops) -> u64 {
        let mut count = 1_u64;
        for x in 0..curve.p {
            let x2 = curve.fp_mul(x, x, ops);
            let x3 = curve.fp_mul(x2, x, ops);
            let ax = curve.fp_mul(curve.a, x, ops);
            let rhs = curve.fp_add(curve.fp_add(x3, ax, ops), curve.b, ops);
            count += match curve.legendre(rhs, ops) {
                -1 => 0,
                0 => 1,
                1 => 2,
                _ => unreachable!(),
            };
        }
        count
    }

    fn j_invariant(curve: Curve, ops: &mut Ops) -> Result<u64, String> {
        let a2 = curve.fp_mul(curve.a, curve.a, ops);
        let a3 = curve.fp_mul(a2, curve.a, ops);
        let four_a3 = curve.fp_mul(4 % curve.p, a3, ops);
        let b2 = curve.fp_mul(curve.b, curve.b, ops);
        let twenty_seven_b2 = curve.fp_mul(27 % curve.p, b2, ops);
        let denominator = curve.fp_add(four_a3, twenty_seven_b2, ops);
        if denominator == 0 {
            return Err("singular curve".to_string());
        }
        let numerator = curve.fp_mul(1728 % curve.p, four_a3, ops);
        let inverse = curve.fp_inv(denominator, ops)?;
        Ok(curve.fp_mul(numerator, inverse, ops))
    }

    fn h120_least_nonsquare(p: u64, ops: &mut Ops) -> Result<u64, String> {
        let probe = Curve {
            p,
            a: 0,
            b: 0,
            nu: 0,
        };
        (2..p)
            .find(|&x| probe.legendre(x, ops) == -1)
            .ok_or_else(|| "no quadratic nonresidue".to_string())
    }

    fn exact_order(
        curve: Curve,
        point: Pt,
        order: u64,
        factors: &[(u64, u32)],
        ops: &mut Ops,
    ) -> Result<bool, String> {
        if point == Pt::O || curve.mul(order, point, ops)? != Pt::O {
            return Ok(false);
        }
        for &(q, _) in factors {
            if curve.mul(order / q, point, ops)? == Pt::O {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn affine_xy(point: Pt) -> Result<(u64, u64), String> {
        match point {
            Pt::A {
                x: F2 { a: x, b: 0 },
                y: F2 { a: y, b: 0 },
            } => Ok((x, y)),
            _ => Err("expected affine base-field point".to_string()),
        }
    }

    fn anti_xy(point: Pt) -> Result<(u64, u64), String> {
        match point {
            Pt::A {
                x: F2 { a: x, b: 0 },
                y: F2 { a: 0, b: y },
            } => Ok((x, y)),
            _ => Err("expected affine anti-fixed point".to_string()),
        }
    }

    fn floor_sqrt(n: u64) -> u64 {
        let mut root = 0_u64;
        while (root + 1) * (root + 1) <= n {
            root += 1;
        }
        root
    }

    fn multiplicative_order(base: u64, modulus: u64) -> Result<u64, String> {
        if base % modulus == 0 {
            return Err("nonunit in multiplicative-order computation".to_string());
        }
        let mut value = 1_u64;
        for exponent in 1..modulus {
            value = ((value as u128 * (base % modulus) as u128) % modulus as u128) as u64;
            if value == 1 {
                return Ok(exponent);
            }
        }
        Err("multiplicative order not found".to_string())
    }

    fn power_leq(base: u64, mut exponent: u64, bound: u128) -> bool {
        let mut accumulator = 1_u128;
        let mut power = base as u128;
        while exponent > 0 {
            if exponent & 1 == 1 {
                let Some(next) = accumulator.checked_mul(power) else {
                    return false;
                };
                if next > bound {
                    return false;
                }
                accumulator = next;
            }
            exponent >>= 1;
            if exponent > 0 {
                power = match power.checked_mul(power) {
                    Some(next) if next <= bound => next,
                    _ => bound + 1,
                };
            }
        }
        true
    }

    fn projection_text(projections: &[Projection]) -> String {
        projections
            .iter()
            .map(|projection| {
                format!(
                    "{}:{}:{}:{}:{}:{}",
                    projection.q,
                    projection.exponent,
                    projection.extension_degree,
                    u8::from(projection.eligible),
                    projection.vx,
                    projection.vy
                )
            })
            .collect::<Vec<_>>()
            .join(",")
    }

    fn entry() -> Result<(), String> {
        let mut stress_count = 0_usize;
        let mut control_count = 0_usize;
        let mut seen_j = BTreeSet::new();
        println!(
            "arm\tslug\tp\tA\tB\tr\ttrace\tm\tfactors\tj\tnu\tgx\tgy\tprimary_q\tprimary_e\tprojections"
        );
        for p in MIN_P..=MAX_P {
            if !prime(p) || p % 4 != 3 || EXCLUDED_PRIMES.contains(&p) {
                continue;
            }
            let mut selected_this_prime = false;
            for a in 1..=MAX_A {
                for b in 1..p {
                    let mut ops = Ops::default();
                    let nu = h120_least_nonsquare(p, &mut ops)?;
                    let curve = Curve { p, a, b, nu };
                    let j = match j_invariant(curve, &mut ops) {
                        Ok(value) => value,
                        Err(_) => continue,
                    };
                    if seen_j.contains(&j) {
                        continue;
                    }
                    let r = point_count(curve, &mut ops);
                    if !prime(r) || r % 2 == 0 || r >= p + 1 {
                        continue;
                    }
                    let trace = p + 1 - r;
                    let m = p + 1 + trace;
                    let factors = prime_factors(m);
                    let base = curve.base_points(&mut ops);
                    if base.len() as u64 != r {
                        return Err("base enumeration disagrees with point count".to_string());
                    }
                    let g = *base
                        .iter()
                        .find(|&&point| point != Pt::O)
                        .ok_or("empty base group")?;
                    if !exact_order(curve, g, r, &prime_factors(r), &mut ops)? {
                        return Err("least base point has wrong order".to_string());
                    }
                    let anti = curve.anti_fixed(&mut ops)?;
                    if anti.len() as u64 != m {
                        continue;
                    }
                    let sqrt_bound = floor_sqrt(r - 1);
                    let r4 = (r as u128).pow(4);
                    let mut projections = Vec::new();
                    for &(q, exponent) in &factors {
                        let extension_degree = multiplicative_order(q, r)?;
                        let eligible = extension_degree <= sqrt_bound
                            && power_leq(q, extension_degree, r4);
                        let v = anti
                            .iter()
                            .copied()
                            .filter(|&point| point != Pt::O)
                            .find_map(|point| {
                                exact_order(curve, point, q, &[(q, 1)], &mut ops)
                                    .ok()
                                    .filter(|&yes| yes)
                                    .map(|_| point)
                            })
                            .ok_or("anti-fixed prime-order projection point missing")?;
                        let (vx, vy) = anti_xy(v)?;
                        projections.push(Projection {
                            q,
                            exponent,
                            extension_degree,
                            eligible,
                            vx,
                            vy,
                        });
                    }
                    projections.sort_by_key(|projection| (projection.extension_degree, projection.q));
                    let has_eligible = projections.iter().any(|projection| projection.eligible);
                    let arm = if has_eligible && stress_count < CURVES_PER_ARM {
                        "stress"
                    } else if !has_eligible && control_count < CURVES_PER_ARM {
                        "control"
                    } else {
                        continue;
                    };
                    let primary = projections
                        .iter()
                        .find(|projection| projection.eligible)
                        .unwrap_or(&projections[0]);
                    let (gx, gy) = affine_xy(g)?;
                    println!(
                        "{arm}\th120-{arm}-{p}-{a}-{b}\t{p}\t{a}\t{b}\t{r}\t{trace}\t{m}\t{}\t{j}\t{nu}\t{gx}\t{gy}\t{}\t{}\t{}",
                        factor_text(&factors),
                        primary.q,
                        primary.extension_degree,
                        projection_text(&projections)
                    );
                    seen_j.insert(j);
                    if arm == "stress" {
                        stress_count += 1;
                    } else {
                        control_count += 1;
                    }
                    selected_this_prime = true;
                    break;
                }
                if selected_this_prime {
                    break;
                }
            }
            if stress_count == CURVES_PER_ARM && control_count == CURVES_PER_ARM {
                break;
            }
        }
        if stress_count != CURVES_PER_ARM || control_count != CURVES_PER_ARM {
            return Err(format!(
                "selected stress={stress_count} control={control_count}, expected {CURVES_PER_ARM} each"
            ));
        }
        Ok(())
    }

    fn h120_selftest() -> Result<(), String> {
        if !prime(449)
            || prime(450)
            || prime_factors(3 * 5 * 5 * 11) != vec![(3, 1), (5, 2), (11, 1)]
            || floor_sqrt(48) != 6
            || multiplicative_order(3, 13)? != 3
            || !power_leq(3, 5, 243)
            || power_leq(3, 6, 243)
        {
            return Err("integer self-test failed".to_string());
        }
        let mut ops = Ops::default();
        let curve = Curve {
            p: 11,
            a: 1,
            b: 6,
            nu: 2,
        };
        if point_count(curve, &mut ops) != 13 || j_invariant(curve, &mut ops)? != 6 {
            return Err("curve self-test failed".to_string());
        }
        println!("h120 structural panel selector selftest: pass");
        Ok(())
    }

    pub fn main_entry() -> Result<(), String> {
        match std::env::args().nth(1).as_deref() {
            Some("--selftest") => h120_selftest(),
            None => entry(),
            _ => Err("usage: h120_holonomy_cocycle_panel_select [--selftest]".to_string()),
        }
    }
}

fn main() {
    if let Err(error) = inherited::main_entry() {
        eprintln!("h120 holonomy cocycle panel selector error: {error}");
        std::process::exit(1);
    }
}
