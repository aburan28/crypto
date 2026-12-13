#[allow(dead_code)]
mod inherited {
    include!("h117_quadratic_trace_holonomy.rs");

    const MIN_P: u64 = 599;
    const MAX_P: u64 = 1199;
    const CURVES: usize = 4;
    const MAX_A: u64 = 8;
    const MAX_FACTOR: u64 = 13;
    const EXCLUDED_PRIMES: [u64; 8] = [211, 223, 241, 263, 347, 431, 443, 587];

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
                let mut e = 0_u32;
                while n % q == 0 {
                    n /= q;
                    e += 1;
                }
                out.push((q, e));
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
            .map(|(q, e)| {
                if *e == 1 {
                    q.to_string()
                } else {
                    format!("{q}^{e}")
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

    fn h119_least_nonsquare(p: u64, ops: &mut Ops) -> Result<u64, String> {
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

    fn entry() -> Result<(), String> {
        let mut chosen = 0_usize;
        let mut seen_j = BTreeSet::new();
        println!("slug\tp\tA\tB\tr\ttrace\tm\tfactors\tj\tnu\tgx\tgy\tux\tuy");
        for p in MIN_P..=MAX_P {
            if !prime(p) || p % 4 != 3 || EXCLUDED_PRIMES.contains(&p) {
                continue;
            }
            let mut selected_this_prime = false;
            for a in 1..=MAX_A {
                for b in 1..p {
                    let mut ops = Ops::default();
                    let nu = h119_least_nonsquare(p, &mut ops)?;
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
                    let trace = (p + 1 - r) as i64;
                    let m = p + 1 + trace as u64;
                    let factors = prime_factors(m);
                    if factors.iter().any(|(q, _)| *q > MAX_FACTOR) {
                        continue;
                    }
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
                    let mut u = None;
                    for &point in anti.iter().filter(|&&point| point != Pt::O) {
                        if exact_order(curve, point, m, &factors, &mut ops)? {
                            u = Some(point);
                            break;
                        }
                    }
                    let Some(u) = u else { continue };
                    let (gx, gy) = affine_xy(g)?;
                    let (ux, uy) = anti_xy(u)?;
                    println!(
                        "h119-{p}-{a}-{b}\t{p}\t{a}\t{b}\t{r}\t{trace}\t{m}\t{}\t{j}\t{nu}\t{gx}\t{gy}\t{ux}\t{uy}",
                        factor_text(&factors)
                    );
                    seen_j.insert(j);
                    chosen += 1;
                    selected_this_prime = true;
                    break;
                }
                if selected_this_prime {
                    break;
                }
            }
            if chosen == CURVES {
                break;
            }
        }
        if chosen != CURVES {
            return Err(format!("selected {chosen} curves, expected {CURVES}"));
        }
        Ok(())
    }

    fn h119_selftest() -> Result<(), String> {
        if !prime(599)
            || prime(600)
            || prime_factors(3 * 5 * 5 * 11) != vec![(3, 1), (5, 2), (11, 1)]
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
        println!("h119 structural panel selector selftest: pass");
        Ok(())
    }

    pub fn main_entry() -> Result<(), String> {
        match std::env::args().nth(1).as_deref() {
            Some("--selftest") => h119_selftest(),
            None => entry(),
            _ => Err("usage: h119_smooth_holonomy_panel_select [--selftest]".to_string()),
        }
    }
}

fn main() {
    if let Err(error) = inherited::main_entry() {
        eprintln!("h119 smooth holonomy panel selector error: {error}");
        std::process::exit(1);
    }
}
