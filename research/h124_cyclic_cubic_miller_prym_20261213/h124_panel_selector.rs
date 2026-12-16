use std::collections::BTreeSet;
use std::env;
use std::fs;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct CurveSpec {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    generator: Point,
}

const EXCLUDED: &[(u64, u64, u64)] = &[
    (43, 0, 7),
    (47, 1, 4),
    (59, 1, 7),
    (67, 1, 2),
    (211, 1, 7),
    (241, 1, 5),
    (607, 1, 7),
    (617, 1, 32),
    (631, 1, 5),
];

fn add_mod(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 + y as u128) % p as u128) as u64
}

fn mul_mod(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}

fn pow_mod(mut base: u64, mut exponent: u64, p: u64) -> u64 {
    let mut result = 1_u64;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = mul_mod(result, base, p);
        }
        base = mul_mod(base, base, p);
        exponent >>= 1;
    }
    result
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2_u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n % small == 0 {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0_u32;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    for base in [2_u64, 3, 5, 7, 11, 13, 17] {
        if base >= n {
            continue;
        }
        let mut x = pow_mod(base, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

fn discriminant(a: u64, b: u64, p: u64) -> u64 {
    add_mod(
        mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p),
        mul_mod(27, mul_mod(b, b, p), p),
        p,
    )
}

fn points(p: u64, a: u64, b: u64) -> Vec<Point> {
    let mut square_roots = vec![Vec::<u64>::new(); p as usize];
    for y in 0..p {
        square_roots[mul_mod(y, y, p) as usize].push(y);
    }
    let mut output = Vec::new();
    for x in 0..p {
        let rhs = add_mod(
            add_mod(mul_mod(x, mul_mod(x, x, p), p), mul_mod(a, x, p), p),
            b,
            p,
        );
        for &y in &square_roots[rhs as usize] {
            output.push(Point { x, y });
        }
    }
    output
}

fn curve_j(a: u64, b: u64, p: u64) -> u64 {
    let numerator = mul_mod(1728 % p, mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p), p);
    let denominator = discriminant(a, b, p);
    mul_mod(numerator, pow_mod(denominator, p - 2, p), p)
}

fn select() -> Result<Vec<CurveSpec>, String> {
    let excluded: BTreeSet<(u64, u64, u64)> = EXCLUDED.iter().copied().collect();
    let mut seen_j = BTreeSet::<(u64, u64)>::new();
    let mut panel = Vec::new();
    let mut p = 103_u64;
    while panel.len() < 5 {
        if is_prime(p) && p % 3 == 1 {
            'curve: for a in 1..p {
                for b in 1..p {
                    if discriminant(a, b, p) == 0 || excluded.contains(&(p, a, b)) {
                        continue;
                    }
                    let affine = points(p, a, b);
                    let r = affine.len() as u64 + 1;
                    if r <= p / 2 || !is_prime(r) {
                        continue;
                    }
                    let j = curve_j(a, b, p);
                    if seen_j.contains(&(p, j)) {
                        continue;
                    }
                    let generator = *affine.first().ok_or("empty affine curve")?;
                    panel.push(CurveSpec {
                        p,
                        a,
                        b,
                        r,
                        generator,
                    });
                    seen_j.insert((p, j));
                    break 'curve;
                }
            }
        }
        p += 1;
        if p > 10_000 {
            return Err("selector exhausted p<=10000".to_string());
        }
    }
    Ok(panel)
}

fn json(panel: &[CurveSpec]) -> String {
    let mut output = String::from("{\n  \"format\": \"h124-structural-panel-v1\",\n");
    output.push_str("  \"selector_reads_target_features\": false,\n");
    output.push_str("  \"selector_reads_scalar_labels\": false,\n");
    output.push_str("  \"curves\": [\n");
    for (index, spec) in panel.iter().enumerate() {
        let comma = if index + 1 == panel.len() { "" } else { "," };
        output.push_str(&format!(
            "    {{\"id\":\"h124-fp{}-a{}-b{}-r{}\",\"p\":{},\"a\":{},\"b\":{},\"r\":{},\"generator\":{{\"x\":{},\"y\":{}}}}}{}\n",
            spec.p, spec.a, spec.b, spec.r, spec.p, spec.a, spec.b, spec.r, spec.generator.x, spec.generator.y, comma
        ));
    }
    output.push_str("  ]\n}\n");
    output
}

fn selftest() -> Result<(), String> {
    for n in 0..1000 {
        let slow = n >= 2 && (2..n).all(|divisor| n % divisor != 0);
        if is_prime(n) != slow {
            return Err(format!("primality mismatch at {n}"));
        }
    }
    let p = 7;
    if add_mod(6, 6, p) != 5 || mul_mod(6, 6, p) != 1 || pow_mod(3, 5, p) != 5 {
        return Err("field arithmetic fixture failed".to_string());
    }
    let e43 = points(43, 0, 7);
    if e43.len() + 1 != 31 || e43.first() != Some(&Point { x: 2, y: 12 }) {
        return Err("F43 curve fixture failed".to_string());
    }
    println!("h124 panel selector selftest: pass");
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, path] if flag == "--select" => {
            let panel = select()?;
            fs::write(path, json(&panel)).map_err(|error| error.to_string())?;
            println!("h124 panel selector: curves={} output={path}", panel.len());
            Ok(())
        }
        _ => Err("usage: h124-panel-selector --selftest | --select PANEL.json".to_string()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
