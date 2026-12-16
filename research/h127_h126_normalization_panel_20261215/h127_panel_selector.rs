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
    j: u64,
}

const EXCLUDED: &[(u64, u64, u64)] = &[
    (103, 1, 4),
    (109, 1, 32),
    (127, 1, 7),
    (139, 1, 3),
    (151, 1, 3),
    (157, 1, 4),
    (163, 1, 4),
    (181, 1, 5),
    (193, 1, 5),
    (199, 1, 3),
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
        let mut witnessed_composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witnessed_composite = false;
                break;
            }
        }
        if witnessed_composite {
            return false;
        }
    }
    true
}

fn discriminant_factor(a: u64, b: u64, p: u64) -> u64 {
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
    let four_a3 = mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p);
    let numerator = mul_mod(1728 % p, four_a3, p);
    mul_mod(
        numerator,
        pow_mod(discriminant_factor(a, b, p), p - 2, p),
        p,
    )
}

fn select() -> Result<Vec<CurveSpec>, String> {
    let excluded: BTreeSet<(u64, u64, u64)> = EXCLUDED.iter().copied().collect();
    let mut seen_j = BTreeSet::<(u64, u64)>::new();
    let mut panel = Vec::new();
    let mut p = 211_u64;
    while panel.len() < 5 {
        if is_prime(p) && p % 3 == 1 {
            'curve: for a in 1..p {
                for b in 1..p {
                    if discriminant_factor(a, b, p) == 0 || excluded.contains(&(p, a, b)) {
                        continue;
                    }
                    let j = curve_j(a, b, p);
                    if j == 0 || j == 1728 % p || seen_j.contains(&(p, j)) {
                        continue;
                    }
                    let affine = points(p, a, b);
                    let r = affine.len() as u64 + 1;
                    if r <= p / 2 || !is_prime(r) {
                        continue;
                    }
                    let generator = *affine.first().ok_or("empty affine curve")?;
                    panel.push(CurveSpec {
                        p,
                        a,
                        b,
                        r,
                        generator,
                        j,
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
    let mut output = String::from("{\n  \"format\": \"h127-h126-fresh-panel-v1\",\n");
    output.push_str("  \"selector_reads_target_features\": false,\n");
    output.push_str("  \"selector_reads_scalar_labels\": false,\n");
    output.push_str("  \"selector_start_prime\": 211,\n");
    output.push_str("  \"curves\": [\n");
    for (index, spec) in panel.iter().enumerate() {
        let comma = if index + 1 == panel.len() { "" } else { "," };
        output.push_str(&format!(
            "    {{\"id\":\"h127-fp{}-a{}-b{}-r{}\",\"p\":{},\"a\":{},\"b\":{},\"r\":{},\"j\":{},\"generator\":{{\"x\":{},\"y\":{}}}}}{}\n",
            spec.p,
            spec.a,
            spec.b,
            spec.r,
            spec.p,
            spec.a,
            spec.b,
            spec.r,
            spec.j,
            spec.generator.x,
            spec.generator.y,
            comma
        ));
    }
    output.push_str("  ]\n}\n");
    output
}

fn self_test() -> Result<(), String> {
    for n in 0..1000 {
        let slow = n >= 2 && (2..n).all(|divisor| n % divisor != 0);
        if is_prime(n) != slow {
            return Err(format!("primality mismatch at {n}"));
        }
    }
    let e43 = points(43, 0, 7);
    if e43.len() + 1 != 31 || e43.first() != Some(&Point { x: 2, y: 12 }) {
        return Err("F43 curve fixture failed".to_string());
    }
    let panel = select()?;
    if panel.len() != 5
        || panel.iter().any(|curve| {
            curve.p % 3 != 1
                || !is_prime(curve.p)
                || !is_prime(curve.r)
                || curve.j == 0
                || curve.j == 1728 % curve.p
                || EXCLUDED.contains(&(curve.p, curve.a, curve.b))
        })
    {
        return Err("fresh-panel invariant failed".to_string());
    }
    println!("h127 panel selector self-test: pass curves={}", panel.len());
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--self-test" => self_test(),
        [_, flag, path] if flag == "--select" => {
            let panel = select()?;
            fs::write(path, json(&panel)).map_err(|error| error.to_string())?;
            println!("h127 panel selector: curves={} output={path}", panel.len());
            Ok(())
        }
        _ => Err("usage: h127-panel-selector --self-test | --select PANEL.json".to_string()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("h127 panel selector: {error}");
        std::process::exit(1);
    }
}
