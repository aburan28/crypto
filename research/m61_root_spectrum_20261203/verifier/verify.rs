//! Independent, dependency-free replay of the root-base pair-spectrum panel.
//!
//! Compile with `rustc -O verify.rs -o verify`, then pass the producer TSV.
//! The verifier rebuilds every statistic from the public curve parameters;
//! producer rows supply no curve points or intermediate data.

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;

const HEADER: [&str; 24] = [
    "k",
    "p",
    "n",
    "g",
    "B",
    "pair_additions",
    "infinity_outputs",
    "D",
    "dft_nonzero",
    "nonzero_orbit_keys",
    "orbit_singletons",
    "orbit_complete",
    "orbit_max",
    "overlap_min",
    "overlap_median_twice",
    "overlap_max",
    "overlap_nonempty_shifts",
    "displacement_checks",
    "displacement_failures",
    "positive_dft_nonzero",
    "positive_complete_orbits",
    "positive_overlap_min",
    "positive_overlap_max",
    "zero_in_spectrum",
];

const CELLS: [(u32, u64); 4] = [(17, 102), (19, 171), (31, 231), (61, 4950)];

#[derive(Clone, Copy)]
struct Point {
    x: u64,
    y: u64,
}

fn add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b; // all selected p are below 2^61, so this cannot overflow
    if s >= p {
        s - p
    } else {
        s
    }
}

fn sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn pow(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut z = 1;
    while e != 0 {
        if e & 1 != 0 {
            z = mul(z, a, p);
        }
        a = mul(a, a, p);
        e >>= 1;
    }
    z
}

fn rhs(x: u64, p: u64) -> u64 {
    add(sub(mul(mul(x, x, p), x, p), mul(3, x, p), p), 40, p)
}

fn on_curve(pt: Point, p: u64) -> bool {
    mul(pt.y, pt.y, p) == rhs(pt.x, p)
}

// Factors are independently validated below.  The long M61 list avoids a
// trial division to sqrt(p-1), which would dominate the intended replay.
fn factors(k: u32) -> &'static [u64] {
    match k {
        17 => &[2, 3, 5, 17, 257],
        19 => &[2, 3, 7, 19, 73],
        31 => &[2, 3, 7, 11, 31, 151, 331],
        61 => &[2, 3, 5, 7, 11, 13, 31, 41, 61, 151, 331, 1321],
        _ => unreachable!(),
    }
}

fn small_prime(q: u64) -> bool {
    if q < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= q {
        if q % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

fn check_factorization(k: u32, p: u64) {
    let mut remaining = p - 1;
    for &q in factors(k) {
        assert!(small_prime(q), "nonprime factor {q}");
        assert_eq!(remaining % q, 0, "incomplete p-1 factor list");
        while remaining % q == 0 {
            remaining /= q;
        }
    }
    assert_eq!(remaining, 1, "incomplete p-1 factor list");
}

fn least_primitive_root(p: u64, qs: &[u64]) -> u64 {
    (2..p)
        .find(|&g| qs.iter().all(|&q| pow(g, (p - 1) / q, p) != 1))
        .expect("primitive root")
}

fn median_twice(values: &mut [u64]) -> u64 {
    values.sort_unstable();
    let m = values.len();
    if m % 2 == 0 {
        values[m / 2 - 1] + values[m / 2]
    } else {
        2 * values[m / 2]
    }
}

fn replay(k: u32, n: u64) -> [u64; 24] {
    let p = (1u64 << k) - 1;
    assert_eq!(p % 4, 3);
    assert_eq!((p - 1) % n, 0);
    check_factorization(k, p);
    let g = least_primitive_root(p, factors(k));
    let expected_g = match k {
        17 | 19 => 3,
        31 => 7,
        61 => 37,
        _ => unreachable!(),
    };
    assert_eq!(g, expected_g, "primitive-root protocol constant");
    let zeta = pow(g, (p - 1) / n, p);
    assert_eq!(pow(zeta, n, p), 1);
    for &q in factors(k) {
        if n % q == 0 {
            assert_ne!(pow(zeta, n / q, p), 1);
        }
    }

    let mut root = 1;
    let mut mask = Vec::with_capacity(n as usize);
    let mut points = Vec::new();
    let mut roots = Vec::with_capacity(n as usize);
    for _ in 0..n {
        roots.push(root);
        let f = rhs(root, p);
        let eligible = f != 0 && pow(f, (p - 1) / 2, p) == 1;
        mask.push(u64::from(eligible));
        if eligible {
            let y0 = pow(f, (p + 1) / 4, p);
            assert_eq!(mul(y0, y0, p), f);
            let pt = Point {
                x: root,
                y: y0.min(p - y0),
            };
            assert!(on_curve(pt, p));
            points.push(pt);
        }
        root = mul(root, zeta, p);
    }
    assert_eq!(root, 1);
    let distinct: HashSet<_> = roots.iter().copied().collect();
    assert_eq!(distinct.len(), n as usize);

    // Compute a full length-n DFT of the root eligibility mask, including
    // zero coefficients.  This intentionally differs from any producer FFT.
    let mut dft_nonzero = 0;
    let mut positive_dft_nonzero = 0;
    let zeta_inv = pow(zeta, p - 2, p);
    let mut frequency_root = 1;
    for _j in 0..n {
        let mut term = 1;
        let mut sum = 0;
        let mut positive_sum = 0;
        for &bit in &mask {
            if bit != 0 {
                sum = add(sum, term, p);
            }
            positive_sum = add(positive_sum, term, p);
            term = mul(term, frequency_root, p);
        }
        dft_nonzero += u64::from(sum != 0);
        positive_dft_nonzero += u64::from(positive_sum != 0);
        frequency_root = mul(frequency_root, zeta_inv, p);
    }

    let b = points.len();
    let expected_additions = b * (b - 1);
    let mut xs = Vec::with_capacity(expected_additions);
    let mut displacement_checks = 0u64;
    let mut displacement_failures = 0u64;
    for i in 0..b {
        let pi = points[i];
        let tail = &points[i + 1..];
        if tail.is_empty() {
            continue;
        }
        // Independent batched inversion of the shared x denominators.  The
        // point sums use slopes; the displacement check uses a cross product.
        let mut prefix = Vec::with_capacity(tail.len() + 1);
        prefix.push(1);
        for pj in tail {
            let d = sub(pj.x, pi.x, p);
            assert_ne!(d, 0);
            prefix.push(mul(*prefix.last().unwrap(), d, p));
        }
        let mut inv_product = pow(*prefix.last().unwrap(), p - 2, p);
        for (off, pj) in tail.iter().enumerate().rev() {
            let d = sub(pj.x, pi.x, p);
            let inv_d = mul(inv_product, prefix[off], p);
            inv_product = mul(inv_product, d, p);
            assert_eq!(mul(d, inv_d, p), 1);
            let denominator = mul(d, d, p);
            let uv = mul(pi.x, pj.x, p);
            let u_plus_v = add(pi.x, pj.x, p);
            let structural = add(sub(mul(uv, u_plus_v, p), mul(3, u_plus_v, p), p), 80, p);
            let yy2 = mul(2, mul(pi.y, pj.y, p), p);
            for sign in [1i8, -1i8] {
                let signed_y = if sign == 1 { pj.y } else { sub(0, pj.y, p) };
                let slope = mul(sub(signed_y, pi.y, p), inv_d, p);
                let xsum = sub(sub(mul(slope, slope, p), pi.x, p), pj.x, p);
                let ysum = sub(mul(slope, sub(pi.x, xsum, p), p), pi.y, p);
                if !on_curve(Point { x: xsum, y: ysum }, p) {
                    panic!("group sum left curve for k={k}, i={i}, j={}", i + 1 + off);
                }
                let identity_numerator = if sign == 1 {
                    sub(structural, yy2, p)
                } else {
                    add(structural, yy2, p)
                };
                displacement_checks += 1;
                if mul(denominator, xsum, p) != identity_numerator {
                    displacement_failures += 1;
                }
                xs.push(xsum);
            }
        }
        assert_eq!(inv_product, 1);
    }
    assert_eq!(displacement_checks as usize, expected_additions);
    xs.sort_unstable();
    xs.dedup();
    let d = xs.len();

    // A multiplicative orbit is determined by x^n, except x=0, which is a
    // one-element orbit.  Grouping avoids an O(nD) overlap scan.
    let mut keyed: Vec<(u64, u64)> = xs.iter().map(|&x| (pow(x, n, p), x)).collect();
    keyed.sort_unstable();
    let mut shifts = HashMap::with_capacity(n as usize);
    for (j, &root) in roots.iter().enumerate() {
        shifts.insert(root, j);
    }
    let mut overlaps = vec![0u64; n as usize];
    let mut nonzero_orbit_keys = 0;
    let mut orbit_singletons = 0;
    let mut orbit_complete = 0;
    let mut orbit_max = 0;
    let mut start = 0;
    while start < keyed.len() {
        let key = keyed[start].0;
        let mut end = start + 1;
        while end < keyed.len() && keyed[end].0 == key {
            end += 1;
        }
        let group = &keyed[start..end];
        let count = group.len();
        if key != 0 {
            nonzero_orbit_keys += 1;
            orbit_singletons += u64::from(count == 1);
            assert!(count <= n as usize);
            orbit_complete += u64::from(count == n as usize);
        } else {
            assert_eq!(count, 1);
            for c in overlaps.iter_mut().skip(1) {
                *c += 1;
            }
        }
        orbit_max = orbit_max.max(count as u64);
        if key != 0 && count > 1 {
            for i in 0..count {
                let inv_x = pow(group[i].1, p - 2, p);
                for j in i + 1..count {
                    let ratio = mul(group[j].1, inv_x, p);
                    let &h = shifts.get(&ratio).expect("same-orbit ratio must be in μ_n");
                    assert!(h > 0);
                    overlaps[h] += 1;
                    overlaps[n as usize - h] += 1;
                }
            }
        }
        start = end;
    }
    let mut nonidentity = overlaps[1..].to_vec();
    let overlap_min = *nonidentity.iter().min().unwrap();
    let overlap_max = *nonidentity.iter().max().unwrap();
    let overlap_nonempty_shifts = nonidentity.iter().filter(|&&c| c > 0).count() as u64;
    let overlap_median_twice = median_twice(&mut nonidentity);

    // Positive control: every root is in μ_n, so every nonidentity shift is a
    // bijection of the artificial set.  Check this directly, not via X.
    let positive: HashSet<_> = roots.iter().copied().collect();
    let mut positive_min = u64::MAX;
    let mut positive_max = 0;
    for &shift in roots.iter().skip(1) {
        let count = roots
            .iter()
            .filter(|&&x| positive.contains(&mul(x, shift, p)))
            .count() as u64;
        positive_min = positive_min.min(count);
        positive_max = positive_max.max(count);
    }

    [
        k as u64,
        p,
        n,
        g,
        b as u64,
        expected_additions as u64,
        0,
        d as u64,
        dft_nonzero,
        nonzero_orbit_keys,
        orbit_singletons,
        orbit_complete,
        orbit_max,
        overlap_min,
        overlap_median_twice,
        overlap_max,
        overlap_nonempty_shifts,
        displacement_checks,
        displacement_failures,
        positive_dft_nonzero,
        1,
        positive_min,
        positive_max,
        u64::from(xs.binary_search(&0).is_ok()),
    ]
}

fn read_rows(path: &str) -> Result<Vec<[u64; 24]>, String> {
    let contents = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    let mut lines = contents.lines();
    let header = lines.next().ok_or("empty producer TSV")?;
    if header.split('\t').collect::<Vec<_>>() != HEADER {
        return Err(format!("unexpected TSV header: {header}"));
    }
    let mut rows = Vec::new();
    for (line_no, line) in lines.enumerate() {
        if line.is_empty() {
            continue;
        }
        let words: Vec<_> = line.split('\t').collect();
        if words.len() != 24 {
            return Err(format!("line {}: {} columns", line_no + 2, words.len()));
        }
        let mut row = [0u64; 24];
        for j in 0..24 {
            row[j] = words[j]
                .parse()
                .map_err(|e| format!("line {}, {}: {e}", line_no + 2, HEADER[j]))?;
        }
        rows.push(row);
    }
    Ok(rows)
}

fn run(path: &str) -> Result<(), String> {
    let got = read_rows(path)?;
    if got.len() != CELLS.len() {
        return Err(format!("expected {} cells, got {}", CELLS.len(), got.len()));
    }
    for (row, &(k, n)) in got.iter().zip(CELLS.iter()) {
        let expected = replay(k, n);
        for j in 0..24 {
            if row[j] != expected[j] {
                return Err(format!(
                    "k={k} field {}: producer={}, verifier={}",
                    HEADER[j], row[j], expected[j]
                ));
            }
        }
        println!(
            "VERIFIED k={k} B={} D={} dft={} orbit_keys={} overlap_max={}",
            expected[4], expected[7], expected[8], expected[9], expected[15]
        );
    }
    println!("VERIFIER_OK cells={}", got.len());
    Ok(())
}

fn main() {
    let mut args = env::args();
    let _exe = args.next();
    let path = match (args.next(), args.next()) {
        (Some(path), None) => path,
        _ => {
            eprintln!("usage: verify PRODUCER.tsv");
            std::process::exit(2);
        }
    };
    if let Err(e) = run(&path) {
        eprintln!("VERIFIER_REJECT {e}");
        std::process::exit(1);
    }
}
