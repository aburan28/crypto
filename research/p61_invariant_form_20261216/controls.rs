// From this directory:
// rustc --edition=2021 -D warnings -C overflow-checks=yes controls.rs -o /tmp/line-controls
// /tmp/line-controls | cmp - controls.csv
//
// All nonsingular short cubics over the three fields. Only affine lines
// y = m X + c are enumerated. The third root retains its line ordinate.
use std::collections::BTreeSet;

fn inverse(p: i64, d: i64) -> i64 {
    (1..p).find(|v| (d * v).rem_euclid(p) == 1).unwrap()
}

// Repeated synthetic division, independent of all derivative formulas.
// Coefficients start with the leading term.
fn roots(p: i64, a: i64, b: i64, m: i64, c: i64) -> Vec<i64> {
    let mut f = vec![1, -m * m, a - 2 * m * c, b - c * c];
    let mut result = Vec::new();
    for x in 0..p {
        while f.len() > 1 {
            let mut g = f.clone();
            for i in 1..g.len() {
                g[i] = (g[i] + x * g[i - 1]).rem_euclid(p);
            }
            if g.pop() != Some(0) {
                break;
            }
            f = g;
            result.push(x);
        }
    }
    result
}

#[derive(Default)]
struct Counts {
    curves: usize,
    lines: usize,
    simple: usize,
    double: usize,
    triple: usize,
    secants: usize,
    tangents: usize,
    rates: usize,
    input_zero: usize,
    output_zero: usize,
    sign_rejected: usize,
    zero_sign_rejected: usize,
}

fn check_line(p: i64, a: i64, b: i64, m: i64, c: i64, n: &mut Counts) {
    let reduce = |x: i64| x.rem_euclid(p);
    let y_at = |x| reduce(m * x + c);
    let slope_term = |x| reduce(3 * x * x + a);
    let half = inverse(p, 2);
    let xs = roots(p, a, b, m, c);
    n.lines += 1;
    // Explicit witnesses on y² = X³ + 1 over F_5.
    if (p, a, b) == (5, 0, 1) {
        match (m, c) {
            (0, 1) => assert_eq!(xs, [0, 0, 0]),
            (2, 4) => assert_eq!(xs, [0, 2, 2]),
            (1, 1) => {
                assert_eq!(xs, [0, 2, 4]);
                assert_eq!(y_at(4), 0);
            }
            _ => {}
        }
    }
    if xs.len() != 3 {
        return;
    }
    // Use two distinct occurrences. Equal values at different positions
    // allow tangency but do not multiply the number of ordered choices.
    let mut choices = BTreeSet::new();
    for i in 0..3 {
        for j in 0..3 {
            if i != j {
                choices.insert((xs[i], xs[j], xs[3 - i - j]));
            }
        }
    }
    match choices.len() {
        6 => n.simple += 1,
        3 => n.double += 1,
        1 => n.triple += 1,
        _ => unreachable!(),
    }
    for (x, z, q) in choices {
        let (y, w, v) = (y_at(x), y_at(z), y_at(q));
        assert_eq!(reduce(x + z + q - m * m), 0);
        for (i, j, k) in [(x, z, q), (z, x, q), (q, x, z)] {
            assert_eq!(reduce(i * i * i + a * i + b - y_at(i) * y_at(i)), 0);
            assert_eq!(
                reduce(slope_term(i) - 2 * m * y_at(i)),
                reduce((i - j) * (i - k))
            );
        }
        if x == z {
            n.tangents += 1;
            assert_ne!(y, 0);
            assert_eq!(slope_term(x), reduce(2 * m * y));
            // The coefficient of (X-x)^2 in (X-x)^2 (X-q).
            assert_eq!(reduce(3 * x - m * m), reduce(x - q));
        } else {
            n.secants += 1;
        }
        for r in [-1, 0, 1] {
            for s in [-1, 0, 1] {
                if (x == z && r != s) || (y == 0 && r != 0) || (w == 0 && s != 0) {
                    continue;
                }
                let dx = reduce(y * r);
                let dy = reduce(slope_term(x) * r * half);
                let dz = reduce(w * s);
                let dw = reduce(slope_term(z) * s * half);
                let dm = if x == z {
                    // Differentiate 2 m y = 3 x² + a.
                    reduce((3 * x * dx - m * dy) * inverse(p, y))
                } else {
                    // Differentiate m(z-x) = w-y.
                    reduce((dw - dy - m * (dz - dx)) * inverse(p, z - x))
                };
                let dc = reduce(dy - x * dm - m * dx);
                assert_eq!(dw, reduce(dm * z + m * dz + dc));
                let dq = reduce(2 * m * dm - dx - dz);
                let twice_dv = reduce(2 * (dm * q + m * dq + dc));
                let sum = r + s;
                assert_eq!(dq, reduce(-v * sum));
                assert_eq!(twice_dv, reduce(-slope_term(q) * sum));
                // Try the opposite sign in both conclusions. When v=0 the
                // first test cannot detect this; the second must do so.
                let wrong_x = dq != reduce(v * sum);
                let wrong_y = twice_dv != reduce(slope_term(q) * sum);
                assert_eq!(wrong_x || wrong_y, sum != 0);
                if v == 0 {
                    assert!(!wrong_x);
                    assert_eq!(wrong_y, sum != 0);
                    n.output_zero += 1;
                    n.zero_sign_rejected += usize::from(wrong_y);
                }
                n.sign_rejected += usize::from(wrong_x || wrong_y);
                n.input_zero += usize::from(y == 0 || w == 0);
                n.rates += 1;
            }
        }
    }
}

fn main() {
    println!("p,curves,lines,three_simple,one_double,one_triple,ordered_secants,ordered_tangents,rate_cases,input_y_zero,third_y_zero,wrong_sign_rejected,third_y_zero_wrong_sign_rejected");
    for p in [5, 7, 11] {
        let mut n = Counts::default();
        for a in 0..p {
            for b in 0..p {
                if (4 * a * a * a + 27 * b * b) % p == 0 {
                    continue;
                }
                n.curves += 1;
                for m in 0..p {
                    for c in 0..p {
                        check_line(p, a, b, m, c, &mut n);
                    }
                }
            }
        }
        assert_eq!(n.curves, (p * p - p) as usize);
        assert_eq!(n.lines, n.curves * (p * p) as usize);
        assert_eq!(n.secants, 6 * n.simple + 2 * n.double);
        assert_eq!(n.tangents, n.double + n.triple);
        assert!(n.triple > 0 && n.double > 0 && n.simple > 0 && n.zero_sign_rejected > 0);
        println!(
            "{p},{},{},{},{},{},{},{},{},{},{},{},{}",
            n.curves,
            n.lines,
            n.simple,
            n.double,
            n.triple,
            n.secants,
            n.tangents,
            n.rates,
            n.input_zero,
            n.output_zero,
            n.sign_rejected,
            n.zero_sign_rejected
        );
    }
}
