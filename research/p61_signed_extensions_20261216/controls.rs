// rustc --edition=2021 -D warnings -C overflow-checks=yes -O controls.rs -o /tmp/signed-pairs
// /tmp/signed-pairs | cmp - controls.csv
//
// Exhaustive polynomial identities on five tiny prime fields. A projective
// abscissa is Some(x) or None for infinity. Coefficients ascend in degree.
type Point = (i32, i32);
type Abscissa = Option<i32>;
type Poly = [i32; 3];

fn direct(p: i32, a: i32, b: i32, x: Abscissa, z: i32) -> Poly {
    match x {
        None => [z * z, -2 * z, 1],
        Some(x) => [
            (x * z - a).pow(2) - 4 * b * (x + z),
            -2 * ((x * z + a) * (x + z) + 2 * b),
            (x - z).pow(2),
        ],
    }
    .map(|v| v.rem_euclid(p))
}

// Derive the other intersection abscissa of the line through the points.
// A vertical line gives infinity. At a double point use the tangent slope.
fn other(p: i32, a: i32, first: Option<Point>, (z, w): Point) -> Abscissa {
    let Some((x, y)) = first else {
        return Some(z);
    };
    let (num, den) = if x != z {
        (y - w, x - z)
    } else if (y + w) % p == 0 {
        return None;
    } else {
        assert_eq!(y, w);
        (3 * x * x + a, 2 * y)
    };
    let m = (0..p).find(|m| (m * den - num) % p == 0).unwrap();
    Some((m * m - x - z).rem_euclid(p))
}

fn product(p: i32, u: Abscissa, v: Abscissa) -> Poly {
    // The dehomogenized factor at infinity is the constant one.
    let line = |r: Abscissa| r.map_or([1, 0], |x| [-x, 1]);
    let [a, b] = line(u);
    let [c, d] = line(v);
    [a * c, a * d + b * c, b * d].map(|x| x.rem_euclid(p))
}

// The product is monic, even at degree zero. Comparing all coefficients
// after scaling catches a missing root, a changed multiplicity or a zero form.
fn agrees(p: i32, f: Poly, lines: Poly) -> bool {
    let k = lines.iter().rposition(|&v| v != 0).unwrap();
    assert_eq!(lines[k], 1);
    f[k] != 0 && f == lines.map(|v| v * f[k] % p)
}

#[derive(Debug, Default, PartialEq)]
struct Counts {
    cases: usize,
    first_infinity: usize,
    same_x: usize,
    zero_y: usize,
    one_infinity: usize,
    two_infinity: usize,
    same_finite: usize,
    wrong_sign: usize,
}

fn run(p: i32) {
    let mut curves = 0;
    let mut total = Counts::default();
    let mut expected = Counts::default();
    for a in 0..p {
        for b in 0..p {
            if (4 * a.pow(3) + 27 * b.pow(2)) % p == 0 {
                continue;
            }
            curves += 1;
            let mut affine = Vec::new();
            for x in 0..p {
                for y in 0..p {
                    if (y * y - x.pow(3) - a * x - b) % p == 0 {
                        affine.push((x, y));
                    }
                }
            }
            // Independent counts from the point count and y=0 count.
            // The two projective abscissae coincide exactly if one input
            // is its own negative, including infinity as the first input.
            let n = affine.len();
            let t = affine.iter().filter(|&&(_, y)| y == 0).count();
            expected.cases += (n + 1) * n;
            expected.first_infinity += n;
            expected.same_x += 2 * n - t;
            expected.zero_y += t * (2 * n + 1 - t);
            expected.one_infinity += 2 * (n - t);
            expected.two_infinity += t;
            expected.same_finite += n + t * (2 * n - t) - t;
            expected.wrong_sign += (n - t).pow(2);

            let firsts = std::iter::once(None).chain(affine.iter().copied().map(Some));
            for first in firsts {
                let x = first.map(|(x, _)| x);
                for &(z, w) in &affine {
                    let u = other(p, a, first, (z, w));
                    let v = other(p, a, first, (z, (p - w) % p));
                    let f = direct(p, a, b, x, z);
                    assert!(agrees(p, f, product(p, u, v)));
                    let wrong = !agrees(p, f, product(p, u, u));
                    assert_eq!(wrong, u != v);
                    total.cases += 1;
                    total.first_infinity += usize::from(first.is_none());
                    total.same_x += usize::from(x == Some(z));
                    total.zero_y += usize::from(w == 0 || matches!(first, Some((_, 0))));
                    total.one_infinity += usize::from(u.is_none() != v.is_none());
                    total.two_infinity += usize::from(u.is_none() && v.is_none());
                    total.same_finite += usize::from(u.is_some() && u == v);
                    total.wrong_sign += usize::from(wrong);
                }
            }
            assert_eq!(total, expected);
        }
    }
    assert_eq!(curves, p * (p - 1));
    println!(
        "{p},{curves},{},{},{},{},{},{},{},{}",
        total.cases,
        total.first_infinity,
        total.same_x,
        total.zero_y,
        total.one_infinity,
        total.two_infinity,
        total.same_finite,
        total.wrong_sign,
    );
}

fn main() {
    println!("p,curves,cases,first_infinity,same_input_x,zero_input_y,one_output_infinity,two_output_infinity,same_finite_output_x,wrong_sign_mismatches");
    for p in [3, 5, 7, 11, 13] {
        run(p);
    }
}
