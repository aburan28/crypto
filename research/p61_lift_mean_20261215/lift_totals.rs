// Exhaustive prime-field check for the two-trace identity.
// Compile with rustc --edition=2021 -D warnings -C overflow-checks=yes.
const PRIMES: [i64; 9] = [5, 7, 11, 13, 17, 19, 23, 29, 31];

fn sign(p: i64, x: i64) -> i64 {
    assert!((1..p).contains(&x));
    if (1..p).any(|y| y * y % p == x) {
        1
    } else {
        -1
    }
}

fn roots(p: i64, value: i64) -> i64 {
    let mut count = 0;
    for y in 0..p {
        if y * y % p == value % p {
            count += 1;
        }
    }
    count
}

// Count every affine point plus the single point at infinity.
fn trace(p: i64, rhs: impl Fn(i64) -> i64) -> i64 {
    let points = 1 + (0..p).map(|x| roots(p, rhs(x))).sum::<i64>();
    let a = p + 1 - points;
    assert!(a * a <= 4 * p);
    a
}

fn direct(p: i64, a: i64, b: i64, t: i64) -> i64 {
    (1..p)
        .map(|u| roots(p, t * t * t + u.pow(4) * a * t + u.pow(6) * b))
        .sum()
}

fn main() {
    println!("p,models,square_labels,nonsquare_labels,unequal_models,zero_sums,scaling_cases,lift_y_tests");
    for p in PRIMES {
        assert!((2..p).all(|n| p % n != 0));
        let (mut models, mut sq, mut nsq, mut unequal, mut zero) = (0, 0, 0, 0, 0);
        for a in 0..p {
            for b in 1..p {
                if (4 * a * a * a + 27 * b * b) % p == 0 {
                    continue;
                }
                models += 1;
                let first = trace(p, |x| x * x * x + a * x + b);
                let second = trace(p, |x| x * x * x + a * x * x + b * b);
                let mut seen = [-1; 2];
                for t in 1..p {
                    let got = direct(p, a, b, t);
                    let chi = sign(p, t);
                    let want = p - 1 - first - sign(p, b) - chi * (second + 1);
                    assert_eq!(got, want, "p={p}, A={a}, B={b}, t={t}");
                    if got == 0 {
                        zero += 1;
                    }
                    if chi == 1 {
                        sq += 1;
                    } else {
                        nsq += 1;
                    }
                    seen[usize::from(chi == 1)] = got;
                    if (p, a, b, t) == (7, 1, 1, 1) {
                        assert_eq!(got, 4);
                    }
                    if (p, a, b, t) == (7, 1, 1, 3) {
                        assert_eq!(got, 0);
                    }
                    if (p, a, b, t) == (7, 3, 3, 1) {
                        assert_eq!(got, 6);
                    }
                    if (p, a, b, t) == (7, 3, 3, 3) {
                        assert_eq!(got, 4);
                    }
                }
                assert!(seen.iter().all(|&z| z >= 0));
                if seen[0] != seen[1] {
                    unequal += 1;
                }
            }
        }
        assert_eq!(models, (p - 1) * (p - 1));
        assert_eq!(sq, nsq);
        let cases = (sq + nsq) * (p - 1);
        println!(
            "{p},{models},{sq},{nsq},{unequal},{zero},{cases},{}",
            cases * p
        );
    }
}
