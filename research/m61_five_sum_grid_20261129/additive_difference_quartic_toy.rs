// Coordinate-only additive-difference quartic pair locator control.
// E: y^2=x^3-3x+40 over F_131071, interval 0 <= x < 128.
// Standalone stdlib-only Rust. It enumerates *interval* roots, not all F_p roots.

use std::env;

const P: u64 = 131_071;
const X_BOUND: usize = 128;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Witness {
    x1: usize,
    x2: usize,
    sign1: i8,
    sign2: i8,
}

#[derive(Debug)]
struct Scan {
    interval_roots: usize,
    rejected_nonliftable: usize,
    witnesses: Vec<Witness>,
}

fn norm(v: i128) -> u64 {
    v.rem_euclid(P as i128) as u64
}
fn mul(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}
fn pow(mut a: u64, mut exponent: u64) -> u64 {
    let mut value = 1_u64;
    while exponent != 0 {
        if exponent & 1 != 0 {
            value = mul(value, a);
        }
        a = mul(a, a);
        exponent >>= 1;
    }
    value
}
fn inv(a: u64) -> u64 {
    assert_ne!(a, 0);
    let value = pow(a, P - 2);
    assert_eq!(mul(a, value), 1);
    value
}
fn f(x: u64) -> u64 {
    norm(x as i128 * x as i128 * x as i128 - 3 * x as i128 + 40)
}
fn sqrt(v: u64) -> Option<u64> {
    let y = pow(v, (P + 1) / 4); // P = 3 mod 4
    if mul(y, y) == v {
        Some(y)
    } else {
        None
    }
}
fn point(x: u64) -> Option<Point> {
    sqrt(f(x)).map(|y| Point { x, y })
}
fn neg(q: Point) -> Point {
    Point {
        x: q.x,
        y: if q.y == 0 { 0 } else { P - q.y },
    }
}
fn add(p: Option<Point>, q: Option<Point>) -> Option<Point> {
    let (Some(p), Some(q)) = (p, q) else {
        return p.or(q);
    };
    if p.x == q.x && (p.y + q.y) % P == 0 {
        return None;
    }
    let slope = if p == q {
        mul(norm(3 * p.x as i128 * p.x as i128 - 3), inv((2 * p.y) % P))
    } else {
        mul(
            norm(q.y as i128 - p.y as i128),
            inv(norm(q.x as i128 - p.x as i128)),
        )
    };
    let x = norm(slope as i128 * slope as i128 - p.x as i128 - q.x as i128);
    let y = norm(slope as i128 * (p.x as i128 - x as i128) - p.y as i128);
    let result = Point { x, y };
    assert_eq!(mul(y, y), f(x));
    Some(result)
}

// Coefficients c[0]..c[4] of S3(x,x+d,z), expanded independently of s3().
// a=-3, b=40: c4=1, c3=2d-4z,
// c2=d^2+6-6dz, c1=6d-320-2(d^2-6)z,
// c0=9-160d+d^2 z^2+(6d-160)z.
fn quartic(d: usize, z: u64) -> [u64; 5] {
    let d = d as i128;
    let z = z as i128;
    [
        norm(9 - 160 * d + d * d * z * z + (6 * d - 160) * z),
        norm(6 * d - 320 - 2 * (d * d - 6) * z),
        norm(d * d + 6 - 6 * d * z),
        norm(2 * d - 4 * z),
        1,
    ]
}
fn eval_quartic(c: [u64; 5], x: usize) -> u64 {
    let mut value = 0_u64;
    for coefficient in c.into_iter().rev() {
        value = (mul(value, x as u64) + coefficient) % P;
    }
    value
}
fn s3(x: usize, y: usize, z: u64) -> u64 {
    let x = x as i128;
    let y = y as i128;
    let z = z as i128;
    norm(
        (x - y) * (x - y) * z * z - 2 * ((x + y) * (x * y - 3) + 80) * z
            + (x * y + 3) * (x * y + 3)
            - 160 * (x + y),
    )
}

// Only target coordinates enter this locator; no planted scalar or pair index.
fn locate_pair(d: usize, target: Point, lift: &[Option<Point>]) -> Result<Scan, &'static str> {
    if d == 0 || d >= X_BOUND {
        return Err("difference outside 1..X-1");
    }
    if target.x >= P || target.y >= P || mul(target.y, target.y) != f(target.x) {
        return Err("target coordinates are not on E");
    }
    let c = quartic(d, target.x);
    let mut scan = Scan {
        interval_roots: 0,
        rejected_nonliftable: 0,
        witnesses: Vec::new(),
    };
    for x in 0..(X_BOUND - d) {
        assert_eq!(eval_quartic(c, x), s3(x, x + d, target.x));
        if eval_quartic(c, x) != 0 {
            continue;
        }
        scan.interval_roots += 1;
        let (Some(p), Some(q)) = (lift[x], lift[x + d]) else {
            scan.rejected_nonliftable += 1;
            continue;
        };
        for sign1 in [1_i8, -1] {
            for sign2 in [1_i8, -1] {
                let pp = if sign1 == 1 { p } else { neg(p) };
                let qq = if sign2 == 1 { q } else { neg(q) };
                if add(Some(pp), Some(qq)) == Some(target) {
                    scan.witnesses.push(Witness {
                        x1: x,
                        x2: x + d,
                        sign1,
                        sign2,
                    });
                }
            }
        }
    }
    Ok(scan)
}

fn main() {
    assert_eq!(P % 4, 3);
    assert!(
        (0..P).all(|x| f(x) != 0),
        "toy curve has rational 2-torsion"
    );
    let lift: Vec<_> = (0..X_BOUND).map(|x| point(x as u64)).collect();
    let args: Vec<String> = env::args().collect();
    if args.len() > 1 {
        assert_eq!(args.len(), 5, "usage: binary --target DIFFERENCE X Y");
        assert_eq!(args[1], "--target");
        let d: usize = args[2].parse().expect("bad difference");
        let target = Point {
            x: args[3].parse().expect("bad x"),
            y: args[4].parse().expect("bad y"),
        };
        let scan = locate_pair(d, target, &lift).expect("invalid coordinate target or difference");
        println!("coordinate_target {} {} difference {} interval_roots {} rejected_nonliftable {} verified_witnesses {}",
                 target.x, target.y, d, scan.interval_roots, scan.rejected_nonliftable,
                 scan.witnesses.len());
        for witness in scan.witnesses {
            println!("witness {:?}", witness);
        }
        return;
    }
    let lift_count = lift.iter().filter(|p| p.is_some()).count();
    println!("p {P} X {X_BOUND} liftable_x {lift_count}");
    let differences = [1, 2, 3, 5, 8, 13, 21];
    let expected_z = [82_324, 28_148, 75_368, 109_754, 34_574, 59_466, 14_323];
    let mut checked_evaluations = 0_usize;
    for (index, d) in differences.into_iter().enumerate() {
        let sample = (0..(X_BOUND - d))
            .find(|&x| lift[x].is_some() && lift[x + d].is_some())
            .expect("missing planted pair");
        let target = add(lift[sample], lift[sample + d]).expect("planted sum infinity");
        assert_eq!(target.x, expected_z[index]);
        let scan = locate_pair(d, target, &lift).unwrap();
        checked_evaluations += X_BOUND - d;
        assert!(scan
            .witnesses
            .iter()
            .any(|w| w.x1 == sample && w.x2 == sample + d && w.sign1 == 1 && w.sign2 == 1));
        assert_eq!(scan.interval_roots, 1);
        assert_eq!(scan.witnesses.len(), 1);
        assert_eq!(scan.rejected_nonliftable, 0);
        assert!(scan.witnesses.iter().all(|w| w.x1 < w.x2));
        let opposite = locate_pair(d, neg(target), &lift).unwrap();
        assert!(opposite
            .witnesses
            .iter()
            .any(|w| w.x1 == sample && w.x2 == sample + d && w.sign1 == -1 && w.sign2 == -1));
        println!("difference {d} target_x {} interval_roots {} lift_valid_witnesses {} planted_x {sample}",
                 target.x, scan.interval_roots, scan.witnesses.len());
        println!("planted_target_coordinates {d} {} {}", target.x, target.y);
    }
    println!("quartic_vs_s3_interval_evaluations {checked_evaluations}");

    // An x-only polynomial can have a root when its proposed source x-values
    // do not lift. For this two-summand odd-order curve, such a root cannot
    // correspond to a *rational nonzero target point*: both nonliftable
    // leaves lie on the twist and their sum has a nonliftable target x.
    let d = 1_usize;
    let mut false_control = None;
    'find_false: for x in 0..(X_BOUND - d) {
        if lift[x].is_some() || lift[x + d].is_some() {
            continue;
        }
        for z in 0..P {
            if s3(x, x + d, z) == 0 && point(z).is_none() {
                assert_eq!(eval_quartic(quartic(d, z), x), 0);
                false_control = Some((x, z));
                break 'find_false;
            }
        }
    }
    let (false_x, false_z) = false_control.expect("missing false x-only control");
    assert!(lift[false_x].is_none() && lift[false_x + d].is_none());
    assert!(point(false_z).is_none());
    println!(
        "false_x_only_source {} {} target_x {} source_lifts false false target_lifts false",
        false_x,
        false_x + d,
        false_z
    );
    // Feeding that x with an arbitrary y must fail coordinate validation.
    assert!(locate_pair(d, Point { x: false_z, y: 0 }, &lift).is_err());
    // Also verify the direct lift filter on all interval quartic roots for
    // this false target x, without treating its nonexistent target as a point.
    let mut interval_roots = 0_usize;
    let mut rejected_nonliftable = 0_usize;
    for x in 0..(X_BOUND - d) {
        if eval_quartic(quartic(d, false_z), x) == 0 {
            interval_roots += 1;
            if lift[x].is_none() || lift[x + d].is_none() {
                rejected_nonliftable += 1;
            }
        }
    }
    assert!(rejected_nonliftable > 0);
    println!(
        "false_x_only_interval_roots {interval_roots} rejected_nonliftable {rejected_nonliftable}"
    );
    // Difference zero would reuse a column; the locator rejects it.
    assert!(locate_pair(0, Point { x: false_z, y: 0 }, &lift).is_err());
    println!("distinct_column_guard rejected_d0");
}
