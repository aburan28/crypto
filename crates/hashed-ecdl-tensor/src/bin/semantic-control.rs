//! Semantic control for the S4 and collinearity gadgets (M31 witness).
//!
//! Run with: `cargo run --release --bin semantic-control`
//!
//! The `s4_rel` width gadget used the closed form
//! `(e3 + a e1)^2 = 4 (e4 + b)(e2 + a)`, which is not the Semaev S4.
//! On the M31 witness P+Q+U+V=O the residual is nonzero, while the chained
//! S3 construction vanishes. The collinearity gadget's determinant is also a
//! partial predicate: P1=P2=G, P3=-G gives determinant zero but sum G != O.

use hashed_ecdl_tensor::BigUint;
use num_traits::{One, Zero};

type Point = Option<(BigUint, BigUint)>;

fn p() -> BigUint {
    BigUint::from(2_147_483_647u32)
}
fn a() -> BigUint {
    BigUint::from(847_514_846u32)
}
fn b() -> BigUint {
    BigUint::from(2_087_444_724u32)
}

fn inv(x: &BigUint) -> BigUint {
    x.modpow(&(p() - BigUint::from(2u32)), &p())
}

fn on_curve(point: &(BigUint, BigUint)) -> bool {
    let (x, y) = point;
    let lhs = (y * y) % p();
    let rhs = (x.modpow(&BigUint::from(3u32), &p()) + a() * x + b()) % p();
    lhs == rhs
}

fn add(left: &Point, right: &Point) -> Point {
    match (left, right) {
        (None, _) => right.clone(),
        (_, None) => left.clone(),
        (Some((x1, y1)), Some((x2, y2))) => {
            let zero = BigUint::zero();
            if x1 == x2 && ((y1 + y2) % p()) == zero {
                return None;
            }
            let slope = if left == right {
                let num = (BigUint::from(3u32) * x1 * x1 + a()) % p();
                let den = (BigUint::from(2u32) * y1) % p();
                (num * inv(&den)) % p()
            } else {
                let num = (y2 + p() - y1) % p();
                let den = (x2 + p() - x1) % p();
                (num * inv(&den)) % p()
            };
            let x3 = (slope.modpow(&BigUint::from(2u32), &p()) + p() - x1 + p() - x2) % p();
            let y3 = (slope * ((x1 + p() - &x3) % p()) + p() - y1) % p();
            Some((x3, y3))
        }
    }
}

fn s3(x1: &BigUint, x2: &BigUint, x3: &BigUint) -> BigUint {
    let pair = (x1 * x2 + x1 * x3 + x2 * x3 + p() - a()) % p();
    let lhs = pair.modpow(&BigUint::from(2u32), &p());
    let rhs = (BigUint::from(4u32) * ((x1 * x2 * x3 + b()) % p())
        * ((x1 + x2 + x3) % p())) % p();
    (lhs + p() - rhs) % p()
}

fn main() {
    let p = p();
    let pts: Vec<(BigUint, BigUint)> = vec![
        (BigUint::from(0u32), BigUint::from(1_838_103_288u32)),
        (BigUint::from(1u32), BigUint::from(749_117_756u32)),
        (BigUint::from(2u32), BigUint::from(2_095_824_861u32)),
        (BigUint::from(431_228_545u32), BigUint::from(44_974_443u32)),
    ];
    println!(
        "curve checks: {:?}",
        pts.iter().map(on_curve).collect::<Vec<_>>()
    );
    let p0 = Some(pts[0].clone());
    let p1 = Some(pts[1].clone());
    let p2 = Some(pts[2].clone());
    let p3 = Some(pts[3].clone());
    let sum3 = add(&add(&p0, &p1), &p2);
    let neg_v = Some((
        pts[3].0.clone(),
        (p.clone() + p.clone() - &pts[3].1) % &p,
    ));
    println!("P+Q+U = {:?}", sum3);
    println!("-V = {:?}", neg_v);
    println!("P+Q+U+V is O: {}", add(&add(&add(&p0, &p1), &p2), &p3).is_none());

    let xs = vec![&pts[0].0, &pts[1].0, &pts[2].0, &pts[3].0];
    let e1 = (xs[0] + xs[1] + xs[2] + xs[3]) % &p;
    let e2 = (xs[0] * xs[1]
        + xs[0] * xs[2]
        + xs[0] * xs[3]
        + xs[1] * xs[2]
        + xs[1] * xs[3]
        + xs[2] * xs[3])
        % &p;
    let e3 = (xs[0] * xs[1] * xs[2]
        + xs[0] * xs[1] * xs[3]
        + xs[0] * xs[2] * xs[3]
        + xs[1] * xs[2] * xs[3])
        % &p;
    let e4 = (xs[0] * xs[1] * xs[2] * xs[3]) % &p;
    println!("e1..e4: {} {} {} {}", e1, e2, e3, e4);
    let lhs = ((&e3 + a() * &e1) % &p).modpow(&BigUint::from(2u32), &p);
    let rhs = (BigUint::from(4u32) * ((&e4 + b()) % &p) * ((&e2 + a()) % &p)) % &p;
    let residual = (&lhs + &p - &rhs) % &p;
    println!("e3-formula residual: {} (must be 0 for a correct S4)", residual);

    // Chained S3: t = x(P+Q), check both S3's.
    let t = add(&p0, &p1).unwrap().0;
    println!(
        "chained S3(x1,x2,t) = {}  S3(x3,x4,t) = {} (both must be 0)",
        s3(&pts[0].0, &pts[1].0, &t),
        s3(&pts[2].0, &pts[3].0, &t)
    );

    // Collinearity counterexample: P1 = P2 = G, P3 = -G.
    let g = (
        BigUint::from(625_037_715u32),
        BigUint::from(2_100_627_251u32),
    );
    let g_neg = (g.0.clone(), (p.clone() + p.clone() - &g.1) % &p);
    let det = (&g.0 * ((&g.1 + &p - &g_neg.1) % &p))
        + (&p - (&g.1 * ((&g.0 + &p - &g_neg.0) % &p)) % &p)
        + ((&g.0 * &g_neg.1) % &p + &p - (&g.1 * &g_neg.0) % &p);
    let det = det % &p;
    let sum = add(&add(&Some(g.clone()), &Some(g.clone())), &Some(g_neg.clone()));
    println!(
        "collinear det = {}  P1+P2+P3 = {:?}  is O: {}",
        det,
        sum,
        sum.is_none()
    );
    println!(
        "on curve: {} {}",
        on_curve(&g),
        on_curve(&g_neg)
    );
    let _ = BigUint::one();
}
