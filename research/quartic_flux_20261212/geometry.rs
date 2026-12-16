type Z = i128;
const P: Z = 1_000_000_000;
fn root(n: Z) -> Z {
    let r = (n * P * P).isqrt();
    assert!(r * r <= n * P * P && (r + 1).pow(2) > n * P * P);
    r
}
// Lower and upper bounds for twice the support with C omitted.
fn support(a: Z, b: Z) -> (Z, Z) {
    let (x, y) = (a.abs().max(b.abs()), a.abs().min(b.abs()));
    if x * x >= 7 * y * y {
        let q = root(7) - P;
        (q * x, (q + 1) * x)
    } else {
        let q = root(2 * (x * x + y * y));
        (2 * q - (x + y) * P, 2 * (q + 1) - (x + y) * P)
    }
}
fn main() {
    let mut arcs = 0;
    let mut clipped = 0;
    let h = 100;
    let mut grid = vec![];
    for i in 0..=h {
        for j in 0..=i {
            if 2 * (i * i + j * j + h * (i + j)) <= 3 * h * h {
                grid.push((i, j));
            }
        }
    }
    let c = 3 * P + root(39); // lower bound for 3 C
    for x in 1..=32 {
        for y in 0..=x {
            let q = x * x + y * y;
            let (lo, hi) = support(x, y);
            let p = grid.iter().map(|(a, b)| a * x + b * y).max().unwrap();
            assert!(2 * p * P <= h * lo);
            assert!(hi * h <= 2 * p * P + 2 * P * (x + y) + h * x + 2 * h);
            assert!(lo * c > 12 * P * (root(q) + 1)); // F > 2d
            assert!(lo * c > 6 * P * P * (2 * x + y));
            if x * x < 7 * y * y {
                arcs += 1;
                // Area determinant with n=(2+C/2,1+C/2), in units 1/(6P).
                let area = ((12 * P + c) * y - (6 * P + c) * x).abs() + x;
                let gap = lo * c - 6 * P * P * (2 * x + y);
                // gap >= det(n,X)^2/(9 |X|) since 2 sqrt(2) C < 9.
                assert!(54 * root(q) * gap >= area * area * P);
            } else {
                clipped += 1;
            }
        }
    }
    // At the axis the unconstrained disk optimizer has a negative second coordinate.
    assert!(2 * root(2) - P > support(1, 0).1);
    // Two noncollinear points in the chamber sharing the old linear level.
    let flat = |x: Z, y: Z| 2 * x + y;
    let (u, v) = ((3, 2), (4, 0));
    assert_eq!(flat(u.0, u.1), flat(v.0, v.1));
    assert_ne!(u.0 * v.1, v.0 * u.1);
    assert!(support(u.0 + v.0, u.1 + v.1).1 < support(u.0, u.1).0 + support(v.0, v.1).0);
    let mut directions = vec![];
    for x in -4i128..=4 {
        for y in -4i128..=4 {
            directions.push((x, y));
        }
    }
    let mut exact = 0;
    for &(x, y) in &directions {
        for &(a, b) in &directions {
            let (u, _) = support(x, y);
            let (v, _) = support(a, b);
            if support(x + a, y + b).1 > u + v {
                // Certify all potential equalities symbolically.
                let ray = x * b == y * a && x * a + y * b >= 0;
                let horizontal = x * x >= 7 * y * y && a * a >= 7 * b * b && x * a >= 0;
                let vertical = y * y >= 7 * x * x && b * b >= 7 * a * a && y * b >= 0;
                assert!(ray || horizontal || vertical);
                exact += 1;
            }
        }
    }
    let mut disks = 0;
    for k in 1..32 {
        for j in 1..=k {
            // tanh(r/2)=k/32. Clear denominators in circulation / (2 pi).
            for t in [k, j] {
                let cos_num = 32 * 32 + t * t;
                let den = 32 * 32 - t * t;
                let sin_num = 64 * t;
                assert_eq!(cos_num * cos_num - sin_num * sin_num, den * den);
                assert_eq!(t * sin_num, 32 * (cos_num - den));
                assert_ne!(sin_num * sin_num, cos_num * (cos_num - den));
            }
            disks += 1;
        }
    }
    println!(
        "grid={} arc={arcs} clipped={clipped} triangles={} exact={exact} disk pairs={disks}",
        grid.len(),
        directions.len().pow(2)
    );
}
