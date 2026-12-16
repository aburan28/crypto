// From this directory:
// rustc --edition=2021 -D warnings -C overflow-checks=yes controls.rs -o /tmp/radical-controls
// /tmp/radical-controls | cmp - controls.csv
//
// Coefficients are in ascending order. The zero polynomial is empty.
// All inputs are fixed below, with p <= 37 and h < p.
type Poly = Vec<u64>;

fn trim(f: &mut Poly) {
    while f.last() == Some(&0) {
        f.pop();
    }
}

fn inv(p: u64, x: u64) -> u64 {
    (1..p).find(|y| x * y % p == 1).unwrap()
}

fn mul(p: u64, f: &[u64], g: &[u64]) -> Poly {
    assert!(!f.is_empty() && !g.is_empty());
    let mut z = vec![0; f.len() + g.len() - 1];
    for (i, &a) in f.iter().enumerate() {
        for (j, &b) in g.iter().enumerate() {
            z[i + j] = (z[i + j] + a * b) % p;
        }
    }
    z
}

fn rem(p: u64, mut f: Poly, g: &[u64]) -> Poly {
    let leading_inv = inv(p, *g.last().unwrap());
    while f.len() >= g.len() {
        let d = f.len() - g.len();
        let c = leading_inv * f.last().unwrap() % p;
        for (j, &b) in g.iter().enumerate() {
            f[d + j] = (f[d + j] + p - c * b % p) % p;
        }
        trim(&mut f);
    }
    f
}

fn gcd_degree(p: u64, mut f: Poly, mut g: Poly) -> usize {
    while !g.is_empty() {
        let r = rem(p, f, &g);
        f = g;
        g = r;
    }
    f.len() - 1
}

// Second computation without long division, including for split cubics.
// In F_p[X]/L(iX), X^3 = c + d X. Each factor L(jX) reduces to a
// linear polynomial, so a multiplication needs just one substitution.
fn residue(p: u64, a: u64, b: u64, h: u64, i: u64) -> [u64; 3] {
    let v = inv(p, i);
    let c = (p - b) * v * v * v % p;
    let d = (p - a) * v * v % p;
    let mut z = [1, 0, 0];
    for j in (1..=h).filter(|&j| j != i) {
        let r = (b + c * j * j * j) % p;
        let s = (a * j + d * j * j * j) % p;
        let [x, y, w] = z;
        z = [
            (x * r + w * s * c) % p,
            (x * s + y * r + w * s * d) % p,
            (y * s + w * r) % p,
        ];
    }
    z
}

fn check(p: u64, a: u64, b: u64, h: u64, root_count: usize) {
    assert!(p > 14 && p <= 37 && (2..p).all(|d| p % d != 0));
    assert!(a < p && b > 0 && b < p && h > 1 && h < p);
    assert_ne!((4 * a * a * a + 27 * b * b) % p, 0);
    let is_root = |x: u64| (x * x * x + a * x + b) % p == 0;
    assert_eq!((0..p).filter(|&x| is_root(x)).count(), root_count);
    assert!(root_count == 0 || root_count == 3);
    let label = |i: u64| vec![b, a * i % p, 0, i * i * i % p];
    let mut degrees = [0; 4];
    let mut collisions = 0;
    let mut nonunits = 0;
    let mut zeros = 0;
    for i in 1..=h {
        let f = label(i);
        let mut product = vec![1];
        let mut shares_factor = false;
        for j in (1..=h).filter(|&j| j != i) {
            let g = label(j);
            let degree = gcd_degree(p, f.clone(), g.clone());
            // Root-free cubics are irreducible, and their common nonzero
            // constant term forces associates to be equal. In the split
            // example all three roots are simple and can be enumerated.
            let cube_collision = i * i * i % p == j * j * j % p;
            let expected = if root_count == 0 {
                if a == 0 && cube_collision {
                    3
                } else {
                    0
                }
            } else {
                (0..p)
                    .filter(|&x| is_root(i * x % p) && is_root(j * x % p))
                    .count()
            };
            assert_eq!(degree, expected);
            assert_eq!(f == g, degree == 3);
            if i < j {
                degrees[degree] += 1;
                collisions += usize::from(cube_collision);
            }
            shares_factor |= degree > 0;
            product = mul(p, &product, &g);
        }
        let mut r = rem(p, product, &f);
        let nonunit = gcd_degree(p, f, r.clone()) != 0;
        assert_eq!(nonunit, shares_factor);
        nonunits += usize::from(nonunit);
        zeros += usize::from(r.is_empty());
        r.resize(3, 0);
        assert_eq!(r.as_slice(), residue(p, a, b, h, i));
    }
    let small = h * h * h < p;
    if small {
        assert_eq!(collisions, 0);
    }
    if root_count == 0 {
        assert_eq!(nonunits, zeros);
        if small || a != 0 {
            assert_eq!(nonunits, 0);
        }
        if h == p - 1 && a == 0 {
            assert_eq!(zeros, h as usize);
        }
    } else {
        // 1 and 2 are both roots, so X-1 divides L(X) and L(2X).
        assert!(is_root(1) && is_root(2) && nonunits >= 2);
    }
    let [d0, d1, d2, d3] = degrees;
    assert_eq!(d0 + d1 + d2 + d3, (h * (h - 1) / 2) as usize);
    println!(
        "{p},{a},{b},{root_count},{h},{small},{collisions},{d0},{d1},{d2},{d3},{nonunits},{zeros}"
    );
}

fn main() {
    println!("p,a,b,roots,h,h_cubed_lt_p,cube_collision_pairs,gcd_deg0_pairs,gcd_deg1_pairs,gcd_deg2_pairs,gcd_deg3_pairs,nonunit_products,zero_products");
    for p in [31, 37] {
        for (a, b, roots) in [(0, 3, 0), (1, 3, 0), (p - 7, 6, 3)] {
            for h in [3, 4, p - 1] {
                check(p, a, b, h, roots);
            }
        }
    }
}
