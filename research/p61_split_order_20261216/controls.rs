// rustc --edition=2021 -D warnings -C overflow-checks=yes -O controls.rs -o /tmp/trailing-controls
// /tmp/trailing-controls | cmp - controls.csv
//
// Coefficients ascend in X, then in T. Two factors of X-degree <= 2
// and a scalar of X-degree <= 1 fit without truncation.
type Poly = [i32; 6];
type Factor = [Poly; 2];
type Product = [Poly; 3];
const ZERO: Poly = [0; 6];
const ONE: Poly = [1, 0, 0, 0, 0, 0];

fn evaluate(p: i32, f: &Poly, a: i32) -> i32 {
    f.iter().rev().fold(0, |v, c| (v * a + c) % p)
}

// Exact repeated division by X-a, including when the multiplicity reaches
// or exceeds the characteristic. No factorization of P is used here.
fn order(p: i32, mut f: Poly, a: i32) -> usize {
    let degree = f.iter().rposition(|&c| c != 0).unwrap();
    for k in 0..degree {
        let mut quotient = ZERO;
        let mut carry = 0;
        for j in (1..=degree - k).rev() {
            carry = (f[j] + a * carry) % p;
            quotient[j - 1] = carry;
        }
        if (f[0] + a * carry) % p != 0 {
            return k;
        }
        f = quotient;
    }
    degree
}

// None signals that the specialization is the zero polynomial in T.
fn measure(p: i32, f: &Product, a: i32) -> Option<(usize, usize, usize)> {
    let k = f.iter().position(|c| *c != ZERO).unwrap();
    let m = f.iter().position(|c| evaluate(p, c, a) != 0)?;
    Some((k, m, order(p, f[k], a)))
}

fn expand(p: i32, scalar: Poly, f: Factor, g: Factor) -> Product {
    let mut out = [ZERO; 3];
    for i in 0..2 {
        for j in 0..2 {
            for x in 0..3 {
                for y in 0..3 {
                    for z in 0..2 {
                        out[i + j][x + y + z] += f[i][x] * g[j][y] * scalar[z];
                    }
                }
            }
        }
    }
    for c in out.iter_mut().flatten() {
        *c %= p;
    }
    out
}

#[derive(Default)]
struct Counts {
    products: usize,
    zero: usize,
    valid: usize,
    jumps: usize,
    strict: usize,
    repeated: usize,
    permanent: usize,
    infinity: usize,
    slope_drop: usize,
}

fn check(p: i32, scalar: Poly, f: Factor, g: Factor, n: &mut Counts) {
    let product = expand(p, scalar, f, g);
    n.products += 1;
    for a in 0..p {
        let nonzero = evaluate(p, &scalar, a) != 0
            && [f, g]
                .iter()
                .all(|[u, v]| evaluate(p, u, a) != 0 || evaluate(p, v, a) != 0);
        let measured = measure(p, &product, a);
        assert_eq!(measured.is_some(), nonzero);
        let Some((k, m, ord)) = measured else {
            n.zero += 1;
            continue;
        };
        // At a valid specialization each permanent T contributes one to
        // both degrees. For nonzero u of degree <= 2, a root is double
        // exactly when its formal derivative vanishes there.
        let mut generic = 0;
        let mut special = 0;
        let mut multiplicity = 0;
        for [u, _] in [f, g] {
            if u == ZERO {
                generic += 1;
            }
            if evaluate(p, &u, a) == 0 {
                special += 1;
                if u != ZERO {
                    multiplicity += 1 + usize::from((u[1] + 2 * a * u[2]) % p == 0);
                }
            }
        }
        assert_eq!((k, m, ord), (generic, special, multiplicity));
        assert!(k <= m && m - k <= ord);
        n.valid += 1;
        n.jumps += usize::from(m > k);
        n.strict += usize::from(m - k < ord);
        n.repeated += usize::from(f == g);
        n.permanent += usize::from(k > 0);
        n.infinity += usize::from(f[1] == ZERO || g[1] == ZERO);
        n.slope_drop += usize::from(
            [f, g]
                .iter()
                .any(|[_, v]| *v != ZERO && evaluate(p, v, a) == 0),
        );
    }
}

fn run(p: i32, d: usize) {
    // All nonzero u + vT with deg_X u,v <= d, unordered pairs with
    // replacement. Scalars are monic 1 or X-r, covering degree <= 1 up
    // to an irrelevant nonzero constant. Count presentations, not images.
    assert!(d == 1 || d == 2);
    let mut factors = Vec::new();
    for mut code in 1..p.pow(2 * (d as u32 + 1)) {
        let mut factor = [ZERO; 2];
        for c in &mut factor {
            for slot in &mut c[..=d] {
                *slot = code % p;
                code /= p;
            }
        }
        factors.push(factor);
    }
    let mut n = Counts::default();
    for (i, &f) in factors.iter().enumerate() {
        for &g in &factors[..=i] {
            check(p, ONE, f, g, &mut n);
            for b in 0..p {
                check(p, [b, 1, 0, 0, 0, 0], f, g, &mut n);
            }
        }
    }
    let q = p as usize;
    let pairs = |size: usize| size * (size + 1) / 2;
    assert_eq!(n.products, (q + 1) * pairs(factors.len()));
    assert_eq!(n.valid + n.zero, q * n.products);
    // At each a, exclude factors for which both coefficient evaluations
    // vanish. Exactly p of the p+1 monic scalar choices survive.
    let usable = (q * q - 1) * q.pow(2 * d as u32);
    assert_eq!(n.valid, q * q * pairs(usable));
    assert_eq!(n.strict > 0, d == 2);
    assert!(n.jumps > 0 && n.repeated > 0 && n.permanent > 0 && n.infinity > 0 && n.slope_drop > 0);
    println!(
        "{p},{d},{},{},{},{},{},{},{},{},{},{}",
        factors.len(),
        n.products,
        n.zero,
        n.valid,
        n.jumps,
        n.strict,
        n.repeated,
        n.permanent,
        n.infinity,
        n.slope_drop
    );
}

fn examples(p: i32) {
    let minus_x = [0, p - 1, 0, 0, 0, 0];
    let minus_x2 = [0, 0, p - 1, 0, 0, 0];
    let plus_x = [0, 1, 0, 0, 0, 0];
    // T²-X is not split over F_p[X]. At 0 the jump 2 exceeds order 1.
    let nonsplit = [minus_x, ZERO, ONE];
    assert_eq!(measure(p, &nonsplit, 0), Some((0, 2, 1)));
    // T²-X² has two linear factors, coincident in characteristic two.
    let split = expand(p, ONE, [minus_x, ONE], [plus_x, ONE]);
    assert_eq!(split, [minus_x2, ZERO, ONE]);
    assert_eq!(measure(p, &split, 0), Some((0, 2, 2)));
    // T(T-X²) has a permanent zero and a strict inequality 1 < 2.
    let strict = expand(p, ONE, [ZERO, ONE], [minus_x2, ONE]);
    assert_eq!(measure(p, &strict, 0), Some((1, 2, 2)));
}

fn main() {
    println!("p,max_x_degree,factors,products,zero_specializations,valid,jumps,strict,repeated,permanent_t,infinity,vanishing_slope");
    for (p, d) in [(2, 2), (3, 2), (5, 1)] {
        examples(p);
        run(p, d);
    }
}
