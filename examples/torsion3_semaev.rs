//! 3-torsion (Kummer cube-root) symmetrized summation polynomial.
//!
//! Curve E: y^2 = x^3 + x^2 + 2a x + a^2 (the slide family), T = (0,a), ord(T)=3.
//! For a primitive cube root w, the degree-3 morphism
//!     phi(P) = (s y + i (x+3a)) / (-s y + i (x+3a)),  s^2=3, i^2=-1,
//! satisfies phi(P+T) = w phi(P).  The invariant ring of G_3 = (Z/3)^{n-1} x S_n is
//! K[s_1,...,s_{n-1}, e_n] with s_j elementary in X_i^3 and e_n = prod X_i.
//! We recover P_{phi,3} in (s_1,s_2,e_3) by sampling decompositions
//! P1 + P2 + P3 = O and taking the nullspace of the monomial evaluation matrix.
//!
//! Build/run: rustc -O torsion3_semaev.rs -o torsion3_semaev && ./torsion3_semaev 1009 1

use std::env;

fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            acc = mulmod(acc, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    acc
}

fn invmod(a: u64, p: u64) -> u64 {
    powmod(a, p - 2, p)
}

/// Tonelli-Shanks square root.
fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if powmod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(powmod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while powmod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = powmod(z, q, p);
    let mut t = powmod(a, q, p);
    let mut r = powmod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 0u32;
        let mut t2 = t;
        while t2 != 1 {
            t2 = mulmod(t2, t2, p);
            i += 1;
        }
        let b = powmod(c, 1u64 << (m - i - 1), p);
        r = mulmod(r, b, p);
        c = mulmod(b, b, p);
        t = mulmod(t, c, p);
        m = i;
    }
    Some(r)
}

#[derive(Clone, Copy, Debug)]
struct Point {
    x: u64,
    y: u64,
    inf: bool,
}

impl Point {
    fn inf() -> Self {
        Point {
            x: 0,
            y: 0,
            inf: true,
        }
    }
    fn new(x: u64, y: u64) -> Self {
        Point { x, y, inf: false }
    }
}

struct Curve {
    p: u64,
    a: u64,
    one: u64, // x^2 coefficient
}

impl Curve {
    fn rhs(&self, x: u64) -> u64 {
        // x^3 + x^2 + 2a x + a^2
        let x2 = mulmod(x, x, self.p);
        let x3 = mulmod(x2, x, self.p);
        let mut v = (x3 + x2) % self.p;
        v = (v + mulmod(2 * self.a % self.p, x, self.p)) % self.p;
        (v + mulmod(self.a, self.a, self.p)) % self.p
    }
    fn neg(&self, p: Point) -> Point {
        if p.inf {
            p
        } else {
            Point::new(p.x, (self.p - p.y) % self.p)
        }
    }
    fn add(&self, p: Point, q: Point) -> Point {
        let m = self.p;
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if (p.y + q.y).is_multiple_of(m) {
                return Point::inf();
            }
            // double
            let num = (3 * mulmod(p.x, p.x, m) % m + 2 * p.x % m + 2 * self.a % m) % m;
            let den = invmod((2 * p.y) % m, m);
            let l = mulmod(num, den, m);
            let x3 = (mulmod(l, l, m) + m - p.x + m - p.x + m - self.one) % m;
            let y3 = (mulmod(l, (p.x + m - x3) % m, m) + m - p.y) % m;
            return Point::new(x3, y3);
        }
        let l = mulmod((q.y + m - p.y) % m, invmod((q.x + m - p.x) % m, m), m);
        let x3 = (mulmod(l, l, m) + m - p.x + m - q.x + m - self.one) % m;
        let y3 = (mulmod(l, (p.x + m - x3) % m, m) + m - p.y) % m;
        Point::new(x3, y3)
    }
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let p: u64 = args.first().map(|s| s.parse().unwrap()).unwrap_or(1009);
    let a: u64 = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(1);
    let one = 1u64;
    let curve = Curve { p, a, one };
    let i = sqrt_mod(p - 1, p).expect("i = sqrt(-1)");
    let s = sqrt_mod(3, p).expect("sqrt(3)");
    let inv2 = invmod(2, p);
    let w = mulmod((p - 1 + mulmod(i, s, p)) % p, inv2, p); // (-1 + i s)/2
    assert_eq!(powmod(w, 3, p), 1, "w must be a cube root of unity");
    assert_eq!((w * w % p + w + 1) % p, 0, "w^2 + w + 1 = 0");

    let phi = |pt: Point| -> Option<u64> {
        if pt.inf {
            return None;
        }
        let line = (pt.x + 3 * a) % p;
        let iy = mulmod(i, line, p);
        let sy = mulmod(s, pt.y, p);
        let num = (sy + iy) % p;
        let den = (p - sy + iy) % p;
        if den == 0 {
            return None;
        }
        Some(mulmod(num, invmod(den, p), p))
    };

    // sanity: phi(P+T) = w phi(P)
    let t = Point::new(0, a);
    let mut rng: u64 = 0x9e3779b97f4a7c15 ^ p ^ (a << 32);
    let mut next = || {
        rng = rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        rng >> 11
    };
    let random_point = |next: &mut dyn FnMut() -> u64| -> Option<Point> {
        for _ in 0..200 {
            let x = 1 + next() % (p - 1);
            if let Some(y) = sqrt_mod(curve.rhs(x), p) {
                return Some(Point::new(x, y));
            }
        }
        None
    };
    let mut ok = 0;
    let mut bad = 0;
    for _ in 0..50 {
        if let Some(pt) = random_point(&mut next) {
            let lhs = phi(curve.add(pt, t));
            let rhs = phi(pt).map(|v| mulmod(w, v, p));
            if lhs == rhs {
                ok += 1;
            } else {
                bad += 1;
            }
        }
    }
    println!("p={p} a={a} w={w} equivariance ok/bad {ok}/{bad}");

    // monomials 3*al + 6*be + 3*ga <= 18
    let mut monos: Vec<(u32, u32, u32)> = Vec::new();
    for al in 0..7u32 {
        for be in 0..4u32 {
            for ga in 0..7u32 {
                if 3 * al + 6 * be + 3 * ga <= 18 {
                    monos.push((al, be, ga));
                }
            }
        }
    }
    let cols = monos.len();
    let want = 90usize;
    let mut rows: Vec<Vec<u64>> = Vec::new();
    let mut tries = 0usize;
    while rows.len() < want && tries < 200000 {
        tries += 1;
        let p1 = match random_point(&mut next) {
            Some(x) => x,
            None => continue,
        };
        let p2 = match random_point(&mut next) {
            Some(x) => x,
            None => continue,
        };
        let a1 = match phi(p1) {
            Some(x) => x,
            None => continue,
        };
        let a2 = match phi(p2) {
            Some(x) => x,
            None => continue,
        };
        let p3 = curve.neg(curve.add(p1, p2));
        let a3 = match phi(p3) {
            Some(x) => x,
            None => continue,
        };
        let a13 = powmod(a1, 3, p);
        let a23 = powmod(a2, 3, p);
        let a33 = powmod(a3, 3, p);
        let s1 = (a13 + a23 + a33) % p;
        let s2 = (mulmod(a13, a23, p) + mulmod(a13, a33, p) + mulmod(a23, a33, p)) % p;
        let e3 = mulmod(a1, mulmod(a2, a3, p), p);
        let mut row = Vec::with_capacity(cols);
        for &(al, be, ga) in &monos {
            let mut v = 1u64;
            if al > 0 {
                v = mulmod(v, powmod(s1, al as u64, p), p);
            }
            if be > 0 {
                v = mulmod(v, powmod(s2, be as u64, p), p);
            }
            if ga > 0 {
                v = mulmod(v, powmod(e3, ga as u64, p), p);
            }
            row.push(v);
        }
        rows.push(row);
    }
    println!("samples {} monomials {}", rows.len(), cols);

    // RREF over F_p
    let nrows = rows.len();
    let mut mat = rows;
    let mut pivots: Vec<usize> = Vec::new();
    let mut r = 0usize;
    for c in 0..cols {
        let mut piv = r;
        while piv < nrows && mat[piv][c] == 0 {
            piv += 1;
        }
        if piv == nrows {
            continue;
        }
        mat.swap(r, piv);
        let inv = invmod(mat[r][c], p);
        for k in c..cols {
            mat[r][k] = mulmod(mat[r][k], inv, p);
        }
        for i in 0..nrows {
            if i != r && mat[i][c] != 0 {
                let f = mat[i][c];
                for k in c..cols {
                    mat[i][k] = (mat[i][k] + p - mulmod(f, mat[r][k], p)) % p;
                }
            }
        }
        pivots.push(c);
        r += 1;
        if r == nrows {
            break;
        }
    }
    let free: Vec<usize> = (0..cols).filter(|c| !pivots.contains(c)).collect();
    println!(
        "rank {} free {} (nullity {})",
        pivots.len(),
        free.len(),
        free.len()
    );
    if free.len() != 1 {
        println!("expected nullity 1");
        return;
    }
    // nullspace basis vector for the single free column
    let f = free[0];
    let mut coef = vec![0u64; cols];
    coef[f] = 1;
    for (idx, &pc) in pivots.iter().enumerate() {
        coef[pc] = (p - mat[idx][f]) % p;
    }
    let nz: Vec<((u32, u32, u32), u64)> = monos
        .iter()
        .cloned()
        .zip(coef.iter().cloned())
        .filter(|(_, c)| *c != 0)
        .collect();
    println!("P_{{phi,3}} terms={} support:", nz.len());
    for ((al, be, ga), _c) in &nz {
        print!("(s1^{} s2^{} e3^{}) ", al, be, ga);
    }
    println!();
}
