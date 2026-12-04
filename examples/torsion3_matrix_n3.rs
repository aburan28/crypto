//! Matrix construction of the 3-torsion Kummer map over F_p (no i required).
//!
//! E: y^2 = x^3 + x^2 + 2a x + a^2, T=(0,a), ord(T)=3, w a primitive cube root.
//! On D = O+T+2T the space L(D) has basis {1, 1/x, y/x}.  tau_T^* acts as a 3x3
//! matrix M; the w-eigenvector v gives phi = (v0 x + v1 + v2 y)/x, which satisfies
//! phi(P+T) = w phi(P) and works for any p = 1 (mod 3), including p = 2^31-1.
//!
//! Build/run: rustc -O torsion3_matrix.rs -o torsion3_matrix && ./torsion3_matrix 1009 1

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

#[derive(Clone, Copy)]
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
}
impl Curve {
    fn rhs(&self, x: u64) -> u64 {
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
            let num = (3 * mulmod(p.x, p.x, m) % m + 2 * p.x % m + 2 * self.a % m) % m;
            let den = invmod((2 * p.y) % m, m);
            let l = mulmod(num, den, m);
            let x3 = (mulmod(l, l, m) + m - p.x + m - p.x + m - 1) % m;
            let y3 = (mulmod(l, (p.x + m - x3) % m, m) + m - p.y) % m;
            return Point::new(x3, y3);
        }
        let l = mulmod((q.y + m - p.y) % m, invmod((q.x + m - p.x) % m, m), m);
        let x3 = (mulmod(l, l, m) + m - p.x + m - q.x + m - 1) % m;
        let y3 = (mulmod(l, (p.x + m - x3) % m, m) + m - p.y) % m;
        Point::new(x3, y3)
    }
}

fn solve(mut a: Vec<Vec<u64>>, mut b: Vec<u64>, p: u64) -> Option<Vec<u64>> {
    let n = b.len();
    for c in 0..n {
        let mut piv = c;
        while piv < n && a[piv][c] == 0 {
            piv += 1;
        }
        if piv == n {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        let inv = invmod(a[c][c], p);
        for k in c..n {
            a[c][k] = mulmod(a[c][k], inv, p);
        }
        b[c] = mulmod(b[c], inv, p);
        for i in 0..n {
            if i != c && a[i][c] != 0 {
                let f = a[i][c];
                for k in c..n {
                    a[i][k] = (a[i][k] + p - mulmod(f, a[c][k], p)) % p;
                }
                b[i] = (b[i] + p - mulmod(f, b[c], p)) % p;
            }
        }
    }
    Some(b)
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let p: u64 = args.first().map(|s| s.parse().unwrap()).unwrap_or(1009);
    let a: u64 = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(1);
    let curve = Curve { p, a };
    let t = Point::new(0, a);
    assert_eq!(
        curve.add(curve.add(t, t), t).inf,
        true,
        "T must have order 3"
    );
    let w = {
        let m3 = (p - 3) % p; // -3
        let r = sqrt_mod(m3, p).expect("-3 must be a square (p = 1 mod 3)");
        mulmod((p - 1 + r) % p, invmod(2, p), p)
    };
    assert_eq!(powmod(w, 3, p), 1);
    if p < 1000 {
        assert_eq!((mulmod(w, w, p) + w + 1) % p, 0);
    }

    let basis = |pt: Point| -> Option<[u64; 3]> {
        if pt.inf || pt.x == 0 {
            return None;
        }
        let ix = invmod(pt.x, p);
        Some([1, ix, mulmod(pt.y, ix, p)])
    };
    let mut rng: u64 = 0x9e3779b97f4a7c15 ^ p ^ (a << 32);
    let mut next = || {
        rng = rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        rng >> 11
    };
    let random_point = |next: &mut dyn FnMut() -> u64| -> Option<Point> {
        for _ in 0..200 {
            let x = 2 + next() % (p - 2);
            if let Some(y) = sqrt_mod(curve.rhs(x), p) {
                return Some(Point::new(x, y));
            }
        }
        None
    };
    // Build M from 3 points: B_j = sum_k A_k M[k][j]
    let mut mat = vec![vec![0u64; 9]; 9];
    let mut rhs = vec![0u64; 9];
    let mut rows = 0;
    while rows < 9 {
        let pt = match random_point(&mut next) {
            Some(v) => v,
            None => continue,
        };
        let av = match basis(pt) {
            Some(v) => v,
            None => continue,
        };
        let bv = match basis(curve.add(pt, t)) {
            Some(v) => v,
            None => continue,
        };
        let j = rows / 3;
        let base = (rows / 3) * 3; // not used
        let _ = base;
        // one equation per j, but we need 9 equations: use 3 points, 3 j each
        let _ = j;
        let idx = rows; // 0..9
        let jj = idx % 3;
        for k in 0..3 {
            mat[idx][k * 3 + jj] = av[k];
        }
        rhs[idx] = bv[jj];
        rows += 1;
    }
    let sol = solve(mat, rhs, p).expect("matrix solve");
    let m = |i: usize, j: usize| sol[i * 3 + j];
    // M^3 = I
    let mm = |x: [[u64; 3]; 3], y: [[u64; 3]; 3]| -> [[u64; 3]; 3] {
        let mut z = [[0u64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let mut s = 0u64;
                for k in 0..3 {
                    s = (s + mulmod(x[i][k], y[k][j], p)) % p;
                }
                z[i][j] = s;
            }
        }
        z
    };
    let mut big = [[0u64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            big[i][j] = m(i, j);
        }
    }
    let m2 = mm(big, big);
    let m3 = mm(m2, big);
    let mut is_id = true;
    for i in 0..3 {
        for j in 0..3 {
            let want = if i == j { 1 } else { 0 };
            if m3[i][j] != want {
                is_id = false;
            }
        }
    }
    println!("p={p} a={a} w={w} M^3=I: {is_id}");
    for i in 0..3 {
        println!("M row {i}: {} {} {}", big[i][0], big[i][1], big[i][2]);
    }
    // eigen-checks
    for (name, lam) in [("1", 1u64), ("w", w), ("w2", mulmod(w, w, p))] {
        let mut em2 = vec![vec![0u64; 4]; 3];
        for i in 0..3 {
            for j in 0..3 {
                em2[i][j] = (big[i][j] + p - if i == j { lam } else { 0 }) % p;
            }
            em2[i][3] = 0;
        }
        // rank via 3x3 determinant
        let det = |m: &Vec<Vec<u64>>| -> u64 {
            let a = m[0][0];
            let b = m[0][1];
            let c = m[0][2];
            let d = m[1][0];
            let e = m[1][1];
            let f = m[1][2];
            let g = m[2][0];
            let h = m[2][1];
            let i2 = m[2][2];
            let t1 = mulmod(a, (mulmod(e, i2, p) + p - mulmod(f, h, p)) % p, p);
            let t2 = mulmod(b, (mulmod(d, i2, p) + p - mulmod(f, g, p)) % p, p);
            let t3 = mulmod(c, (mulmod(d, h, p) + p - mulmod(e, g, p)) % p, p);
            (t1 + p - t2 + t3) % p
        };
        println!("det(M - {name} I) = {}", det(&em2));
    }

    // eigenvector: (M - w I) v = 0
    let mut em = vec![vec![0u64; 4]; 3];
    for i in 0..3 {
        for j in 0..3 {
            em[i][j] = (big[i][j] + p - if i == j { w } else { 0 }) % p;
        }
        em[i][3] = 0;
    }
    // 3x3 nullspace: choose a free variable and solve the 2x2 subsystem
    let mut vecv: Option<[u64; 3]> = None;
    for free in 0..3 {
        let mut a2 = vec![vec![0u64; 2]; 2];
        let mut b2 = vec![0u64; 2];
        let mut col = 0;
        for j in 0..3 {
            if j == free {
                continue;
            }
            for i in 0..2 {
                a2[i][col] = em[i][j];
            }
            col += 1;
        }
        for i in 0..2 {
            b2[i] = (p - em[i][free]) % p;
        }
        if let Some(sv) = solve(a2, b2, p) {
            let mut v = [0u64; 3];
            let mut c = 0;
            for j in 0..3 {
                if j == free {
                    v[j] = 1;
                } else {
                    v[j] = sv[c];
                    c += 1;
                }
            }
            vecv = Some(v);
            break;
        }
    }
    let v = vecv.expect("eigenvector");
    println!("v = {v:?}");
    let phi = |pt: Point| -> Option<u64> {
        if pt.inf || pt.x == 0 {
            return None;
        }
        let val = (mulmod(v[0], pt.x, p) + v[1] + mulmod(v[2], pt.y, p)) % p;
        Some(mulmod(val, invmod(pt.x, p), p))
    };
    let mut ok = 0;
    let mut bad = 0;
    for _ in 0..50 {
        if let Some(pt) = random_point(&mut next) {
            if let (Some(l), Some(r)) = (phi(curve.add(pt, t)), phi(pt)) {
                if l == mulmod(w, r, p) {
                    ok += 1;
                } else {
                    bad += 1;
                }
            }
        }
    }
    println!("matrix phi equivariance ok/bad {ok}/{bad}");
    // at p=1009 compare with the slide phi (i-form)
    if let Some(i) = sqrt_mod(p - 1, p) {
        if let Some(s) = sqrt_mod(3, p) {
            let slides = |pt: Point| -> Option<u64> {
                if pt.inf {
                    return None;
                }
                let line = (pt.x + 3 * a) % p;
                let num = (mulmod(s, pt.y, p) + mulmod(i, line, p)) % p;
                let den = (p - mulmod(s, pt.y, p) + mulmod(i, line, p)) % p;
                if den == 0 {
                    None
                } else {
                    Some(mulmod(num, invmod(den, p), p))
                }
            };
            let mut ratios = std::collections::BTreeSet::new();
            for _ in 0..6 {
                if let Some(pt) = random_point(&mut next) {
                    if let (Some(u), Some(vv)) = (phi(pt), slides(pt)) {
                        if vv != 0 {
                            ratios.insert(mulmod(u, invmod(vv, p), p));
                        }
                    }
                }
            }
            println!("phi_matrix / phi_slide ratios: {ratios:?}");
        }
    }

    // ---- n=3 collocation with the matrix phi ----
    let mut monos3: Vec<(u32, u32, u32)> = Vec::new();
    for al in 0..7u32 {
        for be in 0..4u32 {
            for ga in 0..7u32 {
                if 3 * al + 6 * be + 3 * ga <= 18 {
                    monos3.push((al, be, ga));
                }
            }
        }
    }
    let cols3 = monos3.len();
    let mut mat3: Vec<Vec<u64>> = Vec::new();
    let mut tries3 = 0;
    while mat3.len() < 90 && tries3 < 100000 {
        tries3 += 1;
        let p1 = match random_point(&mut next) {
            Some(v) => v,
            None => continue,
        };
        let p2 = match random_point(&mut next) {
            Some(v) => v,
            None => continue,
        };
        let p3 = curve.neg(curve.add(p1, p2));
        let (a1, a2, a3) = match (phi(p1), phi(p2), phi(p3)) {
            (Some(x), Some(y), Some(z)) => (x, y, z),
            _ => continue,
        };
        if a1 == 0 || a2 == 0 || a3 == 0 {
            continue;
        }
        let c = [powmod(a1, 3, p), powmod(a2, 3, p), powmod(a3, 3, p)];
        let s1 = (c[0] + c[1] + c[2]) % p;
        let s2 = (mulmod(c[0], c[1], p) + mulmod(c[0], c[2], p) + mulmod(c[1], c[2], p)) % p;
        let e3 = mulmod(a1, mulmod(a2, a3, p), p);
        let vals = [s1, s2, e3];
        let mut row = Vec::with_capacity(cols3);
        for &(al, be, ga) in &monos3 {
            let mut vv = 1u64;
            if al > 0 {
                vv = mulmod(vv, powmod(vals[0], al as u64, p), p);
            }
            if be > 0 {
                vv = mulmod(vv, powmod(vals[1], be as u64, p), p);
            }
            if ga > 0 {
                vv = mulmod(vv, powmod(vals[2], ga as u64, p), p);
            }
            row.push(vv);
        }
        mat3.push(row);
    }
    // full RREF
    let nr = mat3.len();
    let mut pivots3: Vec<usize> = Vec::new();
    let mut r3 = 0;
    for c in 0..cols3 {
        let mut piv = r3;
        while piv < nr && mat3[piv][c] == 0 {
            piv += 1;
        }
        if piv == nr {
            continue;
        }
        mat3.swap(r3, piv);
        let inv = invmod(mat3[r3][c], p);
        for k in c..cols3 {
            mat3[r3][k] = mulmod(mat3[r3][k], inv, p);
        }
        for i in 0..nr {
            if i != r3 && mat3[i][c] != 0 {
                let f = mat3[i][c];
                for k in c..cols3 {
                    mat3[i][k] = (mat3[i][k] + p - mulmod(f, mat3[r3][k], p)) % p;
                }
            }
        }
        pivots3.push(c);
        r3 += 1;
        if r3 == nr {
            break;
        }
    }
    let free3: Vec<usize> = (0..cols3).filter(|c| !pivots3.contains(c)).collect();
    println!(
        "n3 matrix-phi: samples {} rank {} nullity {}",
        nr,
        pivots3.len(),
        free3.len()
    );
    if free3.len() == 1 {
        let f = free3[0];
        let mut x = vec![0u64; cols3];
        x[f] = 1;
        for (idx, &pc) in pivots3.iter().enumerate() {
            x[pc] = (p - mat3[idx][f]) % p;
        }
        let cnt = x.iter().filter(|c| **c != 0).count();
        println!("n3 matrix-phi terms={cnt}");
        // held-out check
        let (mut ok, mut bad) = (0usize, 0usize);
        let mut tried = 0usize;
        while ok + bad < 20 && tried < 100000 {
            tried += 1;
            let p1 = match random_point(&mut next) {
                Some(v) => v,
                None => continue,
            };
            let p2 = match random_point(&mut next) {
                Some(v) => v,
                None => continue,
            };
            let p3 = curve.neg(curve.add(p1, p2));
            let (a1, a2, a3) = match (phi(p1), phi(p2), phi(p3)) {
                (Some(x), Some(y), Some(z)) => (x, y, z),
                _ => continue,
            };
            let c = [powmod(a1, 3, p), powmod(a2, 3, p), powmod(a3, 3, p)];
            let s1 = (c[0] + c[1] + c[2]) % p;
            let s2 = (mulmod(c[0], c[1], p) + mulmod(c[0], c[2], p) + mulmod(c[1], c[2], p)) % p;
            let e3 = mulmod(a1, mulmod(a2, a3, p), p);
            let vals = [s1, s2, e3];
            let mut val = 0u64;
            for (j, &(al, be, ga)) in monos3.iter().enumerate() {
                if x[j] == 0 {
                    continue;
                }
                let mut vv = 1u64;
                if al > 0 {
                    vv = mulmod(vv, powmod(vals[0], al as u64, p), p);
                }
                if be > 0 {
                    vv = mulmod(vv, powmod(vals[1], be as u64, p), p);
                }
                if ga > 0 {
                    vv = mulmod(vv, powmod(vals[2], ga as u64, p), p);
                }
                val = (val + mulmod(x[j], vv, p)) % p;
            }
            if val == 0 {
                ok += 1;
            } else {
                bad += 1;
            }
        }
        println!("n3 matrix-phi heldout ok/bad {ok}/{bad}");
    }
}
