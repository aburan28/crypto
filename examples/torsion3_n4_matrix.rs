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
    let bound: u64 = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(108);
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

    // monomials 3al+6be+9ga+4de <= 108
    let mut monos: Vec<(u32, u32, u32, u32)> = Vec::new();
    for al in 0..37u32 {
        for be in 0..19u32 {
            for ga in 0..13u32 {
                for de in 0..28u32 {
                    if 3 * al as u64 + 6 * be as u64 + 9 * ga as u64 + 4 * de as u64 <= bound {
                        monos.push((al, be, ga, de));
                    }
                }
            }
        }
    }
    let cols = monos.len();
    println!("p={p} a={a} bound={bound} monomials={cols}");
    let want = cols + 40;
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(want);
    let mut tries = 0usize;
    while mat.len() < want && tries < 2000000 {
        tries += 1;
        let p1 = match random_point(&mut next) {
            Some(x) => x,
            None => continue,
        };
        let p2 = match random_point(&mut next) {
            Some(x) => x,
            None => continue,
        };
        let p3 = match random_point(&mut next) {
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
        let a3 = match phi(p3) {
            Some(x) => x,
            None => continue,
        };
        let p4 = curve.neg(curve.add(curve.add(p1, p2), p3));
        let a4 = match phi(p4) {
            Some(x) => x,
            None => continue,
        };
        let c = [
            powmod(a1, 3, p),
            powmod(a2, 3, p),
            powmod(a3, 3, p),
            powmod(a4, 3, p),
        ];
        // elementary in c
        let e1 = (c[0] + c[1] + c[2] + c[3]) % p;
        let e2 = (mulmod(c[0], c[1], p)
            + mulmod(c[0], c[2], p)
            + mulmod(c[0], c[3], p)
            + mulmod(c[1], c[2], p)
            + mulmod(c[1], c[3], p)
            + mulmod(c[2], c[3], p))
            % p;
        let e3 = (mulmod(c[0], mulmod(c[1], c[2], p), p)
            + mulmod(c[0], mulmod(c[1], c[3], p), p)
            + mulmod(c[0], mulmod(c[2], c[3], p), p)
            + mulmod(c[1], mulmod(c[2], c[3], p), p))
            % p;
        if a1 == 0 || a2 == 0 || a3 == 0 || a4 == 0 {
            continue;
        }
        let z = |a: u64| -> u64 {
            let a2 = mulmod(a, a, p);
            (a2 + invmod(a2, p)) % p
        };
        let zs = [z(a1), z(a2), z(a3), z(a4)];
        let mut dup = false;
        for i in 0..4 {
            for j in (i + 1)..4 {
                if zs[i] == zs[j] {
                    dup = true;
                }
            }
        }
        if dup {
            continue;
        }
        if p1.y == 0 || p2.y == 0 || p3.y == 0 || p4.y == 0 {
            continue;
        }
        let e4 = mulmod(a1, mulmod(a2, mulmod(a3, a4, p), p), p);
        // powers
        let max_a = 36usize;
        let max_b = 18usize;
        let max_g = 12usize;
        let max_d = 27usize;
        let mut pa = vec![1u64; max_a + 1];
        let mut pb = vec![1u64; max_b + 1];
        let mut pg = vec![1u64; max_g + 1];
        let mut pd = vec![1u64; max_d + 1];
        for k in 1..=max_a {
            pa[k] = mulmod(pa[k - 1], e1, p);
        }
        for k in 1..=max_b {
            pb[k] = mulmod(pb[k - 1], e2, p);
        }
        for k in 1..=max_g {
            pg[k] = mulmod(pg[k - 1], e3, p);
        }
        for k in 1..=max_d {
            pd[k] = mulmod(pd[k - 1], e4, p);
        }
        let mut row = Vec::with_capacity(cols);
        for &(al, be, ga, de) in &monos {
            row.push(mulmod(
                mulmod(pa[al as usize], pb[be as usize], p),
                mulmod(pg[ga as usize], pd[de as usize], p),
                p,
            ));
        }
        mat.push(row);
    }
    println!("samples {}", mat.len());

    // forward elimination
    let nrows = mat.len();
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
        for i in (r + 1)..nrows {
            if mat[i][c] != 0 {
                let f = mat[i][c];
                mat[i][c] = 0;
                for k in (c + 1)..cols {
                    mat[i][k] = (mat[i][k] + p - mulmod(f, mat[r][k], p)) % p;
                }
            }
        }
        pivots.push(c);
        r += 1;
        if r == nrows {
            break;
        }
        if r % 1000 == 0 {
            eprintln!("pivot {r}");
        }
    }
    let free: Vec<usize> = (0..cols).filter(|c| !pivots.contains(c)).collect();
    println!(
        "rank {} free {} (nullity {})",
        pivots.len(),
        free.len(),
        free.len()
    );
    let wt = |m: &(u32, u32, u32, u32)| -> u64 {
        3 * m.0 as u64 + 6 * m.1 as u64 + 9 * m.2 as u64 + 4 * m.3 as u64
    };
    let mut cands: Vec<(u64, usize, usize, Vec<u64>)> = Vec::new();
    for &f in &free {
        let mut x = vec![0u64; cols];
        x[f] = 1;
        for (idx, &pc) in pivots.iter().enumerate().rev() {
            let row = &mat[idx];
            let mut v = 0u64;
            for k in (pc + 1)..cols {
                if row[k] != 0 && x[k] != 0 {
                    v = (v + mulmod(row[k], x[k], p)) % p;
                }
            }
            x[pc] = (p - v) % p;
        }
        let maxw = monos
            .iter()
            .zip(x.iter())
            .filter(|(_, c)| **c != 0)
            .map(|(m, _)| wt(m))
            .max()
            .unwrap_or(0);
        let cnt = x.iter().filter(|c| **c != 0).count();
        cands.push((maxw, cnt, f, x));
    }
    cands.sort_by_key(|c| (c.0, c.1));
    for (maxw, cnt, f, _) in cands.iter().take(14) {
        println!("cand free={f} maxwt={maxw} terms={cnt}");
    }
    if let Some((maxw, cnt, _, x)) = cands.first() {
        println!("minimal maxwt={maxw} terms={cnt}");
        let nz: Vec<((u32, u32, u32, u32), u64)> = monos
            .iter()
            .cloned()
            .zip(x.iter().cloned())
            .filter(|(_, c)| *c != 0)
            .collect();
        for ((al, be, ga, de), _) in nz.iter().take(40) {
            print!("(s1^{} s2^{} s3^{} e4^{}) ", al, be, ga, de);
        }
        println!();
        for ((al, be, ga, de), c) in nz.iter() {
            println!("T {al} {be} {ga} {de} {c}");
        }
        // held-out verification on fresh decompositions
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
            let p3 = match random_point(&mut next) {
                Some(v) => v,
                None => continue,
            };
            let p4 = curve.neg(curve.add(curve.add(p1, p2), p3));
            let (a1, a2, a3, a4) = match (phi(p1), phi(p2), phi(p3), phi(p4)) {
                (Some(w), Some(x), Some(y), Some(z)) => (w, x, y, z),
                _ => continue,
            };
            if a1 == 0 || a2 == 0 || a3 == 0 || a4 == 0 {
                continue;
            }
            if p1.y == 0 || p2.y == 0 || p3.y == 0 || p4.y == 0 {
                continue;
            }
            let c = [
                powmod(a1, 3, p),
                powmod(a2, 3, p),
                powmod(a3, 3, p),
                powmod(a4, 3, p),
            ];
            let e1 = (c[0] + c[1] + c[2] + c[3]) % p;
            let e2 = (mulmod(c[0], c[1], p)
                + mulmod(c[0], c[2], p)
                + mulmod(c[0], c[3], p)
                + mulmod(c[1], c[2], p)
                + mulmod(c[1], c[3], p)
                + mulmod(c[2], c[3], p))
                % p;
            let e3 = (mulmod(c[0], mulmod(c[1], c[2], p), p)
                + mulmod(c[0], mulmod(c[1], c[3], p), p)
                + mulmod(c[0], mulmod(c[2], c[3], p), p)
                + mulmod(c[1], mulmod(c[2], c[3], p), p))
                % p;
            let e4 = mulmod(a1, mulmod(a2, mulmod(a3, a4, p), p), p);
            let mut val = 0u64;
            for (j, &(al, be, ga, de)) in monos.iter().enumerate() {
                if x[j] == 0 {
                    continue;
                }
                let mut m = 1u64;
                if al > 0 {
                    m = mulmod(m, powmod(e1, al as u64, p), p);
                }
                if be > 0 {
                    m = mulmod(m, powmod(e2, be as u64, p), p);
                }
                if ga > 0 {
                    m = mulmod(m, powmod(e3, ga as u64, p), p);
                }
                if de > 0 {
                    m = mulmod(m, powmod(e4, de as u64, p), p);
                }
                val = (val + mulmod(x[j], m, p)) % p;
            }
            if val == 0 {
                ok += 1;
            } else {
                bad += 1;
            }
        }
        println!("heldout ok/bad {ok}/{bad} (tried {tried})");
    }
}
