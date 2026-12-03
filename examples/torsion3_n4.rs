//! 3-torsion (Kummer cube-root) symmetrized summation polynomial at n = 4.
//!
//! Same construction as `torsion3_semaev.rs`:
//!   E: y^2 = x^3 + x^2 + 2a x + a^2, T=(0,a), s^2=3, i^2=-1, w=(-1+is)/2,
//!   phi(P) = (s y + i(x+3a)) / (-s y + i(x+3a)),  phi(P+T)=w phi(P).
//! Invariant ring G(3,3,4): K[s1,s2,s3,e4], s_j elementary in X_i^3, weights 3,6,9,4.
//! P_{phi,4} has per-variable degree 27 and weighted degree <= 108; the basis has
//! 13,063 monomials.  Recover it from decomposition samples P1+...+P4=O.
//!
//! Build/run: rustc -O torsion3_n4.rs -o torsion3_n4 && ./torsion3_n4 1009 1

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

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let p: u64 = args.first().map(|s| s.parse().unwrap()).unwrap_or(1009);
    let a: u64 = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(1);
    let bound: u64 = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(108);
    let curve = Curve { p, a };
    let i = sqrt_mod(p - 1, p).expect("i");
    let s = sqrt_mod(3, p).expect("sqrt3");
    let inv2 = invmod(2, p);
    let w = mulmod((p - 1 + mulmod(i, s, p)) % p, inv2, p);
    assert_eq!(powmod(w, 3, p), 1);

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
