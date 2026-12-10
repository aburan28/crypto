// Exact check that relations mixing points of E and of its quadratic twist E^d
// split into a relation among E-points and a relation among twist points.
//
// For y^2 = f(x) = x^3 + a x + b over F_p and a non-residue d, a point
// (x, y') of E^d : d y'^2 = f(x) is the point (x, y' s) of E(F_{p^2}), s^2 = d.
// Hence E(F_p) and E^d(F_p) are two subgroups of E(F_{p^2}) that meet only in
// the points with y = 0. A zero sum S_E + S_T = O (S_E a sum of E-points, S_T
// of twist points) forces S_E = -S_T in both subgroups, so S_E and S_T are 2-torsion.
//
// The program computes, over every prime p in a range and several curves:
//   1. the intersection of the two subgroups inside E(F_{p^2}) (must be {y = 0}),
//   2. the number of zero-sum triples (P1, P2, P3) of types (E, E, T) and (E, T, T)
//      among points with y != 0 (must be 0),
//   3. the number of zero-sum 4-tuples of type (E, E, T, T) among points with y != 0
//      whose E-part sum is not O (must be 0): every mixed 4-relation is a pure E
//      relation plus a pure twist relation.
// No sampling: all points are enumerated.
//
//   cargo run --release --example twist_closure_check -- --pmin 101 --pmax 331 --curves 4
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
struct F2 {
    a: u64,
    b: u64,
}

struct Ctx {
    p: u64,
    d: u64,
}

fn inv_mod(a: u64, p: u64) -> u64 {
    let (mut t, mut nt, mut r, mut nr) = (0i64, 1i64, p as i64, a as i64);
    while nr != 0 {
        let q = r / nr;
        (t, nt) = (nt, t - q * nt);
        (r, nr) = (nr, r - q * nr);
    }
    t.rem_euclid(p as i64) as u64
}

impl Ctx {
    fn add(&self, x: F2, y: F2) -> F2 {
        F2 {
            a: (x.a + y.a) % self.p,
            b: (x.b + y.b) % self.p,
        }
    }
    fn sub(&self, x: F2, y: F2) -> F2 {
        F2 {
            a: (x.a + self.p - y.a) % self.p,
            b: (x.b + self.p - y.b) % self.p,
        }
    }
    fn mul(&self, x: F2, y: F2) -> F2 {
        let p = self.p;
        F2 {
            a: (x.a * y.a + self.d * (x.b * y.b % p)) % p,
            b: (x.a * y.b + x.b * y.a) % p,
        }
    }
    fn inv(&self, x: F2) -> F2 {
        let p = self.p;
        let n = (x.a * x.a % p + p - self.d * (x.b * x.b % p) % p) % p;
        let ni = inv_mod(n, p);
        F2 {
            a: x.a * ni % p,
            b: (p - x.b) % p * ni % p,
        }
    }
}

type Pt = Option<(F2, F2)>;

fn add_pt(c: &Ctx, a: u64, p1: Pt, p2: Pt) -> Pt {
    let (x1, y1) = p1?;
    let Some((x2, y2)) = p2 else { return p1 };
    let lam = if x1 == x2 {
        if c.add(y1, y2) == (F2 { a: 0, b: 0 }) {
            return None;
        }
        let num = c.add(c.mul(F2 { a: 3, b: 0 }, c.mul(x1, x1)), F2 { a, b: 0 });
        c.mul(num, c.inv(c.add(y1, y1)))
    } else {
        c.mul(c.sub(y2, y1), c.inv(c.sub(x2, x1)))
    };
    let x3 = c.sub(c.sub(c.mul(lam, lam), x1), x2);
    let y3 = c.sub(c.mul(lam, c.sub(x1, x3)), y1);
    Some((x3, y3))
}

fn neg(c: &Ctx, p: Pt) -> Pt {
    p.map(|(x, y)| (x, c.sub(F2 { a: 0, b: 0 }, y)))
}

fn is_prime(n: u64) -> bool {
    n >= 2 && (2..).take_while(|q| q * q <= n).all(|q| n % q != 0)
}

fn legendre(a: u64, p: u64) -> i64 {
    let mut r = 1u64;
    let (mut base, mut e) = (a % p, (p - 1) / 2);
    while e > 0 {
        if e & 1 == 1 {
            r = r * base % p;
        }
        base = base * base % p;
        e >>= 1;
    }
    if r == 0 {
        0
    } else if r == 1 {
        1
    } else {
        -1
    }
}

fn sqrt_brute(a: u64, p: u64) -> Option<u64> {
    (0..p).find(|y| y * y % p == a % p)
}

fn arg(args: &[String], n: &str, d: u64) -> u64 {
    args.iter()
        .position(|a| a == n)
        .and_then(|i| args.get(i + 1)?.parse().ok())
        .unwrap_or(d)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (pmin, pmax, curves) = (
        arg(&args, "--pmin", 101),
        arg(&args, "--pmax", 331),
        arg(&args, "--curves", 4),
    );
    let mut seed = arg(&args, "--seed", 20261210);
    let mut rng = || {
        seed = seed.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    };
    let (
        mut tot_curves,
        mut bad_inter,
        mut bad3,
        mut bad4,
        mut nonempty4,
        mut tot_pts_e,
        mut tot_pts_t,
    ) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    for p in pmin..=pmax {
        if !is_prime(p) || p < 5 {
            continue;
        }
        let d = (2..p).find(|&d| legendre(d, p) == -1).unwrap();
        let c = Ctx { p, d };
        for _ in 0..curves {
            let (a, b) = (rng() % p, rng() % p);
            if (4 * a * a % p * a + 27 * b % p * b) % p == 0 {
                continue;
            }
            tot_curves += 1;
            let f = |x: u64| (x * x % p * x + a * x + b) % p;
            // E(F_p) and the embedded twist points, with y != 0 in the lists used below.
            let mut e_pts: Vec<(F2, F2)> = Vec::new();
            let mut t_pts: Vec<(F2, F2)> = Vec::new();
            let mut e_all: HashMap<(F2, F2), ()> = HashMap::new();
            let mut t_all: HashMap<(F2, F2), ()> = HashMap::new();
            let dinv = inv_mod(d, p);
            for x in 0..p {
                let fx = f(x);
                if let Some(y) = sqrt_brute(fx, p) {
                    let ys = if y == 0 { vec![0] } else { vec![y, p - y] };
                    for yy in ys {
                        let pt = (F2 { a: x, b: 0 }, F2 { a: yy, b: 0 });
                        e_all.insert(pt, ());
                        if yy != 0 {
                            e_pts.push(pt);
                        }
                    }
                }
                if let Some(yp) = sqrt_brute(fx * dinv % p, p) {
                    let ys = if yp == 0 { vec![0] } else { vec![yp, p - yp] };
                    for yy in ys {
                        let pt = (F2 { a: x, b: 0 }, F2 { a: 0, b: yy });
                        t_all.insert(pt, ());
                        if yy != 0 {
                            t_pts.push(pt);
                        }
                    }
                }
            }
            tot_pts_e += e_all.len() as u64;
            tot_pts_t += t_all.len() as u64;
            // 1. intersection of the two subgroups (affine points): must be y = 0 only.
            for k in e_all.keys() {
                if t_all.contains_key(k) && k.1 != (F2 { a: 0, b: 0 }) {
                    bad_inter += 1;
                }
            }
            // 2. mixed zero-sum triples: P1 + P2 + P3 = O with (E,E,T) and (E,T,T), y != 0.
            let e_set: HashMap<(F2, F2), ()> = e_pts.iter().map(|&q| (q, ())).collect();
            let t_set: HashMap<(F2, F2), ()> = t_pts.iter().map(|&q| (q, ())).collect();
            for &p1 in &e_pts {
                for &p2 in &e_pts {
                    if let Some(s) = add_pt(&c, a, Some(p1), Some(p2)) {
                        if let Some(n) = neg(&c, Some(s)) {
                            if t_set.contains_key(&n) {
                                bad3 += 1;
                            }
                        }
                    }
                }
                for &q in &t_pts {
                    if let Some(s) = add_pt(&c, a, Some(p1), Some(q)) {
                        if let Some(n) = neg(&c, Some(s)) {
                            if t_set.contains_key(&n) {
                                bad3 += 1;
                            }
                            if e_set.contains_key(&n) {
                                bad3 += 1;
                            }
                        }
                    }
                }
            }
            // 3. mixed 4-tuples (E, E, T, T): S_E = P1 + P2, S_T = Q1 + Q2, S_E + S_T = O.
            //    Count those whose E-sum S_E is not O (then S_E = -S_T is in both subgroups, so S_E is 2-torsion).
            let mut s_t: HashMap<Option<(F2, F2)>, u64> = HashMap::new();
            for &q1 in &t_pts {
                for &q2 in &t_pts {
                    *s_t.entry(add_pt(&c, a, Some(q1), Some(q2))).or_insert(0) += 1;
                }
            }
            for &p1 in &e_pts {
                for &p2 in &e_pts {
                    let se = add_pt(&c, a, Some(p1), Some(p2));
                    let target = neg(&c, se);
                    if let Some(&cnt) = s_t.get(&target) {
                        if se.is_some() {
                            nonempty4 += cnt;
                            // a nontrivial solution requires S_E to lie in both subgroups, i.e. to have y = 0
                            if se.map(|(_, y)| y != (F2 { a: 0, b: 0 })).unwrap_or(false) {
                                bad4 += cnt;
                            }
                        }
                    }
                }
            }
        }
    }
    println!(
        "primes {}..{}, {} curves, {} E-points and {} twist points enumerated",
        pmin, pmax, tot_curves, tot_pts_e, tot_pts_t
    );
    println!(
        "points common to E(F_p) and the embedded twist with y != 0: {}",
        bad_inter
    );
    println!(
        "mixed zero-sum triples (E,E,T) and (E,T,T) with y != 0: {}",
        bad3
    );
    println!(
        "(E,E,T,T) zero sums with S_E != O: {} ; of these with S_E having y != 0: {}",
        nonempty4, bad4
    );
}
