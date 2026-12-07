//! `check`: what native/PROTOCOL_CHI18_CENSUS.md lets a replay recompute WITHOUT the definition of S_L.
//!   L1  label arithmetic: s = kappa_p * chi_p(f(t)) * chi_p(val), val = recorded S_L (NOT recomputed)
//!   G*  gates: f monic irreducible septic with f(0) != 0, c = f(t), N1..N3 recounted from f over
//!       F_p, F_p^2, F_p^3, charpoly integral and inside the Weil bounds, #J recomputed and prime,
//!       every `aa` true, kernel bookkeeping, tallies and Wilson intervals against REPORT_CHI18.md.
//! S_L itself (the label's hard part) is NOT implemented: see REPORT.md, section "Spec gap".
use crate::data::{self, Row};
use crate::stats::wilson;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

pub fn pw(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % m;
        }
        b = b * b % m;
        e >>= 1;
    }
    r
}

/// Legendre symbol of an integer (any sign) modulo odd prime p.
pub fn leg(a: i64, p: u64) -> i32 {
    let a = a.rem_euclid(p as i64) as u64;
    if a == 0 {
        return 0;
    }
    if pw(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

pub fn horner_fp(f: &[u64], x: u64, p: u64) -> u64 {
    let mut v = 0u64;
    for &c in f.iter().rev() {
        v = (v * x + c) % p;
    }
    v
}

/// Label code: 0 degenerate (S_L = 0), else kappa * chi(c) * chi(val) with kappa = chi(-1) or +1.
pub fn label(p: u64, c: u64, val: u64, kappa_chi: bool) -> i32 {
    if val == 0 {
        return 0;
    }
    let k = if kappa_chi { leg(-1, p) } else { 1 };
    k * leg(c as i64, p) * leg(val as i64, p)
}

// ---------- F_p[x] mod f: irreducibility of the septic ----------
fn mulmod(a: &[u64], b: &[u64], f: &[u64], p: u64) -> Vec<u64> {
    let d = f.len() - 1; // 7
    let mut prod = vec![0u64; 2 * d - 1];
    for i in 0..d {
        for j in 0..d {
            prod[i + j] = (prod[i + j] + a[i] * b[j]) % p;
        }
    }
    for i in (d..2 * d - 1).rev() {
        let c = prod[i];
        if c != 0 {
            for j in 0..d {
                // x^d = -sum f[j] x^j (f monic)
                prod[i - d + j] = (prod[i - d + j] + p - c * f[j] % p) % p;
            }
            prod[i] = 0;
        }
    }
    prod.truncate(d);
    prod
}

fn powmod_poly(base: &[u64], mut e: u64, f: &[u64], p: u64) -> Vec<u64> {
    let d = f.len() - 1;
    let mut r = vec![0u64; d];
    r[0] = 1;
    let mut b = base.to_vec();
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(&r, &b, f, p);
        }
        b = mulmod(&b, &b, f, p);
        e >>= 1;
    }
    r
}

/// f monic of prime degree 7: irreducible iff no root in F_p and x^(p^7) = x mod f.
pub fn is_irreducible_septic(f: &[u64], p: u64) -> bool {
    if f.len() != 8 || f[7] != 1 {
        return false;
    }
    for x in 0..p {
        if horner_fp(f, x, p) == 0 {
            return false;
        }
    }
    let mut x = vec![0u64; 7];
    x[1] = 1;
    let mut cur = x.clone();
    for _ in 0..7 {
        cur = powmod_poly(&cur, p, f, p);
    }
    cur == x
}

// ---------- point counts of y^2 = f(x) over F_p, F_p^2, F_p^3 (one point at infinity) ----------
fn nonresidue(p: u64) -> u64 {
    (2..p).find(|&a| leg(a as i64, p) == -1).unwrap()
}

fn n1(f: &[u64], p: u64) -> i64 {
    let mut s = 0i64;
    for x in 0..p {
        s += leg(horner_fp(f, x, p) as i64, p) as i64;
    }
    1 + p as i64 + s
}

fn n2(f: &[u64], p: u64) -> i64 {
    let nn = nonresidue(p);
    let mut s = 0i64;
    for a in 0..p {
        for b in 0..p {
            // Horner in F_p[i]/(i^2 - nn): acc = acc * (a + b i) + f[j]
            let (mut u, mut v) = (1u64, 0u64);
            for j in (0..7).rev() {
                let nu = (u * a + nn * (v * b % p)) % p;
                let nv = (u * b + v * a) % p;
                u = (nu + f[j]) % p;
                v = nv;
            }
            // chi_{p^2}(u + v i) = chi_p(Nm), Nm = u^2 - nn v^2
            let nm = (u * u % p + (p - nn) * (v * v % p)) % p;
            s += leg(nm as i64, p) as i64;
        }
    }
    1 + (p * p) as i64 + s
}

/// F_p^3 = F_p[w]/(w^3 + A w + B), (A, B) the lexicographically first with no root in F_p.
pub struct Cubic {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

pub fn find_cubic(p: u64) -> Cubic {
    for a in 0..p {
        for b in 1..p {
            if (0..p).all(|x| (x * x % p * x + a * x + b) % p != 0) {
                return Cubic { p, a, b };
            }
        }
    }
    panic!("no irreducible cubic");
}

impl Cubic {
    #[inline]
    pub fn mul(&self, x: [u64; 3], y: [u64; 3]) -> [u64; 3] {
        let p = self.p;
        let d0 = x[0] * y[0];
        let d1 = x[0] * y[1] + x[1] * y[0];
        let d2 = x[0] * y[2] + x[1] * y[1] + x[2] * y[0];
        let d3 = x[1] * y[2] + x[2] * y[1];
        let d4 = x[2] * y[2];
        let (d0, d1, d2, d3, d4) = (d0 % p, d1 % p, d2 % p, d3 % p, d4 % p);
        let na = (p - self.a) % p;
        let nb = (p - self.b) % p;
        // w^3 = -A w - B ; w^4 = -A w^2 - B w
        [
            (d0 + d3 * nb) % p,
            (d1 + d3 * na + d4 * nb) % p,
            (d2 + d4 * na) % p,
        ]
    }
    /// Norm to F_p = determinant of multiplication by v on the basis 1, w, w^2.
    #[inline]
    pub fn norm(&self, v: [u64; 3]) -> u64 {
        let p = self.p as i64;
        let (a, b, c) = (v[0] as i64, v[1] as i64, v[2] as i64);
        let (qa, qb) = (self.a as i64, self.b as i64);
        let m = [
            [a, b, c],
            [(-c * qb).rem_euclid(p), (a - c * qa).rem_euclid(p), b],
            [(-b * qb).rem_euclid(p), (-c * qb - b * qa).rem_euclid(p), (a - c * qa).rem_euclid(p)],
        ];
        let det = m[0][0] * ((m[1][1] * m[2][2] - m[1][2] * m[2][1]).rem_euclid(p))
            - m[0][1] * ((m[1][0] * m[2][2] - m[1][2] * m[2][0]).rem_euclid(p))
            + m[0][2] * ((m[1][0] * m[2][1] - m[1][1] * m[2][0]).rem_euclid(p));
        det.rem_euclid(p) as u64
    }
}

fn n3(f: &[u64], p: u64) -> i64 {
    let cb = find_cubic(p);
    let mut s = 0i64;
    for a in 0..p {
        for b in 0..p {
            for c in 0..p {
                let x = [a, b, c];
                let mut acc = [1u64, 0, 0];
                for j in (0..7).rev() {
                    acc = cb.mul(acc, x);
                    acc[0] = (acc[0] + f[j]) % p;
                }
                s += leg(cb.norm(acc) as i64, p) as i64;
            }
        }
    }
    1 + (p * p * p) as i64 + s
}

pub fn count_points(f: &[u64], p: u64) -> [i64; 3] {
    [n1(f, p), n2(f, p), n3(f, p)]
}

pub struct Charpoly {
    pub e1: i128,
    pub e2: i128,
    pub e3: i128,
    pub integral: bool,
    pub nj: i128,
    pub weil_ok: bool,
    pub weil_margin: f64,
}

/// Genus-3 Frobenius data from N1..N3: power sums s_k = p^k + 1 - N_k, Newton identities.
pub fn charpoly(n: [i64; 3], p: u64) -> Charpoly {
    let pp = p as i128;
    let s1 = pp + 1 - n[0] as i128;
    let s2 = pp * pp + 1 - n[1] as i128;
    let s3 = pp * pp * pp + 1 - n[2] as i128;
    let t2 = s1 * s1 - s2;
    let t3 = s1 * s1 * s1 - 3 * s1 * s2 + 2 * s3;
    let integral = t2 % 2 == 0 && t3 % 6 == 0;
    let (e1, e2, e3) = (s1, t2 / 2, t3 / 6);
    // P(1) with P(T) = 1 - e1 T + e2 T^2 - e3 T^3 + p e2 T^4 - p^2 e1 T^5 + p^3 T^6
    let nj = 1 - e1 + e2 - e3 + pp * e2 - pp * pp * e1 + pp * pp * pp;
    // real Weil polynomial h(x) = x^3 - e1 x^2 + (e2 - 3p) x - (e3 - 2 p e1); roots must be real in [-2 sqrt p, 2 sqrt p]
    let (a, b, c) = (-(e1 as f64), (e2 - 3 * pp) as f64, -((e3 - 2 * pp * e1) as f64));
    let bound = 2.0 * (p as f64).sqrt();
    let pq = b - a * a / 3.0;
    let qq = 2.0 * a * a * a / 27.0 - a * b / 3.0 + c;
    let (weil_ok, margin) = if pq >= 0.0 {
        (false, -1.0)
    } else {
        let m = 2.0 * (-pq / 3.0).sqrt();
        let arg = (3.0 * qq / (2.0 * pq)) * (-3.0 / pq).sqrt();
        if arg.abs() > 1.0 + 1e-9 {
            (false, -1.0)
        } else {
            let th = arg.clamp(-1.0, 1.0).acos() / 3.0;
            let mut mx = 0.0f64;
            for k in 0..3 {
                let y = m * (th - 2.0 * std::f64::consts::PI * (k as f64) / 3.0).cos();
                let x = y - a / 3.0;
                mx = mx.max(x.abs());
            }
            (mx <= bound + 1e-9, bound - mx)
        }
    };
    Charpoly { e1, e2, e3, integral, nj, weil_ok, weil_margin: margin }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

// ---------- self-tests of the arithmetic that the gates rely on ----------
fn self_tests() {
    // SplitMix64 reference vector (state 0): 0xE220A8397B1DCDAF, 0x6E789E6AA1B965F4, 0x06C45D188009454F
    let mut g = crate::stats::Sm64(0);
    let want = [0xE220A8397B1DCDAFu64, 0x6E789E6AA1B965F4, 0x06C45D188009454F];
    for w in want {
        assert_eq!(g.next(), w, "SplitMix64 reference vector");
    }
    // F_p^3: norm is multiplicative, norm of a constant c is c^3, chi_q(v) = v^((q-1)/2) = chi_p(Nm v)
    for &p in &[7u64, 11, 13] {
        let cb = find_cubic(p);
        let q = p * p * p;
        let mut rng = crate::stats::Sm64(99 + p);
        for _ in 0..200 {
            let x = [rng.next() % p, rng.next() % p, rng.next() % p];
            let y = [rng.next() % p, rng.next() % p, rng.next() % p];
            let xy = cb.mul(x, y);
            assert_eq!(cb.norm(xy), cb.norm(x) * cb.norm(y) % p, "norm multiplicative p={}", p);
            // v^((q-1)/2) by square and multiply in the field
            let mut e = (q - 1) / 2;
            let mut r = [1u64, 0, 0];
            let mut bse = x;
            while e > 0 {
                if e & 1 == 1 {
                    r = cb.mul(r, bse);
                }
                bse = cb.mul(bse, bse);
                e >>= 1;
            }
            let is_zero = x == [0, 0, 0];
            let want = if is_zero { 0 } else { leg(cb.norm(x) as i64, p) as i64 };
            let got = if r == [1, 0, 0] { 1 } else if r == [0, 0, 0] { 0 } else if r == [p - 1, 0, 0] { -1 } else { 99 };
            assert_eq!(got, want, "chi_q equals chi_p(Nm) p={}", p);
        }
        for c in 0..p {
            assert_eq!(cb.norm([c, 0, 0]), c * c % p * c % p, "norm of constant p={}", p);
        }
    }
    // Legendre against brute-force squares
    for &p in &[53u64, 97] {
        let mut sq = vec![false; p as usize];
        for x in 1..p {
            sq[(x * x % p) as usize] = true;
        }
        for a in 1..p {
            assert_eq!(leg(a as i64, p), if sq[a as usize] { 1 } else { -1 });
        }
    }
    // point counting on a curve with known answer: y^2 = x^7 + 1 is not what we count (reducible);
    // instead cross-check N1 and N2 of a tiny case by direct enumeration over F_p^2 with explicit squares.
    let p = 11u64;
    let f = [3u64, 1, 4, 1, 5, 9, 2, 1];
    let nn = nonresidue(p);
    let mut sqset = std::collections::HashSet::new();
    for a in 0..p {
        for b in 0..p {
            let (u, v) = (a, b);
            sqset.insert(((u * u + nn * v % p * v) % p, 2 * u * v % p));
        }
    }
    let mut cnt = 1i64; // infinity
    for a in 0..p {
        for b in 0..p {
            let (mut u, mut v) = (1u64, 0u64);
            for j in (0..7).rev() {
                let nu = (u * a + nn * (v * b % p)) % p;
                let nv = (u * b + v * a) % p;
                u = (nu + f[j]) % p;
                v = nv;
            }
            if (u, v) == (0, 0) {
                cnt += 1;
            } else if sqset.contains(&(u, v)) {
                cnt += 2;
            }
        }
    }
    assert_eq!(cnt, n2(&f, p), "N2 by explicit square set equals N2 by norm");
}

struct Res {
    n: [i64; 3],
}

pub fn run(study: &str, _out: &str) {
    self_tests();
    println!("self-tests: SplitMix64 vector, norm multiplicative / constants / chi_q, Legendre, N2 explicit-square cross-check: all pass");

    let main = data::load(&format!("{}/data/census_main.jsonl", study));
    let aa = data::load(&format!("{}/data/census_aa.jsonl", study));
    println!("rows: main {} A/A {}", main.len(), aa.len());

    for (name, rows) in [("main", &main), ("aa", &aa)] {
        gates_for(name, rows);
    }

    // negative controls: the comparators must be able to fail
    let mut nc_label = 0usize;
    let mut nc_total = 0usize;
    for r in &main {
        for k in &r.k {
            nc_total += 1;
            let bad = if k.val == 0 { 1 } else { (k.val + 1) % r.p };
            if label(r.p, r.c, bad, true) != k.label {
                nc_label += 1;
            }
        }
    }
    println!("negative control NC-label (val -> val+1 mod p): label mismatches {} of {} kernels (must be >> 0)", nc_label, nc_total);
    let mut nc_f = 0usize;
    let mut nc_n = 0usize;
    for r in main.iter().filter(|r| r.curve <= 3) {
        let mut f2 = r.f.clone();
        f2[0] = (f2[0] + 1) % r.p;
        nc_n += 1;
        if count_points(&f2, r.p) != r.n {
            nc_f += 1;
        }
    }
    println!("negative control NC-count (f[0] -> f[0]+1): N differs from recorded on {} of {} perturbed rows (must be ~all)", nc_f, nc_n);
}

fn gates_for(name: &str, rows: &[Row]) {
    let primes: Vec<u64> = {
        let mut v: Vec<u64> = rows.iter().map(|r| r.p).collect();
        v.sort();
        v.dedup();
        v
    };
    println!("\n=== panel {} ===", name);
    println!("primes present: {:?}", primes);

    // structural gates
    let mut bad_struct = 0;
    let mut bad_irred = 0;
    let mut bad_c = 0;
    let mut bad_label = 0;
    let mut bad_aa = 0;
    let mut bad_order = 0;
    let mut bad_t_range = 0;
    for r in rows {
        if r.f.len() != 8 || r.f[7] != 1 || r.f[0] == 0 || r.f.iter().any(|&c| c >= r.p) {
            bad_struct += 1;
        }
        if !is_irreducible_septic(&r.f, r.p) {
            bad_irred += 1;
        }
        if r.t >= r.p {
            bad_t_range += 1;
        }
        if horner_fp(&r.f, r.t, r.p) != r.c {
            bad_c += 1;
        }
        if r.k[0].l != 0 || r.k[1].l != 1 {
            bad_order += 1;
        }
        for k in &r.k {
            if !k.aa {
                bad_aa += 1;
            }
            if k.val >= r.p || label(r.p, r.c, k.val, true) != k.label {
                bad_label += 1;
            }
        }
    }
    println!("L1/G structural: rows not (monic, f(0)!=0, coeffs<p, deg 7): {}", bad_struct);
    println!("G irreducible septic (no F_p root and x^(p^7)=x mod f): failures {}", bad_irred);
    println!("G t in [0,p): failures {}", bad_t_range);
    println!("G recorded c == f(t) mod p: failures {}", bad_c);
    println!("G kernel bookkeeping (L = 0 then 1): failures {}", bad_order);
    println!("G every aa true: failures {}", bad_aa);
    println!("L1 label = chi(-1)*chi(c)*chi(val) (recorded val; val=0 degenerate) equals recorded label: mismatches {} of {} kernels", bad_label, 2 * rows.len());

    // duplicates
    let mut keys: Vec<(u64, Vec<u64>)> = rows.iter().map(|r| (r.p, r.f.clone())).collect();
    keys.sort();
    let dup = keys.windows(2).filter(|w| w[0] == w[1]).count();
    println!("G duplicate (p, f): {}", dup);

    // point counts and charpoly, threaded
    let idx = AtomicUsize::new(0);
    let res: Mutex<Vec<(usize, Res)>> = Mutex::new(Vec::new());
    let t0 = std::time::Instant::now();
    std::thread::scope(|sc| {
        for _ in 0..4 {
            sc.spawn(|| loop {
                let i = idx.fetch_add(1, Ordering::SeqCst);
                if i >= rows.len() {
                    break;
                }
                let n = count_points(&rows[i].f, rows[i].p);
                res.lock().unwrap().push((i, Res { n }));
            });
        }
    });
    let mut res = res.into_inner().unwrap();
    res.sort_by_key(|x| x.0);
    let mut bad_n = 0;
    let mut bad_nj = 0;
    let mut bad_prime = 0;
    let mut bad_integral = 0;
    let mut bad_weil = 0;
    let mut min_margin = f64::MAX;
    for (i, rs) in &res {
        let r = &rows[*i];
        if rs.n != r.n {
            bad_n += 1;
        }
        let cp = charpoly(rs.n, r.p);
        if !cp.integral {
            bad_integral += 1;
        }
        if !cp.weil_ok {
            bad_weil += 1;
        } else {
            min_margin = min_margin.min(cp.weil_margin);
        }
        if cp.nj != r.nj as i128 {
            bad_nj += 1;
        }
        if !is_prime(r.nj) {
            bad_prime += 1;
        }
    }
    println!("G N1,N2,N3 recounted from f (own counter over F_p, F_p^2, F_p^3): rows with any difference {} of {} ({:.1}s)", bad_n, rows.len(), t0.elapsed().as_secs_f64());
    println!("G charpoly integral: failures {}", bad_integral);
    println!("G inside Weil bounds (3 real roots in [-2 sqrt p, 2 sqrt p], f64, tol 1e-9): failures {}; smallest margin {:.4}", bad_weil, min_margin);
    println!("G #J from recounted N equals recorded nJ: failures {}", bad_nj);
    println!("G recorded nJ prime: failures {}", bad_prime);

    // tallies
    println!("\n-- tallies for panel {} (kappa = chi_p(-1)), recomputed labels --", name);
    println!("{:>4} {:>6} {:>5} {:>6} {:>5} {:>7} {:>10} {:>9} {:>9}", "p", "curves", "jac", "twist", "deg", "atleast", "atleast_k1", "agree", "both_nd");
    let (mut tj, mut tt, mut td, mut ta, mut ta1, mut tag, mut tb) = (0, 0, 0, 0, 0, 0, 0);
    let mut tj1 = 0;
    let mut pooled_curves = 0;
    for &p in &primes {
        let (mut j, mut t, mut d, mut a, mut a1, mut ag, mut bo, mut n) = (0, 0, 0, 0, 0, 0, 0, 0);
        for r in rows.iter().filter(|r| r.p == p) {
            n += 1;
            let l: Vec<i32> = r.k.iter().map(|k| label(r.p, r.c, k.val, true)).collect();
            let l1: Vec<i32> = r.k.iter().map(|k| label(r.p, r.c, k.val, false)).collect();
            for &x in &l {
                match x {
                    1 => j += 1,
                    -1 => t += 1,
                    _ => d += 1,
                }
            }
            for &x in &l1 {
                if x == 1 {
                    tj1 += 1;
                }
            }
            if l.contains(&1) {
                a += 1;
            }
            if l1.contains(&1) {
                a1 += 1;
            }
            if l[0] != 0 && l[1] != 0 {
                bo += 1;
                if l[0] == l[1] {
                    ag += 1;
                }
            }
        }
        println!("{:>4} {:>6} {:>5} {:>6} {:>5} {:>7} {:>10} {:>9} {:>9}", p, n, j, t, d, a, a1, ag, bo);
        tj += j;
        tt += t;
        td += d;
        ta += a;
        ta1 += a1;
        tag += ag;
        tb += bo;
        pooled_curves += n;
    }
    println!("{:>4} {:>6} {:>5} {:>6} {:>5} {:>7} {:>10} {:>9} {:>9}", "all", pooled_curves, tj, tt, td, ta, ta1, tag, tb);
    let w = |k: usize, n: usize| {
        let (p, l, h) = wilson(k as f64, n as f64);
        format!("{}/{} = {:.4} [{:.3}, {:.3}]", k, n, p, l, h)
    };
    println!("r (jac / non-degenerate)         {}", w(tj, tj + tt));
    println!("at least one usable (chi(-1))    {}", w(ta, pooled_curves));
    println!("at least one usable (kappa=+1)   {}", w(ta1, pooled_curves));
    println!("agreement (both non-degenerate)  {}", w(tag, tb));
    println!("degenerate kernels               {} of {}", td, 2 * pooled_curves);
    let _ = tj1;

    if name == "main" {
        // REPORT_CHI18.md per-prime table, typed from the report: p, jac, twist, degenerate, at-least-one
        let rep: [(u64, usize, usize, usize, usize); 10] = [
            (53, 101, 94, 5, 75), (59, 108, 89, 3, 82), (61, 100, 97, 3, 74), (67, 105, 93, 2, 80), (71, 79, 118, 3, 63),
            (73, 85, 112, 3, 67), (79, 96, 102, 2, 72), (83, 101, 98, 1, 75), (89, 104, 93, 3, 74), (97, 98, 100, 2, 74),
        ];
        let mut diff = 0;
        for (p, j, t, d, a) in rep {
            let (mut jj, mut tt2, mut dd, mut aa2) = (0, 0, 0, 0);
            for r in rows.iter().filter(|r| r.p == p) {
                let l: Vec<i32> = r.k.iter().map(|k| label(r.p, r.c, k.val, true)).collect();
                for &x in &l {
                    match x {
                        1 => jj += 1,
                        -1 => tt2 += 1,
                        _ => dd += 1,
                    }
                }
                if l.contains(&1) {
                    aa2 += 1;
                }
            }
            if (jj, tt2, dd, aa2) != (j, t, d, a) {
                diff += 1;
                println!("REPORT_CHI18 per-prime row differs at p={}: mine {:?} report {:?}", p, (jj, tt2, dd, aa2), (j, t, d, a));
            }
        }
        println!("REPORT_CHI18.md per-prime table (jac, twist, degenerate, at-least-one) vs recomputed: {} of 10 primes differ", diff);
        let pooled = (tj, tt, td, ta, ta1, tag, tb) == (977, 996, 27, 736, 740, 493, 973);
        println!("REPORT_CHI18.md pooled (977 jac, 996 twist, 27 degenerate, 736 at-least-one, 740 under kappa=+1, 493/973 agree) equal to recomputed: {}", pooled);
    }
}
