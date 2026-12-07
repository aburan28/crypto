// Red-team sampler: random degree-8 genus-3 hyperelliptic y^2 = f(x) over F_p (any leading coeff a != 0, squarefree).
// Frobenius cycle type from distinct-degree factorisation; #J from point counts over F_p, F_p^2, F_p^3
// (only for the two cycle types (7,1) and (5,3), the only ones with J(F_p)[2] = 0, hence the only ones with odd #J).
// Tally: among curves with #J prime, the fraction of type (5,3), i.e. WITHOUT a rational Weierstrass point.
use std::env;
fn pw(mut b: u64, mut e: u64, p: u64) -> u64 { let mut r = 1u64; b %= p; while e > 0 { if e & 1 == 1 { r = r * b % p; } b = b * b % p; e >>= 1; } r }
fn leg(a: u64, p: u64) -> i64 { let a = a % p; if a == 0 { 0 } else if pw(a, (p - 1) / 2, p) == 1 { 1 } else { -1 } }
struct Rng(u64);
impl Rng { fn next(&mut self) -> u64 { self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15); let mut z = self.0; z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB); z ^ (z >> 31) } fn below(&mut self, n: u64) -> u64 { self.next() % n } }
// polynomial helpers over F_p, coefficients low->high, trimmed
fn trim(a: &mut Vec<u64>) { while a.len() > 1 && *a.last().unwrap() == 0 { a.pop(); } if a.is_empty() { a.push(0); } }
fn pmulmod(a: &[u64], b: &[u64], f: &[u64], p: u64) -> Vec<u64> { // f monic
    let n = f.len() - 1; let mut c = vec![0u64; a.len() + b.len() - 1];
    for i in 0..a.len() { for j in 0..b.len() { c[i + j] = (c[i + j] + a[i] * b[j]) % p; } }
    for d in (n..c.len()).rev() { let t = c[d]; if t != 0 { for k in 0..=n { c[d - n + k] = (c[d - n + k] + (p - t) * f[k]) % p; } } }
    c.truncate(n); while c.len() < n { c.push(0); } c
}
fn ppowmod(g: &[u64], mut e: u64, f: &[u64], p: u64) -> Vec<u64> {
    let n = f.len() - 1; let mut r = vec![0u64; n]; r[0] = 1; let mut b = g.to_vec(); while b.len() < n { b.push(0); }
    while e > 0 { if e & 1 == 1 { r = pmulmod(&r, &b, f, p); } b = pmulmod(&b, &b, f, p); e >>= 1; } r
}
fn prem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> { let mut r = a.to_vec(); trim(&mut r); let mut bb = b.to_vec(); trim(&mut bb);
    let inv = pw(*bb.last().unwrap(), p - 2, p);
    while r.len() >= bb.len() && !(r.len() == 1 && r[0] == 0) { let c = *r.last().unwrap() * inv % p; let sh = r.len() - bb.len();
        for i in 0..bb.len() { r[sh + i] = (r[sh + i] + (p - c) * bb[i]) % p; } trim(&mut r); if r.len() < bb.len() { break; } if r.len()==bb.len() && r.len()==1 && r[0]==0 {break;} }
    r }
fn pgcd_deg(a: &[u64], b: &[u64], p: u64) -> usize { let mut x = a.to_vec(); let mut y = b.to_vec(); trim(&mut x); trim(&mut y);
    while !(y.len() == 1 && y[0] == 0) { let r = prem(&x, &y, p); x = y; y = r; trim(&mut y); } x.len() - 1 }
fn deriv(f: &[u64], p: u64) -> Vec<u64> { let mut d: Vec<u64> = (1..f.len()).map(|i| f[i] * i as u64 % p).collect(); trim(&mut d); d }
// cycle type via DDF: d_k = deg gcd(f, x^{p^k} - x), k=1..8
fn cycle_type(f: &[u64], p: u64) -> Vec<usize> {
    let a = f[8]; let inv = pw(a, p - 2, p); let fm: Vec<u64> = f.iter().map(|c| c * inv % p).collect();
    let mut g = vec![0u64; 8]; g[1] = 1; let mut dk = vec![0usize; 9]; // dk[k]
    for k in 1..=8 { g = ppowmod(&g, p, &fm, p); let mut h = g.clone(); h[1] = (h[1] + p - 1) % p; trim(&mut h);
        dk[k] = if h.len() == 1 && h[0] == 0 { 8 } else { pgcd_deg(&fm, &h, p) }; }
    // number of irreducible factors of degree exactly d: n_d = (sum_{e|d} mu(d/e) dk[e]) / d
    let mu = |n: usize| -> i64 { match n { 1 => 1, 2 => -1, 3 => -1, 4 => 0, 5 => -1, 6 => 1, 7 => -1, 8 => 0, _ => 0 } };
    let mut out = Vec::new();
    for d in 1..=8usize { let mut s = 0i64; for e in 1..=d { if d % e == 0 { s += mu(d / e) * dk[e] as i64; } } let nd = s / d as i64; for _ in 0..nd { out.push(d); } }
    out.sort_by(|x, y| y.cmp(x)); out
}
// point counts
fn horner1(f: &[u64], x: u64, p: u64) -> u64 { let mut v = 0u64; for c in f.iter().rev() { v = (v * x + c) % p; } v }
fn count_k1(f: &[u64], p: u64) -> i64 { let mut s = 0i64; for x in 0..p { s += 1 + leg(horner1(f, x, p), p); } s + 1 + leg(f[8], p) }
fn count_k2(f: &[u64], p: u64) -> i64 {
    let mut n = 2u64; while leg(n, p) != -1 { n += 1; }
    let mut s = 0i64;
    for a in 0..p { for b in 0..p { let (mut v0, mut v1) = (0u64, 0u64);
        for c in f.iter().rev() { let t0 = (v0 * a + n * (v1 * b % p)) % p; let t1 = (v0 * b + v1 * a) % p; v0 = (t0 + c) % p; v1 = t1; }
        let nm = (v0 * v0 + (p - n) * (v1 * v1 % p)) % p; s += 1 + leg(nm, p); } }
    s + 2 // a in F_p is a square in F_{p^2}: two points at infinity
}
fn find_cubic(p: u64) -> [u64; 3] { for c0 in 1..p { for c1 in 0..p { for c2 in 0..p {
    let mut root = false; for x in 0..p { let v = (x*x%p*x + (p-c2)*(x*x%p) + (p-c1)*x + (p-c0)) % p; if v == 0 { root = true; break; } } if !root { return [c0,c1,c2]; } } } } panic!() }
fn count_k3(f: &[u64], p: u64) -> i64 {
    let cub = find_cubic(p);
    let mul = |x: [u64;3], y: [u64;3]| -> [u64;3] { let mut c = [0u64;5]; for i in 0..3 { for j in 0..3 { c[i+j] = (c[i+j] + x[i]*y[j]) % p; } }
        for d in (3..5).rev() { let t = c[d]; c[d] = 0; for i in 0..3 { c[d-3+i] = (c[d-3+i] + t*cub[i]) % p; } } [c[0],c[1],c[2]] };
    let det3 = |m: [[u64;3];3]| -> u64 { let p_ = p as i128; let g = |i:usize,j:usize| m[i][j] as i128;
        let d = g(0,0)*(g(1,1)*g(2,2)-g(1,2)*g(2,1)) - g(0,1)*(g(1,0)*g(2,2)-g(1,2)*g(2,0)) + g(0,2)*(g(1,0)*g(2,1)-g(1,1)*g(2,0));
        (((d % p_) + p_) % p_) as u64 };
    let mut s = 0i64;
    for a in 0..p { for b in 0..p { for c in 0..p { let x = [a,b,c]; let mut v = [0u64;3];
        for co in f.iter().rev() { v = mul(v, x); v[0] = (v[0] + co) % p; }
        if v == [0,0,0] { s += 1; continue; }
        let m0 = v; let m1 = mul(v,[0,1,0]); let m2 = mul(v,[0,0,1]);
        let nm = det3([[m0[0],m1[0],m2[0]],[m0[1],m1[1],m2[1]],[m0[2],m1[2],m2[2]]]); s += 1 + leg(nm, p); } } }
    s + 1 + leg(f[8], p)
}
fn order_j(p: i128, n: [i128;3]) -> Option<i128> {
    let s1 = p+1-n[0]; let s2 = p*p+1-n[1]; let s3 = p*p*p+1-n[2];
    let e2n = s1*s1 - s2; let e3n = s1*s1*s1 - 3*s1*s2 + 2*s3; if e2n % 2 != 0 || e3n % 6 != 0 { return None; }
    let (e1,e2,e3) = (s1, e2n/2, e3n/6); Some(1 - e1 + e2 - e3 + p*e2 - p*p*e1 + p*p*p) }
fn is_prime(n: i128) -> bool { if n < 2 { return false; } let n = n as u128; for q in [2u128,3,5,7,11,13,17,19,23,29,31,37] { if n % q == 0 { return n == q; } }
    let (mut d, mut s) = (n-1, 0); while d % 2 == 0 { d /= 2; s += 1; }
    'o: for a in [2u128,3,5,7,11,13,17,19,23,29,31,37] { let mut x = 1u128; let mut b = a % n; let mut e = d; while e > 0 { if e & 1 == 1 { x = x*b % n; } b = b*b % n; e >>= 1; }
        if x == 1 || x == n-1 { continue; } for _ in 0..s-1 { x = x*x % n; if x == n-1 { continue 'o; } } return false; } true }
fn main() {
    let args: Vec<String> = env::args().collect();
    let p: u64 = args[1].parse().unwrap(); let target: usize = args[2].parse().unwrap(); let seed: u64 = args[3].parse().unwrap(); let threads: usize = args[4].parse().unwrap();
    let results = std::sync::Mutex::new((0usize, 0usize, 0usize, std::collections::BTreeMap::<Vec<usize>, usize>::new())); // prime71, prime53, sampled_total
    std::thread::scope(|sc| { for t in 0..threads { let results = &results; sc.spawn(move || {
        let mut rng = Rng(seed + 1000 * t as u64 + 17);
        loop {
            { let r = results.lock().unwrap(); if r.0 + r.1 >= target { break; } }
            let mut f: Vec<u64> = (0..8).map(|_| rng.below(p)).collect(); f.push(1 + rng.below(p - 1));
            let d = deriv(&f, p); if pgcd_deg(&f, &d, p) != 0 { continue; } // not squarefree
            let ct = cycle_type(&f, p);
            { let mut r = results.lock().unwrap(); r.2 += 1; *r.3.entry(ct.clone()).or_insert(0) += 1; }
            if !(ct == vec![7,1] || ct == vec![5,3]) { continue; }
            let n = [count_k1(&f, p) as i128, count_k2(&f, p) as i128, count_k3(&f, p) as i128];
            let oj = match order_j(p as i128, n) { Some(x) => x, None => panic!("non-integral charpoly f={:?}", f) };
            assert!(oj % 2 == 1, "type {:?} but #J even: f={:?}", ct, f);
            if is_prime(oj) { let mut r = results.lock().unwrap(); if ct == vec![7,1] { r.0 += 1; } else { r.1 += 1; } }
        } }); } });
    let r = results.lock().unwrap();
    println!("p={p}: sampled squarefree deg-8 curves {}; prime-#J curves: type (7,1) = {}, type (5,3) = {}", r.2, r.0, r.1);
    let tot = (r.0 + r.1) as f64; let k = r.1 as f64; let ph = k / tot; let z = 1.96f64;
    let den = 1.0 + z*z/tot; let c = (ph + z*z/(2.0*tot))/den; let h = z*((ph*(1.0-ph)/tot + z*z/(4.0*tot*tot)).sqrt())/den;
    println!("fraction of prime-#J curves of type (5,3) (no rational Weierstrass point): {:.4} Wilson95 [{:.3}, {:.3}]; S_8 heuristic 2688/(2688+5760) = {:.4}", ph, c-h, c+h, 2688.0/8448.0);
    println!("cycle-type counts among all sampled squarefree curves (all types, sanity vs S_8 class sizes):");
    for (k, v) in r.3.iter() { println!("  {:?}: {} ({:.4})", k, v, *v as f64 / r.2 as f64); }
}
