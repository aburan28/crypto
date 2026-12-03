// Lead #11 LEAD-STR-small-cm-disc-nonunit-endo: exhaustive toy enumeration of the
// multiplicative order of a norm-n endomorphism's eigenvalue on a prime-order subgroup.
// Protocol: PROTOCOL.md (frozen, frozen.sha256). Build: rustc -O enum_orders.rs
// Usage: ./enum_orders <out_dir>   (writes summary.json, smallorder.tsv, curvecheck.tsv, bounds.tsv)
use std::fs::File;
use std::io::Write;

const MASTER_SEED: u64 = 0x5CA1AB1E20261202;
const PMAX: u64 = 1 << 20;

struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, m: u64) -> u64 { self.next() % m }
}

fn md(a: i128, m: u64) -> u64 { let m = m as i128; (((a % m) + m) % m) as u64 }
fn mulm(a: u64, b: u64, m: u64) -> u64 { ((a as u128 * b as u128) % m as u128) as u64 }
fn powm(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1 % m; a %= m;
    while e > 0 { if e & 1 == 1 { r = mulm(r, a, m); } a = mulm(a, a, m); e >>= 1; }
    r
}
fn inv(a: u64, m: u64) -> u64 { powm(a, m - 2, m) } // m prime
fn is_qr(a: u64, p: u64) -> bool { a % p == 0 || powm(a, (p - 1) / 2, p) == 1 }
fn sqrtm(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 { return Some(0); }
    if !is_qr(a, p) { return None; }
    if p % 4 == 3 { return Some(powm(a, (p + 1) / 4, p)); }
    let (mut q, mut s) = (p - 1, 0);
    while q % 2 == 0 { q /= 2; s += 1; }
    let mut z = 2; while is_qr(z, p) { z += 1; }
    let (mut m, mut c, mut t, mut r) = (s, powm(z, q, p), powm(a, q, p), powm(a, (q + 1) / 2, p));
    while t != 1 {
        let mut i = 0; let mut tt = t; while tt != 1 { tt = mulm(tt, tt, p); i += 1; }
        let b = powm(c, 1 << (m - i - 1), p);
        m = i; c = mulm(b, b, p); t = mulm(t, c, p); r = mulm(r, b, p);
    }
    Some(r)
}

fn factor(mut n: u64, spf: &[u32]) -> Vec<u64> {
    let mut f = vec![];
    while n > 1 { let q = spf[n as usize] as u64; if f.last() != Some(&q) { f.push(q); } n /= q; }
    f
}
fn order(x: u64, r: u64, spf: &[u32]) -> u64 {
    let mut k = r - 1;
    for q in factor(r - 1, spf) { while k % q == 0 && powm(x, k / q, r) == 1 { k /= q; } }
    k
}
fn gcd(a: u64, b: u64) -> u64 { if b == 0 { a } else { gcd(b, a % b) } }

// exact N(alpha^k - 1) for alpha = (a + b sqrt D)/2, via (A + B sqrt D)/2 recursion in i128
fn norm_alpha_k_minus_1(a: i64, b: i64, d: i64, k: u64) -> Option<i128> {
    let (a, b, d) = (a as i128, b as i128, d as i128);
    let (mut x, mut y) = (2i128, 0i128); // 1 = (2 + 0 sqrtD)/2
    for _ in 0..k {
        let nx = (x.checked_mul(a)?.checked_add(d.checked_mul(y)?.checked_mul(b)?)?) / 2;
        let ny = (x.checked_mul(b)?.checked_add(y.checked_mul(a)?)?) / 2;
        x = nx; y = ny;
    }
    let xa = x - 2;
    Some((xa.checked_mul(xa)?.checked_sub(d.checked_mul(y)?.checked_mul(y)?)?) / 4)
}

fn elements_of_norm(d: i64, n: i64) -> Vec<(i64, i64)> {
    let mut v = vec![];
    for b in -6i64..=6 { for a in -12i64..=12 {
        if a * a - d * b * b == 4 * n && (a - d * b).rem_euclid(2) == 0 && (d.rem_euclid(4) != 0 || a % 2 == 0) { v.push((a, b)); }
    } }
    v
}

// ---------- curve arithmetic (affine, short Weierstrass) ----------
#[derive(Clone, Copy, PartialEq)]
enum Pt { O, A(u64, u64) }
fn add(p1: Pt, p2: Pt, a: u64, p: u64) -> Pt {
    match (p1, p2) {
        (Pt::O, q) | (q, Pt::O) => q,
        (Pt::A(x1, y1), Pt::A(x2, y2)) => {
            let l = if x1 == x2 {
                if (y1 + y2) % p == 0 { return Pt::O; }
                mulm((3 * mulm(x1, x1, p) + a) % p, inv(2 * y1 % p, p), p)
            } else { mulm((y2 + p - y1) % p, inv((x2 + p - x1) % p, p), p) };
            let x3 = (mulm(l, l, p) + 2 * p - x1 - x2) % p;
            let y3 = (mulm(l, (x1 + p - x3) % p, p) + p - y1) % p;
            Pt::A(x3, y3)
        }
    }
}
fn smul(mut k: u64, mut q: Pt, a: u64, p: u64) -> Pt {
    let mut r = Pt::O;
    while k > 0 { if k & 1 == 1 { r = add(r, q, a, p); } q = add(q, q, a, p); k >>= 1; }
    r
}
fn rand_point(a: u64, b: u64, p: u64, rng: &mut SplitMix) -> Pt {
    loop {
        let x = rng.below(p);
        let rhs = (mulm(mulm(x, x, p), x, p) + mulm(a, x, p) + b) % p;
        if let Some(y) = sqrtm(rhs, p) { return Pt::A(x, y); }
    }
}
fn has_order_dividing(a: u64, b: u64, p: u64, n: u64, rng: &mut SplitMix) -> bool {
    (0..4).all(|_| smul(n, rand_point(a, b, p, rng), a, p) == Pt::O)
}

struct Inst { d: i64, n: i64, p: u64, t: i64, v: i64, r: u64, a: i64, b: i64, lam: u64, k: u64, both: bool }

fn main() {
    let out = std::env::args().nth(1).unwrap_or(".".into());
    let lim = (2 * PMAX + 4096) as usize;
    let mut spf = vec![0u32; lim];
    for i in 2..lim { if spf[i] == 0 { let mut j = i; while j < lim { if spf[j] == 0 { spf[j] = i as u32; } j += i; } } }
    let is_prime = |x: u64| x >= 2 && spf[x as usize] as u64 == x;

    // (D, n, label, w) ; n = 1 rows are positive controls (units), D=-19 n=5 is an extra
    let cases: Vec<(i64, i64, i64)> = vec![(-3, 1, 6), (-4, 1, 4), (-3, 3, 6), (-4, 2, 4), (-7, 2, 2), (-8, 2, 2), (-8, 3, 2), (-11, 3, 2), (-19, 5, 2)];
    let mut null_rng = SplitMix(MASTER_SEED ^ 0x01);
    let mut sample_rng = SplitMix(MASTER_SEED ^ 0x02);
    let mut pt_rng = SplitMix(MASTER_SEED ^ 0x03);

    let mut summary = String::from("{\n \"master_seed\": \"0x5CA1AB1E20261202\",\n \"pmax\": 1048576,\n \"cases\": [\n");
    let mut small = File::create(format!("{}/smallorder.tsv", out)).unwrap();
    writeln!(small, "D\tn\tp\tt\tv\tr\ta\tb\tlambda\tk\tk_mod_aut\tN(alpha^k-1)\tr_divides\tlog2r\tlog2bound").unwrap();
    let mut cc = File::create(format!("{}/curvecheck.tsv", out)).unwrap();
    writeln!(cc, "D\tn\tp\tt\tr\tkernel_x0\tc\tmatched_a\tmatched_b\tlambda\tok").unwrap();
    for (ci, &(d, n, w)) in cases.iter().enumerate() {
        let elts = elements_of_norm(d, n);
        let mut insts: Vec<Inst> = vec![];
        let mut p = 5u64;
        while p < PMAX {
            if is_prime(p) && (d.unsigned_abs() as u64) % p != 0 {
                let ad = -d;
                let mut v = 1i64;
                while ad * v * v <= 4 * p as i64 {
                    let t2 = 4 * p as i64 - ad * v * v;
                    let t0 = (t2 as f64).sqrt() as i64;
                    for tt in [t0 - 1, t0, t0 + 1] { if tt > 0 && tt * tt == t2 {
                        for t in [tt, -tt] {
                            let nn = (p as i64 + 1 - t) as u64;
                            for r in factor(nn, &spf) {
                                if r < 5 || r == p { continue; }
                                let rv = md(v as i128, r);
                                let lams: Vec<(u64, bool, (i64, i64))> = if rv != 0 {
                                    let s = mulm(md(2 - t as i128, r), inv(rv, r), r);
                                    assert_eq!(mulm(s, s, r), md(d as i128, r), "s^2 != D");
                                    elts.iter().map(|&(a, b)| (mulm((md(a as i128, r) + mulm(md(b as i128, r), s, r)) % r, inv(2, r), r), false, (a, b))).collect()
                                } else {
                                    // pi = t/2 mod r; full E[r] rational only if r^2 | N; take both roots of sqrt D
                                    match sqrtm(md(d as i128, r), r) { None => vec![], Some(s) => {
                                        let mut o = vec![];
                                        for s2 in [s, (r - s) % r] { for &(a, b) in &elts {
                                            o.push((mulm((md(a as i128, r) + mulm(md(b as i128, r), s2, r)) % r, inv(2, r), r), true, (a, b)));
                                        } }
                                        o
                                    } }
                                };
                                for (lam, both, (a, b)) in lams {
                                    if lam == 0 { continue; }
                                    let k = order(lam, r, &spf);
                                    insts.push(Inst { d, n, p, t, v, r, a, b, lam, k, both });
                                }
                            }
                        }
                    } }
                    v += 1;
                }
            }
            p += 2;
        }
        // statistics
        let total = insts.len();
        let mut viol = 0usize; let mut aut_order = 0usize; let mut aut_order_big_r = 0usize;
        let mut small_k_beyond = 0usize; let mut small_k_beyond_r1000 = 0usize;
        let mut exact_checked = 0usize; let mut exact_fail = 0usize;
        let mut max_slack = f64::NEG_INFINITY; // log2 r - log2 bound (must be <= 0)
        let mut null_below = 0usize; let mut cm_below = 0usize; let mut null_expect = 0f64;
        let mut null_small64 = 0usize; let mut cm_small64 = 0usize;
        let mut both_cnt = 0usize;
        let mut min_k_by_bits: Vec<u64> = vec![u64::MAX; 22];
        let mut wprime_unit_ok = true;
        for it in &insts {
            if it.both { both_cnt += 1; }
            let lr = (it.r as f64).log2();
            let lb = 2.0 * ((n as f64).powf(it.k as f64 / 2.0) + 1.0).log2();
            if n > 1 { if lr - lb > max_slack { max_slack = lr - lb; } if lr > lb + 1e-9 { viol += 1; } }
            let wr = gcd(w as u64, it.r - 1);
            let kaut = it.k / gcd(it.k, wr);
            if n == 1 && (w as u64) % it.k != 0 { wprime_unit_ok = false; }
            if [1u64, 2, 3, 4, 6].contains(&it.k) { aut_order += 1; if it.r > 784 { aut_order_big_r += 1; } }
            let bits = 64 - it.r.leading_zeros() as usize;
            if it.k < min_k_by_bits[bits] { min_k_by_bits[bits] = it.k; }
            if n > 1 && kaut <= 64 && ![1u64, 2, 3, 4, 6].contains(&it.k) {
                small_k_beyond += 1; if it.r >= 1000 { small_k_beyond_r1000 += 1; }
            }
            let mut nstr = String::from("-"); let mut divs = String::from("-");
            if it.k <= 60 {
                if let Some(nv) = norm_alpha_k_minus_1(it.a, it.b, it.d, it.k) {
                    exact_checked += 1;
                    let ok = nv != 0 && (nv.rem_euclid(it.r as i128) == 0);
                    if !ok && n > 1 { exact_fail += 1; }
                    if n == 1 && it.k <= 6 && nv != 0 { exact_fail += 1; } // unit: alpha^k = 1 exactly
                    nstr = nv.to_string(); divs = ok.to_string();
                }
            }
            if n > 1 && it.r >= 1000 && kaut <= 64 {
                writeln!(small, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.3}", it.d, it.n, it.p, it.t, it.v, it.r, it.a, it.b, it.lam, it.k, kaut, nstr, divs, lr, lb).unwrap();
            }
            // null arm: uniform lambda' in F_r^*
            let lam0 = 1 + null_rng.below(it.r - 1);
            let k0 = order(lam0, it.r, &spf);
            // kbound(r): smallest k allowed by r <= (n^{k/2}+1)^2
            if n > 1 {
                let mut kb = 1u64; while 2.0 * ((n as f64).powf(kb as f64 / 2.0) + 1.0).log2() < lr { kb += 1; }
                if k0 < kb { null_below += 1; }
                if it.k < kb { cm_below += 1; }
                // expected null count: sum_{d | r-1, d < kb} phi(d)/(r-1)
                let mut e = 0f64; let rm = it.r - 1;
                for dd in 1..kb.min(rm + 1) { if rm % dd == 0 {
                    let mut ph = dd; for q in factor(dd, &spf) { ph = ph / q * (q - 1); } e += ph as f64;
                } }
                null_expect += e / rm as f64;
                if k0 <= 64 && it.r >= 1000 { null_small64 += 1; }
                if it.k <= 64 && it.r >= 1000 { cm_small64 += 1; }
            }
        }
        // curve-level check on a seeded sample (n >= 2 only, r >= 101, r does not divide v)
        let mut cc_tried = 0; let mut cc_kernels = 0; let mut cc_ok = 0; let mut cc_bad = 0; let mut cc_nokernel = 0;
        if n >= 2 && d != -19 {
            let jd: i128 = match d { -3 => 0, -4 => 1728, -7 => -3375, -8 => 8000, -11 => -32768, _ => unreachable!() };
            let cand: Vec<usize> = (0..insts.len()).filter(|&i| insts[i].r >= 101 && !insts[i].both && insts[i].a == elts[0].0 && insts[i].b == elts[0].1).collect();
            let mut picked = 0;
            while picked < 60 && !cand.is_empty() {
                let it = &insts[cand[sample_rng.below(cand.len() as u64) as usize]];
                let p = it.p; let nn = (p as i64 + 1 - it.t) as u64;
                // build curve with j = jd and #E = nn
                let mut curve: Option<(u64, u64)> = None;
                if jd == 0 { for bb in 1..200u64 { if has_order_dividing(0, bb % p, p, nn, &mut pt_rng) { curve = Some((0, bb % p)); break; } } }
                else if jd == 1728 { for aa in 1..200u64 { if has_order_dividing(aa % p, 0, p, nn, &mut pt_rng) { curve = Some((aa % p, 0)); break; } } }
                else {
                    let j = md(jd, p); let a0 = mulm(3, mulm(j, md(1728 - jd, p), p), p); let b0 = mulm(2, mulm(j, mulm(md(1728 - jd, p), md(1728 - jd, p), p), p), p);
                    if a0 == 0 || b0 == 0 { continue; }
                    let mut c = 2; while is_qr(c, p) { c += 1; }
                    for cc2 in [1u64, c] { let (aa, bb) = (mulm(a0, mulm(cc2, cc2, p), p), mulm(b0, mulm(cc2, mulm(cc2, cc2, p), p), p));
                        if has_order_dividing(aa, bb, p, nn, &mut pt_rng) { curve = Some((aa, bb)); break; } }
                }
                let (ca, cb) = match curve { Some(x) => x, None => continue };
                picked += 1; cc_tried += 1;
                let r = it.r;
                let mut pp = Pt::O; while pp == Pt::O { pp = smul(nn / r, rand_point(ca, cb, p, &mut pt_rng), ca, p); }
                assert!(smul(r, pp, ca, p) == Pt::O);
                let (xp, _) = match pp { Pt::A(x, y) => (x, y), _ => unreachable!() };
                // predicted eigenvalues of all norm-n elements on this r-part
                let s = mulm(md(2 - it.t as i128, r), inv(md(it.v as i128, r), r), r);
                let eig: Vec<(u64, i64, i64)> = elts.iter().map(|&(a, b)| (mulm((md(a as i128, r) + mulm(md(b as i128, r), s, r)) % r, inv(2, r), r), a, b)).collect();
                // kernels: roots of x^3+Ax+B (n=2) or psi3 = 3x^4+6Ax^2+12Bx-A^2 (n=3), scan F_p
                let mut roots = vec![];
                for x in 0..p {
                    let x2 = mulm(x, x, p);
                    let f = if n == 2 { (mulm(x2, x, p) + mulm(ca, x, p) + cb) % p }
                            else { (mulm(3, mulm(x2, x2, p), p) + mulm(6, mulm(ca, x2, p), p) + mulm(12, mulm(cb, x, p), p) + p - mulm(ca, ca, p)) % p };
                    if f == 0 { roots.push(x); }
                }
                let mut found_kernel = false;
                for x0 in roots {
                    let gx = (mulm(3, mulm(x0, x0, p), p) + ca) % p;
                    let (vq, uq) = if n == 2 { (gx, 0) } else { (2 * gx % p, mulm(4, (mulm(mulm(x0, x0, p), x0, p) + mulm(ca, x0, p) + cb) % p, p)) };
                    let wq = (uq + mulm(x0, vq, p)) % p;
                    let a1 = (ca + 5 * p - mulm(5, vq, p)) % p; let b1 = (cb + 7 * p - mulm(7, wq, p)) % p;
                    // isomorphism E' -> E: A' = c^2 A, B' = c^3 B with c = u^2 a square
                    let mut cs: Vec<u64> = vec![];
                    if ca != 0 && cb != 0 {
                        if a1 != 0 && b1 != 0 { let c = mulm(mulm(b1, ca, p), inv(mulm(a1, cb, p), p), p);
                            if mulm(mulm(c, c, p), ca, p) == a1 && mulm(mulm(mulm(c, c, p), c, p), cb, p) == b1 { cs.push(c); } }
                    } else if ca == 0 { if a1 == 0 && b1 != 0 { let q = mulm(b1, inv(cb, p), p); for c in 1..p { if mulm(mulm(c, c, p), c, p) == q { cs.push(c); } } } }
                    else { if b1 == 0 && a1 != 0 { let q = mulm(a1, inv(ca, p), p); for c in 1..p { if mulm(c, c, p) == q { cs.push(c); } } } }
                    cs.retain(|&c| is_qr(c, p));
                    if cs.is_empty() { continue; }
                    found_kernel = true;
                    let dx = (xp + p - x0) % p; let idx = inv(dx, p);
                    let xi = (xp + mulm(vq, idx, p) + mulm(uq, mulm(idx, idx, p), p)) % p;
                    for c in cs {
                        cc_kernels += 1;
                        let ximg = mulm(xi, inv(c, p), p);
                        let mut m: Option<(u64, i64, i64)> = None;
                        for &(l, a, b) in &eig { if let Pt::A(xx, _) = smul(l, pp, ca, p) { if xx == ximg { m = Some((l, a, b)); break; } } }
                        match m { Some((l, a, b)) => { cc_ok += 1; writeln!(cc, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\ttrue", d, n, p, it.t, r, x0, c, a, b, l).unwrap(); }
                                  None => { cc_bad += 1; writeln!(cc, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t-\t-\t-\tfalse", d, n, p, it.t, r, x0, c).unwrap(); } }
                    }
                }
                if !found_kernel { cc_nokernel += 1; }
            }
        }
        let mk: Vec<String> = min_k_by_bits.iter().enumerate().filter(|(_, &k)| k != u64::MAX).map(|(b, k)| format!("\"{}\": {}", b, k)).collect();
        summary += &format!("  {{\"D\": {}, \"n\": {}, \"w\": {}, \"elements\": [{}], \"instances\": {}, \"instances_r_divides_v\": {}, \"bound_violations\": {}, \"max_log2r_minus_log2bound\": {}, \"k_in_aut_orders\": {}, \"k_in_aut_orders_r_gt_784\": {}, \"unit_orders_divide_w\": {}, \"nonunit_k_mod_aut_le64_beyond_aut\": {}, \"same_r_ge_1000\": {}, \"exact_norm_checked\": {}, \"exact_norm_failures\": {}, \"cm_k_below_kbound\": {}, \"null_k_below_kbound\": {}, \"null_k_below_kbound_expected\": {:.2}, \"cm_k_le64_r_ge_1000\": {}, \"null_k_le64_r_ge_1000\": {}, \"min_k_by_r_bits\": {{{}}}, \"curve_check\": {{\"curves\": {}, \"kernels_checked\": {}, \"matched\": {}, \"mismatched\": {}, \"curves_without_endo_kernel\": {}}}}}{}\n",
            d, n, w, elts.iter().map(|(a, b)| format!("[{}, {}]", a, b)).collect::<Vec<_>>().join(", "), total, both_cnt, viol, if max_slack.is_finite() { format!("{:.4}", max_slack) } else { "null".into() }, aut_order, aut_order_big_r, wprime_unit_ok, small_k_beyond, small_k_beyond_r1000, exact_checked, exact_fail, cm_below, null_below, null_expect, cm_small64, null_small64, mk.join(", "), cc_tried, cc_kernels, cc_ok, cc_bad, cc_nokernel, if ci + 1 < cases.len() { "," } else { "" });
        // replication of prior study instances
        for &(dd, pp, tt, rr) in &[(-11i64, 2137u64, -23i64, 2161u64), (-7, 2137, -90, 557)] {
            if dd == d { for it in insts.iter().filter(|i| i.p == pp && i.t == tt && i.r == rr) {
                eprintln!("replication D={} p={} t={} r={} alpha=({},{})/2 lambda={} k={}", d, pp, tt, rr, it.a, it.b, it.lam, it.k);
            } }
        }
        eprintln!("done D={} n={} instances={}", d, n, total);
    }
    summary += " ]\n}\n";
    File::create(format!("{}/summary.json", out)).unwrap().write_all(summary.as_bytes()).unwrap();

    // bounds table: minimal k for cryptographic r
    let mut bt = File::create(format!("{}/bounds.tsv", out)).unwrap();
    writeln!(bt, "D\tn\talpha\tbits\tkmin_trivial\tkmin_cyclotomic_exact_order").unwrap();
    for &(d, n) in &[(-3i64, 3i64), (-4, 2), (-7, 2), (-8, 2), (-8, 3), (-11, 3)] {
        let els = elements_of_norm(d, n);
        for &bits in &[20u32, 32, 64, 128, 160, 256, 384, 521] {
            let mut k1 = 1u64; while 2.0 * ((n as f64).powf(k1 as f64 / 2.0) + 1.0).log2() < bits as f64 { k1 += 1; }
            // smallest k such that some associate/conjugate alpha has log2 N(Phi_k(alpha)) >= bits
            // (necessary for an eigenvalue of exact order k mod r, r not dividing k)
            let mut k2 = 1u64;
            'outer: loop {
                for &(a, b) in &els {
                    let (re, im) = (a as f64 / 2.0, b as f64 * ((-d) as f64).sqrt() / 2.0);
                    let mut l = 0f64;
                    for j in 1..=k2 { if gcd(j, k2) == 1 { let th = 2.0 * std::f64::consts::PI * j as f64 / k2 as f64;
                        let (x, y) = (re - th.cos(), im - th.sin()); l += (x * x + y * y).log2(); } }
                    if l >= bits as f64 { break 'outer; }
                }
                k2 += 1;
            }
            writeln!(bt, "{}\t{}\tall {} elements\t{}\t{}\t{}", d, n, els.len(), bits, k1, k2).unwrap();
        }
    }
}
