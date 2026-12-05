//! Full-variable Semaev monomial counts and elementary-symmetric encodings (tier 0).
//!
//! Card `backlog/XP-20261130-semaev-full-counts`.  The registry had no native
//! tool for the monomial counts of the **unsectioned** `S_n` or of its
//! elementary-symmetric encoding; survey agents re-derived them in sympy/Sage/PARI
//! (13 / 439 / 54,777 in `x`; 5 / 43 / 1,100 in `e`).  FHJRV Table 2's
//! 5 / 36 / 940 is the same polynomial in the curve's original Legendre
//! coordinates (`--shift`), and its P / Q rows are reproduced by `--phi` and
//! `--q` in the G2 / G4 invariant rings.  This example computes the counts at a
//! named commit.
//!
//! Method.  `S_n(x_1..x_n)` is evaluated as `summation(&[x_1..x_{n-1}], x_n)`
//! (the polynomial is symmetric and `summation` takes the last argument as the
//! target) on the tensor grid `{0..d}^n`, `d = 2^{n-2}`; tensor interpolation
//! gives the dense polynomial.  For n = 5 the 17^5 grid is replaced by nine
//! target slices `S_5(x1..x4; z)` (each its own 9^4 interpolation) and one
//! interpolation of every coefficient in `z`; the slices can be computed in
//! parallel shards.  The `e`-encoding is recovered by **collocation**: every
//! `e`-monomial `Π e_i^{α_i}` has weighted degree `Σ i·α_i ≤ deg S_n`; evaluate
//! the polynomial and the monomial vector at more points than there are
//! monomials and solve one linear system over `F_p`.  A solution that reproduces
//! the polynomial on fresh points is the e-form; its count is the number of
//! nonzero coefficients.
//!
//! ```text
//! cargo run --release --example semaev_full_counts -- --p 1009 --n 3,4
//! # n = 5 in parallel shards, then assemble:
//! for z in $(seq 0 8); do target/debug/examples/semaev_full_counts --p 1009 --slice $z --out slices/slice_$z.json & done; wait
//! target/debug/examples/semaev_full_counts --p 1009 --assemble slices --json out.json
//! # FHJRV P_{phi,n} (G2) and Q_{phi,n} (G4), with an independent formula check:
//! target/debug/examples/semaev_full_counts --p 10007 --phi 5 --json phi5.json
//! target/debug/examples/semaev_full_counts --p 10007 --q 6 --json q6.json
//! target/debug/examples/semaev_full_counts --p 10007 --qcheck 3
//! ```

use crypto_lib::cryptanalysis::semaev_prime_poly::{interpolate, Curve, Fp, MPoly};
use serde_json::json;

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

/// Modular square root (Tonelli-Shanks), None when `a` is a non-residue.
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

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 11
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Forward elimination + back substitution over F_p with free variables set to
/// zero. Returns the same particular solution as full Gauss-Jordan.
fn solve(mut a: Vec<Vec<u64>>, p: u64) -> Option<Vec<u64>> {
    let rows = a.len();
    let cols = a[0].len() - 1;
    let mut where_col = vec![usize::MAX; cols];
    let mut r = 0;
    for c in 0..cols {
        let mut piv = r;
        while piv < rows && a[piv][c] == 0 {
            piv += 1;
        }
        if piv == rows {
            continue;
        }
        a.swap(r, piv);
        let inv = invmod(a[r][c], p);
        for k in c..=cols {
            a[r][k] = mulmod(a[r][k], inv, p);
        }
        for i in (r + 1)..rows {
            if a[i][c] != 0 {
                let f = a[i][c];
                a[i][c] = 0;
                for k in (c + 1)..=cols {
                    a[i][k] = (a[i][k] + p - mulmod(f, a[r][k], p)) % p;
                }
            }
        }
        where_col[c] = r;
        r += 1;
        if r == rows {
            break;
        }
    }
    for i in r..rows {
        if a[i][..cols].iter().all(|&v| v == 0) && a[i][cols] != 0 {
            return None;
        }
    }
    let mut x = vec![0u64; cols];
    let mut pivots: Vec<(usize, usize)> = (0..cols)
        .filter_map(|c| {
            if where_col[c] != usize::MAX {
                Some((where_col[c], c))
            } else {
                None
            }
        })
        .collect();
    pivots.sort();
    for &(row, c) in pivots.iter().rev() {
        let mut v = a[row][cols];
        for k in (c + 1)..cols {
            if a[row][k] != 0 && x[k] != 0 {
                v = (v + p - mulmod(a[row][k], x[k], p)) % p;
            }
        }
        x[c] = v;
    }
    Some(x)
}

/// Same solver with u64 arithmetic for small primes (p < 2^31): products fit.
fn solve_small(mut a: Vec<Vec<u64>>, p: u64) -> Option<Vec<u64>> {
    let mm = |x: u64, y: u64| -> u64 { (x * y) % p };
    let rows = a.len();
    let cols = a[0].len() - 1;
    let mut where_col = vec![usize::MAX; cols];
    let mut r = 0;
    for c in 0..cols {
        let mut piv = r;
        while piv < rows && a[piv][c] == 0 {
            piv += 1;
        }
        if piv == rows {
            continue;
        }
        a.swap(r, piv);
        let inv = invmod(a[r][c], p);
        for k in c..=cols {
            a[r][k] = mm(a[r][k], inv);
        }
        for i in (r + 1)..rows {
            if a[i][c] != 0 {
                let f = a[i][c];
                a[i][c] = 0;
                for k in (c + 1)..=cols {
                    a[i][k] = (a[i][k] + p - mm(f, a[r][k])) % p;
                }
            }
        }
        where_col[c] = r;
        r += 1;
        if r == rows {
            break;
        }
    }
    for i in r..rows {
        if a[i][..cols].iter().all(|&v| v == 0) && a[i][cols] != 0 {
            return None;
        }
    }
    let mut x = vec![0u64; cols];
    let mut pivots: Vec<(usize, usize)> = (0..cols)
        .filter_map(|c| {
            if where_col[c] != usize::MAX {
                Some((where_col[c], c))
            } else {
                None
            }
        })
        .collect();
    pivots.sort();
    for &(row, c) in pivots.iter().rev() {
        let mut v = a[row][cols];
        for k in (c + 1)..cols {
            if a[row][k] != 0 && x[k] != 0 {
                v = (v + p - mm(a[row][k], x[k])) % p;
            }
        }
        x[c] = v;
    }
    Some(x)
}

/// Exponent vectors α with Σ (i+1)·α_i ≤ max_weighted (e_i has weight i+1).
fn e_monomials(n: usize, max_weighted: usize) -> Vec<Vec<u32>> {
    fn rec(i: usize, n: usize, left: usize, cur: &mut Vec<u32>, out: &mut Vec<Vec<u32>>) {
        if i == n {
            out.push(cur.clone());
            return;
        }
        let w = i + 1;
        for k in 0..=(left / w) {
            cur[i] = k as u32;
            rec(i + 1, n, left - k * w, cur, out);
        }
        cur[i] = 0;
    }
    let mut out = Vec::new();
    let mut cur = vec![0u32; n];
    rec(0, n, max_weighted, &mut cur, &mut out);
    out
}

fn elementary(xs: &[u64], n: usize, p: u64) -> Vec<u64> {
    let mut e = vec![0u64; n + 1];
    e[0] = 1;
    for &x in xs.iter().take(n) {
        for k in (1..=n).rev() {
            e[k] = (e[k] + mulmod(x, e[k - 1], p)) % p;
        }
    }
    e[1..=n].to_vec()
}

fn eval_e(es: &[u64], alpha: &[u32], p: u64) -> u64 {
    let mut acc = 1u64;
    for (i, &a) in alpha.iter().enumerate() {
        if a > 0 {
            acc = mulmod(acc, powmod(es[i], a as u64, p), p);
        }
    }
    acc
}

/// x-support, per-variable degrees, max total degree, e-count, e-check.
fn count_e(mp: &MPoly, p: u64) -> (usize, Vec<usize>, usize, usize, bool) {
    let n = mp.vars;
    let support = mp.support();
    let mut per_var = vec![0usize; n];
    for e in &support {
        for (k, &v) in e.iter().enumerate() {
            per_var[k] = per_var[k].max(v);
        }
    }
    let max_total = support
        .iter()
        .map(|e| e.iter().sum::<usize>())
        .max()
        .unwrap_or(0);
    let e_mons = e_monomials(n, max_total);
    let rows = e_mons.len() + 12;
    let cols = e_mons.len();
    let mut rng = Rng(0x5eed_1234_0000_0001 ^ ((n as u64) << 32) ^ p);
    let mut a = vec![vec![0u64; cols + 1]; rows];
    let mut made = 0usize;
    while made < rows {
        let xsu: Vec<u64> = (0..n).map(|_| rng.below(p)).collect();
        let es = elementary(&xsu, n, p);
        for (c, alpha) in e_mons.iter().enumerate() {
            a[made][c] = eval_e(&es, alpha, p);
        }
        a[made][cols] = mp.eval(&xsu);
        made += 1;
    }
    let (e_count, ok) = match solve(a, p) {
        None => (0usize, false),
        Some(coef) => {
            let count = coef.iter().filter(|&&c| c != 0).count();
            let mut ok = true;
            for _ in 0..20 {
                let xsu: Vec<u64> = (0..n).map(|_| rng.below(p)).collect();
                let es = elementary(&xsu, n, p);
                let lhs: u64 = e_mons.iter().zip(&coef).fold(0u64, |acc, (alpha, &c)| {
                    (acc + mulmod(c, eval_e(&es, alpha, p), p)) % p
                });
                if lhs != mp.eval(&xsu) {
                    ok = false;
                    break;
                }
            }
            (count, ok)
        }
    };
    (support.len(), per_var, max_total, e_count, ok)
}

fn slice_mode(p: u64, z: u64, out: &str, ca: u64, cb: u64, shift: u64) {
    let curve = Curve::new(p, ca, cb);
    let zs = (z + p - shift % p) % p;
    let sec = curve.summation_poly(4, zs);
    let f = Fp::new(p);
    let (coeffs, zout) = if shift.is_multiple_of(p) {
        (sec.coeffs, z)
    } else {
        // Translate the slice into the original coordinates: S(x) = sec(x - s).
        let d = 8usize;
        let side = d + 1;
        let mut values = vec![0u64; side.pow(4)];
        let mut xs = [0u64; 4];
        for (idx, slot) in values.iter_mut().enumerate() {
            let mut t = idx;
            for x in xs.iter_mut() {
                *x = (t % side) as u64;
                t /= side;
            }
            let shifted: Vec<u64> = xs.iter().map(|&v| (v + p - shift % p) % p).collect();
            *slot = sec.eval(&shifted);
        }
        let mp = MPoly::interpolate_grid(f, 4, d, values);
        (mp.coeffs, z)
    };
    let doc = json!({"z": zout, "p": p, "deg": 8, "coeffs": coeffs});
    std::fs::write(out, serde_json::to_string(&doc).unwrap()).expect("write slice");
    println!("wrote {out} (z = {z})");
}

fn assemble_mode(p: u64, dir: &str, json_out: Option<&str>, ca: u64, cb: u64, support_only: bool) {
    let f = Fp::new(p);
    let d = 8usize;
    let side = d + 1;
    let inner_side = side.pow(4);
    let mut slices: Vec<Vec<u64>> = Vec::with_capacity(side);
    for z in 0..side {
        let txt = std::fs::read_to_string(format!("{dir}/slice_{z}.json")).expect("slice file");
        let v: serde_json::Value = serde_json::from_str(&txt).unwrap();
        let cs: Vec<u64> = v["coeffs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap())
            .collect();
        assert_eq!(cs.len(), inner_side);
        slices.push(cs);
    }
    let mut coeffs = vec![0u64; side.pow(5)];
    let nodes: Vec<u64> = (0..side as u64).collect();
    for i4 in 0..inner_side {
        let vals: Vec<u64> = slices.iter().map(|s| s[i4]).collect();
        let cz = interpolate(f, &nodes, &vals);
        for (e5, &c) in cz.iter().enumerate() {
            coeffs[i4 + inner_side * e5] = c;
        }
    }
    let mp = MPoly {
        f,
        vars: 5,
        deg: d,
        coeffs,
    };
    if support_only {
        let curve = Curve::new(p, ca, cb);
        let mut rng = Rng(0xabcdef ^ p);
        let mut bad = 0usize;
        for _ in 0..20 {
            let xs: Vec<u64> = (0..5).map(|_| rng.below(p)).collect();
            if mp.eval(&xs) != curve.summation(&xs[..4], xs[4]) {
                bad += 1;
            }
        }
        println!(
            "p={p} support-only: x-support={} curve-mismatches={bad}/20",
            mp.support().len()
        );
        return;
    }
    let (xs, per_var, total, e_count, ok) = count_e(&mp, p);
    println!(
        "p={p} n=5 d=8: x-support={xs} per-var={per_var:?} total={total} e-monomials={e_count} e-collocation-ok={ok} (grid 17^5)"
    );
    if let Some(path) = json_out {
        let doc = json!({"schema": "semaev-full-counts/v1", "date": "2026-12-01", "records": [{
            "p": p, "n": 5, "curve": [ca, cb], "deg_per_var": 8, "x_support": xs,
            "per_var_degrees": per_var, "max_total_degree": total, "e_monomials": e_count,
            "e_collocation_ok": ok, "grid": side.pow(5)}]});
        std::fs::write(path, serde_json::to_string_pretty(&doc).unwrap()).unwrap();
    }
}

/// P_{phi,n}: numerator of S_n(phi^{-1}(X_i)) in the G2 invariants (s_1..s_{n-1}, e_n).
fn phi_mode(p: u64, n: usize, lam: u64, json_out: Option<&str>) {
    let d = 1usize << (n - 2);
    // Legendre curve y^2 = x(x-1)(x-lam) -> short Weierstrass (a, b) and shift s.
    let c2 = (p - (1 + lam) % p) % p;
    let c1 = lam % p;
    let inv3 = invmod(3, p);
    let a = (c1 + p - mulmod(mulmod(c2, c2, p), inv3, p)) % p;
    let b = (p - mulmod(mulmod(c1, c2, p), inv3, p)
        + mulmod(
            2,
            mulmod(mulmod(c2, mulmod(c2, c2, p), p), invmod(27, p), p),
            p,
        ))
        % p;
    let shift = mulmod((1 + lam) % p, inv3, p);
    let curve = Curve::new(p, a, b);
    // sqrt(lam) for p = 3 mod 4.
    let sqrt_lam = sqrt_mod(lam % p, p).expect("lambda must be a square");
    let phi_inv = |u: u64| -> u64 {
        // sqrt(lam) (u + 1)/(u - 1)
        mulmod(
            sqrt_lam,
            mulmod((u + 1) % p, invmod((u + p - 1) % p, p), p),
            p,
        )
    };
    let p_eval = |xs: &[u64]| -> u64 {
        let ys: Vec<u64> = xs.iter().map(|&x| phi_inv(x)).collect();
        // S_n^{Legendre}(y) = S_n^{depressed}(y - shift)
        let z: Vec<u64> = ys.iter().map(|&y| (y + p - shift) % p).collect();
        let mut v = curve.summation(&z[..n - 1], z[n - 1]);
        for &x in xs {
            v = mulmod(v, powmod((x + p - 1) % p, d as u64, p), p);
        }
        v
    };
    // Candidate monomials in (s_1..s_{n-1}, e_n).
    let weights: Vec<usize> = (1..n).map(|i| 2 * i).chain(std::iter::once(n)).collect();
    let bound = n * d;
    let mut cands: Vec<Vec<u32>> = Vec::new();
    fn rec(i: usize, left: usize, w: &[usize], cur: &mut Vec<u32>, out: &mut Vec<Vec<u32>>) {
        if i == w.len() {
            out.push(cur.clone());
            return;
        }
        for k in 0..=(left / w[i]) {
            cur[i] = k as u32;
            rec(i + 1, left - k * w[i], w, cur, out);
        }
        cur[i] = 0;
    }
    let mut cur = vec![0u32; weights.len()];
    rec(0, bound, &weights, &mut cur, &mut cands);
    let invs = |xs: &[u64]| -> Vec<u64> {
        let mut sq = vec![0u64; n + 1];
        sq[0] = 1;
        for &x in xs {
            let x2 = mulmod(x, x, p);
            for k in (1..=n).rev() {
                sq[k] = (sq[k] + mulmod(x2, sq[k - 1], p)) % p;
            }
        }
        let prod = xs.iter().fold(1u64, |acc, &x| mulmod(acc, x, p));
        let mut out = sq[1..=n - 1].to_vec();
        out.push(prod);
        out
    };
    let eval_mono = |iv: &[u64], alpha: &[u32]| -> u64 {
        let mut acc = 1u64;
        for (i, &k) in alpha.iter().enumerate() {
            if k > 0 {
                acc = mulmod(acc, powmod(iv[i], k as u64, p), p);
            }
        }
        acc
    };
    let cols = cands.len();
    let rows = cols + 12;
    let mut rng = Rng(0x9e3779b9 ^ ((n as u64) << 40) ^ p);
    let mut mat = vec![vec![0u64; cols + 1]; rows];
    let mut made = 0usize;
    while made < rows {
        let xs: Vec<u64> = (0..n).map(|_| 2 + rng.below(p - 2)).collect();
        if xs.windows(2).any(|w| w[0] == w[1]) {
            continue;
        }
        let iv = invs(&xs);
        for (c, alpha) in cands.iter().enumerate() {
            mat[made][c] = eval_mono(&iv, alpha);
        }
        mat[made][cols] = p_eval(&xs);
        made += 1;
    }
    let (count, ok, supp) = match solve(mat, p) {
        None => (0usize, false, Vec::new()),
        Some(coef) => {
            let supp: Vec<Vec<u32>> = cands
                .iter()
                .zip(&coef)
                .filter(|(_, &c)| c != 0)
                .map(|(a, _)| a.clone())
                .collect();
            let count = supp.len();
            let mut ok = true;
            for _ in 0..20 {
                let xs: Vec<u64> = (0..n).map(|_| 2 + rng.below(p - 2)).collect();
                let iv = invs(&xs);
                let lhs: u64 = cands.iter().zip(&coef).fold(0u64, |acc, (alpha, &c)| {
                    (acc + mulmod(c, eval_mono(&iv, alpha), p)) % p
                });
                if lhs != p_eval(&xs) {
                    ok = false;
                    break;
                }
            }
            (count, ok, supp)
        }
    };
    println!("p={p} phi n={n} lam={lam}: P_phi terms={count} e-collocation-ok={ok} (candidates {cols}, bound {bound})");
    if let Some(path) = json_out {
        let doc = json!({"schema": "phi-counts/v1", "date": "2026-12-02", "records": [{
            "p": p, "n": n, "lambda": lam, "terms": count, "candidates": cols, "bound": bound, "ok": ok, "support": supp}]});
        std::fs::write(path, serde_json::to_string_pretty(&doc).unwrap()).unwrap();
    }
}

/// Q_{phi,n} check: evaluate the paper's explicit Q_3, Q_4 formulas against
/// P_{phi,n}/(X_1...X_n)^{2^{n-3}} for the phi of FHJRV Prop. 10/12.
fn qcheck_mode(p: u64, n: usize, json_out: Option<&str>) {
    let d = 1usize << (n - 2);
    // Find lambda with lambda and 1-lambda both squares (Prop. 10 hypothesis).
    let mut lam = 2u64;
    let (a, b) = loop {
        if let (Some(aa), Some(bb)) = (sqrt_mod(lam % p, p), sqrt_mod((p + 1 - lam % p) % p, p)) {
            break (aa, bb);
        }
        lam += 1;
        assert!(lam < p, "no lambda with both squares");
    };
    let t = mulmod(b, invmod((1 + a) % p, p), p);
    let k = invmod(t, p); // (a+1)/b
                          // Legendre curve -> depressed short Weierstrass.
    let c2 = (p - (1 + lam) % p) % p;
    let c1 = lam % p;
    let inv3 = invmod(3, p);
    let wa = (c1 + p - mulmod(mulmod(c2, c2, p), inv3, p)) % p;
    let wb = (p - mulmod(mulmod(c1, c2, p), inv3, p)
        + mulmod(
            2,
            mulmod(mulmod(c2, mulmod(c2, c2, p), p), invmod(27, p), p),
            p,
        ))
        % p;
    let shift = mulmod((1 + lam) % p, inv3, p);
    let curve = Curve::new(p, wa, wb);
    // phi^{-1}(u) = a (k+u)/(k-u), phi(x) = (a+1)/b (x-a)/(x+a).
    let phi_inv =
        |u: u64| -> u64 { mulmod(a, mulmod((k + u) % p, invmod((k + p - u) % p, p), p), p) };
    let p_eval = |xs: &[u64]| -> u64 {
        let ys: Vec<u64> = xs.iter().map(|&x| phi_inv(x)).collect();
        let z: Vec<u64> = ys.iter().map(|&y| (y + p - shift) % p).collect();
        let mut v = curve.summation(&z[..n - 1], z[n - 1]);
        for &x in xs {
            v = mulmod(v, powmod((x + p - k) % p, d as u64, p), p);
        }
        v
    };
    let elem = |vals: &[u64], m: usize| -> Vec<u64> {
        let mut e = vec![0u64; m + 1];
        e[0] = 1;
        for &x in vals.iter().take(m) {
            for j in (1..=m).rev() {
                e[j] = (e[j] + mulmod(x, e[j - 1], p)) % p;
            }
        }
        e
    };
    let gens = |xs: &[u64]| -> (Vec<u64>, u64) {
        // sigma_1..sigma_n = elementary symmetric in Z_i = x_i^2 + x_i^{-2}.
        let zs: Vec<u64> = xs
            .iter()
            .map(|&x| {
                let x2 = mulmod(x, x, p);
                (x2 + invmod(x2, p)) % p
            })
            .collect();
        let sig = elem(&zs, n)[1..=n].to_vec();
        // s_j elementary in x_i^2; e_n = prod x_i.
        let sq: Vec<u64> = xs.iter().map(|&x| mulmod(x, x, p)).collect();
        let s = elem(&sq, n);
        let en = xs.iter().fold(1u64, |acc, &x| mulmod(acc, x, p));
        let inv_en = invmod(en, p);
        let mut w0 = 0u64;
        let mut w1 = 0u64;
        for j in 0..=n {
            if j % 2 == 0 {
                w0 = (w0 + s[j]) % p;
            } else {
                w1 = (w1 + s[j]) % p;
            }
        }
        (sig, en)
    };
    let q_eval = |xs: &[u64]| -> u64 {
        let (_, en) = gens(xs);
        let num = p_eval(xs);
        mulmod(num, powmod(invmod(en, p), 1u64 << (n - 3), p), p)
    };
    // Paper's explicit formulas, n = 3 and 4.
    let formula = |xs: &[u64]| -> u64 {
        let (sig, en) = gens(xs);
        let inv_en = invmod(en, p);
        let sq: Vec<u64> = xs.iter().map(|&x| mulmod(x, x, p)).collect();
        let s = elem(&sq, n);
        let mut w0 = 0u64;
        let mut w1 = 0u64;
        for j in 0..=n {
            if j % 2 == 0 {
                w0 = (w0 + s[j]) % p;
            } else {
                w1 = (w1 + s[j]) % p;
            }
        }
        w0 = mulmod(w0, inv_en, p);
        w1 = mulmod(w1, inv_en, p);
        let t2 = mulmod(t, t, p);
        let t3 = mulmod(t2, t, p);
        let t4 = mulmod(t2, t2, p);
        match n {
            3 => {
                // t^3 w1 - t w0 - 2 t^4 + 2
                let v = (mulmod(t3, w1, p) + p - mulmod(t, w0, p)) % p;
                (v + p - mulmod(2, t4, p) + 2) % p
            }
            4 => {
                // 4(t^4+1) sig1 - 4 t^2 sig2 + t^2 w1^2 - 4(t^4+1) w1 + 8 t^2 w0 - 32 t^2
                let c = mulmod(4, (t4 + 1) % p, p);
                let mut v = mulmod(c, sig[0], p);
                v = (v + p - mulmod(4, mulmod(t2, sig[1], p), p)) % p;
                v = (v + mulmod(t2, mulmod(w1, w1, p), p)) % p;
                v = (v + p - mulmod(c, w1, p)) % p;
                v = (v + mulmod(8, mulmod(t2, w0, p), p)) % p;
                (v + p - mulmod(32, t2, p)) % p
            }
            _ => panic!("qcheck supports n = 3, 4"),
        }
    };
    let mut rng = Rng(0x51ed270b ^ ((n as u64) << 32) ^ p);
    let mut ratios = Vec::new();
    for _ in 0..6 {
        let xs: Vec<u64> = (0..n).map(|_| 2 + rng.below(p - 2)).collect();
        let qv = q_eval(&xs);
        let fv = formula(&xs);
        let r = if fv == 0 {
            0
        } else {
            mulmod(qv, invmod(fv, p), p)
        };
        ratios.push(r);
        println!("p={p} qcheck n={n} lam={lam} t={t}: ratio={r}");
    }
    let ok = ratios.windows(2).all(|w| w[0] == w[1]);
    println!(
        "p={p} qcheck n={n} lam={lam}: constant-ratio={ok} (ratios {:?})",
        ratios
    );
    if let Some(path) = json_out {
        let doc = json!({"schema": "qcheck/v1", "date": "2026-12-02", "records": [{
            "p": p, "n": n, "lambda": lam, "t": t, "ratios": ratios, "constant_ratio": ok}]});
        std::fs::write(path, serde_json::to_string_pretty(&doc).unwrap()).unwrap();
    }
}

/// Q_{phi,n} = P_{phi,n}/(X_1...X_n)^{2^{n-3}} in the G4 generators
/// (sigma_1..sigma_{n-2}, w0, w1); collocation over a weighted monomial basis.
fn q_mode(p: u64, n: usize, lam_in: Option<u64>, json_out: Option<&str>) {
    assert!(n >= 3);
    let d = 1usize << (n - 2);
    let mut lam = lam_in.unwrap_or(2);
    let (a, b) = loop {
        if let (Some(aa), Some(bb)) = (sqrt_mod(lam % p, p), sqrt_mod((p + 1 - lam % p) % p, p)) {
            break (aa, bb);
        }
        lam += 1;
        assert!(lam < p, "no lambda with both squares");
    };
    let t = mulmod(b, invmod((1 + a) % p, p), p);
    let k = invmod(t, p);
    let c2 = (p - (1 + lam) % p) % p;
    let c1 = lam % p;
    let inv3 = invmod(3, p);
    let wa = (c1 + p - mulmod(mulmod(c2, c2, p), inv3, p)) % p;
    let wb = (p - mulmod(mulmod(c1, c2, p), inv3, p)
        + mulmod(
            2,
            mulmod(mulmod(c2, mulmod(c2, c2, p), p), invmod(27, p), p),
            p,
        ))
        % p;
    let shift = mulmod((1 + lam) % p, inv3, p);
    let curve = Curve::new(p, wa, wb);
    let phi_inv =
        |u: u64| -> u64 { mulmod(a, mulmod((k + u) % p, invmod((k + p - u) % p, p), p), p) };
    let p_eval = |xs: &[u64]| -> u64 {
        let ys: Vec<u64> = xs.iter().map(|&x| phi_inv(x)).collect();
        let z: Vec<u64> = ys.iter().map(|&y| (y + p - shift) % p).collect();
        let mut v = curve.summation(&z[..n - 1], z[n - 1]);
        for &x in xs {
            v = mulmod(v, powmod((x + p - k) % p, d as u64, p), p);
        }
        v
    };
    let elem = |vals: &[u64], m: usize| -> Vec<u64> {
        let mut e = vec![0u64; m + 1];
        e[0] = 1;
        for &x in vals.iter().take(m) {
            for j in (1..=m).rev() {
                e[j] = (e[j] + mulmod(x, e[j - 1], p)) % p;
            }
        }
        e
    };
    // (sigma_1..sigma_{n-2}, w0, w1);  e_n is recovered inside q_eval.
    let invs = |xs: &[u64]| -> Vec<u64> {
        let zs: Vec<u64> = xs
            .iter()
            .map(|&x| {
                let x2 = mulmod(x, x, p);
                (x2 + invmod(x2, p)) % p
            })
            .collect();
        let sig = elem(&zs, n)[1..=n].to_vec();
        let sq: Vec<u64> = xs.iter().map(|&x| mulmod(x, x, p)).collect();
        let s = elem(&sq, n);
        let en = xs.iter().fold(1u64, |acc, &x| mulmod(acc, x, p));
        let inv_en = invmod(en, p);
        let mut w0 = 0u64;
        let mut w1 = 0u64;
        for j in 0..=n {
            if j % 2 == 0 {
                w0 = (w0 + s[j]) % p;
            } else {
                w1 = (w1 + s[j]) % p;
            }
        }
        w0 = mulmod(w0, inv_en, p);
        w1 = mulmod(w1, inv_en, p);
        let mut out = sig[..n - 2].to_vec();
        out.push(w0);
        out.push(w1);
        out
    };
    let q_eval = |xs: &[u64]| -> u64 {
        let en = xs.iter().fold(1u64, |acc, &x| mulmod(acc, x, p));
        let num = p_eval(xs);
        mulmod(num, powmod(invmod(en, p), (1u64 << (n - 3)) as u64, p), p)
    };
    // Weighted basis: wt(sigma_i) = 2i, wt(w0) = wt(w1) = n, total n*2^{n-3}.
    let weights: Vec<usize> = (1..=n - 2)
        .map(|i| 2 * i)
        .chain(std::iter::repeat_n(n, 2))
        .collect();
    let bound = n * (1usize << (n - 3));
    let mut cands: Vec<Vec<u32>> = Vec::new();
    fn rec(i: usize, left: usize, w: &[usize], cur: &mut Vec<u32>, out: &mut Vec<Vec<u32>>) {
        if i == w.len() {
            out.push(cur.clone());
            return;
        }
        for k in 0..=(left / w[i]) {
            cur[i] = k as u32;
            rec(i + 1, left - k * w[i], w, cur, out);
        }
        cur[i] = 0;
    }
    let mut cur = vec![0u32; weights.len()];
    rec(0, bound, &weights, &mut cur, &mut cands);
    if std::env::var("Q_REVERSE").is_ok() {
        cands.reverse();
    }
    let eval_mono = |iv: &[u64], alpha: &[u32]| -> u64 {
        let mut acc = 1u64;
        for (i, &kk) in alpha.iter().enumerate() {
            if kk > 0 {
                acc = mulmod(acc, powmod(iv[i], kk as u64, p), p);
            }
        }
        acc
    };
    let cols = cands.len();
    let rows = cols + 12;
    let mut rng = Rng(0x7f4a7c15 ^ ((n as u64) << 41) ^ p);
    let mut mat = vec![vec![0u64; cols + 1]; rows];
    let mut made = 0usize;
    while made < rows {
        let xs: Vec<u64> = (0..n).map(|_| 2 + rng.below(p - 2)).collect();
        if xs.windows(2).any(|w| w[0] == w[1]) || xs.contains(&k) || xs.contains(&0) {
            continue;
        }
        let iv = invs(&xs);
        for (c, alpha) in cands.iter().enumerate() {
            mat[made][c] = eval_mono(&iv, alpha);
        }
        mat[made][cols] = q_eval(&xs);
        made += 1;
    }
    let (count, ok, supp, coef) = match solve_small(mat, p) {
        None => (0usize, false, Vec::new(), Vec::new()),
        Some(coef) => {
            let supp: Vec<Vec<u32>> = cands
                .iter()
                .zip(&coef)
                .filter(|(_, &c)| c != 0)
                .map(|(a, _)| a.clone())
                .collect();
            let count = supp.len();
            let mut ok = true;
            for _ in 0..20 {
                let xs: Vec<u64> = (0..n).map(|_| 2 + rng.below(p - 2)).collect();
                let iv = invs(&xs);
                let lhs: u64 = cands.iter().zip(&coef).fold(0u64, |acc, (alpha, &c)| {
                    (acc + mulmod(c, eval_mono(&iv, alpha), p)) % p
                });
                if lhs != q_eval(&xs) {
                    ok = false;
                    break;
                }
            }
            (count, ok, supp, coef)
        }
    };
    println!("p={p} Q_phi n={n} lam={lam}: terms={count} e-collocation-ok={ok} (candidates {cols}, bound {bound})");
    if n <= 4 {
        for s in &supp {
            println!("   support {:?}", s);
        }
    }
    let terms_list: Vec<serde_json::Value> = cands
        .iter()
        .zip(&coef)
        .filter(|(_, &c)| c != 0)
        .map(|(a, &c)| json!({"exps": a, "coef": c}))
        .collect();
    if let Some(path) = json_out {
        let doc = json!({"schema": "q-counts/v1", "date": "2026-12-02", "records": [{
            "p": p, "n": n, "lambda": lam, "t": t, "terms": count, "candidates": cols,
            "bound": bound, "ok": ok, "support": supp, "terms_list": terms_list}]});
        std::fs::write(path, serde_json::to_string_pretty(&doc).unwrap()).unwrap();
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let get = |name: &str| -> Option<String> {
        args.iter()
            .position(|a| a == name)
            .map(|i| args[i + 1].clone())
    };
    let p: u64 = get("--p").map(|v| v.parse().unwrap()).unwrap_or(1009);
    let ca: u64 = get("--a").map(|v| v.parse().unwrap()).unwrap_or(3);
    let cb: u64 = get("--b").map(|v| v.parse().unwrap()).unwrap_or(5);
    let shift: u64 = get("--shift").map(|v| v.parse().unwrap()).unwrap_or(0);
    if let Some(nq) = get("--q") {
        let n: usize = nq.parse().unwrap();
        let lam = get("--lam").map(|v| v.parse().unwrap());
        q_mode(p, n, lam, get("--json").as_deref());
        return;
    }
    if let Some(nq) = get("--qcheck") {
        let n: usize = nq.parse().unwrap();
        qcheck_mode(p, n, get("--json").as_deref());
        return;
    }
    if let Some(nphi) = get("--phi") {
        let n: usize = nphi.parse().unwrap();
        let mut lam: u64 = get("--lam").map(|v| v.parse().unwrap()).unwrap_or(5);
        // require a QR; try the next few if not
        while powmod(lam % p, (p - 1) / 2, p) != 1 {
            lam += 1;
        }
        phi_mode(p, n, lam, get("--json").as_deref());
        return;
    }
    if let Some(z) = get("--slice") {
        let out = get("--out").expect("--slice needs --out");
        slice_mode(p, z.parse().unwrap(), &out, ca, cb, shift);
        return;
    }
    if let Some(dir) = get("--assemble") {
        assemble_mode(
            p,
            &dir,
            get("--json").as_deref(),
            ca,
            cb,
            args.iter().any(|a| a == "--support-only"),
        );
        return;
    }
    let ns: Vec<usize> = get("--n")
        .map(|v| v.split(',').filter_map(|s| s.parse().ok()).collect())
        .unwrap_or_else(|| vec![3, 4]);
    let json_out = get("--json");
    let curve = Curve::new(p, ca, cb);
    let f = Fp::new(p);
    let mut records = Vec::new();
    for &n in &ns {
        let d = 1usize << (n - 2);
        let side = d + 1;
        let mp = if n == 5 {
            eprintln!("n = 5 needs the shard modes (--slice / --assemble); skipping");
            continue;
        } else {
            let grid_len = side.pow(n as u32);
            let mut values = vec![0u64; grid_len];
            let mut xs = vec![0u64; n];
            for (idx, slot) in values.iter_mut().enumerate() {
                let mut t = idx;
                for x in xs.iter_mut() {
                    *x = (t % side) as u64;
                    t /= side;
                }
                let shifted: Vec<u64> = xs.iter().map(|&v| (v + p - shift % p) % p).collect();
                *slot = curve.summation(&shifted[..n - 1], shifted[n - 1]);
            }
            MPoly::interpolate_grid(f, n, d, values)
        };
        let (xs, per_var, total, e_count, ok) = count_e(&mp, p);
        println!(
            "p={p} n={n} d={d}: x-support={xs} per-var={per_var:?} total={total} e-monomials={e_count} e-collocation-ok={ok}"
        );
        records.push(json!({
            "p": p, "n": n, "curve": [ca, cb], "deg_per_var": d,
            "x_support": xs, "per_var_degrees": per_var, "max_total_degree": total,
            "e_monomials": e_count, "e_collocation_ok": ok,
        }));
    }
    if let Some(path) = json_out {
        let doc = json!({
            "schema": "semaev-full-counts/v1",
            "date": "2026-12-01",
            "note": "unsectioned S_n, generic curve a=3 b=5; exact over F_p, p above the grid extent",
            "records": records,
        });
        std::fs::write(&path, serde_json::to_string_pretty(&doc).unwrap()).expect("write json");
        println!("wrote {path}");
    }
}
