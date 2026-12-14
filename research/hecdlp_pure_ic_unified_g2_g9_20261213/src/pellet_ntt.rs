//! Unified Multi-Genus (`g = 2..=9`) Pellet-Stickelberger Discriminant-Parity &
//! Division-Free Samuelson-Berkowitz / Subresultant Early-Abort Oracle, Symmetric-Squaring
//! Addition-Chain Frobenius (`x^p mod u`), and 2-/3-Prime Garner CRT Cyclic Bernstein-Harvey
//! Wrap-Around Newton-Reciprocal Remainder Tree (`1 mul = 1 fmul`).

use crate::bigint::Prng;
use crate::curve::CurveG;
use crate::field::{DPoly, Fp, OpCounter, Poly};
use crate::splitting::{
    canonicalize_quad_place, classify_odd_from_remainders, extract_irreducible_quads,
    extract_linear_roots, BatchClass, FactorBase1, SplitDecomposition,
};

pub const NTT_P1: u64 = 998_244_353;
pub const NTT_P2: u64 = 1_004_535_809;
pub const NTT_P3: u64 = 469_762_049;
pub const NTT_ROOT: u64 = 3;

const SCALED_NTT_MUL_THRESHOLD: usize = 64;
const SCALED_NTT_DIV_THRESHOLD: usize = 48;

#[inline]
const fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

#[inline]
const fn pow_mod_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod_u64(acc, base, m);
        }
        base = mul_mod_u64(base, base, m);
        exp >>= 1;
    }
    acc
}

pub const INV_P1_MOD_P2: u64 = pow_mod_u64(NTT_P1, NTT_P2 - 2, NTT_P2);
pub const INV_P1P2_MOD_P3: u64 = pow_mod_u64(
    ((NTT_P1 as u128 * NTT_P2 as u128) % (NTT_P3 as u128)) as u64,
    NTT_P3 - 2,
    NTT_P3,
);

/// Pure integer binary-reciprocity Jacobi symbol `(a / n)` for odd `n >= 3` (`0 fmul`, `0 finv`).
#[inline]
pub fn jacobi_symbol(a_in: u64, mut n: u64) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    let mut a = a_in % n;
    if a == 0 {
        return 0;
    }
    let mut t = 1i8;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        let tmp = a;
        a = n % tmp;
        n = tmp;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Division-free (`0 finv`) Legendre symbol `(disc(u) / p)` via subresultant chain + Jacobi.
pub fn pellet_disc_legendre(k: &Fp, u: &Poly) -> i8 {
    let d = u.deg();
    if d <= 1 {
        return 1;
    }
    if d == 2 {
        let b = u.coeff(1);
        let c = u.coeff(0);
        let b2 = k.sqr(b);
        let c2 = k.add(c, c);
        let c4 = k.add(c2, c2);
        let disc = k.sub(b2, c4);
        return jacobi_symbol(disc, k.p);
    }

    let mut a = *u;
    let mut b = k.poly_deriv(u);
    if b.is_zero() {
        return 0;
    }

    let mut acc = 1u64;
    let mut neg_sign = ((d * (d - 1)) / 2) & 1 == 1;

    while b.deg() > 0 {
        let m = a.deg();
        let n = b.deg();
        let lc_b = b.c[b.n - 1];
        if lc_b == 0 {
            return 0;
        }

        let mut rem = a;
        let steps = m - n + 1;
        for step in (0..steps).rev() {
            let target_deg = n + step;
            let lead_r = rem.coeff(target_deg);
            for slot in rem.c.iter_mut().take(target_deg) {
                if *slot != 0 {
                    *slot = k.mul(*slot, lc_b);
                }
            }
            rem.c[target_deg] = 0;
            if lead_r != 0 {
                for j in 0..n {
                    if b.c[j] != 0 {
                        let sub = k.mul(lead_r, b.c[j]);
                        rem.c[step + j] = k.sub(rem.c[step + j], sub);
                    }
                }
            }
        }
        rem.n = n;
        rem.trim();
        if rem.is_zero() {
            return 0;
        }

        if ((m * n) & 1) == 1 {
            neg_sign = !neg_sign;
        }
        let exp_parity = (m - rem.deg() + n * (m - n + 1)) & 1;
        if exp_parity == 1 {
            acc = k.mul(acc, lc_b);
        }

        a = b;
        b = rem;
    }

    let b0 = b.c[0];
    if b0 == 0 {
        return 0;
    }
    if (a.deg() & 1) == 1 {
        acc = k.mul(acc, b0);
    }
    if neg_sign {
        acc = k.neg(acc);
    }
    jacobi_symbol(acc, k.p)
}

/// Division-free (`0 finv`) Samuelson-Berkowitz determinant of an `n x n` matrix over `F_p`.
pub fn samuelson_berkowitz_det(k: &Fp, mat: &[Vec<u64>]) -> u64 {
    let n = mat.len();
    if n == 0 {
        return 1;
    }
    if n == 1 {
        return mat[0][0] % k.p;
    }
    let mut p_vec = vec![1u64, k.neg(mat[n - 1][n - 1])];
    for idx in (0..(n - 1)).rev() {
        let m = n - 1 - idx;
        let a = mat[idx][idx];
        let mut c_col = vec![0u64; m + 2];
        c_col[0] = 1;
        c_col[1] = k.neg(a);
        let mut cur_s: Vec<u64> = (0..m).map(|i| mat[idx + 1 + i][idx]).collect();
        for power in 0..m {
            let mut dot = 0u64;
            for j in 0..m {
                let rj = mat[idx][idx + 1 + j];
                if rj != 0 && cur_s[j] != 0 {
                    dot = k.add(dot, k.mul(rj, cur_s[j]));
                }
            }
            c_col[power + 2] = k.neg(dot);
            if power + 1 < m {
                let mut next_s = vec![0u64; m];
                for i in 0..m {
                    let mut sum = 0u64;
                    for j in 0..m {
                        let aij = mat[idx + 1 + i][idx + 1 + j];
                        if aij != 0 && cur_s[j] != 0 {
                            sum = k.add(sum, k.mul(aij, cur_s[j]));
                        }
                    }
                    next_s[i] = sum;
                }
                cur_s = next_s;
            }
        }
        let new_len = p_vec.len() + 1;
        let mut next_p = vec![0u64; new_len];
        for r in 0..new_len {
            let mut acc = 0u64;
            for (j, &pj) in p_vec.iter().enumerate() {
                if j <= r && r - j < c_col.len() && pj != 0 && c_col[r - j] != 0 {
                    acc = k.add(acc, k.mul(c_col[r - j], pj));
                }
            }
            next_p[r] = acc;
        }
        p_vec = next_p;
    }
    let c0 = *p_vec.last().unwrap();
    if (n & 1) == 1 {
        k.neg(c0)
    } else {
        c0
    }
}

/// Exact division-free (`0 finv`) discriminant of monic `u(x)` via Samuelson-Berkowitz.
pub fn samuelson_berkowitz_disc_legendre(k: &Fp, u: &Poly) -> (u64, i8) {
    let d = u.deg();
    if d <= 1 {
        return (1, 1);
    }
    let du = k.poly_deriv(u);
    let mut mat = vec![vec![0u64; d]; d];
    let mut cur = k.poly_rem(&du, u);
    for col in 0..d {
        for (row, mat_row) in mat.iter_mut().enumerate() {
            mat_row[col] = cur.coeff(row);
        }
        if col + 1 < d {
            cur = poly_mul_x_mod_monic(k, &cur, u);
        }
    }
    let det_val = samuelson_berkowitz_det(k, &mat);
    let disc = if ((d * (d - 1)) / 2) & 1 == 1 {
        k.neg(det_val)
    } else {
        det_val
    };
    (disc, jacobi_symbol(disc, k.p))
}

#[inline]
pub fn poly_sqr_mod_monic(k: &Fp, a: &Poly, u: &Poly) -> Poly {
    if a.is_zero() {
        return Poly::ZERO;
    }
    let da = a.deg();
    let du = u.deg();
    let mut prod = [0u64; 48];
    for i in 0..=da {
        let ai = a.c[i];
        if ai == 0 {
            continue;
        }
        for j in (i + 1)..=da {
            let aj = a.c[j];
            if aj != 0 {
                let t = k.mul(ai, aj);
                prod[i + j] = k.add(prod[i + j], t);
            }
        }
    }
    for slot in prod.iter_mut().take(2 * da + 1) {
        if *slot != 0 {
            *slot = k.add(*slot, *slot);
        }
    }
    for i in 0..=da {
        let ai = a.c[i];
        if ai != 0 {
            let sq = k.sqr(ai);
            prod[2 * i] = k.add(prod[2 * i], sq);
        }
    }

    let mut top = 2 * da;
    while top >= du {
        let lead = prod[top];
        if lead != 0 {
            let shift = top - du;
            for j in 0..du {
                if u.c[j] != 0 {
                    prod[shift + j] = k.sub(prod[shift + j], k.mul(lead, u.c[j]));
                }
            }
            prod[top] = 0;
        }
        if top == 0 {
            break;
        }
        top -= 1;
    }
    Poly::from_slice(&prod[..du])
}

#[inline]
pub fn poly_mul_x_mod_monic(k: &Fp, a: &Poly, u: &Poly) -> Poly {
    if a.is_zero() {
        return Poly::ZERO;
    }
    let du = u.deg();
    let mut res = [0u64; 48];
    let da = a.deg().min(du - 1);
    res[1..=(da + 1)].copy_from_slice(&a.c[..=da]);
    let lead = res[du];
    if lead != 0 {
        for j in 0..du {
            if u.c[j] != 0 {
                res[j] = k.sub(res[j], k.mul(lead, u.c[j]));
            }
        }
        res[du] = 0;
    }
    Poly::from_slice(&res[..du])
}

pub fn poly_pow_x_p_fast_monic(k: &Fp, u: &Poly) -> Poly {
    let du = u.deg();
    if du <= 1 {
        return if du == 1 {
            Poly::from_slice(&[k.neg(u.c[0])])
        } else {
            Poly::ZERO
        };
    }
    let exp = k.p;
    let msb = 63 - exp.leading_zeros() as usize;
    let mut cur = Poly::from_slice(&[0, 1]);
    for bit in (0..msb).rev() {
        cur = poly_sqr_mod_monic(k, &cur, u);
        if ((exp >> bit) & 1) == 1 {
            cur = poly_mul_x_mod_monic(k, &cur, u);
        }
    }
    cur
}

#[derive(Clone, Copy, Debug, Default)]
pub struct PelletPrefilterStats {
    pub tested: u64,
    pub rejected_by_pellet: u64,
    pub rejected_quad4_by_pellet: u64,
    pub passed_to_frobenius: u64,
    pub split_found: u64,
}

pub fn pellet_frob_batch_split_odd(
    curve: &CurveG,
    fb: &FactorBase1,
    divs: &[(Poly, Poly)],
    allow_quad_2lp: bool,
    rng: &mut Prng,
    stats: &mut PelletPrefilterStats,
) -> (Vec<(BatchClass, Option<SplitDecomposition>)>, OpCounter) {
    let k = &curve.k;
    let ops0 = k.ops();
    let x_poly = Poly::from_slice(&[0, 1]);
    let mut out = Vec::with_capacity(divs.len());

    for (u_raw, v_raw) in divs {
        let u = k.poly_make_monic(u_raw);
        let du = u.deg();
        if du == 0 {
            out.push((BatchClass::Smooth0Lp, Some(SplitDecomposition::default())));
            continue;
        }
        stats.tested += 1;
        let chi = pellet_disc_legendre(k, &u);
        if du == 2 && chi == -1 {
            let v_q = k.poly_rem(v_raw, &u);
            match canonicalize_quad_place(k, u.coeff(0), u.coeff(1), v_q.coeff(0), v_q.coeff(1)) {
                Ok(Some((qp, sgn))) => {
                    let mut dec = SplitDecomposition::default();
                    dec.accumulate_quad(qp, i32::from(sgn));
                    dec.canonicalize();
                    stats.split_found += 1;
                    out.push((BatchClass::QuadOneLp, Some(dec)));
                }
                Ok(None) => {
                    stats.split_found += 1;
                    out.push((BatchClass::QuadOneLp, Some(SplitDecomposition::default())));
                }
                Err(_) => out.push((BatchClass::Rejected, None)),
            }
            continue;
        }

        stats.passed_to_frobenius += 1;
        let h1 = poly_pow_x_p_fast_monic(k, &u);
        let g1 = k.poly_gcd(&k.poly_sub(&h1, &x_poly), &u);

        let mut linear_roots: Vec<u64> = Vec::with_capacity(du);
        let mut cof = u;
        if g1.deg() > 0 {
            let mut cur_g = g1;
            while cur_g.deg() > 0 {
                let mut roots = Vec::new();
                extract_linear_roots(k, &cur_g, rng, &mut roots);
                for r in roots {
                    while k.poly_eval(&cof, r) == 0 {
                        let lin = Poly::from_slice(&[k.neg(r), 1]);
                        let (q, _) = k.poly_div_rem(&cof, &lin);
                        cof = q;
                        linear_roots.push(r);
                    }
                }
                cur_g = k.poly_gcd(&g1, &cof);
            }
        }

        let dc = cof.deg();
        let mut dec = SplitDecomposition::default();
        let mut deg1_lps = 0usize;
        let mut valid_linear = true;
        for r in linear_roots {
            let yr = k.poly_eval(v_raw, r);
            match fb.resolve_any_deg1(r, yr) {
                Ok(Some((ui, sgn))) => {
                    if ui >= fb.len() {
                        deg1_lps += 1;
                    }
                    dec.accumulate_deg1(ui, i32::from(sgn));
                }
                Ok(None) => {}
                Err(_) => {
                    valid_linear = false;
                    break;
                }
            }
        }

        if !valid_linear {
            out.push((BatchClass::Rejected, None));
            continue;
        }

        if dc == 0 {
            dec.canonicalize();
            if deg1_lps == 0 {
                stats.split_found += 1;
                out.push((BatchClass::Smooth0Lp, Some(dec)));
            } else if deg1_lps == 1 {
                stats.split_found += 1;
                out.push((BatchClass::Deg1OneLp, Some(dec)));
            } else if deg1_lps == 2 {
                stats.split_found += 1;
                out.push((BatchClass::Deg1TwoLp, Some(dec)));
            } else {
                out.push((BatchClass::Rejected, None));
            }
            continue;
        }

        if deg1_lps > 0 {
            out.push((BatchClass::Rejected, None));
            continue;
        }

        if dc == 2 {
            let cof_m = k.poly_make_monic(&cof);
            let v_q = k.poly_rem(v_raw, &cof_m);
            match canonicalize_quad_place(
                k,
                cof_m.coeff(0),
                cof_m.coeff(1),
                v_q.coeff(0),
                v_q.coeff(1),
            ) {
                Ok(Some((qp, sgn))) => {
                    dec.accumulate_quad(qp, i32::from(sgn));
                    dec.canonicalize();
                    stats.split_found += 1;
                    out.push((BatchClass::QuadOneLp, Some(dec)));
                }
                Ok(None) => {
                    dec.canonicalize();
                    stats.split_found += 1;
                    out.push((BatchClass::QuadOneLp, Some(dec)));
                }
                Err(_) => out.push((BatchClass::Rejected, None)),
            }
            continue;
        }

        if dc == 4 && allow_quad_2lp {
            if chi == -1 {
                stats.rejected_quad4_by_pellet += 1;
                out.push((BatchClass::Rejected, None));
                continue;
            }
            let cof_m = k.poly_make_monic(&cof);
            let h1_q = k.poly_rem(&h1, &cof_m);
            let h2 = k.poly_compose_mod(&h1_q, &h1_q, &cof_m);
            let g2 = k.poly_gcd(&k.poly_sub(&h2, &x_poly), &cof_m);
            if g2.deg() == 4 {
                let mut quads = Vec::new();
                extract_irreducible_quads(k, &cof_m, rng, &mut quads);
                if quads.len() == 2 {
                    let mut ok_q = true;
                    for qm in quads {
                        let v_q = k.poly_rem(v_raw, &qm);
                        match canonicalize_quad_place(
                            k,
                            qm.coeff(0),
                            qm.coeff(1),
                            v_q.coeff(0),
                            v_q.coeff(1),
                        ) {
                            Ok(Some((qp, sgn))) => dec.accumulate_quad(qp, i32::from(sgn)),
                            Ok(None) => {}
                            Err(_) => {
                                ok_q = false;
                                break;
                            }
                        }
                    }
                    if ok_q {
                        dec.canonicalize();
                        stats.split_found += 1;
                        out.push((BatchClass::QuadTwoLp, Some(dec)));
                        continue;
                    }
                }
            }
            out.push((BatchClass::Rejected, None));
            continue;
        }

        out.push((BatchClass::Rejected, None));
    }

    (out, k.ops().delta_since(ops0))
}

#[derive(Clone, Debug)]
struct PrimeTwiddles {
    prime: u64,
    fwd: Vec<Vec<u64>>,
    inv: Vec<Vec<u64>>,
    inv_n: Vec<u64>,
}

impl PrimeTwiddles {
    fn build(prime: u64, max_log2: usize, op_fmul: &mut u64) -> Self {
        let mut fwd = Vec::with_capacity(max_log2);
        let mut inv = Vec::with_capacity(max_log2);
        let mut inv_n = Vec::with_capacity(max_log2 + 1);
        inv_n.push(1);
        for s in 0..max_log2 {
            let len = 1usize << (s + 1);
            let half = len >> 1;
            let exp = (prime - 1) / (len as u64);
            let w_fwd = pow_mod_u64(NTT_ROOT, exp, prime);
            let w_inv = pow_mod_u64(w_fwd, prime - 2, prime);
            let mut tf = Vec::with_capacity(half);
            let mut ti = Vec::with_capacity(half);
            let mut wf = 1u64;
            let mut wi = 1u64;
            for _ in 0..half {
                tf.push(wf);
                ti.push(wi);
                wf = mul_mod_u64(wf, w_fwd, prime);
                wi = mul_mod_u64(wi, w_inv, prime);
            }
            *op_fmul += (2 * half) as u64;
            fwd.push(tf);
            inv.push(ti);
            inv_n.push(pow_mod_u64(len as u64, prime - 2, prime));
        }
        Self {
            prime,
            fwd,
            inv,
            inv_n,
        }
    }

    fn ntt_in_place(&self, buf: &mut [u64], invert: bool, op_fmul: &mut u64, op_fadd: &mut u64) {
        let n = buf.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let prime = self.prime;

        let mut j = 0usize;
        for i in 1..n {
            let mut bit = n >> 1;
            while (j & bit) != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                buf.swap(i, j);
            }
        }

        let stages = n.trailing_zeros() as usize;
        let table = if invert { &self.inv } else { &self.fwd };
        for (s, tws) in table.iter().enumerate().take(stages) {
            let half = 1usize << s;
            let len = half << 1;
            let mut i = 0usize;
            while i < n {
                {
                    let u = buf[i];
                    let v = buf[i + half];
                    let mut sum = u + v;
                    if sum >= prime {
                        sum -= prime;
                    }
                    let diff = if u >= v { u - v } else { prime + u - v };
                    buf[i] = sum;
                    buf[i + half] = diff;
                    *op_fadd += 2;
                }
                for (k_idx, &tw) in tws.iter().enumerate().skip(1) {
                    let u = buf[i + k_idx];
                    let v = mul_mod_u64(buf[i + k_idx + half], tw, prime);
                    let mut sum = u + v;
                    if sum >= prime {
                        sum -= prime;
                    }
                    let diff = if u >= v { u - v } else { prime + u - v };
                    buf[i + k_idx] = sum;
                    buf[i + k_idx + half] = diff;
                    *op_fmul += 1;
                    *op_fadd += 2;
                }
                i += len;
            }
        }

        if invert {
            let inv_n = self.inv_n[stages];
            for x in buf.iter_mut() {
                *x = mul_mod_u64(*x, inv_n, prime);
            }
            *op_fmul += n as u64;
        }
    }
}

#[derive(Clone, Debug)]
pub struct ScaledNttEngine {
    t1: PrimeTwiddles,
    t2: PrimeTwiddles,
    t3: PrimeTwiddles,
    pub force_3prime: bool,
}

impl ScaledNttEngine {
    pub fn new(max_log2: usize, force_3prime: bool, k: &Fp) -> Self {
        let mut op_fmul = 0u64;
        let t1 = PrimeTwiddles::build(NTT_P1, max_log2, &mut op_fmul);
        let t2 = PrimeTwiddles::build(NTT_P2, max_log2, &mut op_fmul);
        let t3 = if force_3prime {
            PrimeTwiddles::build(NTT_P3, max_log2, &mut op_fmul)
        } else {
            PrimeTwiddles::build(NTT_P3, 1, &mut op_fmul)
        };
        k.charge(OpCounter {
            fmul: op_fmul,
            fsqr: 0,
            fadd: 0,
            finv: 0,
        });
        Self {
            t1,
            t2,
            t3,
            force_3prime,
        }
    }

    #[inline]
    fn needs_3prime(&self, p: u64, min_len: usize) -> bool {
        if self.force_3prime {
            return true;
        }
        let max_sum = (min_len as u128) * ((p - 1) as u128) * ((p - 1) as u128);
        let cap2 = (NTT_P1 as u128) * (NTT_P2 as u128);
        max_sum >= cap2
    }

    fn convolve_cyclic_len(
        &self,
        k: &Fp,
        a: &[u64],
        b: &[u64],
        n: usize,
        out_len: usize,
    ) -> Vec<u64> {
        debug_assert!(n.is_power_of_two() && out_len <= n);
        let mut op_fmul = 0u64;
        let mut op_fadd = 0u64;
        let use_3 = self.needs_3prime(k.p, a.len().min(b.len()));

        let mut fa1 = vec![0u64; n];
        let mut fb1 = vec![0u64; n];
        for (idx, &v) in a.iter().enumerate() {
            let slot = idx & (n - 1);
            let mut s = fa1[slot] + (v % NTT_P1);
            if s >= NTT_P1 {
                s -= NTT_P1;
            }
            fa1[slot] = s;
        }
        for (idx, &v) in b.iter().enumerate() {
            let slot = idx & (n - 1);
            let mut s = fb1[slot] + (v % NTT_P1);
            if s >= NTT_P1 {
                s -= NTT_P1;
            }
            fb1[slot] = s;
        }
        self.t1
            .ntt_in_place(&mut fa1, false, &mut op_fmul, &mut op_fadd);
        self.t1
            .ntt_in_place(&mut fb1, false, &mut op_fmul, &mut op_fadd);
        for i in 0..n {
            fa1[i] = mul_mod_u64(fa1[i], fb1[i], NTT_P1);
        }
        op_fmul += n as u64;
        self.t1
            .ntt_in_place(&mut fa1, true, &mut op_fmul, &mut op_fadd);

        let mut fa2 = vec![0u64; n];
        let mut fb2 = vec![0u64; n];
        for (idx, &v) in a.iter().enumerate() {
            let slot = idx & (n - 1);
            let mut s = fa2[slot] + (v % NTT_P2);
            if s >= NTT_P2 {
                s -= NTT_P2;
            }
            fa2[slot] = s;
        }
        for (idx, &v) in b.iter().enumerate() {
            let slot = idx & (n - 1);
            let mut s = fb2[slot] + (v % NTT_P2);
            if s >= NTT_P2 {
                s -= NTT_P2;
            }
            fb2[slot] = s;
        }
        self.t2
            .ntt_in_place(&mut fa2, false, &mut op_fmul, &mut op_fadd);
        self.t2
            .ntt_in_place(&mut fb2, false, &mut op_fmul, &mut op_fadd);
        for i in 0..n {
            fa2[i] = mul_mod_u64(fa2[i], fb2[i], NTT_P2);
        }
        op_fmul += n as u64;
        self.t2
            .ntt_in_place(&mut fa2, true, &mut op_fmul, &mut op_fadd);

        let p_u128 = k.p as u128;
        let mut res = vec![0u64; out_len];

        if !use_3 {
            let p1_u128 = NTT_P1 as u128;
            for i in 0..out_len {
                let r1 = fa1[i];
                let r2 = fa2[i];
                let r1_mod2 = r1 % NTT_P2;
                let diff = if r2 >= r1_mod2 {
                    r2 - r1_mod2
                } else {
                    NTT_P2 + r2 - r1_mod2
                };
                let t = mul_mod_u64(diff, INV_P1_MOD_P2, NTT_P2);
                let exact = (r1 as u128) + p1_u128 * (t as u128);
                res[i] = (exact % p_u128) as u64;
            }
            op_fmul += (2 * out_len) as u64;
            op_fadd += (2 * out_len) as u64;
        } else {
            let mut fa3 = vec![0u64; n];
            let mut fb3 = vec![0u64; n];
            for (idx, &v) in a.iter().enumerate() {
                let slot = idx & (n - 1);
                let mut s = fa3[slot] + (v % NTT_P3);
                if s >= NTT_P3 {
                    s -= NTT_P3;
                }
                fa3[slot] = s;
            }
            for (idx, &v) in b.iter().enumerate() {
                let slot = idx & (n - 1);
                let mut s = fb3[slot] + (v % NTT_P3);
                if s >= NTT_P3 {
                    s -= NTT_P3;
                }
                fb3[slot] = s;
            }
            self.t3
                .ntt_in_place(&mut fa3, false, &mut op_fmul, &mut op_fadd);
            self.t3
                .ntt_in_place(&mut fb3, false, &mut op_fmul, &mut op_fadd);
            for i in 0..n {
                fa3[i] = mul_mod_u64(fa3[i], fb3[i], NTT_P3);
            }
            op_fmul += n as u64;
            self.t3
                .ntt_in_place(&mut fa3, true, &mut op_fmul, &mut op_fadd);

            let p1_u128 = NTT_P1 as u128;
            let p1p2_mod_p = ((NTT_P1 as u128 * NTT_P2 as u128) % p_u128) as u64;
            for i in 0..out_len {
                let r1 = fa1[i];
                let r2 = fa2[i];
                let r3 = fa3[i];
                let r1_mod2 = r1 % NTT_P2;
                let d12 = if r2 >= r1_mod2 {
                    r2 - r1_mod2
                } else {
                    NTT_P2 + r2 - r1_mod2
                };
                let t2 = mul_mod_u64(d12, INV_P1_MOD_P2, NTT_P2);
                let x12 = (r1 as u128) + p1_u128 * (t2 as u128);
                let x12_mod3 = (x12 % (NTT_P3 as u128)) as u64;
                let d123 = if r3 >= x12_mod3 {
                    r3 - x12_mod3
                } else {
                    NTT_P3 + r3 - x12_mod3
                };
                let t3 = mul_mod_u64(d123, INV_P1P2_MOD_P3, NTT_P3);
                let val_mod_p = ((x12 % p_u128) + (p1p2_mod_p as u128) * (t3 as u128)) % p_u128;
                res[i] = val_mod_p as u64;
            }
            op_fmul += (4 * out_len) as u64;
            op_fadd += (3 * out_len) as u64;
        }

        k.charge(OpCounter {
            fmul: op_fmul,
            fsqr: 0,
            fadd: op_fadd,
            finv: 0,
        });
        res
    }

    pub fn poly_mul(&self, k: &Fp, a: &DPoly, b: &DPoly) -> DPoly {
        if a.is_zero() || b.is_zero() {
            return DPoly::zero();
        }
        if a.c.len().min(b.c.len()) < SCALED_NTT_MUL_THRESHOLD {
            return k.dpoly_mul(a, b);
        }
        let out_len = a.c.len() + b.c.len() - 1;
        let n = out_len.next_power_of_two();
        DPoly::from_vec(self.convolve_cyclic_len(k, &a.c, &b.c, n, out_len))
    }

    pub fn series_inv(&self, k: &Fp, f: &[u64], m: usize) -> Vec<u64> {
        debug_assert!(m >= 1 && !f.is_empty() && f[0] == 1);
        let mut h = vec![1u64];
        let mut cur_len = 1usize;
        while cur_len < m {
            let next_len = (cur_len * 2).min(m);
            let f_trunc_len = next_len.min(f.len());
            let f_poly = DPoly::from_vec(f[..f_trunc_len].to_vec());
            let h_poly = DPoly::from_vec(h.clone());
            let fh = self.poly_mul(k, &f_poly, &h_poly);
            let mut two_minus_fh = vec![0u64; next_len];
            two_minus_fh[0] = if 2 >= k.p { 2 % k.p } else { 2 };
            for (i, slot) in two_minus_fh.iter_mut().enumerate().take(next_len) {
                let c = fh.c.get(i).copied().unwrap_or(0);
                *slot = k.sub(*slot, c);
            }
            let next_h = self.poly_mul(k, &h_poly, &DPoly::from_vec(two_minus_fh));
            h = vec![0u64; next_len];
            for (i, slot) in h.iter_mut().enumerate().take(next_len) {
                *slot = next_h.c.get(i).copied().unwrap_or(0);
            }
            cur_len = next_len;
        }
        h
    }

    pub fn poly_rem_cyclic_monic(&self, k: &Fp, a: &DPoly, b: &DPoly) -> DPoly {
        if a.is_zero() || a.deg() < b.deg() {
            return a.clone();
        }
        let db = b.deg();
        if db == 0 {
            return DPoly::zero();
        }
        let da = a.deg();
        let q_len = da - db + 1;
        if db < SCALED_NTT_DIV_THRESHOLD || q_len < SCALED_NTT_DIV_THRESHOLD {
            return k.dpoly_rem_monic(a, b);
        }

        let mut rev_a = vec![0u64; q_len];
        for (i, slot) in rev_a.iter_mut().enumerate() {
            *slot = a.c[da - i];
        }
        let rb_len = q_len.min(db + 1);
        let mut rev_b = vec![0u64; rb_len];
        for (i, slot) in rev_b.iter_mut().enumerate() {
            *slot = b.c[db - i];
        }
        let inv_rev_b = self.series_inv(k, &rev_b, q_len);
        let rev_q_full = self.poly_mul(k, &DPoly::from_vec(rev_a), &DPoly::from_vec(inv_rev_b));
        let mut q_coeffs = vec![0u64; q_len];
        for i in 0..q_len {
            q_coeffs[q_len - 1 - i] = rev_q_full.c.get(i).copied().unwrap_or(0);
        }

        let l_cyc = db.next_power_of_two();
        let bq_cyc = if l_cyc >= SCALED_NTT_MUL_THRESHOLD {
            self.convolve_cyclic_len(k, &b.c, &q_coeffs, l_cyc, db)
        } else {
            let prod = self.poly_mul(k, b, &DPoly::from_vec(q_coeffs));
            let mut r = vec![0u64; db];
            for (i, slot) in r.iter_mut().enumerate() {
                *slot = k.sub(a.c[i], prod.c.get(i).copied().unwrap_or(0));
            }
            return DPoly::from_vec(r);
        };

        let mut r = vec![0u64; db];
        for (i, slot) in r.iter_mut().enumerate().take(db) {
            let mut a_fold = a.c[i];
            let mut idx = i + l_cyc;
            while idx <= da {
                a_fold = k.add(a_fold, a.c[idx]);
                idx += l_cyc;
            }
            *slot = k.sub(a_fold, bq_cyc[i]);
        }
        DPoly::from_vec(r)
    }
}

#[derive(Clone, Debug)]
pub struct ScaledNttProductTree {
    pub p_fb: DPoly,
    pub num_roots: usize,
    pub setup_ops: OpCounter,
    pub engine: ScaledNttEngine,
}

impl ScaledNttProductTree {
    pub fn build_from_roots(
        k: &Fp,
        roots: &[u64],
        max_batch_deg: usize,
        force_3prime: bool,
    ) -> Self {
        let ops0 = k.ops();
        let max_len = (roots.len() + max_batch_deg + 16).next_power_of_two();
        let max_log2 = max_len.trailing_zeros() as usize;
        let engine = ScaledNttEngine::new(max_log2, force_3prime, k);

        let leaves: Vec<DPoly> = roots
            .iter()
            .map(|&x| DPoly::from_vec(vec![k.neg(x), 1]))
            .collect();
        let p_fb = if leaves.is_empty() {
            DPoly::one()
        } else {
            let mut cur = leaves;
            while cur.len() > 1 {
                let mut next = Vec::with_capacity(cur.len().div_ceil(2));
                let mut i = 0;
                while i + 1 < cur.len() {
                    next.push(engine.poly_mul(k, &cur[i], &cur[i + 1]));
                    i += 2;
                }
                if i < cur.len() {
                    next.push(cur[i].clone());
                }
                cur = next;
            }
            cur.into_iter().next().unwrap()
        };
        let setup_ops = k.ops().delta_since(ops0);
        Self {
            p_fb,
            num_roots: roots.len(),
            setup_ops,
            engine,
        }
    }

    pub fn build_odd_full(
        curve: &CurveG,
        fb: &FactorBase1,
        max_batch_m: usize,
        force_3prime: bool,
    ) -> Self {
        let mut roots = Vec::with_capacity(fb.all_places.len() + 4);
        for pl in &fb.all_places {
            roots.push(pl.x);
        }
        for (x, &is_w) in fb.is_weierstrass_x.iter().enumerate() {
            if is_w {
                roots.push(x as u64);
            }
        }
        Self::build_from_roots(&curve.k, &roots, max_batch_m * curve.genus, force_3prime)
    }

    pub fn batch_remainders(&self, k: &Fp, polys: &[Poly]) -> Vec<Poly> {
        let m = polys.len();
        if m == 0 {
            return Vec::new();
        }
        if m == 1 {
            let r = self
                .engine
                .poly_rem_cyclic_monic(k, &self.p_fb, &DPoly::from_poly(&polys[0]));
            return vec![r.to_poly()];
        }

        let mut levels: Vec<Vec<DPoly>> = Vec::new();
        let leaves: Vec<DPoly> = polys.iter().map(DPoly::from_poly).collect();
        levels.push(leaves);
        while levels.last().unwrap().len() > 1 {
            let prev = levels.last().unwrap();
            let mut next = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < prev.len() {
                next.push(self.engine.poly_mul(k, &prev[i], &prev[i + 1]));
                i += 2;
            }
            if i < prev.len() {
                next.push(prev[i].clone());
            }
            levels.push(next);
        }

        let root_u = &levels.last().unwrap()[0];
        let mut rems = vec![self.engine.poly_rem_cyclic_monic(k, &self.p_fb, root_u)];

        for lvl in (0..levels.len() - 1).rev() {
            let nodes = &levels[lvl];
            let mut next_rems = Vec::with_capacity(nodes.len());
            for (parent_idx, parent_rem) in rems.iter().enumerate() {
                let left = 2 * parent_idx;
                let right = left + 1;
                next_rems.push(
                    self.engine
                        .poly_rem_cyclic_monic(k, parent_rem, &nodes[left]),
                );
                if right < nodes.len() {
                    next_rems.push(
                        self.engine
                            .poly_rem_cyclic_monic(k, parent_rem, &nodes[right]),
                    );
                }
            }
            rems = next_rems;
        }
        rems.into_iter().map(|r| r.to_poly()).collect()
    }
}

pub fn scaled_ntt_batch_split_odd(
    curve: &CurveG,
    fb: &FactorBase1,
    tree: &ScaledNttProductTree,
    divs: &[(Poly, Poly)],
    allow_quad_2lp: bool,
    rng: &mut Prng,
) -> (Vec<(BatchClass, Option<SplitDecomposition>)>, OpCounter) {
    let k = &curve.k;
    let ops0 = k.ops();
    let us: Vec<Poly> = divs.iter().map(|(u, _)| k.poly_make_monic(u)).collect();
    let rems = tree.batch_remainders(k, &us);
    let out = classify_odd_from_remainders(curve, fb, divs, &us, &rems, allow_quad_2lp, rng);
    (out, k.ops().delta_since(ops0))
}
