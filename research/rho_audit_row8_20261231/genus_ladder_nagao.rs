//! A genus-generic Nagao-style group law for the row-8 phase-2 measurement
//! (study `research/rho_audit_row8_20261231`, `PROTOCOL_PHASE2.md` §1).
//!
//! [`NagaoJ`] adds reduced Mumford divisors on `y² = f(x)`, `deg f = 2g + 1`,
//! `h = 0`, at **every** genus the crate supports, in the same [`JDiv`]
//! representation as [`JCurve::cantor`] and with exactly the same results.
//! Every multiplication and inversion is tallied as it is executed, so the
//! counts are exact.
//!
//! It is the genus-generic form of the scheme [`FastJ`] implements at genus 3
//! and 4 (`genus_ladder_fastgroup.rs`), which stops at genus 4 because one
//! folded reduction step stops sufficing at genus 5.  Generic addition of
//! `(u₁, v₁)` and `(u₂, v₂)` of degree `g` with `gcd(u₁, u₂) = 1`:
//!
//! 1. `s ≡ (v₂ − v₁)/u₁ (mod u₂)` from the `g × g` linear system whose
//!    columns are `x^j u₁ mod u₂`, by division-free Gaussian elimination with
//!    row pivoting and a projective back substitution: **no extended gcd**,
//!    and one inversion for the whole solve.
//! 2. One reduction step folded into the composition: with `l = s u₁`,
//!    `w = v₁ + l` and `k = (f − v₁²)/u₁` (only `k_g` and `k_{g+1}` are
//!    needed), `u′ = −(s (l + 2 v₁) − k)/u₂` has degree `2g − 2`, and
//!    `v′ = −(w mod u′)`.  Cantor instead forms `u₁u₂` of degree `2g`.
//! 3. The remaining Cantor reduction steps `u ← (f − v²)/u` (monic),
//!    `v ← −v mod u`, computing only those coefficients of `f − v²` that the
//!    exact quotient needs, where `JCurve::reduce` forms the whole product
//!    and runs a full `divrem`.
//!
//! Degenerate inputs (an identity operand, `deg u < g`, `u₁ = u₂` — doubling
//! included, `v₁ = v₂`, a vanishing pivot, `s_{g−1} = 0`, a vanishing leading
//! coefficient, any off-pattern degree) are delegated to [`JCurve::cantor`]
//! and their field work is tallied separately.
//!
//! Sources relied on (algorithmic ideas only; no published operation count is
//! reproduced or checked here): Cantor 1987; Nagao 2000 (divisor arithmetic
//! at genus > 2 by polynomial remainder sequences); Harley, Lange 2005,
//! Pelzl–Wollinger–Guajardo–Paar 2003 (explicit low-genus forms, as
//! implemented by `FastJ`).  The papers were not available offline in this
//! session.

use std::cell::Cell;

use super::genus_ladder::{JCurve, JDiv};

/// Coefficient capacity: the largest intermediate is `f − v²` of degree
/// `4g − 6` at genus `g ≤ 16`.
const MX: usize = 72;
/// Linear-system capacity (`g` rows, `g + 1` columns).
const MG: usize = 17;

/// Exact operation tallies of a [`NagaoJ`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct NagaoTally {
    /// Additions completed on the fast path.
    pub fast_ops: u64,
    /// `F_p` multiplications of the fast path (aborted attempts included).
    pub fast_mul: u64,
    /// `F_p` inversions of the fast path (aborted attempts included).
    pub fast_inv: u64,
    /// Operations delegated to `JCurve::cantor` (degenerate inputs).
    pub fallback_ops: u64,
    pub fallback_mul: u64,
    pub fallback_inv: u64,
    /// Operations with an identity operand (no field work of its own).
    pub trivial_ops: u64,
    /// Reduction-loop iterations after the folded one (`PROTOCOL_PHASE2` §1.3).
    pub reduce_iters: u64,
}

/// The genus-generic law of one curve.
pub struct NagaoJ {
    curve: JCurve,
    p: u64,
    g: usize,
    f: [u64; MX],
    mul: Cell<u64>,
    inv: Cell<u64>,
    fast_ops: Cell<u64>,
    fb_ops: Cell<u64>,
    fb_mul: Cell<u64>,
    fb_inv: Cell<u64>,
    triv: Cell<u64>,
    red_iters: Cell<u64>,
}

impl NagaoJ {
    /// Any genus `JCurve::new` accepts, `deg f = 2g + 1`.
    pub fn new(p: u64, genus: u32, f: &[u64]) -> Result<NagaoJ, String> {
        let curve = JCurve::new(p, genus, f)?;
        let g = genus as usize;
        if 4 * g + 2 >= MX || g + 1 >= MG {
            return Err(format!("NagaoJ: genus {genus} exceeds the scratch capacity"));
        }
        let mut fa = [0u64; MX];
        fa[..f.len()].copy_from_slice(f);
        Ok(NagaoJ {
            curve,
            p,
            g,
            f: fa,
            mul: Cell::new(0),
            inv: Cell::new(0),
            fast_ops: Cell::new(0),
            fb_ops: Cell::new(0),
            fb_mul: Cell::new(0),
            fb_inv: Cell::new(0),
            triv: Cell::new(0),
            red_iters: Cell::new(0),
        })
    }

    /// The reference curve (Cantor), for comparison and for the fallback.
    pub fn curve(&self) -> &JCurve {
        &self.curve
    }

    pub fn tally(&self) -> NagaoTally {
        NagaoTally {
            fast_ops: self.fast_ops.get(),
            fast_mul: self.mul.get(),
            fast_inv: self.inv.get(),
            fallback_ops: self.fb_ops.get(),
            fallback_mul: self.fb_mul.get(),
            fallback_inv: self.fb_inv.get(),
            trivial_ops: self.triv.get(),
            reduce_iters: self.red_iters.get(),
        }
    }

    pub fn reset_tally(&self) {
        for c in [
            &self.mul,
            &self.inv,
            &self.fast_ops,
            &self.fb_ops,
            &self.fb_mul,
            &self.fb_inv,
            &self.triv,
            &self.red_iters,
        ] {
            c.set(0);
        }
    }

    // ── counted field arithmetic ────────────────────────────────────────

    #[inline(always)]
    fn mm(&self, a: u64, b: u64) -> u64 {
        self.mul.set(self.mul.get() + 1);
        a * b % self.p
    }
    #[inline(always)]
    fn ad(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }
    #[inline(always)]
    fn sb(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }
    #[inline(always)]
    fn ng(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    /// One counted inversion (extended Euclid, as `JCurve` does), `a ≠ 0`.
    fn inverse(&self, a: u64) -> u64 {
        debug_assert!(a != 0 && a < self.p);
        self.inv.set(self.inv.get() + 1);
        let (mut r0, mut r1) = (self.p as i64, a as i64);
        let (mut t0, mut t1) = (0i64, 1i64);
        while r1 != 0 {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q * t1);
        }
        t0.rem_euclid(self.p as i64) as u64
    }

    /// Schoolbook product `out[0 .. na + nb - 1] = a · b`.
    fn pmul(&self, a: &[u64], b: &[u64], out: &mut [u64]) {
        for o in out.iter_mut().take(a.len() + b.len() - 1) {
            *o = 0;
        }
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                if bj == 0 {
                    continue;
                }
                let t = self.mm(ai, bj);
                out[i + j] = self.ad(out[i + j], t);
            }
        }
    }

    // ── fallback ────────────────────────────────────────────────────────

    fn fallback(&self, a: JDiv, b: JDiv) -> JDiv {
        if a.is_identity() || b.is_identity() {
            self.triv.set(self.triv.get() + 1);
            return self.curve.cantor(a, b);
        }
        let (m0, i0) = (self.curve.fmul(), self.curve.finv());
        let d = self.curve.cantor(a, b);
        self.fb_ops.set(self.fb_ops.get() + 1);
        self.fb_mul.set(self.fb_mul.get() + self.curve.fmul() - m0);
        self.fb_inv.set(self.fb_inv.get() + self.curve.finv() - i0);
        d
    }

    // ── the law ─────────────────────────────────────────────────────────

    /// `a + b`, equal to `JCurve::cantor(a, b)` for every input.
    pub fn add(&self, a: JDiv, b: JDiv) -> JDiv {
        let g = self.g;
        if a.is_identity() || b.is_identity() {
            self.triv.set(self.triv.get() + 1);
            return self.curve.cantor(a, b);
        }
        if a.deg as usize != g || b.deg as usize != g {
            return self.fallback(a, b);
        }
        let (mut u1, mut v1, mut u2, mut v2) = ([0u64; MX], [0u64; MX], [0u64; MX], [0u64; MX]);
        for i in 0..g {
            u1[i] = u64::from(a.u[i]);
            v1[i] = u64::from(a.v[i]);
            u2[i] = u64::from(b.u[i]);
            v2[i] = u64::from(b.v[i]);
        }
        // u₁ = u₂ (doubling and a = −b included) and v₁ = v₂ are degenerate.
        if (0..g).all(|i| u1[i] == u2[i]) || (0..g).all(|i| v1[i] == v2[i]) {
            return self.fallback(a, b);
        }

        // ── 1. s with s·u₁ ≡ v₂ − v₁ (mod u₂) ──────────────────────────
        let mut m = [[0u64; MG]; MG];
        for i in 0..g {
            m[i][g] = self.sb(v2[i], v1[i]);
        }
        // column j: xʲ u₁ mod u₂, from x⁰ u₁ mod u₂ = u₁ − u₂
        let mut col = [0u64; MX];
        for i in 0..g {
            col[i] = self.sb(u1[i], u2[i]);
        }
        for j in 0..g {
            for i in 0..g {
                m[i][j] = col[i];
            }
            if j + 1 < g {
                let top = col[g - 1];
                let mut nc = [0u64; MX];
                nc[0] = self.ng(self.mm(top, u2[0]));
                for i in 1..g {
                    nc[i] = self.sb(col[i - 1], self.mm(top, u2[i]));
                }
                col = nc;
            }
        }
        // division-free elimination with row pivoting
        for k in 0..g {
            let Some(pr) = (k..g).find(|&i| m[i][k] != 0) else {
                return self.fallback(a, b);
            };
            m.swap(k, pr);
            let dk = m[k][k];
            for i in k + 1..g {
                let aik = m[i][k];
                for j in k + 1..=g {
                    let t1 = self.mm(dk, m[i][j]);
                    let t2 = self.mm(aik, m[k][j]);
                    m[i][j] = self.sb(t1, t2);
                }
                m[i][k] = 0;
            }
        }
        // projective back substitution: n = r·s, r = the product of the pivots
        let mut n = [0u64; MX];
        n[g - 1] = m[g - 1][g];
        let mut dprod = m[g - 1][g - 1];
        for k in (0..g - 1).rev() {
            let mut acc = self.mm(m[k][g], dprod);
            for j in k + 1..g {
                acc = self.sb(acc, self.mm(m[k][j], n[j]));
            }
            for nj in n.iter_mut().take(g).skip(k + 1) {
                *nj = self.mm(*nj, m[k][k]);
            }
            n[k] = acc;
            dprod = self.mm(dprod, m[k][k]);
        }
        if dprod == 0 {
            return self.fallback(a, b);
        }
        let rinv = self.inverse(dprod);
        let mut s = [0u64; MX];
        for i in 0..g {
            s[i] = self.mm(n[i], rinv);
        }
        let sig = s[g - 1];
        if sig == 0 {
            return self.fallback(a, b);
        }

        // ── 2. the composition with one reduction step folded in ───────
        // l = s·u₁, degree 2g − 1 (u₁ monic)
        let mut l = [0u64; MX];
        {
            let mut tmp = [0u64; MX];
            self.pmul(&s[..g], &u1[..g], &mut tmp[..2 * g - 1]);
            l[..2 * g - 1].copy_from_slice(&tmp[..2 * g - 1]);
            for i in 0..g {
                l[g + i] = self.ad(l[g + i], s[i]);
            }
        }
        // w = v₁ + l (the composed v), mt = l + 2v₁
        let mut w = l;
        let mut mt = l;
        for i in 0..g {
            w[i] = self.ad(w[i], v1[i]);
            mt[i] = self.ad(self.ad(mt[i], v1[i]), v1[i]);
        }
        // P = s·mt, degrees 0 ..= 3g − 2
        let mut pp = [0u64; MX];
        self.pmul(&s[..g], &mt[..2 * g], &mut pp[..3 * g - 1]);
        // the numerator P − k at degrees g ..= 3g − 2 (k = (f − v₁²)/u₁,
        // of degree g + 1; only its top two coefficients reach this range)
        let kg1 = self.f[2 * g + 1];
        let kg = {
            let t = if kg1 == 1 {
                u1[g - 1]
            } else {
                self.mm(u1[g - 1], kg1)
            };
            self.sb(self.f[2 * g], t)
        };
        let mut nd = [0u64; MX];
        for i in 0..=2 * g - 2 {
            nd[i] = pp[g + i];
        }
        nd[0] = self.sb(nd[0], kg);
        nd[1] = self.sb(nd[1], kg1);
        // exact quotient by the monic u₂, degree 2g − 2
        let mut q = [0u64; MX];
        for i in (0..=2 * g - 2).rev() {
            let mut acc = nd[i];
            for j in 0..g {
                let idx = g + i - j;
                if idx <= 2 * g - 2 {
                    acc = self.sb(acc, self.mm(u2[j], q[idx]));
                }
            }
            q[i] = acc;
        }
        // u′ = q / σ², σ = s_{g−1}: the leading coefficient of q is σ²
        let sig2 = self.mm(sig, sig);
        let isig2 = self.inverse(sig2);
        let mut du = 2 * g - 2;
        let mut u = [0u64; MX];
        for i in 0..du {
            u[i] = self.mm(q[i], isig2);
        }
        // v′ = −(w mod u′), w of degree 2g − 1
        for t in (du..=2 * g - 1).rev() {
            let c = w[t];
            if c != 0 {
                for j in 0..du {
                    w[t - du + j] = self.sb(w[t - du + j], self.mm(c, u[j]));
                }
            }
            w[t] = 0;
        }
        let mut v = [0u64; MX];
        for i in 0..du {
            v[i] = self.ng(w[i]);
        }

        // ── 3. the remaining reduction steps ───────────────────────────
        while du > g {
            self.red_iters.set(self.red_iters.get() + 1);
            let dv = du - 1;
            let dmax = (2 * g + 1).max(2 * dv);
            let dq = dmax - du;
            if dq >= du || dq >= MX {
                return self.fallback(a, b);
            }
            // (f − v²) at degrees du ..= dmax only
            let mut nn = [0u64; MX];
            for t in du..=dmax {
                let mut sq = 0u64;
                if t <= 2 * dv {
                    let lo = t.saturating_sub(dv);
                    for i in lo..=t / 2 {
                        let j = t - i;
                        if v[i] == 0 || v[j] == 0 {
                            continue;
                        }
                        let pr = self.mm(v[i], v[j]);
                        sq = self.ad(sq, pr);
                        if i < j {
                            sq = self.ad(sq, pr);
                        }
                    }
                }
                let ft = if t <= 2 * g + 1 { self.f[t] } else { 0 };
                nn[t - du] = self.sb(ft, sq);
            }
            // exact quotient by the monic u, degree dq
            let mut q2 = [0u64; MX];
            for i in (0..=dq).rev() {
                let mut acc = nn[i];
                for j in 0..du {
                    let idx = du + i - j;
                    if idx <= dq {
                        acc = self.sb(acc, self.mm(u[j], q2[idx]));
                    }
                }
                q2[i] = acc;
            }
            let lead = q2[dq];
            if lead == 0 {
                return self.fallback(a, b);
            }
            if lead != 1 {
                let il = self.inverse(lead);
                for qi in q2.iter_mut().take(dq) {
                    *qi = self.mm(*qi, il);
                }
            }
            // v ← −(v mod u_new)
            for t in (dq..=dv).rev() {
                let c = v[t];
                if c != 0 {
                    for j in 0..dq {
                        v[t - dq + j] = self.sb(v[t - dq + j], self.mm(c, q2[j]));
                    }
                }
                v[t] = 0;
            }
            for vi in v.iter_mut().take(dq) {
                *vi = self.ng(*vi);
            }
            u = [0u64; MX];
            u[..dq].copy_from_slice(&q2[..dq]);
            du = dq;
        }
        if du != g {
            return self.fallback(a, b);
        }
        let mut d = JDiv {
            deg: g as u8,
            ..JDiv::IDENTITY
        };
        for i in 0..g {
            d.u[i] = u[i] as u32;
            d.v[i] = v[i] as u32;
        }
        self.fast_ops.set(self.fast_ops.get() + 1);
        d
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::genus_ladder::random_f;

    fn mix64(mut z: u64) -> u64 {
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Control C1 of `research/rho_audit_row8_20261231/PROTOCOL_PHASE2.md`:
    /// the law returns exactly Cantor's divisor, on random generic pairs and
    /// on the degenerate battery.
    #[test]
    fn nagao_is_cantor() {
        for g in [3u32, 6, 8] {
            let p = 31u64;
            let mut cseed = 3u64;
            let nj = loop {
                match NagaoJ::new(p, g, &random_f(p, g, cseed)) {
                    Ok(nj) => break nj,
                    Err(_) => cseed += 1,
                }
            };
            let c = nj.curve();
            let mut st = 0xC1C1_0000u64 ^ cseed;
            let d0 = c.random_divisor(&mut st);
            let mut fast = 0u64;
            for _ in 0..400 {
                st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                let x = c.mul_ltr(d0, mix64(st) | 1);
                st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                let y = c.mul_ltr(d0, mix64(st) | 1);
                let before = nj.tally().fast_ops;
                assert_eq!(nj.add(x, y), c.cantor(x, y), "genus {g} generic pair");
                fast += nj.tally().fast_ops - before;
            }
            assert!(fast > 300, "genus {g}: only {fast} of 400 took the fast path");
            let d = c.mul_ltr(d0, 12345);
            let nd = c.negate(d);
            for (x, y) in [
                (JDiv::IDENTITY, d),
                (d, JDiv::IDENTITY),
                (d, nd),
                (d, d),
                (nd, nd),
            ] {
                assert_eq!(nj.add(x, y), c.cantor(x, y), "genus {g} degenerate pair");
            }
            for k in 1..5u64 {
                for mlt in 1..5u64 {
                    let x = c.mul_ltr(d0, k);
                    let y = c.mul_ltr(d0, mlt);
                    assert_eq!(nj.add(x, y), c.cantor(x, y), "genus {g} small pair");
                }
            }
        }
    }
}
