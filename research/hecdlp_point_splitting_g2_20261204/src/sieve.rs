//! Lead G2-L3: Nagao Cubic-Residual Function Pencil Sieve
//! `R_t(x) = (f_5(x) - (v(x) + t*u(x))^2) / u(x)` (`deg R_t = 3`).
//!
//! Zero group operations in the factor-base relation phase; Montgomery batch
//! inversion over the factor base; algebraic Vieta extraction of `0LP`, `1LP`,
//! and `2LP` cofactors from `(e_1, e_2)` without polynomial factoring; and
//! two-row coordinate-only target individual-log bridging.

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, FieldTables, OpCount, Rng64,
};
use crate::linalg::{FactorBase, PlaceClass, RawRelation};

const NONE_IDX: u32 = u32::MAX;

#[derive(Clone, Copy)]
struct HitNode {
    t: u32,
    x: u32,
    y: u32,
    next: u32,
}

/// Reusable `O(p)` bucket table for sieving `t in F_p`.
pub struct SieveWorkspace {
    p: u64,
    head: Vec<u32>,
    cnt: Vec<u8>,
    nodes: Vec<HitNode>,
}

impl SieveWorkspace {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            head: vec![NONE_IDX; p as usize],
            cnt: vec![0u8; p as usize],
            nodes: Vec::with_capacity((p as usize) * 2),
        }
    }

    #[inline]
    fn record_hit(
        &mut self,
        t: u64,
        x: u64,
        y: u64,
        thr: u8,
        cands: &mut Vec<u32>,
        ops: &mut OpCount,
    ) {
        // Charge 3 additions per sieve update (increment, link, reset), matching genus_ladder_sieve.
        ops.fadd += 3;
        let ti = t as usize;
        let idx = self.nodes.len() as u32;
        self.nodes.push(HitNode {
            t: t as u32,
            x: x as u32,
            y: y as u32,
            next: self.head[ti],
        });
        self.head[ti] = idx;
        let c = &mut self.cnt[ti];
        *c += 1;
        if *c == thr {
            cands.push(t as u32);
        }
    }

    #[inline]
    fn clear(&mut self) {
        for node in &self.nodes {
            let ti = node.t as usize;
            self.head[ti] = NONE_IDX;
            self.cnt[ti] = 0;
        }
        self.nodes.clear();
    }
}

/// Degree-2 Mumford pair `(u, v)` (`u(x) = x^2 + u1*x + u0`, `v(x) = v1*x + v0`)
/// together with top cubic-quotient coefficients `(q2, q1)` of `R_0 = (f_5 - v^2) / u`.
#[derive(Clone, Copy, Debug)]
pub struct SieveFamilyG2 {
    pub u0: u64,
    pub u1: u64,
    pub v0: u64,
    pub v1: u64,
    pub q2: u64,
    pub q1: u64,
}

impl SieveFamilyG2 {
    pub fn from_divisor(curve: &CurveG2, d: &DivisorG2, ops: &mut OpCount) -> Option<Self> {
        if d.deg != 2 {
            return None;
        }
        let p = curve.p;
        let (u0, u1) = (d.u[0], d.u[1]);
        let (v0, v1) = (d.v[0], d.v[1]);
        let q2 = fsub(p, curve.f[4], u1, ops);
        let q1 = fsub(p, fsub(p, curve.f[3], u0, ops), fmul(p, u1, q2, ops), ops);
        Some(Self {
            u0,
            u1,
            v0,
            v1,
            q2,
            q1,
        })
    }

    pub fn from_two_points(
        curve: &CurveG2,
        xa: u64,
        ya: u64,
        xb: u64,
        yb: u64,
        ops: &mut OpCount,
    ) -> Option<Self> {
        if xa == xb {
            return None;
        }
        let p = curve.p;
        let u1 = fneg(p, fadd(p, xa, xb, ops), ops);
        let u0 = fmul(p, xa, xb, ops);
        let inv_dx = finv(p, fsub(p, xa, xb, ops), ops);
        let v1 = fmul(p, fsub(p, ya, yb, ops), inv_dx, ops);
        let v0 = fsub(p, ya, fmul(p, v1, xa, ops), ops);
        let q2 = fsub(p, curve.f[4], u1, ops);
        let q1 = fsub(p, fsub(p, curve.f[3], u0, ops), fmul(p, u1, q2, ops), ops);
        Some(Self {
            u0,
            u1,
            v0,
            v1,
            q2,
            q1,
        })
    }

    #[inline]
    fn eval_vt(&self, p: u64, t: u64, x: u64, ops: &mut OpCount) -> u64 {
        let ux = fadd(p, fmul(p, fadd(p, x, self.u1, ops), x, ops), self.u0, ops);
        let vx = fadd(p, fmul(p, self.v1, x, ops), self.v0, ops);
        fadd(p, vx, fmul(p, t, ux, ops), ops)
    }
}

/// Sieve one family `fam` against `sieve_abscissae = [(x, canon_y)]` (`y > 0`),
/// extracting all `t in F_p` with `<= max_lp` large primes (`max_lp <= 2`) via Vieta.
#[allow(clippy::too_many_arguments)]
pub fn sieve_family_relations(
    fam: &SieveFamilyG2,
    gen_places: &[PlaceClass],
    t_coeff: u64,
    rhs: u64,
    sieve_abscissae: &[(u64, u64)],
    fb: &FactorBase,
    tables: &FieldTables,
    max_lp: usize,
    ws: &mut SieveWorkspace,
    out_rels: &mut Vec<RawRelation>,
    max_emit: usize,
    ops: &mut OpCount,
) {
    assert!(max_lp <= 2);
    let p = ws.p;
    let thr = (3 - max_lp) as u8;
    ws.clear();

    let m = sieve_abscissae.len();
    let mut active_pts: Vec<(u64, u64)> = Vec::with_capacity(m);
    let mut u_vals: Vec<u64> = Vec::with_capacity(m);
    let mut v_vals: Vec<u64> = Vec::with_capacity(m);

    for &(x, y) in sieve_abscissae {
        let ux = fadd(p, fmul(p, fadd(p, x, fam.u1, ops), x, ops), fam.u0, ops);
        if ux == 0 {
            continue;
        }
        let vx = fadd(p, fmul(p, fam.v1, x, ops), fam.v0, ops);
        active_pts.push((x, y));
        u_vals.push(ux);
        v_vals.push(vx);
    }

    let mut u_invs = vec![0u64; u_vals.len()];
    batch_inv(p, &u_vals, &mut u_invs, ops);

    let mut cands: Vec<u32> = Vec::new();
    for i in 0..active_pts.len() {
        let (x, y) = active_pts[i];
        let u_inv = u_invs[i];
        let vx = v_vals[i];
        // t_+ = (y - v(x)) / u(x), t_- = (-y - v(x)) / u(x)
        let tp = fmul(p, fsub(p, y, vx, ops), u_inv, ops);
        let tm = fneg(p, fmul(p, fadd(p, y, vx, ops), u_inv, ops), ops);
        ws.record_hit(tp, x, y, thr, &mut cands, ops);
        if tm != tp {
            ws.record_hit(tm, x, p - y, thr, &mut cands, ops);
        }
    }

    let mut emitted = 0usize;
    for &t_u32 in &cands {
        if emitted >= max_emit {
            break;
        }
        let t = t_u32 as u64;
        let nh = ws.cnt[t as usize] as usize;
        if nh > 3 {
            continue;
        }
        let nl = 3 - nh;

        let mut places: Vec<PlaceClass> = Vec::with_capacity(gen_places.len() + 3);
        places.extend_from_slice(gen_places);

        let mut base_xs = [0u64; 3];
        let mut cur = ws.head[t as usize];
        let mut idx = 0usize;
        while cur != NONE_IDX {
            let node = ws.nodes[cur as usize];
            base_xs[idx] = node.x as u64;
            places.push(fb.classify_point(node.x as u64, node.y as u64, ops));
            idx += 1;
            cur = node.next;
        }

        if nl == 1 {
            // Vieta e1 = r1 + r2 + r3 = t^2 - q2
            let t_sq = fsqr(p, t, ops);
            let e1 = fsub(p, t_sq, fam.q2, ops);
            let sum_hits = fadd(p, base_xs[0], base_xs[1], ops);
            let r3 = fsub(p, e1, sum_hits, ops);
            let y3 = fam.eval_vt(p, t, r3, ops);
            places.push(fb.classify_point(r3, y3, ops));
        } else if nl == 2 {
            // Vieta e1 = t^2 - q2, e2 = q1 - 2*t*v1 - t^2*u1
            let t_sq = fsqr(p, t, ops);
            let e1 = fsub(p, t_sq, fam.q2, ops);
            let s = fsub(p, e1, base_xs[0], ops);
            let two_t_v1 = fdbl(p, fmul(p, t, fam.v1, ops), ops);
            let t2_u1 = fmul(p, t_sq, fam.u1, ops);
            let e2 = fsub(p, fsub(p, fam.q1, two_t_v1, ops), t2_u1, ops);
            let p23 = fsub(p, e2, fmul(p, base_xs[0], s, ops), ops);
            let disc = fsub(p, fsqr(p, s, ops), fdbl(p, fdbl(p, p23, ops), ops), ops);
            let chi = tables.chi[disc as usize];
            if chi < 0 {
                continue;
            }
            let (r2, r3) = if chi == 0 {
                let root = fmul(p, s, tables.inv2, ops);
                (root, root)
            } else {
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let r2 = fmul(p, fadd(p, s, sd, ops), tables.inv2, ops);
                let r3 = fsub(p, s, r2, ops);
                (r2, r3)
            };
            let y2 = fam.eval_vt(p, t, r2, ops);
            let y3 = fam.eval_vt(p, t, r3, ops);
            places.push(fb.classify_point(r2, y2, ops));
            places.push(fb.classify_point(r3, y3, ops));
        }

        if let Some(rel) = RawRelation::from_classified(fb.r, &places, t_coeff, rhs, max_lp, ops) {
            out_rels.push(rel);
            emitted += 1;
        }
    }
}

/// Collect homogeneous factor-base relations + two-row Generator & Target bridges via Nagao Pencil Sieve.
#[allow(clippy::too_many_arguments)]
pub fn collect_nagao_sieve_relations(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    fb: &FactorBase,
    tables: &FieldTables,
    max_lp: usize,
    target_rel_count: usize,
    rng: &mut Rng64,
    sieve_ops: &mut OpCount,
    bridge_group_steps: &mut u64,
) -> Result<(Vec<RawRelation>, u64), String> {
    let p = curve.p;
    let r = fb.r;
    let all_abs: Vec<(u64, u64)> = fb
        .all_fb_abscissae()
        .into_iter()
        .map(|(x, y, _, _)| (x, y))
        .collect();
    if all_abs.len() < 3 {
        return Err("factor base too small for cubic-residual Nagao sieve".into());
    }

    let mut ws = SieveWorkspace::new(p);
    let mut rels: Vec<RawRelation> = Vec::with_capacity(target_rel_count + 16);
    let mut families_used = 0u64;

    let max_families = 50_000u64;
    while rels.len() < target_rel_count && families_used < max_families {
        let i = rng.gen_range(all_abs.len() as u64) as usize;
        let mut j = rng.gen_range((all_abs.len() - 1) as u64) as usize;
        if j >= i {
            j += 1;
        }
        let (xa, ya_base) = all_abs[i];
        let (xb, yb_base) = all_abs[j];
        let ya = if (rng.next_u64() & 1) == 0 {
            ya_base
        } else {
            fneg(p, ya_base, sieve_ops)
        };
        let yb = if (rng.next_u64() & 1) == 0 {
            yb_base
        } else {
            fneg(p, yb_base, sieve_ops)
        };
        let Some(fam) = SieveFamilyG2::from_two_points(curve, xa, ya, xb, yb, sieve_ops) else {
            continue;
        };
        families_used += 1;
        let gen_places = [
            fb.classify_point(xa, ya, sieve_ops),
            fb.classify_point(xb, yb, sieve_ops),
        ];
        let remaining = (target_rel_count + 8).saturating_sub(rels.len());
        sieve_family_relations(
            &fam,
            &gen_places,
            0,
            0,
            &all_abs,
            fb,
            tables,
            max_lp,
            &mut ws,
            &mut rels,
            remaining,
            sieve_ops,
        );
    }

    if rels.len() < fb.num_fb {
        return Err("Nagao sieve exhausted family budget before reaching FB rank".into());
    }

    // Identify FB columns with weight >= 2 in homogeneous relations so bridge rows never peel away.
    let mut fb_col_wt = vec![0u32; fb.num_fb];
    for rel in &rels {
        for &(c, _) in &rel.fb_terms {
            fb_col_wt[c as usize] += 1;
        }
    }
    let active_abs: Vec<(u64, u64)> = fb
        .all_fb_abscissae()
        .into_iter()
        .filter(|&(_, _, col, _)| fb_col_wt[col as usize] >= 2)
        .map(|(x, y, _, _)| (x, y))
        .collect();
    let bridge_abs = if active_abs.len() >= 4 {
        &active_abs
    } else {
        &all_abs
    };

    // Bridge Row Set 1: Generator multiples [alpha] D_1 (2 independent rows, 0LP over active FB)
    let mut gen_rows = 0usize;
    let mut alpha = 1u64;
    let mut cur_gen = *d1;
    let max_bridge_steps = 8192u64;
    while gen_rows < 2 && alpha <= max_bridge_steps {
        if cur_gen.deg == 1 {
            let x = fneg(p, cur_gen.u[0], sieve_ops);
            let pl = fb.classify_point(x, cur_gen.v[0], sieve_ops);
            if let PlaceClass::Base { col, .. } = pl {
                if fb_col_wt[col as usize] >= 2 {
                    let rhs = alpha % r;
                    if let Some(rel) = RawRelation::from_classified(r, &[pl], 0, rhs, 0, sieve_ops)
                    {
                        rels.push(rel);
                        gen_rows += 1;
                    }
                }
            }
        } else if let Some(fam) = SieveFamilyG2::from_divisor(curve, &cur_gen, sieve_ops) {
            let before = rels.len();
            let rhs = fneg(r, alpha % r, sieve_ops);
            sieve_family_relations(
                &fam,
                &[],
                0,
                rhs,
                bridge_abs,
                fb,
                tables,
                0,
                &mut ws,
                &mut rels,
                1,
                sieve_ops,
            );
            if rels.len() > before {
                gen_rows += 1;
            }
        }
        cur_gen = curve.harley_add(&cur_gen, d1, sieve_ops);
        *bridge_group_steps += 1;
        alpha += 1;
    }

    // Bridge Row Set 2: Target shifts D_2 + [beta] D_1 (2 independent rows, 0LP over active FB)
    let mut tgt_rows = 0usize;
    let mut beta = 0u64;
    let mut cur_tgt = *d2;
    while tgt_rows < 2 && beta <= max_bridge_steps {
        if cur_tgt.deg == 1 {
            let x = fneg(p, cur_tgt.u[0], sieve_ops);
            let pl = fb.classify_point(x, cur_tgt.v[0], sieve_ops);
            if let PlaceClass::Base { col, .. } = pl {
                if fb_col_wt[col as usize] >= 2 {
                    // D_2 + [beta] D_1 = P => P - D_2 == [beta] D_1 => X_col - d == beta (mod r)
                    let rhs = beta % r;
                    if let Some(rel) =
                        RawRelation::from_classified(r, &[pl], r - 1, rhs, 0, sieve_ops)
                    {
                        rels.push(rel);
                        tgt_rows += 1;
                    }
                }
            }
        } else if let Some(fam) = SieveFamilyG2::from_divisor(curve, &cur_tgt, sieve_ops) {
            // D_2 + [beta] D_1 + sum Q_j = 0 => sum X_j + 1*d == -beta (mod r)
            let before = rels.len();
            let rhs = fneg(r, beta % r, sieve_ops);
            sieve_family_relations(
                &fam,
                &[],
                1,
                rhs,
                bridge_abs,
                fb,
                tables,
                0,
                &mut ws,
                &mut rels,
                1,
                sieve_ops,
            );
            if rels.len() > before {
                tgt_rows += 1;
            }
        }
        cur_tgt = curve.harley_add(&cur_tgt, d1, sieve_ops);
        *bridge_group_steps += 1;
        beta += 1;
    }

    if gen_rows == 0 || tgt_rows == 0 {
        return Err("individual-log bridging exhausted step budget".into());
    }

    Ok((rels, families_used))
}
