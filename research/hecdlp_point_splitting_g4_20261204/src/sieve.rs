//! Lead G4-L2: Unrestricted Genus-4 Quintic-Residual Function-Pencil Sieve
//! `R_t(x) = (f_9(x) - (v(x) + t u(x))^2) / u(x)` (`deg R_t = 5`, `2g + 1 = 9` places/relation)
//! with Full `0LP`, `1LP`, and **`2LP`** Support:
//! - Lifts the `REL_FB = 5` limitation in `crypto:src/cryptanalysis/genus_ladder_sieve.rs`
//!   that blocked `2LP` sieving at `g = 4` (`2g - 1 = 7 > 5`).
//! - Zero group operations in the relation-collection phase!
//! - Batched Montgomery inversion over the factor base (`1 finv + 3(k-1) fmul` per family).
//! - Algebraic Vieta symmetric-sum (`e_1, e_2`) extraction of `0LP`, `1LP`, and `2LP` cofactors
//!   with zero polynomial divisions and zero Frobenius exponentiations.
//! - Core-aware two-row target individual-log bridging (`D_1` anchors + `D_2 + [beta] D_1` rows).

use crate::curve::{Curve4, Div4};
use crate::fb::{FactorBase, PointClass, NO_COL};
use crate::field::{FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::linalg::{solve_target_dlog_la, LaMode, LaStats, LpGraphDsu, LpKey, Relation};
use std::collections::HashMap;

const NONE_LINK: u32 = u32::MAX;

#[derive(Clone, Copy)]
struct HitRec {
    t: u32,
    place_idx: u32,
    neg_sign: bool,
    next: u32,
}

/// Degree-4 Mumford pencil `v_t(x) = v(x) + t u(x)` and top coefficients `q_4, q_3` of `R_0 = (f_9 - v^2)/u`.
#[derive(Clone, Copy, Debug)]
struct QuinticFamily {
    u: [u64; 5], // monic deg 4: u[4] == 1
    v: [u64; 4], // deg <= 3
    q4: u64,
    q3: u64,
}

impl QuinticFamily {
    fn from_mumford(curve: &Curve4, u: [u64; 5], v: [u64; 4], ops: &mut OpCounter) -> Self {
        debug_assert_eq!(u[4], 1);
        let fp = &curve.fp;
        // Since deg(v^2) <= 6 < 7, top coefficients of f_9 - v^2 at x^9, x^8, x^7 are 1, f_8, f_7!
        let f8 = curve.f.c[8];
        let f7 = curve.f.c[7];
        let q4 = fp.sub(f8, u[3], ops);
        let q3 = fp.sub(fp.sub(f7, fp.mul(u[3], q4, ops), ops), u[2], ops);
        Self { u, v, q4, q3 }
    }

    /// Construct a degree-4 Mumford pair `(u, v)` interpolating 4 distinct curve points `(xs[k], ys[k])`
    /// via Newton divided differences + 1 batch inversion of the 6 differences `xs[i] - xs[j]` (ZERO group ops!).
    fn interpolate_4_points(
        curve: &Curve4,
        xs: [u64; 4],
        ys: [u64; 4],
        ops: &mut OpCounter,
    ) -> Self {
        let fp = &curve.fp;
        // u(x) = ((x - x0)(x - x1)) * ((x - x2)(x - x3))
        let a1 = fp.neg(fp.add(xs[0], xs[1], ops), ops);
        let a0 = fp.mul(xs[0], xs[1], ops);
        let b1 = fp.neg(fp.add(xs[2], xs[3], ops), ops);
        let b0 = fp.mul(xs[2], xs[3], ops);

        let u0 = fp.mul(a0, b0, ops);
        let u1 = fp.add(fp.mul(a0, b1, ops), fp.mul(a1, b0, ops), ops);
        let u2 = fp.add(fp.add(a0, b0, ops), fp.mul(a1, b1, ops), ops);
        let u3 = fp.add(a1, b1, ops);
        let u = [u0, u1, u2, u3, 1];

        // 6 differences for Newton divided differences:
        // [x1-x0, x2-x1, x3-x2, x2-x0, x3-x1, x3-x0]
        let diffs = [
            fp.sub(xs[1], xs[0], ops),
            fp.sub(xs[2], xs[1], ops),
            fp.sub(xs[3], xs[2], ops),
            fp.sub(xs[2], xs[0], ops),
            fp.sub(xs[3], xs[1], ops),
            fp.sub(xs[3], xs[0], ops),
        ];
        let mut inv_d = [0u64; 6];
        fp.batch_inv(&diffs, &mut inv_d, ops);

        // First divided differences:
        let f01 = fp.mul(fp.sub(ys[1], ys[0], ops), inv_d[0], ops);
        let f12 = fp.mul(fp.sub(ys[2], ys[1], ops), inv_d[1], ops);
        let f23 = fp.mul(fp.sub(ys[3], ys[2], ops), inv_d[2], ops);
        // Second divided differences:
        let f012 = fp.mul(fp.sub(f12, f01, ops), inv_d[3], ops);
        let f123 = fp.mul(fp.sub(f23, f12, ops), inv_d[4], ops);
        // Third divided difference:
        let f0123 = fp.mul(fp.sub(f123, f012, ops), inv_d[5], ops);

        // Expand v(x) = d0 + (x - x0)*(d1 + (x - x1)*(d2 + (x - x2)*d3)) into monomial basis:
        let v3 = f0123;
        // c2(x) = d2 + d3*(x - x2) = (d2 - d3*x2) + d3*x
        let t2_0 = fp.sub(f012, fp.mul(v3, xs[2], ops), ops);
        // c1(x) = d1 + (x - x1)*(t2_0 + v3*x) = (d1 - x1*t2_0) + (t2_0 - x1*v3)*x + v3*x^2
        let t1_0 = fp.sub(f01, fp.mul(xs[1], t2_0, ops), ops);
        let t1_1 = fp.sub(t2_0, fp.mul(xs[1], v3, ops), ops);
        // v(x) = d0 + (x - x0)*(t1_0 + t1_1*x + v3*x^2)
        let v0 = fp.sub(ys[0], fp.mul(xs[0], t1_0, ops), ops);
        let v1 = fp.sub(t1_0, fp.mul(xs[0], t1_1, ops), ops);
        let v2 = fp.sub(t1_1, fp.mul(xs[0], v3, ops), ops);
        let v = [v0, v1, v2, v3];

        Self::from_mumford(curve, u, v, ops)
    }

    #[inline]
    fn eval_u(&self, x: u64, fp: &Fp, ops: &mut OpCounter) -> u64 {
        let mut acc = fp.add(x, self.u[3], ops);
        acc = fp.add(fp.mul(acc, x, ops), self.u[2], ops);
        acc = fp.add(fp.mul(acc, x, ops), self.u[1], ops);
        fp.add(fp.mul(acc, x, ops), self.u[0], ops)
    }

    #[inline]
    fn eval_v(&self, x: u64, fp: &Fp, ops: &mut OpCounter) -> u64 {
        let mut acc = fp.add(fp.mul(self.v[3], x, ops), self.v[2], ops);
        acc = fp.add(fp.mul(acc, x, ops), self.v[1], ops);
        fp.add(fp.mul(acc, x, ops), self.v[0], ops)
    }
}

struct SieveWorkspace {
    head: Vec<u32>,
    cnt: Vec<u8>,
    recs: Vec<HitRec>,
}

impl SieveWorkspace {
    fn new(p: u64) -> Self {
        Self {
            head: vec![NONE_LINK; p as usize],
            cnt: vec![0u8; p as usize],
            recs: Vec::with_capacity((p as usize) * 2),
        }
    }

    #[inline]
    fn record_hit(
        &mut self,
        t: u64,
        place_idx: u32,
        neg_sign: bool,
        thr: u8,
        cands: &mut Vec<u32>,
        ops: &mut OpCounter,
    ) {
        ops.fadd += 3; // increment, link, reset (matches genus_ladder_sieve.rs accounting)
        let idx = self.recs.len() as u32;
        self.recs.push(HitRec {
            t: t as u32,
            place_idx,
            neg_sign,
            next: self.head[t as usize],
        });
        self.head[t as usize] = idx;
        let c = &mut self.cnt[t as usize];
        *c += 1;
        if *c == thr {
            cands.push(t as u32);
        }
    }

    fn reset(&mut self) {
        for r in &self.recs {
            self.head[r.t as usize] = NONE_LINK;
            self.cnt[r.t as usize] = 0;
        }
        self.recs.clear();
    }

    /// Sieve `fam` across all places in `fb.sieve_places` using 1 Montgomery batch inversion.
    fn run_family(
        &mut self,
        fam: &QuinticFamily,
        fb: &FactorBase,
        fp: &Fp,
        thr: u8,
        ops: &mut OpCounter,
    ) -> Vec<u32> {
        let m = fb.sieve_places.len();
        let mut active_idx = Vec::with_capacity(m);
        let mut u_vals = Vec::with_capacity(m);
        let mut v_vals = Vec::with_capacity(m);

        for (pi, sp) in fb.sieve_places.iter().enumerate() {
            let x = u64::from(sp.x);
            let ux = fam.eval_u(x, fp, ops);
            if ux == 0 {
                continue;
            }
            let vx = fam.eval_v(x, fp, ops);
            active_idx.push(pi as u32);
            u_vals.push(ux);
            v_vals.push(vx);
        }

        let mut cands = Vec::new();
        let k = active_idx.len();
        if k == 0 {
            return cands;
        }
        let mut u_invs = vec![0u64; k];
        fp.batch_inv(&u_vals, &mut u_invs, ops);

        for i in 0..k {
            let pi = active_idx[i];
            let y = u64::from(fb.sieve_places[pi as usize].y_can);
            let vx = v_vals[i];
            let inv_u = u_invs[i];
            let t_pos = fp.mul(fp.sub(y, vx, ops), inv_u, ops);
            let t_neg = fp.neg(fp.mul(fp.add(y, vx, ops), inv_u, ops), ops);
            self.record_hit(t_pos, pi, false, thr, &mut cands, ops);
            self.record_hit(t_neg, pi, true, thr, &mut cands, ops);
        }
        cands
    }

    /// Extract the 5 roots of `R_t(x)` (`nh` sieved FB hits + `5 - nh` cofactor roots via Vieta `e_1, e_2`).
    #[allow(clippy::type_complexity)]
    fn extract_quintic_residual(
        &self,
        t: u64,
        fam: &QuinticFamily,
        fb: &FactorBase,
        tables: &FieldTables,
        mr: &ModR,
        ops: &mut OpCounter,
    ) -> Option<(Vec<(u32, u128)>, Vec<(u32, u128)>)> {
        let fp = &tables.fp;
        let nh = self.cnt[t as usize] as usize;
        if !(3..=5).contains(&nh) {
            return None;
        }
        let nl = 5 - nh;

        let mut fb_terms = Vec::with_capacity(9);
        let mut lp_raw: Vec<(u32, u128)> = Vec::with_capacity(2);
        let mut hit_xs = Vec::with_capacity(nh);

        let mut cur = self.head[t as usize];
        while cur != NONE_LINK {
            let rec = self.recs[cur as usize];
            let sp = fb.sieve_places[rec.place_idx as usize];
            if hit_xs.contains(&u64::from(sp.x)) {
                return None;
            }
            hit_xs.push(u64::from(sp.x));
            let w = if rec.neg_sign {
                mr.neg(sp.weight, ops)
            } else {
                sp.weight
            };
            fb_terms.push((sp.col, w));
            cur = rec.next;
        }

        // Compute e1 = t^2 - q4 and e2 = q3 - 2*t*v3 - t^2*u3:
        let t2 = fp.sqr(t, ops);
        let e1 = fp.sub(t2, fam.q4, ops);
        let two_t_v3 = fp.dbl(fp.mul(t, fam.v[3], ops), ops);
        let t2_u3 = fp.mul(t2, fam.u[3], ops);
        let e2 = fp.sub(fp.sub(fam.q3, two_t_v3, ops), t2_u3, ops);

        let mut sum_h = 0u64;
        let mut e2_h = 0u64;
        for &hx in &hit_xs {
            e2_h = fp.add(e2_h, fp.mul(hx, sum_h, ops), ops);
            sum_h = fp.add(sum_h, hx, ops);
        }

        if nl == 0 {
            if sum_h != e1 || e2_h != e2 {
                return None;
            }
            return Some((fb_terms, lp_raw));
        }

        let rem_sum = fp.sub(e1, sum_h, ops);
        let cofactor_roots: Vec<u64> = if nl == 1 {
            // Verify symmetric pair-sum consistency (rejects repeated roots!):
            let check_e2 = fp.add(e2_h, fp.mul(sum_h, rem_sum, ops), ops);
            if check_e2 != e2 {
                return None;
            }
            vec![rem_sum]
        } else {
            // nl == 2: rem_prod = e2 - e2_h - sum_h * rem_sum
            let rem_prod = fp.sub(fp.sub(e2, e2_h, ops), fp.mul(sum_h, rem_sum, ops), ops);
            let four_p = fp.dbl(fp.dbl(rem_prod, ops), ops);
            let disc = fp.sub(fp.sqr(rem_sum, ops), four_p, ops);
            if tables.chi[disc as usize] != 1 {
                return None;
            }
            let sd = u64::from(tables.sqrt[disc as usize]);
            let r1 = fp.mul(fp.add(rem_sum, sd, ops), fp.inv2, ops);
            let r2 = fp.mul(fp.sub(rem_sum, sd, ops), fp.inv2, ops);
            vec![r1, r2]
        };

        for rx in cofactor_roots {
            if hit_xs.contains(&rx) || fb.col_of_x[rx as usize] != NO_COL {
                return None; // missed FB root => repeated root of R_t or root of u
            }
            let ux = fam.eval_u(rx, fp, ops);
            if ux == 0 {
                return None;
            }
            let vx = fam.eval_v(rx, fp, ops);
            let ry = fp.add(vx, fp.mul(t, ux, ops), ops);
            match fb.classify_point(rx, ry, mr, ops) {
                PointClass::ZeroLog => {}
                PointClass::Fb(c, w) => fb_terms.push((c, w)),
                PointClass::Lp(rep_x, w) => lp_raw.push((rep_x, w)),
            }
        }

        Some((fb_terms, lp_raw))
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SieveConfig {
    pub lp_max: usize,
    pub c_base: f64,
    pub fold_zeta: bool,
    pub la_mode: LaMode,
    pub max_families: u64,
}

#[derive(Clone, Debug, Default)]
pub struct SieveRunMetrics {
    pub recovered: Option<u128>,
    pub certified: bool,
    pub setup_ops: OpCounter,
    pub rel_ops: OpCounter,
    pub ind_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub group_adds: u64,
    pub group_doubles: u64,
    pub fb_cols: usize,
    pub families_sieved: u64,
    pub relations_total: usize,
    pub rels_by_lp: [usize; 3],
    pub ind_steps: u64,
    pub la_stats: LaStats,
}

/// Run the Lead G4-L2 Unrestricted Genus-4 Quintic-Residual Pencil Sieve end-to-end
/// (strictly coordinate-only `(curve, d1, d2, r, seed)`!).
pub fn solve_quintic_pencil_sieve(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    cfg: SieveConfig,
) -> SieveRunMetrics {
    let mut m = SieveRunMetrics::default();
    let p = curve.p();
    let mr = ModR::new(r);

    // 1. Validate subgroup membership strictly coordinate-only:
    if !curve.is_valid_divisor(d1, &mut m.verify_ops)
        || !curve.is_valid_divisor(d2, &mut m.verify_ops)
        || d1.is_identity()
    {
        return m;
    }
    if !curve.scalar_mul(d1, r, &mut m.verify_ops).is_identity()
        || !curve.scalar_mul(d2, r, &mut m.verify_ops).is_identity()
    {
        return m;
    }
    if d2.is_identity() {
        m.recovered = Some(0);
        m.certified = true;
        return m;
    }
    if d1 == d2 {
        m.recovered = Some(1);
        m.certified = true;
        return m;
    }

    // 2. Setup tables + factor base:
    let tables = FieldTables::build(p, &mut m.setup_ops);
    let auto = if cfg.fold_zeta {
        crate::fb::discover_zeta_automorphism(curve, d1, r, &mut m.setup_ops)
    } else {
        None
    };
    let max_cols = if cfg.lp_max == 0 {
        None
    } else {
        let base_nb = FactorBase::gttd_nb_g4(p, cfg.c_base);
        Some(if let Some(za) = auto {
            (base_nb / za.ord).max(6)
        } else {
            base_nb
        })
    };
    let fb = FactorBase::build(curve, &tables, r, max_cols, auto, &mut m.setup_ops);
    m.fb_cols = fb.n_cols;
    if fb.sieve_places.len() < 8 {
        return m;
    }

    let thr = (5 - cfg.lp_max.min(2)) as u8;
    let mut ws = SieveWorkspace::new(p);
    let mut rng = Rng64::new(seed ^ 0x51E7_E420_2026_1204);

    let mut lp_map: HashMap<LpKey, u32> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut rels: Vec<Relation> = Vec::new();

    // Target cycle threshold before attempting target bridging + LA:
    let mut target_cycles = (fb.n_cols + 16) as i64;

    // 3. Relation-collection phase (ZERO group operations!):
    let n_places = fb.sieve_places.len();
    for fam_step in 1..=cfg.max_families {
        // Sample 4 distinct abscissae from fb.sieve_places:
        let mut chosen = [0usize; 4];
        let mut k = 0usize;
        let mut tries = 0u32;
        while k < 4 && tries < 64 {
            tries += 1;
            let idx = rng.gen_range_u64(n_places as u64) as usize;
            let x_cand = fb.sieve_places[idx].x;
            if chosen[..k]
                .iter()
                .all(|&prev| fb.sieve_places[prev].x != x_cand)
            {
                chosen[k] = idx;
                k += 1;
            }
        }
        if k < 4 {
            continue;
        }
        chosen.sort_unstable_by_key(|&idx| fb.sieve_places[idx].x);

        let mut xs = [0u64; 4];
        let mut ys = [0u64; 4];
        let mut fam_fb = Vec::with_capacity(9);
        for j in 0..4 {
            let sp = fb.sieve_places[chosen[j]];
            xs[j] = u64::from(sp.x);
            let neg = (rng.next_u64() & 1) == 1;
            ys[j] = if neg {
                curve.fp.neg(u64::from(sp.y_can), &mut m.rel_ops)
            } else {
                u64::from(sp.y_can)
            };
            let w = if neg {
                mr.neg(sp.weight, &mut m.rel_ops)
            } else {
                sp.weight
            };
            fam_fb.push((sp.col, w));
        }

        let fam = QuinticFamily::interpolate_4_points(curve, xs, ys, &mut m.rel_ops);
        m.families_sieved += 1;
        let cands = ws.run_family(&fam, &fb, &curve.fp, thr, &mut m.rel_ops);

        for t_u32 in cands {
            if let Some((hit_fb, lp_raw)) = ws.extract_quintic_residual(
                u64::from(t_u32),
                &fam,
                &fb,
                &tables,
                &mr,
                &mut m.rel_ops,
            ) {
                let mut all_fb = fam_fb.clone();
                all_fb.extend(hit_fb);

                let mut lp_ids = Vec::with_capacity(lp_raw.len());
                for (rep_x, w) in lp_raw {
                    let key = LpKey::Deg1(rep_x);
                    let id = *lp_map.entry(key).or_insert_with(|| dsu.add_vertex() - 1);
                    lp_ids.push((id, w));
                }

                let rel = Relation::canonicalize(all_fb, lp_ids, 0, 0, &mr, &mut m.rel_ops);
                if rel.fb.is_empty() && rel.lp.is_empty() {
                    continue;
                }
                let nlp = rel.lp.len().min(2);
                m.rels_by_lp[nlp] += 1;
                dsu.add_relation_lp(&rel.lp);
                rels.push(rel);
            }
        }
        ws.reset();

        if dsu.cycles_in_root_component() >= target_cycles && fam_step >= 4 {
            // 4. Two-Row Target Individual-Log Descent (anchor rows on D_1 + target rows on D_2):
            let mut full_rels = rels.clone();
            let ok_a = collect_sieve_bridge_rows(
                curve,
                d1,
                None,
                r,
                3,
                &fb,
                &tables,
                &mr,
                &lp_map,
                &mut dsu,
                &mut ws,
                cfg.lp_max,
                &mut full_rels,
                &mut m.ind_ops,
                &mut m.group_adds,
                &mut m.group_doubles,
                &mut m.ind_steps,
            );
            let ok_b = if ok_a {
                collect_sieve_bridge_rows(
                    curve,
                    d1,
                    Some(d2),
                    r,
                    2,
                    &fb,
                    &tables,
                    &mr,
                    &lp_map,
                    &mut dsu,
                    &mut ws,
                    cfg.lp_max,
                    &mut full_rels,
                    &mut m.ind_ops,
                    &mut m.group_adds,
                    &mut m.group_doubles,
                    &mut m.ind_steps,
                )
            } else {
                false
            };

            if ok_a && ok_b {
                let (d_opt, la_stats) = solve_target_dlog_la(
                    &full_rels,
                    fb.n_cols,
                    dsu.num_lp_vertices(),
                    r,
                    cfg.la_mode,
                    &mut rng,
                    &mut m.la_ops,
                );
                m.la_stats = la_stats;
                if let Some(d_hat) = d_opt {
                    let check = curve.scalar_mul_rtl(d1, d_hat, &mut m.verify_ops);
                    if check == *d2 {
                        m.relations_total = rels.len();
                        m.recovered = Some(d_hat);
                        m.certified = true;
                        return m;
                    }
                }
            }
            // Need slightly deeper relation excess:
            target_cycles += ((fb.n_cols / 4).max(12)) as i64;
        }
    }

    m.relations_total = rels.len();
    m
}

#[allow(clippy::too_many_arguments)]
fn collect_sieve_bridge_rows(
    curve: &Curve4,
    d1: &Div4,
    d2_opt: Option<&Div4>,
    r: u128,
    needed_rows: usize,
    fb: &FactorBase,
    tables: &FieldTables,
    mr: &ModR,
    lp_map: &HashMap<LpKey, u32>,
    dsu: &mut LpGraphDsu,
    ws: &mut SieveWorkspace,
    lp_max: usize,
    out_rels: &mut Vec<Relation>,
    ind_ops: &mut OpCounter,
    group_adds: &mut u64,
    group_doubles: &mut u64,
    ind_steps: &mut u64,
) -> bool {
    let thr = (5 - lp_max.min(2)) as u8;
    let mut cur = match d2_opt {
        Some(d2) => {
            *group_adds += 1;
            curve.add(d2, d1, ind_ops)
        }
        None => *d1,
    };
    let mut alpha = 1u128;
    let mut found = 0usize;

    for _ in 0..4096u64 {
        *ind_steps += 1;
        if cur.deg == 4 {
            let u = [cur.u[0], cur.u[1], cur.u[2], cur.u[3], 1];
            let v = [cur.v[0], cur.v[1], cur.v[2], cur.v[3]];
            let fam = QuinticFamily::from_mumford(curve, u, v, ind_ops);
            let cands = ws.run_family(&fam, fb, &curve.fp, thr, ind_ops);

            let mut matched_one = false;
            for t_u32 in cands {
                if let Some((fb_terms, lp_raw)) =
                    ws.extract_quintic_residual(u64::from(t_u32), &fam, fb, tables, mr, ind_ops)
                {
                    // Accept 0LP, or 1LP/2LP whose LP vertices are ALREADY solved in the root component!
                    let mut lp_ids = Vec::with_capacity(lp_raw.len());
                    let mut all_known = true;
                    for (rep_x, w) in lp_raw {
                        if let Some(&id) = lp_map.get(&LpKey::Deg1(rep_x)) {
                            if dsu.in_root_component(id) {
                                lp_ids.push((id, w));
                            } else {
                                all_known = false;
                                break;
                            }
                        } else {
                            all_known = false;
                            break;
                        }
                    }
                    if !all_known {
                        continue;
                    }
                    let t_coef = if d2_opt.is_some() { 1u128 } else { 0u128 };
                    let rhs = mr.neg(alpha % r, ind_ops);
                    let rel = Relation::canonicalize(fb_terms, lp_ids, t_coef, rhs, mr, ind_ops);
                    if !rel.fb.is_empty() || !rel.lp.is_empty() || rel.t_coef != 0 {
                        out_rels.push(rel);
                        found += 1;
                        matched_one = true;
                        break;
                    }
                }
            }
            ws.reset();
            if found >= needed_rows {
                return true;
            }
            let _ = matched_one;
        }

        if cur == *d1 {
            *group_doubles += 1;
            cur = curve.double(&cur, ind_ops);
        } else {
            *group_adds += 1;
            cur = curve.add(&cur, d1, ind_ops);
        }
        alpha += 1;
    }
    false
}
