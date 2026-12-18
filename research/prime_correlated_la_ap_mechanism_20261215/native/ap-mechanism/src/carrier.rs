//! The carrier columns of H2: every target `R = [k]G` is carried as `R = [a]G + [b]Q` with a DLP target
//! `Q = [x]G`, and each decomposition row of target `j` is augmented to `(FB row | a_j | b_j)`.
//!
//! - `AffineGQ` (arms a, b, c): `(a_j, b_j) = (a_0 + j a_T, b_0 + j b_T)`, affine in the window index `j`
//!   (`lean/ApMechanism.lean`: the image of `j ↦ (a_0 + j a_T, b_0 + j b_T)` lies in the span of two vectors).
//! - `RandomGQ` (arm d, and arm f on the SAME targets as a): a random valid representation per target.
//! - `GT` (arm e): columns `(G, T)`, entries `(k_0, j)` — the chain's own representation, Q removed.
use crate::harvest::{mul_mod, sub_mod, Arm, Harvest, Target};
use crate::linalg::SRow;
use crate::rng::Rng;

pub struct Carrier {
    pub srows: Vec<SRow>,
    pub draws: usize,
}

/// `(−ε s | c1 | c2)`: the row is the homogeneous relation `c1 · G + c2 · Q − ε Σ s P = 0`, because the
/// normalized row's signed sum is `ε R` and the carrier reproduces `R`.
fn aug(row: &crate::harvest::Row, eps: i8, r: u64, n_cols: usize, c1: u64, c2: u64) -> SRow {
    let mut v: SRow = row
        .iter()
        .map(|&(c, s)| {
            let t = eps * s;
            (c, if t < 0 { 1u64 } else { r - 1 })
        })
        .collect();
    v.sort_by_key(|t| t.0);
    v.push((n_cols, c1 % r));
    v.push((n_cols + 1, c2 % r));
    v
}

/// Build the carrier-augmented matrix `[M_FB | carrier]` for a harvest under the arm's carrier kind.
pub fn build(h: &Harvest, arm: Arm, r: u64, n_cols: usize, x: u64, seeds: &crate::harvest::Seeds) -> Carrier {
    let kind = arm.carrier_kind().expect("arm without carrier");
    let mut draws = 0usize;
    let cols: Vec<(u64, u64)> = match kind {
        crate::harvest::CarrierKind::AffineGQ => {
            let mut rng = Rng::new(seeds.carrier);
            let b0 = rng.below(r);
            let b_t = rng.below(r);
            draws += 2;
            let a0 = sub_mod(h.start_scalar, mul_mod(b0, x, r), r);
            let a_t = sub_mod(h.t_scalar, mul_mod(b_t, x, r), r);
            h.targets
                .iter()
                .map(|t| {
                    let w = t.widx as u64;
                    (
                        (a0 + mul_mod(w, a_t, r)) % r,
                        (b0 + mul_mod(w, b_t, r)) % r,
                    )
                })
                .collect()
        }
        crate::harvest::CarrierKind::RandomGQ => {
            let mut rng = Rng::new(if arm == Arm::Iid { seeds.iid_carrier } else { seeds.randrep });
            h.targets
                .iter()
                .map(|t: &Target| {
                    let b = rng.below(r);
                    draws += 1;
                    let k = h.scalar_of(t, r);
                    (sub_mod(k, mul_mod(b, x, r), r), b)
                })
                .collect()
        }
        crate::harvest::CarrierKind::GT => h
            .targets
            .iter()
            .map(|t| (h.start_scalar % r, (t.widx as u64) % r))
            .collect(),
    };
    let _ = &mut draws;
    let srows = h
        .rows
        .iter()
        .zip(&h.row_targets)
        .zip(&h.row_eps)
        .map(|((row, &tix), &eps)| aug(row, eps, r, n_cols, cols[tix].0, cols[tix].1))
        .collect();
    Carrier { srows, draws }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::diffset::DiffSet;
    use crate::ec::{find_curve, generator, Curve, Pt};
    use crate::harvest::{build_fb, seeds_for_test};
    use crate::linalg::{rank_sparse, to_srows};

    fn setup(p: u64, n_cols: usize) -> (Curve, Pt, Vec<Pt>, DiffSet) {
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, n_cols);
        let ds = DiffSet::build(&c, &fb);
        (c, g, fb, ds)
    }

    fn x_of(c: &Curve, seeds: &crate::harvest::Seeds) -> u64 {
        1 + Rng::new(seeds.dlp_target).below(c.r - 1)
    }

    /// Every carrier row is a true relation `R = Σ s P + a G + b Q` on the curve.
    #[test]
    fn carrier_rows_are_true_relations() {
        let p = 16381u64;
        let (c, g, fb, ds) = setup(p, 160);
        let s = seeds_for_test(p, 0);
        let x = x_of(&c, &s);
        let q = c.mul(x, g);
        for arm in [Arm::ApChain, Arm::ApTinV, Arm::ApToutV, Arm::Iid] {
            let h = crate::harvest::harvest(&c, g, &fb, &ds, arm, 120, 3200, &s);
            for carrier_arm in [arm, Arm::ApRandRep, Arm::ApNoQ] {
                if !arm.is_ap() && carrier_arm != arm {
                    continue;
                }
                let car = build(&h, carrier_arm, c.r, 160, x, &s);
                assert_eq!(car.srows.len(), h.rows.len());
                for (srow, &tix) in car.srows.iter().zip(&h.row_targets) {
                    // the row is the homogeneous relation  a G + b Q − Σ s P = 0  (T replaces Q for GT)
                    let mut acc = Pt::Inf;
                    for &(col, v) in srow {
                        let base = if col < 160 {
                            fb[col]
                        } else if carrier_arm == Arm::ApNoQ {
                            if col == 160 { g } else { h.t_point }
                        } else if col == 160 {
                            g
                        } else {
                            q
                        };
                        acc = c.add(acc, c.mul(v, base));
                    }
                    assert_eq!(acc, Pt::Inf, "{} / {}: carrier row is not a relation: srow={:?}", arm.name(), carrier_arm.name(), srow);
                    // and the carrier alone reproduces the target: a G + b Q = R (up to the row's overall sign)
                    let t = h.targets[tix].pt;
                    let mut fbsum = Pt::Inf;
                    let mut carsum = Pt::Inf;
                    for &(col, v) in srow {
                        let base = if col < 160 {
                            fb[col]
                        } else if carrier_arm == Arm::ApNoQ {
                            if col == 160 { g } else { h.t_point }
                        } else if col == 160 {
                            g
                        } else {
                            q
                        };
                        if col < 160 { fbsum = c.add(fbsum, c.mul(v, base)); } else { carsum = c.add(carsum, c.mul(v, base)); }
                    }
                    assert!(carsum == t || carsum == c.neg(t), "carrier sum equals the target up to sign");
                    assert!(fbsum == t || fbsum == c.neg(t), "factor-base sum equals the target up to sign");
                    assert_eq!(fbsum, c.neg(carsum), "the row is aG + bQ − ε Σ sP = 0");
                }
            }
        }
    }

    /// Rank gain of a *valid* carrier. For any target schedule in `<G>` the vector `k = (k_j)_r` is
    /// orthogonal to the left null space of the factor-base block (every left-null vector `y` satisfies
    /// `Σ_r y_r ε_r k_{j(r)} = 0`, the point identity), and a valid carrier has `g = k − x q`; so the two
    /// carrier conditions on a null vector are dependent and `rank_gain ≤ 1` always. For the AP chain
    /// every left-null vector is also orthogonal to `1` and to `ι = (j_r)_r`, so an affine carrier
    /// `q = b_0 · 1 + b_T · ι` adds nothing (`rank_gain = 0`); a random valid representation per target adds
    /// exactly 1 (AP rows and iid rows alike).
    #[test]
    fn affine_carrier_is_absorbed_and_valid_carriers_add_at_most_one() {
        let p = 16381u64;
        let (c, g, fb, ds) = setup(p, 160);
        let s = seeds_for_test(p, 0);
        let x = x_of(&c, &s);
        let h = crate::harvest::harvest(&c, g, &fb, &ds, Arm::ApChain, 200, 3200, &s);
        if h.dup_targets == 0 {
            let rank_fb = rank_sparse(&to_srows(&h.rows, c.r), c.r);
            let affine = rank_sparse(&build(&h, Arm::ApChain, c.r, 160, x, &s).srows, c.r);
            let gt = rank_sparse(&build(&h, Arm::ApNoQ, c.r, 160, x, &s).srows, c.r);
            let rand = rank_sparse(&build(&h, Arm::ApRandRep, c.r, 160, x, &s).srows, c.r);
            assert_eq!(affine, rank_fb, "affine carrier columns lie in the FB column space");
            assert_eq!(gt, rank_fb, "(G, T) carrier is a change of basis of (G, Q)");
            assert_eq!(rand, rank_fb + 1, "random valid carrier adds one column: k is in the FB column space");
        }
        let hi = crate::harvest::harvest(&c, g, &fb, &ds, Arm::Iid, 200, 3200, &s);
        let rank_fb = rank_sparse(&to_srows(&hi.rows, c.r), c.r);
        let rand = rank_sparse(&build(&hi, Arm::Iid, c.r, 160, x, &s).srows, c.r);
        assert_eq!(rand, rank_fb + 1, "a valid carrier adds at most one column: k is orthogonal to the null space");
    }

    #[test]
    fn affine_carrier_is_affine() {
        let p = 16381u64;
        let (c, g, fb, ds) = setup(p, 160);
        let s = seeds_for_test(p, 1);
        let x = x_of(&c, &s);
        let h = crate::harvest::harvest(&c, g, &fb, &ds, Arm::ApToutV, 50, 3200, &s);
        let car = build(&h, Arm::ApToutV, c.r, 160, x, &s);
        let mut rng = Rng::new(s.carrier);
        let b0 = rng.below(c.r);
        let b_t = rng.below(c.r);
        let a0 = sub_mod(h.start_scalar, mul_mod(b0, x, c.r), c.r);
        let a_t = sub_mod(h.t_scalar, mul_mod(b_t, x, c.r), c.r);
        assert_eq!(car.draws, 2);
        for (srow, &tix) in car.srows.iter().zip(&h.row_targets) {
            let w = h.targets[tix].widx as u64;
            let a = srow.iter().find(|e| e.0 == 160).unwrap().1;
            let b = srow.iter().find(|e| e.0 == 161).unwrap().1;
            assert_eq!(a, (a0 + mul_mod(w, a_t, c.r)) % c.r, "affine in j");
            assert_eq!(b, (b0 + mul_mod(w, b_t, c.r)) % c.r, "affine in j");
            let k = h.scalar_of(&h.targets[tix], c.r);
            assert_eq!((a + mul_mod(b, x, c.r)) % c.r, k, "valid representation");
        }
    }
}
