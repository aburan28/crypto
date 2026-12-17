//! Exact closest points of a rational coset, with every tie.
//!
//! Two routines. [`closest`] is general: it finds a certified box from a lower
//! bound `det / tr^(r-1)` on the least eigenvalue and enumerates it. That bound
//! is far too weak for the cosets met after Poisson summation, whose metric is
//! `diag(B, B^-1)`: the dual block is dense and the box grows like a power of
//! `4^k` in every coordinate. [`closest_blocks`] enumerates those cosets block
//! by block, the primal block first and the dual block with the budget that is
//! left, which keeps both boxes small.
//!
//! Every distance here is an exact rational. A routine either returns every
//! minimizer or fails with the reason; it never returns an approximation.

#![allow(clippy::needless_range_loop)]

use crate::error::{Error, Res};
use crate::linalg::Mat;
use crate::rat::{dot, Rat};

#[derive(Clone, Debug)]
pub struct Closest {
    /// The least squared norm on the coset.
    pub d: Rat,
    /// Every point attaining it.
    pub pts: Vec<Vec<Rat>>,
    /// Candidate coefficient vectors inspected.
    pub examined: u64,
}

const BOX_LIMIT: u128 = 4_000_000;

fn isqrt128(n: u128) -> u128 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u128 + 2;
    while x.checked_mul(x).is_none_or(|p| p > n) {
        x -= 1;
    }
    x
}

fn floor_u128(x: Rat) -> u128 {
    let f = x.floor();
    if f <= 0 {
        0
    } else {
        f as u128
    }
}

/// `det(M) / tr(M)^(r-1)`, a lower bound on the least eigenvalue of a
/// positive definite rational matrix `M` (its largest eigenvalue is at most
/// its trace). Equal to the eigenvalue when `r = 1`.
pub fn lambda_lower_bound(m: &Mat) -> Rat {
    let r = m.r;
    if r == 0 {
        return Rat::zero();
    }
    m.det().div(m.trace().pow((r - 1) as u32))
}

/// A floating estimate of the number of points in the certified box of
/// [`closest`], when the estimate is itself finite: `d_up / lambda_min` with
/// `d_up` the squared norm of the coset's point `w = 0`, rounded up.
fn estimated_box(f: &Mat, shift: &[Rat], g: &Mat) -> Option<u128> {
    let r = shift.len();
    if r == 0 || r > 16 {
        return None;
    }
    let (mf, gf) = (f.to_f64(), g.to_f64());
    let mul = |a: &[Vec<f64>], x: &[f64]| -> Vec<f64> {
        (0..r)
            .map(|i| (0..r).map(|j| a[i][j] * x[j]).sum())
            .collect()
    };
    let sf: Vec<f64> = shift.iter().map(|v| v.to_f64()).collect();
    let gs = mul(&gf, &sf);
    // M = F^t G F.
    let m: Vec<Vec<f64>> = (0..r)
        .map(|i| {
            (0..r)
                .map(|j| {
                    (0..r)
                        .map(|k| mf[k][i] * (0..r).map(|l| gf[k][l] * mf[l][j]).sum::<f64>())
                        .sum()
                })
                .collect()
        })
        .collect();
    let d_up: f64 = sf.iter().zip(gs.iter()).map(|(a, b)| a * b).sum();
    let trace: f64 = (0..r).map(|i| m[i][i]).sum();
    let mut a = m;
    let mut det = 1.0f64;
    for k in 0..r {
        let p = (k..r)
            .max_by(|&x, &y| a[x][k].abs().partial_cmp(&a[y][k].abs()).unwrap())
            .unwrap();
        if a[p][k] == 0.0 {
            return Some(u128::MAX);
        }
        if p != k {
            a.swap(p, k);
            det = -det;
        }
        det *= a[k][k];
        for i in k + 1..r {
            let fct = a[i][k] / a[k][k];
            for j in k..r {
                a[i][j] -= fct * a[k][j];
            }
        }
    }
    let lam = det / trace.powi(r as i32 - 1);
    if lam <= 0.0 || !d_up.is_finite() {
        return None;
    }
    let w = (d_up / lam).sqrt().ceil() as u128 + 2;
    (2 * w + 1).checked_pow(r as u32).or(Some(u128::MAX))
}

fn box_count(lo: &[i128], hi: &[i128]) -> u128 {
    lo.iter()
        .zip(hi.iter())
        .map(|(&l, &h)| (h - l + 1).max(0) as u128)
        .fold(1u128, |a, b| a.saturating_mul(b))
}

fn track(best: &mut Option<Rat>, pts: &mut Vec<Vec<Rat>>, val: Rat, pt: Vec<Rat>) {
    match *best {
        None => {
            *best = Some(val);
            pts.clear();
            pts.push(pt);
        }
        Some(b) => {
            if val < b {
                *best = Some(val);
                pts.clear();
                pts.push(pt);
            } else if val == b {
                pts.push(pt);
            }
        }
    }
}

fn check_sizes(f: &Mat, shift: &[Rat], g: &Mat) -> Res<usize> {
    let r = shift.len();
    if f.r != r || g.r != r {
        return Err(Error::new(format!(
            "closest: sizes F={}, G={}, shift={}",
            f.r, g.r, r
        )));
    }
    if !g.is_symmetric() || !g.is_positive_definite() {
        return Err(Error::new("closest: G is not symmetric positive definite"));
    }
    Ok(r)
}

/// All points of `F z + shift`, `z in Z^r`, of least squared norm in the
/// metric `G`; every minimizer, exactly.
pub fn closest(f: &Mat, shift: &[Rat], g: &Mat) -> Res<Closest> {
    let r = check_sizes(f, shift, g)?;
    if r == 0 {
        return Ok(Closest {
            d: Rat::zero(),
            pts: vec![Vec::new()],
            examined: 1,
        });
    }
    // Refuse a box that cannot be enumerated before doing exact arithmetic
    // on this metric: an estimate of the box from the point w = 0, whose
    // squared norm is d_up and whose distance to the center bounds the box.
    if let Some(count) = estimated_box(f, shift, g) {
        if count > BOX_LIMIT {
            return Err(Error::new(format!(
                "closest: certified enumeration needs about {count} points; the bound \
                 det/tr^(r-1) on the least eigenvalue is too weak for this metric"
            )));
        }
    }
    let m = f.tr().mul(g).mul(f);
    if m.det() <= Rat::zero() {
        return Err(Error::new("closest: F is singular"));
    }
    let gt = g.mul_vec(shift);
    let v = f.tr().mul_vec(&gt);
    let c0 = dot(shift, &gt);
    let minv = m.inv().expect("closest: M invertible");
    let mv = minv.mul_vec(&v);
    let zc: Vec<Rat> = mv.iter().map(|x| x.neg()).collect();
    let qmin = c0.sub(dot(&v, &mv));
    let q = |z: &[i128]| -> Rat {
        let dz: Vec<Rat> = (0..r).map(|i| Rat::int(z[i]).sub(zc[i])).collect();
        m.quad(&dz).add(qmin)
    };
    let zero = vec![0i128; r];
    let zr: Vec<i128> = zc.iter().map(|x| x.round()).collect();
    let d_up = q(&zero).min(q(&zr));
    let rho2 = d_up.sub(qmin).div(lambda_lower_bound(&m));
    let w = isqrt128(floor_u128(rho2)) as i128 + 1;
    let lo: Vec<i128> = zc.iter().map(|c| c.sub(Rat::int(w)).ceil() - 1).collect();
    let hi: Vec<i128> = zc.iter().map(|c| c.add(Rat::int(w)).floor() + 1).collect();
    let count = box_count(&lo, &hi);
    if count > BOX_LIMIT {
        return Err(Error::new(format!(
            "closest: certified enumeration needs {count} points (half-width {w}); the bound \
             det/tr^(r-1) on the least eigenvalue is too weak for this metric"
        )));
    }
    let mut best = None;
    let mut pts = Vec::new();
    let mut examined = 0u64;
    let mut z = lo.clone();
    loop {
        examined += 1;
        let dz2 = (0..r).fold(Rat::zero(), |acc, i| {
            let e = Rat::int(z[i]).sub(zc[i]);
            acc.add(e.mul(e))
        });
        if dz2 <= rho2 {
            let val = q(&z);
            let zr2: Vec<Rat> = z.iter().map(|&t| Rat::int(t)).collect();
            track(
                &mut best,
                &mut pts,
                val,
                f.mul_vec(&zr2)
                    .iter()
                    .zip(shift)
                    .map(|(a, b)| a.add(*b))
                    .collect(),
            );
        }
        let mut i = 0;
        loop {
            if i == r {
                let d = best.expect("closest: the box contains the rounding point");
                return Ok(Closest { d, pts, examined });
            }
            z[i] += 1;
            if z[i] <= hi[i] {
                break;
            }
            z[i] = lo[i];
            i += 1;
        }
    }
}

/// The same for the cosets
/// `(w1 + s1, w2 + s2 - D^t (w1 + s1))`, `w in Z^s x Z^s`, in the metric
/// `diag(B, B^-1)`: the shape produced by Poisson summation.
pub fn closest_blocks(b: &Mat, d: &Mat, s1: &[Rat], s2: &[Rat]) -> Res<Closest> {
    let s = s1.len();
    if s2.len() != s || d.r != s {
        return Err(Error::new("closest_blocks: size mismatch"));
    }
    if s == 0 {
        return Ok(Closest {
            d: Rat::zero(),
            pts: vec![Vec::new()],
            examined: 1,
        });
    }
    if !b.is_symmetric() || !b.is_positive_definite() {
        return Err(Error::new(
            "closest_blocks: B is not symmetric positive definite",
        ));
    }
    let binv = b.inv().expect("closest_blocks: B invertible");
    let dt = d.tr();
    let lam_b = lambda_lower_bound(b);
    let lam_bi = lambda_lower_bound(&binv);

    let y1 = |w1: &[i128]| -> Vec<Rat> { (0..s).map(|i| Rat::int(w1[i]).add(s1[i])).collect() };
    let y2 = |w1: &[i128], w2: &[i128]| -> Vec<Rat> {
        let t = dt.mul_vec(&y1(w1));
        (0..s)
            .map(|i| Rat::int(w2[i]).add(s2[i]).sub(t[i]))
            .collect()
    };
    let q1 = |w1: &[i128]| b.quad(&y1(w1));
    let q2 = |w1: &[i128], w2: &[i128]| binv.quad(&y2(w1, w2));

    let total = |w1: &[i128], w2: &[i128]| q1(w1).add(q2(w1, w2));

    // Coordinate descent in exact arithmetic from the rounded point: in each
    // coordinate, the real minimizer with the others fixed, rounded both ways.
    // It ends at a point no single coordinate move improves. A loose upper
    // bound is what makes the dual boxes large, so this matters.
    let mut w1: Vec<i128> = (0..s).map(|i| s1[i].neg().round()).collect();
    let mut w2: Vec<i128> = {
        let t = dt.mul_vec(&y1(&w1));
        (0..s).map(|i| t[i].sub(s2[i]).round()).collect()
    };
    let mut d_up = total(&w1, &w2);
    let mut improved = true;
    while improved {
        improved = false;
        for i in 0..s {
            // Primal coordinate i.
            let yy = y1(&w1);
            let cross = (0..s)
                .filter(|j| *j != i)
                .fold(Rat::zero(), |acc, j| acc.add(b.get(i, j).mul(yy[j])));
            let t = cross.neg().div(b.get(i, i)).sub(s1[i]);
            for cand in [t.floor(), t.ceil()] {
                if cand == w1[i] {
                    continue;
                }
                let mut v1 = w1.clone();
                v1[i] = cand;
                let val = total(&v1, &w2);
                if val < d_up {
                    d_up = val;
                    w1 = v1;
                    improved = true;
                }
            }
            // Dual coordinate i.
            let y2v = y2(&w1, &w2);
            let cross = (0..s)
                .filter(|j| *j != i)
                .fold(Rat::zero(), |acc, j| acc.add(binv.get(i, j).mul(y2v[j])));
            let t = dt.mul_vec(&y1(&w1))[i];
            let t = cross.neg().div(binv.get(i, i)).sub(s2[i]).add(t);
            for cand in [t.floor(), t.ceil()] {
                if cand == w2[i] {
                    continue;
                }
                let mut v2 = w2.clone();
                v2[i] = cand;
                let val = total(&w1, &v2);
                if val < d_up {
                    d_up = val;
                    w2 = v2;
                    improved = true;
                }
            }
        }
    }

    // Primal block: ||w1 + s1||^2 <= d_up / lambda_min(B).
    let w = isqrt128(floor_u128(d_up.div(lam_b))) as i128 + 1;
    let lo1: Vec<i128> = (0..s)
        .map(|i| s1[i].neg().sub(Rat::int(w)).ceil() - 1)
        .collect();
    let hi1: Vec<i128> = (0..s)
        .map(|i| s1[i].neg().add(Rat::int(w)).floor() + 1)
        .collect();
    let count1 = box_count(&lo1, &hi1);
    if count1 > BOX_LIMIT {
        return Err(Error::new(format!(
            "closest_blocks: primal enumeration needs {count1} points (half-width {w}); \
             the descent point has squared norm {d_up}"
        )));
    }
    // The primal candidates, nearest first, so that the bound tightens early.
    let mut primal: Vec<(Rat, Vec<i128>)> = Vec::new();
    let mut cursor = lo1.clone();
    loop {
        let val = q1(&cursor);
        if val <= d_up {
            primal.push((val, cursor.clone()));
        }
        let mut i = 0;
        loop {
            if i == s {
                break;
            }
            cursor[i] += 1;
            if cursor[i] <= hi1[i] {
                break;
            }
            cursor[i] = lo1[i];
            i += 1;
        }
        if (0..s).all(|i| cursor[i] == lo1[i]) {
            break;
        }
    }
    primal.sort_by(|x, y| x.0.cmp(&y.0));

    let mut best: Option<Rat> = None;
    let mut pts = Vec::new();
    let mut examined = 0u64;
    for (q1v, w1) in primal {
        examined += 1;
        // A dual point by rounding, then descent in the dual block alone.
        let t = dt.mul_vec(&y1(&w1));
        let mut w2: Vec<i128> = (0..s).map(|i| t[i].sub(s2[i]).round()).collect();
        let mut val = q1v.add(q2(&w1, &w2));
        let mut improved = true;
        while improved {
            improved = false;
            for i in 0..s {
                let y2v = y2(&w1, &w2);
                let cross = (0..s)
                    .filter(|j| *j != i)
                    .fold(Rat::zero(), |acc, j| acc.add(binv.get(i, j).mul(y2v[j])));
                let tt = cross.neg().div(binv.get(i, i)).sub(s2[i]).add(t[i]);
                for cand in [tt.floor(), tt.ceil()] {
                    if cand == w2[i] {
                        continue;
                    }
                    let mut v2 = w2.clone();
                    v2[i] = cand;
                    let v = q1v.add(q2(&w1, &v2));
                    if v < val {
                        val = v;
                        w2 = v2;
                        improved = true;
                    }
                }
            }
        }
        if val < d_up {
            d_up = val;
        }
        if q1v > d_up {
            continue;
        }
        // Dual block, with what is left: ||y2||^2 <= (d_up - q1) / lambda_min(B^-1).
        let slack = d_up.sub(q1v);
        let c2: Vec<Rat> = (0..s).map(|i| t[i].sub(s2[i])).collect();
        let w2w = isqrt128(floor_u128(slack.div(lam_bi))) as i128 + 1;
        let lo2: Vec<i128> = c2.iter().map(|c| c.sub(Rat::int(w2w)).ceil() - 1).collect();
        let hi2: Vec<i128> = c2
            .iter()
            .map(|c| c.add(Rat::int(w2w)).floor() + 1)
            .collect();
        let count2 = box_count(&lo2, &hi2);
        if count2 > BOX_LIMIT {
            return Err(Error::new(format!(
                "closest_blocks: dual enumeration needs {count2} points (half-width {w2w}) for a \
                 primal point of squared norm {q1v} against the bound {d_up}"
            )));
        }
        let mut w2 = lo2.clone();
        loop {
            examined += 1;
            let val = q1v.add(q2(&w1, &w2));
            let a = y1(&w1);
            let bb = y2(&w1, &w2);
            track(&mut best, &mut pts, val, a.into_iter().chain(bb).collect());
            let mut i = 0;
            loop {
                if i == s {
                    break;
                }
                w2[i] += 1;
                if w2[i] <= hi2[i] {
                    break;
                }
                w2[i] = lo2[i];
                i += 1;
            }
            if (0..s).all(|i| w2[i] == lo2[i]) {
                break;
            }
        }
    }
    let d = best.expect("closest_blocks: the box contains the descent point");
    Ok(Closest { d, pts, examined })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(n: i128, d: i128) -> Rat {
        Rat::new(n, d)
    }

    fn binv_of(b: &Mat) -> Mat {
        b.inv().expect("invertible")
    }

    #[test]
    fn general_rank_one_tie_is_reported() {
        // x = (4/3) z + 2/3: z = 0 gives 2/3 and z = -1 gives -2/3: an exact tie.
        let f = Mat::from_rows(&[&[r(4, 3)]]);
        let g = Mat::from_rows(&[&[r(13, 17)]]);
        let c = closest(&f, &[r(2, 3)], &g).unwrap();
        assert_eq!(c.d, r(13, 17).mul(r(4, 9)));
        let mut pts = c.pts.clone();
        pts.sort();
        assert_eq!(pts, vec![vec![r(-2, 3)], vec![r(2, 3)]]);
        // x = (4/3) z + 1/6: z = 0 gives 1/6; the neighbours are 7/6 away in size.
        let c = closest(&f, &[r(1, 6)], &g).unwrap();
        assert_eq!(c.d, r(13, 17).mul(r(1, 36)));
        assert_eq!(c.pts, vec![vec![r(1, 6)]]);
        // Rank zero.
        let c = closest(&Mat::zeros(0), &[], &Mat::zeros(0)).unwrap();
        assert_eq!(c.d, Rat::zero());
    }

    #[test]
    fn general_box_refuses_a_dense_metric() {
        // diag(B, B^-1) with B = 10^7 and the target half way between primal points:
        // the generic bound asks for an astronomically large box and must refuse.
        let i = Mat::identity(1);
        let d = Mat::from_rows(&[&[r(8, 9)]]);
        let f = Mat::blocks(vec![vec![&i, &Mat::zeros(1)], vec![&d.neg(), &i]]);
        let b = Mat::from_rows(&[&[Rat::int(10).pow(7)]]);
        let g = Mat::block_diag(&b, &b.inv().unwrap());
        let e = closest(&f, &[r(-1, 2), Rat::zero()], &g);
        assert!(e.is_err(), "{e:?}");
        // The block routine solves the same coset.
        let cb = closest_blocks(&b, &d, &[r(-1, 2)], &[Rat::zero()]).unwrap();
        // Primal: w1 + s1 is +1/2 or -1/2, so B/4 exactly, for w1 = 1 and w1 = 0.
        // Dual: w2 - D (w1 + s1) is -4/9 or +4/9, in the metric 1/B.
        let primal = b.quad(&[r(-1, 2)]);
        let dual = binv_of(&b).quad(&[r(4, 9)]);
        assert_eq!(cb.d, primal.add(dual));
        assert_eq!(cb.pts.len(), 2, "the two primal choices tie");
        assert!(cb.examined < 100, "{}", cb.examined);
    }

    #[test]
    fn blocks_equal_general_on_a_mild_metric() {
        let i = Mat::identity(2);
        let d = Mat::from_rows(&[&[r(8, 9), r(1, 5)], &[r(-2, 7), r(3, 4)]]);
        let b = Mat::from_rows(&[&[r(10, 7), r(1, 3)], &[r(1, 3), r(7, 5)]]);
        let f = Mat::blocks(vec![vec![&i, &Mat::zeros(2)], vec![&d.tr().neg(), &i]]);
        let g = Mat::block_diag(&b, &b.inv().unwrap());
        for (s1, s2) in [
            (vec![r(-1, 3), r(1, 5)], vec![r(2, 7), r(-1, 2)]),
            (vec![r(1, 6), r(-5, 12)], vec![r(1, 3), r(1, 6)]),
            (vec![r(-1, 2), r(3, 4)], vec![r(-1, 2), r(1, 2)]),
        ] {
            let shift: Vec<Rat> = f
                .mul_vec(&s1.iter().chain(s2.iter()).copied().collect::<Vec<_>>())
                .into_iter()
                .collect();
            let cg = closest(&f, &shift, &g).unwrap();
            let cb = closest_blocks(&b, &d, &s1, &s2).unwrap();
            assert_eq!(cb.d, cg.d, "distance");
            assert_eq!(cb.pts.len(), cg.pts.len(), "number of minimizers");
            let mut a = cb.pts.clone();
            let mut bb = cg.pts.clone();
            a.sort();
            bb.sort();
            assert_eq!(a, bb);
        }
    }
}
