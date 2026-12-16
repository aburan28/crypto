use crate::curve::{Curve, Pt};
use crate::field::*;

/// Walk state: the actual point P = a G + b Q (exponents tracked exactly, no folding inside the walk).
#[derive(Clone, Copy, Debug)]
pub struct St {
    pub pt: Pt,
    pub a: u64,
    pub b: u64,
}

#[derive(Debug)]
pub struct RhoOut {
    pub d: Option<u64>,
    pub starts: u32,
    pub steps: u64,
    pub degenerate: u32,
    pub collisions: u32,
    pub sign_collisions: u32,
    pub capped: bool,
}

fn step(curve: &Curve, parts: &[(u64, u64, Pt)], r: u64, st: St) -> Option<St> {
    let x = match st.pt {
        Pt::A(x, _) => x,
        Pt::O => return None,
    };
    let (al, be, rp) = parts[(x % parts.len() as u64) as usize];
    let np = curve.add(st.pt, rp);
    if np == Pt::O {
        return None;
    }
    Some(St { pt: np, a: ladd(st.a, al, r), b: ladd(st.b, be, r) })
}

/// Brent cycle search on the x-partitioned walk. Collisions are detected on the
/// negation class (x-coordinate equal); a same-sign collision gives (A,B) relation
/// with d = (a_h-a_t)/(b_t-b_h), an opposite-sign collision P_t = -P_h gives
/// d = -(a_t+a_h)/(b_t+b_h). Both are verified by [d]G = Q in the caller.
/// `parts` are precomputed (alpha_j, beta_j, alpha_j G + beta_j Q); `starts` are scalar pairs (a0,b0).
pub fn rho_solve(
    curve: &Curve,
    g: Pt,
    q: Pt,
    r: u64,
    parts: &[(u64, u64, Pt)],
    starts: &[(u64, u64)],
    step_cap: u64,
) -> RhoOut {
    let mut out = RhoOut {
        d: None,
        starts: 0,
        steps: 0,
        degenerate: 0,
        collisions: 0,
        sign_collisions: 0,
        capped: false,
    };
    for &(a0, b0) in starts {
        out.starts += 1;
        let p0 = curve.add(curve.mul(a0, g), curve.mul(b0, q));
        if p0 == Pt::O {
            out.degenerate += 1;
            continue;
        }
        let s0 = St { pt: p0, a: a0, b: b0 };
        let mut hare = match step(curve, parts, r, s0) {
            Some(s) => s,
            None => {
                out.degenerate += 1;
                continue;
            }
        };
        let mut tort = s0;
        out.steps += 1;
        let (mut power, mut lam, mut local) = (1u64, 1u64, 1u64);
        let mut hit = false;
        let mut aborted = false;
        loop {
            bump(CMP);
            if xof_eq(tort.pt, hare.pt) {
                hit = true;
                break;
            }
            if power == lam {
                tort = hare;
                power *= 2;
                lam = 0;
            }
            match step(curve, parts, r, hare) {
                Some(s) => hare = s,
                None => {
                    aborted = true;
                    break;
                }
            }
            lam += 1;
            out.steps += 1;
            local += 1;
            if local > step_cap {
                break;
            }
        }
        if aborted {
            out.degenerate += 1;
            continue;
        }
        if !hit {
            continue;
        }
        out.collisions += 1;
        let same_sign = tort.pt == hare.pt;
        let (num, den) = if same_sign {
            (lsub(hare.a, tort.a, r), lsub(tort.b, hare.b, r))
        } else {
            out.sign_collisions += 1;
            (lneg(ladd(tort.a, hare.a, r), r), ladd(tort.b, hare.b, r))
        };
        if den == 0 {
            out.degenerate += 1;
            continue;
        }
        out.d = Some(lmul(num, linv(den, r), r));
        return out;
    }
    out.capped = out.d.is_none();
    out
}

fn xof_eq(a: Pt, b: Pt) -> bool {
    match (a, b) {
        (Pt::A(x1, _), Pt::A(x2, _)) => x1 == x2,
        _ => false,
    }
}
