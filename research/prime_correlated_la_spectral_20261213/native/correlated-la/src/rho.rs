//! Plain Pollard rho (16-way additive walk, Brent cycle detection, no negation map) as a measured
//! same-unit reference: group additions, field muls and inversions counted by the curve.
use crate::ec::{modinv, Curve, Pt};
use crate::rows::Rng;

pub struct RhoRun {
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
    pub restarts: u32,
    pub solved: bool,
}

#[derive(Clone, Copy)]
struct St {
    pt: Pt,
    a: u64,
    b: u64,
}

pub fn run(c: &Curve, g: Pt, secret: u64, seed: u64) -> RhoRun {
    c.reset_counters();
    let r = c.r;
    let q = c.mul(secret, g);
    let mut rng = Rng(seed);
    let mut tab: Vec<(Pt, u64, u64)> = Vec::new();
    for _ in 0..16 {
        let (a, b) = (1 + rng.below(r - 1), 1 + rng.below(r - 1));
        tab.push((c.add(c.mul(a, g), c.mul(b, q)), a, b));
    }
    let step = |s: St| -> St {
        let idx = match s.pt {
            Pt::Inf => 0,
            Pt::Aff(x, _) => (x % 16) as usize,
        };
        let (tp, ta, tb) = tab[idx];
        St { pt: c.add(s.pt, tp), a: (s.a + ta) % r, b: (s.b + tb) % r }
    };
    let mut restarts = 0u32;
    let mut solved = false;
    for _ in 0..50 {
        let (a0, b0) = (rng.below(r), rng.below(r));
        let start = St { pt: c.add(c.mul(a0, g), c.mul(b0, q)), a: a0, b: b0 };
        let mut tort = start;
        let mut hare = step(start);
        let (mut power, mut lam) = (1u64, 1u64);
        while tort.pt != hare.pt {
            if power == lam {
                tort = hare;
                power *= 2;
                lam = 0;
            }
            hare = step(hare);
            lam += 1;
        }
        let db = (hare.b + r - tort.b) % r;
        let da = (tort.a + r - hare.a) % r;
        if db == 0 {
            restarts += 1;
            continue;
        }
        let k = da * modinv(db, r) % r;
        if c.mul(k, g) == q {
            solved = true;
            break;
        }
        restarts += 1;
    }
    let (adds, muls, invs) = c.counters();
    RhoRun { adds, muls, invs, restarts, solved }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{find_curve, generator};
    #[test]
    fn rho_recovers_dlog() {
        let p = 16381;
        let (b, n) = find_curve(p);
        let c = Curve::new(p, 3, b, n);
        let g = generator(&c);
        for s in 0..4u64 {
            let r = run(&c, g, 1 + (s * 2741) % (n - 1), 90 + s);
            assert!(r.solved);
        }
    }
}
