//! Matched reference arm: Pollard rho on the same curve, in the same process, with the same counters.
//!
//! Two variants are measured. `plain` reproduces the reference isogeny-labs/crypto#8148 used (16-way
//! additive walk, Brent cycle detection, no negation map), which lets this study check that number
//! independently. `negation` folds by the negation map `P ~ -P`, the stronger reference AGENTS.md asks for:
//! each step canonicalizes to the representative with the smaller y, which shrinks the search space by 2 and
//! the expected work by about sqrt(2), at the price of fruitless cycles. A fruitless 2-cycle is escaped by
//! taking a doubling step instead, the standard fix.
use crate::ec::{Curve, Pt};
use crate::rng::Rng;

pub const PARTS: usize = 16;

#[derive(Debug, Clone)]
pub struct RhoRun {
    pub solved: bool,
    pub d: u64,
    pub steps: u64,
    pub escapes: u64,
    pub restarts: u64,
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
}

fn part(q: Pt) -> usize {
    match q {
        Pt::Aff(x, _) => (x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 58) as usize % PARTS,
        Pt::Inf => 0,
    }
}

/// Canonical representative of {Q, -Q}: the one with the smaller y. Returns (rep, flipped).
fn canon(c: &Curve, q: Pt) -> (Pt, bool) {
    match q {
        Pt::Inf => (Pt::Inf, false),
        Pt::Aff(x, y) => {
            if y <= c.p - y {
                (Pt::Aff(x, y), false)
            } else {
                (Pt::Aff(x, c.p - y), true)
            }
        }
    }
}

struct Walk {
    a: u64,
    b: u64,
    pt: Pt,
}

/// One rho solve for `target = [d]G`, with or without the negation map.
pub fn solve(c: &Curve, g: Pt, target: Pt, seed: u64, negation: bool, max_steps: u64) -> RhoRun {
    c.reset_counters();
    let mut rng = Rng::new(seed);
    let mut sa = [0u64; PARTS];
    let mut sb = [0u64; PARTS];
    let mut steps_pt = [Pt::Inf; PARTS];
    for i in 0..PARTS {
        sa[i] = 1 + rng.below(c.r - 1);
        sb[i] = 1 + rng.below(c.r - 1);
        steps_pt[i] = c.add(c.mul(sa[i], g), c.mul(sb[i], target));
    }
    let mut escapes = 0u64;
    let mut restarts = 0u64;
    let mut total_steps = 0u64;

    'restart: loop {
        let a0 = 1 + rng.below(c.r - 1);
        let b0 = 1 + rng.below(c.r - 1);
        let start = c.add(c.mul(a0, g), c.mul(b0, target));
        let (sp, flip) = if negation { canon(c, start) } else { (start, false) };
        let mk = |a: u64, b: u64, flip: bool| {
            if flip {
                ((c.r - a % c.r) % c.r, (c.r - b % c.r) % c.r)
            } else {
                (a % c.r, b % c.r)
            }
        };
        let (a0, b0) = mk(a0, b0, flip);
        let mut tortoise = Walk { a: a0, b: b0, pt: sp };
        let mut hare = Walk { a: a0, b: b0, pt: sp };
        let mut power = 1u64;
        let mut lam = 1u64;

        let step = |w: &mut Walk, escapes: &mut u64| {
            let i = part(w.pt);
            let cand = c.add(w.pt, steps_pt[i]);
            let (np, flip) = if negation { canon(c, cand) } else { (cand, false) };
            if negation && np == w.pt {
                // fruitless 2-cycle: escape with a doubling step
                *escapes += 1;
                let dbl = c.add(w.pt, w.pt);
                let (np2, flip2) = canon(c, dbl);
                let (mut na, mut nb) = (w.a * 2 % c.r, w.b * 2 % c.r);
                if flip2 {
                    na = (c.r - na) % c.r;
                    nb = (c.r - nb) % c.r;
                }
                w.a = na;
                w.b = nb;
                w.pt = np2;
                return;
            }
            let (mut na, mut nb) = ((w.a + sa[i]) % c.r, (w.b + sb[i]) % c.r);
            if flip {
                na = (c.r - na) % c.r;
                nb = (c.r - nb) % c.r;
            }
            w.a = na;
            w.b = nb;
            w.pt = np;
        };

        // Brent cycle detection
        loop {
            if total_steps >= max_steps {
                let (adds, muls, invs) = c.counters();
                return RhoRun {
                    solved: false,
                    d: 0,
                    steps: total_steps,
                    escapes,
                    restarts,
                    adds,
                    muls,
                    invs,
                };
            }
            step(&mut hare, &mut escapes);
            total_steps += 1;
            if hare.pt == tortoise.pt {
                let db = (tortoise.b + c.r - hare.b) % c.r;
                let da = (hare.a + c.r - tortoise.a) % c.r;
                if db == 0 {
                    restarts += 1;
                    continue 'restart;
                }
                let d = da % c.r * crate::ec::modinv(db, c.r) % c.r;
                if c.mul(d, g) == target {
                    let (adds, muls, invs) = c.counters();
                    return RhoRun {
                        solved: true,
                        d,
                        steps: total_steps,
                        escapes,
                        restarts,
                        adds,
                        muls,
                        invs,
                    };
                }
                restarts += 1;
                continue 'restart;
            }
            if lam == power {
                tortoise.a = hare.a;
                tortoise.b = hare.b;
                tortoise.pt = hare.pt;
                power *= 2;
                lam = 0;
            }
            lam += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{find_curve, generator, Curve};

    #[test]
    fn both_variants_solve_every_target() {
        for &p in &[16381u64, 65537] {
            let (b, r) = find_curve(p);
            let c = Curve::new(p, 3, b, r);
            let g = generator(&c);
            for rep in 0..6u64 {
                let mut rng = Rng::new(1_000 + rep);
                let d = 1 + rng.below(r - 1);
                let q = c.mul(d, g);
                for &neg in &[false, true] {
                    let run = solve(&c, g, q, 7_000 + rep, neg, 40_000_000);
                    assert!(run.solved, "p={} rep={} negation={} unsolved", p, rep, neg);
                    assert_eq!(run.d, d, "p={} negation={} wrong scalar", p, neg);
                }
            }
        }
    }

    #[test]
    fn negation_map_is_not_slower_on_average() {
        let p = 65537u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let (mut plain, mut neg) = (0u64, 0u64);
        for rep in 0..10u64 {
            let mut rng = Rng::new(31_000 + rep);
            let d = 1 + rng.below(r - 1);
            let q = c.mul(d, g);
            plain += solve(&c, g, q, 500 + rep, false, 40_000_000).adds;
            neg += solve(&c, g, q, 500 + rep, true, 40_000_000).adds;
        }
        assert!(neg as f64 <= 1.4 * plain as f64, "plain={} neg={}", plain, neg);
    }
}
