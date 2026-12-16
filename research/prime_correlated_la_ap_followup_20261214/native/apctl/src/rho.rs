//! Matched reference arm: Pollard rho on the same curve, in the same process, with the same counters.
//!
//! Two variants are measured. `plain` reproduces the reference isogeny-labs/crypto#8148 used (16-way
//! additive walk, Brent cycle detection, no negation map), which lets this study check that number
//! independently. `negation` folds by the negation map `P ~ -P`, the stronger reference AGENTS.md asks for:
//! each step canonicalizes to the representative with the smaller y, which shrinks the search space by 2 and
//! the expected work by about sqrt(2), at the price of fruitless cycles. A fruitless 2-cycle is escaped by
//! rotating the step index, an escape determined by the current point alone so that colliding walks still
//! agree (see `step` for why doubling, the other obvious escape, is wrong here).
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
    pub table_redraws: u64,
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
    let mut escapes = 0u64;
    let mut restarts = 0u64;
    let mut table_redraws = 0u64;
    let mut total_steps = 0u64;
    // One attempt is capped at a generous multiple of the birthday bound, so a walk that has fallen into a
    // residual fruitless structure gives way to a fresh start instead of burning the whole budget. After
    // REDRAW_AFTER restarts the STEP TABLE itself is redrawn: the table is part of the walk function, and a
    // table with a degenerate trap is escaped by drawing another one, not by weakening the walk. Both are
    // driven by the frozen seed, so the run stays replayable, and both are counted and reported.
    const REDRAW_AFTER: u64 = 8;
    let attempt_cap = 64 * ((c.r as f64).sqrt() as u64) + 1_000;

    'restart: loop {
        if restarts.is_multiple_of(REDRAW_AFTER) {
            if restarts > 0 {
                table_redraws += 1;
            }
            for i in 0..PARTS {
                sa[i] = 1 + rng.below(c.r - 1);
                sb[i] = 1 + rng.below(c.r - 1);
                steps_pt[i] = c.add(c.mul(sa[i], g), c.mul(sb[i], target));
            }
        }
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
        let mut attempt_steps = 0u64;

        // One walk step.
        //
        // With the negation map the step index is a function of x only, so P and -P take the SAME step.
        // That creates fruitless 2-cycles: if `Y = canon(X + S_i)` arose by a sign flip and `part(Y) == i`
        // then `Y + S_i = -X`, which canonicalizes back to `X`, and the walk bounces forever (about
        // 1/2 * 1/PARTS of steps), which is why an unescaped negation walk stalls after a few dozen steps.
        //
        // The escape must be a function of the CURRENT POINT ALONE, or two walks meeting at the same point
        // would continue differently and their collision would carry no information. So it ROTATES THE STEP
        // INDEX: try `S_{i}`, `S_{i+1}`, ... and take the first that does not come straight back. An earlier
        // version doubled instead; that is also point-determined but injects multiplicative structure - a
        // run of escapes maps `(a, b) -> (2^k a, 2^k b)`, so a cycle with `2^k = 1 (mod r)` yields
        // `db = 0` and forces a restart. One seed in ten then burnt 136130 restarts and 40M steps against
        // 412 steps for plain rho. Index rotation has no such structure.
        let step = |w: &mut Walk, escapes: &mut u64| {
            let i0 = part(w.pt);
            let mut chosen: Option<(usize, Pt, bool)> = None;
            let tries = if negation { PARTS } else { 1 };
            for k in 0..tries {
                let j = (i0 + k) % PARTS;
                let cand = c.add(w.pt, steps_pt[j]);
                let (np, flip) = if negation { canon(c, cand) } else { (cand, false) };
                if negation {
                    if np == w.pt {
                        continue; // degenerate: the step fixes the class
                    }
                    // would stepping on from `np` land straight back on `X`?
                    if np != Pt::Inf
                        && part(np) == j
                        && canon(c, c.add(np, steps_pt[j])).0 == w.pt
                    {
                        continue; // fruitless 2-cycle
                    }
                    if k > 0 {
                        *escapes += 1;
                    }
                }
                chosen = Some((j, np, flip));
                break;
            }
            // Every index came straight back (vanishingly rare): take the plain step and let Brent and the
            // restart path deal with it, rather than silently inventing a non-deterministic move.
            let (j, np, flip) = chosen.unwrap_or_else(|| {
                let cand = c.add(w.pt, steps_pt[i0]);
                let (np, flip) = if negation { canon(c, cand) } else { (cand, false) };
                (i0, np, flip)
            });
            let (mut na, mut nb) = ((w.a + sa[j]) % c.r, (w.b + sb[j]) % c.r);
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
                    table_redraws,
                    adds,
                    muls,
                    invs,
                };
            }
            step(&mut hare, &mut escapes);
            total_steps += 1;
            attempt_steps += 1;
            if attempt_steps > attempt_cap {
                restarts += 1;
                continue 'restart;
            }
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
                        table_redraws,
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
            let rp = solve(&c, g, q, 500 + rep, false, 40_000_000);
            let rn = solve(&c, g, q, 500 + rep, true, 40_000_000);
            assert!(rp.solved && rn.solved);
            plain += rp.adds;
            neg += rn.adds;
        }
        assert!(neg as f64 <= 1.4 * plain as f64, "plain={} neg={}", plain, neg);
    }
}
