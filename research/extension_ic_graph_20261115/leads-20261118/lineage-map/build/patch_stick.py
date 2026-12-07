#!/usr/bin/env python3
"""STICK=1: the no-line-only Stickelberger parity screen (cube-root goal 3, cut C1).

Ports A's screen (jv_sieve_fast_m9.rs:1092 sqfree_and_disc_square, :1140
FrobBasis, :1193 lines_for_b_frob_stickelberger_m9) into the assembled
jv_sieve.rs, restricted to the cases that actually compute Frobenius columns
and to A's no-line verdicts.

Placement (round 2 of this lane; the first placement, a hook in
lines_for_b_hint, measured R_relations 1.059 on t0000 — a net loss, because
it ran on every B including the ones DEGSKIP/quadtab already make cheap):
the screen runs inside `factor_lazy_quads`, immediately after the DEGSKIP
feasibility test and before the column computation, gated on

    deg G = 8, listed quadratics empty, deg z >= 6,

which is exactly the subset whose original path computes
`frobenius(z, n/2)` columns plus the DDF gcds. `stick_parity_noline` returns
`Some(true)` only when BOTH

  (a) rest provably has no degree-4 divisor contributing to a line (A's
      Stickelberger cycle-type parity argument, with A's per-degree
      polarities: d=8: !disc_sq <=> r odd; d=7: disc_sq <=> r odd;
      d=6: !disc_sq <=> r odd, r = the number of irreducible factors of
      rest), AND
  (b) the original path would consume ZERO RNG draws on this B — in every
      screened-true case the distinct-degree groups have count 1 (need stays
      false, so edf_frob/edf_quads are never reached),

so returning the coarse factor list ([z] plus the stripped roots) leaves the
shared enumeration RNG stream, the factor order of every later B, and every
downstream output byte unchanged: divisors_of_degree on the coarse list
produces no degree-4 divisor exactly when the true factorisation has none
(atoms 8 / 3+5 / 7 / 6+1+1 / 7+1 contain no 4-sum). Every other case returns
None/false and the original path runs exactly as without the flag (the
screen's own charged work is then honest overhead on that subset).

Zero-draw + no-line case-checks (against the need-split rule and DEGSKIP of
factor_lazy_quads):
  (8, g2=0, !disc_sq):  (8) irreducible; DDF finds no group; [(z,8)] count=1
  (8, g2=0, disc_sq, xp4!=x): (3,5); cubic group count=1; no draws
  (7, g2=0, disc_sq):   (7) irreducible; DDF d=3 gcd=1; count=1
  (6, g2=0, !disc_sq):  (6) irreducible; DDF d=3 gcd=1; count=1
Cases with listed quadratics are unreachable at this placement: deg G = 8
with one quadratic and deg z >= 6 is DEGSKIP-infeasible (targets=[4]); with
two quadratics deg z <= 4 < 6. g2 != 0 cases fall through defensively.

Usage: python3 -I patch_stick.py <mini23 dir>
"""
import sys

path = sys.argv[1] + "/src/cryptanalysis/jv_sieve.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, f"anchor not unique/found: {old[:70]!r}"
    s = s.replace(old, new)


# S1: the flag, next to the qsplit flags.
sub("""fn degskip() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("DEGSKIP").is_ok_and(|v| v == "1"))
}""",
"""fn degskip() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("DEGSKIP").is_ok_and(|v| v == "1"))
}
fn stick() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("STICK").is_ok_and(|v| v == "1"))
}""")

# S2: the machinery, before lines_for_b.
sub("""pub fn lines_for_b(
    ring: &FpRing,""",
"""// ── STICK=1: no-line-only Stickelberger screen (cube-root goal 3, cut C1) ──
// Ported from the R10 hillclimb tree's screen (jv_sieve_fast_m9.rs:
// sqfree_and_disc_square :1092, FrobBasis :1140,
// lines_for_b_frob_stickelberger_m9 :1193). See patch_stick.py's docstring
// for the placement and the zero-draw / no-line case-checks.

/// `base^exp` in F_p by square-and-multiply, charged (A's `pow_small_fp`).
fn stick_pow_fp(ring: &FpRing, base: u64, exp: u64) -> u64 {
    let p = ring.p;
    let mut acc = 1u64;
    let mut b = base % p;
    let mut e = exp;
    let mut muls = 0u64;
    while e > 0 {
        if e & 1 == 1 {
            acc = mm(acc, b, p);
            muls += 1;
        }
        e >>= 1;
        if e > 0 {
            b = mm(b, b, p);
            muls += 1;
        }
    }
    ring.count(muls);
    acc
}

/// A's fused squarefreeness + discriminant-square decision
/// (`jv_sieve_fast_m9.rs:1092`): one Euclidean pass on (f, f') carrying the
/// resultant of leading coefficients with degree-parity sign flips.
/// `None` = f not squarefree (the caller falls back).
fn stick_sqfree_disc_square(ring: &FpRing, f: &[u64], sqrt_table: &[u64]) -> Option<bool> {
    let p = ring.p;
    let d = fdeg(f);
    if d < 2 {
        return Some(true);
    }
    let du = d as usize;
    let mut a = f.to_vec();
    let mut b = ring.deriv(f);
    let mut res = 1u64;
    let mut neg_flips = (du * (du - 1)) / 2;
    while !b.is_empty() {
        let m = fdeg(&a);
        let n = fdeg(&b);
        let b_lead = *b.last().unwrap();
        let pw = stick_pow_fp(ring, b_lead, m as u64);
        res = mm(res, pw, p);
        ring.count(1);
        if n == 0 {
            if (neg_flips & 1) != 0 && res != 0 {
                res = sm(p, res, p);
            }
            if res == 0 {
                return None;
            }
            super::jv_bitops::words(1);
            return Some(sqrt_table[res as usize] != u64::MAX);
        }
        if ((m * n) & 1) != 0 {
            neg_flips += 1;
        }
        let b_monic = ring.monic(&b);
        let r = ring.rem(&a, &b_monic);
        if r.is_empty() {
            return None;
        }
        a = b_monic;
        b = r;
    }
    None
}

/// A's `FrobBasis` (`jv_sieve_fast_m9.rs:1140`): `cols[j] = x^{j p} mod m`
/// built by squaring on even `j` and multiplying by `x^p` on odd `j`;
/// `apply(v) = sum_j v_j cols_j` is the linear Frobenius
/// `v(x) |-> v(x^p) mod m`, `<= d(d-1)` muls.
struct StickFrob {
    d: usize,
    cols: Vec<FpPoly>,
}

impl StickFrob {
    fn build(ring: &FpRing, xp: &[u64], m: &[u64]) -> Self {
        let d = fdeg(m) as usize;
        debug_assert!((2..=8).contains(&d));
        let mut cols: Vec<FpPoly> = Vec::with_capacity(d);
        cols.push(vec![1]);
        if d > 1 {
            cols.push(ring.rem(xp, m));
        }
        for j in 2..d {
            let c = if j % 2 == 0 {
                let sq = ring.mul(&cols[j / 2], &cols[j / 2]);
                ring.rem(&sq, m)
            } else {
                let pr = ring.mul(&cols[j - 1], xp);
                ring.rem(&pr, m)
            };
            cols.push(c);
        }
        Self { d, cols }
    }

    fn apply(&self, ring: &FpRing, v: &[u64]) -> FpPoly {
        if v.is_empty() {
            return Vec::new();
        }
        let mut out: FpPoly = Vec::new();
        let lim = v.len().min(self.d);
        for j in 0..lim {
            let vj = v[j];
            if vj == 0 {
                continue;
            }
            let col = &self.cols[j];
            for i in 0..col.len() {
                let ci = col[i];
                if ci != 0 {
                    while out.len() <= i {
                        out.push(0);
                    }
                    out[i] = am(out[i], mm(vj, ci, ring.p), ring.p);
                    ring.count(1);
                }
            }
        }
        trim(out)
    }
}

/// The screen's verdict on a root-stripped, monic `rest` (the placement in
/// `factor_lazy_quads` guarantees deg G = 8, no listed quadratics and
/// deg rest >= 6). `Some(true)` = no degree-4 divisor and zero RNG draws in
/// the original path (return the coarse factor list); `None` = fall through.
///
/// No quadratic factor of `rest` needs to be searched for: the placement
/// gates on `quads.is_empty()`, and the quadtab invariant (the table lists
/// every quadratic factor of G — the quads path's DDF loop starts at d = 3
/// precisely because the table removed the degree-1/2 factors) makes
/// gcd(rest, x^{p^2} - x) = 1 structurally, so the g2 computation of A's
/// screen is redundant here and is not performed.
fn stick_parity_noline(ring: &FpRing, sqrt_tab: &[u64], rest: &[u64]) -> Option<bool> {
    let p = ring.p;
    let dr = fdeg(rest);
    if dr < 6 || dr > 8 {
        return None;
    }
    let disc_sq = stick_sqfree_disc_square(ring, rest, sqrt_tab)?;
    match dr {
        8 => {
            if !disc_sq {
                Some(true) // (8) irreducible: atoms [8]; no 4-sum.
            } else {
                // (3,5) or (4,4): distinguish by x^{p^4} == x, via A's
                // squaring-built FrobBasis (<= 56 muls per application).
                let xp = ring.powmod_x(p as u128, rest);
                let frob = StickFrob::build(ring, &xp, rest);
                let xp2 = frob.apply(ring, &xp);
                let xp3 = frob.apply(ring, &xp2);
                let xp4 = frob.apply(ring, &xp3);
                let is_x = xp4.len() == 2 && xp4[0] == 0 && xp4[1] == 1;
                // (3,5): no 4-sum; (4,4): a line exists, fall through.
                Some(!is_x)
            }
        }
        7 => Some(disc_sq), // (7): no 4-sum; (3,4): a line exists, fall through.
        6 => Some(!disc_sq), // (6): no 4-sum; (3,3): a line exists and the original draws, fall through.
        _ => None,
    }
}

pub fn lines_for_b(
    ring: &FpRing,""")

# S3: the hook inside factor_lazy_quads, exactly where the column work starts.
sub("""            if !feasible {
                for (g, _) in groups {
                    out.push((g, 1));
                }
                out.push((z, 1));
                return out;
            }
        }
        // no factor of degree 1 or 2 is left: degree 3 to 5 is irreducible""",
"""            if !feasible {
                for (g, _) in groups {
                    out.push((g, 1));
                }
                out.push((z, 1));
                return out;
            }
        }
        // STICK=1 (cube-root goal 3, C1): the no-line-only Stickelberger
        // parity screen, placed exactly where the column work would start.
        // Fires only for deg G = 8, no listed quadratics and deg z >= 6;
        // returns the coarse factor list (groups is empty here) when the
        // parity argument proves no degree-4 divisor exists and the original
        // path would draw zero RNG (patch_stick.py's case-checks), leaving
        // the enumeration stream and every output byte unchanged. Every
        // other case falls through to the columns.
        if stick() && quads.is_empty() && fdeg(a) == 8 && fdeg(&z) >= 6 {
            if let Some(true) = stick_parity_noline(self, sqrt_tab, &z) {
                out.push((z, 1));
                return out;
            }
        }
        // no factor of degree 1 or 2 is left: degree 3 to 5 is irreducible""")

open(path, "w").write(s)
print("stick patch applied")
