//! Shared pieces of EXP-AMO-L1 / L2 / L4: labeled bases from the frozen
//! streams, the native `aps_single_relation` arms (standard APS `m=3`,
//! Split4, Expanded4), the frozen `S_3` quadratic and affine oracles.

use std::time::Duration;

use crypto_lib::cryptanalysis::aps_single_relation::{self as aps, Encoding, LabeledBase, LabeledPoint, RelationSearch};
use serde_json::{json, Value};

use crate::curve::{C, P};
use crate::ledger::{self, Phase};

/// A labeled point in the base: `(x, y)` canonical residues, label `(u, v)`,
/// with the point stored under the negation-map representative `y <= (p-1)/2`
/// (the native `LabeledBase` convention; the label is negated with the point).
#[derive(Clone, Debug)]
pub struct LPoint {
    pub pt: P,
    pub x: u64,
    pub y: u64,
    pub u: u64,
    pub v: u64,
}

/// Draw parts of labeled points in draw order from a frozen stream,
/// rejecting infinity and duplicate x (recorded).
pub fn draw_parts(
    c: &C,
    g: P,
    q: P,
    st: &mut crate::stream::Stream,
    sizes: &[usize],
) -> (Vec<Vec<LPoint>>, u64, Vec<Value>) {
    ledger::set_phase(Phase::Base);
    let mut parts: Vec<Vec<LPoint>> = vec![Vec::new(); sizes.len()];
    let mut rejected = 0;
    let mut rejections = Vec::new();
    let mut all: Vec<LPoint> = Vec::new();
    for (slot, &size) in sizes.iter().enumerate() {
        while parts[slot].len() < size {
            let u = st.below(c.r);
            let v = st.below(c.r);
            let (adds, doubles) = crypto_lib::cryptanalysis::prime_fast::combine_ops(u, v);
            ledger::bump(|o| {
                o.g_add += adds;
                o.g_double += doubles;
            });
            let Some(raw) = c.fc.combine(g, q, u, v) else {
                rejected += 1;
                rejections.push(json!({"reason": "point at infinity", "u": u, "v": v}));
                continue;
            };
            let (sign_pt, flipped) = c.fc.canonical_sign(raw);
            let (x, y) = c.xy(sign_pt);
            let (u, v) = if flipped {
                ((c.r - u) % c.r, (c.r - v) % c.r)
            } else {
                (u, v)
            };
            ledger::bump(|o| o.hash_probes += 1);
            if all.iter().any(|e| e.x == x) {
                rejected += 1;
                rejections.push(json!({"reason": "duplicate x", "u": u, "v": v}));
                continue;
            }
            let lp = LPoint { pt: sign_pt, x, y, u, v };
            parts[slot].push(lp.clone());
            all.push(lp);
        }
    }
    (parts, rejected, rejections)
}

pub fn parts_json(parts: &[Vec<LPoint>]) -> Value {
    Value::Array(
        parts
            .iter()
            .map(|part| {
                Value::Array(part.iter().map(|p| json!([p.x, p.y, p.u, p.v])).collect())
            })
            .collect(),
    )
}

/// Native `LabeledBase` view of the drawn parts.
pub fn native_base(parts: &[Vec<LPoint>]) -> LabeledBase {
    let mut points = std::collections::BTreeMap::new();
    for p in parts.iter().flatten() {
        points.insert(
            p.x,
            LabeledPoint {
                x: p.x,
                y: p.y,
                u: p.u,
                v: p.v,
            },
        );
    }
    LabeledBase {
        parts: parts.iter().map(|part| part.iter().map(|p| p.x).collect()).collect(),
        points,
        draws: parts.iter().map(|p| p.len()).sum(),
    }
}

/// Flatten a native base back to labeled points by x-coordinate lookup.
pub fn lookup<'a>(base: &'a LabeledBase, x: &u64) -> &'a LabeledPoint {
    base.points.get(x).expect("coordinate in base")
}

/// Run a native arm (`Encoding`) on a base and return its report plus the
/// native core work. Errors (for example the solver's field bound) are
/// returned as `Err(String)` and recorded by the caller.
pub fn native_arm(
    c: &C,
    g: P,
    q: P,
    base: &LabeledBase,
    encoding: Encoding,
    budget: Duration,
) -> Result<(aps::AlgebraReport, aps::CoreWork, Value), String> {
    aps::reset_core_work();
    ledger::set_phase(Phase::Solver);
    let start = std::time::Instant::now();
    // exhaustive complete-set solve (not the first-informative stop of `find_relation`)
    let system = aps::build_system(&c.fc, &base.parts, encoding)?;
    let report = aps::solve_system(&system, c.p, 24, budget)?;
    let recovery = aps::recover(&c.fc, g, q, base, &report.coordinate_sets)?;
    let core = aps::core_work();
    let ledger = crate::ledger::snapshot();
    let json_report = json!({
        "complete": report.complete, "timed_out": report.timed_out, "stopped_early": report.stopped_early,
        "coordinate_sets": report.coordinate_sets,
        "solver_calls": report.solver_calls, "solving_degree": report.solving_degree,
        "max_rows": report.max_rows, "max_columns": report.max_columns,
        "f4_field_multiplications": report.f4_field_multiplications,
        "root_diagnostics": report.roots.clone(),
        "native_core_work": core,
        "native_recovery": recovery,
        "ledger_native_phase": crate::json::ops_json(&ledger[2]),
        "wall_ms": start.elapsed().as_millis() as u64,
    });
    Ok((report, core, json_report))
}

/// Frozen `S_3` quadratic in the third abscissa `Y`:
/// `S_3(x1,x2,Y) = (x1-x2)^2 Y^2 - 2[(x1+x2)(x1 x2 + a) + 2b] Y + (x1 x2 - a)^2 - 4b(x1+x2)`,
/// returned as `(c2, c1, c0)` (counted field arithmetic).
pub fn s3_quadratic(f: &crate::curve::F, a: u64, b: u64, x1: u64, x2: u64) -> (u64, u64, u64) {
    let sum = f.add(x1, x2);
    let prod = f.mul(x1, x2);
    let diff = f.sub(x1, x2);
    let c2 = f.sq(diff);
    let c1 = f.mul(
        f.add(f.mul(sum, f.add(prod, a)), 2 * b % f.p),
        f.p - 2,
    );
    let c0 = f.sub(f.sq(f.sub(prod, a)), f.mul(4 * b % f.p, sum));
    (c2, c1, c0)
}

/// Evaluate the same polynomial without the ledger (oracle use).
pub fn s3_eval(p: u64, a: u64, b: u64, x1: u64, x2: u64, y: u64) -> u64 {
    let m = |x: u64, y: u64| (x as u128 * y as u128 % p as u128) as u64;
    let sum = (x1 + x2) % p;
    let prod = m(x1, x2);
    let diff = (x1 + p - x2) % p;
    let c2 = m(diff, diff);
    let c1 = (p - 2) % p * ((sum * (prod + a) % p + 2 * b % p) % p) % p;
    let c0 = (m((prod + p - a) % p, (prod + p - a) % p) + p - m(4 * b % p, sum)) % p;
    (m(c2, m(y, y)) + m(c1, y) + c0) % p
}

/// Roots of `c2 X^2 + c1 X + c0` over `F_p` (counted). Returns the list of
/// distinct roots in `F_p` and the number of conjugate pairs in `F_{p²} \\ F_p`.
pub fn quadratic_roots_fp(f: &crate::curve::F, c2: u64, c1: u64, c0: u64) -> (Vec<u64>, usize) {
    let p = f.p;
    if c2 == 0 {
        if c1 == 0 {
            return (vec![], 0);
        }
        let x = f.mul(f.neg(c0), f.inv(c1));
        return (vec![x], 0);
    }
    let disc = f.sub(f.sq(c1), f.mul(4 * c2 % p, c0));
    if disc == 0 {
        let x = f.mul(f.neg(c1), f.inv(f.mul(2 * c2 % p, 1)));
        return (vec![x], 0);
    }
    match f.sqrt(disc) {
        Some(s) => {
            let inv = f.inv(f.mul(2 * c2 % p, 1));
            let r1 = f.mul(f.sub(s, c1), inv);
            let r2 = f.mul(f.sub(f.neg(s), c1), inv);
            (vec![r1, r2], 0)
        }
        None => (vec![], 1),
    }
}

/// Affine group oracle (native `FastCurve`, no ledger): `Σ s_i P_i + anchor`
/// is the point at infinity.
pub fn oracle_zero(c: &C, pts: &[P], signs: &[i8], anchor: Option<P>) -> bool {
    let mut acc = anchor;
    for (p, &s) in pts.iter().zip(signs) {
        let p = if s == 1 { *p } else { c.neg(*p) };
        acc = c.fc.add(acc, Some(p));
    }
    acc.is_none()
}

/// All sign patterns of length `m` with the first sign `+1` (global negation fixed).
pub fn sign_patterns(m: usize) -> Vec<Vec<i8>> {
    (0..1usize << (m - 1))
        .map(|mask| {
            (0..m)
                .map(|i| if i == 0 || mask & (1 << (i - 1)) == 0 { 1 } else { -1 })
                .collect()
        })
        .collect()
}

/// Group-operation count of one native scalar multiplication `[k]P` /
/// `combine(u,v)` by the documented double-and-add formula
/// (`bits-1` doublings, `popcount-1` additions).
pub fn scalar_ops(k: u64) -> (u64, u64) {
    let bits = 64 - k.leading_zeros();
    ((k.count_ones() as u64).saturating_sub(1), (bits as u64).saturating_sub(1))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::F;

    #[test]
    fn frozen_s3_matches_the_native_system_polynomial() {
        // Native `build_system(Partitioned3)` is S_3(x1,x2,x3) plus the three
        // vanishing constraints; its first equation is the native S_3.
        let f = crate::fixtures::get("T211");
        let c = C::new(&f);
        let lifts: Vec<u64> = (0..f.p).filter(|&x| c.fc.lift_x(x).is_some()).take(3).collect();
        let parts = vec![vec![lifts[0]], vec![lifts[1]], vec![lifts[2]]];
        let sys = aps::build_system(&c.fc, &parts, Encoding::Partitioned3).unwrap();
        let (p, a, b) = (f.p, f.a, f.b);
        for (x1, x2, x3) in [(1u64, 2, 3), (5, 9, 200), (150, 7, 60)] {
            let native = crypto_lib::cryptanalysis::f4_fp::eval(&sys.equations()[0], &[x1, x2, x3], p);
            assert_eq!(native, s3_eval(p, a, b, x1, x2, x3), "native {:?} vs frozen formula at {x1},{x2},{x3}", sys.equations()[0]);
        }
    }

    #[test]
    fn quadratic_roots_round_trip() {
        let f = F::new(211);
        for c2 in 1..5u64 {
            for c1 in 0..7u64 {
                for c0 in 0..11u64 {
                    let (roots, fp2) = quadratic_roots_fp(&f, c2, c1, c0);
                    for &x in &roots {
                        assert_eq!((c2 * x * x + c1 * x + c0) % 211, 0);
                    }
                    assert!(fp2 == 0 || roots.is_empty());
                }
            }
        }
    }
}
