// The helpers are generic over `Field`; at `Fp` the `.clone()` calls that a
// non-`Copy` field needs trip `clippy::clone_on_copy`.
#![allow(clippy::clone_on_copy)]

//! Differential and end-to-end tests of the fast exact kernels.
//!
//! Three oracles check the new code:
//!
//! * the merged prime-field implementation in the parent module (`FastNet`,
//!   `WeightOracle`, `sphere_sum`, `extract_witness`);
//! * brute force by repeated point addition;
//! * for the line evaluator and the closed-form gate, the recursive evaluator
//!   and the defining sum (3.9) of this module.
//!
//! Every random choice comes from [`Rng`] with the fixed seeds in [`SEEDS`],
//! so a run is reproducible without external seed files.  Tests whose name
//! contains `_ledger_` print cost or timing tables and assert only equality of
//! outputs; the slow ones are opt-in (`--ignored`).

use super::curve::Curve;
use super::field::{
    irreducible_modulus, is_irreducible, reset_ops, take_ops, Counted, Field, Fp, Fq, OpCounts,
};
use super::net::{iadd, iscale, Net, E1};
use super::search::{isqrt, recover_order, search_log, solve, sphere_sums, Gate, Params};
use super::{build_chain, FastNet, WeightOracle};

/// Fixed seeds of the samplers, by test.
pub const SEEDS: [(&str, u64); 10] = [
    ("fast_field_axioms_all_characteristics", 0xF1E1D_0001),
    ("fast_curve_group_law_and_point_count", 0xC0FFE_E0002),
    ("fast_net_matches_reference_prime_fields", 0xBEEF_0003),
    ("fast_line_evaluator_matches_recursive", 0xA11CE_0004),
    ("fast_gate_closed_form_matches_defining_sum", 0xD00D_0005),
    ("fast_solver_matches_brute_force_sweep", 0x5EE1_0006),
    ("fast_paper_parameters_sphere_branch", 0x900D_0007),
    ("fast_toy_parameters_sphere_branch_sweep", 0x7001_0008),
    ("fast_ledger_f47", 0x1E66_0009),
    ("fast_ledger_p8191", 0x1E66_000A),
];

fn seed(name: &str) -> u64 {
    SEEDS
        .iter()
        .find(|&&(n, _)| n == name)
        .map(|&(_, s)| s)
        .unwrap_or(1)
}

/// xorshift64; deterministic and dependency-free.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed | 1)
    }
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn below(&mut self, n: u64) -> u64 {
        if n == 0 {
            0
        } else {
            self.next() % n
        }
    }
    fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + self.below((hi - lo + 1).max(1) as u64) as i64
    }
}

// ---------------------------------------------------------------------------
// Generic helpers
// ---------------------------------------------------------------------------

/// Smooth curves with small coefficients, in a deterministic order.
fn curves_for<F: Field>(ctx: &F, seed: u64, want: usize) -> Vec<Curve<F>> {
    let mut rng = Rng::new(seed);
    let span = ctx.size().min(64);
    let mut out = Vec::new();
    let mut attempts = 0usize;
    while out.len() < want && attempts < 4000 {
        attempts += 1;
        let c: Vec<F> = (0..5).map(|_| ctx.element(rng.below(span))).collect();
        if c.iter().all(|x| x.is_zero()) {
            continue;
        }
        if let Some(curve) = Curve::new([
            c[0].clone(),
            c[1].clone(),
            c[2].clone(),
            c[3].clone(),
            c[4].clone(),
        ]) {
            out.push(curve);
        }
    }
    out
}

fn short_curve<F: Field>(ctx: &F, a: i64, b: i64) -> Curve<F> {
    short_curve_opt(ctx, a, b).expect("smooth short curve")
}

fn short_curve_opt<F: Field>(ctx: &F, a: i64, b: i64) -> Option<Curve<F>> {
    Curve::new([
        ctx.zero(),
        ctx.zero(),
        ctx.zero(),
        ctx.of_i64(a),
        ctx.of_i64(b),
    ])
}

/// `table[index(s^2)] = index(s)` in odd characteristic and
/// `table[index(u^2 + u)] = index(u)` in characteristic two, over the whole
/// field.  For small fields only.
fn quad_table<F: Field>(ctx: &F) -> Vec<u64> {
    let size = ctx.size();
    assert!(size <= 1 << 20, "quad_table is for small fields");
    let char2 = ctx.characteristic() == 2;
    let mut table = vec![u64::MAX; size as usize];
    for i in 0..size {
        let e = ctx.element(i);
        let key = if char2 {
            e.square().add(&e)
        } else {
            e.square()
        };
        let k = key.index() as usize;
        if table[k] == u64::MAX {
            table[k] = i;
        }
    }
    table
}

/// The ordinates `y` with `(x, y)` on the curve.
fn ordinates<F: Field>(curve: &Curve<F>, x: &F, table: &[u64]) -> Vec<F> {
    let ctx = &curve.a1;
    let char2 = ctx.characteristic() == 2;
    let l = curve.ell(x);
    let n = curve.rhs(x);
    let mut out = Vec::new();
    if char2 {
        if l.is_zero() {
            // y^2 = N: the single root N^{2^{m-1}}.
            let mut root = n.clone();
            for _ in 1..ctx.degree().max(1) {
                root = root.square();
            }
            out.push(root);
        } else {
            let c = n.mul(&l.inv().unwrap().square());
            let u = table[c.index() as usize];
            if u != u64::MAX {
                let y = l.mul(&ctx.element(u));
                out.push(y.clone());
                out.push(y.add(&l));
            }
        }
    } else {
        let d = l.square().add(&n.mul_i64(4));
        if d.is_zero() {
            out.push(l.neg().div(&ctx.of_i64(2)));
        } else {
            let s = table[d.index() as usize];
            if s != u64::MAX {
                let s = ctx.element(s);
                out.push(l.neg().add(&s).div(&ctx.of_i64(2)));
                out.push(l.neg().sub(&s).div(&ctx.of_i64(2)));
            }
        }
    }
    out.retain(|y| curve.on_curve(&Some((x.clone(), y.clone()))));
    out
}

fn all_points<F: Field>(curve: &Curve<F>, table: &[u64]) -> Vec<(F, F)> {
    let ctx = &curve.a1;
    let mut out = Vec::new();
    for i in 0..ctx.size() {
        let x = ctx.element(i);
        for y in ordinates(curve, &x, table) {
            out.push((x.clone(), y));
        }
    }
    out
}

/// Order by repeated addition.
fn order_of<F: Field>(curve: &Curve<F>, p: &(F, F)) -> u64 {
    let mut acc = Some(p.clone()); // [n] P
    let mut n = 1u64;
    while let Some(pt) = acc {
        acc = curve.add(&Some(pt), &Some(p.clone()));
        n += 1;
        assert!(n <= 1 << 34, "order search ran away");
    }
    n
}

/// Least `x >= 0` with `[x] P = Q`, by repeated addition.
fn least_log<F: Field>(curve: &Curve<F>, p: &(F, F), q: &Option<(F, F)>) -> Option<u64> {
    match q {
        None => Some(0),
        Some(q) => {
            let mut acc = Some(p.clone());
            let mut i = 1u64;
            while let Some(pt) = acc {
                if &pt == q {
                    return Some(i);
                }
                acc = curve.add(&Some(pt), &Some(p.clone()));
                i += 1;
                assert!(i <= 1 << 34, "logarithm search ran away");
            }
            None
        }
    }
}

/// Targets for a base: `O`, `P`, `-P`, six multiples, three field points.
fn targets_for<F: Field>(
    curve: &Curve<F>,
    p: &(F, F),
    r: u64,
    points: &[(F, F)],
    rng: &mut Rng,
) -> Vec<Option<(F, F)>> {
    let mut targets: Vec<Option<(F, F)>> = vec![None, Some(p.clone()), curve.neg(&Some(p.clone()))];
    for _ in 0..6 {
        targets.push(curve.mul_u64(rng.below(r), &Some(p.clone())));
    }
    for _ in 0..3 {
        targets.push(Some(
            points[rng.below(points.len() as u64) as usize].clone(),
        ));
    }
    targets
}

/// Run [`solve`] on each target, in both search modes, against brute force.
fn check_targets<F: Field>(
    curve: &Curve<F>,
    p: &(F, F),
    r: u64,
    count: u64,
    prm: &Params,
    targets: &[Option<(F, F)>],
    label: &str,
) -> usize {
    let mut cases = 0usize;
    for exhaustive in [false, true] {
        for q in targets {
            let got = solve(curve, &Some(p.clone()), q, count, prm, exhaustive);
            assert_eq!(got.order, r, "{label}: order (exhaustive={exhaustive})");
            assert_eq!(
                got.log,
                least_log(curve, p, q),
                "{label}: logarithm (exhaustive={exhaustive})"
            );
            cases += 1;
        }
    }
    cases
}

/// Sampled bases, plus up to three points of order at most 12 so that small
/// 2- and p-blocks are exercised, plus a zero base.
fn check_solve<F: Field>(
    curve: &Curve<F>,
    points: &[(F, F)],
    prm: &Params,
    rng: &mut Rng,
    bases: usize,
    label: &str,
) -> usize {
    let count = curve.count_points();
    assert_eq!(count as usize, points.len() + 1, "{label}: point count");
    let mut chosen: Vec<(F, F)> = Vec::new();
    for _ in 0..bases {
        chosen.push(points[rng.below(points.len() as u64) as usize].clone());
    }
    for _ in 0..points.len().min(400) {
        let p = &points[rng.below(points.len() as u64) as usize];
        let r = order_of(curve, p);
        if r <= 12 && !chosen.contains(p) {
            chosen.push(p.clone());
        }
        if chosen.len() >= bases + 3 {
            break;
        }
    }
    let mut cases = 0usize;
    for p in &chosen {
        let r = order_of(curve, p);
        let targets = targets_for(curve, p, r, points, rng);
        cases += check_targets(curve, p, r, count, prm, &targets, label);
    }
    let got = solve(curve, &None, &None, count, prm, false);
    assert_eq!(
        (got.log, got.order),
        (Some(0), 1),
        "{label}: zero base, zero target"
    );
    if let Some(q) = points.first() {
        let got = solve(curve, &None, &Some(q.clone()), count, prm, false);
        assert_eq!(
            (got.log, got.order),
            (None, 1),
            "{label}: zero base, nonzero target"
        );
    }
    cases
}

fn admissible_bases<F: Field>(
    curve: &Curve<F>,
    points: &[(F, F)],
    rng: &mut Rng,
    rank: usize,
) -> Option<Vec<(F, F)>> {
    if points.is_empty() {
        return None;
    }
    for _ in 0..64 {
        let p = &points[rng.below(points.len() as u64) as usize];
        if curve.zval(&p.0, &p.1).is_zero() {
            continue;
        }
        if rank == 1 {
            return Some(vec![p.clone()]);
        }
        let q = &points[rng.below(points.len() as u64) as usize];
        if Net::new(curve.clone(), vec![p.clone(), q.clone()]).is_some() {
            return Some(vec![p.clone(), q.clone()]);
        }
    }
    None
}

fn ref_curve(c: &Curve<Fp>) -> super::Curve {
    let f = |x: &Fp| x.to_i64().unwrap() as u64;
    super::Curve::new(c.a1.p, [f(&c.a1), f(&c.a2), f(&c.a3), f(&c.a4), f(&c.a6)]).unwrap()
}

fn ref_point(pt: &(Fp, Fp)) -> (u64, u64) {
    (pt.0.to_i64().unwrap() as u64, pt.1.to_i64().unwrap() as u64)
}

fn fp_pair(p: u64, x: u64, y: u64) -> (Fp, Fp) {
    (Fp::new(p, x), Fp::new(p, y))
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 1;
    }
    true
}

/// The largest prime at most `n`.
fn prime_at_most(n: u64) -> u64 {
    (2..=n).rev().find(|&x| is_prime(x)).expect("a prime")
}

/// A point on the short curve over `F_p` above `x`, by Tonelli–Shanks.
fn point_above(curve: &Curve<Fp>, x: u64) -> Option<(Fp, Fp)> {
    let p = curve.a1.p;
    let xf = Fp::new(p, x);
    let y = Fp::new(p, curve.rhs(&xf).to_i64().unwrap() as u64).sqrt()?;
    let pt = (xf, y);
    curve.on_curve(&Some(pt.clone())).then_some(pt)
}

/// The odd block size of a curve order: the order with the powers of 2 and of
/// the characteristic removed.
fn odd_block(count: u64, characteristic: u64) -> u64 {
    let mut odd = count;
    while odd.is_multiple_of(2) {
        odd /= 2;
    }
    while odd.is_multiple_of(characteristic) {
        odd /= characteristic;
    }
    odd
}

/// A short curve over `F_p` with a point whose order is odd and lies in
/// `(lo, hi)`; searched deterministically.  Returns the curve, the point, its
/// order and the curve order.
fn odd_order_instance(
    p: u64,
    seed_value: u64,
    lo: u64,
    hi: u64,
) -> (Curve<Fp>, (Fp, Fp), u64, u64) {
    assert!(is_prime(p) && p > 3);
    let ctx = Fp::new(p, 0);
    let mut rng = Rng::new(seed_value);
    loop {
        let a = rng.below(1000) as i64;
        let b = rng.below(1000) as i64;
        let Some(curve) = short_curve_opt(&ctx, a, b) else {
            continue;
        };
        let count = curve.count_points();
        let projected = count / odd_block(count, p);
        for _ in 0..24 {
            let Some(r0) = point_above(&curve, rng.below(p)) else {
                continue;
            };
            let Some(base) = curve.mul_u64(projected, &Some(r0)) else {
                continue;
            };
            let r = order_of(&curve, &base);
            if r > lo && r < hi && !r.is_multiple_of(2) {
                return (curve, base, r, count);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// The merged evaluation path, generic and countable
// ---------------------------------------------------------------------------

/// `sphere_sum` of the merged module: every digit vector of the sphere is
/// visited and each probe takes the defining sum (3.9).  One oracle serves the
/// whole search, as in the merged module, so net values stay cached.
fn naive_sphere_sum<F: Field>(gate: &mut Gate<F>, c: i64, k: u32, j: u64, b: u64) -> F {
    if k == 0 {
        return if j == 0 {
            gate.omega_sum(gate.probe(c))
        } else {
            gate.net.curve.a1.zero()
        };
    }
    let r = isqrt(j) as i64;
    let place = b.pow(k - 1) as i64;
    let mut total = gate.net.curve.a1.zero();
    for x in -r..=r {
        let xx = (x * x) as u64;
        if xx > j {
            continue;
        }
        total = total.add(&naive_sphere_sum(gate, c + x * place, k - 1, j - xx, b));
    }
    total
}

fn naive_extract<F: Field>(gate: &mut Gate<F>, c: i64, k: u32, j: u64, b: u64) -> Option<i64> {
    if k == 0 {
        return if j == 0 && !gate.omega_sum(gate.probe(c)).is_zero() {
            Some(c)
        } else {
            None
        };
    }
    let r = isqrt(j) as i64;
    let place = b.pow(k - 1) as i64;
    for x in -r..=r {
        let xx = (x * x) as u64;
        if xx > j {
            continue;
        }
        if !naive_sphere_sum(gate, c + x * place, k - 1, j - xx, b).is_zero() {
            if let Some(i) = naive_extract(gate, c + x * place, k - 1, j - xx, b) {
                return Some(i);
            }
        }
    }
    None
}

/// The order search of Section 4.2 on the merged evaluation path: direct
/// multiples, then every `(k0, A, J)` sphere with extraction at the first
/// nonzero sum.  Returns the witness and its `k0`.
fn naive_order_search<F: Field>(
    curve: &Curve<F>,
    base: &(F, F),
    annihilator: u64,
    prm: &Params,
) -> Option<(u64, u32)> {
    let mut acc: super::curve::Point<F> = Some(base.clone());
    for i in 1..=prm.direct_limit() {
        if acc.is_none() {
            return Some((i, 0));
        }
        acc = curve.add(&acc, &Some(base.clone()));
    }
    let chain = build_chain(annihilator, prm.b, prm.g as usize);
    let net = Net::new(curve.clone(), vec![base.clone()]).unwrap();
    let mut gate = Gate::new(net, chain).unwrap();
    for k0 in 1..prm.a as u32 {
        let bk = prm.b.pow(k0);
        for big_a in (4 * prm.a)..=(prm.direct_limit() + 1) {
            let c = (big_a * bk) as i64;
            for j in 0..=prm.j_star {
                if !naive_sphere_sum(&mut gate, c, k0, j, prm.b).is_zero() {
                    let i = naive_extract(&mut gate, c, k0, j, prm.b)?;
                    if i > 0 {
                        return Some((i as u64, k0));
                    }
                }
            }
        }
    }
    None
}

/// The logarithm search of Section 4.2 on the merged evaluation path.
fn naive_log_search<F: Field>(
    curve: &Curve<F>,
    base: &(F, F),
    target: &(F, F),
    order: u64,
    k0: u32,
    annihilator: u64,
    prm: &Params,
) -> Option<u64> {
    let chain = build_chain(annihilator, prm.b, prm.g as usize);
    let net = Net::new(curve.clone(), vec![base.clone(), target.clone()]).unwrap();
    let mut gate = Gate::new(net, chain).unwrap();
    let bk = prm.b.pow(k0);
    for big_a in 0..=order.div_ceil(bk) {
        let c = (big_a * bk) as i64;
        for j in 0..=prm.j_star {
            if !naive_sphere_sum(&mut gate, c, k0, j, prm.b).is_zero() {
                let i = naive_extract(&mut gate, c, k0, j, prm.b)?;
                let x = i.rem_euclid(order as i64) as u64;
                if curve.mul_u64(x, &Some(base.clone())) == Some(target.clone()) {
                    return Some(x);
                }
            }
        }
    }
    None
}

fn counted_curve(curve: &Curve<Fp>) -> Curve<Counted<Fp>> {
    let zero = Counted(curve.a1.zero());
    Curve::new([
        zero.zero(),
        zero.zero(),
        zero.zero(),
        zero.of_i64(curve.a4.to_i64().unwrap()),
        zero.of_i64(curve.a6.to_i64().unwrap()),
    ])
    .unwrap()
}

fn counted(pt: &(Fp, Fp)) -> (Counted<Fp>, Counted<Fp>) {
    (Counted(pt.0.clone()), Counted(pt.1.clone()))
}

struct Ledger {
    order: Option<u64>,
    k0: u32,
    log: Option<u64>,
    order_ops: OpCounts,
    log_ops: OpCounts,
}

/// Both searches on one path, with the field operations counted.
fn run_path<F: Field>(
    curve: &Curve<F>,
    base: &(F, F),
    target: &(F, F),
    annihilator: u64,
    k_fast: Option<u32>,
    prm: &Params,
    merged_path: bool,
) -> Ledger {
    reset_ops();
    let (order, k0, order_ops) = if merged_path {
        let got = naive_order_search(curve, base, annihilator, prm);
        (got.map(|g| g.0), got.map(|g| g.1).unwrap_or(0), take_ops())
    } else {
        let got = recover_order(curve, base, annihilator, prm, false);
        (got.order, got.k0, take_ops())
    };
    let k0 = k_fast.unwrap_or(k0);
    let log = if order.unwrap_or(0) <= 1 {
        None
    } else if merged_path {
        naive_log_search(
            curve,
            base,
            target,
            order.unwrap_or(0),
            k0,
            annihilator,
            prm,
        )
    } else {
        search_log(
            curve,
            base,
            &Some(target.clone()),
            order.unwrap_or(0),
            k0,
            annihilator,
            prm,
        )
        .log
    };
    let log_ops = take_ops();
    Ledger {
        order,
        k0,
        log,
        order_ops,
        log_ops,
    }
}

fn ledger_row(name: &str, query: &str, path: &str, ops: &OpCounts) {
    println!(
        "| {name} | {query} | {path} | {} | {} | {:.1} |",
        ops.mul,
        ops.inv,
        ops.mul as f64 + 20.0 * ops.inv as f64
    );
}

fn ledger_header() {
    println!();
    println!("| instance | query | path | mul | inv | mul + 20 inv |");
    println!("|:--|:--|:--|--:|--:|--:|");
}

/// Compare the two paths on one instance: same order, same logarithm, and the
/// counted operations of each.
fn compare_paths<F: Field>(
    curve: &Curve<F>,
    base: &(F, F),
    target: &(F, F),
    annihilator: u64,
    prm: &Params,
    name: &str,
    k_log: u64,
) {
    let fast = run_path(curve, base, target, annihilator, None, prm, false);
    let merged = run_path(curve, base, target, annihilator, Some(fast.k0), prm, true);
    assert_eq!(fast.order, merged.order);
    assert_eq!(fast.k0, merged.k0, "both paths keep the same k0");
    assert_eq!((fast.log, merged.log), (Some(k_log), Some(k_log)));
    ledger_row(name, "order", "merged path", &merged.order_ops);
    ledger_row(name, "order", "fast path", &fast.order_ops);
    ledger_row(
        name,
        &format!("log {k_log}"),
        "merged path",
        &merged.log_ops,
    );
    ledger_row(name, &format!("log {k_log}"), "fast path", &fast.log_ops);
    assert!(
        fast.order_ops.mul + 20 * fast.order_ops.inv
            < merged.order_ops.mul + 20 * merged.order_ops.inv,
        "order: fast {:?} merged {:?}",
        fast.order_ops,
        merged.order_ops
    );
    assert!(
        fast.log_ops.mul + 20 * fast.log_ops.inv < merged.log_ops.mul + 20 * merged.log_ops.inv,
        "log: fast {:?} merged {:?}",
        fast.log_ops,
        merged.log_ops
    );
}

// ---------------------------------------------------------------------------
// Field and curve
// ---------------------------------------------------------------------------

#[test]
fn fast_field_axioms_all_characteristics() {
    let cases = [
        (2u64, 1usize),
        (2, 3),
        (2, 5),
        (2, 8),
        (3, 1),
        (3, 4),
        (3, 6),
        (5, 2),
        (5, 4),
        (7, 3),
        (13, 2),
        (101, 1),
    ];
    for (p, n) in cases {
        let modulus = irreducible_modulus(p, n);
        assert!(is_irreducible(&modulus, p), "modulus p={p} n={n}");
        let ctx = Fq::extension(p, n);
        assert_eq!((ctx.degree(), ctx.characteristic()), (n, p));
        let size = ctx.size();
        assert_eq!((0..n).map(|_| p as u128).product::<u128>() as u64, size);
        let mut rng = Rng::new(seed("fast_field_axioms_all_characteristics") ^ (p * 31 + n as u64));
        for _ in 0..200 {
            let a = ctx.element(rng.below(size));
            let b = ctx.element(rng.below(size));
            let c = ctx.element(rng.below(size));
            assert_eq!(a.mul(&b), b.mul(&a));
            assert_eq!(a.mul(&b).mul(&c), a.mul(&b.mul(&c)));
            assert_eq!(a.mul(&b.add(&c)), a.mul(&b).add(&a.mul(&c)));
            assert_eq!(a.sub(&a), ctx.zero());
            assert_eq!(a.add(&ctx.zero()), a);
            if a.is_zero() {
                assert!(a.inv().is_none());
            } else {
                let ia = a.inv().unwrap();
                assert_eq!(a.mul(&ia), ctx.one());
                assert_eq!(ia.mul(&a), ctx.one());
                assert_eq!(a.div(&a), ctx.one());
            }
        }
        if size <= 1 << 16 {
            for i in 0..size {
                assert_eq!(ctx.element(i).index(), i);
            }
        }
    }
    for p in [2u64, 3, 5, 7, 13, 101, 65537] {
        for v in 1..p.min(500) {
            let a = Fp::new(p, v);
            assert_eq!(a.mul(&a.inv().unwrap()), Fp::new(p, 1));
            assert_eq!(
                a.square().sqrt().expect("a square has a root").square(),
                a.square()
            );
        }
        assert!(Fp::new(p, 0).inv().is_none());
    }
    assert_eq!(
        (1..101u64)
            .filter(|&v| Fp::new(101, v).sqrt().is_none())
            .count(),
        50,
        "half of the nonzero residues are non-squares"
    );
    // Every nonzero residue is a square or a non-square, never both.
    for v in 1..101u64 {
        match Fp::new(101, v).sqrt() {
            Some(root) => assert_eq!(root.square(), Fp::new(101, v)),
            None => assert_eq!(Fp::new(101, v).pow(50), Fp::new(101, 100)),
        }
    }
}

#[test]
fn fast_curve_group_law_and_point_count() {
    for (p, n) in [
        (2u64, 1usize),
        (2, 2),
        (2, 3),
        (2, 4),
        (3, 1),
        (3, 2),
        (3, 3),
        (5, 1),
        (5, 2),
        (7, 1),
        (7, 2),
        (11, 1),
        (13, 1),
        (47, 1),
    ] {
        let ctx = Fq::extension(p, n);
        let table = quad_table(&ctx);
        let curves = curves_for(
            &ctx,
            seed("fast_curve_group_law_and_point_count") ^ (p * 131 + n as u64),
            3,
        );
        assert_eq!(curves.len(), 3, "three smooth curves for p={p} n={n}");
        let hasse = 2 * (ctx.size() as f64).sqrt().ceil() as u128 + 1;
        for (ci, curve) in curves.iter().enumerate() {
            let points = all_points(curve, &table);
            assert_eq!(
                curve.count_points() as usize,
                points.len() + 1,
                "p={p} n={n} curve={ci}"
            );
            assert!(
                (points.len() as u128).abs_diff(ctx.size() as u128) <= hasse,
                "Hasse p={p} n={n} curve={ci}"
            );
            let mut rng = Rng::new(
                seed("fast_curve_group_law_and_point_count") ^ (p * 977 + n as u64) ^ ci as u64,
            );
            for _ in 0..30.min(points.len()) {
                let a = &points[rng.below(points.len() as u64) as usize];
                let b = &points[rng.below(points.len() as u64) as usize];
                let c = &points[rng.below(points.len() as u64) as usize];
                let (pa, pb, pc) = (Some(a.clone()), Some(b.clone()), Some(c.clone()));
                assert_eq!(
                    curve.add(&curve.add(&pa, &pb), &pc),
                    curve.add(&pa, &curve.add(&pb, &pc))
                );
                assert_eq!(curve.add(&pa, &curve.neg(&pa)), None);
                assert_eq!(curve.add(&pa, &None), pa);
                assert_eq!(curve.neg(&curve.neg(&pa)), pa);
                let k = rng.below(200);
                let mut repeated: super::curve::Point<Fq> = None;
                for _ in 0..k {
                    repeated = curve.add(&repeated, &pa);
                }
                assert_eq!(curve.mul_u64(k, &pa), repeated);
                assert_eq!(curve.mul(k as i64, &pa), repeated);
                assert_eq!(curve.mul(-(k as i64), &pa), curve.neg(&repeated));
            }
        }
        // Singular equations are rejected in every characteristic.
        let (z, o) = (ctx.zero(), ctx.one());
        assert!(Curve::new([z.clone(), z.clone(), z.clone(), z.clone(), z.clone()]).is_none());
        let singular = if p == 2 {
            // y^2 + xy = x^3 has a_6 = a_4^2.
            Curve::new([o.clone(), z.clone(), z.clone(), z.clone(), z.clone()])
        } else {
            // y^2 = x^3 + x^2 = x^2 (x + 1) has a node at the origin.
            Curve::new([z.clone(), o.clone(), z.clone(), z.clone(), z.clone()])
        };
        assert!(
            singular.is_none(),
            "p={p} n={n}: a singular equation was accepted"
        );
    }
    // Smooth equations that the singular examples border: y^2 + y = x^3 over
    // F_2, and y^2 = x^3 + x over F_71.
    assert!(Curve::new([
        Fp::new(2, 0),
        Fp::new(2, 0),
        Fp::new(2, 1),
        Fp::new(2, 0),
        Fp::new(2, 0)
    ])
    .is_some());
    assert!(short_curve_opt(&Fp::new(71, 0), 1, 0).is_some());
}

#[test]
fn fast_reference_discriminant_regression() {
    // Over F_71 the smooth curve y^2 + xy = x^3 + x + 1 (Delta = -424 = 2 mod 71)
    // was rejected by a sign error on the b2 b4 b6 term of the merged discriminant.
    let cv = super::Curve::new(71, [1, 0, 0, 1, 1]).expect("smooth over F_71");
    assert!(cv.on_curve(Some((0, 1))));
    // y^2 = x^3 - 3x + 2 = (x-1)^2 (x+2) has a node at (1, 0).
    assert!(
        super::Curve::new(71, [0, 0, 0, 68, 2]).is_none(),
        "a nodal curve was accepted"
    );
    let generic = Curve::new([
        Fp::new(71, 1),
        Fp::new(71, 0),
        Fp::new(71, 0),
        Fp::new(71, 1),
        Fp::new(71, 1),
    ])
    .expect("smooth over F_71");
    assert_eq!(generic.count_points(), cv.order());
}

// ---------------------------------------------------------------------------
// Net
// ---------------------------------------------------------------------------

#[test]
fn fast_net_matches_reference_prime_fields() {
    for p in [2u64, 3, 5, 13, 47] {
        let ctx = Fp::new(p, 0);
        let table = quad_table(&ctx);
        let mut rng = Rng::new(seed("fast_net_matches_reference_prime_fields") ^ p);
        for curve in curves_for(&ctx, seed("fast_net_matches_reference_prime_fields") + p, 3) {
            let points = all_points(&curve, &table);
            for rank in 1..=2 {
                for _ in 0..4 {
                    let Some(bases) = admissible_bases(&curve, &points, &mut rng, rank) else {
                        continue;
                    };
                    let mut net = Net::new(curve.clone(), bases.clone()).unwrap();
                    let rc = ref_curve(&curve);
                    let mut reference =
                        FastNet::new(&rc, &bases.iter().map(ref_point).collect::<Vec<_>>());
                    for _ in 0..80 {
                        let v = [rng.range(-40, 40), rng.range(-40, 40)];
                        if v == [0, 0] || (rank == 1 && v[1] != 0) {
                            continue;
                        }
                        assert_eq!(
                            net.w(v).to_i64(),
                            Some(reference.w(&v) as i64),
                            "W_{v:?} p={p} rank={rank}"
                        );
                        assert_eq!(net.w(v).is_zero(), net.point(v).is_none());
                    }
                }
            }
        }
    }
}

#[test]
fn fast_line_evaluator_matches_recursive() {
    let mut total_zeros = 0usize;
    for (p, n) in [
        (2u64, 1usize),
        (2, 3),
        (3, 1),
        (3, 2),
        (5, 2),
        (7, 2),
        (13, 1),
        (47, 1),
    ] {
        let ctx = Fq::extension(p, n);
        let table = quad_table(&ctx);
        let mut rng =
            Rng::new(seed("fast_line_evaluator_matches_recursive") ^ (p * 977 + n as u64));
        for curve in curves_for(
            &ctx,
            seed("fast_line_evaluator_matches_recursive") + p * 977 + n as u64,
            2,
        ) {
            let points = all_points(&curve, &table);
            for rank in 1..=2 {
                for _ in 0..5 {
                    let Some(bases) = admissible_bases(&curve, &points, &mut rng, rank) else {
                        continue;
                    };
                    let mut net = Net::new(curve.clone(), bases).unwrap();
                    let mut checked = 0usize;
                    while checked < 14 {
                        let w = [rng.range(-6, 6), rng.range(-6, 6)];
                        if w == [0, 0] || (rank == 1 && w[1] != 0) {
                            continue;
                        }
                        let a = [rng.range(-400, 400), rng.range(-3, 3)];
                        let a = if rank == 1 { [a[0], 0] } else { a };
                        let m0 = rng.range(-60, 60);
                        let len = rng.below(120) as i64;
                        let line = net.line(w, a, m0, m0 + len);
                        assert_eq!(line.len() as i64, len + 1);
                        for (k, value) in line.iter().enumerate() {
                            let m = m0 + k as i64;
                            assert_eq!(
                                *value,
                                net.w(iadd(a, iscale(m, w))),
                                "W_({m}w + a) p={p} n={n} w={w:?} a={a:?}"
                            );
                            total_zeros += value.is_zero() as usize;
                        }
                        checked += 1;
                    }
                }
            }
        }
    }
    assert!(
        total_zeros > 100,
        "the sampled lines crossed zeros of the net ({total_zeros})"
    );
    // A degenerate step (its point is O) falls back to the recursion.
    let ctx = Fp::new(47, 0);
    let curve = short_curve(&ctx, 1, 8);
    let p = fp_pair(47, 0, 14);
    let mut net = Net::new(curve.clone(), vec![p]).unwrap();
    let r = order_of(&curve, &p);
    let w = [r as i64, 0];
    assert!(net.w(w).is_zero());
    let line = net.line(w, [5, 0], -3, 3);
    for (k, value) in line.iter().enumerate() {
        assert_eq!(*value, net.w([5 + (k as i64 - 3) * r as i64, 0]));
    }
}

#[test]
fn fast_line_evaluator_exact_zeros_rank2_f47() {
    // F_47, y^2 = x^3 + x + 8, P = (0, 14) of order 49, Q = 2P: W_{(m,-1)} = 0
    // exactly for m = 2 (mod 49).
    let ctx = Fp::new(47, 0);
    let curve = short_curve(&ctx, 1, 8);
    let p = fp_pair(47, 0, 14);
    let q = curve.mul(2, &Some(p.clone())).unwrap();
    let mut net = Net::new(curve.clone(), vec![p, q]).unwrap();
    let line = net.line(E1, [0, -1], 0, 200);
    let zeros: Vec<i64> = line
        .iter()
        .enumerate()
        .filter(|(_, v)| v.is_zero())
        .map(|(m, _)| m as i64)
        .collect();
    assert_eq!(zeros, vec![2, 51, 100, 149, 198]);
    for (m, value) in line.iter().enumerate() {
        assert_eq!(*value, net.w([m as i64, -1]));
    }
}

// ---------------------------------------------------------------------------
// Gate
// ---------------------------------------------------------------------------

#[test]
fn fast_gate_closed_form_matches_defining_sum() {
    // Example 3.3 over F_13, against the merged implementation and the sum (3.9).
    {
        let ctx = Fp::new(13, 0);
        let curve = short_curve(&ctx, 1, 1);
        let p = fp_pair(13, 4, 2);
        let rc = ref_curve(&curve);
        let mut reference = WeightOracle::new(&rc, &[ref_point(&p)], vec![0, 1, 4, 9], 1);
        let net = Net::new(curve.clone(), vec![p]).unwrap();
        let mut gate = Gate::new(net, vec![0, 1, 4, 9]).unwrap();
        assert_eq!(gate.omega_range(0, 0).values[0].to_i64(), Some(10));
        for i in -60..=60 {
            let v = [i, 0];
            let closed = gate.omega(v);
            assert_eq!(
                closed.to_i64(),
                Some(reference.omega_i(i) as i64),
                "Omega({i}) F13"
            );
            assert_eq!(gate.omega_sum(v), closed, "sum (3.9) F13 i={i}");
            assert_eq!(!closed.is_zero(), curve.mul(i, &Some(p.clone())).is_none());
        }
    }
    // Characteristics two and three, rank 1, against the merged implementation.
    {
        let ctx = Fp::new(2, 0);
        let curve =
            Curve::new([ctx.zero(), ctx.zero(), ctx.one(), ctx.zero(), ctx.zero()]).unwrap();
        let p2 = fp_pair(2, 0, 0);
        assert_eq!(order_of(&curve, &p2), 3);
        let rc = ref_curve(&curve);
        let mut reference = WeightOracle::new(&rc, &[ref_point(&p2)], vec![0, 3], 1);
        let net = Net::new(curve.clone(), vec![p2]).unwrap();
        let mut gate = Gate::new(net, vec![0, 3]).unwrap();
        for i in -9..=9 {
            assert_eq!(
                gate.omega([i, 0]).to_i64(),
                Some(reference.omega_i(i) as i64),
                "F2 i={i}"
            );
            assert_eq!(gate.omega_sum([i, 0]), gate.omega([i, 0]));
        }
    }
    {
        let ctx = Fp::new(3, 0);
        let curve = short_curve(&ctx, 2, 1);
        let p3 = fp_pair(3, 0, 1);
        assert_eq!(order_of(&curve, &p3), 7);
        let rc = ref_curve(&curve);
        let mut reference = WeightOracle::new(&rc, &[ref_point(&p3)], vec![0, 1, 4, 7], 1);
        let net = Net::new(curve.clone(), vec![p3]).unwrap();
        let mut gate = Gate::new(net, vec![0, 1, 4, 7]).unwrap();
        for i in -14..=14 {
            assert_eq!(
                gate.omega([i, 0]).to_i64(),
                Some(reference.omega_i(i) as i64),
                "F3 i={i}"
            );
        }
    }
    // F_17 non-member: every weight vanishes, as in the merged test.
    {
        let ctx = Fp::new(17, 0);
        let curve = short_curve(&ctx, 1, 5);
        let p = fp_pair(17, 3, 1);
        let q = fp_pair(17, 5, 4);
        let endpoints = vec![0, 1, 4, 9, 14, 15];
        let rc = ref_curve(&curve);
        let mut reference =
            WeightOracle::new(&rc, &[ref_point(&p), ref_point(&q)], endpoints.clone(), 2);
        let net = Net::new(curve.clone(), vec![p, q]).unwrap();
        let mut gate = Gate::new(net, endpoints).unwrap();
        for i in -30..=30 {
            assert_eq!(gate.omega([i, -1]).to_i64(), Some(0));
            assert_eq!(gate.omega_sum([i, -1]).to_i64(), Some(0));
            assert_eq!(reference.omega_i(i), 0);
        }
        assert!(gate.omega_range(-200, 200).hits.is_empty());
    }
    // Extension fields of characteristics two and three, and odd: rank 2
    // against the sum (3.9), on odd-order bases.
    for (p, n) in [(2u64, 4usize), (3, 3), (3, 4), (5, 2), (7, 2), (13, 2)] {
        let ctx = Fq::extension(p, n);
        let table = quad_table(&ctx);
        let mut rng =
            Rng::new(seed("fast_gate_closed_form_matches_defining_sum") ^ (p * 53 + n as u64));
        let mut made = 0usize;
        for curve in curves_for(
            &ctx,
            seed("fast_gate_closed_form_matches_defining_sum") + p * 53 + n as u64,
            12,
        ) {
            for candidate in all_points(&curve, &table) {
                let r = order_of(&curve, &candidate);
                if r % 2 == 0
                    || r % p == 0
                    || r < 5
                    || curve.zval(&candidate.0, &candidate.1).is_zero()
                {
                    continue;
                }
                let k = 1 + rng.below(r - 1);
                let q = curve.mul_u64(k, &Some(candidate.clone())).unwrap();
                let Some(net) = Net::new(curve.clone(), vec![candidate.clone(), q.clone()]) else {
                    continue;
                };
                let mut gate = Gate::new(net, build_chain(r, 3, 1)).unwrap();
                for i in -12..=(r as i64 + 12) {
                    let v = [i, -1];
                    let closed = gate.omega(v);
                    assert_eq!(gate.omega_sum(v), closed, "p={p} n={n} r={r} i={i}");
                    assert_eq!(
                        !closed.is_zero(),
                        curve.mul(i, &Some(candidate.clone())) == Some(q.clone())
                    );
                }
                made += 1;
                break;
            }
            if made == 3 {
                break;
            }
        }
        assert!(made >= 1, "p={p} n={n}: an odd-order base was checked");
    }
}

// ---------------------------------------------------------------------------
// Search
// ---------------------------------------------------------------------------

#[test]
fn fast_sphere_sums_match_reference_f47() {
    // The assembled sphere sums equal the merged enumerating recursion,
    // sphere by sphere, for k0 = 1 and 2 and both ranks.
    for (b, py, k_log) in [(8u64, 14u64, 2u64), (4, 2, 10)] {
        let ctx = Fp::new(47, 0);
        let curve = short_curve(&ctx, 1, b as i64);
        let p = fp_pair(47, 0, py);
        let q = curve.mul_u64(k_log, &Some(p.clone())).unwrap();
        let r = order_of(&curve, &p);
        let prm = Params::toy(2, 3);
        let chain = build_chain(r, prm.b, prm.g as usize);
        for rank in 1..=2 {
            let bases: Vec<(Fp, Fp)> = if rank == 1 { vec![p] } else { vec![p, q] };
            let net = Net::new(curve.clone(), bases.clone()).unwrap();
            let mut gate = Gate::new(net, chain.clone()).unwrap();
            let rc = ref_curve(&curve);
            let ref_bases: Vec<(u64, u64)> = bases.iter().map(ref_point).collect();
            let mut reference = WeightOracle::new(&rc, &ref_bases, chain.clone(), rank);
            for c in -12..=(r as i64 + 12) {
                let range = gate.omega_range(c - 5, c + 5);
                for k0 in 1..=2 {
                    let (sums, _) = sphere_sums(&range, c, k0, &prm);
                    for j in 0..=prm.j_star {
                        assert_eq!(
                            sums[j as usize].to_i64(),
                            Some(reference.sphere_sum(c, k0 as usize, j, prm.b) as i64),
                            "r={r} rank={rank} c={c} k0={k0} J={j}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn fast_order_and_log_search_match_reference_f47() {
    // Orders 49 and 59 over F_47 with toy parameters a=2, B=3 (8aB = 48).
    let ctx = Fp::new(47, 0);
    let prm = Params::toy(2, 3);
    for (b, py, r) in [(8u64, 14u64, 49u64), (4, 2, 59)] {
        let curve = short_curve(&ctx, 1, b as i64);
        let p = fp_pair(47, 0, py);
        assert_eq!(order_of(&curve, &p), r);
        for exhaustive in [false, true] {
            let found = recover_order(&curve, &p, r, &prm, exhaustive);
            assert_eq!(found.order, Some(r), "exhaustive={exhaustive}");
            assert!(!found.direct);
            for k in 0..r {
                let q = curve.mul_u64(k, &Some(p.clone()));
                let got = search_log(&curve, &p, &q, r, found.k0, r, &prm);
                assert_eq!(got.log, Some(k), "r={r} k={k} exhaustive={exhaustive}");
            }
        }
    }
    // The merged module's own sphere search on the order-49 instance gives 2.
    let curve = short_curve(&ctx, 1, 8);
    let p = fp_pair(47, 0, 14);
    let q = curve.mul(2, &Some(p.clone())).unwrap();
    let rc = ref_curve(&curve);
    let mut reference = WeightOracle::new(
        &rc,
        &[ref_point(&p), ref_point(&q)],
        build_chain(49, 3, 1),
        2,
    );
    let mut least_from_reference = u64::MAX;
    for big_a in 0..=17i64 {
        for j in 0..=2u64 {
            if reference.sphere_sum(3 * big_a, 1, j, 3) != 0 {
                let w = reference.extract_witness(3 * big_a, 1, j, 3).unwrap();
                least_from_reference = least_from_reference.min(w.0.rem_euclid(49) as u64);
            }
        }
    }
    assert_eq!(least_from_reference, 2);
    assert_eq!(
        search_log(&curve, &p, &Some(q), 49, 1, 49, &prm).log,
        Some(2)
    );
}

#[test]
fn fast_solver_matches_brute_force_sweep() {
    // Paper parameters (4.1) from n = 3 + ceil(log2 q); at these sizes the
    // direct branch carries the order search, and the blocks and CRT the rest.
    let fields = [
        (2u64, 1usize),
        (2, 2),
        (2, 3),
        (2, 4),
        (2, 6),
        (2, 8),
        (3, 1),
        (3, 2),
        (3, 3),
        (3, 4),
        (3, 5),
        (5, 1),
        (5, 2),
        (5, 3),
        (7, 1),
        (7, 2),
        (7, 3),
        (11, 1),
        (11, 2),
        (13, 1),
        (13, 2),
        (17, 1),
        (23, 1),
        (31, 1),
        (47, 1),
    ];
    let mut cases = 0usize;
    for (p, n) in fields {
        let ctx = Fq::extension(p, n);
        let table = quad_table(&ctx);
        let n_bits = 64 - (ctx.size() - 1).leading_zeros();
        let prm = Params::from_n(3 + n_bits as u64);
        let mut rng = Rng::new(seed("fast_solver_matches_brute_force_sweep") ^ (p * 17 + n as u64));
        let curves = curves_for(
            &ctx,
            seed("fast_solver_matches_brute_force_sweep") + p * 17 + n as u64,
            3,
        );
        let bases = if ctx.size() >= 1024 { 2 } else { 4 };
        for (ci, curve) in curves.iter().enumerate() {
            let points = all_points(curve, &table);
            let label = format!("p={p} n={n} curve={ci}");
            cases += check_solve(curve, &points, &prm, &mut rng, bases, &label);
        }
    }
    assert!(cases > 1500, "cases = {cases}");
    // The hand-picked instances of the merged tests and of the toy notes, with
    // toy parameters a=2, B=3.
    let prm = Params::toy(2, 3);
    let ctx = Fp::new(17, 0);
    let curve = short_curve(&ctx, 1, 5);
    let p = fp_pair(17, 3, 1);
    let got = solve(
        &curve,
        &Some(p),
        &Some(fp_pair(17, 5, 4)),
        curve.count_points(),
        &prm,
        false,
    );
    assert_eq!((got.log, got.order), (None, 3), "non-member over F_17");
    let member = curve.mul(2, &Some(p.clone()));
    let got = solve(&curve, &Some(p), &member, curve.count_points(), &prm, true);
    assert_eq!((got.log, got.order), (Some(2), 3));
    let ctx = Fp::new(7, 0);
    let curve = short_curve(&ctx, -1, 0);
    let got = solve(
        &curve,
        &Some(fp_pair(7, 1, 0)),
        &Some(fp_pair(7, 6, 0)),
        curve.count_points(),
        &prm,
        false,
    );
    assert_eq!((got.log, got.order), (None, 2), "noncyclic F_7");
    // F_47, order 49: every logarithm, through the sphere branch.
    let ctx = Fp::new(47, 0);
    let curve = short_curve(&ctx, 1, 8);
    let p = fp_pair(47, 0, 14);
    let count = curve.count_points();
    for k in 0u64..49 {
        let got = solve(
            &curve,
            &Some(p.clone()),
            &curve.mul_u64(k, &Some(p.clone())),
            count,
            &prm,
            false,
        );
        assert_eq!((got.log, got.order), (Some(k), 49), "F47 k={k}");
    }
    // A point of order 7 in the same group and a target of order 49: no
    // solution, and the order is still reported.
    let small = curve.mul_u64(7, &Some(p.clone())).unwrap();
    assert_eq!(order_of(&curve, &small), 7);
    let got = solve(&curve, &Some(small), &Some(p), count, &prm, false);
    assert_eq!((got.log, got.order), (None, 7), "sub-block non-member");
}

#[test]
fn fast_paper_parameters_sphere_branch() {
    // n = 20 (q just under 2^17): a = 5, B = 17, 8aB = 680, J_* = 320.  The
    // order exceeds the direct bound, so the search runs the sphere branch
    // with the paper's own parameters.
    let prm = Params::from_n(20);
    assert_eq!(
        (prm.a, prm.b, prm.g, prm.direct_limit(), prm.j_star),
        (5, 17, 1, 680, 320)
    );
    assert_eq!((prm.k0_max(), prm.radius(1), prm.radius(2)), (4, 17, 306));
    let small = Params::from_n(6);
    assert_eq!((small.a, small.b, small.direct_limit()), (3, 5, 120));
    let p = prime_at_most((1 << 17) - 2);
    assert!(is_prime(p) && p > 1 << 16);
    let (curve, base, r, count) = odd_order_instance(
        p,
        seed("fast_paper_parameters_sphere_branch"),
        prm.direct_limit(),
        1 << 17,
    );
    assert!(r > prm.direct_limit() && r % 2 == 1 && r < count);
    let found = recover_order(&curve, &base, odd_block(count, p), &prm, false);
    assert_eq!(found.order, Some(r));
    assert!(found.k0 >= 1 && found.stats.hits >= 1, "{:?}", found.stats);
    for k in [0u64, 12345 % r, r - 1] {
        let got = solve(
            &curve,
            &Some(base.clone()),
            &curve.mul_u64(k, &Some(base.clone())),
            count,
            &prm,
            false,
        );
        assert_eq!((got.log, got.order), (Some(k), r), "k={k}");
    }
}

#[test]
fn fast_toy_parameters_sphere_branch_sweep() {
    // Toy parameters a=2, B=3 reach an odd order r with 48 < r < 148 through
    // k0 = 1; both search modes are compared with brute force.
    let prm = Params::toy(2, 3);
    let mut rng = Rng::new(seed("fast_toy_parameters_sphere_branch_sweep"));
    let mut reached = 0usize;
    'outer: for p in [
        53u64, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127,
    ] {
        let ctx = Fp::new(p, 0);
        let table = quad_table(&ctx);
        for curve in curves_for(&ctx, seed("fast_toy_parameters_sphere_branch_sweep") + p, 8) {
            let points = all_points(&curve, &table);
            let count = curve.count_points();
            let odd = odd_block(count, p);
            if odd <= 48 || odd >= 148 {
                continue;
            }
            let chosen: Vec<(Fp, Fp)> = points
                .iter()
                .filter(|pt| {
                    let r = order_of(&curve, pt);
                    r > 48 && r < 148 && r % 2 == 1
                })
                .take(2)
                .cloned()
                .collect();
            if chosen.is_empty() {
                continue;
            }
            for p_ref in &chosen {
                let r = order_of(&curve, p_ref);
                let targets = targets_for(&curve, p_ref, r, &points, &mut rng);
                check_targets(
                    &curve,
                    p_ref,
                    r,
                    count,
                    &prm,
                    &targets,
                    &format!("p={p} count={count} r={r}"),
                );
                for q in &targets {
                    let got = solve(&curve, &Some(p_ref.clone()), q, count, &prm, false);
                    let sphere = got
                        .blocks
                        .iter()
                        .find_map(|b| b.sphere.as_ref())
                        .expect("odd block");
                    assert!(!sphere.direct && sphere.k0 == 1, "the sphere branch ran");
                }
            }
            reached += 1;
            if reached >= 3 {
                break 'outer;
            }
        }
    }
    assert!(reached >= 1, "the sweep reached the sphere branch");
}

// ---------------------------------------------------------------------------
// Cost ledger: counted field operations on identical queries
// ---------------------------------------------------------------------------

#[test]
fn fast_ledger_f47() {
    // The merged evaluation path against the fast path; outputs must agree.
    ledger_header();
    let ctx = Fp::new(47, 0);
    let prm = Params::toy(2, 3);
    for (b, py, r, k) in [(8u64, 14u64, 49u64, 2u64), (4, 2, 59, 10)] {
        let curve = short_curve(&ctx, 1, b as i64);
        let p = fp_pair(47, 0, py);
        let q = curve.mul_u64(k, &Some(p.clone())).unwrap();
        let (curve_c, p_c, q_c) = (counted_curve(&curve), counted(&p), counted(&q));
        compare_paths(&curve_c, &p_c, &q_c, r, &prm, &format!("F47 r={r}"), k);
    }
}

#[test]
#[ignore = "the merged path costs about 1e9 field operations here; run with --ignored --nocapture"]
fn fast_ledger_p8191() {
    // n = 16 (q about 2^13): a = 4, B = 17, 8aB = 544, J_* = 256: the paper's
    // own parameters, so the order search runs the sphere branch at k0 >= 1.
    let prm = Params::from_n(16);
    assert_eq!(
        (prm.a, prm.b, prm.g, prm.direct_limit(), prm.j_star),
        (4, 17, 1, 544, 256)
    );
    ledger_header();
    for p in [8191u64, 12289] {
        assert!(is_prime(p));
        let (curve, base, r, count) =
            odd_order_instance(p, seed("fast_ledger_p8191") ^ p, prm.direct_limit(), 4096);
        let q = curve.mul_u64(3141 % r, &Some(base.clone())).unwrap();
        let (curve_c, base_c, q_c) = (counted_curve(&curve), counted(&base), counted(&q));
        compare_paths(
            &curve_c,
            &base_c,
            &q_c,
            odd_block(count, p),
            &prm,
            &format!("F{p} r={r}"),
            3141 % r,
        );
    }
}

#[test]
#[ignore = "timing only, not isolated; run with --ignored --nocapture in an optimized build"]
fn fast_ledger_wall_clock() {
    // A practicality note beside the counted ledger: local, not pinned, on a
    // shared machine.  Five interleaved rounds; the table reports the minimum
    // and the max/min spread of each path.
    let instances: Vec<(String, Curve<Fp>, (Fp, Fp), (Fp, Fp), u64, u64, u64, Params)> = {
        let mut list = Vec::new();
        let prm = Params::toy(2, 3);
        let ctx = Fp::new(47, 0);
        let curve = short_curve(&ctx, 1, 8);
        let p = fp_pair(47, 0, 14);
        let q = curve.mul_u64(2, &Some(p.clone())).unwrap();
        list.push((
            "F47 r=49 (toy a=2, B=3)".to_string(),
            curve,
            p,
            q,
            49,
            2,
            49,
            prm,
        ));
        let prm = Params::from_n(16);
        for p in [8191u64, 12289] {
            let (curve, base, r, count) =
                odd_order_instance(p, seed("fast_ledger_p8191") ^ p, prm.direct_limit(), 4096);
            let k = 3141 % r;
            let q = curve.mul_u64(k, &Some(base.clone())).unwrap();
            list.push((
                format!("F{p} r={r} (n=16: a=4, B=17)"),
                curve,
                base,
                q,
                r,
                k,
                odd_block(count, p),
                prm,
            ));
        }
        list
    };
    println!();
    println!(
        "| instance | query | merged path ms (min, spread) | fast path ms (min, spread) | ratio |"
    );
    println!("|:--|:--|:--|:--|--:|");
    for (name, curve, base, target, r, k, count, prm) in &instances {
        let first = recover_order(curve, base, *count, prm, false);
        assert_eq!(first.order, Some(*r));
        let k0 = first.k0;
        let spread = |merged: bool| {
            let mut samples = Vec::new();
            for _ in 0..5 {
                let t0 = std::time::Instant::now();
                let got = if merged {
                    naive_order_search(curve, base, *count, prm).map(|g| g.0)
                } else {
                    recover_order(curve, base, *count, prm, false).order
                };
                let t1 = std::time::Instant::now();
                assert_eq!(got, Some(*r));
                let t_log0 = std::time::Instant::now();
                let log = if merged {
                    naive_log_search(curve, base, target, *r, k0, *count, prm)
                } else {
                    search_log(curve, base, &Some(target.clone()), *r, k0, *count, prm).log
                };
                let t_log1 = std::time::Instant::now();
                assert_eq!(log, Some(*k));
                samples.push(((t1 - t0) + (t_log1 - t_log0)).as_secs_f64() * 1e3);
            }
            let min = samples.iter().cloned().fold(f64::INFINITY, f64::min);
            let max = samples.iter().cloned().fold(0.0, f64::max);
            (min, max / min)
        };
        let (merged_min, merged_spread) = spread(true);
        let (fast_min, fast_spread) = spread(false);
        println!(
            "| {name} | order + log | {merged_min:.3} (x{merged_spread:.2}) | {fast_min:.3} (x{fast_spread:.2}) | {:.1} |",
            merged_min / fast_min
        );
    }
}
