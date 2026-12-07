//! A/B harness: per-node split-variable choice for the inherited-F4
//! splitting tree (lane research/ic_f4_node_branching_20261201).
//!
//! The system, the solver, the node budget and the engine are identical in
//! every arm; only `SolveOptions::split_rule` differs:
//! `base` / `base2` (A/A) the shipped `Auto` (= `HighestFree`), `freq` the
//! existing per-node `MostFrequent`, `shrink` the new per-node look-ahead
//! `ShrinkMost`.  Roots must match `base` exactly (hard gate).
//!
//! ```bash
//! RAYON_NUM_THREADS=1 cargo run --release --example ic_f4_nodebranch -- \
//!     --a 1 --n 17 --dim 6 --m 3 --targets 24 --reps 3 --seed 1 --budget 3000
//! ```
//!
//! Prints one JSON line per (target, rep, arm), arm order a seeded shuffle.

use crypto_lib::cryptanalysis::bitop_tally;
use crypto_lib::cryptanalysis::koblitz_groebner::{
    f4_word_ops_thread, solve_boolean_system, split_rule_default, FieldStructure, SolveOptions,
    SolverEngine, SplitRule,
};
use crypto_lib::cryptanalysis::koblitz_index_calculus::{
    build_standard_subspace_factor_base, decomposition_solver_equations, KoblitzCurve,
};
use num_bigint::BigUint;
use num_traits::ToPrimitive;
use std::time::Instant;

fn flag(name: &str) -> Option<String> {
    let args: Vec<String> = std::env::args().collect();
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1).cloned())
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
}

fn gate_check(reference: &[u64], roots: &[u64], exhausted: bool, ti: usize, rep: usize, arm: &str) {
    if exhausted {
        assert!(
            roots.iter().all(|r| reference.contains(r)),
            "UNSOUND ROOT target {ti} rep {rep} arm {arm}"
        );
    } else {
        assert_eq!(
            reference, roots,
            "VERDICT/ROOT MISMATCH target {ti} rep {rep} arm {arm}"
        );
    }
}

fn main() {
    let a: u8 = flag("--a").and_then(|v| v.parse().ok()).unwrap_or(1);
    let n: u32 = flag("--n").and_then(|v| v.parse().ok()).unwrap_or(17);
    let dim: u32 = flag("--dim").and_then(|v| v.parse().ok()).unwrap_or(6);
    let m: usize = flag("--m").and_then(|v| v.parse().ok()).unwrap_or(3);
    let targets: usize = flag("--targets").and_then(|v| v.parse().ok()).unwrap_or(24);
    let reps: usize = flag("--reps").and_then(|v| v.parse().ok()).unwrap_or(3);
    let seed: u64 = flag("--seed").and_then(|v| v.parse().ok()).unwrap_or(1);
    let budget: usize = flag("--budget")
        .and_then(|v| v.parse().ok())
        .unwrap_or(200_000);
    let kc = match KoblitzCurve::new(a, n) {
        Some(k) => k,
        None => {
            eprintln!("K({a},{n}) has no usable subgroup");
            return;
        }
    };
    let fb = build_standard_subspace_factor_base(&kc, dim).expect("factor base");
    let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
    let engine = SolverEngine::InheritedF4 { max_degree: 3 };
    let r = kc.subgroup_order.to_u64().expect("small order");
    let mut rng = Rng(seed ^ ((a as u64) << 56) ^ ((n as u64) << 40) ^ ((dim as u64) << 32));
    let mut rng2 = Rng(seed ^ 0x524F4F54 ^ ((a as u64) << 56) ^ ((n as u64) << 40));
    let arms = ["base", "base2", "freq", "shrink", "root1", "root2"];
    let rules = [
        split_rule_default(),
        split_rule_default(),
        SplitRule::MostFrequent,
        SplitRule::ShrinkMost,
        SplitRule::ShrinkRoot(1),
        SplitRule::ShrinkRoot(2),
    ];
    let opts = SolveOptions {
        engine,
        max_solutions: usize::MAX,
        node_budget: budget,
        split_rule: split_rule_default(),
    };
    for ti in 0..targets {
        let k = 1 + rng.next() % (r - 1);
        let target = kc.mul(kc.generator(), &BigUint::from(k));
        let (eqs, nv) = match decomposition_solver_equations(&kc, &fb, &st, &target, m, engine) {
            Some(x) => x,
            None => continue,
        };
        let mut reference: Option<(Vec<u64>, bool)> = None;
        let mut pending: Vec<(usize, Vec<u64>, bool, usize)> = Vec::new();
        for rep in 0..reps {
            // seeded shuffle of arm order for this block
            // the four parent-lane arms keep the parent's shuffle (same `rng`
            // draws, hence the same targets); the root-only arms are inserted
            // at seeded positions drawn from a separate stream `rng2`
            let mut order = vec![0usize, 1, 2, 3];
            for i in (1..4).rev() {
                let j = (rng.next() % (i as u64 + 1)) as usize;
                order.swap(i, j);
            }
            for extra in [4usize, 5] {
                let pos = (rng2.next() % (order.len() as u64 + 1)) as usize;
                order.insert(pos, extra);
            }
            for &ai in &order {
                let sys: Vec<_> = eqs.clone();
                let opts = SolveOptions {
                    split_rule: rules[ai],
                    ..opts
                };
                let w0 = f4_word_ops_thread();
                let t0 = bitop_tally::snapshot();
                let start = Instant::now();
                let (roots, stats) = solve_boolean_system(&sys, nv, &opts);
                let ms = start.elapsed().as_secs_f64() * 1000.0;
                let tally = bitop_tally::snapshot().since(t0);
                let native = f4_word_ops_thread().wrapping_sub(w0);
                let mut roots: Vec<u64> = roots.to_vec();
                roots.sort_unstable();
                roots.dedup();
                // Hard gate (checked per attempt): `base` is the reference.  An
                // arm that finishes (not exhausted) must return exactly the
                // reference root set; an arm that exhausts its node budget is
                // censored and may only return roots that are in the reference.
                if ai == 0 && reference.is_none() {
                    assert!(
                        !stats.exhausted,
                        "base arm exhausted its budget: raise --budget"
                    );
                    reference = Some((roots.clone(), false));
                }
                if ai == 0 {
                    assert_eq!(reference.as_ref().unwrap().0, roots, "base not repeatable");
                } else if let Some(rf) = &reference {
                    gate_check(&rf.0, &roots, stats.exhausted, ti, rep, arms[ai]);
                } else {
                    pending.push((ai, roots.clone(), stats.exhausted, rep));
                }
                println!(
                    "{{\"a\":{a},\"n\":{n},\"dim\":{dim},\"m\":{m},\"nv\":{nv},\"target\":{ti},\"k\":{k},\"rep\":{rep},\"arm\":\"{}\",\"roots\":{},\"exhausted\":{},\"ms\":{ms:.4},\"word_ops\":{},\"native_word_ops\":{native},\"reductions\":{},\"splits\":{},\"propagations\":{},\"infeasible\":{}}}",
                    arms[ai],
                    roots.len(),
                    stats.exhausted,
                    native.wrapping_add(tally.word_ops),
                    stats.reductions,
                    stats.splits,
                    stats.propagations,
                    stats.infeasible_branches
                );
            }
        }
        let rf = reference.expect("base ran");
        for (ai, roots, exhausted, rep) in pending {
            gate_check(&rf.0, &roots, exhausted, ti, rep, arms[ai]);
        }
    }
}
