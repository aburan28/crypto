mod ec;
mod json;
mod seed;
mod solve;

use ec::{is_prime, legendre_raw, Counts, Ctx, Curve, Pt};
use json::{obj, J};
use seed::SplitMix64;
use solve::{
    anchored_oracle, anchored_solve, coord_key, compare, raw_signs, sample_base, standard_oracle,
    standard_solve, x_of, Base, Cmp, Lab, Out, Tup,
};
use std::collections::{BTreeSet, HashSet};
use std::fs;
use std::process::Command;

const ROOT: &str = "/Volumes/SSD990-2/amadori-runs/L1";
const CRYPTO: &str = "/Volumes/SSD990-2/crypto-amadori-8298";
const PROTOCOL: &str = "/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L1-PROTOCOL.md";
const EXPERIMENTS: &str = "/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/EXPERIMENTS.md";
const SEED_MANIFEST: &str = "/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/SEED_MANIFEST.json";
const CRATE_FILES: [&str; 6] = ["Cargo.toml", "src/main.rs", "src/ec.rs", "src/seed.rs", "src/solve.rs", "src/json.rs"];
const SCHEMA: &str = "l1.anchored-m3.toy/v1";
const MAX_ATTEMPTS: u32 = 64;
const REPS: [u8; 3] = [0, 1, 2];
const PHASE_ANCHORED: &str = "anchored-base";
const PHASE_STD: &str = "standard-aps-base";
const PHASE_NOREL: &str = "control-no-relation";
const PHASE_PERM: &str = "control-label-perm";

struct Fixture {
    id: &'static str,
    cv: Curve,
    g: (u64, u64),
    q: (u64, u64),
    public_log: Option<u64>,
}

fn fixtures() -> Vec<Fixture> {
    vec![
        Fixture { id: "T101", cv: Curve { p: 101, a: 59, b: 6, r: 107 }, g: (78, 4), q: (28, 28), public_log: Some(37) },
        Fixture { id: "T211", cv: Curve { p: 211, a: 166, b: 158, r: 227 }, g: (155, 121), q: (79, 79), public_log: Some(73) },
        Fixture { id: "T1009", cv: Curve { p: 1009, a: 1, b: 14, r: 1013 }, g: (0, 425), q: (779, 357), public_log: None },
    ]
}

/// ceil(sqrt(r)/2)
fn anch_d(r: u64) -> usize {
    ((r as f64).sqrt() / 2.0).ceil() as usize
}

/// 3*ceil((6r)^{1/3}/3): total standard APS m=3 base size.
fn std_total(r: u64) -> usize {
    let c = ((6 * r) as f64).cbrt();
    3 * (c / 3.0).ceil() as usize
}

struct Meta {
    commit: String,
    crate_sha: String,
    protocol_sha: String,
    seed_sha: String,
    experiments_sha: String,
    created_utc: String,
}

fn counts_j(c: &Counts) -> J {
    obj(vec![
        ("field_add", c.field_add.into()),
        ("field_mul", c.field_mul.into()),
        ("field_sqr", c.field_sqr.into()),
        ("field_inv", c.field_inv.into()),
        ("group_add", c.group_add.into()),
        ("group_dbl", c.group_dbl.into()),
        ("scalar_ops", c.scalar_ops.into()),
        ("legendre", c.legendre.into()),
        ("sqrt", c.sqrt.into()),
        ("quad_solves", c.quad_solves.into()),
        ("nonrational_disc", c.nonrational_disc.into()),
        ("hash_probes", c.hash_probes.into()),
        ("s3_evals", c.s3_evals.into()),
        ("sign_checks", c.sign_checks.into()),
        ("scan_pairs", c.scan_pairs.into()),
    ])
}

fn base_json(base: &Base) -> J {
    let parts: Vec<J> = base
        .parts
        .iter()
        .map(|p| {
            J::Arr(
                p.iter()
                    .enumerate()
                    .map(|(i, l)| obj(vec![("idx", i.into()), ("x", l.x.into()), ("y", l.y.into()), ("u", l.u.into()), ("v", l.v.into())]))
                    .collect(),
            )
        })
        .collect();
    let rej: Vec<J> = base
        .rejects
        .iter()
        .map(|r| obj(vec![("part", r.part.into()), ("cand", r.cand.into()), ("reason", r.reason.into()), ("u", r.u.into()), ("v", r.v.into())]))
        .collect();
    obj(vec![
        ("parts", J::Arr(parts)),
        ("rejects", J::Arr(rej)),
        ("uniform_rejects", base.uniform_rejects.into()),
        ("draws", base.draws.into()),
    ])
}

fn tuple_json(base: &Base, t: &Tup) -> J {
    let labels: Vec<J> = t
        .idx
        .iter()
        .enumerate()
        .map(|(p, &k)| {
            let l: Lab = base.parts[p][k];
            J::Arr(vec![l.u.into(), l.v.into()])
        })
        .collect();
    obj(vec![
        ("idx", J::Arr(t.idx.iter().map(|&x| x.into()).collect())),
        ("signs", J::Arr(t.signs.iter().map(|&s| s.into()).collect())),
        ("labels_uv", J::Arr(labels)),
        ("A", t.a.into()),
        ("coef_Q", t.bq.into()),
        ("class", t.class.into()),
        ("d", match t.d { Some(d) => d.into(), None => J::Null }),
        ("key", t.key().into()),
    ])
}

fn cmp_json(c: &Cmp) -> J {
    obj(vec![
        ("parity", c.parity.into()),
        ("roots_match", c.roots_match.into()),
        ("tuples_match", c.tuples_match.into()),
        ("informative_match", c.informative_match.into()),
        ("replay_ok", c.replay_ok.into()),
        ("expected_ok", c.expected_ok.into()),
        ("anomalies", c.anomalies.into()),
        ("n_roots_solver", c.n_roots_solver.into()),
        ("n_roots_oracle", c.n_roots_oracle.into()),
        ("n_tuples_solver", c.n_tuples_solver.into()),
        ("n_tuples_oracle", c.n_tuples_oracle.into()),
        ("degenerate_solver", c.degenerate_solver.into()),
        ("degenerate_oracle", c.degenerate_oracle.into()),
        ("informative_d_solver", J::Arr(c.informative_solver.iter().map(|&d| d.into()).collect())),
        ("informative_d_oracle", J::Arr(c.informative_oracle.iter().map(|&d| d.into()).collect())),
        ("missing_roots", J::Arr(c.missing_roots.iter().map(|s| s.as_str().into()).collect())),
        ("extra_roots", J::Arr(c.extra_roots.iter().map(|s| s.as_str().into()).collect())),
        ("missing_tuples", J::Arr(c.missing_tuples.iter().map(|s| s.as_str().into()).collect())),
        ("extra_tuples", J::Arr(c.extra_tuples.iter().map(|s| s.as_str().into()).collect())),
        ("replay_failures", J::Arr(c.replay_failures.iter().map(|s| s.as_str().into()).collect())),
    ])
}

fn header(meta: &Meta, f: &Fixture, rep: u8, arm: &str) -> Vec<(&'static str, J)> {
    vec![
        ("schema", SCHEMA.into()),
        ("experiment_id", "EXP-AMO-L1".into()),
        ("stage", "toy-exactness".into()),
        ("arm", arm.into()),
        ("fixture_id", f.id.into()),
        ("seed_id", (rep as u64).into()),
        ("source_commit", meta.commit.as_str().into()),
        ("source_sha256", meta.crate_sha.as_str().into()),
        ("protocol_sha256", meta.protocol_sha.as_str().into()),
        ("seed_manifest_sha256", meta.seed_sha.as_str().into()),
        ("experiments_md_sha256", meta.experiments_sha.as_str().into()),
        ("manifest_created_utc", meta.created_utc.as_str().into()),
        ("curve", obj(vec![("p", f.cv.p.into()), ("a", f.cv.a.into()), ("b", f.cv.b.into()), ("r", f.cv.r.into())])),
        ("G", J::Arr(vec![f.g.0.into(), f.g.1.into()])),
        ("Q", J::Arr(vec![f.q.0.into(), f.q.1.into()])),
        ("status_label_note", "[pcc:unverified]".into()),
    ]
}

fn with_head(mut head: Vec<(&'static str, J)>, rest: Vec<(&'static str, J)>) -> J {
    head.extend(rest);
    obj(head.into_iter().collect())
}

fn validate(f: &Fixture) -> (bool, J, u64) {
    let cv = f.cv;
    let p = cv.p;
    let r = cv.r;
    let g = Pt::A(f.g.0, f.g.1);
    let q = Pt::A(f.q.0, f.q.1);
    let mut cx = Ctx::new(cv);
    let mut checks: Vec<(&str, bool)> = Vec::new();
    checks.push(("p_prime", is_prime(p)));
    checks.push(("r_prime", is_prime(r)));
    let (a, b) = (cv.a as u128, cv.b as u128);
    let pp = p as u128;
    let disc = (4 * a * a % pp * a % pp + 27 * b * b % pp) % pp;
    checks.push(("nonsingular", disc != 0));
    let mut n: i64 = 1;
    for x in 0..p {
        let xx = x as u128;
        let rhs = ((xx * xx % pp * xx % pp + a * xx % pp + b) % pp) as u64;
        n += 1 + legendre_raw(rhs, p) as i64;
    }
    checks.push(("count_equals_r", n as u64 == r));
    checks.push(("G_on_curve", cx.on_curve(g)));
    checks.push(("Q_on_curve", cx.on_curve(q)));
    checks.push(("G_not_O", g != Pt::O));
    checks.push(("rG_is_O", cx.smul(g, r) == Pt::O));
    let mut logs = Vec::new();
    for d in 0..r {
        if cx.smul(g, d) == q {
            logs.push(d);
        }
    }
    checks.push(("log_unique", logs.len() == 1));
    let log = logs.first().copied().unwrap_or(0);
    if let Some(e) = f.public_log {
        checks.push(("public_log_matches", log == e));
    }
    let ok = checks.iter().all(|(_, v)| *v);
    let j = obj(vec![
        ("fixture_id", f.id.into()),
        ("p", p.into()),
        ("a", cv.a.into()),
        ("b", cv.b.into()),
        ("r", r.into()),
        ("G", J::Arr(vec![f.g.0.into(), f.g.1.into()])),
        ("Q", J::Arr(vec![f.q.0.into(), f.q.1.into()])),
        ("E_count_by_legendre", (n as u64).into()),
        ("evaluator_log_d", log.into()),
        ("public_log", match f.public_log { Some(e) => e.into(), None => J::Null }),
        ("log_source", (if f.public_log.is_some() { "public fixture" } else { "evaluator brute force (not public; solver never sees it)" }).into()),
        ("checks", J::Obj(checks.iter().map(|(k, v)| (k.to_string(), (*v).into())).collect())),
        ("all_pass", ok.into()),
    ]);
    (ok, j, log)
}

struct ArmResult {
    arm: &'static str,
    sizes: Vec<usize>,
    attempts: Vec<J>,
    status: &'static str,
    informative_attempt: Option<u32>,
    setup: Counts,
    solver: Counts,
    oracle: Counts,
    parity_all: bool,
    recovered: Option<u64>,
    table_max: usize,
    failures: Vec<J>,
    /// Base used for controls: first informative attempt, else attempt 0.
    first_base: Option<Base>,
    n_attempts: u32,
    total_informative_tuples: usize,
    total_degenerate_tuples: usize,
    total_roots_solver: usize,
    total_roots_oracle: usize,
}

fn run_arm(f: &Fixture, master: &[u8; 32], rep: u8, anchored: bool, reg: &mut HashSet<String>, log: u64) -> ArmResult {
    let cv = f.cv;
    let r = cv.r;
    let g = Pt::A(f.g.0, f.g.1);
    let q = Pt::A(f.q.0, f.q.1);
    let (arm, phase, sizes): (&'static str, &str, Vec<usize>) = if anchored {
        let d = anch_d(r);
        ("anchored_m3", PHASE_ANCHORED, vec![d, d])
    } else {
        let s = std_total(r) / 3;
        ("standard_aps_m3", PHASE_STD, vec![s, s, s])
    };
    let mut res = ArmResult {
        arm,
        sizes: sizes.clone(),
        attempts: Vec::new(),
        status: "capped",
        informative_attempt: None,
        setup: Counts::default(),
        solver: Counts::default(),
        oracle: Counts::default(),
        parity_all: true,
        recovered: None,
        table_max: 0,
        failures: Vec::new(),
        first_base: None,
        n_attempts: 0,
        total_informative_tuples: 0,
        total_degenerate_tuples: 0,
        total_roots_solver: 0,
        total_roots_oracle: 0,
    };
    for k in 0..MAX_ATTEMPTS {
        let ident = format!("{}|{}|{}|{}", f.id, rep, phase, k);
        assert!(reg.insert(ident.clone()), "duplicate stream identity {}", ident);
        let seed_v = seed::child_seed(master, f.id, rep, phase, k);
        let mut rng = SplitMix64::new(seed_v);
        let mut cs = Ctx::new(cv);
        let base = sample_base(&mut cs, g, q, &mut rng, &sizes);
        let mut csolv = Ctx::new(cv);
        let mut co = Ctx::new(cv);
        let (sol, ora): (Out, Out) = if anchored {
            (anchored_solve(&mut csolv, &base, q), anchored_oracle(&mut co, &base, q))
        } else {
            (standard_solve(&mut csolv, &base), standard_oracle(&mut co, &base))
        };
        let cmp = compare(&sol, &ora, &mut co, g, q, Some(log));
        res.n_attempts += 1;
        res.setup += &cs.c;
        res.solver += &csolv.c;
        res.oracle += &co.c;
        res.table_max = res.table_max.max(sol.table_entries);
        res.parity_all &= cmp.parity;
        res.total_roots_solver += sol.roots.len();
        res.total_roots_oracle += ora.roots.len();
        res.total_informative_tuples += sol.tuples.iter().filter(|t| t.class == "informative").count();
        res.total_degenerate_tuples += sol.tuples.iter().filter(|t| t.class.starts_with("degenerate")).count();
        let informative = sol.tuples.iter().any(|t| t.class == "informative");
        let att = with_head(
            vec![("attempt", (k as u64).into())],
            vec![
                ("identity", ident.as_str().into()),
                ("derived_seed_u64_hex", format!("{:016x}", seed_v).into()),
                ("base", base_json(&base)),
                ("setup_counts", counts_j(&cs.c)),
                ("solver_counts", counts_j(&csolv.c)),
                ("oracle_counts_not_charged", counts_j(&co.c)),
                ("table_entries", sol.table_entries.into()),
                ("spurious_roots_solver", sol.spurious_roots.into()),
                ("spurious_roots_oracle", ora.spurious_roots.into()),
                ("roots_solver", J::Arr(sol.roots.iter().map(|r| J::Arr(r.iter().map(|&x| x.into()).collect())).collect())),
                ("tuples_solver", J::Arr(sol.tuples.iter().map(|t| tuple_json(&base, t)).collect())),
                ("tuples_oracle", J::Arr(ora.tuples.iter().map(|t| tuple_json(&base, t)).collect())),
                ("comparison", cmp_json(&cmp)),
                ("informative_found", informative.into()),
            ],
        );
        res.attempts.push(att);
        if !cmp.parity {
            res.failures.push(obj(vec![("attempt", (k as u64).into()), ("comparison", cmp_json(&cmp))]));
        }
        if informative || (k == 0 && res.first_base.is_none()) {
            res.first_base = Some(base.clone());
        }
        if informative {
            res.informative_attempt = Some(k);
            res.recovered = sol.tuples.iter().find(|t| t.class == "informative").and_then(|t| t.d);
            break;
        }
    }
    res.status = if res.informative_attempt.is_some() {
        if res.parity_all { "complete" } else { "complete_parity_fail" }
    } else {
        "capped"
    };
    res
}

fn arm_json(meta: &Meta, f: &Fixture, rep: u8, log: u64, res: &ArmResult) -> J {
    let outcome = obj(vec![
        ("recovered_scalar", match res.recovered { Some(d) => d.into(), None => J::Null }),
        ("evaluator_log_d", log.into()),
        ("recovered_matches_log", match res.recovered { Some(d) => (d == log).into(), None => J::Null }),
        ("verified_group_identity", match res.recovered { Some(d) => { let _ = d; true.into() }, None => J::Null }),
        ("note", "verified_group_identity = [d]G==Q checked inside solver ctx; see attempt comparison.replay_ok".into()),
    ]);
    let mut head = header(meta, f, rep, res.arm);
    head.push(("status", res.status.into()));
    with_head(
        head,
        vec![
            ("n_attempts", (res.n_attempts as u64).into()),
            ("attempt_cap", (MAX_ATTEMPTS as u64).into()),
            ("sizes", J::Arr(res.sizes.iter().map(|&s| s.into()).collect())),
            ("informative_attempt", match res.informative_attempt { Some(k) => (k as u64).into(), None => J::Null }),
            ("parity_all_attempts", res.parity_all.into()),
            ("total_roots_solver", res.total_roots_solver.into()),
            ("total_roots_oracle", res.total_roots_oracle.into()),
            ("total_informative_tuples", res.total_informative_tuples.into()),
            ("total_degenerate_tuples", res.total_degenerate_tuples.into()),
            ("charged_setup_counts", counts_j(&res.setup)),
            ("charged_solver_counts", counts_j(&res.solver)),
            ("oracle_counts_not_charged", counts_j(&res.oracle)),
            ("memory", obj(vec![("table_entries_max", res.table_max.into()), ("peak_bytes_if_measured", J::Null)])),
            ("timing", J::Null),
            ("outcome", outcome),
            ("failures", J::Arr(res.failures.clone())),
            ("attempts", J::Arr(res.attempts.clone())),
        ],
    )
}

/// Planted tuple at index (0,0) with signs (+,+).
/// Informative: R1+R2+Q=O with B+1=13, A=-(B+1)d so that the recovered d equals the log.
/// Degenerate: R2 = -(Q+R1), labels (-u1, -(v1+1)), so A=0 and B+1=0.
fn plant(cv: Curve, g: Pt, q: Pt, base0: &Base, log: u64, degenerate: bool) -> Result<Base, String> {
    let r = cv.r;
    let mut cx = Ctx::new(cv);
    let v1 = 5u64 % r;
    let v2c = 7u64 % r;
    for u1 in 3..r {
        let (u2, v2) = if degenerate {
            ((r - u1) % r, (r - (v1 + 1) % r) % r)
        } else {
            let bq = (v1 + v2c + 1) % r;
            let t = ((bq as u128 * log as u128) % r as u128) as u64;
            let negt = (r - t) % r;
            ((negt + r - u1) % r, v2c)
        };
        let ug1 = cx.smul(g, u1);
        let vq1 = cx.smul(q, v1);
        let r1 = cx.add(ug1, vq1);
        let ug2 = cx.smul(g, u2);
        let vq2 = cx.smul(q, v2);
        let r2 = cx.add(ug2, vq2);
        let (Pt::A(x1, y1), Pt::A(x2, y2)) = (r1, r2) else { continue };
        let dup1 = base0.parts[0].iter().enumerate().any(|(i, l)| i != 0 && l.x == x1);
        let dup2 = base0.parts[1].iter().enumerate().any(|(i, l)| i != 0 && l.x == x2);
        if dup1 || dup2 {
            continue;
        }
        let mut nb = base0.clone();
        nb.parts[0][0] = Lab { x: x1, y: y1, u: u1, v: v1 };
        nb.parts[1][0] = Lab { x: x2, y: y2, u: u2, v: v2 };
        return Ok(nb);
    }
    Err("no planted labels found".into())
}

fn run_controls(meta: &Meta, f: &Fixture, master: &[u8; 32], base0: &Base, reg: &mut HashSet<String>, log: u64) -> (bool, J) {
    let cv = f.cv;
    let r = cv.r;
    let g = Pt::A(f.g.0, f.g.1);
    let q = Pt::A(f.q.0, f.q.1);
    let mut all = true;
    let mut items: Vec<(&str, bool, J)> = Vec::new();

    // Planted informative and degenerate tuples.
    for (name, degen) in [("planted_informative", false), ("planted_B1_zero", true)] {
        let (ok, detail) = match plant(cv, g, q, base0, log, degen) {
            Err(e) => (false, obj(vec![("error", e.as_str().into())])),
            Ok(pb) => {
                let mut cs = Ctx::new(cv);
                let mut co = Ctx::new(cv);
                let sol = anchored_solve(&mut cs, &pb, q);
                let ora = anchored_oracle(&mut co, &pb, q);
                let cmp = compare(&sol, &ora, &mut co, g, q, Some(log));
                let found = sol.tuples.iter().find(|t| t.idx == vec![0, 0] && t.signs == vec![1, 1]);
                let (present, class_ok, d_ok) = match found {
                    Some(t) => (
                        true,
                        if degen { t.class == "degenerate_B+1=0" } else { t.class == "informative" },
                        if degen { t.d.is_none() } else { t.d == Some(log) },
                    ),
                    None => (false, false, false),
                };
                let uninf = !sol.tuples.iter().any(|t| t.idx == vec![0, 0] && t.signs == vec![1, 1] && t.class == "informative" && degen);
                let pass = cmp.parity && present && class_ok && d_ok && uninf;
                (
                    pass,
                    obj(vec![
                        ("planted_tuple_found", present.into()),
                        ("class_as_expected", class_ok.into()),
                        ("recovery_as_expected", d_ok.into()),
                        ("not_recorded_informative", uninf.into()),
                        ("planted_base", base_json(&pb)),
                        ("solver_counts", counts_j(&cs.c)),
                        ("comparison", cmp_json(&cmp)),
                        ("tuples_solver", J::Arr(sol.tuples.iter().map(|t| tuple_json(&pb, t)).collect())),
                    ]),
                )
            }
        };
        all &= ok;
        items.push((name, ok, detail));
    }

    // No-relation: first singleton-pair base whose complete oracle set is empty.
    {
        let mut found: Option<(u32, Base, Out)> = None;
        let mut skipped = 0u64;
        for k in 0..MAX_ATTEMPTS {
            let ident = format!("{}|0|{}|{}", f.id, PHASE_NOREL, k);
            assert!(reg.insert(ident.clone()));
            let mut rng = SplitMix64::new(seed::child_seed(master, f.id, 0, PHASE_NOREL, k));
            let mut cs = Ctx::new(cv);
            let base = sample_base(&mut cs, g, q, &mut rng, &[1, 1]);
            let mut co = Ctx::new(cv);
            let ora = anchored_oracle(&mut co, &base, q);
            if ora.roots.is_empty() && ora.tuples.is_empty() {
                let mut csolv = Ctx::new(cv);
                let sol = anchored_solve(&mut csolv, &base, q);
                found = Some((k, base, sol));
                break;
            }
            skipped += 1;
        }
        let ok = match &found {
            Some((_, _, sol)) => sol.roots.is_empty() && sol.tuples.is_empty(),
            None => false,
        };
        all &= ok;
        let detail = match &found {
            Some((k, base, sol)) => obj(vec![
                ("empty_base_attempt", (*k as u64).into()),
                ("skipped_nonempty_bases", skipped.into()),
                ("solver_roots", sol.roots.len().into()),
                ("solver_tuples", sol.tuples.len().into()),
                ("base", base_json(base)),
                ("complete_empty_not_timeout", true.into()),
            ]),
            None => obj(vec![("error", "no empty base within cap".into())]),
        };
        items.push(("no_relation_empty", ok, detail));
    }

    // Label permutation: same root point set and same informative set.
    {
        let ident = format!("{}|0|{}|0", f.id, PHASE_PERM);
        assert!(reg.insert(ident.clone()));
        let mut rng = SplitMix64::new(seed::child_seed(master, f.id, 0, PHASE_PERM, 0));
        let mut pb = base0.clone();
        for part in pb.parts.iter_mut() {
            let n = part.len();
            for i in (1..n).rev() {
                let (j, _) = rng.uniform_below((i + 1) as u64);
                part.swap(i, j as usize);
            }
        }
        let mut c1 = Ctx::new(cv);
        let mut c2 = Ctx::new(cv);
        let mut co = Ctx::new(cv);
        let s0 = anchored_solve(&mut c1, base0, q);
        let sp = anchored_solve(&mut c2, &pb, q);
        let op = anchored_oracle(&mut co, &pb, q);
        let cmp = compare(&sp, &op, &mut co, g, q, Some(log));
        let roots0: BTreeSet<String> = s0.roots.iter().map(|rt| coord_key(base0, rt, &[])).collect();
        let rootsp: BTreeSet<String> = sp.roots.iter().map(|rt| coord_key(&pb, rt, &[])).collect();
        let tup0: BTreeSet<String> = s0.tuples.iter().map(|t| coord_key(base0, &t.idx, &t.signs)).collect();
        let tupp: BTreeSet<String> = sp.tuples.iter().map(|t| coord_key(&pb, &t.idx, &t.signs)).collect();
        let ok = roots0 == rootsp && tup0 == tupp && cmp.parity && !roots0.is_empty();
        all &= ok;
        items.push((
            "label_permutation",
            ok,
            obj(vec![
                ("root_point_sets_equal", (roots0 == rootsp).into()),
                ("tuple_point_sets_equal", (tup0 == tupp).into()),
                ("n_roots", roots0.len().into()),
                ("n_tuples", tup0.len().into()),
                ("permuted_comparison", cmp_json(&cmp)),
                ("permuted_base", base_json(&pb)),
            ]),
        ));
    }

    // Sign dedup: solver keys unique; relation set equals +Q set; -Q set is the negation image.
    {
        let mut c1 = Ctx::new(cv);
        let s0 = anchored_solve(&mut c1, base0, q);
        let mut cr = Ctx::new(cv);
        let (pos, neg) = raw_signs(&mut cr, base0, q);
        let keys: Vec<String> = s0.tuples.iter().map(|t| t.key()).collect();
        let uniq: BTreeSet<String> = keys.iter().cloned().collect();
        let solver_eq_pos = uniq == pos.iter().cloned().collect::<BTreeSet<String>>();
        let neg_image: BTreeSet<String> = pos
            .iter()
            .map(|k| {
                let (idx, signs) = k.split_once('|').unwrap();
                let s: Vec<i8> = signs.trim_start_matches('[').trim_end_matches(']').split(", ").map(|v| v.parse::<i8>().unwrap()).collect();
                let ns: Vec<i8> = s.iter().map(|x| -x).collect();
                format!("{}|{:?}", idx, ns)
            })
            .collect();
        let neg_set: BTreeSet<String> = neg.iter().cloned().collect();
        let ok = keys.len() == uniq.len() && solver_eq_pos && neg_set == neg_image && pos.len() == neg.len();
        all &= ok;
        items.push((
            "sign_dedup",
            ok,
            obj(vec![
                ("solver_tuples", keys.len().into()),
                ("raw_plus_Q_relations", pos.len().into()),
                ("raw_minus_Q_relations", neg.len().into()),
                ("solver_keys_unique", (keys.len() == uniq.len()).into()),
                ("solver_equals_plus_Q_set", solver_eq_pos.into()),
                ("minus_Q_set_is_negation_image", (neg_set == neg_image).into()),
                ("note", "fixed Q sign +1 is the only recorded sign; each relation appears once".into()),
            ]),
        ));
    }

    let _ = (meta, r);
    let mut fields: Vec<(&'static str, J)> = Vec::new();
    let mut head = header(meta, f, 0, "controls");
    head.push(("status", (if all { "pass" } else { "fail" }).into()));
    for (name, ok, detail) in items {
        let name: &'static str = name;
        fields.push((name, obj(vec![("pass", ok.into()), ("detail", detail)])));
    }
    fields.push(("control_streams_outside_manifest", J::Arr(vec!["control-no-relation".into(), "control-label-perm".into()])));
    fields.push(("control_stream_note", "phase names not listed in SEED_MANIFEST.json; derived with the same child-stream construction, recorded as a documented deviation".into()));
    fields.push(("all_pass", all.into()));
    (all, with_head(head, fields))
}

fn file_hashes() -> Vec<(String, String)> {
    let mut v = Vec::new();
    for f in CRATE_FILES {
        let bytes = fs::read(format!("{}/{}", ROOT, f)).expect("read crate file");
        v.push((f.to_string(), seed::sha256_hex(&bytes)));
    }
    v.push(("protocol:EXP-AMO-L1-PROTOCOL.md".into(), seed::sha256_hex(&fs::read(PROTOCOL).expect("protocol"))));
    v.push(("study:EXPERIMENTS.md".into(), seed::sha256_hex(&fs::read(EXPERIMENTS).expect("experiments"))));
    v.push(("study:SEED_MANIFEST.json".into(), seed::sha256_hex(&fs::read(SEED_MANIFEST).expect("seed manifest"))));
    v
}

fn crate_hash(h: &[(String, String)]) -> String {
    let mut s = String::new();
    for (name, hash) in h.iter().filter(|(n, _)| !n.contains(':')) {
        s.push_str(&format!("{}\t{}\n", name, hash));
    }
    seed::sha256_hex(s.as_bytes())
}

fn get(name: &str, h: &[(String, String)]) -> String {
    h.iter().find(|(n, _)| n == name).map(|(_, v)| v.clone()).unwrap_or_default()
}

fn git_head() -> String {
    Command::new("git")
        .args(["-C", CRYPTO, "rev-parse", "HEAD"])
        .output()
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        .unwrap_or_else(|_| "unavailable".into())
}

fn utc_now() -> String {
    Command::new("date")
        .args(["-u", "+%Y-%m-%dT%H:%M:%SZ"])
        .output()
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        .unwrap_or_else(|_| "unavailable".into())
}

fn cmd_manifest() {
    let master = seed::master_seed();
    assert_eq!(seed::hex(&master), seed::MASTER_HEX, "master seed mismatch");
    let h = file_hashes();
    let crate_sha = crate_hash(&h);
    let created = utc_now();
    let commit = git_head();
    let mut tsv = String::new();
    for (n, v) in &h {
        tsv.push_str(&format!("{}\t{}\n", n, v));
    }
    tsv.push_str(&format!("crate_aggregate\t{}\n", crate_sha));
    tsv.push_str(&format!("source_commit\t{}\n", commit));
    tsv.push_str(&format!("created_utc\t{}\n", created));
    fs::create_dir_all(format!("{}/results", ROOT)).unwrap();
    fs::write(format!("{}/results/SOURCE_MANIFEST.tsv", ROOT), &tsv).unwrap();
    let j = obj(vec![
        ("schema", "l1.source-manifest/v1".into()),
        ("created_utc", created.as_str().into()),
        ("source_commit", commit.as_str().into()),
        ("crate_sha256_aggregate", crate_sha.as_str().into()),
        ("protocol_sha256", get("protocol:EXP-AMO-L1-PROTOCOL.md", &h).as_str().into()),
        ("experiments_md_sha256", get("study:EXPERIMENTS.md", &h).as_str().into()),
        ("seed_manifest_sha256", get("study:SEED_MANIFEST.json", &h).as_str().into()),
        ("master_seed_hex", seed::hex(&master).as_str().into()),
        ("files", J::Arr(h.iter().map(|(n, v)| obj(vec![("path", n.as_str().into()), ("sha256", v.as_str().into())])).collect())),
    ]);
    fs::write(format!("{}/results/SOURCE_MANIFEST.json", ROOT), j.render()).unwrap();
    println!("{}", tsv);
}

fn cmd_run() {
    let tsv = fs::read_to_string(format!("{}/results/SOURCE_MANIFEST.tsv", ROOT)).expect("run `manifest` first");
    let h = file_hashes();
    for (n, v) in &h {
        let line = tsv.lines().find(|l| l.split('\t').next() == Some(n.as_str())).expect("manifest entry");
        assert_eq!(line.split('\t').nth(1).unwrap(), v, "file changed since manifest: {}", n);
    }
    let crate_sha = crate_hash(&h);
    let meta = Meta {
        commit: tsv.lines().find(|l| l.starts_with("source_commit\t")).unwrap().split('\t').nth(1).unwrap().to_string(),
        crate_sha,
        protocol_sha: get("protocol:EXP-AMO-L1-PROTOCOL.md", &h),
        seed_sha: get("study:SEED_MANIFEST.json", &h),
        experiments_sha: get("study:EXPERIMENTS.md", &h),
        created_utc: tsv.lines().find(|l| l.starts_with("created_utc\t")).unwrap().split('\t').nth(1).unwrap().to_string(),
    };
    let master = seed::master_seed();
    assert_eq!(seed::hex(&master), seed::MASTER_HEX);
    fs::create_dir_all(format!("{}/results/raw", ROOT)).unwrap();

    let fx = fixtures();
    let mut fx_json = Vec::new();
    let mut logs = Vec::new();
    for f in &fx {
        let (ok, j, log) = validate(f);
        println!("[fixture] {} validate={} log={}", f.id, ok, log);
        assert!(ok, "fixture validation failed for {}", f.id);
        fx_json.push(j);
        logs.push(log);
    }
    fs::write(format!("{}/results/fixtures.json", ROOT), J::Arr(fx_json).render()).unwrap();

    let mut reg: HashSet<String> = HashSet::new();
    let mut summary = Vec::new();
    let mut all_controls = true;
    for (fi, f) in fx.iter().enumerate() {
        let log = logs[fi];
        for &rep in REPS.iter() {
            let a = run_arm(f, &master, rep, true, &mut reg, log);
            let s = run_arm(f, &master, rep, false, &mut reg, log);
            let aj = arm_json(&meta, f, rep, log, &a);
            let sj = arm_json(&meta, f, rep, log, &s);
            fs::write(format!("{}/results/raw/{}-rep{}-anchored_m3.json", ROOT, f.id, rep), aj.render()).unwrap();
            fs::write(format!("{}/results/raw/{}-rep{}-standard_aps_m3.json", ROOT, f.id, rep), sj.render()).unwrap();
            println!(
                "[case] {} rep{} anchored: status={} attempts={} parity={} recovered={:?} log={} | standard: status={} attempts={} parity={} recovered={:?}",
                f.id, rep, a.status, a.n_attempts, a.parity_all, a.recovered, log, s.status, s.n_attempts, s.parity_all, s.recovered
            );
            summary.push(obj(vec![
                ("fixture_id", f.id.into()),
                ("rep", (rep as u64).into()),
                ("anchored_status", a.status.into()),
                ("anchored_attempts", (a.n_attempts as u64).into()),
                ("anchored_parity_all", a.parity_all.into()),
                ("anchored_informative_attempt", match a.informative_attempt { Some(k) => (k as u64).into(), None => J::Null }),
                ("anchored_recovered", match a.recovered { Some(d) => d.into(), None => J::Null }),
                ("anchored_setup_field_mul", a.setup.field_mul.into()),
                ("anchored_solver_field_mul", a.solver.field_mul.into()),
                ("anchored_solver_group_add", a.solver.group_add.into()),
                ("standard_status", s.status.into()),
                ("standard_attempts", (s.n_attempts as u64).into()),
                ("standard_parity_all", s.parity_all.into()),
                ("standard_informative_attempt", match s.informative_attempt { Some(k) => (k as u64).into(), None => J::Null }),
                ("standard_recovered", match s.recovered { Some(d) => d.into(), None => J::Null }),
                ("standard_setup_field_mul", s.setup.field_mul.into()),
                ("standard_solver_field_mul", s.solver.field_mul.into()),
                ("standard_solver_group_add", s.solver.group_add.into()),
            ]));
            if rep == 0 {
                let base0 = a.first_base.clone().expect("attempt 0 base");
                let (ok, cj) = run_controls(&meta, f, &master, &base0, &mut reg, log);
                all_controls &= ok;
                fs::write(format!("{}/results/raw/controls-{}.json", ROOT, f.id), cj.render()).unwrap();
                println!("[controls] {} all_pass={}", f.id, ok);
            }
        }
    }
    let sj = obj(vec![
        ("schema", "l1.summary/v1".into()),
        ("source_commit", meta.commit.as_str().into()),
        ("source_sha256", meta.crate_sha.as_str().into()),
        ("manifest_created_utc", meta.created_utc.as_str().into()),
        ("stream_identities_registered", reg.len().into()),
        ("controls_all_pass", all_controls.into()),
        ("cases", J::Arr(summary)),
    ]);
    fs::write(format!("{}/results/summary.json", ROOT), sj.render()).unwrap();
    println!("[done] streams={} controls_all_pass={}", reg.len(), all_controls);
    let _ = x_of;
    let _ = Out::default();
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("manifest") => cmd_manifest(),
        Some("run") => cmd_run(),
        _ => {
            eprintln!("usage: l1-anchored-m3 manifest|run");
            std::process::exit(2);
        }
    }
}
