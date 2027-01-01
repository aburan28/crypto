//! `genus_ladder`: the discrete logarithm on Jacobians of genus 2, 3, 4, 5
//! over one prime field, by index calculus (full base; double large prime)
//! and by negation-map rho, exact counts, every logarithm certified.
//! Optional arms: Smith's isogeny conditions on the genus-3 curves, and
//! smooth plane quartics (genus 3, not hyperelliptic) with Diem's relations.
//!
//! ```text
//! genus_ladder run --primes 131,257 --genera 2,3,4,5 --curves 4 --seeds 3
//!     [--arms AaCcR] [--cc 2.0] [--max-h 64] [--threads 4] [--rho-cap 3e7]
//!     [--seed-search 600] [--order-method enumerate|bsgs1|bsgs2] [--max-trials 5e7] [--smith] [--smith-census N]
//!     [--quartic] [--quartic-alg] [--qc 3.0] [--restart-sqrt] [--sge W,F]... --out FILE.jsonl
//!     [--group-law cantor|fast|nagao|auto]
//! ```
//!
//! Arms: `A` full base, `a` full base with the parity prefilter, `C` double
//! large prime, `c` double large prime with the prefilter, `R` rho.
//! `--sge W,F` (repeatable; default off) runs every index-calculus arm a
//! second time on the same instance and seed with structured Gaussian
//! elimination before Wiedemann (`w_max = W`, `fill_max = F`), named
//! `<arm>+sge(W,F)`; the arm without it runs and is recorded unchanged.
//! Protocol of the merge: `research/genus_ladder_sge_20261115/PROTOCOL.md`.
//! Arm `s` is arm `w` with the merge: `--sge W,F` (default 4,1.5) reduces the
//! peeled core, then the coordinate Wiedemann solves the reduced matrix; the
//! arm is named `...+sgecoord+sge(W,F)` and only runs merged.
//! `--excess E,K` (repeatable, with `--sge`) adds a run per setting that
//! collects `(1 + E)` times the relations of the stopping rule, keeps the
//! lightest fraction `K` of the peeled core's rows, then merges and solves;
//! named `<arm>+sge(W,F)+ex(E,K)` (`research/genus_ladder_light_rows_20261121`).
//! `--bounded W[,STEP[,EMAX[,COVER]]]` (repeatable, with `--sge`; defaults
//! 0.1, 3.0, 2) adds a run per setting that collects relations in steps of
//! STEP times those at the rule's first stop, up to EMAX, until the selected
//! core (the heaviest rows dropped, each column keeping COVER live rows, down
//! to cols + margin) has mean row weight at most W; then merges and solves.
//! Named `<arm>+sge(W,F)+bd(W,STEP,EMAX,COVER)`
//! (`research/genus_ladder_bounded_core_20261122`).
//! One JSON object per line.  Protocol:
//! `research/genus_ladder_20261114/PROTOCOL.md`.  All figures are
//! `[pcc:unverified]`.

use std::io::Write;
use std::process::ExitCode;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use crypto_lib::cryptanalysis::genus_ladder as gl;
use crypto_lib::cryptanalysis::genus_ladder::{Arm, IcParams};
use crypto_lib::cryptanalysis::ic_boundary::{RhoWalk, WalkPolicy};
use crypto_lib::cryptanalysis::quartic_ladder as ql;
use crypto_lib::cryptanalysis::smith_prop24 as smith;
use serde_json::{json, Value};
use std::hint::black_box;

struct Cfg {
    primes: Vec<u64>,
    genera: Vec<u32>,
    curves: usize,
    seeds: u64,
    arms: String,
    cc: f64,
    qc: f64,
    max_h: u64,
    threads: usize,
    rho_cap: f64,
    seed_search: u64,
    /// `--curve-seeds p=s1/s2/...,p=...`: evaluate only these curve seeds in
    /// the hyperelliptic cells of `p` (to re-run admitted instances of an
    /// earlier study without its seed search).  Same admission path.
    curve_seeds: std::collections::HashMap<u64, Vec<u64>>,
    /// `--group-law cantor|fast|nagao|auto`: the group law of the rho walk
    /// and of the index-calculus relation walk (`gl::GroupLaw`).  `cantor`
    /// (the default) is the frozen instrument, count for count.  `fast`
    /// routes both through `FastJ`, genus 3 and 4 only
    /// (research/rho_audit_rerun_B_20261229).  `nagao` routes both through
    /// the genus-generic `NagaoJ` at every genus
    /// (research/rho_audit_row8_20261231).  `auto` takes `FastJ` at genus 3
    /// and 4, where its explicit formulas are the faster of the two, and
    /// `NagaoJ` at every other genus, so it is never slower than `fast`.
    /// Each law falls back to Cantor on degenerate inputs and is a silent,
    /// recorded no-op at a genus it does not support; results and step counts
    /// are unchanged either way, only the tallied field work.  The emitted
    /// `group_law` field names the law that actually ran, so `auto` is
    /// recorded as `fast` or `nagao`, and a no-op as `cantor`.
    group_law: gl::GroupLaw,
    /// Targets per admitted curve (`--targets`, default 1: the frozen grid).
    targets: u64,
    /// First target index k (`--target-from`, default 0): targets k = from..from+targets,
    /// so a later study can add targets to a curve without re-running earlier ones.
    target_from: u64,
    /// Emit a timing calibration per instance (`--calibrate`).
    calibrate: bool,
    max_trials: u64,
    restart_sqrt: bool,
    smith: bool,
    smith_census: u64,
    quartic: bool,
    /// `--quartic-arms full,2lp,2lp-alg,2lp-kick,2lp-new`: the quartic arms to run
    /// (default `full,2lp`, the frozen pair).  `2lp-alg` is the algebraic
    /// descent with the frozen solve; `2lp-kick` adds the `T` kick after
    /// each decomposition row (`ql::QDiemOpts::kick_t`); `2lp-new` is the
    /// algebraic descent, the kick and the linked solve policy
    /// (`ql::QSolve::Linked`, `--quartic-inhom` rows); `2lp-sfb` is `2lp-new`
    /// with the sampled factor base and a point index of seen points only
    /// (`ql::QFactorBase::Sampled`, no point enumeration).  Any value other
    /// than the default adds descent / solve fields to the quartic records.
    quartic_arms: Vec<String>,
    /// `--quartic-seeds p=s1/s2/...,...`: evaluate only these curve seeds in
    /// the quartic cell of `p` (same admission path, no seed search).
    quartic_seeds: std::collections::HashMap<u64, Vec<u64>>,
    /// `--quartic-diag`: per-attempt rank diagnosis in the quartic records
    /// (dense rank of the core over `F_r`, uncounted).
    quartic_diag: bool,
    /// `--quartic-inhom N`: inhomogeneous rows wanted by the `2lp-new` arm
    /// before its first attempt (default 8, the frozen constant).
    quartic_inhom: u64,
    /// `--quartic-sge W,FILL,EXCESS`: the linear algebra of the `2lp-sfb-sge`
    /// arm (`ql::QLinAlg::SgeCoord`: trim to cols + EXCESS rows, SGE with
    /// `w_max` W and fill bound FILL, square coordinate Wiedemann).
    quartic_sge: (usize, f64, usize),
    quartic_alg: bool,
    sge: Vec<gl::SgeParams>,
    /// `--excess E,K` (repeatable): relation excess with lightest-row selection.
    excess: Vec<gl::ExcessParams>,
    /// `--bounded W,STEP,EMAX,COVER` (repeatable): weight-bounded core.
    bounded: Vec<gl::BoundedParams>,
    order_method: gl::OrderMethod,
    out: String,
}

fn parse() -> Result<Cfg, String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.first().map(String::as_str) != Some("run") {
        return Err(
            "usage: genus_ladder run --primes P,... --genera 2,3,4,5 --out F [options]".into(),
        );
    }
    let mut c = Cfg {
        primes: vec![],
        genera: vec![2, 3, 4, 5],
        curves: 2,
        seeds: 2,
        arms: "AaCcR".into(),
        cc: 2.0,
        qc: 3.0,
        max_h: 64,
        threads: 4,
        rho_cap: 3.0e7,
        seed_search: 600,
        curve_seeds: Default::default(),
        targets: 1,
        target_from: 0,
        calibrate: false,
        max_trials: 50_000_000,
        restart_sqrt: false,
        smith: false,
        smith_census: 0,
        quartic: false,
        quartic_arms: vec!["full".into(), "2lp".into()],
        quartic_seeds: Default::default(),
        quartic_diag: false,
        quartic_inhom: 8,
        quartic_sge: (4, 1.5, 16),
        quartic_alg: false,
        sge: Vec::new(),
        excess: Vec::new(),
        bounded: Vec::new(),
        order_method: gl::OrderMethod::Enumerate,
        group_law: gl::GroupLaw::Cantor,
        out: String::new(),
    };
    let mut i = 1;
    while i < a.len() {
        let flag = a[i].as_str();
        if flag == "--smith" {
            c.smith = true;
            i += 1;
            continue;
        }
        if flag == "--restart-sqrt" {
            c.restart_sqrt = true;
            i += 1;
            continue;
        }
        if flag == "--quartic-alg" {
            c.quartic_alg = true;
            i += 1;
            continue;
        }
        if flag == "--quartic" {
            c.quartic = true;
            i += 1;
            continue;
        }
        if flag == "--quartic-diag" {
            c.quartic_diag = true;
            i += 1;
            continue;
        }
        if flag == "--calibrate" {
            c.calibrate = true;
            i += 1;
            continue;
        }
        let v = a
            .get(i + 1)
            .cloned()
            .ok_or(format!("missing value for {flag}"))?;
        let num = |v: &str| v.parse::<f64>().map_err(|e| format!("{flag}: {e}"));
        match flag {
            "--primes" => {
                c.primes = v
                    .split(',')
                    .map(|s| s.parse().map_err(|e| format!("{e}")))
                    .collect::<Result<_, _>>()?
            }
            "--genera" => {
                c.genera = v
                    .split(',')
                    .map(|s| s.parse().map_err(|e| format!("{e}")))
                    .collect::<Result<_, _>>()?
            }
            "--curves" => c.curves = num(&v)? as usize,
            "--targets" => c.targets = num(&v)? as u64,
            "--target-from" => c.target_from = num(&v)? as u64,
            "--seeds" => c.seeds = num(&v)? as u64,
            "--arms" => c.arms = v,
            "--cc" => c.cc = num(&v)?,
            "--qc" => c.qc = num(&v)?,
            "--max-h" => c.max_h = num(&v)? as u64,
            "--threads" => c.threads = num(&v)? as usize,
            "--rho-cap" => c.rho_cap = num(&v)?,
            "--seed-search" => c.seed_search = num(&v)? as u64,
            "--group-law" => c.group_law = gl::GroupLaw::parse(&v)?,
            "--curve-seeds" => {
                for cell in v.split(',') {
                    let (p, ss) = cell
                        .split_once('=')
                        .ok_or(format!("--curve-seeds wants p=s1/s2,..., not {cell}"))?;
                    let p: u64 = p.parse().map_err(|e| format!("--curve-seeds p: {e}"))?;
                    let ss = ss
                        .split('/')
                        .map(|x| x.parse::<u64>().map_err(|e| format!("--curve-seeds: {e}")))
                        .collect::<Result<Vec<_>, _>>()?;
                    c.curve_seeds.insert(p, ss);
                }
            }
            "--max-trials" => c.max_trials = num(&v)? as u64,
            "--quartic-inhom" => c.quartic_inhom = num(&v)? as u64,
            "--quartic-sge" => {
                let f: Vec<&str> = v.split(',').collect();
                if f.len() != 3 {
                    return Err(format!("--quartic-sge wants W,FILL,EXCESS, not {v}"));
                }
                c.quartic_sge = (
                    f[0].parse().map_err(|e| format!("--quartic-sge W: {e}"))?,
                    f[1].parse()
                        .map_err(|e| format!("--quartic-sge FILL: {e}"))?,
                    f[2].parse()
                        .map_err(|e| format!("--quartic-sge EXCESS: {e}"))?,
                );
            }
            "--quartic-arms" => {
                c.quartic_arms = v.split(',').map(String::from).collect();
                for a in &c.quartic_arms {
                    if ![
                        "full",
                        "2lp",
                        "2lp-alg",
                        "2lp-kick",
                        "2lp-new",
                        "2lp-sfb",
                        "2lp-sfb-sge",
                        "2lp-sfb-sge-nofb",
                        "2lp-sfb-sge-p0",
                        "2lp-sfb-sge-p0i3",
                    ]
                    .contains(&a.as_str())
                    {
                        return Err(format!("--quartic-arms: unknown arm {a}"));
                    }
                }
            }
            "--quartic-seeds" => {
                for cell in v.split(',') {
                    let (p, ss) = cell
                        .split_once('=')
                        .ok_or(format!("--quartic-seeds wants p=s1/s2,..., not {cell}"))?;
                    let p: u64 = p.parse().map_err(|e| format!("--quartic-seeds p: {e}"))?;
                    let ss = ss
                        .split('/')
                        .map(|x| {
                            x.parse::<u64>()
                                .map_err(|e| format!("--quartic-seeds: {e}"))
                        })
                        .collect::<Result<Vec<_>, _>>()?;
                    c.quartic_seeds.insert(p, ss);
                }
            }
            "--smith-census" => c.smith_census = num(&v)? as u64,
            "--sge" => {
                let (w, fm) = v
                    .split_once(',')
                    .ok_or(format!("--sge wants W,F, not {v}"))?;
                let w_max = w.parse::<usize>().map_err(|e| format!("--sge W: {e}"))?;
                let fill_max = num(fm)?;
                if w_max < 1 || fill_max < 1.0 || !fill_max.is_finite() {
                    return Err(format!("--sge wants W >= 1 and F >= 1, not {v}"));
                }
                c.sge.push(gl::SgeParams { w_max, fill_max });
            }
            "--excess" => {
                let (e, k) = v
                    .split_once(',')
                    .ok_or(format!("--excess wants E,K, not {v}"))?;
                let extra = num(e)?;
                let keep = num(k)?;
                if !(extra >= 0.0 && extra.is_finite() && keep > 0.0 && keep <= 1.0) {
                    return Err(format!("--excess wants E >= 0 and 0 < K <= 1, not {v}"));
                }
                c.excess.push(gl::ExcessParams { extra, keep });
            }
            "--bounded" => {
                let f: Vec<&str> = v.split(',').collect();
                if f.is_empty() || f.len() > 4 {
                    return Err(format!("--bounded wants W[,STEP[,EMAX[,COVER]]], not {v}"));
                }
                let target = num(f[0])?;
                let step = f.get(1).map(|x| num(x)).transpose()?.unwrap_or(0.1);
                let extra_max = f.get(2).map(|x| num(x)).transpose()?.unwrap_or(3.0);
                let cover = f.get(3).map(|x| num(x)).transpose()?.unwrap_or(2.0) as u32;
                if !(target > 0.0 && step > 0.0 && extra_max >= step && cover >= 1) {
                    return Err(format!(
                        "--bounded wants W > 0, 0 < STEP <= EMAX, COVER >= 1, not {v}"
                    ));
                }
                c.bounded.push(gl::BoundedParams {
                    target,
                    step,
                    extra_max,
                    cover,
                });
            }
            "--order-method" => c.order_method = gl::OrderMethod::parse(&v)?,
            "--out" => c.out = v,
            _ => return Err(format!("unknown flag {flag}")),
        }
        i += 2;
    }
    if c.primes.is_empty() || c.out.is_empty() {
        return Err("--primes and --out are required".into());
    }
    Ok(c)
}

/// Plain data for one admitted instance (rebuilt inside each worker).
#[derive(Clone)]
enum Spec {
    Hyper {
        p: u64,
        g: u32,
        curve_seed: u64,
        /// The target's seed: the curve seed for the first target (the
        /// frozen instrument), then `curve_seed + k · 1_000_003` (`--targets`).
        target_seed: u64,
        order: u64,
        h: u64,
        r: u64,
    },
    Quartic {
        q: u32,
        curve_seed: u64,
    },
}

fn pool<T: Sync, F: Fn(&T) + Sync>(items: &[T], threads: usize, f: F) {
    let next = AtomicUsize::new(0);
    std::thread::scope(|s| {
        for _ in 0..threads.max(1) {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= items.len() {
                    break;
                }
                f(&items[i]);
            });
        }
    });
}

fn main() -> ExitCode {
    let cfg = match parse() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("{e}");
            return ExitCode::from(2);
        }
    };
    let file = std::fs::File::create(&cfg.out).expect("create --out");
    let out = Mutex::new(std::io::BufWriter::new(file));
    let emit = |v: Value| {
        let mut w = out.lock().unwrap();
        writeln!(w, "{v}").unwrap();
        w.flush().unwrap();
    };
    let t0 = Instant::now();
    let mut config = json!({"kind": "config", "primes": cfg.primes, "genera": cfg.genera, "curves": cfg.curves,
        "seeds": cfg.seeds, "targets": cfg.targets, "target_from": cfg.target_from, "arms": cfg.arms, "cc": cfg.cc, "qc": cfg.qc, "max_h": cfg.max_h,
        "rho_cap": cfg.rho_cap, "seed_search": cfg.seed_search, "max_trials": cfg.max_trials,
        "smith": cfg.smith, "smith_census": cfg.smith_census, "quartic": cfg.quartic,
        "threads": cfg.threads,
        "restart": if cfg.restart_sqrt { json!("min(4096, max(16, sqrt(r)/2))") } else { json!(gl::RESTART) }});
    if cfg.quartic_alg {
        // Only with the flag, so a run without it writes the frozen layout.
        config["quartic_alg"] = json!(true);
    }
    if !cfg.sge.is_empty() {
        // Only with the flag, so a run without it writes the frozen layout.
        config["sge"] = json!(cfg
            .sge
            .iter()
            .map(|s| json!({"w_max": s.w_max, "fill_max": s.fill_max}))
            .collect::<Vec<_>>());
    }
    if cfg.quartic_arms != ["full", "2lp"] || !cfg.quartic_seeds.is_empty() {
        // Only with the flags, so a run without them writes the frozen layout.
        config["quartic_arms"] = json!(cfg.quartic_arms);
        config["quartic_seeds"] = json!(cfg.quartic_seeds);
        if cfg
            .quartic_arms
            .iter()
            .any(|a| a.starts_with("2lp-sfb-sge"))
        {
            config["quartic_sge"] = json!({"w_max": cfg.quartic_sge.0,
                "fill_max": cfg.quartic_sge.1, "excess": cfg.quartic_sge.2});
        }
    }
    if !cfg.excess.is_empty() {
        // Only with the flag, so a run without it writes the frozen layout.
        config["excess"] = json!(cfg
            .excess
            .iter()
            .map(|e| json!({"extra": e.extra, "keep": e.keep}))
            .collect::<Vec<_>>());
    }
    if !cfg.bounded.is_empty() {
        // Only with the flag, so a run without it writes the frozen layout.
        config["bounded"] = json!(cfg
            .bounded
            .iter()
            .map(|b| json!({"target": b.target, "step": b.step, "extra_max": b.extra_max, "cover": b.cover}))
            .collect::<Vec<_>>());
    }
    if cfg.order_method != gl::OrderMethod::Enumerate {
        // Only with the flag, so a run without it writes the frozen layout.
        config["order_method"] = json!(cfg.order_method.name());
    }
    emit(config);

    // ── instance search, one cell per (p, g) and one per quartic prime ──
    let mut cells: Vec<(u64, u32)> = Vec::new();
    for &p in &cfg.primes {
        for &g in &cfg.genera {
            cells.push((p, g));
        }
        if cfg.quartic {
            cells.push((p, 0)); // genus tag 0: the plane-quartic cell
        }
    }
    let specs: Mutex<Vec<Spec>> = Mutex::new(Vec::new());
    pool(&cells, cfg.threads, |&(p, g)| {
        let mut admitted = 0usize;
        let mut tried = 0u64;
        let mut reasons: std::collections::BTreeMap<String, u64> = Default::default();
        let ts = Instant::now();
        let listed = if g == 0 {
            cfg.quartic_seeds.get(&p)
        } else {
            cfg.curve_seeds.get(&p)
        };
        let seeds: Vec<u64> = match listed {
            Some(v) => v.clone(),
            None => (1..=cfg.seed_search).collect(),
        };
        for cs in seeds {
            if admitted >= cfg.curves {
                break;
            }
            tried += 1;
            if g == 0 {
                match ql::make_instance(p as u32, cs, cs, cfg.max_h) {
                    Ok(inst) => {
                        admitted += 1;
                        emit(
                            json!({"kind": "instance", "family": "quartic", "p": p, "g": 3,
                            "curve_seed": cs, "f": inst.f.to_vec(), "order": inst.order,
                            "h": inst.h, "r": inst.r, "n_points": inst.n_points}),
                        );
                        specs.lock().unwrap().push(Spec::Quartic {
                            q: p as u32,
                            curve_seed: cs,
                        });
                    }
                    Err(e) => *reasons.entry(reason_class(&e)).or_default() += 1,
                }
                continue;
            }
            // Prime-order search: a reducible f has J[2](F_p) != 0, so #J is even
            // and cannot pass --max-h 1; skip it before point counting.
            if cfg.max_h == 1 && !gl::f_irreducible(p, &gl::random_f(p, g, cs)) {
                *reasons.entry("f_reducible_even_order".into()).or_default() += 1;
                continue;
            }
            let t_inst = Instant::now();
            match gl::make_instance_with(p, g, cs, cs, cfg.max_h, cfg.order_method) {
                Ok(inst) => {
                    admitted += 1;
                    let mut rec = json!({"kind": "instance", "family": "hyperelliptic", "p": p, "g": g,
                        "curve_seed": cs, "f": inst.curve.f_coeffs(), "order": inst.order,
                        "h": inst.h, "r": inst.r});
                    if cfg.order_method != gl::OrderMethod::Enumerate {
                        rec["order_search_wall_s"] = json!(t_inst.elapsed().as_secs_f64());
                    }
                    if cfg.smith && g == 3 {
                        rec["smith"] = smith_record(&inst.curve.f_coeffs(), p, cs);
                    }
                    emit(rec);
                    for k in cfg.target_from..cfg.target_from + cfg.targets.max(1) {
                        specs.lock().unwrap().push(Spec::Hyper {
                            p,
                            g,
                            curve_seed: cs,
                            target_seed: cs + k * 1_000_003,
                            order: inst.order,
                            h: inst.h,
                            r: inst.r,
                        });
                    }
                }
                Err(e) => *reasons.entry(reason_class(&e)).or_default() += 1,
            }
        }
        emit(
            json!({"kind": "cell", "family": if g == 0 { "quartic" } else { "hyperelliptic" },
            "p": p, "g": if g == 0 { 3 } else { g }, "tried": tried, "admitted": admitted,
            "rejects": reasons, "search_wall_s": ts.elapsed().as_secs_f64()}),
        );
    });

    // ── Smith census: random genus-3 curves with no admission filter ──
    if cfg.smith_census > 0 {
        for &p in &cfg.primes {
            let (mut n, mut ok, mut tract) = (0u64, 0u64, 0u64);
            let mut cs = 1_000_000u64;
            while n < cfg.smith_census {
                cs += 1;
                let f = gl::random_f(p, 3, cs);
                if gl::JCurve::new(p, 3, &f).is_err() {
                    continue;
                }
                let rec = smith_record(&f, p, cs);
                n += 1;
                ok += u64::from(rec["full_success"].as_bool().unwrap_or(false));
                tract += u64::from(rec["n_tractable"].as_u64().unwrap_or(0) > 0);
            }
            emit(
                json!({"kind": "smith_census", "p": p, "curves": n, "with_tractable_subgroup": tract,
                "full_success": ok}),
            );
        }
    }

    // ── runs ──
    let mut tasks: Vec<(Spec, u64)> = Vec::new();
    let mut sp = specs.into_inner().unwrap();
    // Cheap cells first, so a truncated session still holds whole cells.
    sp.sort_by(|a, b| spec_cost(a).partial_cmp(&spec_cost(b)).unwrap());
    for s in &sp {
        for seed in 1..=cfg.seeds {
            tasks.push((s.clone(), seed));
        }
    }
    pool(&tasks, cfg.threads, |(spec, seed)| match spec {
        Spec::Hyper {
            p,
            g,
            curve_seed,
            target_seed,
            order,
            h,
            r,
        } => {
            let curve = gl::JCurve::new(*p, *g, &gl::random_f(*p, *g, *curve_seed))
                .expect("admitted curve");
            let inst =
                gl::instance_from(curve, *order, *h, *r, *target_seed).expect("admitted instance");
            let head = json!({"family": "hyperelliptic", "p": p, "g": g, "curve_seed": curve_seed,
                "target_seed": target_seed, "seed": seed, "r": r, "h": h});
            if cfg.calibrate && *target_seed == *curve_seed && *seed == 1 {
                emit(calibrate(&inst, *p, *g, *curve_seed));
            }
            for ch in cfg.arms.chars() {
                // v: c + coordinate Wiedemann on a square row subset;
                // w: v + the capped unit-T walk (gl::IcExt).
                let no_ext = gl::IcExt::default();
                let (arm, pre, ext) = match ch {
                    'A' => (Arm::Full, false, no_ext),
                    'a' => (Arm::Full, true, no_ext),
                    'C' => (Arm::DoubleLp, false, no_ext),
                    'c' => (Arm::DoubleLp, true, no_ext),
                    'v' => (
                        Arm::DoubleLp,
                        true,
                        gl::IcExt {
                            coord_square: true,
                            unit_t: false,
                            ferrari: false,
                            sge_coord: false,
                        },
                    ),
                    'f' => (
                        Arm::DoubleLp,
                        true,
                        gl::IcExt {
                            coord_square: true,
                            unit_t: true,
                            ferrari: true,
                            sge_coord: false,
                        },
                    ),
                    // s: w + structured Gaussian elimination, then the
                    // coordinate solve on the reduced matrix (needs --sge;
                    // without it the single setting 4,1.5 is used).
                    'x' => (
                        // arm w + Ferrari quartic test + SGE before coordinate Wiedemann
                        Arm::DoubleLp,
                        true,
                        gl::IcExt {
                            coord_square: true,
                            unit_t: true,
                            ferrari: true,
                            sge_coord: true,
                        },
                    ),
                    's' => (
                        Arm::DoubleLp,
                        true,
                        gl::IcExt {
                            coord_square: true,
                            unit_t: true,
                            ferrari: false,
                            sge_coord: true,
                        },
                    ),
                    'w' => (
                        Arm::DoubleLp,
                        true,
                        gl::IcExt {
                            coord_square: true,
                            unit_t: true,
                            ferrari: false,
                            sge_coord: false,
                        },
                    ),
                    'z' => {
                        // Sieved relation search (genus_ladder_sieve), two large
                        // primes. Native work is reported in the same fields as
                        // the IC arms: rel_* includes the individual-log phase.
                        use crypto_lib::cryptanalysis::genus_ladder_sieve as gs;
                        let nb = gl::fb_size_2lp(*p, *g, cfg.cc);
                        let x = gs::run_sieve_ic(&inst, gs::SieveParams::new(nb, *seed, 2));
                        let mut rec = head.clone();
                        rec["kind"] = json!("run");
                        rec["arm"] = json!("Z_sieve_lp2");
                        rec["certified"] = json!(x.certified);
                        rec["exhausted"] = json!(x.exhausted);
                        rec["ok"] = json!(x.recovered == Some(inst.t_secret));
                        rec["group_ops"] = json!(x.group_ops());
                        rec["ind_group_ops"] = json!(x.ind_group_ops);
                        rec["verify_ops"] = json!(x.verify_ops);
                        rec["cantor_mul"] = json!(x.cantor_mul);
                        rec["cantor_inv"] = json!(x.cantor_inv);
                        rec["rel_mul"] = json!(x.rel.mul + x.ind.mul);
                        rec["rel_add"] = json!(x.rel.add + x.ind.add);
                        rec["ind_mul"] = json!(x.ind.mul);
                        rec["ind_add"] = json!(x.ind.add);
                        rec["la_mul"] = json!(x.la.mul);
                        rec["la_add"] = json!(x.la.add);
                        rec["la_wied_mul"] = json!(x.la_wied.mul);
                        rec["la_fallbacks"] = json!(x.la_fallbacks);
                        rec["fb_cols"] = json!(x.fb_cols);
                        rec["lp_max_eff"] = json!(x.lp_max_eff);
                        rec["families"] = json!(x.families);
                        rec["relations"] = json!(x.relations);
                        rec["rels_by_lp"] = json!(x.rels_by_lp);
                        rec["sieve_hits"] = json!(x.sieve_hits);
                        rec["ind_rows"] = json!(x.ind_rows);
                        rec["ind_families"] = json!(x.ind_families);
                        rec["core_rows"] = json!(x.core_rows);
                        rec["core_cols"] = json!(x.core_cols);
                        rec["attempts"] = json!(x.attempts);
                        rec["wall_ns"] = json!(x.wall_ns);
                        emit(rec);
                        continue;
                    }
                    'R' | 'P' | 'B' | 'Q' => {
                        // R: negation-map rho; P: plain rho (walk on points).
                        // B: negation rho, no per-step window, Brent cycle
                        // detection (WalkPolicy::v2). Q: plain rho, no window.
                        let plain = ch == 'P' || ch == 'Q';
                        let expect = (std::f64::consts::PI * *r as f64
                            / if plain { 2.0 } else { 4.0 })
                        .sqrt();
                        let mut rec = head.clone();
                        rec["arm"] = json!(match ch {
                            'P' => "R_rho_plain",
                            'Q' => "R_rho_plain_nowin",
                            'B' => "R_rho_neg_brent",
                            _ => "R_rho_neg",
                        });
                        if expect > cfg.rho_cap {
                            rec["kind"] = json!("skip");
                            rec["reason"] = json!("rho_cap");
                            rec["expected_steps"] = json!(expect);
                        } else {
                            let mut walk = if plain {
                                RhoWalk::plain()
                            } else {
                                RhoWalk::negation()
                            };
                            let policy = if ch == 'B' {
                                WalkPolicy::v2()
                            } else {
                                WalkPolicy::legacy()
                            };
                            if ch == 'B' || ch == 'Q' {
                                walk.cycle_window = 0;
                            }
                            let o = gl::run_rho_policy_law(
                                &inst,
                                *seed,
                                walk,
                                policy,
                                cfg.group_law,
                            );
                            rec["kind"] = json!("run");
                            rec["certified"] = json!(o.certified);
                            rec["ok"] = json!(o.recovered == Some(inst.t_secret));
                            rec["group_ops"] = json!(o.group_ops());
                            rec["walk_ops"] = json!(o.walk_ops);
                            rec["cantor_mul"] = json!(o.cantor_mul);
                            rec["cantor_inv"] = json!(o.cantor_inv);
                            rec["native"] = json!(o.native);
                            rec["steps"] = json!(o.steps);
                            // Per-step work the walk does not emit, in closed
                            // form: one partition hash and two coefficient
                            // additions modulo r per step (symmetric pricing).
                            rec["compares_uncharged"] = json!(o.compares);
                            rec["hash_uncharged"] = json!(o.steps);
                            rec["coef_adds_uncharged"] = json!(2 * o.steps);
                            rec["wall_ns"] = json!(o.wall_ns);
                            rec["group_law"] = json!(o.law.name());
                            rec["fast_ops"] = json!(o.fast_ops);
                            rec["fallback_ops"] = json!(o.fallback_ops);
                            rec["trivial_ops"] = json!(o.trivial_ops);
                        }
                        emit(rec);
                        continue;
                    }
                    _ => continue,
                };
                let settings: Vec<Option<gl::SgeParams>> = if ext.sge_coord {
                    // arm s has no unmerged run: the merge is the arm
                    if cfg.sge.is_empty() {
                        vec![Some(gl::SgeParams {
                            w_max: 4,
                            fill_max: 1.5,
                        })]
                    } else {
                        cfg.sge.iter().copied().map(Some).collect()
                    }
                } else {
                    std::iter::once(None)
                        .chain(cfg.sge.iter().copied().map(Some))
                        .collect()
                };
                // Each merge setting runs plain and, with --excess, once per excess
                // setting; an excess setting without a merge setting runs only
                // when no --sge is given.
                type Combo = (
                    Option<gl::SgeParams>,
                    Option<gl::ExcessParams>,
                    Option<gl::BoundedParams>,
                );
                let mut combos: Vec<Combo> = Vec::new();
                for sge in settings {
                    combos.push((sge, None, None));
                    if sge.is_some() || cfg.sge.is_empty() {
                        for ex in &cfg.excess {
                            combos.push((sge, Some(*ex), None));
                        }
                        for bd in &cfg.bounded {
                            combos.push((sge, None, Some(*bd)));
                        }
                    }
                }
                for (sge, excess, bounded) in combos {
                    let o = gl::run_ic_ext_law(
                        &inst,
                        IcParams {
                            arm,
                            nb: gl::fb_size_2lp(*p, *g, cfg.cc),
                            seed: *seed,
                            max_trials: cfg.max_trials,
                            restart: if cfg.restart_sqrt {
                                gl::restart_sqrt(*r)
                            } else {
                                gl::RESTART
                            },
                            prefilter: pre,
                            verify_relations: false,
                            sge,
                        },
                        ext,
                        excess,
                        bounded,
                        cfg.group_law,
                    );
                    let suffix = match sge {
                        None => String::new(),
                        Some(s) => format!("+sge({},{})", s.w_max, s.fill_max),
                    } + &match excess {
                        None => String::new(),
                        Some(e) => format!("+ex({},{})", e.extra, e.keep),
                    } + &match bounded {
                        None => String::new(),
                        Some(b) => {
                            format!("+bd({},{},{},{})", b.target, b.step, b.extra_max, b.cover)
                        }
                    };
                    let mut rec = head.clone();
                    rec["kind"] = json!("run");
                    rec["arm"] = json!(format!(
                        "{}{}{}{}{}{}{}",
                        o.arm,
                        if pre { "+pre" } else { "" },
                        if ext.coord_square || ext.sge_coord {
                            "+coord"
                        } else {
                            ""
                        },
                        if ext.unit_t { "+unitT" } else { "" },
                        if ext.ferrari { "+ferrari" } else { "" },
                        if ext.sge_coord { "+sgecoord" } else { "" },
                        suffix
                    ));
                    rec["la_fallbacks"] = json!(o.la_fallbacks);
                    rec["ferrari_undecided"] = json!(o.ferrari_undecided);
                    rec["certified"] = json!(o.certified);
                    rec["exhausted"] = json!(o.exhausted);
                    rec["ok"] = json!(o.recovered == Some(inst.t_secret));
                    rec["group_ops"] = json!(o.group_ops());
                    rec["setup_ops"] = json!(o.setup_ops);
                    rec["walk_ops"] = json!(o.walk_ops);
                    rec["verify_ops"] = json!(o.verify_ops);
                    rec["cantor_mul"] = json!(o.cantor_mul);
                    rec["group_law"] = json!(o.group_law.name());
                    rec["fast_ops"] = json!(o.fast_ops);
                    rec["fallback_ops"] = json!(o.fallback_ops);
                    rec["cantor_inv"] = json!(o.cantor_inv);
                    rec["rel_mul"] = json!(o.rel.mul);
                    rec["rel_add"] = json!(o.rel.add);
                    rec["la_mul"] = json!(o.la.mul);
                    rec["la_add"] = json!(o.la.add);
                    rec["la_wied_mul"] = json!(o.la_wied.mul);
                    rec["fb_cols"] = json!(o.fb_cols);
                    rec["trials"] = json!(o.trials);
                    rec["candidates"] = json!(o.candidates);
                    rec["prefilter_rejects"] = json!(o.prefilter_rejects);
                    rec["splits"] = json!(o.splits);
                    rec["relations"] = json!(o.relations);
                    rec["rels_by_lp"] = json!(o.rels_by_lp);
                    rec["core_rows"] = json!(o.core_rows);
                    rec["core_cols"] = json!(o.core_cols);
                    rec["mean_weight_before"] = json!(o.mean_weight_before);
                    rec["mean_weight_after"] = json!(o.mean_weight_after);
                    rec["core_nnz_before_sge"] = json!(o.core_nnz_before_sge);
                    rec["core_nnz_after_sge"] = json!(o.core_nnz_after_sge);
                    rec["attempts"] = json!(o.attempts);
                    if let Some(b) = bounded {
                        rec["bd_target"] = json!(b.target);
                        rec["bd_step"] = json!(b.step);
                        rec["bd_extra_max"] = json!(b.extra_max);
                        rec["bd_cover"] = json!(b.cover);
                        rec["bd_n0"] = json!(o.bd_n0);
                        rec["bd_probes"] = json!(o.bd_probes);
                        rec["bd_extra"] = json!(o.bd_extra);
                        rec["bd_capped"] = json!(o.bd_capped);
                    }
                    if let Some(ex) = excess {
                        rec["excess_extra"] = json!(ex.extra);
                        rec["excess_keep"] = json!(ex.keep);
                    }
                    if excess.is_some() || bounded.is_some() {
                        // Only on excess/bounded runs, so other runs keep the frozen layout.
                        rec["excess_rows_collected"] = json!(o.excess_rows_collected);
                        rec["rows_kept"] = json!(o.rows_kept);
                        rec["mean_weight_before"] = json!(o.mean_weight_before);
                        rec["mean_weight_after"] = json!(o.mean_weight_after);
                        rec["core_nnz_before_sge"] = json!(o.core_nnz_before_sge);
                        rec["core_nnz_after_sge"] = json!(o.core_nnz_after_sge);
                        rec["core_rows_pre"] = json!(o.core_rows_pre);
                        rec["core_cols_pre"] = json!(o.core_cols_pre);
                        rec["la_sel_mul"] = json!(o.la_sel.mul);
                        rec["la_sel_add"] = json!(o.la_sel.add);
                        rec["ex_fallback"] = json!(o.ex_fallback);
                    }
                    if let Some(sp) = sge {
                        // Merge-stage fields, only on merged runs.
                        let st = o.sge;
                        rec["w_max"] = json!(sp.w_max);
                        rec["fill_max"] = json!(sp.fill_max);
                        rec["la_sge_mul"] = json!(o.la_sge.mul);
                        rec["la_sge_add"] = json!(o.la_sge.add);
                        rec["la_wied_add"] = json!(o.la_wied.add);
                        rec["sge_rows_in"] = json!(st.rows_in);
                        rec["sge_cols_in"] = json!(st.cols_in);
                        rec["sge_nnz_in"] = json!(st.nnz_in);
                        rec["sge_generic_in"] = json!(st.generic_in);
                        rec["sge_rows_out"] = json!(st.rows_out);
                        rec["sge_cols_out"] = json!(st.cols_out);
                        rec["sge_nnz_out"] = json!(st.nnz_out);
                        rec["sge_generic_out"] = json!(st.generic_out);
                        rec["sge_merged"] = json!(st.merged);
                        rec["sge_peeled"] = json!(st.peeled);
                        rec["sge_empty"] = json!(st.empty);
                        rec["sge_duplicates"] = json!(st.duplicates);
                        rec["sge_refused"] = json!(st.refused);
                    }
                    rec["wall_ns"] = json!(o.wall_ns);
                    emit(rec);
                }
            }
        }
        Spec::Quartic { q, curve_seed } => {
            let inst = ql::make_instance(*q, *curve_seed, *curve_seed, cfg.max_h)
                .expect("admitted quartic");
            let mut head = json!({"family": "quartic", "p": q, "g": 3, "curve_seed": curve_seed,
                "seed": seed, "r": inst.r, "h": inst.h});
            let sfb_any = cfg.quartic_arms.iter().any(|a| a.starts_with("2lp-sfb"));
            let sge_arm = cfg
                .quartic_arms
                .iter()
                .any(|a| a.starts_with("2lp-sfb-sge"));
            if sfb_any {
                // the instance in full, so certificates can be re-checked independently
                head["f"] = json!(inst.f.to_vec());
                head["p0"] = json!(inst.p0.to_vec());
                head["order"] = json!(inst.order);
                head["t_secret"] = json!(inst.t_secret);
                head["g_class"] = json!(format!("{:?}", inst.g));
                head["target_class"] = json!(format!("{:?}", inst.target));
            }
            let nb2 = (cfg.qc * f64::from(*q).sqrt()).ceil() as usize;
            let ext = cfg.quartic_arms != ["full", "2lp"];
            for name in &cfg.quartic_arms {
                use ql::{QArm as A, QDescent as D, QSolve as S};
                let (arm, nb, descent, solve, kick_t, suffix) = match name.as_str() {
                    "full" => (A::Full, 0usize, D::Scan, S::Legacy, false, ""),
                    "2lp" => (A::DoubleLp, nb2, D::Scan, S::Legacy, false, ""),
                    "2lp-alg" => (A::DoubleLp, nb2, D::Algebraic, S::Legacy, false, "_alg"),
                    "2lp-kick" => (A::DoubleLp, nb2, D::Algebraic, S::Legacy, true, "_kick"),
                    "2lp-sfb" => (A::DoubleLp, nb2, D::Algebraic, S::Linked, true, "_sfb"),
                    "2lp-sfb-sge" => (A::DoubleLp, nb2, D::Algebraic, S::Linked, true, "_sfb_sge"),
                    "2lp-sfb-sge-nofb" => (
                        A::DoubleLp,
                        nb2,
                        D::Algebraic,
                        S::Linked,
                        true,
                        "_sfb_sge_nofb",
                    ),
                    "2lp-sfb-sge-p0" => (
                        A::DoubleLp,
                        nb2,
                        D::Algebraic,
                        S::Linked,
                        true,
                        "_sfb_sge_p0",
                    ),
                    "2lp-sfb-sge-p0i3" => (
                        A::DoubleLp,
                        nb2,
                        D::Algebraic,
                        S::Linked,
                        true,
                        "_sfb_sge_p0i3",
                    ),
                    _ => (A::DoubleLp, nb2, D::Algebraic, S::Linked, true, "_new"),
                };
                let fb = if name.starts_with("2lp-sfb") {
                    ql::QFactorBase::Sampled
                } else {
                    ql::QFactorBase::Enumerated
                };
                let la = if name.starts_with("2lp-sfb-sge") {
                    ql::QLinAlg::SgeCoord {
                        sge: gl::SgeParams {
                            w_max: cfg.quartic_sge.0,
                            fill_max: cfg.quartic_sge.1,
                        },
                        excess: cfg.quartic_sge.2,
                        fallback: name == "2lp-sfb-sge",
                    }
                } else {
                    ql::QLinAlg::Wiedemann
                };
                let o = ql::run_diem_with(
                    &inst,
                    ql::QIcParams {
                        arm,
                        nb,
                        seed: *seed,
                        max_lines: cfg.max_trials,
                        verify_relations: false,
                    },
                    ql::QDiemOpts {
                        descent,
                        solve,
                        diag: cfg.quartic_diag,
                        inhom_rows: if name == "2lp-sfb-sge-p0i3" {
                            3
                        } else if solve == ql::QSolve::Linked {
                            cfg.quartic_inhom
                        } else {
                            8
                        },
                        kick_t,
                        fb,
                        la,
                        p0_lines: name.starts_with("2lp-sfb-sge-p0"),
                    },
                );
                let mut rec = head.clone();
                if cfg.quartic_diag {
                    rec["diag"] = json!(o
                        .diag
                        .iter()
                        .map(
                            |d| json!({"core_rows": d.core_rows, "core_cols": d.core_cols,
                            "t_weight": d.t_weight, "rank": d.rank, "rank_no_t": d.rank_no_t,
                            "outcome": d.outcome, "inhom": d.inhom, "inhom_linked": d.inhom_linked,
                            "ab_rank": d.ab_rank})
                        )
                        .collect::<Vec<_>>());
                }
                rec["kind"] = json!("run");
                rec["arm"] = json!(format!("Q_{}{}", o.arm, suffix));
                if ext {
                    rec["descent"] = json!(format!("{descent:?}"));
                    rec["solve"] = json!(format!("{solve:?}"));
                    rec["kick_t"] = json!(kick_t);
                    rec["rel_decomp_mul"] = json!(o.rel_decomp.mul);
                    rec["rel_decomp_add"] = json!(o.rel_decomp.add);
                    rec["rel_enum_mul"] = json!(o.rel_enum.mul);
                    rec["decomp_relations"] = json!(o.decomp_relations);
                    rec["decomp_fallbacks"] = json!(o.decomp_fallbacks);
                    rec["inhom_linked"] = json!(o.inhom_linked);
                    rec["la_skipped"] = json!(o.la_skipped);
                    rec["inhom_rows"] = json!(if name == "2lp-sfb-sge-p0i3" {
                        3
                    } else if solve == ql::QSolve::Linked {
                        cfg.quartic_inhom
                    } else {
                        8
                    });
                    rec["lines_tried"] = json!(o.lines_tried);
                    if sfb_any {
                        rec["fb_mode"] = json!(format!("{fb:?}"));
                        rec["idx_lookups"] = json!(o.idx_lookups);
                        rec["idx_inserts"] = json!(o.idx_inserts);
                        rec["idx_points"] = json!(o.idx_points);
                        rec["fb_samples"] = json!(o.fb_samples);
                        rec["n_points"] = json!(inst.n_points);
                        rec["rel_enum_add"] = json!(o.rel_enum.add);
                        rec["la_skipped_attempts"] = json!(o.la_skipped);
                        rec["rels_line"] = json!(o.line_relations);
                    }
                    if sge_arm {
                        // per-source split of la (sums to la_mul / la_add)
                        let sp = &o.la_split;
                        for (k, n) in [
                            ("rows", sp.rows),
                            ("dsu", sp.dsu),
                            ("peel", sp.peel),
                            ("tscan", sp.tscan),
                            ("trim", sp.trim),
                            ("sge", sp.sge),
                            ("spmv", sp.spmv),
                            ("bm", sp.bm),
                            ("vec", sp.vec),
                        ] {
                            rec[format!("la_{k}_mul")] = json!(n.mul);
                            rec[format!("la_{k}_add")] = json!(n.add);
                        }
                        rec["la_fallbacks"] = json!(o.la_fallbacks);
                        rec["la_fallbacks_skipped"] = json!(o.la_fallbacks_skipped);
                        rec["la_fallback_rescues"] = json!(o.la_fallback_rescues);
                        rec["p0_lines"] = json!(o.p0_lines);
                        rec["p0_line_relations"] = json!(o.p0_line_relations);
                        rec["core_nnz"] = json!(o.core_nnz);
                        rec["sq_dim"] = json!(o.sq_dim);
                        rec["sq_nnz"] = json!(o.sq_nnz);
                        rec["sge_rows_in"] = json!(o.sge.rows_in);
                        rec["sge_cols_in"] = json!(o.sge.cols_in);
                        rec["sge_nnz_in"] = json!(o.sge.nnz_in);
                        rec["sge_rows_out"] = json!(o.sge.rows_out);
                        rec["sge_cols_out"] = json!(o.sge.cols_out);
                        rec["sge_nnz_out"] = json!(o.sge.nnz_out);
                    }
                }
                rec["certified"] = json!(o.certified);
                if ext {
                    rec["recovered"] = json!(o.recovered);
                }
                rec["exhausted"] = json!(o.exhausted);
                rec["ok"] = json!(o.recovered == Some(inst.t_secret));
                rec["group_ops"] = json!(o.group_ops);
                rec["cantor_mul"] = json!(o.pic_mul);
                rec["cantor_inv"] = json!(o.pic_inv);
                rec["rel_mul"] = json!(o.rel.mul);
                rec["rel_add"] = json!(o.rel.add);
                rec["la_mul"] = json!(o.la.mul);
                rec["la_add"] = json!(o.la.add);
                rec["fb_cols"] = json!(o.fb_cols);
                rec["trials"] = json!(o.lines_tried);
                rec["relations"] = json!(o.relations);
                rec["rels_by_lp"] = json!(o.rels_by_lp);
                rec["decomp_trials"] = json!(o.decomp_trials);
                rec["core_rows"] = json!(o.core_rows);
                rec["core_cols"] = json!(o.core_cols);
                rec["attempts"] = json!(o.attempts);
                rec["wall_ns"] = json!(o.wall_ns);
                if cfg.quartic_alg {
                    rec["rel_enum_mul"] = json!(o.rel_enum.mul);
                    rec["rel_decomp_mul"] = json!(o.rel_decomp.mul);
                }
                emit(rec);
            }
            if cfg.quartic_alg {
                // Algebraic decomposition, without and with the merge, on the
                // same instance and seed as the scan arm `Q_diem_2lp`.
                let nb = (cfg.qc * f64::from(*q).sqrt()).ceil() as usize;
                let settings = [
                    ("+alg", None),
                    (
                        "+alg+sge(8,3)",
                        Some(gl::SgeParams {
                            w_max: 8,
                            fill_max: 3.0,
                        }),
                    ),
                ];
                for (suffix, sge) in settings {
                    let o = ql::run_diem_opts(
                        &inst,
                        ql::QIcParams {
                            arm: ql::QArm::DoubleLp,
                            nb,
                            seed: *seed,
                            max_lines: cfg.max_trials,
                            verify_relations: false,
                        },
                        ql::QIcOpts {
                            decomp: ql::Decomp::Algebraic,
                            sge,
                        },
                    );
                    let mut rec = head.clone();
                    rec["kind"] = json!("run");
                    rec["arm"] = json!(format!("Q_{}{}", o.arm, suffix));
                    rec["certified"] = json!(o.certified);
                    rec["exhausted"] = json!(o.exhausted);
                    rec["ok"] = json!(o.recovered == Some(inst.t_secret));
                    rec["group_ops"] = json!(o.group_ops);
                    rec["cantor_mul"] = json!(o.pic_mul);
                    rec["cantor_inv"] = json!(o.pic_inv);
                    rec["rel_mul"] = json!(o.rel.mul);
                    rec["rel_add"] = json!(o.rel.add);
                    rec["rel_enum_mul"] = json!(o.rel_enum.mul);
                    rec["rel_decomp_mul"] = json!(o.rel_decomp.mul);
                    rec["la_mul"] = json!(o.la.mul);
                    rec["la_add"] = json!(o.la.add);
                    rec["la_sge_mul"] = json!(o.la_sge.mul);
                    rec["la_sge_add"] = json!(o.la_sge.add);
                    rec["fb_cols"] = json!(o.fb_cols);
                    rec["trials"] = json!(o.lines_tried);
                    rec["relations"] = json!(o.relations);
                    rec["rels_by_lp"] = json!(o.rels_by_lp);
                    rec["decomp_trials"] = json!(o.decomp_trials);
                    rec["decomp_relations"] = json!(o.decomp_relations);
                    rec["decomp_fallbacks"] = json!(o.decomp_fallbacks);
                    rec["core_rows"] = json!(o.core_rows);
                    rec["core_cols"] = json!(o.core_cols);
                    rec["attempts"] = json!(o.attempts);
                    if sge.is_some() {
                        rec["sge_rows_in"] = json!(o.sge.rows_in);
                        rec["sge_cols_in"] = json!(o.sge.cols_in);
                        rec["sge_rows_out"] = json!(o.sge.rows_out);
                        rec["sge_cols_out"] = json!(o.sge.cols_out);
                        rec["sge_nnz_in"] = json!(o.sge.nnz_in);
                        rec["sge_nnz_out"] = json!(o.sge.nnz_out);
                    }
                    rec["wall_ns"] = json!(o.wall_ns);
                    emit(rec);
                }
            }
            let expect = (std::f64::consts::PI * inst.r as f64 / 4.0).sqrt();
            let mut rec = head.clone();
            rec["arm"] = json!("Q_rho_neg");
            // A Pic addition is some hundreds of times a genus-3 Cantor step.
            if expect > cfg.rho_cap / 100.0 {
                rec["kind"] = json!("skip");
                rec["reason"] = json!("rho_cap");
                rec["expected_steps"] = json!(expect);
            } else {
                let o = ql::run_rho(&inst, *seed);
                rec["kind"] = json!("run");
                if ext {
                    rec["recovered"] = json!(o.recovered);
                }
                rec["certified"] = json!(o.certified);
                rec["ok"] = json!(o.recovered == Some(inst.t_secret));
                rec["group_ops"] = json!(o.group_ops);
                rec["cantor_mul"] = json!(o.pic_mul);
                rec["cantor_inv"] = json!(o.pic_inv);
                rec["steps"] = json!(o.steps);
                rec["wall_ns"] = json!(o.wall_ns);
            }
            emit(rec);
        }
    });
    emit(json!({"kind": "done", "wall_s": t0.elapsed().as_secs_f64()}));
    ExitCode::SUCCESS
}

fn spec_cost(s: &Spec) -> f64 {
    match s {
        Spec::Hyper { r, g, .. } => (*r as f64).sqrt() * f64::from(*g * *g),
        Spec::Quartic { q, .. } => f64::from(*q).powf(1.5) * 300.0,
    }
}

fn reason_class(e: &str) -> String {
    let e = e.to_ascii_lowercase();
    for (pat, name) in [
        ("squarefree", "not_squarefree"),
        ("not h*r", "order_not_near_prime"),
        ("no h*r", "order_not_near_prime"),
        ("ambiguous", "order_ambiguous"),
        ("no candidate", "order_no_candidate"),
        ("too wide", "order_window_too_wide"),
        ("generator", "no_generator"),
    ] {
        if e.contains(pat) {
            return name.into();
        }
    }
    "other".into()
}

/// Smith's conditions (Propositions 2 and 4) on `y² = f(x)`, `deg f = 7`.
fn smith_record(f: &[u64], p: u64, seed: u64) -> Value {
    let mut rng = smith::SplitMix64(seed ^ p.rotate_left(17));
    match smith::analyze_curve(f, p, &mut rng) {
        None => json!({"analysed": false}),
        Some(o) => json!({
            "analysed": true,
            "cycle_type": o.cycle_type,
            "n_tractable": o.n_tractable(),
            "n_trig": o.n_trig(),
            "full_success": o.full_success(false),
            "full_success_twist": o.full_success(true),
        }),
    }
}

/// Informational timing (never part of a verdict): ns per Cantor addition,
/// per multiplication and addition modulo p, and per multiplication modulo r
/// (u128 reduction, as the linear algebra uses for r >= 2^50), best of 5.
fn calibrate(inst: &gl::Instance, p: u64, g: u32, curve_seed: u64) -> serde_json::Value {
    use std::time::Instant;
    let best = |f: &mut dyn FnMut() -> u64, n: u64| -> f64 {
        let mut b = f64::MAX;
        for _ in 0..5 {
            let t = Instant::now();
            black_box(f());
            b = b.min(t.elapsed().as_nanos() as f64 / n as f64);
        }
        b
    };
    let mut st = curve_seed ^ 0x5eed;
    let (d1, d2) = (
        inst.curve.random_divisor(&mut st),
        inst.curve.random_divisor(&mut st),
    );
    let n_add = 20_000u64;
    let ns_cantor = best(
        &mut || {
            let mut a = d1;
            for _ in 0..n_add {
                a = inst.curve.cantor(a, d2);
            }
            a.deg as u64
        },
        n_add,
    );
    let n = 20_000_000u64;
    let ns_mul_p = best(
        &mut || {
            let mut a = 3u64;
            for i in 0..n {
                a = black_box(a * (i | 1) % p);
            }
            a
        },
        n,
    );
    let ns_add_p = best(
        &mut || {
            let mut a = 3u64;
            for i in 0..n {
                let s = a + (i % p);
                a = black_box(if s >= p { s - p } else { s });
            }
            a
        },
        n,
    );
    let r = inst.r;
    let ns_mul_r = best(
        &mut || {
            let mut a = 3u64;
            for i in 0..n {
                a = black_box(((a as u128 * (i | 1) as u128) % r as u128) as u64);
            }
            a
        },
        n,
    );
    json!({"kind": "calibration", "p": p, "g": g, "curve_seed": curve_seed, "r": r,
        "ns_cantor_add": ns_cantor, "ns_mulmod_p": ns_mul_p, "ns_addmod_p": ns_add_p,
        "ns_mulmod_r": ns_mul_r,
        "w_cal_mul_p": ns_mul_p / ns_cantor, "w_cal_add_p": ns_add_p / ns_cantor,
        "w_cal_mul_r": ns_mul_r / ns_cantor})
}
