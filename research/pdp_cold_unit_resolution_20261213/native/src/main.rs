//! Measurement binary: prices membership the same way for every PDP cold arm
//! and reports whether the cross-unit winner inversion of PR #7923 survives.
//!
//! Modes:
//!   discover <p>...     find and print the deterministic prime-order curve
//!   run [--targets N] [--primes p,...] [--out FILE]
//!
//! Every number is `[pcc:unverified]`.

use std::collections::BTreeSet;
use std::env;
use std::time::Instant;

use base::{Curve, Engine, Pt, Stats, U};
use pdp_cold_unit_resolution as uc;
use prime_pdp_cold_scaling_bigger as base;

const ARMS: [&str; 8] = [
    "full_split",
    "full_split_charged",
    "right_lazy",
    "right_lazy_charged",
    "on_demand",
    "on_demand_charged",
    "both_lazy_scan",
    "both_lazy_charged",
];
const NA: usize = ARMS.len();
/// Arms whose membership is priced, and which may therefore win a unit.
const COMPARABLE: [usize; 4] = [1, 3, 5, 7];

#[derive(Default, Clone)]
struct ArmQuery {
    found: bool,
    verified: bool,
    adds: u64,
    glc: u64,
    pc: u64,
    wit_hash: u64,
    membership_pc: u64,
}

fn med(v: &[u64]) -> u64 {
    let mut s = v.to_vec();
    s.sort_unstable();
    if s.is_empty() {
        0
    } else {
        s[s.len() / 2]
    }
}

fn lcg_targets(c: &Curve, n: usize, seed: u64) -> Vec<Pt> {
    let mut x = seed;
    let mut out = Vec::new();
    while out.len() < n {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let xx = x % c.p;
        let pts = c.points_with_x(xx);
        if !pts.is_empty() {
            out.push(pts[0]);
        }
    }
    out
}

struct Cell {
    p: u64,
    mult: u64,
    label: String,
    json: String,
    identity_ok: bool,
    invariance_ok: bool,
    parity_ok: bool,
    all_verified: bool,
    winners: (String, String, String),
    seconds: f64,
}

#[allow(clippy::too_many_arguments)]
fn measure(c: &Curve, n: U, p: u64, mult: u64, seed: u64, n_targets: usize, label: &str) -> Cell {
    let t0 = Instant::now();
    let root = ((n as f64).powf(0.25)) as u64;
    let b0 = (root * mult).min(c.p);
    let e = Engine::with_b(*c, b0);
    let m = 4usize;
    let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
    let in_box: BTreeSet<Pt> = box_points.iter().copied().collect();

    let split = base::build_split_table(&e, m);
    let split_states = split.left_states() + split.right_states();
    let split_constr_adds = split.stats.group_adds;
    let split_constr_glc = split.stats.group_law_calls;
    // charged membership copy of the left table; its construction comparisons
    // are the price of the structure the merged arm got for free
    let mut charged_left = uc::ChargedLeftHalf::from_split(&split);
    let left_build_pc = charged_left.build_comparisons;
    let (left_half, lst) = base::build_left_half(&e, m);
    let left_constr_adds = lst.group_adds;
    let left_constr_glc = lst.group_law_calls;
    let mut charged_half = uc::ChargedLeftHalf::from_map(&left_half);
    let half_build_pc = charged_half.build_comparisons;
    let mut charged_box = uc::ChargedLeftHalf::from_points(&box_points);
    let box_build_pc = charged_box.build_comparisons;

    let targets = lcg_targets(c, n_targets, seed);
    let mut per_target = String::new();
    let mut found_counts: Vec<u64> = vec![0; NA];
    let mut adds: Vec<Vec<u64>> = vec![Vec::new(); NA];
    let mut glcs: Vec<Vec<u64>> = vec![Vec::new(); NA];
    let mut pcs: Vec<Vec<u64>> = vec![Vec::new(); NA];
    let mut identity_ok = true;
    let mut invariance_ok = true;
    let mut parity_ok = true;
    let mut all_verified = true;

    for (ti, &r) in targets.iter().enumerate() {
        let mut q: Vec<ArmQuery> = vec![ArmQuery::default(); NA];

        let (w0, s0) = split.query(r);
        fill(&mut q[0], &w0, &s0, 0, c, &in_box, r, m, &mut all_verified);

        let (w1, s1, probes1) = uc::split_query_charged(&split, &mut charged_left, r);
        fill(
            &mut q[1],
            &w1,
            &s1,
            probes1,
            c,
            &in_box,
            r,
            m,
            &mut all_verified,
        );

        let (w2, s2) = base::lazy_right_query(&left_half, c, &box_points, m, r);
        fill(&mut q[2], &w2, &s2, 0, c, &in_box, r, m, &mut all_verified);

        let (w3, s3, probes3) =
            uc::lazy_right_query_charged(&mut charged_half, c, &box_points, m, r);
        fill(
            &mut q[3],
            &w3,
            &s3,
            probes3,
            c,
            &in_box,
            r,
            m,
            &mut all_verified,
        );

        let (w4, s4) = base::ondemand_211_query(c, &box_points, &in_box, r);
        fill(&mut q[4], &w4, &s4, 0, c, &in_box, r, m, &mut all_verified);

        let (w5, s5, probes5) = uc::ondemand_211_query_charged(c, &box_points, &mut charged_box, r);
        fill(
            &mut q[5],
            &w5,
            &s5,
            probes5,
            c,
            &in_box,
            r,
            m,
            &mut all_verified,
        );

        let (w6, s6) = base::lazy_both_query(c, &box_points, m, r);
        fill(&mut q[6], &w6, &s6, 0, c, &in_box, r, m, &mut all_verified);

        let (w7, s7, ic, pc7) = uc::lazy_both_query_charged(c, &box_points, m, r);
        fill(
            &mut q[7],
            &w7,
            &s7,
            ic + pc7,
            c,
            &in_box,
            r,
            m,
            &mut all_verified,
        );

        // P1 identity and P2 arithmetic invariance: every merged arm against
        // its charged twin. The charged arm must return the same witness and
        // do the same arithmetic; only its comparison count may differ.
        //
        // Identity compares the full witness encodings, the whole point
        // sequence, not their FNV-1a hashes (owner review 2026-12-12: compare
        // full witness encodings where they are available rather than a
        // 64-bit digest). The hashes stay in the receipt for comparison
        // against the predecessor's, which records only the digest.
        let full: [&Option<Vec<Pt>>; 8] = [&w0, &w1, &w2, &w3, &w4, &w5, &w6, &w7];
        for (a, b) in [(0usize, 1usize), (2, 3), (4, 5), (6, 7)] {
            if full[a] != full[b] || q[a].found != q[b].found {
                identity_ok = false;
            }
            if q[a].adds != q[b].adds || q[a].glc != q[b].glc {
                invariance_ok = false;
            }
        }
        // Parity is agreement between the arms on the same target, not
        // universal success: below density 1 a target may be indecomposable
        // over the box, and then every arm must agree that it is.
        if q.iter().any(|a| a.found != q[0].found) {
            parity_ok = false;
        }

        for k in 0..NA {
            if q[k].found {
                found_counts[k] += 1;
            }
            adds[k].push(q[k].adds);
            glcs[k].push(q[k].glc);
            pcs[k].push(q[k].pc);
        }
        if ti > 0 {
            per_target.push(',');
        }
        per_target.push_str(&format!(
            "{{\"input_hash\":\"{:016x}\",\"arms\":[{}]}}",
            uc::pt_hash(&r),
            q.iter()
                .map(|a| format!(
                    "{{\"found\":{},\"verified\":{},\"adds\":{},\"glc\":{},\"pc\":{},\"membership_pc\":{},\"wit_hash\":\"{:016x}\"}}",
                    a.found, a.verified, a.adds, a.glc, a.pc, a.membership_pc, a.wit_hash
                ))
                .collect::<Vec<_>>()
                .join(",")
        ));
    }

    // construction charged per arm: full split pays table construction; the
    // charged variant pays it plus the membership build; both-lazy pays none.
    // Construction charged per arm, in every unit. The charged arms also pay
    // for building the membership structure their merged twins got for free.
    let constr_adds: Vec<u64> = vec![
        split_constr_adds,
        split_constr_adds,
        left_constr_adds,
        left_constr_adds,
        0,
        0,
        0,
        0,
    ];
    let constr_glc: Vec<u64> = vec![
        split_constr_glc,
        split_constr_glc,
        left_constr_glc,
        left_constr_glc,
        0,
        0,
        0,
        0,
    ];
    let constr_pc: Vec<u64> = vec![0, left_build_pc, 0, half_build_pc, 0, box_build_pc, 0, 0];

    let med_adds: Vec<u64> = (0..NA).map(|k| med(&adds[k])).collect();
    let med_glc: Vec<u64> = (0..NA).map(|k| med(&glcs[k])).collect();
    let med_pc: Vec<u64> = (0..NA).map(|k| med(&pcs[k])).collect();
    let tot_adds: Vec<u64> = (0..NA).map(|k| constr_adds[k] + med_adds[k]).collect();
    let tot_glc: Vec<u64> = (0..NA).map(|k| constr_glc[k] + med_glc[k]).collect();
    let tot_pc: Vec<u64> = (0..NA).map(|k| constr_pc[k] + med_pc[k]).collect();

    // Only arms that pay for membership can win a unit; the merged arms are
    // reported beside them but cannot win a unit they do not pay in.
    let comparable = COMPARABLE;
    let win = |v: &Vec<u64>| -> String {
        let mut best = comparable[0];
        for &k in &comparable {
            if v[k] < v[best] {
                best = k;
            }
        }
        ARMS[best].to_string()
    };
    let winners = (win(&tot_adds), win(&tot_glc), win(&tot_pc));
    let seconds = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\"p\":{p},\"mult\":{mult},\"label\":\"{label}\",\"b\":{b0},\"prime_order\":{n},\
\"target_seed\":{seed},\"targets\":{},\"split_states\":{split_states},\
\"split_construction_adds\":{split_constr_adds},\"left_half_construction_adds\":{left_constr_adds},\
\"membership_build_pc\":{{\"split_left\":{left_build_pc},\"left_half\":{half_build_pc},\"box_set\":{box_build_pc}}},\
\"arms\":{:?},\"densities\":{:?},\"median_query_adds\":{:?},\"median_query_glc\":{:?},\"median_query_pc\":{:?},\
\"total_arm_adds\":{:?},\"total_arm_glc\":{:?},\"total_arm_pc\":{:?},\
\"winner_by_adds\":\"{}\",\"winner_by_glc\":\"{}\",\"winner_by_pc\":\"{}\",\
\"identity_compares\":\"full witness encodings\",\"identity_ok\":{identity_ok},\"invariance_ok\":{invariance_ok},\"parity_ok\":{parity_ok},\
\"all_witnesses_verified\":{all_verified},\"seconds_not_a_benchmark\":{seconds:.3},\
\"per_target\":[{per_target}]}}",
        targets.len(),
        ARMS,
        found_counts
            .iter()
            .map(|c| (*c as f64) / (targets.len().max(1) as f64))
            .collect::<Vec<f64>>(),
        med_adds,
        med_glc,
        med_pc,
        tot_adds,
        tot_glc,
        tot_pc,
        winners.0,
        winners.1,
        winners.2,
    );

    Cell {
        p,
        mult,
        label: label.to_string(),
        json,
        identity_ok,
        invariance_ok,
        parity_ok,
        all_verified,
        winners,
        seconds,
    }
}

#[allow(clippy::too_many_arguments)]
fn fill(
    q: &mut ArmQuery,
    w: &Option<Vec<Pt>>,
    s: &Stats,
    membership_pc: u64,
    c: &Curve,
    in_box: &BTreeSet<Pt>,
    r: Pt,
    m: usize,
    all_verified: &mut bool,
) {
    q.found = w.is_some();
    q.adds = s.group_adds;
    q.glc = s.group_law_calls;
    q.pc = s.point_comparisons;
    q.membership_pc = membership_pc;
    if let Some(w) = w {
        q.verified = base::verify_witness(c, in_box, w, r, m);
        q.wit_hash = uc::wit_hash(w);
    }
    if w.is_some() && !q.verified {
        *all_verified = false;
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() > 1 && args[1] == "discover" {
        for a in &args[2..] {
            let p: u64 = a.parse().expect("prime");
            let t = Instant::now();
            match uc::curve_of(p) {
                Some((c, n, g)) => println!(
                    "{{\"p\":{p},\"a\":{},\"b\":{},\"order\":{n},\"gx\":{},\"gy\":{},\"seconds\":{:.1}}}",
                    c.a,
                    c.b,
                    g.x,
                    g.y,
                    t.elapsed().as_secs_f64()
                ),
                None => println!("{{\"p\":{p},\"curve\":null,\"seconds\":{:.1}}}", t.elapsed().as_secs_f64()),
            }
        }
        return;
    }
    if args.len() > 1 && args[1] == "run" {
        run(&args[2..]);
        return;
    }
    println!("usage: discover <p>... | run [--primes p,..] [--mult k] [--targets n] [--seed hex] [--label s] [--out f]");
}

/// Curve cache: discovery is O(p) per candidate and deterministic, so a cell
/// is replayable from (p, a, b, order) without repeating the enumeration.
fn cached_curve(p: u64, cache_path: &str) -> Option<(Curve, U)> {
    let txt = std::fs::read_to_string(cache_path).unwrap_or_default();
    for line in txt.lines() {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() == 4 && f[0].parse::<u64>().ok() == Some(p) {
            let a: i64 = f[1].parse().ok()?;
            let b: i64 = f[2].parse().ok()?;
            let n: u64 = f[3].parse().ok()?;
            return Some((Curve::new(p, a, b), n));
        }
    }
    let (c, n, _g) = uc::curve_of(p)?;
    let mut t = txt;
    t.push_str(&format!("{p},{},{},{n}\n", c.a, c.b));
    let _ = std::fs::write(cache_path, t);
    Some((c, n))
}

fn run(args: &[String]) {
    let mut primes: Vec<u64> = vec![16777259];
    let mut mult = 4u64;
    let mut targets = 50usize;
    let mut seed = 0x2026_1212u64;
    let mut label = "primary".to_string();
    let mut out = "../records/run.json".to_string();
    let mut cache = "../records/curves.csv".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--primes" => {
                primes = args[i + 1].split(',').map(|x| x.parse().unwrap()).collect();
                i += 2;
            }
            "--mult" => {
                mult = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--targets" => {
                targets = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--seed" => {
                seed = u64::from_str_radix(args[i + 1].trim_start_matches("0x"), 16).unwrap();
                i += 2;
            }
            "--label" => {
                label = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out = args[i + 1].clone();
                i += 2;
            }
            "--cache" => {
                cache = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown argument {other}"),
        }
    }
    let mut cells: Vec<Cell> = Vec::new();
    for &p in &primes {
        let Some((c, n)) = cached_curve(p, &cache) else {
            eprintln!("no prime-order curve at p={p}");
            continue;
        };
        eprintln!(
            "[{label}] p={p} a={} b={} n={n} mult={mult} targets={targets}",
            c.a, c.b
        );
        let cell = measure(&c, n, p, mult, seed, targets, &label);
        eprintln!(
            "[{label}] p={p} done in {:.1}s: identity={} invariance={} parity={} winners={:?}",
            cell.seconds, cell.identity_ok, cell.invariance_ok, cell.parity_ok, cell.winners
        );
        cells.push(cell);
    }
    let identity = cells.iter().all(|c| c.identity_ok);
    let invariance = cells.iter().all(|c| c.invariance_ok);
    let parity = cells.iter().all(|c| c.parity_ok);
    let verified = cells.iter().all(|c| c.all_verified);
    let body = format!(
        "{{\"schema\":\"pdp-cold-unit-resolution/v1\",\"label\":\"{label}\",\"seed\":\"0x{seed:016x}\",\
\"baseline_crate\":\"research/prime_pdp_cold_scaling_bigger_20261212/native (path dependency, not a copy)\",\
\"identity_ok_all\":{identity},\"invariance_ok_all\":{invariance},\"parity_ok_all\":{parity},\
\"all_witnesses_verified\":{verified},\"cells\":[{}]}}",
        cells.iter().map(|c| c.json.clone()).collect::<Vec<_>>().join(",")
    );
    std::fs::write(&out, body).expect("write receipt");
    eprintln!("wrote {out}");
    for c in &cells {
        eprintln!("  p={} mult={} {} -> {:?}", c.p, c.mult, c.label, c.winners);
    }
}
