mod census;
mod closure;
mod controls;
mod curve;
mod json;
mod linalg;
mod oracle;
mod prng;
mod sha256;

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use census::Census;
use closure::{AliasInfo, Closure, Draws};
use curve::{Curve, Ledger, Pt};
use json::J;
use linalg::Echelon;
use oracle::{Fx, Oracle};

pub const L3_DIR: &str = "/Volumes/SSD990-2/amadori-runs/L3";
pub const STUDY_DIR: &str =
    "/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214";
pub const CRYPTO_REPO: &str = "/Volumes/SSD990-2/crypto-amadori-8298";
pub const EXP_ID: &str = "EXP-AMO-L3";
const NULLS: u32 = 30;
const REPS: u8 = 3;
const BOOT: usize = 2000;

fn fixtures() -> Vec<Fx> {
    vec![
        Fx {
            id: "T101",
            curve: Curve { p: 101, a: 59, b: 6 },
            r: 107,
            g: Pt::A(78, 4),
            q: Pt::A(28, 28),
            d_pub: Some(37),
            d_eval: 0,
            a_seed: 3,
        },
        Fx {
            id: "T211",
            curve: Curve { p: 211, a: 166, b: 158 },
            r: 227,
            g: Pt::A(155, 121),
            q: Pt::A(79, 79),
            d_pub: Some(73),
            d_eval: 0,
            a_seed: 4,
        },
        Fx {
            id: "T1009",
            curve: Curve { p: 1009, a: 1, b: 14 },
            r: 1013,
            g: Pt::A(0, 425),
            q: Pt::A(779, 357),
            d_pub: None,
            d_eval: 0,
            a_seed: 6,
        },
    ]
}

fn results_dir() -> PathBuf {
    Path::new(L3_DIR).join("results")
}

fn file_sha(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|e| format!("read {}: {}", path.display(), e))?;
    Ok(prng::hex(&sha256::sha256(&bytes)))
}

fn git_head() -> String {
    Command::new("git")
        .args(["-C", CRYPTO_REPO, "rev-parse", "HEAD"])
        .output()
        .ok()
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_string())
        .unwrap_or_else(|| "unknown".into())
}

fn source_files() -> Vec<String> {
    let mut v: Vec<String> = fs::read_dir(Path::new(L3_DIR).join("src"))
        .map(|rd| {
            rd.filter_map(|e| e.ok())
                .map(|e| format!("src/{}", e.file_name().to_string_lossy()))
                .filter(|s| s.ends_with(".rs"))
                .collect()
        })
        .unwrap_or_default();
    v.sort();
    v.push("Cargo.toml".into());
    v
}

fn sum_lines() -> Result<Vec<(String, String)>, String> {
    let mut out = Vec::new();
    let ext = [
        Path::new(STUDY_DIR).join("experiments/EXP-AMO-L3-PROTOCOL.md"),
        Path::new(STUDY_DIR).join("EXPERIMENTS.md"),
        Path::new(STUDY_DIR).join("SEED_MANIFEST.json"),
    ];
    for p in ext.iter() {
        out.push((file_sha(p)?, p.display().to_string()));
    }
    for rel in source_files() {
        out.push((file_sha(&Path::new(L3_DIR).join(&rel))?, rel));
    }
    Ok(out)
}

fn write_manifest(stamp: &str) -> Result<(), String> {
    let lines = sum_lines()?;
    let mut text = String::new();
    for (h, p) in &lines {
        text.push_str(&format!("{}  {}\n", h, p));
    }
    fs::create_dir_all(results_dir()).map_err(|e| e.to_string())?;
    fs::write(results_dir().join("SHA256SUMS.txt"), &text).map_err(|e| e.to_string())?;
    let master = prng::hex(&prng::master_bytes());
    let master_ok = master == prng::MASTER_HEX;
    let mut streams = Vec::new();
    let mstream = prng::master_bytes();
    for fid in ["T101", "T211", "T1009"] {
        for rep in 0..REPS {
            let s = prng::child_seed(&mstream, fid, rep, "closure-seed", 0);
            streams.push(J::obj(vec![
                ("fixture_id", J::s(fid)),
                ("replicate", J::U(rep as u64)),
                ("phase", J::s("closure-seed")),
                ("logical_index", J::U(0)),
                ("derived_seed_hex", J::S(format!("{:016x}", s))),
            ]));
        }
    }
    let manifest = J::obj(vec![
        ("schema", J::s("amadori-l3-manifest/v1")),
        ("experiment_id", J::s(EXP_ID)),
        ("created_utc", J::s(stamp)),
        ("crypto_repo_head_read_only", J::S(git_head())),
        ("study_base_commit_declared", J::s("4cab50fa7cd")),
        ("master_seed_hex_check", J::B(master_ok)),
        ("master_seed_hex", J::S(master)),
        ("closure_stream_derived_seeds", J::A(streams)),
        ("null_stream_note", J::s("null-base-size-<s> derived seeds are logged per record at run time (s is the closure size)")),
        ("sums_file", J::s("results/SHA256SUMS.txt")),
    ]);
    fs::write(results_dir().join("MANIFEST.json"), manifest.to_text() + "\n").map_err(|e| e.to_string())?;
    println!("manifest written: {} files hashed", lines.len());
    if !master_ok {
        return Err("master seed check failed".into());
    }
    Ok(())
}

struct Hashes {
    protocol: String,
    source_agg: String,
    seed: String,
    commit: String,
}

fn verify_sums() -> Result<Hashes, String> {
    let text = fs::read_to_string(results_dir().join("SHA256SUMS.txt"))
        .map_err(|e| format!("missing manifest: {}", e))?;
    let mut src_lines = String::new();
    let mut protocol = String::new();
    let mut seed = String::new();
    for line in text.lines() {
        let (h, p) = line.split_once("  ").ok_or("bad sums line")?;
        let path = if p.starts_with('/') { PathBuf::from(p) } else { Path::new(L3_DIR).join(p) };
        let now = file_sha(&path)?;
        if now != h {
            return Err(format!("hash mismatch for {} (manifest {} now {})", p, h, now));
        }
        if p.ends_with("EXP-AMO-L3-PROTOCOL.md") {
            protocol = h.to_string();
        } else if p.ends_with("SEED_MANIFEST.json") {
            seed = h.to_string();
        } else {
            src_lines.push_str(line);
            src_lines.push('\n');
        }
    }
    Ok(Hashes {
        protocol,
        source_agg: prng::hex(&sha256::sha256(src_lines.as_bytes())),
        seed,
        commit: git_head(),
    })
}

fn replay_points(fx: &Fx, orc: &Oracle, pts: &[Pt], labs: &[(u64, u64)], l: &mut Ledger) -> u64 {
    let mut fail = 0;
    for (p, &(u, v)) in pts.iter().zip(labs) {
        let a = orc.mul(fx.g, u, l);
        let b = orc.mul(fx.q, v, l);
        if orc.add(a, b, l) != *p {
            fail += 1;
        }
    }
    fail
}

fn alt_checks(fx: &Fx, orc: &Oracle, cl: &Closure, l: &mut Ledger) -> (u64, u64) {
    let r = fx.r;
    let (mut checks, mut fail) = (0u64, 0u64);
    for z in 0..cl.s {
        let c = &cl.exprs[z][0];
        for e in &cl.exprs[z][1..] {
            checks += 1;
            let du = (e.label.0 + r - c.label.0) % r;
            let dv = (e.label.1 + r - c.label.1) % r;
            let a = orc.mul(fx.g, du, l);
            let b = orc.mul(fx.q, dv, l);
            if orc.add(a, b, l) != Pt::O {
                fail += 1;
            }
        }
    }
    (checks, fail)
}

struct RepData {
    fx: Fx,
    rep: u8,
    closure_seed: u64,
    draws: Draws,
    cl: Closure,
    ai: AliasInfo,
    l_seed: Ledger,
    l_build: Ledger,
    l_wrank: Ledger,
    l_replay: Ledger,
    pts_fail: u64,
    alt_checks: u64,
    alt_fail: u64,
}

fn build_rep(fx: &Fx, rep: u8, streams: &mut prng::Streams) -> Result<RepData, String> {
    let mut rng = streams.open(fx.id, rep, "closure-seed", 0)?;
    let closure_seed = streams.log.last().unwrap().4;
    let mut l_seed = Ledger::default();
    let draws = closure::draw_base(&fx.curve, fx.g, fx.q, fx.r, &mut rng, fx.a_seed, &mut l_seed);
    let mut l_build = Ledger::default();
    let cl = closure::build(&fx.curve, &draws, fx.r, &mut l_build);
    let mut l_wrank = Ledger::default();
    let ai = closure::alias_info(&cl, fx.r, &mut l_wrank);
    let orc = Oracle::new(fx.curve);
    let mut l_replay = Ledger::default();
    let pts_fail = replay_points(fx, &orc, &cl.pts, &cl.labs, &mut l_replay);
    let (alt_checks, alt_fail) = alt_checks(fx, &orc, &cl, &mut l_replay);
    Ok(RepData {
        fx: fx.clone(),
        rep,
        closure_seed,
        draws,
        cl,
        ai,
        l_seed,
        l_build,
        l_wrank,
        l_replay,
        pts_fail,
        alt_checks,
        alt_fail,
    })
}

#[derive(Clone, Debug)]
struct ArmNum {
    fid: &'static str,
    a: usize,
    rep: u8,
    null: bool,
    s: usize,
    zero_raw: u64,
    alias: u64,
    b0: u64,
    informative: u64,
    rank_alias: usize,
    rank_raw: usize,
    quotient: usize,
    w_lit: u64,
    y_lit: f64,
    y_field: f64,
    failures: u64,
}

fn ratio(n: u64, d: u64) -> f64 {
    if d == 0 {
        f64::NAN
    } else {
        n as f64 / d as f64
    }
}

fn charges(parts: &[(&str, Ledger)]) -> (J, Ledger) {
    let mut tot = Ledger::default();
    let mut items = Vec::new();
    for (n, l) in parts {
        tot.absorb(l);
        items.push((n.to_string(), l.json()));
    }
    (J::O(items), tot)
}

fn arm_num(fx: &Fx, a: usize, rep: u8, null: bool, c: &Census, sm: &census::Summary, tot: &Ledger, failures: u64) -> ArmNum {
    let w = tot.w_literal();
    ArmNum {
        fid: fx.id,
        a,
        rep,
        null,
        s: sm.s,
        zero_raw: c.tally.zero_raw,
        alias: c.tally.alias,
        b0: c.tally.b0,
        informative: c.tally.informative,
        rank_alias: sm.rank_alias,
        rank_raw: sm.rank_raw,
        quotient: sm.quotient_rank,
        w_lit: w,
        y_lit: ratio(sm.quotient_rank as u64, w),
        y_field: ratio(sm.quotient_rank as u64, tot.w_field()),
        failures: failures + c.tally.route_mismatch + c.tally.invalid_replay,
    }
}

fn closure_json(rd: &RepData, c: &Census, sm: &census::Summary, parts: &J, tot: &Ledger, num: &ArmNum) -> J {
    let cl = &rd.cl;
    let points: Vec<J> = (0..cl.s)
        .map(|z| {
            let (x, y) = match cl.pts[z] {
                Pt::A(x, y) => (x, y),
                Pt::O => (0, 0),
            };
            let chosen = &cl.exprs[z][0];
            let alts: Vec<J> = cl.exprs[z][1..]
                .iter()
                .map(|e| J::A(e.children.iter().map(|&i| J::U(i as u64)).collect()))
                .collect();
            J::obj(vec![
                ("index", J::U(z as u64)),
                ("x", J::U(x)),
                ("y", J::U(y)),
                ("label_uv", J::A(vec![J::U(cl.labs[z].0), J::U(cl.labs[z].1)])),
                (
                    "chosen_expression_children",
                    J::A(chosen.children.iter().map(|&i| J::U(i as u64)).collect()),
                ),
                ("alternative_expressions_children", J::A(alts)),
            ])
        })
        .collect();
    J::obj(vec![
        ("arm", J::s("closure")),
        ("experiment_id", J::s(EXP_ID)),
        ("fixture_id", J::s(rd.fx.id)),
        ("seed_id", J::U(rd.rep as u64)),
        ("a", J::U(rd.fx.a_seed as u64)),
        ("s", J::U(sm.s as u64)),
        ("derived_seed_closure_seed", J::S(format!("{:016x}", rd.closure_seed))),
        ("status", J::s("complete")),
        (
            "draws",
            J::obj(vec![
                ("attempts", J::U(rd.draws.attempts)),
                ("rejected_infinity", J::U(rd.draws.rej_inf)),
                ("rejected_duplicate_x", J::U(rd.draws.rej_dupx)),
                ("rng_rejections", J::U(rd.draws.rng_rej)),
            ]),
        ),
        (
            "closure",
            J::obj(vec![
                ("triples_total", J::U(cl.triple_total)),
                ("triples_at_infinity", J::U(cl.triple_inf)),
                ("alternative_expression_hits", J::U(cl.alt_hits)),
                ("generating_rows_chosen", J::U(rd.ai.chosen_rows)),
                ("generating_rows_alternative_differences", J::U(rd.ai.alt_rows)),
                ("zero_rows", J::U(rd.ai.zero_rows)),
                ("duplicate_rows", J::U(rd.ai.dup_rows)),
                ("rank_alias", J::U(rd.ai.rank_alias as u64)),
                ("points", J::A(points)),
            ]),
        ),
        ("label_replay_point_mismatches", J::U(rd.pts_fail)),
        ("alternative_label_checks", J::U(rd.alt_checks)),
        ("alternative_label_mismatches", J::U(rd.alt_fail)),
        ("census", c.json(sm)),
        ("charges", parts.clone()),
        ("W_work", J::obj(vec![
            ("literal", J::U(tot.w_literal())),
            ("full", J::U(tot.w_full())),
            ("field_only", J::U(tot.w_field())),
        ])),
        ("Y_literal", J::F(num.y_lit)),
        ("Y_field_only", J::F(num.y_field)),
        ("outcome", J::obj(vec![
            ("verified_group_identity", J::B(c.tally.invalid_replay == 0)),
            ("replay_status", J::s(if c.tally.invalid_replay == 0 && rd.pts_fail == 0 { "pass" } else { "fail" })),
        ])),
    ])
}

fn null_json(rd: &RepData, idx: u32, s: usize, derived: u64, c: &Census, sm: &census::Summary, parts: &J, tot: &Ledger, num: &ArmNum, pts_fail: u64) -> J {
    J::obj(vec![
        ("arm", J::s("null")),
        ("experiment_id", J::s(EXP_ID)),
        ("fixture_id", J::s(rd.fx.id)),
        ("seed_id", J::U(rd.rep as u64)),
        ("null_index", J::U(idx as u64)),
        ("s", J::U(s as u64)),
        ("derived_seed", J::S(format!("{:016x}", derived))),
        ("status", J::s("complete")),
        ("census", c.json(sm)),
        ("label_replay_point_mismatches", J::U(pts_fail)),
        ("charges", parts.clone()),
        ("W_work", J::obj(vec![
            ("literal", J::U(tot.w_literal())),
            ("full", J::U(tot.w_full())),
            ("field_only", J::U(tot.w_field())),
        ])),
        ("Y_literal", J::F(num.y_lit)),
        ("Y_field_only", J::F(num.y_field)),
    ])
}

fn median(v: &mut Vec<f64>) -> f64 {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// Percentile bootstrap of R = median(closure)/median(pooled null). Analysis-only SplitMix seed, not a frozen stream.
fn bootstrap(closure_vals: &[f64], null_by_rep: &[Vec<f64>]) -> (f64, f64, usize) {
    let mut rng = prng::SplitMix::new(0x4C33_B007_0000_0001);
    let mut vals = Vec::new();
    let mut undefined = 0usize;
    let mut dummy = 0u64;
    for _ in 0..BOOT {
        let mut cv: Vec<f64> = (0..closure_vals.len())
            .map(|_| closure_vals[rng.uniform_below(closure_vals.len() as u64, &mut dummy) as usize])
            .collect();
        let mut pool: Vec<f64> = Vec::new();
        for reps in null_by_rep {
            for _ in 0..reps.len() {
                pool.push(reps[rng.uniform_below(reps.len() as u64, &mut dummy) as usize]);
            }
        }
        let mc = median(&mut cv);
        let mn = median(&mut pool);
        let r = mc / mn;
        if r.is_finite() {
            vals.push(r);
        } else {
            undefined += 1;
        }
    }
    if vals.is_empty() {
        return (f64::NAN, f64::NAN, undefined);
    }
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let lo = vals[((vals.len() as f64) * 0.025) as usize];
    let hi = vals[(((vals.len() as f64) * 0.975) as usize).min(vals.len() - 1)];
    (lo, hi, undefined)
}

fn fmt(x: f64) -> String {
    if x.is_finite() {
        format!("{:.4}", x)
    } else {
        "undef".into()
    }
}

fn run_all(stamp: &str) -> Result<(), String> {
    let hashes = verify_sums()?;
    let master = prng::master_bytes();
    if prng::hex(&master) != prng::MASTER_HEX {
        return Err("master seed mismatch".into());
    }
    let mut fxs = fixtures();
    let mut fix_json = Vec::new();
    for fx in fxs.iter_mut() {
        let (j, d) = oracle::check_fixture(fx)?;
        fx.d_eval = d;
        fix_json.push(j);
    }
    let rd_dir = results_dir().join("raw");
    fs::create_dir_all(&rd_dir).map_err(|e| e.to_string())?;
    fs::write(results_dir().join("fixtures.json"), J::A(fix_json).to_text() + "\n").map_err(|e| e.to_string())?;
    println!("[{}] fixtures pass", stamp);

    let mut streams = prng::Streams::new(master);
    let mut reps: Vec<RepData> = Vec::new();
    for fx in &fxs {
        for rep in 0..REPS {
            reps.push(build_rep(fx, rep, &mut streams)?);
        }
    }
    println!("closure builds done: {}", reps.iter().map(|r| format!("{}/{}:s={}", r.fx.id, r.rep, r.cl.s)).collect::<Vec<_>>().join(" "));

    let mut all_ctl = Vec::new();
    for fx in &fxs {
        let rd = reps.iter().find(|r| r.fx.id == fx.id && r.rep == 0).unwrap();
        all_ctl.extend(controls::run(&rd.fx, &rd.cl, &rd.ai));
    }
    let ctl_pass = all_ctl.iter().all(|c| c.pass);
    let ctl_json = J::A(
        all_ctl
            .iter()
            .map(|c| J::obj(vec![("name", J::s(c.name)), ("pass", J::B(c.pass)), ("detail", c.detail.clone())]))
            .collect(),
    );
    fs::write(results_dir().join("controls.json"), ctl_json.to_text() + "\n").map_err(|e| e.to_string())?;
    for c in &all_ctl {
        println!("control {:<48} {}", c.name, if c.pass { "PASS" } else { "FAIL" });
    }
    if !ctl_pass {
        return Err("controls failed; full runs not executed".into());
    }

    let mut nums: Vec<ArmNum> = Vec::new();
    for rd in &reps {
        let fx = &rd.fx;
        let r = fx.r;
        let s = rd.cl.s;
        let mut c = Census::new(fx, rd.cl.pts.clone(), rd.cl.labs.clone(), rd.ai.basis.clone(), rd.ai.gens.clone());
        c.run_all();
        let sm = c.finish();
        let (parts, tot) = charges(&[
            ("construction_seed", rd.l_seed),
            ("closure_build", rd.l_build),
            ("W_build_rank", rd.l_wrank),
            ("census", c.l_census),
            ("alias_membership_and_quotient", c.l_alias),
            ("replay", { let mut x = c.l_replay; x.absorb(&rd.l_replay); x }),
            ("target", c.l_target),
        ]);
        let vj = c.l_verify.json();
        let num = arm_num(fx, rd.fx.a_seed, rd.rep, false, &c, &sm, &tot, rd.pts_fail + rd.alt_fail);
        let parts = J::O(vec![("primary".into(), parts), ("verification_route_B_excluded_from_W".into(), vj)]);
        let cj = closure_json(rd, &c, &sm, &parts, &tot, &num);
        let mut null_recs: Vec<J> = Vec::new();
        for idx in 0..NULLS {
            let phase = format!("null-base-size-{}", s);
            let mut rng = streams.open(fx.id, rd.rep, &phase, idx)?;
            let derived = streams.log.last().unwrap().4;
            let mut ln = Ledger::default();
            let draws = closure::draw_base(&fx.curve, fx.g, fx.q, r, &mut rng, s, &mut ln);
            let orc = Oracle::new(fx.curve);
            let mut lr = Ledger::default();
            let pf = replay_points(fx, &orc, &draws.pts, &draws.labs, &mut lr);
            let mut nc = Census::new(fx, draws.pts.clone(), draws.labs.clone(), Echelon::new(s, r), Vec::new());
            nc.run_all();
            let nsm = nc.finish();
            let (nparts, ntot) = charges(&[
                ("null_base_draws", ln),
                ("census", nc.l_census),
                ("alias_membership_and_quotient", nc.l_alias),
                ("replay", { let mut x = nc.l_replay; x.absorb(&lr); x }),
                ("target", nc.l_target),
            ]);
            let nparts = J::O(vec![("primary".into(), nparts), ("verification_route_B_excluded_from_W".into(), nc.l_verify.json())]);
            let nnum = arm_num(fx, rd.fx.a_seed, rd.rep, true, &nc, &nsm, &ntot, pf);
            null_recs.push(null_json(rd, idx, s, derived, &nc, &nsm, &nparts, &ntot, &nnum, pf));
            nums.push(nnum);
        }
        nums.push(num);
        let file = rd_dir.join(format!("{}_a{}_rep{}.json", fx.id, fx.a_seed, rd.rep));
        let doc = J::obj(vec![
            ("schema", J::s("amadori-l3-record/v1")),
            ("experiment_id", J::s(EXP_ID)),
            ("source_commit_crypto_repo_head", J::S(hashes.commit.clone())),
            ("source_sha256_aggregate", J::S(hashes.source_agg.clone())),
            ("protocol_sha256", J::S(hashes.protocol.clone())),
            ("seed_manifest_sha256", J::S(hashes.seed.clone())),
            ("closure", cj),
            ("nulls", J::A(null_recs)),
        ]);
        fs::write(&file, doc.to_text() + "\n").map_err(|e| e.to_string())?;
        let cn = nums.iter().rev().find(|n| !n.null).unwrap();
        println!(
            "cell {} a={} rep={} s={} closure zero_sum={} alias={} b0={} informative={} rank_alias={} rank_raw={} quotient={} Y={:.3e}",
            fx.id, fx.a_seed, rd.rep, s, cn.zero_raw, cn.alias, cn.b0, cn.informative, cn.rank_alias, cn.rank_raw, cn.quotient, cn.y_lit
        );
    }

    // Summary
    let mut summary_rows = String::new();
    summary_rows.push_str("| fixture | a | rep | s | closure zero-sum | alias | B=0 | non-alias informative | rank_alias | rank_raw | quotient rank | W_work (literal) | Y_closure | null median Y (rep) | per-rep ratio |\n");
    summary_rows.push_str("|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|\n");
    let mut cell_json = Vec::new();
    for fx in &fxs {
        let cl: Vec<&ArmNum> = nums.iter().filter(|n| n.fid == fx.id && !n.null).collect();
        let nl: Vec<&ArmNum> = nums.iter().filter(|n| n.fid == fx.id && n.null).collect();
        let mut closure_y: Vec<f64> = Vec::new();
        let mut null_by_rep: Vec<Vec<f64>> = Vec::new();
        let mut null_all: Vec<f64> = Vec::new();
        let mut closure_yf: Vec<f64> = Vec::new();
        let mut null_all_f: Vec<f64> = Vec::new();
        let mut null_by_rep_f: Vec<Vec<f64>> = Vec::new();
        for rep in 0..REPS {
            let c = cl.iter().find(|n| n.rep == rep).unwrap();
            let ns: Vec<&&ArmNum> = nl.iter().filter(|n| n.rep == rep).collect();
            let mut ys: Vec<f64> = ns.iter().map(|n| n.y_lit).collect();
            let mut yfs: Vec<f64> = ns.iter().map(|n| n.y_field).collect();
            let med_rep = median(&mut ys.clone());
            let per = c.y_lit / med_rep;
            summary_rows.push_str(&format!(
                "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |\n",
                fx.id, fx.a_seed, rep, c.s, c.zero_raw, c.alias, c.b0, c.informative, c.rank_alias, c.rank_raw,
                c.quotient, c.w_lit, fmt(c.y_lit), fmt(med_rep), fmt(per)
            ));
            closure_y.push(c.y_lit);
            closure_yf.push(c.y_field);
            null_all.extend(ys.iter().cloned());
            null_all_f.extend(yfs.iter().cloned());
            null_by_rep.push(ys);
            null_by_rep_f.push(yfs);
        }
        let null_zero = null_all.iter().filter(|&&y| y == 0.0).count();
        let null_nonzero_informative: u64 = nl.iter().map(|n| n.informative).sum();
        let closure_zero_sum: u64 = cl.iter().map(|n| n.zero_raw).sum();
        let null_zero_sum: u64 = nl.iter().map(|n| n.zero_raw).sum();
        let null_alias: u64 = nl.iter().map(|n| n.alias).sum();
        let mut cy = closure_y.clone();
        let med_c = median(&mut cy);
        let med_n = median(&mut null_all.clone());
        let r_cell = if med_n > 0.0 { med_c / med_n } else { f64::NAN };
        let (lo, hi, undef) = bootstrap(&closure_y, &null_by_rep);
        let mut cyf = closure_yf.clone();
        let med_cf = median(&mut cyf);
        let med_nf = median(&mut null_all_f.clone());
        let r_cell_f = if med_nf > 0.0 { med_cf / med_nf } else { f64::NAN };
        let (lo_f, hi_f, _) = bootstrap(&closure_yf, &null_by_rep_f);
        cell_json.push(J::obj(vec![
            ("fixture_id", J::s(fx.id)),
            ("a", J::U(fx.a_seed as u64)),
            ("closure_s", J::A(cl.iter().map(|n| J::U(n.s as u64)).collect())),
            ("closure_zero_sum_total", J::U(closure_zero_sum)),
            ("closure_alias_total", J::U(cl.iter().map(|n| n.alias).sum())),
            ("closure_informative_total", J::U(cl.iter().map(|n| n.informative).sum())),
            ("null_zero_sum_total_90", J::U(null_zero_sum)),
            ("null_alias_total_90", J::U(null_alias)),
            ("null_informative_total_90", J::U(null_nonzero_informative)),
            ("null_Y_zero_count_of_90", J::U(null_zero as u64)),
            ("R_cell_literal", J::F(r_cell)),
            ("R_cell_literal_ci95_percentile", J::A(vec![J::F(lo), J::F(hi)])),
            ("R_cell_literal_bootstrap_undefined", J::U(undef as u64)),
            ("R_cell_field_only", J::F(r_cell_f)),
            ("R_cell_field_only_ci95_percentile", J::A(vec![J::F(lo_f), J::F(hi_f)])),
        ]));
        println!(
            "cell {} R_literal={} CI=[{},{}] R_field={} CI=[{},{}] null_Y_zero={}/90",
            fx.id, fmt(r_cell), fmt(lo), fmt(hi), fmt(r_cell_f), fmt(lo_f), fmt(hi_f), null_zero
        );
    }
    let all_arms_fail: u64 = nums.iter().map(|n| n.failures).sum();
    let summary = J::obj(vec![
        ("schema", J::s("amadori-l3-summary/v1")),
        ("experiment_id", J::s(EXP_ID)),
        ("controls_pass", J::B(ctl_pass)),
        ("arm_failure_counter_total", J::U(all_arms_fail)),
        ("cells", J::A(cell_json)),
    ]);
    fs::write(results_dir().join("summary.json"), summary.to_text() + "\n").map_err(|e| e.to_string())?;
    fs::write(results_dir().join("summary_table.md"), &summary_rows).map_err(|e| e.to_string())?;
    println!("arm failure counter total: {}", all_arms_fail);
    println!("summary written to {}", results_dir().join("summary.json").display());
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("");
    let stamp = args.get(2).cloned().unwrap_or_else(|| "unspecified".into());
    let res = match cmd {
        "manifest" => write_manifest(&stamp),
        "run" => run_all(&stamp),
        _ => Err("usage: amadori-l3 manifest|run <utc-stamp>".into()),
    };
    if let Err(e) = res {
        eprintln!("ERROR: {}", e);
        std::process::exit(1);
    }
}
