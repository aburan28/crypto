//! Experiment engine: executes the frozen protocol from a parsed manifest and returns deterministic JSON.
use crate::analysis::{markowitz_sge, peel_2core, spectral_profile};
use crate::ec::{find_curve, generator, Curve, Pt};
use crate::json::J;
use crate::rho;
use crate::rows::{build_fb, er_null, harvest, planted, rows_sha256, Row, CONTROLS};
use crate::sha256::{child_seed, hex, sha256};
use crate::stats::{mean_sd, perm_p, std_diff, welch};

pub const STATS: [&str; 9] =
    ["core_rows", "core_cols", "rank", "sge_muls", "peak_nnz", "sigma1", "sigma2", "deg_disp", "fiedler_gap"];
pub const CURVE_ARMS: [&str; 3] = ["iid", "ap_chain", "doubling"];
/// Order of arms in every cell.
pub const ARMS: [&str; 10] = [
    "iid", "ap_chain", "doubling", "low_x", "ER_null", "iid_AA", "planted_block", "planted_star", "planted_pendant", "low_x_rep1",
];

#[derive(Clone)]
pub struct CellSpec {
    pub p: u64,
    pub m: usize,
    pub n_cols: usize,
    pub rows: usize,
    pub b: u64,
    pub r: u64,
    pub gen: (u64, u64),
}

pub struct Manifest {
    pub root: String,
    pub root_aa: String,
    pub cells: Vec<CellSpec>,
    pub panels: Vec<(String, usize, usize)>, // name, offset, reps
    pub perm_n: usize,
    pub sha: String,
}

pub fn load_manifest(text: &str) -> Result<Manifest, String> {
    let j = crate::json::parse(text)?;
    let e = j.get("experiment-seeds/v1").ok_or("missing experiment-seeds/v1")?;
    let root = e.get("root").and_then(|x| x.as_str()).ok_or("root")?.to_string();
    let root_aa = e.get("root_aa").and_then(|x| x.as_str()).ok_or("root_aa")?.to_string();
    let inst = e.get("instances").and_then(|x| x.as_arr()).ok_or("instances")?;
    let mut cells = vec![];
    for c in e.get("cells").and_then(|x| x.as_arr()).ok_or("cells")? {
        let p = c.get("p").and_then(|x| x.as_u64()).ok_or("p")?;
        let i = inst.iter().find(|i| i.get("p").and_then(|x| x.as_u64()) == Some(p)).ok_or("instance for p")?;
        let g = i.get("generator").and_then(|x| x.as_arr()).ok_or("generator")?;
        cells.push(CellSpec {
            p,
            m: c.get("m").and_then(|x| x.as_u64()).ok_or("m")? as usize,
            n_cols: c.get("n_cols").and_then(|x| x.as_u64()).ok_or("n_cols")? as usize,
            rows: c.get("rows").and_then(|x| x.as_u64()).ok_or("rows")? as usize,
            b: i.get("b").and_then(|x| x.as_u64()).ok_or("b")?,
            r: i.get("r").and_then(|x| x.as_u64()).ok_or("r")?,
            gen: (g[0].as_u64().ok_or("gx")?, g[1].as_u64().ok_or("gy")?),
        });
    }
    let mut panels = vec![];
    if let Some(J::Obj(ps)) = e.get("panels") {
        for (k, v) in ps {
            panels.push((k.clone(), v.get("offset").and_then(|x| x.as_u64()).ok_or("offset")? as usize, v.get("reps").and_then(|x| x.as_u64()).ok_or("reps")? as usize));
        }
    }
    let perm_n = e.get("permutations").and_then(|x| x.as_u64()).unwrap_or(10000) as usize;
    Ok(Manifest { root, root_aa, cells, panels, perm_n, sha: hex(&sha256(text.as_bytes())) })
}

/// Derive and print instances for the cell list (used once, before the freeze).
pub fn derive_instances(ps: &[u64]) -> J {
    let mut v = vec![];
    for &p in ps {
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let (gx, gy) = match generator(&c) {
            Pt::Aff(x, y) => (x, y),
            _ => unreachable!(),
        };
        v.push(J::obj(vec![
            ("p", J::num(p as f64)),
            ("a", J::num(3.0)),
            ("b", J::num(b as f64)),
            ("r", J::num(r as f64)),
            ("generator", J::Arr(vec![J::num(gx as f64), J::num(gy as f64)])),
            ("fixture", J::s("public-synthetic")),
        ]));
    }
    J::Arr(v)
}

pub struct MatStat {
    pub vals: [f64; 9],
    pub conv: [f64; 3],
}

pub fn analyze(rows: &[Row], n_cols: usize, ord: u64) -> MatStat {
    let (cr, cc, _nnz) = peel_2core(rows, n_cols);
    let s = markowitz_sge(rows, n_cols, ord);
    let sp = spectral_profile(rows, n_cols);
    MatStat {
        vals: [cr as f64, cc as f64, s.rank as f64, s.muls as f64, s.peak_nnz as f64, sp.sigma1, sp.sigma2, sp.deg_disp, sp.fiedler_gap],
        conv: [sp.conv_sigma1, sp.conv_sigma2, sp.conv_gap],
    }
}

pub struct ArmData {
    pub name: String,
    pub vals: Vec<Vec<f64>>, // per stat, per rep
}

pub struct CellOut {
    pub spec: CellSpec,
    pub arms: Vec<ArmData>,
}

pub struct Output {
    pub summary: String,
    pub cells_jsonl: String,
    pub cells: Vec<CellOut>,
    pub timings: String,
}

fn arm_idx(cell: &CellOut, name: &str) -> usize {
    cell.arms.iter().position(|a| a.name == name).unwrap()
}

fn cmp_record(a: &ArmData, b: &ArmData, si: usize, perm_n: usize, perm_seed: u64) -> (J, f64, f64, bool) {
    let (va, vb) = (&a.vals[si], &b.vals[si]);
    let (ma, sa) = mean_sd(va);
    let (mb, sb) = mean_sd(vb);
    let (d, deg, pw, pp, t, df);
    if va.len() == 1 {
        // deterministic single-valued arm: one-sample comparison against the null sample
        let (dd, dg) = if sb == 0.0 { std_diff(ma, 0.0, mb, 0.0) } else { ((ma - mb) / sb, false) };
        d = dd;
        deg = dg;
        let ext = vb.iter().filter(|&&x| (x - mb).abs() >= (ma - mb).abs() - 1e-12).count();
        pp = (ext as f64 + 1.0) / (vb.len() as f64 + 1.0);
        pw = f64::NAN;
        t = f64::NAN;
        df = f64::NAN;
    } else {
        let (dd, dg) = std_diff(ma, sa, mb, sb);
        d = dd;
        deg = dg;
        let (tt, dff, p) = welch(va, vb);
        t = tt;
        df = dff;
        pw = p;
        pp = perm_p(va, vb, perm_n, perm_seed);
    }
    let j = J::obj(vec![
        ("a", J::s(&a.name)),
        ("b", J::s(&b.name)),
        ("stat", J::s(STATS[si])),
        ("mean_a", J::Num(ma)),
        ("sd_a", J::Num(sa)),
        ("mean_b", J::Num(mb)),
        ("sd_b", J::Num(sb)),
        ("d", J::Num(d)),
        ("degenerate", J::Bool(deg)),
        ("welch_t", J::Num(t)),
        ("welch_df", J::Num(df)),
        ("p_welch", J::Num(pw)),
        ("p_perm", J::Num(pp)),
    ]);
    (j, d, ma - mb, deg)
}

fn arm_json(a: &ArmData) -> J {
    let stats: Vec<(String, J)> = STATS
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let (m, sd) = mean_sd(&a.vals[i]);
            (s.to_string(), J::obj(vec![("mean", J::Num(m)), ("sd", J::Num(sd)), ("n", J::num(a.vals[i].len() as f64)), ("values", J::Arr(a.vals[i].iter().map(|&x| J::Num(x)).collect()))]))
        })
        .collect();
    J::Obj(vec![("name".to_string(), J::s(&a.name)), ("stats".to_string(), J::Obj(stats))])
}

pub fn execute(man: &Manifest, panel: &str) -> Result<Output, String> {
    let (_, offset, reps) = man.panels.iter().find(|(n, _, _)| n == panel).ok_or("panel not in manifest")?.clone();
    let mut cells_jsonl = String::new();
    let mut cell_json = vec![];
    let mut cells_out: Vec<CellOut> = vec![];
    let mut timings = vec![];
    let mut falsifier_rows = vec![];
    let mut power_rows = vec![];
    let mut rho_json = vec![];
    let mut done_rho: Vec<u64> = vec![];
    let mut aa_abs_d = vec![];
    let mut corr_abs_d = vec![];

    for spec in &man.cells {
        let t0 = std::time::Instant::now();
        let (b, r) = if man.cells.iter().filter(|c| c.p == spec.p).count() > 0 { (spec.b, spec.r) } else { unreachable!() };
        let curve = Curve::new(spec.p, 3, b, r);
        let g = generator(&curve);
        if g != Pt::Aff(spec.gen.0, spec.gen.1) {
            return Err(format!("generator mismatch for p={}", spec.p));
        }
        // verify frozen order by checking [r]G = O and that r is prime
        if curve.mul(r, g) != Pt::Inf || !crate::ec::is_prime(r) {
            return Err(format!("order mismatch for p={}", spec.p));
        }
        let fb = build_fb(&curve, spec.n_cols);
        let mut arms: Vec<ArmData> = ARMS.iter().map(|n| ArmData { name: n.to_string(), vals: vec![vec![]; 9] }).collect();
        let push = |arms: &mut Vec<ArmData>, name: &str, ms: &MatStat| {
            let a = arms.iter_mut().find(|a| a.name == name).unwrap();
            for i in 0..9 {
                a.vals[i].push(ms.vals[i]);
            }
        };
        let jl = |cells_jsonl: &mut String, arm: &str, rep: usize, rows: &[Row], ms: &MatStat, extra: Vec<(&str, J)>| {
            let mut o = vec![
                ("panel", J::s(panel)),
                ("p", J::num(spec.p as f64)),
                ("m", J::num(spec.m as f64)),
                ("n_cols", J::num(spec.n_cols as f64)),
                ("arm", J::s(arm)),
                ("rep", J::num(rep as f64)),
                ("rows_obtained", J::num(rows.len() as f64)),
                ("rows_target", J::num(spec.rows as f64)),
                ("rows_sha256", J::s(&rows_sha256(rows))),
            ];
            for (i, s) in STATS.iter().enumerate() {
                o.push((s, J::Num(ms.vals[i])));
            }
            o.push(("conv_sigma1", J::Num(ms.conv[0])));
            o.push(("conv_sigma2", J::Num(ms.conv[1])));
            o.push(("conv_gap", J::Num(ms.conv[2])));
            o.extend(extra);
            J::obj(o).write(cells_jsonl);
            cells_jsonl.push('\n');
        };
        let mut harvest_cost: Vec<(String, Vec<f64>)> = CURVE_ARMS.iter().map(|a| (a.to_string(), vec![])).collect();
        harvest_cost.push(("low_x".to_string(), vec![]));
        let mut shortfalls = 0usize;
        let mut hash_low: Vec<String> = vec![];
        for k in 0..reps {
            let rep = offset + k;
            let tseed = child_seed(&format!("targets|p={}|m={}|rep={}", spec.p, spec.m, rep), &man.root);
            for arm in CURVE_ARMS {
                let h = harvest(&curve, g, &fb, spec.m, arm, spec.rows, tseed);
                if h.rows.len() < spec.rows {
                    shortfalls += 1;
                }
                let ms = analyze(&h.rows, spec.n_cols, r);
                jl(&mut cells_jsonl, arm, rep, &h.rows, &ms, vec![("probes", J::num(h.probes as f64)), ("setup_adds", J::num(h.setup_adds as f64)), ("group_adds", J::num(h.adds as f64)), ("field_muls", J::num(h.muls as f64)), ("field_invs", J::num(h.invs as f64))]);
                harvest_cost.iter_mut().find(|(n, _)| n == arm).unwrap().1.push((h.adds + h.setup_adds) as f64);
                push(&mut arms, arm, &ms);
            }
            // A/A: independent iid panel from the alternate root
            let aseed = child_seed(&format!("targets|p={}|m={}|rep={}", spec.p, spec.m, rep), &man.root_aa);
            let h = harvest(&curve, g, &fb, spec.m, "iid", spec.rows, aseed);
            let ms = analyze(&h.rows, spec.n_cols, r);
            jl(&mut cells_jsonl, "iid_AA", rep, &h.rows, &ms, vec![("probes", J::num(h.probes as f64)), ("group_adds", J::num(h.adds as f64))]);
            push(&mut arms, "iid_AA", &ms);
            // ER null
            let eseed = child_seed(&format!("er_null|p={}|m={}|rep={}", spec.p, spec.m, rep), &man.root);
            let er = er_null(spec.rows, spec.n_cols, spec.m, eseed);
            let ms = analyze(&er, spec.n_cols, r);
            jl(&mut cells_jsonl, "ER_null", rep, &er, &ms, vec![]);
            push(&mut arms, "ER_null", &ms);
            // planted controls
            for kind in CONTROLS {
                let pseed = child_seed(&format!("planted|{}|p={}|m={}|rep={}", kind, spec.p, spec.m, rep), &man.root);
                let pr = planted(kind, spec.rows, spec.n_cols, spec.m, pseed);
                let ms = analyze(&pr, spec.n_cols, r);
                jl(&mut cells_jsonl, kind, rep, &pr, &ms, vec![]);
                push(&mut arms, kind, &ms);
            }
            // low_x is seed-invariant: computed at rep 0 of the panel and replayed once as a determinism check
            if k < 2 {
                let h = harvest(&curve, g, &fb, spec.m, "low_x", spec.rows, tseed);
                if h.rows.len() < spec.rows {
                    shortfalls += 1;
                }
                let ms = analyze(&h.rows, spec.n_cols, r);
                hash_low.push(rows_sha256(&h.rows));
                jl(&mut cells_jsonl, if k == 0 { "low_x" } else { "low_x_rep1" }, rep, &h.rows, &ms, vec![("probes", J::num(h.probes as f64)), ("group_adds", J::num(h.adds as f64)), ("field_muls", J::num(h.muls as f64)), ("field_invs", J::num(h.invs as f64))]);
                if k == 0 {
                    harvest_cost.iter_mut().find(|(n, _)| n == "low_x").unwrap().1.push((h.adds + h.setup_adds) as f64);
                    push(&mut arms, "low_x", &ms);
                } else {
                    push(&mut arms, "low_x_rep1", &ms);
                }
            }
        }
        let low_invariant = hash_low.len() == 2 && hash_low[0] == hash_low[1];
        let cell = CellOut { spec: spec.clone(), arms };

        // comparisons
        let mut comps = vec![];
        let pairs: [(&str, &str); 14] = [
            ("ap_chain", "iid"), ("ap_chain", "ER_null"), ("doubling", "iid"), ("doubling", "ER_null"), ("low_x", "iid"), ("low_x", "ER_null"),
            ("iid_AA", "iid"), ("iid", "ER_null"), ("planted_block", "ER_null"), ("planted_block", "iid"), ("planted_star", "ER_null"),
            ("planted_star", "iid"), ("planted_pendant", "ER_null"), ("planted_pendant", "iid"),
        ];
        let mut dmap: std::collections::BTreeMap<(String, String, usize), (f64, f64, bool)> = Default::default();
        for (a, bn) in pairs {
            for si in 0..9 {
                let seed = child_seed(&format!("perm|p={}|m={}|{}|{}|{}", spec.p, spec.m, a, bn, STATS[si]), &man.root);
                let (j, d, dm, deg) = cmp_record(&cell.arms[arm_idx(&cell, a)], &cell.arms[arm_idx(&cell, bn)], si, man.perm_n, seed);
                comps.push(j);
                dmap.insert((a.to_string(), bn.to_string(), si), (d, dm, deg));
                if a == "iid_AA" {
                    aa_abs_d.push(d.abs());
                }
                if matches!(a, "ap_chain" | "doubling" | "low_x") && !deg {
                    corr_abs_d.push(d.abs());
                }
            }
        }
        // falsifier rows for this cell
        for sched in ["ap_chain", "doubling", "low_x"] {
            for &si in &[0usize, 3] {
                let (d1, m1, g1) = dmap[&(sched.to_string(), "iid".to_string(), si)];
                let (d2, m2, g2) = dmap[&(sched.to_string(), "ER_null".to_string(), si)];
                let hit = d1.abs() >= 3.0 && d2.abs() >= 3.0 && (m1 > 0.0) == (m2 > 0.0);
                falsifier_rows.push(J::obj(vec![
                    ("p", J::num(spec.p as f64)), ("m", J::num(spec.m as f64)), ("schedule", J::s(sched)), ("stat", J::s(STATS[si])),
                    ("d_vs_iid", J::Num(d1)), ("d_vs_ER", J::Num(d2)), ("degenerate", J::Bool(g1 || g2)), ("both_ge_3sd_same_sign", J::Bool(hit)),
                ]));
            }
        }
        // positive-control power rows (predeclared statistic per control)
        for (kind, stats_req) in [("planted_block", vec![8usize]), ("planted_star", vec![5, 7]), ("planted_pendant", vec![0])] {
            for si in stats_req {
                let (d1, _, _) = dmap[&(kind.to_string(), "iid".to_string(), si)];
                let (d2, _, _) = dmap[&(kind.to_string(), "ER_null".to_string(), si)];
                power_rows.push(J::obj(vec![
                    ("p", J::num(spec.p as f64)), ("m", J::num(spec.m as f64)), ("control", J::s(kind)), ("stat", J::s(STATS[si])),
                    ("d_vs_iid", J::Num(d1)), ("d_vs_ER", J::Num(d2)), ("pass_ge_3sd_both", J::Bool(d1.abs() >= 3.0 && d2.abs() >= 3.0)),
                ]));
            }
        }
        // harvest cost
        let cost_j: Vec<J> = harvest_cost
            .iter()
            .map(|(n, v)| {
                let (m, s) = mean_sd(v);
                J::obj(vec![("arm", J::s(n)), ("setup_plus_harvest_group_adds_mean", J::Num(m)), ("sd", J::Num(s)), ("n", J::num(v.len() as f64))])
            })
            .collect();
        // rho reference once per p
        if !done_rho.contains(&spec.p) {
            done_rho.push(spec.p);
            let mut adds = vec![];
            let mut solved = 0;
            let mut muls = vec![];
            let mut invs = vec![];
            let mut restarts = 0u32;
            for k in 0..reps {
                let rep = offset + k;
                let ks = child_seed(&format!("rho|p={}|rep={}", spec.p, rep), &man.root);
                let mut rr = crate::rows::Rng(ks);
                let secret = 1 + rr.below(r - 1);
                let run = rho::run(&curve, g, secret, ks ^ 0xA5A5);
                adds.push(run.adds as f64);
                muls.push(run.muls as f64);
                invs.push(run.invs as f64);
                restarts += run.restarts;
                if run.solved {
                    solved += 1;
                }
            }
            let (ma, sa) = mean_sd(&adds);
            rho_json.push(J::obj(vec![
                ("p", J::num(spec.p as f64)), ("n", J::num(r as f64)), ("reps", J::num(reps as f64)), ("solved", J::num(solved as f64)),
                ("restarts", J::num(restarts as f64)), ("group_adds_mean", J::Num(ma)), ("group_adds_sd", J::Num(sa)),
                ("field_muls_mean", J::Num(mean_sd(&muls).0)), ("field_invs_mean", J::Num(mean_sd(&invs).0)),
                ("sqrt_n", J::Num((r as f64).sqrt())), ("unit", J::s("affine group additions, plain rho, no negation map, Brent cycle detection, DLP solved from scratch per target")),
            ]));
        }
        cell_json.push(J::obj(vec![
            ("p", J::num(spec.p as f64)), ("m", J::num(spec.m as f64)), ("n_cols", J::num(spec.n_cols as f64)), ("rows_target", J::num(spec.rows as f64)),
            ("curve", J::obj(vec![("a", J::num(3.0)), ("b", J::num(b as f64)), ("r", J::num(r as f64)), ("generator", J::Arr(vec![J::num(spec.gen.0 as f64), J::num(spec.gen.1 as f64)]))])),
            ("reps", J::num(reps as f64)),
            ("shortfall_matrices", J::num(shortfalls as f64)),
            ("low_x_seed_invariant", J::Bool(low_invariant)),
            ("harvest_cost", J::Arr(cost_j)),
            ("arms", J::Arr(cell.arms.iter().filter(|a| a.name != "low_x_rep1").map(arm_json).collect())),
            ("comparisons", J::Arr(comps)),
        ]));
        timings.push(J::obj(vec![("p", J::num(spec.p as f64)), ("m", J::num(spec.m as f64)), ("seconds", J::Num(t0.elapsed().as_secs_f64()))]));
        cells_out.push(cell);
    }

    // falsifier: same m, same stat, same schedule, >= 2 distinct sizes with the hit
    let mut lead_flags = vec![];
    for m in [2usize, 3] {
        for sched in ["ap_chain", "doubling", "low_x"] {
            for st in ["core_rows", "sge_muls"] {
                let n = falsifier_rows
                    .iter()
                    .filter(|r| r.get("m").and_then(|x| x.as_u64()) == Some(m as u64) && r.get("schedule").and_then(|x| x.as_str()) == Some(sched) && r.get("stat").and_then(|x| x.as_str()) == Some(st) && r.get("both_ge_3sd_same_sign") == Some(&J::Bool(true)))
                    .count();
                if n >= 2 {
                    lead_flags.push(J::obj(vec![("m", J::num(m as f64)), ("schedule", J::s(sched)), ("stat", J::s(st)), ("sizes_hit", J::num(n as f64))]));
                }
            }
        }
    }
    let power_pass = power_rows.iter().all(|r| r.get("pass_ge_3sd_both") == Some(&J::Bool(true)));
    let frac = |v: &Vec<f64>, t: f64| v.iter().filter(|&&x| x >= t).count();
    let calib = J::obj(vec![
        ("A_A_comparisons", J::num(aa_abs_d.len() as f64)),
        ("A_A_abs_d_ge_1", J::num(frac(&aa_abs_d, 1.0) as f64)),
        ("A_A_abs_d_ge_2", J::num(frac(&aa_abs_d, 2.0) as f64)),
        ("A_A_abs_d_ge_3", J::num(frac(&aa_abs_d, 3.0) as f64)),
        ("correlated_vs_null_comparisons", J::num(corr_abs_d.len() as f64)),
        ("correlated_abs_d_ge_1", J::num(frac(&corr_abs_d, 1.0) as f64)),
        ("correlated_abs_d_ge_2", J::num(frac(&corr_abs_d, 2.0) as f64)),
        ("correlated_abs_d_ge_3", J::num(frac(&corr_abs_d, 3.0) as f64)),
    ]);
    let summary = J::obj(vec![
        ("schema", J::s("correlated-la/results/v1")),
        ("study", J::s("prime_correlated_la_spectral_20261213")),
        ("manifest_sha256", J::s(&man.sha)),
        ("panel", J::s(panel)),
        ("tag", J::s("[pcc:unverified]")),
        ("spectral_numeric_note", J::s("sigma1, sigma2, fiedler_gap use f64 power iteration (spectral statistics only); every other statistic is an exact integer computation")),
        ("cells", J::Arr(cell_json)),
        ("falsifier", J::obj(vec![("rule", J::s("same m, schedule and stat in {core_rows,sge_muls}: |d|>=3 vs BOTH iid and ER_null with equal sign at >=2 sizes")), ("rows", J::Arr(falsifier_rows)), ("lead_flags", J::Arr(lead_flags.clone())), ("falsified", J::Bool(!lead_flags.is_empty()))])),
        ("positive_control_power", J::obj(vec![("rule", J::s("block->fiedler_gap; star->sigma1 and deg_disp; pendant->core_rows; |d|>=3 vs BOTH iid and ER_null")), ("rows", J::Arr(power_rows)), ("all_pass", J::Bool(power_pass))])),
        ("calibration", calib),
        ("rho_reference", J::Arr(rho_json)),
    ]);
    Ok(Output { summary: summary.to_string(), cells_jsonl, cells: cells_out, timings: J::Arr(timings).to_string() })
}
