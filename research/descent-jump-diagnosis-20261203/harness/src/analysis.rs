//! Analysis for study `bdj-20261203/v1`: census summary (part A) and the
//! cold-solve comparison against matched rho (part B).  Everything here reads
//! JSONL records and writes JSON / Markdown / SVG; no Python.
use crate::seeds::Sm64;
use serde_json::{json, Value};
use std::collections::BTreeMap;

fn read_jsonl(p: &str) -> Vec<Value> {
    std::fs::read_to_string(p).unwrap_or_default().lines().filter(|l| !l.trim().is_empty()).map(|l| serde_json::from_str(l).unwrap()).collect()
}
fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}
fn mean(xs: &[f64]) -> f64 {
    xs.iter().sum::<f64>() / xs.len().max(1) as f64
}
fn gmean(xs: &[f64]) -> f64 {
    (xs.iter().map(|x| x.ln()).sum::<f64>() / xs.len().max(1) as f64).exp()
}
fn key(v: &Value) -> (u64, u64, u64) {
    let c = &v["case"];
    (c["n"].as_u64().unwrap(), c["ci"].as_u64().unwrap(), c["ti"].as_u64().unwrap())
}

const GRAPH_KEYS: [&str; 21] = [
    "rows", "full", "one_lp", "two_lp", "discarded_3lp", "cycle_edges_uf", "builds", "yields_full", "yields_cycle", "groundings", "tree_edges", "comps_bfs", "max_depth",
    "mean_depth_used", "reduce_steps", "max_reduce_steps", "yield_weight_mean", "yield_weight_max", "cycle_len_mean", "cycle_len_max", "empty_dropped",
];
const LP_KEYS: [&str; 18] = [
    "rows", "full", "one_lp", "two_lp", "discarded_3lp", "yields_cycle", "yields_join", "groundings", "tree_edges", "vertices_touched", "reduce_steps", "max_reduce_steps",
    "reroot_steps", "yield_weight_mean", "yield_weight_max", "components", "grounded_components", "components_with_sv",
];

/// Part A summary: positive controls, per-rung means per lane, simulation reference.
pub fn census_summary(d2s: &str, d2s23: &str, d2: &str, ref_d2s: &str, ref_d2: &str, pred: &str, pred23: &str, out_json: &str, out_md: &str) {
    let refs = read_jsonl(ref_d2s);
    let mut controls = vec![];
    let mut md = String::new();
    let mut summary = serde_json::Map::new();
    for (fam, file, pf) in [("D2S", d2s, pred), ("D2S23", d2s23, pred23)] {
        let recs = read_jsonl(file);
        let preds = read_jsonl(pf);
        // positive control: lane first == #5301 record
        let (mut ok, mut tot) = (0, 0);
        for r in &recs {
            let k = key(r);
            let rf = refs.iter().find(|x| x["arm"] == fam && key(x) == k).expect("reference record");
            let l = r["lanes"].as_array().unwrap().iter().find(|l| l["base"] == "first").unwrap();
            let mut same = l["targets"] == rf["targets"] && l["relations"] == rf["relations"] && r["fs"] == rf["fs"] && r["fb"] == rf["fb"];
            for g in GRAPH_KEYS {
                if l["graph"][g] != rf["graph"][g] {
                    same = false;
                }
            }
            tot += 1;
            if same {
                ok += 1;
            }
        }
        controls.push(json!({"family": fam, "first_lane_equals_record": ok, "cases": tot}));
        md += &format!("\n### {fam}: lane `first` equals the #5301 record (targets, relations, fs, F and all {} graph keys): {ok}/{tot}\n\n", GRAPH_KEYS.len());
        md += "| n | lane | cases | targets/q′ | full | 1LP | 2LP | 3LP disc. | full obs/exp | 1LP obs/exp | row weight | cycle mean / max | BFS depth | giant frac. | mean 2LP deg. | re-root weight |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n";
        let mut ns: Vec<u64> = recs.iter().map(|r| key(r).0).collect();
        ns.sort();
        ns.dedup();
        let mut fam_sum = serde_json::Map::new();
        for n in ns {
            let rs: Vec<&Value> = recs.iter().filter(|r| key(r).0 == n).collect();
            let qp = (1u64 << (n / 3)) as f64;
            let mut lanes_sum = serde_json::Map::new();
            for base in ["first", "hash", "rsub", "hisub"] {
                let ls: Vec<&Value> = rs.iter().filter_map(|r| r["lanes"].as_array().unwrap().iter().find(|l| l["base"] == base)).collect();
                if ls.is_empty() {
                    continue;
                }
                let m = |path: &[&str]| -> f64 {
                    mean(&ls.iter().map(|l| {
                        let mut v = *l;
                        for p in path {
                            v = &v[*p];
                        }
                        f(v)
                    }).collect::<Vec<_>>())
                };
                let lpw = m(&["lp_reroot", "yield_weight_mean"]);
                let row = json!({
                    "cases": ls.len(), "targets_over_qp": m(&["targets"]) / qp, "full": m(&["graph", "full"]), "one_lp": m(&["graph", "one_lp"]),
                    "two_lp": m(&["graph", "two_lp"]), "discarded_3lp": m(&["graph", "discarded_3lp"]),
                    "full3_obs_over_exp": m(&["membership", "full3_obs_over_exp_emp"]), "one_lp3_obs_over_exp": m(&["membership", "one_lp3_obs_over_exp_emp"]),
                    "rho_emp": m(&["membership", "rho_emp"]), "rho_fs": m(&["membership", "rho_fs"]),
                    "yield_weight_mean": m(&["graph", "yield_weight_mean"]), "cycle_len_mean": m(&["graph", "cycle_len_mean"]),
                    "cycle_len_max": m(&["graph", "cycle_len_max"]), "max_depth": m(&["graph", "max_depth"]),
                    "giant_fraction": m(&["perc", "giant_fraction_of_touched"]), "mean_degree_2lp": m(&["perc", "mean_degree_2lp"]),
                    "sv_comp_vertices": m(&["perc", "sv_comp_vertices"]), "components": m(&["perc", "components"]),
                    "reroot_weight": if lpw.is_nan() { Value::Null } else { json!(lpw) },
                    "per_case_weight": ls.iter().map(|l| f(&l["graph"]["yield_weight_mean"])).collect::<Vec<_>>(),
                    "per_case_full_obs_over_exp": ls.iter().map(|l| f(&l["membership"]["full3_obs_over_exp_emp"])).collect::<Vec<_>>(),
                });
                md += &format!(
                    "| {n} | {base} | {} | {:.2} | {:.0} | {:.0} | {:.0} | {:.0} | {:.3} | {:.3} | {:.2} | {:.2} / {:.1} | {:.1} | {:.3} | {:.3} | {} |\n",
                    ls.len(), f(&row["targets_over_qp"]), f(&row["full"]), f(&row["one_lp"]), f(&row["two_lp"]), f(&row["discarded_3lp"]),
                    f(&row["full3_obs_over_exp"]), f(&row["one_lp3_obs_over_exp"]), f(&row["yield_weight_mean"]), f(&row["cycle_len_mean"]),
                    f(&row["cycle_len_max"]), f(&row["max_depth"]), f(&row["giant_fraction"]), f(&row["mean_degree_2lp"]),
                    if lpw.is_nan() { "—".to_string() } else { format!("{lpw:.2}") }
                );
                lanes_sum.insert(base.to_string(), row);
            }
            if let Some(p) = preds.iter().find(|p| p["n"].as_u64() == Some(n)) {
                md += &format!(
                    "| {n} | uniform sim. | 1 | {:.2} | {:.0} | {:.0} | {:.0} | — | — | — | {:.2} | {:.2} / {} | {} | — | — | — |\n",
                    f(&p["targets_over_qp"]), f(&p["full"]), f(&p["one_lp"]), f(&p["two_lp"]), f(&p["yield_weight_mean"]), f(&p["cycle_len_mean"]), p["cycle_len_max"], p["max_depth"]
                );
                lanes_sum.insert("uniform_sim".into(), p.clone());
            }
            let occ: Vec<f64> = rs.iter().map(|r| f(&r["occupancy"]["poisson_var_ratio"])).collect();
            lanes_sum.insert("occupancy_var_over_mean".into(), json!(occ));
            fam_sum.insert(n.to_string(), Value::Object(lanes_sum));
        }
        summary.insert(fam.into(), Value::Object(fam_sum));
    }
    // D2 census: re-root vs BFS on identical relations
    let d2r = read_jsonl(d2);
    let d2ref = read_jsonl(ref_d2);
    let (mut ok, mut tot) = (0, 0);
    md += "\n### D2 (#5291) relations: re-rooting forest (`LpGraph`, as run) vs BFS forest on identical relations\n\n| n | ci | ti | base | fs | relations | re-root weight | re-root max reduce | BFS weight | BFS cycle mean / max | BFS depth | yields re-root / BFS |\n|---|---|---|---|---|---|---|---|---|---|---|---|\n";
    let mut d2rows = vec![];
    let mut sorted = d2r.clone();
    sorted.sort_by_key(|r| key(r));
    for r in &sorted {
        let k = key(r);
        let rf = d2ref.iter().find(|x| x["arm"] == "D2" && key(x) == k).expect("D2 record");
        for l in r["lanes"].as_array().unwrap() {
            let lp = &l["lp_reroot"];
            if l["base"] == "first" {
                let mut same = r["relations"] == rf["relations"] && r["fs"] == rf["fs"];
                for g in LP_KEYS {
                    if lp[g] != rf["graph"][g] {
                        same = false;
                    }
                }
                tot += 1;
                if same {
                    ok += 1;
                }
            }
            let b = &l["bfs"];
            let ylp = lp["full"].as_u64().unwrap() + lp["yields_cycle"].as_u64().unwrap() + lp["yields_join"].as_u64().unwrap();
            md += &format!(
                "| {} | {} | {} | {} | {} | {} | {:.2} | {} | {:.2} | {:.2} / {} | {} | {} / {} |\n",
                k.0, k.1, k.2, l["base"].as_str().unwrap(), r["fs"], r["relations"], f(&lp["yield_weight_mean"]), lp["max_reduce_steps"],
                f(&b["yield_weight_mean"]), f(&b["cycle_len_mean"]), b["cycle_len_max"], b["max_depth"], ylp, l["bfs_yields"]
            );
            d2rows.push(json!({"n": k.0, "ci": k.1, "ti": k.2, "base": l["base"], "fs": r["fs"], "relations": r["relations"],
                "reroot_weight": lp["yield_weight_mean"], "reroot_max_reduce": lp["max_reduce_steps"], "bfs_weight": b["yield_weight_mean"],
                "bfs_cycle_len_mean": b["cycle_len_mean"], "bfs_cycle_len_max": b["cycle_len_max"], "bfs_depth": b["max_depth"], "yields_reroot": ylp, "yields_bfs": l["bfs_yields"]}));
        }
    }
    md += &format!("\nPositive control: `LpGraph` (lane `first`) equals the #5291 record (relations, fs and {} graph keys): {ok}/{tot}\n", LP_KEYS.len());
    controls.push(json!({"family": "D2", "reroot_first_equals_record": ok, "cases": tot}));
    summary.insert("D2".into(), json!(d2rows));
    summary.insert("controls".into(), json!(controls));
    summary.insert("schema".into(), json!("bdj-census-summary/v1"));
    std::fs::write(out_json, serde_json::to_string_pretty(&Value::Object(summary)).unwrap()).unwrap();
    std::fs::write(out_md, md.clone()).unwrap();
    println!("{md}");
}

// ───────────────────────── part B: cold solves against rho ─────────────────────────

const BAND: [&str; 5] = ["meq_s1_u1", "meq_s1_u01", "meq_s1_u0", "meq_s025_u1", "meq_s025_u0"];

/// Hierarchical bootstrap of the per-rung geometric mean of arm/rho: curves,
/// then targets within a curve, then rho seeds within a case.  `B` draws from
/// `Sm64` keyed `boot|bdj|<label>`.
fn boot(label: &str, cases: &[((u64, u64), f64, Vec<f64>)], b: usize) -> (f64, f64, f64) {
    let point = gmean(&cases.iter().map(|(_, x, r)| x / mean(r)).collect::<Vec<_>>());
    let mut curves: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    for (i, ((ci, _), _, _)) in cases.iter().enumerate() {
        curves.entry(*ci).or_default().push(i);
    }
    let cv: Vec<Vec<usize>> = curves.into_values().collect();
    let mut rng = Sm64::keyed(&["boot", "bdj", label]);
    let mut est = Vec::with_capacity(b);
    for _ in 0..b {
        let mut logs = vec![];
        for _ in 0..cv.len() {
            let c = &cv[rng.below(cv.len() as u64) as usize];
            for _ in 0..c.len() {
                let (_, x, r) = &cases[c[rng.below(c.len() as u64) as usize]];
                let rs: Vec<f64> = (0..r.len()).map(|_| r[rng.below(r.len() as u64) as usize]).collect();
                logs.push((x / mean(&rs)).ln());
            }
        }
        est.push((logs.iter().sum::<f64>() / logs.len() as f64).exp());
    }
    est.sort_by(|a, b| a.partial_cmp(b).unwrap());
    (point, est[(0.025 * b as f64) as usize], est[(0.975 * b as f64) as usize])
}

/// Paired bootstrap (curves, then targets) of the gmean of arm_a / arm_b per case.
fn boot_paired(label: &str, cases: &[((u64, u64), f64)], b: usize) -> (f64, f64, f64) {
    let point = gmean(&cases.iter().map(|(_, x)| *x).collect::<Vec<_>>());
    let mut curves: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    for (i, ((ci, _), _)) in cases.iter().enumerate() {
        curves.entry(*ci).or_default().push(i);
    }
    let cv: Vec<Vec<usize>> = curves.into_values().collect();
    let mut rng = Sm64::keyed(&["boot", "bdj", label]);
    let mut est = Vec::with_capacity(b);
    for _ in 0..b {
        let mut logs = vec![];
        for _ in 0..cv.len() {
            let c = &cv[rng.below(cv.len() as u64) as usize];
            for _ in 0..c.len() {
                logs.push(cases[c[rng.below(c.len() as u64) as usize]].1.ln());
            }
        }
        est.push((logs.iter().sum::<f64>() / logs.len() as f64).exp());
    }
    est.sort_by(|a, b| a.partial_cmp(b).unwrap());
    (point, est[(0.025 * b as f64) as usize], est[(0.975 * b as f64) as usize])
}

pub fn analyze(protocol: &str, solve: &str, d2s_ref: &str, rho: &str, summary: &str, fig: &str) {
    let p: Value = serde_json::from_str(&std::fs::read_to_string(protocol).unwrap()).unwrap();
    let bn = p["bootstrap_draws"].as_u64().unwrap_or(10000) as usize;
    let sol = read_jsonl(solve);
    let refs = read_jsonl(d2s_ref);
    let rhos = read_jsonl(rho);
    let ref5301: Value = serde_json::from_str(&std::fs::read_to_string(p["d2s_summary"].as_str().unwrap()).unwrap()).unwrap();
    let mut out = serde_json::Map::new();
    // checks
    let n_ok = sol.iter().filter(|v| v["correct"] == true && v["verified"] == true).count();
    let rows: u64 = sol.iter().map(|v| v["row_checks"].as_u64().unwrap()).sum();
    let bad: u64 = sol.iter().map(|v| v["row_check_failures"].as_u64().unwrap()).sum();
    let lpb: u64 = sol.iter().map(|v| v["lp_shadow_mismatches"].as_u64().unwrap()).sum();
    let lpc: u64 = sol.iter().map(|v| v["lp_shadow_compares"].as_u64().unwrap()).sum();
    out.insert("checks".into(), json!({"solves": sol.len(), "correct_and_verified": n_ok, "la_row_checks": rows, "la_row_failures": bad,
        "lp_shadow_compares": lpc, "lp_shadow_mismatches": lpb, "capped": sol.iter().filter(|v| v["capped"] == true).count()}));
    let mut rungs = vec![];
    let mut arms: Vec<String> = sol.iter().map(|v| v["arm"].as_str().unwrap().to_string()).collect();
    arms.sort();
    arms.dedup();
    let mut ns: Vec<u64> = sol.iter().map(|v| key(v).0).collect();
    ns.sort();
    ns.dedup();
    let mut md = String::from("| n | arm | cases | arm/rho (s=1,u=1) | arm/D2S (#5301) | rows weight | cycle mean / max | BFS depth | LA/fs² | LA calls | rel/rho | wall s |\n|---|---|---|---|---|---|---|---|---|---|---|---|\n");
    for &n in &ns {
        for arm in &arms {
            let recs: Vec<&Value> = sol.iter().filter(|v| key(v).0 == n && v["arm"].as_str() == Some(arm)).collect();
            if recs.is_empty() {
                continue;
            }
            let mut band = serde_json::Map::new();
            for bk in BAND {
                let mut cs = vec![];
                let mut pr = vec![];
                for v in &recs {
                    let (_, ci, ti) = key(v);
                    let rr: Vec<f64> = rhos.iter().filter(|r| key(r) == (n, ci, ti) && r["correct"] == true).map(|r| f(&r["cost"][bk])).collect();
                    assert_eq!(rr.len(), 16, "16 rho seeds per case");
                    cs.push(((ci, ti), f(&v["cost"][bk]), rr));
                    let rf = refs.iter().find(|x| x["arm"] == "D2S" && key(x) == (n, ci, ti)).expect("D2S record");
                    pr.push(((ci, ti), f(&v["cost"][bk]) / f(&rf["cost"][bk])));
                }
                let (pt, lo, hi) = boot(&format!("{arm}|{n}|rho|{bk}"), &cs, if bk == "meq_s1_u1" { bn } else { 2000 });
                let (pp, plo, phi) = boot_paired(&format!("{arm}|{n}|d2s|{bk}"), &pr, if bk == "meq_s1_u1" { bn } else { 2000 });
                band.insert(bk.into(), json!({"over_rho": pt, "over_rho_ci": [lo, hi], "over_d2s": pp, "over_d2s_ci": [plo, phi], "cases": cs.len()}));
            }
            let mm = |path: &[&str]| -> f64 {
                mean(&recs.iter().map(|v| {
                    let mut x = *v;
                    for p in path {
                        x = &x[*p];
                    }
                    f(x)
                }).collect::<Vec<_>>())
            };
            let la_over_fs2 = mean(&recs.iter().map(|v| {
                let la = &v["phases"]["la"];
                let fs = f(&v["fs"]);
                (f(&la["z"]) + f(&la["za"])) / (fs * fs)
            }).collect::<Vec<_>>());
            let rel_over_rho = mean(&recs.iter().map(|v| {
                let (_, ci, ti) = key(v);
                let rr: Vec<f64> = rhos.iter().filter(|r| key(r) == (n, ci, ti)).map(|r| f(&r["cost"]["meq_s1_u1"])).collect();
                let ph = &v["phases"];
                let rel: f64 = ["fb", "setup", "targets", "descent", "rootfind", "lift", "resolve"].iter().map(|k| {
                    let o = &ph[*k];
                    // Meq(s=1,u=1) of a phase = m + s + i·inv + (l+h+z+za); the inversion weight is taken from the record's own total
                    f(&o["m"]) + f(&o["s"]) + f(&o["l"]) + f(&o["h"]) + f(&o["z"]) + f(&o["za"]) + f(&o["i"]) * inv_weight(v)
                }).sum();
                rel / mean(&rr)
            }).collect::<Vec<_>>());
            let b1 = &band["meq_s1_u1"];
            md += &format!(
                "| {n} | {arm} | {} | **{:.1}** [{:.1}, {:.1}] | {:.3} [{:.3}, {:.3}] | {:.2} | {:.2} / {:.0} | {:.1} | {:.1} | {:.2} | {:.1} | {:.0} |\n",
                recs.len(), f(&b1["over_rho"]), f(&b1["over_rho_ci"][0]), f(&b1["over_rho_ci"][1]), f(&b1["over_d2s"]), f(&b1["over_d2s_ci"][0]), f(&b1["over_d2s_ci"][1]),
                mm(&["graph", "yield_weight_mean"]), mm(&["graph", "cycle_len_mean"]), mm(&["graph", "cycle_len_max"]), mm(&["graph", "max_depth"]),
                la_over_fs2, mm(&["stop_rule", "la_calls"]), rel_over_rho, mm(&["wall_ns"]) / 1e9
            );
            rungs.push(json!({"n": n, "arm": arm, "cases": recs.len(), "band": band, "la_over_fs2": la_over_fs2, "relation_phase_over_rho": rel_over_rho,
                "yield_weight_mean": mm(&["graph", "yield_weight_mean"]), "cycle_len_mean": mm(&["graph", "cycle_len_mean"]), "cycle_len_max": mm(&["graph", "cycle_len_max"]),
                "max_depth": mm(&["graph", "max_depth"]), "la_calls": mm(&["stop_rule", "la_calls"]), "wall_s": mm(&["wall_ns"]) / 1e9,
                "targets": mm(&["targets"]), "full": mm(&["graph", "full"]), "one_lp": mm(&["graph", "one_lp"]), "two_lp": mm(&["graph", "two_lp"])}));
        }
    }
    out.insert("rungs".into(), json!(rungs));
    out.insert("table_md".into(), json!(md));
    out.insert("schema".into(), json!("bdj-solve-summary/v1"));
    std::fs::write(summary, serde_json::to_string_pretty(&Value::Object(out.clone())).unwrap()).unwrap();
    println!("{md}");
    println!("{}", serde_json::to_string_pretty(&out["checks"]).unwrap());
    figure(&ref5301, &rungs, p["census_summary"].as_str().map(|s| serde_json::from_str::<Value>(&std::fs::read_to_string(s).unwrap()).unwrap()), fig);
}

/// The inversion weight `im + s·is` of a record, recovered from its total:
/// Meq(1,1) = m + s + i·w + (l + h + z + za).
fn inv_weight(v: &Value) -> f64 {
    let t = &v["total"];
    let i = f(&t["i"]);
    if i == 0.0 {
        return 0.0;
    }
    (f(&v["cost"]["meq_s1_u1"]) - f(&t["m"]) - f(&t["s"]) - f(&t["l"]) - f(&t["h"]) - f(&t["z"]) - f(&t["za"])) / i
}

/// Two panels: (left) census row weight per rung and lane against the uniform
/// simulation; (right) D2S/rho from #5301 and the new arm/rho, log scale.
fn figure(ref5301: &Value, rungs: &[Value], census: Option<Value>, out: &str) {
    let (w, h) = (900.0, 420.0);
    let mut s = format!("<svg xmlns='http://www.w3.org/2000/svg' width='{w}' height='{h}' viewBox='0 0 {w} {h}' font-family='DejaVu Sans, sans-serif' font-size='12'>\n<rect width='100%' height='100%' fill='white'/>\n");
    // panel geometry
    let panel = |x0: f64| (x0 + 55.0, 40.0, 340.0, 320.0); // left, top, width, height
    let xs = |n: f64, (l, _t, pw, _ph): (f64, f64, f64, f64)| l + (n - 44.0) / 17.0 * pw;
    // left: row weight, linear 0..26
    let pl = panel(0.0);
    let yl = |v: f64| pl.1 + pl.3 - v / 26.0 * pl.3;
    s += &format!("<text x='{}' y='22' font-size='13' font-weight='bold'>Census: mean combined-row weight at the LA call</text>\n", pl.0 - 40.0);
    axes(&mut s, pl, &[45.0, 48.0, 51.0, 54.0, 57.0, 60.0], &[0.0, 5.0, 10.0, 15.0, 20.0, 25.0], |n| xs(n, pl), yl, "n", "row weight");
    let colors = [("first", "#c0392b"), ("hash", "#2471a3"), ("rsub", "#7d3c98"), ("hisub", "#d68910"), ("uniform_sim", "#555555")];
    if let Some(c) = census.as_ref() {
        for (k, (lane, col)) in colors.iter().enumerate() {
            let mut pts = vec![];
            for (ns, r) in c["D2S"].as_object().unwrap() {
                let n: f64 = ns.parse().unwrap();
                let v = &r[*lane]["yield_weight_mean"];
                if v.is_number() {
                    pts.push((n, f(v)));
                }
            }
            // #5301 records for n < 54 (lane first == record), simulation from #5301's predict.jsonl
            pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            poly(&mut s, &pts.iter().map(|&(n, v)| (xs(n, pl), yl(v))).collect::<Vec<_>>(), col, *lane == "uniform_sim");
            s += &format!("<rect x='{}' y='{}' width='10' height='10' fill='{col}'/><text x='{}' y='{}'>{}</text>\n", pl.0 + 10.0, pl.1 + 8.0 + 16.0 * k as f64, pl.0 + 25.0, pl.1 + 17.0 + 16.0 * k as f64,
                if *lane == "uniform_sim" { "uniform simulation (#5301)".to_string() } else { format!("small base: {lane}") });
        }
    }
    // right: ratio to rho, log2 scale 8..128
    let pr = panel(450.0);
    let yr = |v: f64| pr.1 + pr.3 - (v.log2() - 3.0) / 4.0 * pr.3;
    s += &format!("<text x='{}' y='22' font-size='13' font-weight='bold'>Cold single-target solve / matched rho (s=1, u=1)</text>\n", pr.0 - 40.0);
    axes(&mut s, pr, &[45.0, 48.0, 51.0, 54.0, 57.0, 60.0], &[8.0, 16.0, 32.0, 64.0, 128.0], |n| xs(n, pr), yr, "n", "cost / rho");
    let mut d2s = vec![];
    for r in ref5301["rungs"].as_array().unwrap() {
        let n = f(&r["n"]);
        if n < 45.0 {
            continue;
        }
        let x = &r["ratios"]["D2S/rho"]["meq_s1_u1"];
        if x.is_object() {
            d2s.push((n, f(&x["ratio"]), f(&x["lo"]), f(&x["hi"])));
        }
    }
    poly(&mut s, &d2s.iter().map(|&(n, v, _, _)| (xs(n, pr), yr(v))).collect::<Vec<_>>(), "#c0392b", false);
    for &(n, v, lo, hi) in &d2s {
        s += &format!("<line x1='{x}' x2='{x}' y1='{}' y2='{}' stroke='#c0392b'/><circle cx='{x}' cy='{}' r='3' fill='#c0392b'/>\n", yr(lo), yr(hi), yr(v), x = xs(n, pr));
    }
    let mut new = vec![];
    for r in rungs {
        let b = &r["band"]["meq_s1_u1"];
        new.push((f(&r["n"]), f(&b["over_rho"]), f(&b["over_rho_ci"][0]), f(&b["over_rho_ci"][1]), r["arm"].as_str().unwrap().to_string()));
    }
    new.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    poly(&mut s, &new.iter().map(|(n, v, _, _, _)| (xs(*n + 0.3, pr), yr(*v))).collect::<Vec<_>>(), "#2471a3", false);
    for (n, v, lo, hi, _) in &new {
        s += &format!("<line x1='{x}' x2='{x}' y1='{}' y2='{}' stroke='#2471a3'/><circle cx='{x}' cy='{}' r='3' fill='#2471a3'/>\n", yr(*lo), yr(*hi), yr(*v), x = xs(*n + 0.3, pr));
    }
    s += &format!("<rect x='{}' y='{}' width='10' height='10' fill='#c0392b'/><text x='{}' y='{}'>D2S, first-fs base (#5301)</text>\n", pr.0 + 10.0, pr.1 + 8.0, pr.0 + 25.0, pr.1 + 17.0);
    s += &format!("<rect x='{}' y='{}' width='10' height='10' fill='#2471a3'/><text x='{}' y='{}'>D2S, keyed-hash base (this study)</text>\n", pr.0 + 10.0, pr.1 + 24.0, pr.0 + 25.0, pr.1 + 33.0);
    s += "<text x='10' y='412' font-size='10' fill='#555'>[pcc:unverified] L0, one shared 4-vCPU host; 95% hierarchical bootstrap bars; study bdj-20261203/v1.</text>\n</svg>\n";
    std::fs::write(out, s).unwrap();
}

fn axes(s: &mut String, (l, t, pw, ph): (f64, f64, f64, f64), xt: &[f64], yt: &[f64], x: impl Fn(f64) -> f64, y: impl Fn(f64) -> f64, xl: &str, yl: &str) {
    *s += &format!("<rect x='{l}' y='{t}' width='{pw}' height='{ph}' fill='none' stroke='#333'/>\n");
    for &v in xt {
        *s += &format!("<line x1='{0}' x2='{0}' y1='{1}' y2='{2}' stroke='#ddd'/><text x='{0}' y='{3}' text-anchor='middle'>{v}</text>\n", x(v), t, t + ph, t + ph + 15.0);
    }
    for &v in yt {
        *s += &format!("<line x1='{l}' x2='{0}' y1='{1}' y2='{1}' stroke='#ddd'/><text x='{2}' y='{3}' text-anchor='end'>{v}</text>\n", l + pw, y(v), l - 4.0, y(v) + 4.0);
    }
    *s += &format!("<text x='{}' y='{}' text-anchor='middle'>{xl}</text>\n", l + pw / 2.0, t + ph + 32.0);
    *s += &format!("<text x='{}' y='{}' text-anchor='middle' transform='rotate(-90 {} {})'>{yl}</text>\n", l - 38.0, t + ph / 2.0, l - 38.0, t + ph / 2.0);
}

fn poly(s: &mut String, pts: &[(f64, f64)], col: &str, dashed: bool) {
    let d: Vec<String> = pts.iter().map(|(x, y)| format!("{x:.1},{y:.1}")).collect();
    *s += &format!("<polyline points='{}' fill='none' stroke='{col}' stroke-width='2'{}/>\n", d.join(" "), if dashed { " stroke-dasharray='5,4'" } else { "" });
    for (x, y) in pts {
        *s += &format!("<circle cx='{x:.1}' cy='{y:.1}' r='2.5' fill='{col}'/>\n");
    }
}
