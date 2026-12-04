//! Acceptance checker for PROTOCOL.md (A1 parity, A2 truth, A3 cold set-up),
//! native so that no result is computed outside Rust. Reads `DIR/cases/*.json`
//! and `DIR/flow.tsv`, writes the summary JSON to stdout. [pcc:unverified]
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::{env, fs, path::Path};

fn u(v: &Value, path: &[&str]) -> u64 {
    let mut c = v;
    for k in path {
        match c.get(*k) {
            Some(n) => c = n,
            None => return 0,
        }
    }
    c.as_u64().unwrap_or(0)
}

fn flag(v: &Value, k: &str) -> bool {
    v.get("stop_flags")
        .and_then(|f| f.get(k))
        .and_then(Value::as_bool)
        == Some(true)
}

fn censored_flags(v: &Value) -> bool {
    u(v, &["solver", "budget_exceeded"]) > 0
        || flag(v, "timed_out")
        || flag(v, "oversize")
        || u(v, &["relation_native", "pkm_undecided_systems"]) > 0
        || u(v, &["relation_native", "pkm_implicit_grid_refusals"]) > 0
}

/// relation | none | censored | grid_assisted | error | setup_only.
/// `amended` (post-data amendment A1', RESULTS.md): `pkm_grid_fp_mults_uncharged`
/// also carries basis-descent extraction work, so it is not read as grid
/// use; a witness after a censored F4 call is `censored_relation`, and only
/// a counted grid refusal marks the grid.
fn class(v: Option<&Value>, amended: bool) -> &'static str {
    let Some(v) = v else { return "error" };
    match v.get("status").and_then(Value::as_str) {
        Some("error") | None => return "error",
        Some("setup_only") => return "setup_only",
        _ => {}
    }
    let has = v.get("witness").is_some_and(|w| !w.is_null());
    if amended {
        return match (has, censored_flags(v)) {
            (true, false) => "relation",
            (true, true) => "censored_relation",
            (false, true) => "censored",
            (false, false) => "none",
        };
    }
    let grid = u(v, &["relation_native", "pkm_grid_fp_mults_uncharged"]) > 0;
    match (has, censored_flags(v) || grid) {
        (true, false) => "relation",
        (true, true) => "grid_assisted",
        (false, true) => "censored",
        (false, false) => "none",
    }
}

fn slope(points: &[(f64, f64)]) -> Option<f64> {
    let n = points.len() as f64;
    if points.len() < 2 {
        return None;
    }
    let (sx, sy) = points
        .iter()
        .fold((0.0, 0.0), |(a, b), (x, y)| (a + x, b + y));
    let (mx, my) = (sx / n, sy / n);
    let (sxy, sxx) = points.iter().fold((0.0, 0.0), |(a, b), (x, y)| {
        (a + (x - mx) * (y - my), b + (x - mx) * (x - mx))
    });
    (sxx > 0.0).then(|| sxy / sxx)
}

fn main() {
    let dir = env::args()
        .nth(1)
        .expect("usage: pdp_implicit_base_check RUN_DIR");
    let amended = env::args().nth(2).as_deref() == Some("--amended");
    let mut cases: BTreeMap<String, Value> = BTreeMap::new();
    let flow = fs::read_to_string(Path::new(&dir).join("flow.tsv")).expect("flow.tsv");
    let mut exits = BTreeMap::new();
    for line in flow.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        exits.insert(f[0].to_string(), f[1].parse::<i64>().unwrap_or(-1));
        let txt = fs::read_to_string(Path::new(&dir).join("cases").join(format!("{}.json", f[0])))
            .unwrap_or_default();
        if let Ok(v) = serde_json::from_str::<Value>(txt.trim()) {
            cases.insert(f[0].to_string(), v);
        }
    }
    let mut pairs: BTreeMap<String, (Option<Value>, Option<Value>)> = BTreeMap::new();
    for id in exits.keys() {
        let (cell, arm) = id.rsplit_once('-').unwrap();
        let e = pairs.entry(cell.to_string()).or_default();
        if arm == "explicit" {
            e.0 = cases.get(id).cloned()
        } else {
            e.1 = cases.get(id).cloned()
        }
    }
    let mut a1_exceptions = Vec::new();
    let mut a2_exceptions = Vec::new();
    let mut table: BTreeMap<String, BTreeMap<String, u64>> = BTreeMap::new();
    let mut setup: Vec<Value> = Vec::new();
    let mut ladder: BTreeMap<(String, u64), Vec<(f64, f64)>> = BTreeMap::new();
    let mut a3_exceptions = Vec::new();
    let mut errors = Vec::new();
    let mut decode: BTreeMap<String, [u64; 6]> = BTreeMap::new();
    for (cell, (e, i)) in &pairs {
        let (ce, ci) = (class(e.as_ref(), amended), class(i.as_ref(), amended));
        if ce == "error" || ci == "error" {
            errors.push(json!({"cell":cell,"explicit":ce,"implicit":ci,
                "explicit_error":e.as_ref().and_then(|v| v.get("error")).cloned(),
                "implicit_error":i.as_ref().and_then(|v| v.get("error")).cloned()}));
        }
        if ce == "setup_only" && ci == "setup_only" {
            let (e, i) = (e.as_ref().unwrap(), i.as_ref().unwrap());
            let p = u(e, &["p"]);
            let t = u(e, &["t"]);
            let ep = u(e, &["setup_native", "pkm_base_check_fp_mults_uncharged"])
                + u(e, &["setup_native", "pkm_v_list_fp_mults_uncharged"]);
            let ip = u(i, &["setup_native", "pkm_implicit_setup_fp_mults"]);
            let lists = u(i, &["base_points"])
                + u(i, &["base_abscissae"])
                + u(i, &["setup_native", "pkm_v_list_entries"])
                + u(i, &["setup_native", "pkm_v_rank_entries"])
                + u(i, &["setup_native", "pkm_implicit_list_entries"]);
            if lists != 0 {
                a3_exceptions.push(json!({"cell":cell,"implicit_list_or_map_entries":lists}));
            }
            ladder
                .entry(("explicit".into(), p))
                .or_default()
                .push((t as f64, (ep.max(1) as f64).log2()));
            ladder
                .entry(("implicit".into(), p))
                .or_default()
                .push((t as f64, (ip.max(1) as f64).log2()));
            setup.push(json!({"p":p,"t":t,
                "explicit":{"setup_fp_mults":ep,"base_points":u(e,&["base_points"]),"base_abscissae":u(e,&["base_abscissae"]),
                    "v_list_entries":u(e,&["setup_native","pkm_v_list_entries"]),"v_rank_entries":u(e,&["setup_native","pkm_v_rank_entries"]),
                    "base_cost":e.get("base_cost"),"base_ns":u(e,&["base_ns"]),"prepare_ns":u(e,&["prepare_ns"]),"peak_rss_kib":u(e,&["peak_rss_kib"])},
                "implicit":{"setup_fp_mults":ip,"root_trials":u(i,&["setup_native","pkm_implicit_root_trials"]),
                    "table_entries":u(i,&["setup_native","pkm_implicit_table_entries"]),"list_or_map_entries":lists,
                    "base_ns":u(i,&["base_ns"]),"prepare_ns":u(i,&["prepare_ns"]),"peak_rss_kib":u(i,&["peak_rss_kib"])}}));
            continue;
        }
        let group = cell.split("-k").next().unwrap().to_string();
        if let Some(i) = i.as_ref() {
            let g = decode.entry(group.clone()).or_insert([0u64; 6]);
            let q = u(i, &["relation_native", "pkm_implicit_rank_queries"]);
            let fm = u(i, &["relation_native", "pkm_implicit_rank_fp_mults"]);
            g[0] += 1;
            g[1] += q;
            g[2] = g[2].max(q);
            g[3] += fm;
            g[4] = g[4].max(fm);
            g[5] += u(i, &["relation_native", "pkm_implicit_sqrt_solves"]);
        }
        *table
            .entry(group)
            .or_default()
            .entry(format!("{ce}->{ci}"))
            .or_default() += 1;
        let ok = match (ce, ci) {
            ("relation", "relation") | ("censored_relation", "censored_relation") => {
                let (e, i) = (e.as_ref().unwrap(), i.as_ref().unwrap());
                let same_pts = e.get("witness_points") == i.get("witness_points");
                let e_lab = e.get("reference_labels").cloned().unwrap_or(Value::Null);
                let i_lab = i.get("reference_labels").cloned().unwrap_or(Value::Null);
                let dec = i.get("witness").cloned().unwrap_or(Value::Null);
                let dec_ok = i_lab.as_array().is_some_and(|a| {
                    a.iter().map(Value::as_u64).collect::<Vec<_>>()
                        == dec
                            .as_array()
                            .map(|d| d.iter().map(Value::as_u64).collect::<Vec<_>>())
                            .unwrap_or_default()
                });
                same_pts
                    && e_lab == i_lab
                    && dec_ok
                    && i.get("witness_ok") == Some(&json!(true))
                    && e.get("witness_ok") == Some(&json!(true))
            }
            ("none", "none") | ("censored", "censored") | ("grid_assisted", "censored") => true,
            ("censored_relation", "censored") => amended,
            _ => false,
        };
        if !ok && ce != "error" && ci != "error" {
            a1_exceptions.push(json!({"cell":cell,"explicit":ce,"implicit":ci}));
        }
        if let Some(i) = i.as_ref() {
            let truth = i.get("truth").and_then(Value::as_bool);
            let bad = match (ci, truth) {
                ("relation" | "censored_relation", Some(false)) | ("none", Some(true)) => true,
                ("relation" | "censored_relation" | "none", None) => true,
                _ => false,
            };
            if bad {
                a2_exceptions.push(json!({"cell":cell,"implicit":ci,"truth":truth}));
            }
        }
    }
    let slopes: Vec<Value> = ladder
        .iter()
        .map(|((arm, p), pts)| json!({"arm":arm,"p":p,"cells":pts.len(),"slope_log2_per_t":slope(pts),
            "t":pts.iter().map(|x| x.0).collect::<Vec<_>>(),"log2_setup_fp_mults":pts.iter().map(|x| x.1).collect::<Vec<_>>()}))
        .collect();
    let refusals: u64 = pairs
        .values()
        .filter_map(|(_, i)| i.as_ref())
        .map(|i| u(i, &["relation_native", "pkm_implicit_grid_refusals"]))
        .sum();
    let out = json!({"schema":"pdp-implicit-base-check/v1","amended_a1":amended,"implicit_grid_refusals_total":refusals,"implicit_decoder_per_group":decode.iter().map(|(k,g)| (k.clone(), json!({"attempts":g[0],"rank_queries_sum":g[1],"rank_queries_max":g[2],"rank_fp_mults_sum":g[3],"rank_fp_mults_max":g[4],"rank_fp_mults_mean":if g[0] > 0 { g[3] as f64 / g[0] as f64 } else { 0.0 },"sqrt_solves_sum":g[5]}))).collect::<BTreeMap<_,_>>(),"run_dir":dir,
        "processes":exits.len(),"nonzero_exits":exits.values().filter(|&&c| c != 0).count(),
        "parity_classes":table,"a1_exceptions":a1_exceptions,"a2_exceptions":a2_exceptions,
        "a3_exceptions":a3_exceptions,"errors":errors,"setup_ladder":setup,"setup_slopes":slopes,
        "a1_pass":a1_exceptions.is_empty(),"a2_pass":a2_exceptions.is_empty(),"a3_lists_zero":a3_exceptions.is_empty()});
    println!("{}", serde_json::to_string_pretty(&out).unwrap());
}
