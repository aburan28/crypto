// Analysis of the Solinas index-calculus yield comparison
// (research/solinas_ic_yield_20261210/PROTOCOL.md), exactly as frozen there.
//
// Inputs: one `ecbench band --json` file per spec (arms: reference rho-neg, frozen IC arm,
// positive-control IC arm, A/A control rho-neg-aa) and the generated curve files.
// Statistic: per curve R_w = mean S(IC) / mean S(rho-neg) at weight w, per prime the mean of
// log R_w over its curves, per size the difference Solinas minus matched (and Solinas minus
// generic for design A) of the prime means, summed over sizes: T_w. Two-sided stratified
// permutation test of the role labels within each size (200,000 draws, seed in the protocol).
//
//   solinas_yield_analysis --design A --ic ic-pair --control ic-pair-quarter \
//       --curves DIR --band BAND_A20.json --band BAND_A24.json ... --out result-A.json
use serde_json::{json, Value};
use std::collections::BTreeMap;

fn splitmix(s: &mut u64) -> u64 {
    *s = s.wrapping_add(0x9E3779B97F4A7C15);
    let mut z = *s;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

#[derive(Clone, Debug)]
struct Prime {
    role: String,
    logr: [f64; 3],
}

fn arg_all(args: &[String], name: &str) -> Vec<String> {
    let mut v = Vec::new();
    for (i, a) in args.iter().enumerate() {
        if a == name {
            if let Some(x) = args.get(i + 1) {
                v.push(x.clone());
            }
        }
    }
    v
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let one = |n: &str| arg_all(&args, n).into_iter().next().unwrap_or_default();
    let design = one("--design");
    let (ic, control) = (one("--ic"), one("--control"));
    let curves_dir = one("--curves");
    let out = one("--out");
    let draws: u64 = one("--draws").parse().unwrap_or(200_000);
    let mut seed: u64 = one("--seed").parse().unwrap_or(20261210);
    let bands = arg_all(&args, "--band");

    // curve files: (bits, trace) -> (p, role)
    let mut meta: BTreeMap<(u32, i64), Vec<(u64, String)>> = BTreeMap::new();
    for entry in std::fs::read_dir(&curves_dir).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        if !name.starts_with(&format!("design-{design}-")) || !name.ends_with(".jsonl") {
            continue;
        }
        for line in std::fs::read_to_string(&path).unwrap().lines() {
            let v: Value = serde_json::from_str(line).unwrap();
            let p = v["p"].as_u64().unwrap();
            let n = v["group_order"].as_u64().unwrap();
            let bits = v["bits"].as_u64().unwrap() as u32;
            let t = p as i64 + 1 - n as i64;
            meta.entry((bits, t))
                .or_default()
                .push((p, v["role"].as_str().unwrap().to_string()));
        }
    }

    // band rows -> per (size, curve id): arm -> (verified, runs, mean_s[3])
    let mut per_size: BTreeMap<u32, BTreeMap<u64, BTreeMap<String, Vec<f64>>>> = BTreeMap::new(); // size -> p -> role-curve list
    let mut role_of: BTreeMap<u64, String> = BTreeMap::new();
    let mut unverified = 0u32;
    let mut unmatched = 0u32;
    let mut aa_max_dev = 0f64;
    let mut ctrl_ratios: Vec<f64> = Vec::new();
    let mut curve_rows: Vec<Value> = Vec::new();
    for b in &bands {
        let v: Value = serde_json::from_str(&std::fs::read_to_string(b).unwrap()).unwrap();
        let mut by_curve: BTreeMap<String, BTreeMap<String, (u64, u64, [f64; 3])>> =
            BTreeMap::new();
        for r in v["rows"].as_array().unwrap() {
            let ms = r["mean_s"].as_array().unwrap();
            let m = [
                ms[0].as_f64().unwrap_or(f64::NAN),
                ms[1].as_f64().unwrap_or(f64::NAN),
                ms[2].as_f64().unwrap_or(f64::NAN),
            ];
            by_curve
                .entry(r["curve"].as_str().unwrap().to_string())
                .or_default()
                .insert(
                    r["arm"].as_str().unwrap().to_string(),
                    (
                        r["verified"].as_u64().unwrap(),
                        r["runs"].as_u64().unwrap(),
                        m,
                    ),
                );
        }
        for (curve, arms) in by_curve {
            // slug: icv1-fp{bits}-t{trace}-{hash}
            let parts: Vec<&str> = curve.split('-').collect();
            let bits: u32 = parts[1].trim_start_matches("fp").parse().unwrap();
            let tstr = parts[2].trim_start_matches('t');
            let t: i64 = match tstr.strip_prefix('m') {
                Some(x) => -x.parse::<i64>().unwrap(),
                None => tstr.parse().unwrap(),
            };
            let cands = meta.get(&(bits, t)).cloned().unwrap_or_default();
            if cands.len() != 1 {
                unmatched += 1;
                continue;
            }
            let (p, role) = cands[0].clone();
            let (Some(rho), Some(icr), Some(aa)) =
                (arms.get("rho-neg"), arms.get(&ic), arms.get("rho-neg-aa"))
            else {
                continue;
            };
            if icr.0 != icr.1 || rho.0 != rho.1 {
                unverified += 1;
                continue;
            }
            if let Some(c) = arms.get(&control) {
                if c.0 == c.1 {
                    ctrl_ratios.push(c.2[1] / icr.2[1]);
                }
            }
            for w in 0..3 {
                aa_max_dev = aa_max_dev.max((aa.2[w] / rho.2[w] - 1.0).abs());
            }
            let rr = [
                icr.2[0] / rho.2[0],
                icr.2[1] / rho.2[1],
                icr.2[2] / rho.2[2],
            ];
            curve_rows.push(json!({"bits": bits, "p": p, "role": role, "R": rr}));
            role_of.insert(p, role.clone());
            let e = per_size.entry(bits).or_default().entry(p).or_default();
            for (w, x) in rr.iter().enumerate() {
                e.entry(format!("w{w}")).or_default().push(x.ln());
            }
        }
    }

    // prime-level data per size
    let mut sizes: BTreeMap<u32, Vec<Prime>> = BTreeMap::new();
    for (bits, primes) in &per_size {
        for (p, d) in primes {
            let mut lr = [0f64; 3];
            for w in 0..3 {
                let v = &d[&format!("w{w}")];
                lr[w] = v.iter().sum::<f64>() / v.len() as f64;
            }
            sizes.entry(*bits).or_default().push(Prime {
                role: role_of[p].clone(),
                logr: lr,
            });
        }
    }

    let compare = |other: &str, seed: &mut u64| -> Value {
        let mut res = Vec::new();
        let strata: Vec<(&u32, Vec<&Prime>)> = sizes
            .iter()
            .map(|(b, v)| {
                (
                    b,
                    v.iter()
                        .filter(|p| p.role == "solinas" || p.role == other)
                        .collect(),
                )
            })
            .collect();
        let wts = [0.0f64, 0.1, 1.0];
        for w in 0..3usize {
            let stat = |labels: &Vec<Vec<bool>>| -> f64 {
                let mut tt = 0.0;
                for (si, (_b, v)) in strata.iter().enumerate() {
                    let (mut sa, mut na, mut sb, mut nb) = (0.0, 0.0, 0.0, 0.0);
                    for (i, p) in v.iter().enumerate() {
                        if labels[si][i] {
                            sa += p.logr[w];
                            na += 1.0;
                        } else {
                            sb += p.logr[w];
                            nb += 1.0;
                        }
                    }
                    if na > 0.0 && nb > 0.0 {
                        tt += sa / na - sb / nb;
                    }
                }
                tt
            };
            let obs_labels: Vec<Vec<bool>> = strata
                .iter()
                .map(|(_b, v)| v.iter().map(|p| p.role == "solinas").collect())
                .collect();
            let t_obs = stat(&obs_labels);
            let mut ge = 0u64;
            for _ in 0..draws {
                let mut labels = obs_labels.clone();
                for l in labels.iter_mut() {
                    for i in (1..l.len()).rev() {
                        let j = (splitmix(seed) % (i as u64 + 1)) as usize;
                        l.swap(i, j);
                    }
                }
                if stat(&labels).abs() >= t_obs.abs() - 1e-12 {
                    ge += 1;
                }
            }
            let sizes_info: Vec<Value> = strata
                .iter()
                .map(|(b, v)| {
                    let mean = |role: &str| {
                        let xs: Vec<f64> = v
                            .iter()
                            .filter(|p| p.role == role)
                            .map(|p| p.logr[w])
                            .collect();
                        if xs.is_empty() {
                            f64::NAN
                        } else {
                            (xs.iter().sum::<f64>() / xs.len() as f64).exp()
                        }
                    };
                    json!({"bits": b, "n_solinas": v.iter().filter(|p| p.role == "solinas").count(),
                           "n_other": v.iter().filter(|p| p.role == other).count(),
                           "geomean_R_solinas": mean("solinas"), "geomean_R_other": mean(other)})
                })
                .collect();
            res.push(json!({"weight_index": w, "weight": wts[w], "T": t_obs, "T_exp": t_obs.exp(),
                            "p_two_sided": (ge as f64 + 1.0) / (draws as f64 + 1.0), "draws": draws, "sizes": sizes_info}));
        }
        Value::Array(res)
    };

    let ctrl_median = {
        let mut v = ctrl_ratios.clone();
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        v.get(v.len() / 2).copied().unwrap_or(f64::NAN)
    };
    let vs_matched = compare("matched", &mut seed);
    let mut result = json!({"design": design, "ic_arm": ic, "control_arm": control, "n_curve_rows": curve_rows.len(),
        "unverified_curves": unverified, "unmatched_curve_ids": unmatched, "aa_max_abs_dev": aa_max_dev,
        "control_median_ratio_w01": {"n": ctrl_ratios.len(), "median": ctrl_median},
        "solinas_vs_matched": vs_matched});
    if design == "A" {
        result["solinas_vs_generic"] = compare("generic", &mut seed);
    }
    result["curve_rows"] = Value::Array(curve_rows);
    std::fs::write(&out, serde_json::to_string_pretty(&result).unwrap()).unwrap();
    println!("wrote {out}");
}
