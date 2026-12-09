//! Toy m=6 prime-field index calculus runner (Rust).
//!
//! Reads the python verified catalog and runs the index calculus on
//! each row.  Writes JSONs to runs/rust_catalog_toy_uniform_*.json.

use std::time::Instant;

use cuberoot_fp_m6::{
    Counter, CurveFp, add, build_factor_base, cube_root_envelope, point_eq, scalar,
};
use serde_json::json;

fn count_qr(curve: &CurveFp, b: u64) -> u64 {
    let mut cnt = 0u64;
    for x in 0..b {
        let rhs = (x.pow(3) + curve.a * x + curve.b) % curve.p;
        let is_qr = rhs == 0 || cuberoot_fp_m6::powmod(rhs, (curve.p - 1) / 2, curve.p) == 1;
        if is_qr {
            cnt += 1;
        }
    }
    cnt
}

fn minimal_b(curve: &CurveFp, m_min: u64, span: u64) -> (u64, u64) {
    let mut b = 8u64;
    let cap = curve.p.min(128);
    while b <= cap {
        let v = count_qr(curve, b);
        if v >= m_min + span {
            return (b, v);
        }
        b += 1;
    }
    let v = count_qr(curve, cap);
    (cap, v)
}

fn modinv(a: u64, p: u64) -> u64 {
    cuberoot_fp_m6::powmod(a % p, p - 2, p)
}

#[allow(clippy::needless_range_loop)]
fn solve_anchored(rels: &[Vec<i64>], k_anchor: usize, anchor_value: u64, r: u64) -> Vec<i64> {
    let rid = r as i64;
    let ncols = rels.first().map(|r| r.len()).unwrap_or(0);
    if ncols == 0 || k_anchor >= ncols {
        return vec![0i64; ncols];
    }
    let mut a: Vec<Vec<i64>> = rels
        .iter()
        .map(|row| {
            let mut r = row.iter().map(|v| v.rem_euclid(rid)).collect::<Vec<i64>>();
            r.push(0);
            r
        })
        .collect();
    let mut anchor_row: Vec<i64> = (0..ncols)
        .map(|i| if i == k_anchor { 1 } else { 0 })
        .collect();
    anchor_row.push(anchor_value as i64);
    a.push(anchor_row);
    let nrows = a.len();
    let mut rk = 0usize;
    let mut pivots: Vec<usize> = Vec::new();
    for col in 0..ncols {
        let mut pivot = None;
        for r0 in rk..nrows {
            if (a[r0][col].rem_euclid(rid)) != 0 {
                let inv = modinv(a[r0][col].rem_euclid(rid) as u64, r) as i64;
                // Use plain index for output matrix.
                for val in a[r0].iter_mut() {
                    *val = (*val * inv).rem_euclid(rid);
                }
                pivot = Some(r0);
                break;
            }
        }
        let p = match pivot {
            Some(x) => x,
            None => continue,
        };
        a.swap(rk, p);
        // Collect multipliers, then apply.  We split collection from
        // application to avoid overlap between mutating `a[r0]` and
        // reading `a[rk]`.
        let mut row_factors: Vec<(usize, i64)> = Vec::new();
        for row in a
            .iter()
            .enumerate()
            .map(|(i, r)| (i, r[col].rem_euclid(rid)))
        {
            if row.0 == rk || row.1 == 0 {
                continue;
            }
            row_factors.push(row);
        }
        for (r0, f) in row_factors.into_iter().collect::<Vec<_>>() {
            let rk_snapshot = a[rk].clone();
            a[r0] = a[r0]
                .iter()
                .enumerate()
                .map(|(c, val)| {
                    let v = *val - f * rk_snapshot[c];
                    v.rem_euclid(rid)
                })
                .collect();
        }
        pivots.push(col);
        rk += 1;
        if rk == nrows {
            break;
        }
    }
    let mut x = vec![0i64; ncols];
    for (i, &col) in pivots.iter().enumerate() {
        x[col] = a[i][ncols].rem_euclid(rid);
    }
    x[k_anchor] = anchor_value as i64;
    x
}

fn try_target_decode(
    curve: &CurveFp,
    v: &[(cuberoot_fp_m6::Point, u64)],
    target: cuberoot_fp_m6::Point,
    rng: &mut dyn FnMut() -> u64,
    cnt: &mut Counter,
    max_ops: u64,
) -> Option<(u64, Vec<u64>, usize)> {
    let len = v.len();
    if len < 6 {
        return None;
    }
    while cnt.add < max_ops {
        let pick: Vec<u64> = (0..6).map(|_| rng() % len as u64).collect();
        let mut r = target;
        for &i in &pick {
            r = add(curve, r, v[i as usize].0, cnt);
            cnt.add += 1;
            if r.is_none() {
                break;
            }
        }
        if r.is_none() {
            continue;
        }
        for (j, (pt, kj)) in v.iter().enumerate() {
            if point_eq(*pt, r) {
                return Some((*kj, pick, j));
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn run_once(
    rng_state: &mut u64,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    generator: (u64, u64),
    lmfdb_label: &str,
    lmfdb_t: i64,
    relation_budget: u64,
    decode_budget: u64,
) -> serde_json::Value {
    let curve = CurveFp::new(p, a, b, r, generator);
    let mut fb_counter = Counter::new();
    let (b_min, v_at_b_min) = minimal_b(&curve, 6, 2);
    let t0 = Instant::now();
    let v = build_factor_base(&curve, b_min, &mut fb_counter);
    let t1 = Instant::now();
    if v.len() < 6 {
        return json!({
            "lmfdb_label": lmfdb_label,
            "lmfdb_trace_t": lmfdb_t,
            "p": p, "a": a, "b": b, "r": r,
            "B": b_min,
            "|V|": v.len(),
            "B_min_for_|V|>=8": b_min,
            "|V|at_B_min": v_at_b_min,
            "turnaround": "killed_factor_base",
            "fb_ops": { "add": fb_counter.add, "mul": fb_counter.mul },
            "fb_seconds": t1.duration_since(t0).as_secs_f64(),
        });
    }
    let idx_g = v.iter().position(|(pt, _)| point_eq(*pt, Some(generator)));
    let mut v = v;
    if let Some(idx) = idx_g
        && idx != 0
    {
        v.swap(0, idx);
    }

    let mut rel_counter = Counter::new();
    let target_count = (v.len() + 4)
        .max(16)
        .min((24usize).max((v.len() as f64 * 1.5) as usize));
    let target_count = target_count as u64;
    let t2 = Instant::now();
    let mut rng2 = || {
        *rng_state = rng_state.wrapping_mul(48271).wrapping_rem(2147483647);
        *rng_state
    };
    let mut relations: Vec<Vec<i64>> = Vec::new();
    let mut seen: std::collections::HashSet<Vec<u64>> = std::collections::HashSet::new();
    while rel_counter.add < relation_budget && (relations.len() as u64) < target_count {
        let mut pick: Vec<u64> = Vec::with_capacity(6);
        for _ in 0..6 {
            pick.push(rng2() % v.len() as u64);
        }
        if seen.contains(&pick) {
            continue;
        }
        seen.insert(pick.clone());
        if seen.len() > 4 * v.len() * v.len() {
            seen.clear();
            seen.insert(pick.clone());
        }
        let mut sum: cuberoot_fp_m6::Point = None;
        for &i in &pick {
            sum = add(&curve, sum, v[i as usize].0, &mut rel_counter);
            rel_counter.add += 1;
            if sum.is_none() {
                break;
            }
        }
        if sum.is_none() {
            continue;
        }
        for j in 0..v.len() {
            if point_eq(v[j].0, sum) {
                let mut vec: Vec<i64> = (0..v.len() as i64).map(|_| 0i64).collect();
                for &ii in &pick {
                    vec[ii as usize] += 1;
                }
                vec[j] -= 1;
                relations.push(vec);
                break;
            }
        }
    }
    let t3 = Instant::now();

    let la_counter = Counter::new();
    let t4 = Instant::now();
    let x: Vec<i64> = if !relations.is_empty() && idx_g.is_some() {
        solve_anchored(&relations, 0, 1, r)
    } else if !relations.is_empty() {
        (0..v.len()).map(|_| 0i64).collect()
    } else {
        (0..v.len()).map(|_| 0i64).collect()
    };
    let t5 = Instant::now();

    let mut dec_counter = Counter::new();
    let t6 = Instant::now();
    let k_truth: u64 = rng2() % (r - 1) + 1;
    let target_point = scalar(&curve, k_truth, Some(generator), &mut dec_counter);
    let t7 = Instant::now();
    let decoded = try_target_decode(
        &curve,
        &v,
        target_point,
        &mut rng2,
        &mut dec_counter,
        decode_budget,
    );
    let t8 = Instant::now();

    let mut verdict = "no_decode".to_string();
    let mut k_recovered: Option<i64> = None;
    if let Some((kj, idxs, j)) = decoded.clone()
        && j < x.len()
    {
        let s: i64 = idxs.iter().filter_map(|&i| x.get(i as usize)).sum();
        let alt = x[j] - s;
        let k_alt = (alt.rem_euclid(r as i64) + r as i64) % r as i64;
        let mut vc = Counter::new();
        let p_at = scalar(&curve, k_alt as u64, Some(generator), &mut vc);
        dec_counter.add += vc.add;
        dec_counter.mul += vc.mul;
        if point_eq(p_at, target_point) {
            k_recovered = Some(k_alt);
            verdict = "verified_eq".to_string();
        } else {
            verdict = "MISMATCH".to_string();
        }
        let _ = kj;
    }

    json!({
        "lmfdb_label": lmfdb_label,
        "lmfdb_trace_t": lmfdb_t,
        "p": p, "a": a, "b": b, "r": r,
        "B": b_min,
        "|V|": v.len(),
        "B_min_for_|V|>=8": b_min,
        "|V|at_B_min": v_at_b_min,
        "n_relations": relations.len(),
        "cube_root_envelope_p^1/3": cube_root_envelope(p),
        "relation_budget": relation_budget,
        "factor_base": {
            "ops": { "add": fb_counter.add, "mul": fb_counter.mul },
            "seconds": t1.duration_since(t0).as_secs_f64()
        },
        "relations": {
            "ops": { "add": rel_counter.add, "mul": rel_counter.mul },
            "seconds": t3.duration_since(t2).as_secs_f64()
        },
        "linear_algebra": {
            "ops": { "add": la_counter.add, "mul": la_counter.mul },
            "seconds": t5.duration_since(t4).as_secs_f64()
        },
        "target_decode": {
            "scalar_prep_ops": { "add": dec_counter.add, "mul": dec_counter.mul },
            "scalar_prep_seconds": t7.duration_since(t6).as_secs_f64(),
            "decode_outcome": format!("{:?}", decoded.as_ref().map(|(kj, idxs, j)| format!("({}, {:?}, {})", kj, idxs, j))),
            "decode_seconds": t8.duration_since(t7).as_secs_f64(),
            "kT_truth_sample": k_truth as i64,
            "kT_recovered": k_recovered,
            "verdict": verdict,
        },
    })
}

fn main() {
    // v69: drop the absolute /Volumes/SSD990/... fallback (CI runner has
    // no /Volumes). Compute the verified-catalog path relative to
    // CARGO_MANIFEST_DIR (= .../cuberoot_fp_m6_20261206_rust/) by going up
    // one and across into the sibling lane's runs directory.
    let sibling_runs = format!(
        "{}/../cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json",
        env!("CARGO_MANIFEST_DIR")
    );
    let verified_str = std::fs::read_to_string(&sibling_runs)
        .expect("failed to load verified catalog from sibling lane runs/");
    let verified: serde_json::Value =
        serde_json::from_str(&verified_str).expect("parse verified json");
    let arr = verified["verified_curves"]
        .as_array()
        .expect("verified_curves array");
    let mut rng_state: u64 = 20272080;
    let mut summary = Vec::with_capacity(arr.len());
    for c in arr {
        let p = c["p"].as_u64().unwrap();
        let a = c["a"].as_u64().unwrap();
        let b = c["b"].as_u64().unwrap();
        let r = c["r"].as_u64().unwrap();
        let gen_arr = c["gen"].as_array().unwrap();
        let generator = (gen_arr[0].as_u64().unwrap(), gen_arr[1].as_u64().unwrap());
        let label = c["lmfdb_label"].as_str().unwrap();
        let t_frob = c["lmfdb_trace_t"].as_i64().unwrap();
        let out = run_once(
            &mut rng_state,
            p,
            a,
            b,
            r,
            generator,
            label,
            t_frob,
            4000,
            8000,
        );
        eprintln!(
            "  {}: p={} |V|={} rel={} verdict={}",
            label, p, out["|V|"], out["n_relations"], out["target_decode"]["verdict"]
        );
        if (out["|V|"].as_u64().unwrap_or(0)) < 6
            || out["target_decode"]["verdict"].as_str() == Some("killed_factor_base")
        {
            eprintln!(
                "  [{}] skipping remainder of catalog due to small |V| or kill",
                label
            );
            break;
        }
        let lbl_short = label.split('.').next_back().unwrap();
        let _ = std::fs::create_dir_all("runs");
        let path = format!("runs/rust_catalog_toy_uniform_p{}_{}.json", p, lbl_short);
        let text = serde_json::to_string_pretty(&out).unwrap();
        std::fs::write(&path, text).ok();
        summary.push(out.clone());
    }
    let n = summary.len();
    let mut n_killed = 0;
    let mut n_verified_eq = 0;
    let mut n_mismatch = 0;
    let mut n_no_decode = 0;
    for o in &summary {
        let v = o["target_decode"]["verdict"].as_str().unwrap_or("");
        match v {
            "killed_factor_base" => n_killed += 1,
            "verified_eq" => n_verified_eq += 1,
            "MISMATCH" => n_mismatch += 1,
            "no_decode" => n_no_decode += 1,
            _ => {}
        }
    }
    let agg = json!({
        "kinds": n,
        "killed_count": n_killed,
        "verified_eq_count": n_verified_eq,
        "mismatch_count": n_mismatch,
        "no_decode_count": n_no_decode,
        "rows": summary,
    });
    let _ = std::fs::write(
        "runs/rust_catalog_toy_uniform_aggregate.json",
        serde_json::to_string_pretty(&agg).unwrap(),
    );
    eprintln!("Rust catalog runner done.");
}

#[cfg(test)]
mod tests {
    use super::*;

    // ---- 25th-artifact: pin B_min / count_qr to verified catalog values ----
    // These tests guard the byte-fields reported by the 23rd-artifact
    // byte-equality assertions and lock them into the Rust unit-test suite.
    //
    // Counts cross-checked against Python's run_toy_catalog_uniform.py:

    #[test]
    fn minimal_b_p13() {
        // CurveFp::new(13, 0, 2, 19, (1, 9)) == 1.13.f in catalog
        let cv = CurveFp::new(13, 0, 2, 19, (1, 9));
        let (b, v) = minimal_b(&cv, 6, 2);
        assert_eq!(b, 11, "B_min = curve_qr_count(B) >= 8 smallest B");
        assert_eq!(v, 8, "v_at_b_min = curve_qr_count(11) = 8");
    }
    #[test]
    fn minimal_b_p19() {
        // 1.19.ah
        let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
        let (b, v) = minimal_b(&cv, 6, 2);
        assert_eq!(b, 19, "B_min for 1.19.ah = 19");
        assert_eq!(v, 6, "v_at_b_min = 6");
    }
    #[test]
    fn minimal_b_p29() {
        // 1.29.ab
        let cv = CurveFp::new(29, 1, 11, 29, (9, 11));
        let (b, v) = minimal_b(&cv, 6, 2);
        assert_eq!(b, 17);
        assert_eq!(v, 8);
    }
    #[test]
    fn minimal_b_p37() {
        // 1.37.ab
        let cv = CurveFp::new(37, 0, 5, 37, (11, 11));
        let (b, v) = minimal_b(&cv, 6, 2);
        assert_eq!(b, 23);
        assert_eq!(v, 8);
    }
    #[test]
    fn minimal_b_p41() {
        // 1.41.f
        let cv = CurveFp::new(41, 1, 5, 47, (3, 21));
        let (b, v) = minimal_b(&cv, 6, 2);
        assert_eq!(b, 15);
        assert_eq!(v, 8);
    }
    #[test]
    fn minimal_b_p47() {
        // 1.47.l
        let cv = CurveFp::new(47, 1, 4, 59, (8, 35));
        let (b, v) = minimal_b(&cv, 6, 2);
        assert_eq!(b, 10);
        assert_eq!(v, 8);
    }
    #[test]
    fn minimal_b_p53() {
        // 1.53.h
        let cv = CurveFp::new(53, 1, 8, 61, (10, 23));
        let (b, v) = minimal_b(&cv, 6, 2);
        assert_eq!(b, 15);
        assert_eq!(v, 8);
    }

    // Sanity: count_qr at B_min should equal v_at_b_min.
    #[test]
    fn count_qr_at_bmin_matches_minimal_b() {
        let curves = [
            (13, 0, 2, 19, (1, 9), 11u64),
            (19, 0, 2, 13, (4, 16), 19),
            (29, 1, 11, 29, (9, 11), 17),
            (37, 0, 5, 37, (11, 11), 23),
            (41, 1, 5, 47, (3, 21), 15),
            (47, 1, 4, 59, (8, 35), 10),
            (53, 1, 8, 61, (10, 23), 15),
        ];
        for (p, a, b_, r, generator_, b_min_expected) in curves {
            let cv = CurveFp::new(p, a, b_, r, generator_);
            let (b_min, v_at_min) = minimal_b(&cv, 6, 2);
            assert_eq!(b_min, b_min_expected, "p={p}: B_min mismatch");
            assert_eq!(
                count_qr(&cv, b_min),
                v_at_min,
                "p={p}: count_qr(B_min) should equal v_at_min"
            );
        }
    }
}
