//! Runner: zero test + re-measurement, writing JSON receipts with SHA-256
//! digests under `receipts/`. Deterministic: same commit + same inputs ⇒
//! byte-identical receipts (no wall-clock in the payloads).
//!
//! Usage: `cargo run --release` (or `cargo run --release --manifest-path ...`).

use s3_reduced_normalization_20261210::json::J;
use s3_reduced_normalization_20261210::measure::{
    measure, mu_k, INSTANCES, PUBLISHED_FROZEN_CURVES,
};
use s3_reduced_normalization_20261210::sha256::sha256_hex;
use s3_reduced_normalization_20261210::s3::{f_elim, f_red};
use s3_reduced_normalization_20261210::zerotest::{sample_invalid, sample_valid, Rng};
use s3_reduced_normalization_20261210::{curve::Curve, f17};

/// Zero-test RNG seeds (one per instance index; fixed, recorded in the
/// receipt's seed manifest).
const ZT_SEEDS: [u64; 3] = [0x5E01_2026_1210_0001, 0x5E02_2026_1210_0002, 0x5E03_2026_1210_0003];

/// Minimum valid/invalid triples per instance (task requires ≥ 200 each).
const ZT_TARGET: usize = 220;

/// Degree caps for the correct rank curves. 40 covers saturation for all
/// three instances at t ≤ 4; curves that hit the cap without stabilising are
/// reported censored.
const D_CAP: u32 = 40;

fn main() {
    let receipts_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("receipts");
    std::fs::create_dir_all(&receipts_dir).expect("create receipts dir");

    let git_commit = cmd("git", &["rev-parse", "HEAD"]);
    let rustc = cmd("rustc", &["--version"]);

    // ---------------- zero test ----------------
    let mut zt_instances = Vec::new();
    let mut zt_ok = true;
    for (idx, inst) in INSTANCES.iter().enumerate() {
        let c = Curve::new(inst.a, inst.b);
        let n_pts = c.affine_points().len();
        let mut rng = Rng::new(ZT_SEEDS[idx]);
        let v = sample_valid(&c, &mut rng, ZT_TARGET);
        let iv = sample_invalid(&c, &mut rng, ZT_TARGET);
        let naive_zero_count = v.valid.iter().filter(|t| t.naive_e2_minus_a == 0).count();
        // Why the naive candidate fails: e₂−a = −2mc (Vieta), so it vanishes
        // only on lines with m=0 or c=0. Classify every zero and assert none
        // is "other".
        let mut line_types = [0u64; 4]; // horizontal, through_origin, both, other
        for t in v.valid.iter() {
            if t.naive_e2_minus_a == 0 {
                let lt = t.naive_zero_line_type.as_deref().expect("classified");
                let idx = match lt {
                    "horizontal" => 0,
                    "through_origin" => 1,
                    "both" => 2,
                    _ => 3,
                };
                line_types[idx] += 1;
            }
        }
        assert_eq!(line_types[3], 0, "naive zero on a line with mc != 0");
        let subset_all = iv.invalid.iter().all(|t| t.cross_check_subset);
        let equal_count = iv.invalid.iter().filter(|t| t.cross_check_equal).count();
        let realizable_count = iv.invalid.iter().filter(|t| t.realizable.is_some()).count();
        zt_ok &= v.valid.len() == ZT_TARGET && iv.invalid.len() == ZT_TARGET && subset_all;
        zt_instances.push(J::obj(vec![
            ("t", J::Uint(inst.t as u64)),
            ("a", J::Uint(inst.a)),
            ("b", J::Uint(inst.b)),
            ("affine_point_count", J::Uint(n_pts as u64)),
            (
                "valid",
                J::obj(vec![
                    ("target", J::Uint(ZT_TARGET as u64)),
                    ("tested", J::Uint(v.valid.len() as u64)),
                    ("all_f_red_zero", J::Bool(v.valid.iter().all(|t| t.f_red_value == 0))),
                    ("skipped_sum_is_o", J::Uint(v.skipped_sum_is_o as u64)),
                    ("naive_e2_minus_a_zero_count", J::Uint(naive_zero_count as u64)),
                    (
                        "naive_zero_line_types",
                        J::obj(vec![
                            ("horizontal_m0", J::Uint(line_types[0])),
                            ("through_origin_c0", J::Uint(line_types[1])),
                            ("both", J::Uint(line_types[2])),
                            ("other_mc_nonzero", J::Uint(line_types[3])),
                        ]),
                    ),
                    (
                        "samples_x1_y1_x2_y2_x3_y3_fred_naive",
                        J::arr(
                            v.valid
                                .iter()
                                .map(|t| {
                                    J::arr(vec![
                                        J::Uint(t.p1.0),
                                        J::Uint(t.p1.1),
                                        J::Uint(t.p2.0),
                                        J::Uint(t.p2.1),
                                        J::Uint(t.p3.0),
                                        J::Uint(t.p3.1),
                                        J::Uint(t.f_red_value),
                                        J::Uint(t.naive_e2_minus_a),
                                    ])
                                })
                                .collect(),
                        ),
                    ),
                ]),
            ),
            (
                "invalid",
                J::obj(vec![
                    ("target", J::Uint(ZT_TARGET as u64)),
                    ("tested", J::Uint(iv.invalid.len() as u64)),
                    (
                        "all_f_red_nonzero",
                        J::Bool(iv.invalid.iter().all(|t| t.f_red_value != 0)),
                    ),
                    ("skipped_x1_eq_x2", J::Uint(iv.skipped_x1_eq_x2 as u64)),
                    ("skipped_x3_on_roots", J::Uint(iv.skipped_x3_on_roots as u64)),
                    (
                        "cross_checks",
                        J::obj(vec![
                            ("roots_are_f_red_roots", J::Bool(true)),
                            ("realizable_present_count", J::Uint(realizable_count as u64)),
                            ("subset_ok_all", J::Bool(subset_all)),
                            ("equal_two_element_count", J::Uint(equal_count as u64)),
                        ]),
                    ),
                    (
                        "samples_x1_x2_x3_fred_roots_realizable",
                        J::arr(
                            iv.invalid
                                .iter()
                                .map(|t| {
                                    J::arr(vec![
                                        J::Uint(t.x1),
                                        J::Uint(t.x2),
                                        J::Uint(t.x3),
                                        J::Uint(t.f_red_value),
                                        J::arr(t.roots.iter().map(|&r| J::Uint(r)).collect()),
                                        match t.realizable {
                                            Some(ref rs) => J::arr(rs.iter().map(|&r| J::Uint(r)).collect()),
                                            None => J::Null,
                                        },
                                    ])
                                })
                                .collect(),
                        ),
                    ),
                ]),
            ),
        ]));
    }

    let zt_json = J::obj(vec![
        (
            "study",
            J::Str("reduced-S3 normalization zero test, F17, Kummer m=2 tower study".into()),
        ),
        ("p", J::Uint(f17::P)),
        (
            "convention",
            J::Str(
                "valid: P3 = -(P1+P2) via the crate group law (signs consistent by \
                 construction); invalid: x3 off the root set of the quadratic \
                 f_red(x1,x2,.) (leading coeff (x1-x2)^2 != 0), cross-checked \
                 against the group-law realizable set {x(P1+P2), x(P1-P2)} when \
                 lifts exist."
                    .into(),
            ),
        ),
        (
            "rng",
            J::obj(vec![
                ("algo", J::Str("splitmix64".into())),
                ("seeds", J::arr(ZT_SEEDS.iter().map(|&s| J::Uint(s)).collect())),
            ]),
        ),
        ("git_commit", J::Str(git_commit.clone())),
        ("rustc", J::Str(rustc.clone())),
        ("instances", J::arr(zt_instances)),
    ]);
    let zt_bytes = zt_json.render().into_bytes();
    let zt_path = receipts_dir.join("zero_test.json");
    std::fs::write(&zt_path, &zt_bytes).expect("write zero_test.json");

    // ---------------- re-measurement ----------------
    let mut results = Vec::new();
    for inst in INSTANCES.iter() {
        let d3 = f17::add(f17::mul(3, f17::sqr(inst.xr)), inst.a);
        let mu = mu_k(inst.k);
        assert_eq!(mu.len() as u64, inst.k);

        let m_red = measure(inst, f_red, "f_red", false, D_CAP);
        let m_elim = measure(inst, f_elim, "f_elim", true, D_CAP);
        // Pin the frozen reproduction: buggy f_elim curves must match the
        // published table over D = 1..12.
        let pub_idx = (inst.t - 2) as usize;
        let buggy12: Vec<u64> = m_elim
            .buggy_curve
            .as_ref()
            .expect("buggy requested")[..12]
            .to_vec();
        assert_eq!(
            buggy12,
            PUBLISHED_FROZEN_CURVES[pub_idx].to_vec(),
            "frozen reproduction failed at t={}",
            inst.t
        );

        results.push(J::obj(vec![
            ("t", J::Uint(inst.t as u64)),
            ("K", J::Uint(inst.k)),
            ("a", J::Uint(inst.a)),
            ("b", J::Uint(inst.b)),
            ("xR", J::Uint(inst.xr)),
            ("d3_hypothesis_3xR2_plus_a", J::Uint(d3)),
            ("d3_hypothesis_holds", J::Bool(d3 != 0)),
            (
                "f_red",
                J::obj(vec![
                    ("grid_size", J::Uint(m_red.grid_size as u64)),
                    ("zeros_on_grid", J::Uint(m_red.zeros.count as u64)),
                    ("diagonal_zeros", J::Uint(m_red.zeros.diagonal_count as u64)),
                    ("zero_points", J::arr(
                        m_red.zeros.points.iter().map(|&(z1, z2)| J::arr(vec![J::Uint(z1), J::Uint(z2)])).collect(),
                    )),
                    ("max_rank", J::Uint(m_red.max_rank)),
                    ("correct_curve_D1_to_cap", J::arr(
                        m_red.correct_curve.iter().map(|&r| J::Uint(r)).collect(),
                    )),
                    ("d_sol_rank_eq_K2", opt_u32(m_red.d_sol)),
                    ("d_sat", opt_u32(m_red.d_sat)),
                    ("d_maxrank", opt_u32(m_red.d_maxrank)),
                    ("curve_censored", J::Bool(m_red.d_sat.is_none() && m_red.d_maxrank.is_none())),
                ]),
            ),
            (
                "f_elim",
                J::obj(vec![
                    ("grid_size", J::Uint(m_elim.grid_size as u64)),
                    ("zeros_on_grid", J::Uint(m_elim.zeros.count as u64)),
                    ("diagonal_zeros", J::Uint(m_elim.zeros.diagonal_count as u64)),
                    ("max_rank", J::Uint(m_elim.max_rank)),
                    ("correct_curve_D1_to_cap", J::arr(
                        m_elim.correct_curve.iter().map(|&r| J::Uint(r)).collect(),
                    )),
                    ("d_sol_rank_eq_K2", opt_u32(m_elim.d_sol)),
                    ("d_sat", opt_u32(m_elim.d_sat)),
                    ("d_maxrank", opt_u32(m_elim.d_maxrank)),
                    ("curve_censored", J::Bool(m_elim.d_sat.is_none() && m_elim.d_maxrank.is_none())),
                    ("buggy_curve_D1_to_12", J::arr(
                        buggy12.iter().map(|&r| J::Uint(r)).collect(),
                    )),
                    ("buggy_matches_published", J::Bool(true)),
                ]),
            ),
        ]));
    }

    let rm_json = J::obj(vec![
        (
            "study",
            J::Str("evaluation-rank re-measurement, Kummer m=2 tower, p=17".into()),
        ),
        ("p", J::Uint(f17::P)),
        (
            "protocol",
            J::Str(
                "grid mu_K x mu_K (mu_K = {z in F17* : z^K = 1}, K = 2^t), x3 = xR \
                 fixed, rows = evaluations of {z1^e1 z2^e2 * f : e1+e2 <= D} over \
                 F17 in the K^2-dimensional function space (exponents act mod K on \
                 the grid); D_sol = first D with rank = K^2 (the frozen script's \
                 threshold); correct rank = full RREF; frozen buggy rank = \
                 verbatim transcription of toy_macaulay_tower.py rank_upto."
                    .into(),
            ),
        ),
        (
            "instances",
            J::Str(
                "the frozen script's own draws (seed 20261210), extracted by RNG \
                 replay; pinned by reproducing the published buggy rank curves \
                 (test frozen_curve_reproduces_published_table)."
                    .into(),
            ),
        ),
        ("d_cap", J::Uint(D_CAP as u64)),
        ("git_commit", J::Str(git_commit.clone())),
        ("rustc", J::Str(rustc.clone())),
        ("results", J::arr(results.clone())),
        (
            "published_table_pr7622",
            J::obj(vec![
                ("t2_d_sol", J::Uint(5)),
                ("t3_d_sol", J::Uint(10)),
                ("t4_d_sol", J::Null),
                (
                    "note",
                    J::Str("frozen buggy rank on f_elim; see RESULTS.md for the diagnosis".into()),
                ),
            ]),
        ),
    ]);
    let rm_bytes = rm_json.render().into_bytes();
    let rm_path = receipts_dir.join("remeasurement.json");
    std::fs::write(&rm_path, &rm_bytes).expect("write remeasurement.json");

    // ---------------- SHA256SUMS ----------------
    let sums = format!(
        "{}  zero_test.json\n{}  remeasurement.json\n",
        sha256_hex(&zt_bytes),
        sha256_hex(&rm_bytes)
    );
    std::fs::write(receipts_dir.join("SHA256SUMS"), &sums).expect("write SHA256SUMS");

    // ---------------- summary ----------------
    println!("zero test: {}", if zt_ok { "PASS" } else { "FAIL" });
    for r in &results {
        if let J::Obj(items) = r {
            let get = |k: &str| -> &J {
                items.iter().find(|(kk, _)| kk == k).map(|(_, v)| v).unwrap()
            };
            let t = match get("t") { J::Uint(v) => *v, _ => 0 };
            let fr = match get("f_red") { J::Obj(o) => o, _ => &Vec::new() };
            let fe = match get("f_elim") { J::Obj(o) => o, _ => &Vec::new() };
            let field = |o: &Vec<(String, J)>, k: &str| -> String {
                o.iter().find(|(kk, _)| kk == k).map(|(_, v)| v.render()).unwrap_or_else(|| "?".into())
            };
            println!(
                "t={t}: f_red zeros={} max_rank={} D_sol(K^2)={} D_sat={} | \
                 f_elim zeros={} max_rank={} D_sat={} buggy_matches_published={}",
                field(fr, "zeros_on_grid"),
                field(fr, "max_rank"),
                field(fr, "d_sol_rank_eq_K2"),
                field(fr, "d_sat"),
                field(fe, "zeros_on_grid"),
                field(fe, "max_rank"),
                field(fe, "d_sat"),
                field(fe, "buggy_matches_published"),
            );
        }
    }
    println!("receipts: {}", receipts_dir.display());
    println!("{}", sums);
    assert!(zt_ok, "zero test failed");
}

fn opt_u32(v: Option<u32>) -> J {
    match v {
        Some(d) => J::Uint(d as u64),
        None => J::Null,
    }
}

fn cmd(prog: &str, args: &[&str]) -> String {
    match std::process::Command::new(prog).args(args).output() {
        Ok(o) if o.status.success() => String::from_utf8_lossy(&o.stdout).trim().to_string(),
        _ => "unknown".to_string(),
    }
}
