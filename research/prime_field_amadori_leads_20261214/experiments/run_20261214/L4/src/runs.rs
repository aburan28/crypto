use crate::curve::{Curve, Pt};
use crate::fixtures::{all, Fixture};
use crate::field::*;
use crate::join::*;
use crate::json::{arr, n, obj, s, J};
use crate::rho::rho_solve;
use crate::rng::{child, master_seed, target_d};
use crate::sha256::{hex, sha256};
use std::collections::BTreeSet;

pub const RUN_DIR: &str = "/Volumes/SSD990-2/amadori-runs/L4";
const STUDY: &str = "/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214";

fn read_hash(path: &str) -> (String, usize) {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("read {}: {}", path, e));
    (hex(&sha256(&bytes)), bytes.len())
}

// ---------- shared helpers ----------

#[derive(Clone)]
pub struct BaseAttempt {
    pub k: u32,
    pub pts: Vec<Lbl>,
    pub cost: Counts,
    pub draws: u64,
    pub rej_dup: u64,
    pub rej_inf: u64,
    pub rej_uniform: u64,
}

pub fn draw_base(curve: &Curve, g: Pt, q: Pt, r: u64, fid: &str, rep: u8, k: u32, s: usize) -> BaseAttempt {
    let c0 = snap();
    let mut st = child(fid, rep, "base-selection", k);
    let mut pts: Vec<Lbl> = Vec::new();
    let (mut draws, mut rd, mut ri, mut ru) = (0u64, 0u64, 0u64, 0u64);
    while pts.len() < s {
        let (u, r1) = st.below(r);
        let (v, r2) = st.below(r);
        draws += 1;
        ru += r1 + r2;
        let pt = curve.add(curve.mul(u, g), curve.mul(v, q));
        match pt {
            Pt::O => ri += 1,
            Pt::A(x, _) => {
                if pts.iter().any(|l| l.x == x) {
                    rd += 1;
                } else {
                    pts.push(Lbl { pt, x, u, v });
                }
            }
        }
    }
    BaseAttempt { k, pts, cost: since(&c0), draws, rej_dup: rd, rej_inf: ri, rej_uniform: ru }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Plant {
    Informative,
    ZeroLabel,
    NearMiss,
}

impl Plant {
    fn name(&self) -> &'static str {
        match self {
            Plant::Informative => "planted_informative",
            Plant::ZeroLabel => "planted_zero_label",
            Plant::NearMiss => "near_miss",
        }
    }
}

fn x_free(base: &[Lbl], skip: usize, x: u64) -> bool {
    base.iter().enumerate().all(|(j, l)| j == skip || l.x != x)
}

/// Replace base[rep_idx] by a point Z with Z = -(sum of base[src]) (or Z+G for near-miss),
/// labels chosen consistently with the evaluator scalar d (used only to build controls).
pub fn plant(
    curve: &Curve,
    g: Pt,
    q: Pt,
    r: u64,
    base: &mut [Lbl],
    src: [usize; 3],
    rep_idx: usize,
    mode: Plant,
    d: u64,
) -> Result<(), String> {
    let mut su = 0u64;
    let mut sv = 0u64;
    for &i in &src {
        su = ladd(su, base[i].u, r);
        sv = ladd(sv, base[i].v, r);
    }
    let lin = |w: u64, z: u64| curve.add(curve.mul(w, g), curve.mul(z, q));
    // Z = -(sum of src) has label (w,z) with w+z*d = -(su + sv*d); z is fixed so B = sv+z = 1
    // (informative) or B = 0 (zero label). The point is determined by the labels, so a
    // collision cannot be repaired by relabelling; the caller rotates the indices instead.
    let (z, w) = match mode {
        Plant::ZeroLabel => (lneg(sv, r), lneg(su, r)),
        _ => {
            let z = lsub(1, sv, r);
            let t = lneg(ladd(su, lmul(sv, d, r), r), r);
            (z, lsub(t, lmul(z, d, r), r))
        }
    };
    let (pt, pw) = match mode {
        Plant::NearMiss => (curve.add(lin(w, z), g), ladd(w, 1, r)),
        _ => (lin(w, z), w),
    };
    match pt {
        Pt::A(x, _) if x_free(base, rep_idx, x) => {
            base[rep_idx] = Lbl { pt, x, u: pw, v: z };
            Ok(())
        }
        _ => Err("x collision with another base point".into()),
    }
}

fn expected_pair_keys(curve: &Curve, pi: Pt, pj: Pt) -> Vec<Key> {
    let sum = curve.add(pi, pj);
    let dif = curve.add(pi, curve.neg(pj));
    let mut v = vec![(1u8, xof(sum), 0u64), (1u8, xof(dif), 0u64)];
    v.sort();
    v.dedup();
    v
}

fn key_json(k: &Key) -> J {
    arr(vec![n(k.0 as i128), n(k.1 as i128), n(k.2 as i128)])
}

fn kind_name(k: Kind) -> &'static str {
    match k {
        Kind::TwoFp => "two_Fp_roots",
        Kind::Double => "discriminant_zero",
        Kind::Irreducible => "irreducible_Fp2_roots",
    }
}

fn counts_json(c: &Counts) -> J {
    obj(CLASS_NAMES.iter().zip(c.iter()).map(|(nm, v)| (*nm, n(*v as i128))).collect())
}

fn ladder_point_sample(curve: &Curve, g: Pt, count: u64) -> Vec<Pt> {
    (1..=count).map(|i| curve.mul(i, g)).collect()
}

fn s3_identity(curve: &Curve, nu: u64, pts: &[Pt]) -> (usize, usize) {
    let f = curve.f;
    let mut checked = 0usize;
    let mut ok = 0usize;
    for i in 0..pts.len() {
        for j in i + 1..pts.len() {
            if xof(pts[i]) == xof(pts[j]) {
                continue;
            }
            checked += 1;
            let rt = pair_roots(&f, nu, curve.a, curve.b, xof(pts[i]), xof(pts[j]));
            if rt.keys == expected_pair_keys(curve, pts[i], pts[j]) {
                ok += 1;
            }
        }
    }
    (checked, ok)
}

// ---------- validate ----------

pub fn validate() -> J {
    let mut fx_out = Vec::new();
    let mut all_ok = true;
    for fx in all() {
        let curve = fx.curve();
        let f = curve.f;
        let g = fx.gen_pt();
        let p_prime = is_prime(fx.p);
        let r_prime = is_prime(fx.r);
        let disc = {
            let a2 = f.mulr(curve.a, curve.a);
            let a3 = f.mulr(a2, curve.a);
            let b2 = f.mulr(curve.b, curve.b);
            (f.mulr(4, a3) + f.mulr(27, b2)) % fx.p
        };
        let nonsingular = disc != 0;
        let g_on = curve.on_curve(g);
        let g_order_r = curve.mul(fx.r, g) == Pt::O && g != Pt::O;
        let npts = curve.count_points();
        let count_ok = npts == fx.r;
        let mut ok = p_prime && r_prime && nonsingular && g_on && g_order_r && count_ok;
        let mut entries: Vec<(&str, J)> = vec![
            ("id", s(fx.id)),
            ("slug", s(fx.slug)),
            ("p", n(fx.p as i128)),
            ("r", n(fx.r as i128)),
            ("p_prime", J::B(p_prime)),
            ("r_prime", J::B(r_prime)),
            ("nonsingular", J::B(nonsingular)),
            ("G_on_curve", J::B(g_on)),
            ("G_order_is_r", J::B(g_order_r)),
            ("counted_points", n(npts as i128)),
            ("point_count_equals_r", J::B(count_ok)),
        ];
        if let Some(qp) = fx.q_pub {
            let q = Pt::A(qp.0, qp.1);
            let q_on = curve.on_curve(q);
            let q_order = curve.mul(fx.r, q) == Pt::O;
            let d = match fx.public_log {
                Some(d) => d,
                None => (1..fx.r).find(|&d| curve.mul(d, g) == q).expect("dlog found"),
            };
            let log_ok = curve.mul(d, g) == q;
            ok &= q_on && q_order && log_ok;
            entries.push(("Q_on_curve", J::B(q_on)));
            entries.push(("Q_order_is_r", J::B(q_order)));
            entries.push(("log_source", s(if fx.public_log.is_some() { "public (EXPERIMENTS.md)" } else { "brute-force dlog (not public)" })));
            entries.push(("d", n(d as i128)));
            entries.push(("Q_equals_dG", J::B(log_ok)));
        }
        all_ok &= ok;
        entries.push(("fixture_ok", J::B(ok)));
        fx_out.push(obj(entries));
    }

    // Self-tests of the protocol S_3 identity on group points.
    let nu_p = |p: u64| F { p }.nonresidue();
    let mut selftests = Vec::new();
    for fx in all() {
        let curve = fx.curve();
        let nu = nu_p(fx.p);
        let pts: Vec<Pt> = if fx.toy { curve.all_points() } else { ladder_point_sample(&curve, fx.gen_pt(), 40) };
        let (checked, ok) = s3_identity(&curve, nu, &pts);
        all_ok &= checked == ok;
        selftests.push(obj(vec![
            ("id", s(fx.id)),
            ("nu", n(nu as i128)),
            ("points_used", n(pts.len() as i128)),
            ("S3_pairs_checked", n(checked as i128)),
            ("S3_roots_equal_x(P+-Q)", n(ok as i128)),
            ("mode", s(if fx.toy { "exhaustive_all_points" } else { "sample_G_multiples_1_to_40" })),
        ]));
    }
    let sha_ok = hex(&sha256(b"abc")) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
    let master_ok = hex(&master_seed()) == "85b1e2a3c3a82d1bcacf901ddfda7e346677840ec9f37e8a4dc62ba2561db4f6";
    all_ok &= sha_ok && master_ok;
    obj(vec![
        ("schema", s("amadori-l4/validate/v1")),
        ("sha256_abc_vector_ok", J::B(sha_ok)),
        ("master_seed_matches_SEED_MANIFEST", J::B(master_ok)),
        ("fixtures", arr(fx_out)),
        ("S3_identity_selftests", arr(selftests)),
        ("all_ok", J::B(all_ok)),
    ])
}

// ---------- manifest ----------

pub fn manifest() -> J {
    let mut src = Vec::new();
    let mut names: Vec<String> = std::fs::read_dir(format!("{}/src", RUN_DIR))
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
        .filter(|n| n.ends_with(".rs"))
        .collect();
    names.sort();
    for nm in &names {
        let (h, len) = read_hash(&format!("{}/src/{}", RUN_DIR, nm));
        src.push(obj(vec![("path", s(&format!("src/{}", nm))), ("sha256", s(&h)), ("bytes", n(len as i128))]));
    }
    let (ch, _) = read_hash(&format!("{}/Cargo.toml", RUN_DIR));
    let protocol = read_hash(&format!("{}/experiments/EXP-AMO-L4-PROTOCOL.md", STUDY));
    let experiments = read_hash(&format!("{}/EXPERIMENTS.md", STUDY));
    let seeds = read_hash(&format!("{}/SEED_MANIFEST.json", STUDY));
    let seeds_sha_file = std::fs::read_to_string(format!("{}/SEED_MANIFEST.sha256", STUDY)).unwrap_or_default();
    let exe = std::env::current_exe().unwrap();
    let (exe_h, _) = read_hash(exe.to_str().unwrap());
    obj(vec![
        ("schema", s("amadori-l4/manifest/v1")),
        ("crate", s("amadori_l4 (zero-dependency, standalone)")),
        ("cargo_toml_sha256", s(&ch)),
        ("source_files", arr(src)),
        ("protocol", obj(vec![("path", s("EXP-AMO-L4-PROTOCOL.md")), ("sha256", s(&protocol.0))])),
        ("experiments_md", obj(vec![("path", s("EXPERIMENTS.md")), ("sha256", s(&experiments.0))])),
        ("seed_manifest", obj(vec![("path", s("SEED_MANIFEST.json")), ("sha256", s(&seeds.0)), ("sha256_file_recorded", s(seeds_sha_file.split_whitespace().next().unwrap_or("")))])),
        ("binary_sha256", s(&exe_h)),
        ("master_seed_hex", s(&hex(&master_seed()))),
        ("domain", s(crate::rng::DOMAIN)),
        ("master_derivation", s(crate::rng::MASTER_DERIVATION)),
        ("extension_phases_not_in_manifest", arr(vec![s("rho-partition"), s("rho-start")])),
    ])
}

// ---------- stage 1: toy exactness ----------

fn synthetic_controls(curve: &Curve, nu: u64) -> J {
    let f = curve.f;
    let p = f.p;
    let mut counts = [0u64; 3];
    let mut first: [Option<(u64, u64, Roots)>; 3] = [None, None, None];
    for x1 in 0..p {
        for x2 in x1 + 1..p {
            let rt = pair_roots(&f, nu, curve.a, curve.b, x1, x2);
            let idx = match rt.kind {
                Kind::TwoFp => 0,
                Kind::Irreducible => 1,
                Kind::Double => 2,
            };
            counts[idx] += 1;
            if first[idx].is_none() {
                first[idx] = Some((x1, x2, rt));
            }
        }
    }
    let mut out = Vec::new();
    let labels = ["two_Fp_roots", "irreducible_Fp2_roots", "discriminant_zero"];
    for idx in 0..3 {
        let Some((x1, x2, rt)) = first[idx].clone() else {
            out.push(obj(vec![
                ("class", s(labels[idx])),
                ("pairs_in_class_over_all_x1<x2", n(counts[idx] as i128)),
                ("present", J::B(false)),
            ]));
            continue;
        };
        let c = s3_coeffs(&f, curve.a, curve.b, x1, x2);
        let mut verified = true;
        for k in &rt.keys {
            let y = (k.1, k.2);
            let val = e2_eval(&f, nu, c, y);
            if val != (0, 0) {
                verified = false;
            }
        }
        out.push(obj(vec![
            ("class", s(labels[idx])),
            ("pairs_in_class_over_all_x1<x2", n(counts[idx] as i128)),
            ("example_x1", n(x1 as i128)),
            ("example_x2", n(x2 as i128)),
            ("kind", s(kind_name(rt.kind))),
            ("discriminant", n(rt.disc as i128)),
            ("roots_emitted", arr(rt.keys.iter().map(key_json).collect())),
            ("roots_emitted_count", n(rt.keys.len() as i128)),
            ("roots_satisfy_S3_in_Fp2", J::B(verified)),
        ]));
    }
    // Discriminant zero needs x1 or x2 to be a 2-torsion x-coordinate. The fixture curves have
    // odd prime order, so no such pair exists over F_p on the fixture curve; the control is
    // built on an auxiliary curve y^2 = x^3 + a x + b' with b' = -(1 + a) so that x = 1 is a root.
    let aux = if first[2].is_none() {
        let aux_b = f.neg(f.add(1, curve.a));
        let aux_curve = Curve { f, a: curve.a, b: aux_b };
        let mut found: Option<(u64, u64, Roots)> = None;
        for x2 in 2..p {
            let rt = pair_roots(&f, nu, aux_curve.a, aux_curve.b, 1, x2);
            if rt.kind == Kind::Double {
                found = Some((1, x2, rt));
                break;
            }
        }
        found.map(|(x1, x2, rt)| {
            let c = s3_coeffs(&f, aux_curve.a, aux_curve.b, x1, x2);
            let verified = rt.keys.iter().all(|k| e2_eval(&f, nu, c, (k.1, k.2)) == (0, 0));
            obj(vec![
                ("auxiliary_curve_b", n(aux_curve.b as i128)),
                ("auxiliary_curve_a", n(aux_curve.a as i128)),
                ("example_x1", n(x1 as i128)),
                ("example_x2", n(x2 as i128)),
                ("kind", s(kind_name(rt.kind))),
                ("roots_emitted", arr(rt.keys.iter().map(key_json).collect())),
                ("roots_satisfy_S3_in_Fp2", J::B(verified)),
            ])
        })
    } else {
        None
    };
    let all_present = counts[..2].iter().all(|&c| c > 0);
    obj(vec![
        ("controls", arr(out)),
        ("two_Fp_and_irreducible_classes_present", J::B(all_present)),
        ("discriminant_zero_on_fixture_curve", J::B(first[2].is_some())),
        ("discriminant_zero_auxiliary_control", aux.unwrap_or(J::Null)),
        ("discriminant_zero_note", s("fixture curves have odd prime order (no 2-torsion), so Delta=0 pairs do not occur over F_p on E; control moved to an auxiliary curve over the same field")),
    ])
}

fn compare_case(
    fx: &Fixture,
    curve: &Curve,
    nu: u64,
    base: &[Lbl],
    d_truth: u64,
    case: &str,
    expect: Option<Plant>,
    planted_t: [usize; 4],
) -> (J, bool) {
    let f = curve.f;
    let (a, b) = (curve.a, curve.b);
    let r = fx.r;
    let parts: [Vec<usize>; 4] = [(0..4).collect(), (4..8).collect(), (8..12).collect(), (12..16).collect()];

    // (1) pair-level root parity against group-only sums
    let mut parity_pairs = 0usize;
    let mut parity_ok = 0usize;
    let mut kind_counts = [0usize; 3];
    for &(ref left, ref right) in &[(&parts[0], &parts[1]), (&parts[2], &parts[3])] {
        for &i in left.iter() {
            for &j in right.iter() {
                let rt = pair_roots(&f, nu, a, b, base[i].x, base[j].x);
                kind_counts[match rt.kind {
                    Kind::TwoFp => 0,
                    Kind::Irreducible => 1,
                    Kind::Double => 2,
                }] += 1;
                parity_pairs += 1;
                if rt.keys == expected_pair_keys(curve, base[i].pt, base[j].pt) {
                    parity_ok += 1;
                }
            }
        }
    }

    // (2) pair-root hash join and (3) exhaustive affine oracle, both charged
    let c0 = snap();
    let jo = join(curve, nu, base, &parts, r);
    let join_cost = since(&c0);
    let c1 = snap();
    let orc = oracle(curve, base, &parts, r);
    let oracle_cost = since(&c1);

    let jset: BTreeSet<([usize; 4], [i8; 4])> = jo.relations.iter().map(|x| (x.tuple, x.eps)).collect();
    let oset: BTreeSet<([usize; 4], [i8; 4])> = orc.iter().map(|x| (x.tuple, x.eps)).collect();
    let rel_mismatch = jset.symmetric_difference(&oset).count();

    let mut okeys: BTreeSet<Key> = BTreeSet::new();
    for rel in &orc {
        let p1 = base[rel.tuple[0]].pt;
        let p2 = base[rel.tuple[1]].pt;
        let t1 = if rel.eps[0] == 1 { p1 } else { curve.neg(p1) };
        let t2 = if rel.eps[1] == 1 { p2 } else { curve.neg(p2) };
        okeys.insert((1u8, xof(curve.add(t1, t2)), 0u64));
    }
    let key_mismatch = jo.matched_keys.symmetric_difference(&okeys).count();

    // (4) exact S_3 common-root (resultant) test over the 256 cross tuples
    let oracle_tuples: BTreeSet<[usize; 4]> = orc.iter().map(|x| x.tuple).collect();
    let mut res_zero = 0usize;
    let mut res_mismatch = 0usize;
    let mut res_rows = Vec::new();
    for &i1 in &parts[0] {
        for &i2 in &parts[1] {
            for &i3 in &parts[2] {
                for &i4 in &parts[3] {
                    let c1 = s3_coeffs(&f, a, b, base[i1].x, base[i2].x);
                    let c2 = s3_coeffs(&f, a, b, base[i3].x, base[i4].x);
                    let z = resultant_zero(&f, c1, c2);
                    let has = oracle_tuples.contains(&[i1, i2, i3, i4]);
                    if z {
                        res_zero += 1;
                    }
                    if z != has {
                        res_mismatch += 1;
                    }
                    res_rows.push(z);
                }
            }
        }
    }

    // informative recovery and label checks
    let inf: Vec<&Relation> = jo.relations.iter().filter(|x| x.informative).collect();
    let zero_label = jo.relations.iter().filter(|x| !x.informative).count();
    let d_match = inf.iter().filter(|x| x.d == Some(d_truth % r)).count();
    let exp_ok = match expect {
        None => true,
        Some(Plant::Informative) => jo
            .relations
            .iter()
            .any(|x| x.tuple == planted_t && x.eps == [1; 4] && x.informative && x.d == Some(d_truth)),
        Some(Plant::ZeroLabel) => jo
            .relations
            .iter()
            .any(|x| x.tuple == planted_t && x.eps == [1; 4] && !x.informative),
        Some(Plant::NearMiss) => !jo.relations.iter().any(|x| x.tuple == planted_t) && !orc.iter().any(|x| x.tuple == planted_t),
    };

    let mut per_sign = [0usize; 8];
    for rel in &orc {
        for (m, e) in sign_patterns().iter().enumerate() {
            if *e == rel.eps {
                per_sign[m] += 1;
            }
        }
    }

    let pass = rel_mismatch == 0
        && key_mismatch == 0
        && res_mismatch == 0
        && parity_ok == parity_pairs
        && d_match == inf.len()
        && exp_ok;

    let base_json = arr(base
        .iter()
        .enumerate()
        .map(|(i, l)| {
            let (x, y) = match l.pt {
                Pt::A(x, y) => (x, y),
                Pt::O => (0, 0),
            };
            obj(vec![
                ("idx", n(i as i128)),
                ("x", n(x as i128)),
                ("y", n(y as i128)),
                ("u", n(l.u as i128)),
                ("v", n(l.v as i128)),
            ])
        })
        .collect());
    let rel_json = arr(jo
        .relations
        .iter()
        .map(|x| {
            obj(vec![
                ("tuple", arr(x.tuple.iter().map(|&t| n(t as i128)).collect())),
                ("signs", arr(x.eps.iter().map(|&e| n(e as i128)).collect())),
                ("A", n(x.a as i128)),
                ("B", n(x.b as i128)),
                ("informative", J::B(x.informative)),
                ("d", match x.d { Some(d) => n(d as i128), None => J::Null }),
            ])
        })
        .collect());
    let ok_json = obj(vec![
        ("case", s(case)),
        ("expectation", s(match expect { None => "none", Some(p) => p.name() })),
        ("expectation_met", J::B(exp_ok)),
        ("base_points", base_json),
        ("partitions", arr(vec![arr(vec![n(0), n(3)]), arr(vec![n(4), n(7)]), arr(vec![n(8), n(11)]), arr(vec![n(12), n(15)])])),
        ("pair_parity", obj(vec![
            ("pairs_checked", n(parity_pairs as i128)),
            ("pairs_equal_to_group_sums", n(parity_ok as i128)),
            ("kinds_two_Fp_Double_Irreducible", arr(kind_counts.iter().map(|&c| n(c as i128)).collect())),
        ])),
        ("join", obj(vec![
            ("table_entries_side34", n(jo.tab_side34 as i128)),
            ("root_keys_side12", n(jo.keys12 as i128)),
            ("matched_root_keys", n(jo.matched_keys.len() as i128)),
            ("candidate_tuples", n(jo.candidates as i128)),
            ("match_events", n(jo.match_events as i128)),
            ("tuples_checked_signs", n(jo.tuples_checked as i128)),
            ("relations_accepted", n(jo.relations.len() as i128)),
            ("table_cost", counts_json(&jo.table_cost)),
            ("check_cost", counts_json(&jo.check_cost)),
            ("total_cost", counts_json(&join_cost)),
        ])),
        ("oracle", obj(vec![
            ("cross_tuples", n(256)),
            ("sign_checks", n(2048)),
            ("relations", n(orc.len() as i128)),
            ("relations_per_sign_pattern", arr(per_sign.iter().map(|&c| n(c as i128)).collect())),
            ("cost", counts_json(&oracle_cost)),
        ])),
        ("resultant_test", obj(vec![
            ("cross_tuples", n(256)),
            ("resultant_zero_tuples", n(res_zero as i128)),
            ("mismatches_vs_oracle_tuple_set", n(res_mismatch as i128)),
        ])),
        ("comparison", obj(vec![
            ("relation_set_symmetric_difference", n(rel_mismatch as i128)),
            ("root_key_symmetric_difference", n(key_mismatch as i128)),
            ("informative_relations", n(inf.len() as i128)),
            ("zero_label_relations_uninformative", n(zero_label as i128)),
            ("informative_d_equal_truth", n(d_match as i128)),
        ])),
        ("relations", rel_json),
        ("pass", J::B(pass)),
    ]);
    let _ = res_rows;
    (ok_json, pass)
}

pub fn stage1() -> J {
    let mut fixtures_out = Vec::new();
    let mut all_pass = true;
    for fx in all().into_iter().filter(|f| f.toy) {
        let curve = fx.curve();
        let nu = curve.f.nonresidue();
        let g = fx.gen_pt();
        let q = Pt::A(fx.q_pub.unwrap().0, fx.q_pub.unwrap().1);
        let d = match fx.public_log {
            Some(d) => d,
            None => (1..fx.r).find(|&d| curve.mul(d, g) == q).unwrap(),
        };
        let synth = synthetic_controls(&curve, nu);
        let mut seeds = Vec::new();
        for rep in 0..3u8 {
            let base0 = draw_base(&curve, g, q, fx.r, fx.id, rep, 0, 16);
            let mut cases = Vec::new();
            let (main_json, main_pass) = compare_case(&fx, &curve, nu, &base0.pts, d, "main", None, [0, 4, 8, 12]);
            all_pass &= main_pass;
            cases.push(main_json);
            for mode in [Plant::Informative, Plant::ZeroLabel, Plant::NearMiss] {
                let mut built = None;
                let mut last_err = String::new();
                for j in 0..4usize {
                    let src = [j, 4 + j, 8 + j];
                    let mut pts = base0.pts.clone();
                    match plant(&curve, g, q, fx.r, &mut pts, src, 12 + j, mode, d) {
                        Ok(()) => {
                            built = Some((pts, [j, 4 + j, 8 + j, 12 + j]));
                            break;
                        }
                        Err(e) => last_err = e,
                    }
                }
                match built {
                    Some((pts, tup)) => {
                        let (cj, cp) = compare_case(&fx, &curve, nu, &pts, d, mode.name(), Some(mode), tup);
                        all_pass &= cp;
                        cases.push(cj);
                    }
                    None => {
                        all_pass = false;
                        cases.push(obj(vec![("case", s(mode.name())), ("not_built", s(&last_err))]));
                    }
                }
            }
            seeds.push(obj(vec![
                ("replicate", n(rep as i128)),
                ("base_draws", n(base0.draws as i128)),
                ("base_rejects_duplicate_x", n(base0.rej_dup as i128)),
                ("base_rejects_infinity", n(base0.rej_inf as i128)),
                ("base_rejects_uniform_stream", n(base0.rej_uniform as i128)),
                ("cases", arr(cases)),
            ]));
        }
        fixtures_out.push(obj(vec![
            ("id", s(fx.id)),
            ("p", n(fx.p as i128)),
            ("r", n(fx.r as i128)),
            ("nu", n(nu as i128)),
            ("d_truth_public", n(d as i128)),
            ("synthetic_root_controls", synth),
            ("seeds", arr(seeds)),
        ]));
    }
    obj(vec![
        ("schema", s("amadori-l4/stage1/v1")),
        ("fixtures", arr(fixtures_out)),
        ("all_stage1_cases_pass", J::B(all_pass)),
    ])
}

// ---------- stage 2: ladder ----------

pub fn ladder_s(r: u64) -> usize {
    let target = 3u128 * r as u128;
    let mut s: u128 = 1;
    while s * s * s * s < target {
        s += 1;
    }
    (((s + 3) / 4) * 4) as usize
}

pub fn parts_for(profile: &str, s: usize) -> Result<[Vec<usize>; 4], String> {
    let sizes: [usize; 4] = match profile {
        "balanced" => {
            if s % 4 != 0 {
                return Err("s not multiple of 4".into());
            }
            [s / 4; 4]
        }
        "unequal" => {
            let w = [4usize, 2, 1, 1];
            let mut sz = [0usize; 4];
            for i in 0..4 {
                sz[i] = s * w[i] / 8;
            }
            let used: usize = sz.iter().sum();
            let rem = s - used;
            for k in 0..rem {
                sz[k % 4] += 1;
            }
            sz
        }
        _ => return Err("unknown profile".into()),
    };
    if sizes.iter().any(|&x| x == 0) {
        return Err("empty part".into());
    }
    let mut out: [Vec<usize>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut start = 0usize;
    for i in 0..4 {
        out[i] = (start..start + sizes[i]).collect();
        start += sizes[i];
    }
    Ok(out)
}

#[derive(Clone, Copy)]
pub struct Ledger {
    pub setup: Counts,
    pub base: Counts,
    pub solve: Counts,
    pub check: Counts,
    pub fin: Counts,
}

impl Ledger {
    pub fn new() -> Ledger {
        Ledger { setup: [0; NCLASS], base: [0; NCLASS], solve: [0; NCLASS], check: [0; NCLASS], fin: [0; NCLASS] }
    }

    pub fn total(&self) -> Counts {
        let mut t = [0u64; NCLASS];
        for seg in [&self.setup, &self.base, &self.solve, &self.check, &self.fin] {
            add_counts(&mut t, seg);
        }
        t
    }

    fn json(&self) -> J {
        obj(vec![
            ("setup", counts_json(&self.setup)),
            ("base_draws", counts_json(&self.base)),
            ("solve_tables_or_walk", counts_json(&self.solve)),
            ("sign_checks", counts_json(&self.check)),
            ("final_checks", counts_json(&self.fin)),
            ("total", counts_json(&self.total())),
        ])
    }
}

fn replay_ok(curve: &Curve, pts: &[Lbl], rel: &Relation, r: u64) -> bool {
    let mut acc = Pt::O;
    for k in 0..4 {
        let p = pts[rel.tuple[k]].pt;
        let t = if rel.eps[k] == 1 { p } else { curve.neg(p) };
        acc = curve.add(acc, t);
    }
    if acc != Pt::O {
        return false;
    }
    let (a, b) = label_sums(pts, rel.tuple, rel.eps, r);
    let d = rel.d.unwrap();
    ladd(a, lmul(b, d, r), r) == 0
}

struct Ctx<'a> {
    fx: &'a Fixture,
    rep: u8,
    curve: &'a Curve,
    nu: u64,
    g: Pt,
    q: Pt,
    r: u64,
    s: usize,
}

fn run_profile(ctx: &Ctx, profile: &str, nu_cost: &Counts, d_truth: u64, cache: &mut Vec<BaseAttempt>) -> (J, Ledger, Option<u64>) {
    let parts = match parts_for(profile, ctx.s) {
        Ok(p) => p,
        Err(e) => return (obj(vec![("error", s(&e))]), Ledger::new(), None),
    };
    let mut led = Ledger::new();
    add_counts(&mut led.setup, nu_cost);
    let sizes: Vec<usize> = parts.iter().map(|v| v.len()).collect();
    let mut tab_max = 0usize;
    let mut attempts = 0u32;
    let (mut rel_total, mut inf_total, mut zero_total, mut cand_total, mut ev_total) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut found: Option<u64> = None;
    let mut status = "capped";
    let mut found_at: Option<u32> = None;
    let mut consumed_draws = 0u64;
    let mut consumed_rej = (0u64, 0u64, 0u64);
    for k in 0..64u32 {
        if cache.len() <= k as usize {
            let ba = draw_base(ctx.curve, ctx.g, ctx.q, ctx.r, ctx.fx.id, ctx.rep, k, ctx.s);
            cache.push(ba);
        }
        let ba = cache[k as usize].clone();
        add_counts(&mut led.base, &ba.cost);
        attempts += 1;
        consumed_draws += ba.draws;
        consumed_rej.0 += ba.rej_dup;
        consumed_rej.1 += ba.rej_inf;
        consumed_rej.2 += ba.rej_uniform;
        let jo = join(ctx.curve, ctx.nu, &ba.pts, &parts, ctx.r);
        add_counts(&mut led.solve, &jo.table_cost);
        add_counts(&mut led.check, &jo.check_cost);
        tab_max = tab_max.max(jo.tab_side34);
        rel_total += jo.relations.len();
        inf_total += jo.relations.iter().filter(|x| x.informative).count();
        zero_total += jo.relations.iter().filter(|x| !x.informative).count();
        cand_total += jo.candidates;
        ev_total += jo.match_events;
        if let Some(rel) = jo.relations.iter().find(|x| x.informative).cloned() {
            let c0 = snap();
            let d = rel.d.unwrap();
            let verified = ctx.curve.mul(d, ctx.g) == ctx.q;
            let replay = replay_ok(ctx.curve, &ba.pts, &rel, ctx.r);
            add_counts(&mut led.fin, &since(&c0));
            if verified && replay {
                found = Some(d);
                status = "complete";
                found_at = Some(k);
            } else {
                status = "error";
            }
            break;
        }
    }
    let recovered_ok = found.map(|d| d % ctx.r == d_truth % ctx.r);
    let j = obj(vec![
        ("profile", s(profile)),
        ("s", n(ctx.s as i128)),
        ("part_sizes", arr(sizes.iter().map(|&x| n(x as i128)).collect())),
        ("status", s(status)),
        ("attempts_run", n(attempts as i128)),
        ("cap_base_attempts", n(64)),
        ("found_at_attempt", match found_at { Some(k) => n(k as i128), None => J::Null }),
        ("base_draws_consumed", n(consumed_draws as i128)),
        ("base_rejects_dup_inf_uniform", arr(vec![n(consumed_rej.0 as i128), n(consumed_rej.1 as i128), n(consumed_rej.2 as i128)])),
        ("table_entries_side34_max", n(tab_max as i128)),
        ("relations_accepted_total", n(rel_total as i128)),
        ("informative_total", n(inf_total as i128)),
        ("zero_label_total", n(zero_total as i128)),
        ("candidate_tuples_total", n(cand_total as i128)),
        ("match_events_total", n(ev_total as i128)),
        ("recovered_d", match found { Some(d) => n(d as i128), None => J::Null }),
        ("recovered_equals_evaluator_d", match recovered_ok { Some(b) => J::B(b), None => J::Null }),
        ("ledger", led.json()),
    ]);
    (j, led, found)
}

fn run_rho(ctx: &Ctx, d_truth: u64) -> (J, Ledger, Option<u64>) {
    let mut led = Ledger::new();
    let c0 = snap();
    let mut ps = child(ctx.fx.id, ctx.rep, "rho-partition", 0);
    let mut parts: Vec<(u64, u64, Pt)> = Vec::new();
    for _ in 0..16 {
        let (al, _) = ps.below(ctx.r);
        let (be, _) = ps.below(ctx.r);
        let rp = ctx.curve.add(ctx.curve.mul(al, ctx.g), ctx.curve.mul(be, ctx.q));
        parts.push((al, be, rp));
    }
    led.setup = since(&c0);
    let mut st = child(ctx.fx.id, ctx.rep, "rho-start", 0);
    let starts: Vec<(u64, u64)> = (0..64).map(|_| (st.below(ctx.r).0, st.below(ctx.r).0)).collect();
    let sqrt_r = (ctx.r as f64).sqrt().ceil() as u64;
    let step_cap = 20 * sqrt_r + 1000;
    let c1 = snap();
    let out = rho_solve(ctx.curve, ctx.g, ctx.q, ctx.r, &parts, &starts, step_cap);
    led.solve = since(&c1);
    let mut found = None;
    let mut verified = None;
    if let Some(d) = out.d {
        let c2 = snap();
        verified = Some(ctx.curve.mul(d, ctx.g) == ctx.q);
        led.fin = since(&c2);
        found = Some(d);
    }
    let j = obj(vec![
        ("starts_used", n(out.starts as i128)),
        ("start_cap", n(64)),
        ("steps", n(out.steps as i128)),
        ("collisions", n(out.collisions as i128)),
        ("sign_collisions_P_eq_minus_Q", n(out.sign_collisions as i128)),
        ("degenerate_restarts", n(out.degenerate as i128)),
        ("step_cap_per_start", n(step_cap as i128)),
        ("capped", J::B(out.capped)),
        ("status", s(if found.is_some() { "complete" } else { "capped" })),
        ("recovered_d", match found { Some(d) => n(d as i128), None => J::Null }),
        ("verified_dG_eq_Q", match verified { Some(b) => J::B(b), None => J::Null }),
        ("recovered_equals_evaluator_d", match found { Some(d) => J::B(d == d_truth % ctx.r), None => J::Null }),
        ("ledger", led.json()),
    ]);
    (j, led, found)
}

fn ratio_str(a: u64, b: u64) -> String {
    if b == 0 {
        "inf".into()
    } else {
        format!("{:.4}", a as f64 / b as f64)
    }
}

fn group_sum(c: &Counts) -> u64 {
    c[GADD] + c[GDBL] + c[NEG]
}

fn mulsq(c: &Counts) -> u64 {
    c[MUL] + c[SQ]
}

pub fn stage2() -> J {
    let mut evaluator = Vec::new();
    let mut reps_out = Vec::new();
    // rows: (fixture, p, rep, profile-or-rho, mulsq, group)
    let mut rows: Vec<(String, f64, u8, &'static str, u64, u64)> = Vec::new();
    let mut fixture_status: Vec<(String, u8, String, String, String)> = Vec::new();
    for fx in all().into_iter().filter(|f| !f.toy) {
        let curve = fx.curve();
        let c_nu = snap();
        let nu = curve.f.nonresidue();
        let nu_cost = since(&c_nu);
        let g = fx.gen_pt();
        let s_size = ladder_s(fx.r);
        for rep in 0..3u8 {
            let (d, digest) = target_d(fx.id, rep, fx.r);
            let c_eval = snap();
            let q = curve.mul(d, g);
            let eval_cost = since(&c_eval);
            let qc = match q {
                Pt::A(x, y) => (x, y),
                Pt::O => panic!("target at infinity"),
            };
            evaluator.push(obj(vec![
                ("fixture", s(fx.id)),
                ("replicate", n(rep as i128)),
                ("derivation", s("d = 1 + (be_u64(SHA256(child(target-selection,0))[0..8]) mod (r-1)))")),
                ("target_digest_sha256", s(&hex(&digest))),
                ("d_evaluator_custody", n(d as i128)),
                ("Q_public", arr(vec![n(qc.0 as i128), n(qc.1 as i128)])),
                ("evaluator_Q_cost", counts_json(&eval_cost)),
            ]));
            let ctx = Ctx { fx: &fx, rep, curve: &curve, nu, g, q, r: fx.r, s: s_size };
            let mut cache: Vec<BaseAttempt> = Vec::new();
            let (bal_json, bal_led, bal_found) = run_profile(&ctx, "balanced", &nu_cost, d, &mut cache);
            let (unq_json, unq_led, unq_found) = run_profile(&ctx, "unequal", &nu_cost, d, &mut cache);
            let (rho_json, rho_led, rho_found) = run_rho(&ctx, d);

            // planted controls (balanced partition), not part of the primary ledger
            let parts = parts_for("balanced", s_size).unwrap();
            let src = [parts[0][0], parts[1][0], parts[2][0]];
            let rep_idx = parts[3][0];
            let tup = [src[0], src[1], src[2], rep_idx];
            let mut ctl = Vec::new();
            for mode in [Plant::Informative, Plant::NearMiss] {
                let mut pts = cache[0].pts.clone();
                match plant(&curve, g, q, fx.r, &mut pts, src, rep_idx, mode, d) {
                    Ok(()) => {
                        let jo = join(&curve, nu, &pts, &parts, fx.r);
                        let ok = match mode {
                            Plant::Informative => jo.relations.iter().any(|x| x.tuple == tup && x.eps == [1; 4] && x.informative && x.d == Some(d)),
                            _ => !jo.relations.iter().any(|x| x.tuple == tup),
                        };
                        ctl.push(obj(vec![("control", s(mode.name())), ("built", J::B(true)), ("met", J::B(ok))]));
                    }
                    Err(e) => ctl.push(obj(vec![("control", s(mode.name())), ("built", J::B(false)), ("reason", s(&e))])),
                }
            }

            let bal_t = bal_led.total();
            let unq_t = unq_led.total();
            let rho_t = rho_led.total();
            let ratios = obj(vec![
                ("balanced_over_rho_field_mulsq", s(&ratio_str(mulsq(&bal_t), mulsq(&rho_t)))),
                ("unequal_over_rho_field_mulsq", s(&ratio_str(mulsq(&unq_t), mulsq(&rho_t)))),
                ("balanced_over_rho_group_ops", s(&ratio_str(group_sum(&bal_t), group_sum(&rho_t)))),
                ("unequal_over_rho_group_ops", s(&ratio_str(group_sum(&unq_t), group_sum(&rho_t)))),
                ("note", s("per-class ratios only; no cross-unit conversion is applied")),
            ]);
            rows.push((fx.id.to_string(), fx.p as f64, rep, "balanced", mulsq(&bal_t), group_sum(&bal_t)));
            rows.push((fx.id.to_string(), fx.p as f64, rep, "unequal", mulsq(&unq_t), group_sum(&unq_t)));
            rows.push((fx.id.to_string(), fx.p as f64, rep, "rho", mulsq(&rho_t), group_sum(&rho_t)));
            fixture_status.push((
                fx.id.to_string(),
                rep,
                format!("{:?}", bal_found.is_some()),
                format!("{:?}", unq_found.is_some()),
                format!("{:?}", rho_found.is_some()),
            ));
            reps_out.push(obj(vec![
                ("fixture", s(fx.id)),
                ("p", n(fx.p as i128)),
                ("r", n(fx.r as i128)),
                ("s", n(s_size as i128)),
                ("replicate", n(rep as i128)),
                ("solver_inputs", s("curve (a,b,p), G, Q, r only; d withheld until post-solve comparison")),
                ("balanced", bal_json),
                ("unequal", unq_json),
                ("rho_matched_negation_folded", rho_json),
                ("planted_controls_balanced", arr(ctl)),
                ("ratios", ratios),
                ("balanced_recovered_correct", J::B(bal_found.map(|x| x % fx.r == d % fx.r).unwrap_or(false))),
                ("unequal_recovered_correct", J::B(unq_found.map(|x| x % fx.r == d % fx.r).unwrap_or(false))),
                ("rho_recovered_correct", J::B(rho_found.map(|x| x % fx.r == d % fx.r).unwrap_or(false))),
            ]));
        }
    }
    // three-point log-log OLS slope of cost against p, per replicate and profile
    let mut slope_json = Vec::new();
    for prof in ["balanced", "unequal", "rho"] {
        for metric in ["mulsq", "group"] {
            let mut per_rep = Vec::new();
            for rep in 0..3u8 {
                let pts: Vec<(f64, f64)> = rows
                    .iter()
                    .filter(|r| r.3 == prof && r.2 == rep)
                    .map(|r| {
                        let c = if metric == "mulsq" { r.4 } else { r.5 };
                        (r.1.ln(), (c.max(1) as f64).ln())
                    })
                    .collect();
                let m = pts.len() as f64;
                let mx = pts.iter().map(|p| p.0).sum::<f64>() / m;
                let my = pts.iter().map(|p| p.1).sum::<f64>() / m;
                let sxy: f64 = pts.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum();
                let sxx: f64 = pts.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum();
                let slope = sxy / sxx;
                per_rep.push(slope);
            }
            let mean = per_rep.iter().sum::<f64>() / per_rep.len() as f64;
            let sd = (per_rep.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (per_rep.len() as f64 - 1.0)).sqrt();
            slope_json.push(obj(vec![
                ("profile", s(prof)),
                ("metric", s(metric)),
                ("per_replicate_slope", arr(per_rep.iter().map(|x| s(&format!("{:.4}", x))).collect())),
                ("mean", s(&format!("{:.4}", mean))),
                ("sd_across_replicates", s(&format!("{:.4}", sd))),
                ("fit_points", n(3)),
                ("caveat", s("three rungs only; exponent-like descriptive fit, not a claim")),
            ]));
        }
    }
    let _ = fixture_status;
    obj(vec![
        ("schema", s("amadori-l4/stage2/v1")),
        ("panel", s("P_ladder: T16,T20,P24a; 3 replicates; profiles balanced and unequal; cap 64 base attempts")),
        ("counter_classes", arr(CLASS_NAMES.iter().map(|c| s(c)).collect())),
        ("cases", arr(reps_out)),
        ("log_log_slopes", arr(slope_json)),
        ("evaluator_targets", arr(evaluator)),
    ])
}
