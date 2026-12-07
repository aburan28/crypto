//! `g3chi18 summarize DATA_DIR`: the frozen analysis of PROTOCOL.md, natively.
//! Reads data/main_p*_s*.jsonl and data/control_p*_s*.jsonl; prints summary JSON.

use crate::ff::legendre;
use crate::json::{self, J};
use std::collections::BTreeMap;

pub const MAIN_SEED: i64 = 20261204;
pub const AA_SEED: i64 = 20261205;
pub const SCALES: [(&str, [u64; 4]); 3] = [("S1", [97, 107, 101, 103]), ("S2", [241, 251, 229, 239]), ("S3", [457, 499, 509, 503])];
const REF_LO: f64 = 0.727;
const REF_HI: f64 = 0.786;

pub fn wilson(x: usize, n: usize) -> (f64, f64, f64) {
    if n == 0 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let z = 1.96f64;
    let (xf, nf) = (x as f64, n as f64);
    let ph = xf / nf;
    let den = 1.0 + z * z / nf;
    let c = (ph + z * z / (2.0 * nf)) / den;
    let h = z * (ph * (1.0 - ph) / nf + z * z / (4.0 * nf * nf)).sqrt() / den;
    (ph, c - h, c + h)
}

#[derive(Default, Clone)]
pub struct Tally {
    pub jac: usize,
    pub twist: usize,
    pub degen: usize,
    pub curves: usize,
    pub covered: usize,
    pub t2: [[usize; 2]; 2], // [L0 jac?][L1 jac?] for curves with both non-degenerate
    pub both_nondeg: usize,
}

impl Tally {
    fn add(&mut self, o: &Tally) {
        self.jac += o.jac;
        self.twist += o.twist;
        self.degen += o.degen;
        self.curves += o.curves;
        self.covered += o.covered;
        self.both_nondeg += o.both_nondeg;
        for a in 0..2 {
            for b in 0..2 {
                self.t2[a][b] += o.t2[a][b];
            }
        }
    }
    fn json(&self) -> String {
        let r = wilson(self.jac, self.jac + self.twist);
        let c = wilson(self.covered, self.curves);
        let to = wilson(self.curves - self.covered, self.curves);
        let indep = 1.0 - (1.0 - r.0).powi(2);
        format!(
            "{{\"curves\":{},\"codomains\":{},\"jacobian\":{},\"twist\":{},\"degenerate\":{},\"r\":[{:.4},{:.4},{:.4}],\"coverage\":[{:.4},{:.4},{:.4}],\"twist_only\":[{:.4},{:.4},{:.4}],\"covered\":{},\"twist_only_n\":{},\"indep_prediction\":{:.4},\"table_both_nondeg\":{{\"n\":{},\"jj\":{},\"jt\":{},\"tj\":{},\"tt\":{}}}}}",
            self.curves,
            self.jac + self.twist + self.degen,
            self.jac,
            self.twist,
            self.degen,
            r.0, r.1, r.2,
            c.0, c.1, c.2,
            to.0, to.1, to.2,
            self.covered,
            self.curves - self.covered,
            indep,
            self.both_nondeg,
            self.t2[1][1], self.t2[1][0], self.t2[0][1], self.t2[0][0]
        )
    }
}

fn read(path: &std::path::Path) -> Vec<J> {
    std::fs::read_to_string(path).unwrap().lines().filter(|l| !l.trim().is_empty()).map(json::parse).collect()
}

pub fn summarize(dir: &str) {
    let mut per: BTreeMap<(i64, u64), Tally> = BTreeMap::new(); // (seed, p)
    let (mut g2_rows, mut g2_notfp, mut g2_checked, mut g2_inv_fail, mut g2_model_fail) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut rbins: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    let mut entries: Vec<_> = std::fs::read_dir(dir).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).collect();
    entries.sort();
    for path in entries.iter().filter(|p| p.file_name().unwrap().to_str().unwrap().starts_with("main_p")) {
        let rows = read(path);
        // group by curve
        let mut curves: BTreeMap<i64, Vec<&J>> = BTreeMap::new();
        for r in &rows {
            curves.entry(r.get("curve").unwrap().int()).or_default().push(r);
        }
        for (_c, rs) in curves {
            assert_eq!(rs.len(), 2, "two stable kernels per curve");
            let p = rs[0].get("p").unwrap().int() as u64;
            let seed = rs[0].get("seed").unwrap().int();
            let tal = per.entry((seed, p)).or_default();
            let mut labels = [0i64; 2];
            for r in &rs {
                g2_rows += 1;
                let li = r.get("L").unwrap().int() as usize;
                let evs = r.get("evals").unwrap().arr();
                let mut labs = Vec::new();
                for ev in evs {
                    match ev.get("val").unwrap().opt_int() {
                        None => g2_notfp += 1,
                        Some(_) => {}
                    }
                    let lab = ev.get("label").unwrap().opt_int().unwrap_or(99);
                    labs.push(lab);
                    if ev.get("inv_roots").is_some() {
                        g2_checked += 1;
                        let ok = ev.get("inv_roots").unwrap().boolean()
                            && ev.get("inv_zeta8").unwrap().boolean()
                            && ev.get("inv_sigma").unwrap().boolean()
                            && ev.get("formula2_val").unwrap().opt_int() == ev.get("val").unwrap().opt_int();
                        if !ok {
                            g2_inv_fail += 1;
                        }
                    }
                }
                if labs.len() == 2 && labs[0] != labs[1] {
                    g2_model_fail += 1;
                }
                labels[li] = labs[0];
                match labs[0] {
                    1 => tal.jac += 1,
                    -1 => tal.twist += 1,
                    _ => tal.degen += 1,
                }
                // exploratory r(N1) bins (main seed only)
                if seed == MAIN_SEED && (labs[0] == 1 || labs[0] == -1) {
                    let n1 = r.get("N1").unwrap().int() as f64;
                    let x = n1 / (2.0 * p as f64 + 2.0);
                    let b = ((x * 10.0).floor() as usize).min(9);
                    let e = rbins.entry(b).or_insert((0, 0));
                    e.1 += 1;
                    if labs[0] == 1 {
                        e.0 += 1;
                    }
                }
            }
            tal.curves += 1;
            if labels.iter().any(|&l| l == 1) {
                tal.covered += 1;
            }
            if labels.iter().all(|&l| l == 1 || l == -1) {
                tal.both_nondeg += 1;
                tal.t2[(labels[0] == 1) as usize][(labels[1] == 1) as usize] += 1;
            }
        }
    }
    // ---------------- control calibration
    let mut ctrl: BTreeMap<u64, (usize, usize, usize, usize)> = BTreeMap::new(); // agree, disagree, g3 fail, rows
    for path in entries.iter().filter(|p| p.file_name().unwrap().to_str().unwrap().starts_with("control_p")) {
        for r in read(path) {
            let p = r.get("p").unwrap().int() as u64;
            let e = ctrl.entry(p).or_insert((0, 0, 0, 0));
            e.3 += 1;
            if r.get("smith").is_some() {
                continue;
            }
            let vals: Vec<Option<i64>> = r.get("vals").unwrap().arr().iter().map(|x| x.opt_int()).collect();
            if vals[0] != vals[1] {
                e.2 += 1;
            }
            let nmaps = r.get("n_maps").unwrap().int();
            let syms: Vec<Vec<i64>> = r.get("smith_symbols").unwrap().arr().iter().map(|s| s.arr().iter().map(|x| x.int()).collect()).collect();
            if nmaps < 1 {
                continue;
            }
            let all: Vec<i64> = syms.iter().flatten().copied().collect();
            if all.is_empty() || syms.iter().any(|s| s.len() != 1) || all.iter().any(|&x| x != all[0]) {
                continue;
            }
            let Some(v) = vals[0] else { continue };
            if v == 0 {
                continue;
            }
            let c = r.get("c").unwrap().int();
            let pred = legendre(c, p) * legendre(v, p);
            if pred == all[0] {
                e.0 += 1;
            } else {
                e.1 += 1;
            }
        }
    }
    let mut calib: BTreeMap<u64, (i64, bool, bool)> = BTreeMap::new(); // kappa, pass, P0
    let mut ctrl_json = Vec::new();
    for (&p, &(a, d, g3, n)) in &ctrl {
        let pass = a + d >= 50 && (a == 0 || d == 0);
        let kappa = if d == 0 { 1 } else { -1 };
        let p0 = pass && kappa == legendre(-1, p);
        calib.insert(p, (kappa, pass, p0));
        ctrl_json.push(format!("\"{}\":{{\"rows\":{},\"compared\":{},\"agree\":{},\"disagree\":{},\"g3_fail\":{},\"kappa\":{},\"pass\":{},\"P0_kappa_eq_chi_minus1\":{}}}", p, n, a + d, a, d, g3, kappa, pass, p0));
    }
    // ---------------- per prime / scale / pooled (main seed), A/A
    let mut prime_json = Vec::new();
    let mut scale_json = Vec::new();
    let mut pooled = Tally::default();
    let mut decision_scale_outside = false;
    let mut p1_ok = true;
    for (name, ps) in SCALES {
        let mut st = Tally::default();
        for p in ps {
            if let Some(t) = per.get(&(MAIN_SEED, p)) {
                let cal = calib.get(&p).map(|c| c.1 && c.2).unwrap_or(false);
                prime_json.push(format!("\"{}\":{{\"calibrated\":{},\"stats\":{}}}", p, cal, t.json()));
                if t.jac == 0 || t.twist == 0 {
                    p1_ok = false;
                }
                if cal {
                    st.add(t);
                }
            }
        }
        let c = wilson(st.covered, st.curves);
        if c.2 < REF_LO || c.1 > REF_HI {
            decision_scale_outside = true;
        }
        let r = wilson(st.jac, st.jac + st.twist);
        if !(0.35..=0.65).contains(&r.0) {
            p1_ok = false;
        }
        scale_json.push(format!("\"{}\":{}", name, st.json()));
        pooled.add(&st);
    }
    let pc = wilson(pooled.covered, pooled.curves);
    let overlaps = pc.2 >= REF_LO && pc.1 <= REF_HI;
    let decision = if overlaps && !decision_scale_outside {
        "persists"
    } else if pc.2 < REF_LO {
        "drops"
    } else if pc.1 > REF_HI {
        "rises"
    } else {
        "mixed"
    };
    let mut aa_json = Vec::new();
    let mut g4_ok = true;
    for p in [101u64, 251, 509] {
        if let (Some(m), Some(a)) = (per.get(&(MAIN_SEED, p)), per.get(&(AA_SEED, p))) {
            let (cm, ca) = (wilson(m.covered, m.curves), wilson(a.covered, a.curves));
            let ov = cm.1 <= ca.2 && ca.1 <= cm.2;
            g4_ok &= ov;
            aa_json.push(format!("\"{}\":{{\"overlap\":{},\"main\":{},\"aa\":{}}}", p, ov, m.json(), a.json()));
        } else {
            g4_ok = false;
        }
    }
    let bins: Vec<String> = rbins.iter().map(|(b, (j, n))| format!("{{\"bin\":[{:.1},{:.1}],\"n\":{},\"r\":{:.4}}}", *b as f64 / 10.0, (*b + 1) as f64 / 10.0, n, *j as f64 / *n as f64)).collect();
    println!(
        "{{\"protocol\":\"PROTOCOL.md (frozen 2026-12-04)\",\"standing\":\"[pcc:unverified]\",\"decision\":\"{}\",\"pooled\":{},\"scales\":{{{}}},\"primes\":{{{}}},\"control\":{{{}}},\"aa\":{{{}}},\"gates\":{{\"G2_rows\":{},\"G2_not_in_Fp\":{},\"G2_checked_evals\":{},\"G2_invariance_failures\":{},\"G2_model_dependence\":{},\"G4_aa_overlap\":{},\"P1\":{}}},\"r_by_N1_bins\":[{}],\"reference_coverage\":[0.758,{},{}]}}",
        decision,
        pooled.json(),
        scale_json.join(","),
        prime_json.join(","),
        ctrl_json.join(","),
        aa_json.join(","),
        g2_rows,
        g2_notfp,
        g2_checked,
        g2_inv_fail,
        g2_model_fail,
        g4_ok,
        p1_ok,
        bins.join(","),
        REF_LO,
        REF_HI
    );
}
