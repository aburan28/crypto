//! PDP-gate 2 phase 2 checker (PROTOCOL.md, frozen 2026-12-04). Reads a `case`
//! run directory, recomputes every target's rational relations by brute force
//! with its own field and group arithmetic (no library group law, no meet in
//! the middle), re-checks P1 (= phase-1 C1), P2 (= C2) and C3, and adds the
//! phase-2 checks: P3 (quotient-dimension floor D_quot >= N_ref), P4 (planted
//! consistency and D_quot >= 1), and P5 (an independent recount of the
//! standard monomials of R/(leads) from the exported leading monomials,
//! compared with the engine's `quotient_dimension` accessor). It aggregates
//! N_ref(t) (independent brute) and D_quot(t) per (p, m, chart) ladder and
//! applies the frozen readings and the Q-COMPL / Q-GROW / Q-SND verdicts.
//! Writes `summary.json`. [pcc:unverified]
//!
//!   pdp_union_check <case run dir>
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, HashMap},
    env, fs,
};

type Pt = Option<(u64, u64)>; // None = O

struct Curve {
    p: u64,
    a: u64,
    b: u64,
}

impl Curve {
    fn mm(&self, x: u64, y: u64) -> u64 {
        (x as u128 * y as u128 % self.p as u128) as u64
    }
    fn inv(&self, x: u64) -> u64 {
        let (mut r, mut b, mut e) = (1u64, x % self.p, self.p - 2);
        while e > 0 {
            if e & 1 == 1 {
                r = self.mm(r, b);
            }
            b = self.mm(b, b);
            e >>= 1;
        }
        r
    }
    fn neg(&self, q: Pt) -> Pt {
        q.map(|(x, y)| (x, (self.p - y) % self.p))
    }
    fn add(&self, a: Pt, b: Pt) -> Pt {
        let p = self.p;
        let ((x1, y1), (x2, y2)) = match (a, b) {
            (None, _) => return b,
            (_, None) => return a,
            (Some(u), Some(v)) => (u, v),
        };
        let lam = if x1 == x2 {
            if (y1 + y2) % p == 0 {
                return None;
            }
            let num = (3 * self.mm(x1, x1) + self.a) % p;
            self.mm(num, self.inv(2 * y1 % p))
        } else {
            self.mm((y2 + p - y1) % p, self.inv((x2 + p - x1) % p))
        };
        let x3 = (self.mm(lam, lam) + 2 * p - x1 - x2) % p;
        let y3 = (self.mm(lam, (x1 + p - x3) % p) + p - y1) % p;
        Some((x3, y3))
    }
    fn on_curve(&self, q: Pt) -> bool {
        match q {
            None => true,
            Some((x, y)) => {
                self.mm(y, y) == (self.mm(self.mm(x, x), x) + self.mm(self.a, x) + self.b) % self.p
            }
        }
    }
}

/// Signed base points over `V = {x : x^(2^t) = 1}`, by scanning every x and
/// a table of squares.
fn base_points(c: &Curve, t: u64) -> (usize, Vec<Pt>) {
    let p = c.p;
    let mut roots: HashMap<u64, Vec<u64>> = HashMap::new();
    for y in 0..p {
        roots.entry(c.mm(y, y)).or_default().push(y);
    }
    let mut v = 0usize;
    let mut out = Vec::new();
    for x in 1..p {
        let mut z = x;
        for _ in 0..t {
            z = c.mm(z, z);
        }
        if z != 1 {
            continue;
        }
        v += 1;
        let rhs = (c.mm(c.mm(x, x), x) + c.mm(c.a, x) + c.b) % p;
        if let Some(ys) = roots.get(&rhs) {
            for &y in ys {
                out.push(Some((x, y)));
            }
        }
    }
    (v, out)
}

fn chart_of(c: &Curve, p1: Pt, u: Pt) -> &'static str {
    if u.is_none() {
        "I"
    } else if u == c.neg(p1) {
        "C"
    } else {
        "G"
    }
}

/// Relations per chart for target q, by brute force over all m-tuples.
fn brute(c: &Curve, pts: &[Pt], m: usize, q: Pt) -> BTreeMap<&'static str, u64> {
    let mut out = BTreeMap::from([("G", 0u64), ("C", 0), ("I", 0)]);
    let n = pts.len();
    if n == 0 {
        return out;
    }
    let mut idx = vec![0usize; m];
    loop {
        let u = c.add(pts[idx[0]], pts[idx[1]]);
        let mut s = u;
        for &k in &idx[2..] {
            s = c.add(s, pts[k]);
        }
        if s == q {
            *out.get_mut(chart_of(c, pts[idx[0]], u)).unwrap() += 1;
        }
        let mut k = m;
        loop {
            if k == 0 {
                return out;
            }
            k -= 1;
            idx[k] += 1;
            if idx[k] < n {
                break;
            }
            idx[k] = 0;
        }
    }
}

fn u(v: &Value, k: &str) -> u64 {
    v[k].as_u64().unwrap_or_else(|| panic!("missing {k}"))
}

/// P5 recount bound: a run whose read `D_quot` exceeds this is not re-counted
/// (the independent walk is a sample, PROTOCOL.md P5).
const P5_BOUND: usize = 1 << 16;

/// Ungraded monomial divisibility: `l` divides `c` iff `l`'s tower bits are a
/// subset of `c`'s and `l`'s free exponents are no larger than `c`'s.
fn divides_ung(lmask: u64, lfree: &[u8], cmask: u64, cfree: &[u8]) -> bool {
    (lmask & cmask) == lmask && lfree.iter().zip(cfree).all(|(&a, &b)| a <= b)
}

/// Independent standard-monomial count of `R / (lms)`, written from the
/// definition (not the engine's `staircase_at_most`): per free variable the
/// cap is the least pure-power lead exponent; enumerate the tower bits
/// (multilinear, `{0,1}` each) times the free box `[0, cap_f)`, pruning any
/// prefix already divisible by a lead, and count the monomials divisible by no
/// lead. `None` if a free variable has no pure power (not zero-dimensional) or
/// the count would exceed `bound`.
#[allow(clippy::too_many_arguments)]
fn walk_indep(
    k: usize,
    mask: u64,
    free: &mut [u8],
    lms: &[(u64, Vec<u8>)],
    n_tower: usize,
    n_free: usize,
    cap: &[u8],
    count: &mut usize,
    bound: usize,
) -> bool {
    if lms.iter().any(|(lm, lf)| divides_ung(*lm, lf, mask, free)) {
        return true;
    }
    if k == n_tower + n_free {
        *count += 1;
        return *count <= bound;
    }
    if k < n_tower {
        walk_indep(k + 1, mask, free, lms, n_tower, n_free, cap, count, bound)
            && walk_indep(
                k + 1,
                mask | 1 << k,
                free,
                lms,
                n_tower,
                n_free,
                cap,
                count,
                bound,
            )
    } else {
        let f = k - n_tower;
        for e in 0..cap[f] {
            free[f] = e;
            if !walk_indep(k + 1, mask, free, lms, n_tower, n_free, cap, count, bound) {
                free[f] = 0;
                return false;
            }
        }
        free[f] = 0;
        true
    }
}

fn staircase_indep(
    lms: &[(u64, Vec<u8>)],
    n_tower: usize,
    n_free: usize,
    bound: usize,
) -> Option<usize> {
    let mut cap = vec![0u8; n_free];
    for (k, cp) in cap.iter_mut().enumerate() {
        let mut best: Option<u8> = None;
        for (lmask, lfree) in lms {
            if *lmask == 0 && lfree.iter().enumerate().all(|(i, &e)| (i == k) == (e > 0)) {
                best = Some(best.map_or(lfree[k], |b| b.min(lfree[k])));
            }
        }
        *cp = best?;
    }
    if cap.iter().any(|&c| c == 0) {
        return Some(0);
    }
    let mut count = 0usize;
    let mut free = vec![0u8; n_free];
    walk_indep(
        0, 0, &mut free, lms, n_tower, n_free, &cap, &mut count, bound,
    )
    .then_some(count)
}

/// Least-squares slope of log2(series) against the integer index, or `None`
/// for fewer than two points or a non-positive value.
fn log2_slope(pts: &[(u64, u64)]) -> Option<f64> {
    if pts.len() < 2 || pts.iter().any(|&(_, y)| y == 0) {
        return None;
    }
    let n = pts.len() as f64;
    let xs: Vec<f64> = pts.iter().map(|&(t, _)| t as f64).collect();
    let ys: Vec<f64> = pts.iter().map(|&(_, y)| (y as f64).log2()).collect();
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxy: f64 = xs.iter().zip(&ys).map(|(&x, &y)| (x - mx) * (y - my)).sum();
    let sxx: f64 = xs.iter().map(|&x| (x - mx).powi(2)).sum();
    (sxx > 0.0).then_some(sxy / sxx)
}

/// Longest run of consecutive `t` (step 1) over which the value strictly
/// rises; `pts` must be sorted by `t`.
fn rising_run(pts: &[(u64, u64)]) -> usize {
    let mut best = if pts.is_empty() { 0 } else { 1 };
    let mut run = best;
    for w in pts.windows(2) {
        if w[1].0 == w[0].0 + 1 && w[1].1 > w[0].1 {
            run += 1;
        } else {
            run = 1;
        }
        best = best.max(run);
    }
    best
}

fn main() {
    let dir = env::args().nth(1).expect("pdp_charted_check <run dir>");
    let manifest = fs::read_to_string(format!("{dir}/manifest.tsv")).expect("manifest.tsv");
    let mut exceptions: Vec<String> = Vec::new();
    let mut ref_cache: HashMap<(u64, usize, u64, u64, u64), BTreeMap<&'static str, u64>> =
        HashMap::new();
    let mut base_cache: HashMap<(u64, u64), (usize, Vec<Pt>)> = HashMap::new();
    // cell key (p, m, chart, t) -> rows
    let mut cells: BTreeMap<(u64, usize, String, u64), Vec<Value>> = BTreeMap::new();
    let (mut n_rows, mut n_cases) = (0u64, 0u64);
    let mut consistent_without_rational = 0u64;
    let mut c3_checked = 0u64;
    let mut c2_refutations = 0u64;
    let mut c1_points = 0u64;
    let mut c1_failures_total = 0u64;
    let mut p3_checked = 0u64;
    let mut p4_checked = 0u64;
    let mut p5_checked = 0u64;
    let mut snd_targets_read = 0u64;
    let mut snd_targets_equal = 0u64;
    // Per (p, m, chart, t): independent N_ref for this chart (brute sum over
    // the cell's targets), the max read D_quot, and the Q-SND equality state.
    let mut nref_chart: BTreeMap<(u64, usize, String, u64), u64> = BTreeMap::new();
    let mut dquot_max: BTreeMap<(u64, usize, String, u64), Option<u64>> = BTreeMap::new();
    // (targets with D_quot read, of those with D_quot == N_ref, slack sum).
    let mut snd_cell: BTreeMap<(u64, usize, String, u64), (u64, u64, u64)> = BTreeMap::new();
    for line in manifest
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
    {
        let f: Vec<&str> = line.split('\t').collect();
        let (p, m, ch, t, label, status) = (
            f[0].parse::<u64>().unwrap(),
            f[1].parse::<usize>().unwrap(),
            f[2].to_string(),
            f[3].parse::<u64>().unwrap(),
            f[4].to_string(),
            f[5].to_string(),
        );
        n_rows += 1;
        let mut row = json!({"label": label, "status": status, "wall_s": f[7]});
        if status == "complete" || status == "stopped" {
            let path = format!("{dir}/cases/p{p}_m{m}_{ch}_t{t}_{label}.json");
            let rec: Value =
                serde_json::from_str(&fs::read_to_string(&path).expect(&path)).expect(&path);
            n_cases += 1;
            let c = Curve {
                p,
                a: u(&rec, "a"),
                b: u(&rec, "b"),
            };
            let (qx, qy) = (u(&rec["target"], "x"), u(&rec["target"], "y"));
            let q = Some((qx, qy));
            if !c.on_curve(q) {
                exceptions.push(format!("{path}: target not on the curve"));
            }
            let (vlen, pts) = base_cache
                .entry((p, t))
                .or_insert_with(|| base_points(&c, t))
                .clone();
            if vlen as u64 != u(&rec["base"], "V")
                || pts.len() as u64 != u(&rec["base"], "signed_points")
            {
                exceptions.push(format!("{path}: base size differs"));
            }
            let qk = (p, m, t, qx, qy);
            let counts = ref_cache
                .entry(qk)
                .or_insert_with(|| brute(&c, &pts, m, q))
                .clone();
            for k in ["G", "C", "I"] {
                if counts[k] != u(&rec["reference"], &format!("relations_{k}")) {
                    exceptions.push(format!(
                        "{path}: reference count {k} differs (checker {})",
                        counts[k]
                    ));
                }
            }
            let mine = counts[ch.as_str()];
            // Planted tuples re-add to the target, lie in V, and in their chart.
            let info = &rec["target"]["info"];
            if info["kind"] == "planted" {
                let tup: Vec<Pt> = info["tuple"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| Some((v[0].as_u64().unwrap(), v[1].as_u64().unwrap())))
                    .collect();
                let uu = c.add(tup[0], tup[1]);
                let mut s = uu;
                for &x in &tup[2..] {
                    s = c.add(s, x);
                }
                if s != q
                    || !tup.iter().all(|x| pts.contains(x))
                    || chart_of(&c, tup[0], uu) != info["chart"].as_str().unwrap()
                {
                    exceptions.push(format!("{path}: planted tuple does not check"));
                }
            }
            // C1.
            let c1 = &rec["c1"];
            c1_points += u(c1, "checked");
            c1_failures_total += u(c1, "failures");
            if u(c1, "failures") != 0 || u(c1, "checked") != mine {
                exceptions.push(format!(
                    "{path}: C1 checked {} failures {} (checker relations {mine})",
                    u(c1, "checked"),
                    u(c1, "failures")
                ));
            }
            let f4 = &rec["f4"];
            let inconsistent = f4["inconsistent"].as_bool().unwrap();
            let complete = f4["complete"].as_bool().unwrap();
            if complete != (status == "complete") {
                exceptions.push(format!(
                    "{path}: manifest status {status} vs case complete {complete}"
                ));
            }
            // C2.
            if inconsistent {
                c2_refutations += 1;
                if mine != 0 {
                    exceptions.push(format!(
                        "{path}: C2 F4 refuted a chart with {mine} rational relations"
                    ));
                }
            }
            // C3.
            if label == format!("plant{ch}") {
                c3_checked += 1;
                if mine == 0 || inconsistent {
                    exceptions.push(format!(
                        "{path}: C3 planted chart has {mine} relations, refuted {inconsistent}"
                    ));
                }
            }
            // ── Phase-2 checks and aggregation ──────────────────────────
            // N_ref(t) for this chart from the independent brute force.
            *nref_chart.entry((p, m, ch.clone(), t)).or_insert(0) += mine;
            let dq_status = f4["quotient_dim_status"].as_str().unwrap_or("absent");
            let dq_read = dq_status == "read";
            let dq = f4["quotient_dimension"].as_u64();
            let cellk = (p, m, ch.clone(), t);
            let cell_dq = dquot_max.entry(cellk.clone()).or_insert(None);
            if complete && !inconsistent && dq_read {
                let d = dq.expect("read D_quot is a number");
                // P3 dimension floor: the rational relations are solutions
                // (P1), so the closure count with multiplicity is >= N_ref.
                p3_checked += 1;
                if d < mine {
                    exceptions.push(format!("{path}: P3 D_quot {d} < N_ref {mine}"));
                }
                *cell_dq = Some(cell_dq.map_or(d, |x| x.max(d)));
                // Q-SND, per target: union equality by count where D_quot == N_ref.
                let entry = snd_cell.entry(cellk.clone()).or_insert((0, 0, 0));
                entry.0 += 1;
                snd_targets_read += 1;
                if d == mine {
                    entry.1 += 1;
                    snd_targets_equal += 1;
                } else if d > mine {
                    entry.2 += d - mine;
                }
                // P5: independent recount of the standard monomials of
                // R/(leads) from the exported leading monomials.
                if d <= P5_BOUND as u64 {
                    if let Some(arr) = f4["staircase_lms"].as_array() {
                        let n_tower = u(&rec["system"], "n_tower") as usize;
                        let n_free = u(&rec["system"], "n_free") as usize;
                        let lms: Vec<(u64, Vec<u8>)> = arr
                            .iter()
                            .map(|mm| {
                                (
                                    mm["mask"].as_u64().unwrap(),
                                    mm["free"]
                                        .as_array()
                                        .unwrap()
                                        .iter()
                                        .map(|e| e.as_u64().unwrap() as u8)
                                        .collect(),
                                )
                            })
                            .collect();
                        p5_checked += 1;
                        match staircase_indep(&lms, n_tower, n_free, P5_BOUND) {
                            Some(dc) if dc as u64 == d => {}
                            Some(dc) => exceptions.push(format!(
                                "{path}: P5 independent dim {dc} != accessor {d}"
                            )),
                            None => exceptions.push(format!(
                                "{path}: P5 independent recount hit the bound or is not zero-dimensional (accessor {d})"
                            )),
                        }
                    }
                }
            }
            // P4: a planted target's chart is consistent, N_ref >= 1, and
            // (where read) D_quot >= 1.
            if info["kind"] == "planted" {
                p4_checked += 1;
                if inconsistent || mine < 1 {
                    exceptions.push(format!(
                        "{path}: P4 planted inconsistent={inconsistent} N_ref={mine}"
                    ));
                }
                if dq_read && dq.unwrap() < 1 {
                    exceptions.push(format!("{path}: P4 planted D_quot {} < 1", dq.unwrap()));
                }
            }
            if complete && !inconsistent && mine == 0 {
                consistent_without_rational += 1;
            }
            row["inconsistent"] = json!(inconsistent);
            row["complete"] = json!(complete);
            row["D"] = f4["solving_degree_max"].clone();
            row["muladds"] = f4["muladds"].clone();
            row["max_nnz"] = f4["max_nnz"].clone();
            row["max_dense_entries"] = f4["max_dense_entries"].clone();
            row["max_cols"] = f4["max_cols"].clone();
            row["stop_reason"] = f4["stop_reason"].clone();
            row["relations_this_chart"] = json!(mine);
            row["quotient_dimension"] = f4["quotient_dimension"].clone();
            row["quotient_dim_status"] = f4["quotient_dim_status"].clone();
            row["peak_rss_kib"] = rec["diagnostics"]["peak_rss_kib"].clone();
        }
        cells.entry((p, m, ch, t)).or_default().push(row);
    }
    // Cells and ladders.
    let mut ladders: BTreeMap<(u64, usize, String), Vec<Value>> = BTreeMap::new();
    for ((p, m, ch, t), rows) in &cells {
        let complete = rows.iter().all(|r| r["status"] == "complete");
        let ran: Vec<&Value> = rows
            .iter()
            .filter(|r| r.get("complete").is_some())
            .collect();
        let d = ran
            .iter()
            .filter(|r| r["complete"] == true)
            .filter_map(|r| r["D"].as_u64())
            .max();
        let w = ran
            .iter()
            .filter(|r| r["complete"] == true)
            .filter_map(|r| r["muladds"].as_u64())
            .max();
        let statuses: BTreeMap<String, usize> = rows.iter().fold(BTreeMap::new(), |mut acc, r| {
            *acc.entry(r["status"].as_str().unwrap().to_string())
                .or_default() += 1;
            acc
        });
        let first_bad = rows.iter().find(|r| r["status"] != "complete").map(|r| {
            json!({"label": r["label"], "status": r["status"], "stop_reason": r.get("stop_reason").cloned().unwrap_or(Value::Null)})
        });
        let ck = (*p, *m, ch.clone(), *t);
        let nref = *nref_chart.get(&ck).unwrap_or(&0);
        let max_dq = dquot_max.get(&ck).copied().flatten();
        let (snd_read, snd_eq, snd_slack) = snd_cell.get(&ck).copied().unwrap_or((0, 0, 0));
        ladders.entry((*p, *m, ch.clone())).or_default().push(json!({
            "t": t, "targets": rows.len(), "complete": complete,
            "D": d, "max_muladds": w,
            "log2_max_muladds": w.map(|x| (x.max(1) as f64).log2()),
            "max_nnz": ran.iter().filter_map(|r| r["max_nnz"].as_u64()).max(),
            "max_dense_entries": ran.iter().filter_map(|r| r["max_dense_entries"].as_u64()).max(),
            "max_cols": ran.iter().filter_map(|r| r["max_cols"].as_u64()).max(),
            "peak_rss_kib": ran.iter().filter_map(|r| r["peak_rss_kib"].as_u64()).max(),
            "refuted": ran.iter().filter(|r| r["inconsistent"] == true).count(),
            "nref_chart": nref, "max_dquot": max_dq,
            "snd_targets_read": snd_read, "snd_targets_equal": snd_eq,
            "snd_slack_sum": snd_slack,
            "snd_all_equal": snd_read > 0 && snd_read == snd_eq,
            "statuses": statuses, "first_not_complete": first_bad,
        }));
    }
    let mut ladder_out = Vec::new();
    let mut kill = Vec::new();
    let mut cont = Vec::new();
    for ((p, m, ch), ts) in &ladders {
        // Completed t from the start of the ladder, consecutively:
        // (t, D, log2 muladds, N_ref this chart, D_quot or None).
        let mut done: Vec<(u64, u64, f64, u64, Option<u64>)> = Vec::new();
        for c in ts {
            if c["complete"] != true {
                break;
            }
            done.push((
                c["t"].as_u64().unwrap(),
                c["D"].as_u64().unwrap(),
                c["log2_max_muladds"].as_f64().unwrap(),
                c["nref_chart"].as_u64().unwrap_or(0),
                c["max_dquot"].as_u64(),
            ));
        }
        let first_censored = ts.iter().find(|c| c["complete"] != true).map(|c| json!({"t": c["t"], "statuses": c["statuses"], "first_not_complete": c["first_not_complete"]}));
        // Work exponent: slope of log2(muladds) against t (phase-1 reading).
        let tau_work = if done.len() >= 2 {
            let n = done.len() as f64;
            let mx = done.iter().map(|d| d.0 as f64).sum::<f64>() / n;
            let my = done.iter().map(|d| d.2).sum::<f64>() / n;
            let sxy: f64 = done.iter().map(|d| (d.0 as f64 - mx) * (d.2 - my)).sum();
            let sxx: f64 = done.iter().map(|d| (d.0 as f64 - mx).powi(2)).sum();
            (sxx > 0.0).then_some(sxy / sxx)
        } else {
            None
        };
        let nref_series: Vec<(u64, u64)> = done.iter().map(|d| (d.0, d.3)).collect();
        let dquot_series: Vec<(u64, u64)> =
            done.iter().filter_map(|d| d.4.map(|q| (d.0, q))).collect();
        let tau_ref = log2_slope(&nref_series);
        let tau_dim = log2_slope(&dquot_series);
        let d_run = rising_run(&done.iter().map(|d| (d.0, d.1)).collect::<Vec<_>>());
        let nref_run = rising_run(&nref_series);
        let dquot_run = rising_run(&dquot_series);
        let dquot_const_last3 = dquot_series.len() >= 3 && {
            let k = dquot_series.len();
            dquot_series[k - 1].0 == dquot_series[k - 2].0 + 1
                && dquot_series[k - 2].0 == dquot_series[k - 3].0 + 1
                && dquot_series[k - 1].1 == dquot_series[k - 2].1
                && dquot_series[k - 2].1 == dquot_series[k - 3].1
        };
        let nref_grow = nref_run >= 4;
        let dquot_grow = dquot_run >= 4;
        let q_grow = if nref_grow || dquot_grow {
            "H-grow"
        } else if dquot_const_last3 {
            "H-bounded"
        } else {
            "inconclusive"
        };
        // Q-SND at the ladder level: equal-by-count where every cell with a
        // read is all-equal (D_quot == N_ref on each target); else slack.
        let snd_cells: Vec<&Value> = ts
            .iter()
            .filter(|c| c["snd_targets_read"].as_u64().unwrap_or(0) > 0)
            .collect();
        let q_snd = if snd_cells.is_empty() {
            "no_read"
        } else if snd_cells.iter().all(|c| c["snd_all_equal"] == true) {
            "equal_by_count"
        } else {
            "slack"
        };
        // Phase-2 kill / continue (PROTOCOL.md Q-GROW): on an m = 3 or m = 4 G
        // ladder, N_ref(t) or D_quot(t) rising over >= 4 consecutive completed
        // t is the decomposition's kill; D_quot constant on the last three is
        // H-bounded.
        let g_rule = ch == "G" && (*m == 3 || *m == 4);
        if g_rule && (nref_grow || dquot_grow) {
            kill.push(format!(
                "p{p} m{m} {ch} [N_ref run {nref_run}, D_quot run {dquot_run}]"
            ));
        }
        if g_rule && dquot_const_last3 && !nref_grow {
            cont.push(format!("p{p} m{m} {ch} [D_quot const last 3]"));
        }
        ladder_out.push(json!({
            "p": p, "m": m, "chart": ch,
            "completed_t": done.iter().map(|d| d.0).collect::<Vec<_>>(),
            "D_by_completed_t": done.iter().map(|d| d.1).collect::<Vec<_>>(),
            "log2_max_muladds_by_completed_t": done.iter().map(|d| d.2).collect::<Vec<_>>(),
            "nref_by_completed_t": done.iter().map(|d| d.3).collect::<Vec<_>>(),
            "dquot_by_completed_t": done.iter().map(|d| d.4).collect::<Vec<_>>(),
            "tau_work_hat": tau_work,
            "tau_ref_hat": tau_ref,
            "tau_dim_hat": tau_dim,
            "longest_rising_D_run": d_run,
            "longest_rising_nref_run": nref_run,
            "longest_rising_dquot_run": dquot_run,
            "dquot_constant_last3": dquot_const_last3,
            "q_grow": q_grow,
            "q_snd": q_snd,
            "first_not_complete": first_censored,
            "cells": ts,
        }));
    }
    let q_compl = if c1_failures_total == 0 {
        "PASS"
    } else {
        "FAIL"
    };
    let decision = if !kill.is_empty() {
        "H-grow (kill): a complete charted solver recovering the whole union enumerates a set growing with t"
    } else if !cont.is_empty() {
        "H-bounded: D_quot constant on the last three completed t"
    } else {
        "inconclusive at the sizes reached"
    };
    let summary = json!({
        "schema": "pdp-union-extract/summary/v1",
        "manifest_rows": n_rows, "cases_read": n_cases,
        "c1_relation_points_checked": c1_points,
        "c1_failures_total": c1_failures_total,
        "c2_refutations_checked": c2_refutations,
        "c3_planted_checked": c3_checked,
        "p3_dimension_floor_checked": p3_checked,
        "p4_planted_checked": p4_checked,
        "p5_independent_recount_checked": p5_checked,
        "snd_targets_read": snd_targets_read,
        "snd_targets_equal": snd_targets_equal,
        "consistent_without_rational_relation": consistent_without_rational,
        "q_compl": q_compl,
        "exceptions": exceptions,
        "kill_ladders": kill, "continue_ladders": cont, "decision": decision,
        "ladders": ladder_out,
    });
    fs::write(
        format!("{dir}/summary.json"),
        serde_json::to_string_pretty(&summary).unwrap() + "\n",
    )
    .unwrap();
    println!(
        "rows {n_rows} cases {n_cases} | P1(C1) points {c1_points} fail {c1_failures_total} | P2(C2) {c2_refutations} | C3 {c3_checked} | P3 {p3_checked} | P4 {p4_checked} | P5 {p5_checked} | Q-SND {snd_targets_equal}/{snd_targets_read} equal | consistent-no-rational {consistent_without_rational} | exceptions {}",
        summary["exceptions"].as_array().unwrap().len()
    );
    println!("Q-COMPL {q_compl}");
    for l in summary["ladders"].as_array().unwrap() {
        println!(
            "p{} m{} {}: t {} | D {} | N_ref {} | D_quot {} | tau_ref {} tau_dim {} | q_grow {} q_snd {} | first-not-complete {}",
            l["p"],
            l["m"],
            l["chart"],
            l["completed_t"],
            l["D_by_completed_t"],
            l["nref_by_completed_t"],
            l["dquot_by_completed_t"],
            l["tau_ref_hat"]
                .as_f64()
                .map(|x| format!("{x:.3}"))
                .unwrap_or("-".into()),
            l["tau_dim_hat"]
                .as_f64()
                .map(|x| format!("{x:.3}"))
                .unwrap_or("-".into()),
            l["q_grow"],
            l["q_snd"],
            l["first_not_complete"]
        );
    }
    println!("decision: {decision}");
    println!("kill {kill:?}; continue {cont:?}");
    for e in summary["exceptions"].as_array().unwrap().iter().take(20) {
        println!("EXCEPTION {e}");
    }
}
