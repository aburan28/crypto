//! Relation-row generation: curve schedules (iid, ap_chain, doubling, low_x), ER null, planted controls.
use crate::ec::{sqrt_mod, Curve, Pt};
use crate::sha256::{hex, sha256};
use std::collections::{HashMap, HashSet};

pub type Row = Vec<(usize, i8)>;

pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

pub fn normalize(mut row: Row) -> Row {
    row.sort_by_key(|t| t.0);
    if row[0].1 < 0 {
        for t in &mut row {
            t.1 = -t.1;
        }
    }
    row
}

pub fn rows_sha256(rows: &[Row]) -> String {
    let mut s = String::new();
    for r in rows {
        for (c, v) in r {
            s.push_str(&format!("{}:{},", c, v));
        }
        s.push(';');
    }
    hex(&sha256(s.as_bytes()))
}

/// Factor base: the first `n_cols` points with x = 1, 2, ... and a nonzero smaller-y root.
pub fn build_fb(c: &Curve, n_cols: usize) -> Vec<Pt> {
    let mut fb = Vec::with_capacity(n_cols);
    for x in 1..c.p {
        if let Some(y) = sqrt_mod(c.rhs(x), c.p) {
            if y != 0 {
                fb.push(Pt::Aff(x, y));
                if fb.len() >= n_cols {
                    break;
                }
            }
        }
    }
    assert_eq!(fb.len(), n_cols);
    fb
}

pub struct Harvest {
    pub rows: Vec<Row>,
    /// the target point each row was decomposed from (same order as `rows`)
    pub row_targets: Vec<Pt>,
    /// every probed target in order (including probes that produced no row)
    pub probe_targets: Vec<Pt>,
    pub probes: usize,
    pub setup_adds: u64,
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
}

pub const MAX_PROBES: usize = 400_000;

pub fn harvest(c: &Curve, g: Pt, fb: &[Pt], m: usize, schedule: &str, target_rows: usize, seed: u64) -> Harvest {
    let n_cols = fb.len();
    c.reset_counters();
    let mut pt_map: HashMap<u64, Vec<(usize, u64)>> = HashMap::new();
    for (i, &pt) in fb.iter().enumerate() {
        if let Pt::Aff(x, y) = pt {
            pt_map.entry(x).or_default().push((i, y));
        }
    }
    // pair map for m = 3: x(+-P_i +- P_j) -> (i, j, si, sj, y)
    let mut pair_map: HashMap<u64, Vec<(usize, usize, i8, i8, u64)>> = HashMap::new();
    if m == 3 {
        for i in 0..n_cols {
            for j in (i + 1)..n_cols {
                for &si in &[1i8, -1] {
                    for &sj in &[1i8, -1] {
                        let pi = if si > 0 { fb[i] } else { c.neg(fb[i]) };
                        let pj = if sj > 0 { fb[j] } else { c.neg(fb[j]) };
                        if let Pt::Aff(sx, sy) = c.add(pi, pj) {
                            pair_map.entry(sx).or_default().push((i, j, si, sj, sy));
                        }
                    }
                }
            }
        }
    }
    let setup_adds = c.adds.get();
    c.reset_counters();

    let mut rng = Rng(seed);
    let mut rows: Vec<Row> = Vec::with_capacity(target_rows);
    let mut row_targets: Vec<Pt> = Vec::with_capacity(target_rows);
    let mut probe_targets: Vec<Pt> = Vec::new();
    let mut seen: HashSet<Row> = HashSet::new();
    let t_step = c.mul(1 + rng.below(c.r - 1), g);
    let mut cur = c.mul(1 + rng.below(c.r - 1), g);
    let mut low_x_cursor = match fb.last().unwrap() {
        Pt::Aff(x, _) => x + 1,
        Pt::Inf => 1,
    };
    let mut probes = 0usize;
    'outer: while rows.len() < target_rows && probes < MAX_PROBES {
        probes += 1;
        let r_pt = match schedule {
            "iid" => c.mul(1 + rng.below(c.r - 1), g),
            "ap_chain" => {
                cur = c.add(cur, t_step);
                cur
            }
            "doubling" => {
                cur = c.add(cur, cur);
                if cur == Pt::Inf {
                    cur = c.mul(1 + rng.below(c.r - 1), g);
                }
                cur
            }
            "low_x" => {
                let mut found = Pt::Inf;
                while low_x_cursor < c.p {
                    let x = low_x_cursor;
                    low_x_cursor += 1;
                    if let Some(y) = sqrt_mod(c.rhs(x), c.p) {
                        if y != 0 {
                            found = Pt::Aff(x, y);
                            break;
                        }
                    }
                }
                if found == Pt::Inf {
                    break 'outer;
                }
                found
            }
            _ => panic!("unknown schedule {}", schedule),
        };
        probe_targets.push(r_pt);
        if r_pt == Pt::Inf {
            continue;
        }
        for k in 0..n_cols {
            for &(sk, sub) in &[(1i8, c.neg(fb[k])), (-1i8, fb[k])] {
                let q = c.add(r_pt, sub);
                if let Pt::Aff(rx, ry) = q {
                    if m == 2 {
                        if let Some(hits) = pt_map.get(&rx) {
                            for &(i, fy) in hits {
                                if i == k {
                                    continue;
                                }
                                let si = if fy == ry { 1i8 } else { -1i8 };
                                let row = normalize(vec![(i, si), (k, sk)]);
                                if seen.insert(row.clone()) {
                                    rows.push(row);
                                    row_targets.push(r_pt);
                                    if rows.len() >= target_rows {
                                        break 'outer;
                                    }
                                }
                            }
                        }
                    } else if let Some(hits) = pair_map.get(&rx) {
                        for &(i, j, si, sj, sy) in hits {
                            if i == k || j == k {
                                continue;
                            }
                            let (fsi, fsj) = if sy == ry { (si, sj) } else { (-si, -sj) };
                            let row = normalize(vec![(i, fsi), (j, fsj), (k, sk)]);
                            if seen.insert(row.clone()) {
                                rows.push(row);
                                row_targets.push(r_pt);
                                if rows.len() >= target_rows {
                                    break 'outer;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    let (adds, muls, invs) = c.counters();
    Harvest { rows, row_targets, probe_targets, probes, setup_adds, adds, muls, invs }
}

fn random_signed(rng: &mut Rng, cols: Vec<usize>) -> Row {
    normalize(cols.into_iter().map(|c| (c, if rng.next() & 1 == 0 { 1i8 } else { -1i8 })).collect())
}

fn distinct_cols(rng: &mut Rng, lo: usize, hi: usize, k: usize, avoid: &[usize]) -> Vec<usize> {
    let mut cols: Vec<usize> = Vec::with_capacity(k);
    while cols.len() < k {
        let c = lo + rng.below((hi - lo) as u64) as usize;
        if !cols.contains(&c) && !avoid.contains(&c) {
            cols.push(c);
        }
    }
    cols
}

/// Matched Erdos-Renyi null: n_rows distinct rows, each `weight` distinct uniform columns, random signs.
pub fn er_null(n_rows: usize, n_cols: usize, weight: usize, seed: u64) -> Vec<Row> {
    let mut rng = Rng(seed);
    let mut rows = Vec::with_capacity(n_rows);
    let mut seen: HashSet<Row> = HashSet::new();
    while rows.len() < n_rows {
        let cols = distinct_cols(&mut rng, 0, n_cols, weight, &[]);
        let row = random_signed(&mut rng, cols);
        if seen.insert(row.clone()) {
            rows.push(row);
        }
    }
    rows
}

pub const CONTROLS: [&str; 3] = ["planted_block", "planted_star", "planted_pendant"];

/// Planted synthetic structures with the same (rows, cols, weight) as the null.
///  planted_block:   two disjoint column halves, rows alternate halves (disconnected co-occurrence graph).
///  planted_star:    3 hub columns, every row holds exactly one hub plus (m-1) non-hub columns.
///  planted_pendant: columns [0,q) (q = n_cols/4) are each used by exactly one row (degree-1 columns).
pub fn planted(kind: &str, n_rows: usize, n_cols: usize, weight: usize, seed: u64) -> Vec<Row> {
    let mut rng = Rng(seed);
    let mut rows = Vec::with_capacity(n_rows);
    let mut seen: HashSet<Row> = HashSet::new();
    let half = n_cols / 2;
    let q = n_cols / 4;
    let mut idx = 0usize;
    while rows.len() < n_rows {
        let cols: Vec<usize> = match kind {
            "planted_block" => {
                if idx.is_multiple_of(2) {
                    distinct_cols(&mut rng, 0, half, weight, &[])
                } else {
                    distinct_cols(&mut rng, half, n_cols, weight, &[])
                }
            }
            "planted_star" => {
                let hub = rng.below(3) as usize;
                let mut v = vec![hub];
                v.extend(distinct_cols(&mut rng, 3, n_cols, weight - 1, &[]));
                v
            }
            "planted_pendant" => {
                if rows.len() < q {
                    let mut v = vec![rows.len()];
                    v.extend(distinct_cols(&mut rng, q, n_cols, weight - 1, &[]));
                    v
                } else {
                    distinct_cols(&mut rng, q, n_cols, weight, &[])
                }
            }
            _ => panic!("unknown control {}", kind),
        };
        idx += 1;
        let row = random_signed(&mut rng, cols);
        if seen.insert(row.clone()) {
            rows.push(row);
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{find_curve, generator};

    #[test]
    fn er_row_weight_and_count_match() {
        let rows = er_null(140, 110, 3, 5);
        assert_eq!(rows.len(), 140);
        assert!(rows.iter().all(|r| r.len() == 3));
        assert!(rows.iter().all(|r| r.windows(2).all(|w| w[0].0 < w[1].0)));
    }
    #[test]
    fn planted_weight_and_structure() {
        for kind in CONTROLS {
            let rows = planted(kind, 140, 110, 3, 9);
            assert_eq!(rows.len(), 140);
            assert!(rows.iter().all(|r| r.len() == 3));
        }
        let b = planted("planted_block", 100, 100, 3, 1);
        assert!(b.iter().all(|r| r.iter().all(|t| t.0 < 50) || r.iter().all(|t| t.0 >= 50)));
    }
    #[test]
    fn harvested_rows_equal_their_target_up_to_sign() {
        // Each row (normalized so its first coefficient is +1) must satisfy sum(+-P_i) == +-R for the target R it
        // was decomposed from. Also checks the schedule structure of the targets themselves.
        let p = 16381;
        let (b, n) = find_curve(p);
        let c = Curve::new(p, 3, b, n);
        let g = generator(&c);
        for (m, ncols, rows_n) in [(2usize, 160usize, 120usize), (3, 80, 100)] {
            let fb = build_fb(&c, ncols);
            for sched in ["iid", "ap_chain", "doubling", "low_x"] {
                let h = harvest(&c, g, &fb, m, sched, rows_n, 77);
                assert_eq!(h.rows.len(), rows_n, "{} m={}", sched, m);
                assert_eq!(h.row_targets.len(), rows_n);
                for (row, &r) in h.rows.iter().zip(&h.row_targets) {
                    assert_eq!(row.len(), m);
                    let mut acc = Pt::Inf;
                    for &(i, s) in row {
                        acc = c.add(acc, if s > 0 { fb[i] } else { c.neg(fb[i]) });
                    }
                    assert!(acc == r || acc == c.neg(r), "{} m={} row {:?}", sched, m, row);
                }
                let pt = &h.probe_targets;
                if sched == "ap_chain" {
                    // consecutive probes differ by one constant T
                    let d0 = c.add(pt[1], c.neg(pt[0]));
                    for w in pt.windows(2) {
                        assert_eq!(c.add(w[1], c.neg(w[0])), d0);
                    }
                }
                if sched == "doubling" {
                    for w in pt.windows(2) {
                        assert_eq!(c.add(w[0], w[0]), w[1]);
                    }
                }
                if sched == "low_x" {
                    for w in pt.windows(2) {
                        if let (Pt::Aff(x0, _), Pt::Aff(x1, _)) = (w[0], w[1]) {
                            assert!(x1 > x0);
                        }
                    }
                }
            }
        }
    }
    #[test]
    fn harvest_deterministic() {
        let p = 16381;
        let (b, n) = find_curve(p);
        let c = Curve::new(p, 3, b, n);
        let g = generator(&c);
        let fb = build_fb(&c, 80);
        let a = harvest(&c, g, &fb, 3, "ap_chain", 100, 5).rows;
        let b2 = harvest(&c, g, &fb, 3, "ap_chain", 100, 5).rows;
        assert_eq!(rows_sha256(&a), rows_sha256(&b2));
    }
}
