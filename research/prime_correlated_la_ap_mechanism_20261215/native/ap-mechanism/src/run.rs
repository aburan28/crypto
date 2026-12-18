//! Panel driver: runs the frozen cells, computes the frozen statistics and comparisons, applies the
//! pre-registered decision rules of `PROTOCOL.md`, and writes the receipts.
use crate::carrier;
use crate::diffset::{k1_linkable, DiffSet};
use crate::ec::{find_curve, generator, is_prime, Curve, Pt};
use crate::graph::graph_stats;
use crate::harvest::{
    build_fb, consecutive_overlap, er_null, harvest, rows_per_probe, seeds_for, Arm, Harvest, Row, Seeds,
};
use crate::json::J;
use crate::jsonparse::parse_jsonl;
use crate::linalg::{rank_sparse, to_srows};
use crate::links::{link_stats, step_multiples};
use crate::rng::{child_seed, Rng};
use crate::sha256::sha256_hex;
use crate::stats::{cohen_d, mean, permutation_p, sd, spearman, welch_t};
use std::time::Instant;

pub const ROOT: &str = crate::harvest::ROOT;
pub const ROOT_8170: &str = crate::harvest::ROOT_8170;
pub const PERMUTATIONS: usize = 10_000;
pub const STUDY: &str = "prime_correlated_la_ap_mechanism_20261215";

/// A frozen cell of the panel (`SEEDS.json` `cells`; instances as in #8170).
#[derive(Clone, Copy)]
pub struct Cell {
    pub p: u64,
    pub bits: u32,
    pub b: u64,
    pub r: u64,
    pub gx: u64,
    pub gy: u64,
    pub n_cols: usize,
    pub rows: usize,
    pub window: usize,
}

pub const CELLS: [Cell; 5] = [
    Cell { p: 16381, bits: 14, b: 12, r: 16493, gx: 1, gy: 4, n_cols: 160, rows: 200, window: 3200 },
    Cell { p: 65537, bits: 16, b: 73, r: 65983, gx: 1, gy: 8894, n_cols: 260, rows: 325, window: 5200 },
    Cell { p: 262147, bits: 18, b: 16, r: 262027, gx: 5, gy: 50820, n_cols: 420, rows: 525, window: 8400 },
    Cell { p: 1048573, bits: 20, b: 20, r: 1046993, gx: 5, gy: 231632, n_cols: 700, rows: 875, window: 14000 },
    Cell { p: 4194301, bits: 22, b: 13, r: 4196809, gx: 2, gy: 6144, n_cols: 1200, rows: 1500, window: 24000 },
];

/// Statistics compared across arms. All are exact integers or an exact ratio of integers. The last two
/// (`giant_frac`, `k1_linkable`) are descriptive additions; no frozen rule reads them.
pub const STATS: [&str; 19] = [
    "rank",
    "giant",
    "components",
    "balanced",
    "cols_touched",
    "distinct_pairs",
    "core_rows",
    "probes",
    "targets_used",
    "max_rows_per_target",
    "overlap_count",
    "overlap_rate",
    "link_frac",
    "link1_frac",
    "orbit_degree",
    "rank_full",
    "rank_gain",
    "giant_frac",
    "k1_linkable",
];

pub const PAIRS: [(&str, &str); 10] = [
    ("ap_chain", "iid"),
    ("ap_chain_TinV", "iid"),
    ("ap_chain_ToutV", "iid"),
    ("ap_chain_noQ", "iid"),
    ("ap_chain_randrep", "iid"),
    ("er_null", "iid"),
    ("ap_chain_TinV", "ap_chain"),
    ("ap_chain_ToutV", "ap_chain"),
    ("ap_chain_noQ", "ap_chain"),
    ("ap_chain_randrep", "ap_chain"),
];

/// Verify a frozen instance by recomputing it from the deterministic rule.
pub fn verified_curve(c: &Cell) -> (Curve, Pt) {
    assert!(is_prime(c.p), "p={} not prime", c.p);
    let (b, r) = find_curve(c.p);
    assert_eq!((b, r), (c.b, c.r), "frozen curve for p={} does not reproduce", c.p);
    assert!(is_prime(r), "group order {} not prime", r);
    let cv = Curve::new(c.p, 3, b, r);
    let g = generator(&cv);
    assert_eq!(g, Pt::Aff(c.gx, c.gy), "frozen generator for p={} does not reproduce", c.p);
    assert_eq!(cv.mul(r, g), Pt::Inf, "G does not have order r for p={}", c.p);
    (cv, g)
}

pub struct InstanceInfo {
    pub cell: Cell,
    pub d_x_size: usize,
    pub p_tin: f64,
    pub brief_formula: f64,
    pub pairhash_adds: u64,
    pub pairhash_muls: u64,
    pub pairhash_invs: u64,
}

/// The deterministic instance constants: `|D_x|`, `p_tin = |D_x|/p`, the brief's formula, build cost.
pub fn instances() -> Vec<InstanceInfo> {
    CELLS
        .iter()
        .map(|cell| {
            let (cv, _g) = verified_curve(cell);
            let fb = build_fb(&cv, cell.n_cols);
            let ds = DiffSet::build(&cv, &fb);
            let n = cell.n_cols as f64;
            InstanceInfo {
                cell: *cell,
                d_x_size: ds.xs.len(),
                p_tin: ds.p_tin(cell.r),
                brief_formula: n * (n - 1.0) / (2.0 * cell.r as f64),
                pairhash_adds: ds.adds,
                pairhash_muls: ds.muls,
                pairhash_invs: ds.invs,
            }
        })
        .collect()
}

#[derive(Clone)]
pub struct MatrixRec {
    pub p: u64,
    pub bits: u32,
    pub n_cols: usize,
    pub rows_n: usize,
    pub arm: &'static str,
    pub rep: usize,
    pub rank_uf: usize,
    pub rank_gauss: usize,
    pub giant: usize,
    pub components: usize,
    pub balanced: usize,
    pub tree_components: usize,
    pub cols_touched: usize,
    pub distinct_pairs: usize,
    pub core_rows: usize,
    pub probes: usize,
    pub dup_targets: usize,
    pub shortfall: bool,
    pub targets_used: usize,
    pub max_rows_per_target: usize,
    pub overlap_count: Option<f64>,
    pub overlap_rate: Option<f64>,
    pub link_frac: Option<f64>,
    pub link1_frac: Option<f64>,
    pub orbit_degree: Option<f64>,
    pub t_in_diffset: Option<bool>,
    pub k1_linkable: Option<usize>,
    pub toutv_draws: usize,
    pub tinv_pair: Option<(usize, usize)>,
    pub rank_full: Option<usize>,
    pub rank_gain: Option<usize>,
    pub carrier_draws: usize,
    pub setup_adds: u64,
    pub setup_muls: u64,
    pub setup_invs: u64,
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
    pub t_scalar: u64,
    pub start_scalar: u64,
    pub wall_s: f64,
    pub rows_sha256: String,
}

impl MatrixRec {
    pub fn stat(&self, name: &str) -> Option<f64> {
        Some(match name {
            "rank" => self.rank_uf as f64,
            "giant" => self.giant as f64,
            "components" => self.components as f64,
            "balanced" => self.balanced as f64,
            "cols_touched" => self.cols_touched as f64,
            "distinct_pairs" => self.distinct_pairs as f64,
            "core_rows" => self.core_rows as f64,
            "probes" => self.probes as f64,
            "targets_used" => self.targets_used as f64,
            "max_rows_per_target" => self.max_rows_per_target as f64,
            "overlap_count" => self.overlap_count?,
            "overlap_rate" => self.overlap_rate?,
            "link_frac" => self.link_frac?,
            "link1_frac" => self.link1_frac?,
            "orbit_degree" => self.orbit_degree?,
            "rank_full" => self.rank_full? as f64,
            "rank_gain" => self.rank_gain? as f64,
            "giant_frac" => self.giant as f64 / self.n_cols as f64,
            "k1_linkable" => self.k1_linkable? as f64,
            other => panic!("unknown statistic {}", other),
        })
    }
    pub fn to_json(&self) -> J {
        let opt = |v: Option<f64>| match v {
            Some(x) => J::N(x),
            None => J::Null,
        };
        J::obj(vec![
            ("p", J::U(self.p)),
            ("bits", J::U(self.bits as u64)),
            ("n_cols", J::U(self.n_cols as u64)),
            ("rows", J::U(self.rows_n as u64)),
            ("arm", J::s(self.arm)),
            ("rep", J::U(self.rep as u64)),
            ("rank_uf", J::U(self.rank_uf as u64)),
            ("rank_gauss", J::U(self.rank_gauss as u64)),
            ("rank_per_row", J::N(self.rank_uf as f64 / self.rows_n as f64)),
            ("giant", J::U(self.giant as u64)),
            ("giant_frac", J::N(self.giant as f64 / self.n_cols as f64)),
            ("components", J::U(self.components as u64)),
            ("balanced", J::U(self.balanced as u64)),
            ("tree_components", J::U(self.tree_components as u64)),
            ("cols_touched", J::U(self.cols_touched as u64)),
            ("distinct_pairs", J::U(self.distinct_pairs as u64)),
            ("core_rows", J::U(self.core_rows as u64)),
            ("probes", J::U(self.probes as u64)),
            ("dup_targets", J::U(self.dup_targets as u64)),
            ("shortfall", J::B(self.shortfall)),
            ("targets_used", J::U(self.targets_used as u64)),
            ("max_rows_per_target", J::U(self.max_rows_per_target as u64)),
            ("overlap_count", opt(self.overlap_count)),
            ("overlap_rate", opt(self.overlap_rate)),
            ("link_frac", opt(self.link_frac)),
            ("link1_frac", opt(self.link1_frac)),
            ("orbit_degree", opt(self.orbit_degree)),
            ("t_in_diffset", match self.t_in_diffset {
                Some(b) => J::B(b),
                None => J::Null,
            }),
            ("k1_linkable", match self.k1_linkable {
                Some(n) => J::U(n as u64),
                None => J::Null,
            }),
            ("toutv_draws", J::U(self.toutv_draws as u64)),
            ("tinv_pair", match self.tinv_pair {
                Some((a, b)) => J::A(vec![J::U(a as u64), J::U(b as u64)]),
                None => J::Null,
            }),
            ("rank_full", match self.rank_full {
                Some(n) => J::U(n as u64),
                None => J::Null,
            }),
            ("rank_gain", match self.rank_gain {
                Some(n) => J::U(n as u64),
                None => J::Null,
            }),
            ("carrier_draws", J::U(self.carrier_draws as u64)),
            ("setup_adds", J::U(self.setup_adds)),
            ("setup_muls", J::U(self.setup_muls)),
            ("setup_invs", J::U(self.setup_invs)),
            ("adds", J::U(self.adds)),
            ("muls", J::U(self.muls)),
            ("invs", J::U(self.invs)),
            ("t_scalar", J::U(self.t_scalar)),
            ("start_scalar", J::U(self.start_scalar)),
            ("wall_s", J::N(self.wall_s)),
            ("rows_sha256", J::s(&self.rows_sha256)),
        ])
    }
}

pub fn rows_hash(rows: &[Row]) -> String {
    let mut s = String::with_capacity(rows.len() * 12);
    for r in rows {
        for (c, v) in r {
            s.push_str(&format!("{}:{},", c, v));
        }
        s.push(';');
    }
    sha256_hex(s.as_bytes())
}

pub(crate) fn seeds_of(cell: &Cell, rep: usize) -> Seeds {
    seeds_for(cell.p, rep, ROOT, ROOT_8170)
}

fn x_scalar(cv: &Curve, seeds: &Seeds) -> u64 {
    1 + Rng::new(seeds.dlp_target).below(cv.r - 1)
}

/// Base statistics of a row set (factor-base projection), shared by every arm.
fn base_stats(mut rec: MatrixRec, rows: &[Row], cv: &Curve) -> MatrixRec {
    let n_cols = rec.n_cols;
    let g = graph_stats(rows, n_cols);
    let rk = rank_sparse(&to_srows(rows, cv.r), cv.r);
    assert_eq!(g.rank_uf, rk, "identity I failed for p={} arm {} rep {}", rec.p, rec.arm, rec.rep);
    rec.rank_uf = g.rank_uf;
    rec.rank_gauss = rk;
    rec.giant = g.giant;
    rec.components = g.components;
    rec.balanced = g.balanced;
    rec.tree_components = g.tree_components;
    rec.cols_touched = g.cols_touched;
    rec.distinct_pairs = g.distinct_pairs;
    rec.core_rows = g.core_rows;
    rec.rows_sha256 = rows_hash(rows);
    rec
}

fn finish(mut rec: MatrixRec, rows: &[Row], row_targets: &[usize], probes: usize, t0: Instant) -> MatrixRec {
    let per = rows_per_probe(row_targets, probes);
    rec.targets_used = per.iter().filter(|v| !v.is_empty()).count();
    rec.max_rows_per_target = per.iter().map(Vec::len).max().unwrap_or(0);
    let (count, rate) = consecutive_overlap(rows, row_targets);
    rec.overlap_count = count;
    rec.overlap_rate = rate;
    rec.wall_s = t0.elapsed().as_secs_f64();
    rec
}

fn blank(cell: &Cell, arm: Arm, rep: usize) -> MatrixRec {
    MatrixRec {
        p: cell.p,
        bits: cell.bits,
        n_cols: cell.n_cols,
        rows_n: cell.rows,
        arm: arm.name(),
        rep,
        rank_uf: 0,
        rank_gauss: 0,
        giant: 0,
        components: 0,
        balanced: 0,
        tree_components: 0,
        cols_touched: 0,
        distinct_pairs: 0,
        core_rows: 0,
        probes: 0,
        dup_targets: 0,
        shortfall: false,
        targets_used: 0,
        max_rows_per_target: 0,
        overlap_count: None,
        overlap_rate: None,
        link_frac: None,
        link1_frac: None,
        orbit_degree: None,
        t_in_diffset: None,
        k1_linkable: None,
        toutv_draws: 0,
        tinv_pair: None,
        rank_full: None,
        rank_gain: None,
        carrier_draws: 0,
        setup_adds: 0,
        setup_muls: 0,
        setup_invs: 0,
        adds: 0,
        muls: 0,
        invs: 0,
        t_scalar: 0,
        start_scalar: 0,
        wall_s: 0.0,
        rows_sha256: String::new(),
    }
}

/// Measure one harvested arm (a–d); returns the record and the harvest (reused by e and f).
pub fn measure_harvested(
    cell: &Cell,
    cv: &Curve,
    g: Pt,
    fb: &[Pt],
    ds: &DiffSet,
    arm: Arm,
    rep: usize,
) -> (MatrixRec, Harvest) {
    let t0 = Instant::now();
    let seeds = seeds_of(cell, rep);
    let h = harvest(cv, g, fb, ds, arm, cell.rows, cell.window, &seeds);
    let mut rec = blank(cell, arm, rep);
    rec = base_stats(rec, &h.rows, cv);
    rec.probes = h.probes;
    rec.dup_targets = h.dup_targets;
    rec.shortfall = h.shortfall;
    rec.setup_adds = h.setup_adds;
    rec.setup_muls = h.setup_muls;
    rec.setup_invs = h.setup_invs;
    rec.adds = h.adds;
    rec.muls = h.muls;
    rec.invs = h.invs;
    rec.t_scalar = h.t_scalar;
    rec.start_scalar = h.start_scalar;
    rec.t_in_diffset = Some(h.t_in_diffset);
    rec.tinv_pair = h.tinv_pair;
    rec.toutv_draws = h.toutv_draws;
    if arm.is_ap() {
        // the frozen AP rows reproduce #8170's when the step is #8170's (arm a)
        let mult = step_multiples(cv, h.t_point, cell.window);
        let ls = link_stats(cv, fb, &h.rows, &h.row_window_idx, &mult, h.probes, cell.window);
        rec.link_frac = Some(ls.link_frac);
        rec.link1_frac = Some(ls.link1_frac);
        rec.orbit_degree = Some(ls.orbit_degree);
        rec.k1_linkable = Some(k1_linkable(cv, fb, h.t_point));
        if arm == Arm::ApToutV {
            assert_eq!(ls.link1_frac, 0.0, "T ∉ D forbids lag-1 links (lean/ApMechanism.lean)");
            assert_eq!(rec.k1_linkable, Some(0));
        }
        if arm == Arm::ApTinV {
            assert!(rec.k1_linkable.unwrap() >= 2);
        }
    }
    rec = finish(rec, &h.rows, &h.row_targets, h.probes, t0);
    (rec, h)
}

/// Derive arms (e) and (f) from the harvest of arm (a): same targets, same rows, other carrier.
pub fn measure_derived(
    cell: &Cell,
    cv: &Curve,
    base: &Harvest,
    base_rec: &MatrixRec,
    arm: Arm,
    rep: usize,
) -> MatrixRec {
    let t0 = Instant::now();
    assert!(matches!(arm, Arm::ApNoQ | Arm::ApRandRep));
    let seeds = seeds_of(cell, rep);
    let x = x_scalar(cv, &seeds);
    let mut rec = blank(cell, arm, rep);
    rec = base_stats(rec, &base.rows, cv);
    assert_eq!(rec.rows_sha256, base_rec.rows_sha256, "{} shares the factor-base projection with (a)", arm.name());
    rec.probes = base.probes;
    rec.dup_targets = base.dup_targets;
    rec.shortfall = base.shortfall;
    rec.setup_adds = base.setup_adds;
    rec.setup_muls = base.setup_muls;
    rec.setup_invs = base.setup_invs;
    rec.adds = base.adds;
    rec.muls = base.muls;
    rec.invs = base.invs;
    rec.t_scalar = base.t_scalar;
    rec.start_scalar = base.start_scalar;
    rec.t_in_diffset = Some(base.t_in_diffset);
    rec.link_frac = base_rec.link_frac;
    rec.link1_frac = base_rec.link1_frac;
    rec.orbit_degree = base_rec.orbit_degree;
    rec.k1_linkable = base_rec.k1_linkable;
    rec = finish(rec, &base.rows, &base.row_targets, base.probes, t0);
    let car = carrier::build(base, arm, cv.r, cell.n_cols, x, &seeds);
    rec.carrier_draws = car.draws;
    rec.rank_full = Some(rank_sparse(&car.srows, cv.r));
    rec.rank_gain = Some(rec.rank_full.unwrap() - rec.rank_uf);
    rec.wall_s = t0.elapsed().as_secs_f64();
    rec
}

/// The carrier matrix of a harvested arm (a–d).
pub fn measure_carrier(cell: &Cell, cv: &Curve, h: &Harvest, rec: &mut MatrixRec, rep: usize) {
    let seeds = seeds_of(cell, rep);
    let x = x_scalar(cv, &seeds);
    let arm = Arm::parse(rec.arm).unwrap();
    let car = carrier::build(h, arm, cv.r, cell.n_cols, x, &seeds);
    rec.carrier_draws = car.draws;
    rec.rank_full = Some(rank_sparse(&car.srows, cv.r));
    rec.rank_gain = Some(rec.rank_full.unwrap() - rec.rank_uf);
}

/// The matched Erdos-Renyi null (arm g).
pub fn measure_er(cell: &Cell, cv: &Curve, rep: usize) -> MatrixRec {
    let t0 = Instant::now();
    let seeds = seeds_of(cell, rep);
    let rows = er_null(cell.rows, cell.n_cols, seeds.er_null);
    let mut rec = blank(cell, Arm::ErNull, rep);
    rec = base_stats(rec, &rows, cv);
    rec.probes = 0;
    rec = finish(rec, &rows, &(0..rows.len()).map(|i| i / 3).collect::<Vec<usize>>(), rows.len().div_ceil(3), t0);
    rec.overlap_count = None;
    rec.overlap_rate = None;
    rec.targets_used = 0;
    rec.max_rows_per_target = 0;
    rec
}

/// One full cell × rep: every arm.
pub fn measure_all(cell: &Cell, cv: &Curve, g: Pt, fb: &[Pt], ds: &DiffSet, rep: usize) -> Vec<MatrixRec> {
    let mut out = Vec::with_capacity(7);
    let (mut rec_a, h_a) = measure_harvested(cell, cv, g, fb, ds, Arm::ApChain, rep);
    measure_carrier(cell, cv, &h_a, &mut rec_a, rep);
    let rec_e = measure_derived(cell, cv, &h_a, &rec_a, Arm::ApNoQ, rep);
    let rec_f = measure_derived(cell, cv, &h_a, &rec_a, Arm::ApRandRep, rep);
    out.push(rec_a);
    out.push(rec_e);
    out.push(rec_f);
    for arm in [Arm::ApTinV, Arm::ApToutV, Arm::Iid] {
        let (mut rec, h) = measure_harvested(cell, cv, g, fb, ds, arm, rep);
        measure_carrier(cell, cv, &h, &mut rec, rep);
        out.push(rec);
    }
    out.push(measure_er(cell, cv, rep));
    out
}

pub struct PanelOut {
    pub panel: String,
    pub reps: Vec<usize>,
    pub recs: Vec<MatrixRec>,
    pub wall_s: f64,
    pub instances: Vec<InstanceInfo>,
    pub aa: (usize, usize),
    pub replay_byte_identical: bool,
}

impl PanelOut {
    fn series(&self, stat: &str, arm: &str, p: u64) -> Option<Vec<f64>> {
        let v: Vec<f64> = self
            .recs
            .iter()
            .filter(|r| r.arm == arm && r.p == p)
            .filter_map(|r| r.stat(stat))
            .collect();
        if v.len() == self.reps.len() {
            Some(v)
        } else {
            None
        }
    }
    pub fn cells_jsonl(&self) -> String {
        let mut s = String::new();
        for r in &self.recs {
            s.push_str(&r.to_json().to_string_compact());
            s.push('\n');
        }
        s
    }

    /// The A/A control against #8170's committed per-cell receipts (fixture `tests/fixtures/ap8170_primary.jsonl`,
    /// which covers the primary reps only). Returns `(matched, present)`: `present` counts the fixture
    /// records whose `(p, rep, arm)` occurs in this panel, so a panel without primary reps is vacuous.
    pub fn aa_check(&self) -> (usize, usize) {
        let txt = include_str!("../tests/fixtures/ap8170_primary.jsonl");
        let recs = parse_jsonl(txt).expect("fixture parses");
        let mut ok = 0usize;
        let mut present = 0usize;
        for f in &recs {
            let p = f.get("p").unwrap().as_u64().unwrap();
            let rep = f.get("rep").unwrap().as_u64().unwrap() as usize;
            let arm = f.get("arm").unwrap().as_str().unwrap();
            let want = |k: &str| f.get(k).unwrap().clone();
            let got = self.recs.iter().find(|r| r.p == p && r.rep == rep && r.arm == arm);
            let Some(r) = got else { continue };
            present += 1;
            let same = want("rows_sha256").as_str() == Some(r.rows_sha256.as_str())
                && want("rank_uf").as_u64() == Some(r.rank_uf as u64)
                && want("rank_gauss").as_u64() == Some(r.rank_gauss as u64)
                && want("giant").as_u64() == Some(r.giant as u64)
                && want("components").as_u64() == Some(r.components as u64)
                && want("probes").as_u64() == Some(r.probes as u64)
                && want("t_scalar").as_u64() == Some(r.t_scalar)
                && want("start_scalar").as_u64() == Some(r.start_scalar);
            if same {
                ok += 1;
            }
        }
        (ok, present)
    }

    fn cmp(&self, p: u64, stat: &'static str, a: &'static str, b: &'static str) -> Option<Cmp> {
        let sa = self.series(stat, a, p)?;
        let sb = self.series(stat, b, p)?;
        let (d, degen) = cohen_d(&sa, &sb);
        let (t, df, pw) = welch_t(&sa, &sb);
        let pp = permutation_p(&sa, &sb, PERMUTATIONS, child_seed(&format!("perm|p={}|{}|{}|{}", p, a, b, stat), ROOT));
        Some(Cmp { p, stat, a, b, d, degenerate: degen, t, df, p_welch: pw, p_perm: pp, n_a: sa.len(), n_b: sb.len() })
    }

    pub fn comparisons(&self) -> Vec<Cmp> {
        let mut out = Vec::new();
        for cell in &CELLS {
            for &stat in &STATS {
                for &(a, b) in &PAIRS {
                    if let Some(c) = self.cmp(cell.p, stat, a, b) {
                        out.push(c);
                    }
                }
            }
        }
        out
    }

    fn d_of(&self, cmps: &[Cmp], p: u64, stat: &str, a: &str, b: &str) -> Option<f64> {
        cmps.iter().find(|c| c.p == p && c.stat == stat && c.a == a && c.b == b).map(|c| c.d)
    }
    fn count(&self, cmps: &[Cmp], stat: &str, a: &str, b: &str, pred: &dyn Fn(f64) -> bool) -> usize {
        CELLS.iter().filter(|cell| self.d_of(cmps, cell.p, stat, a, b).map(pred).unwrap_or(false)).count()
    }
    fn d_vec(&self, cmps: &[Cmp], stat: &str, a: &str, b: &str) -> Vec<f64> {
        CELLS.iter().filter_map(|cell| self.d_of(cmps, cell.p, stat, a, b)).collect()
    }

    fn within_a(&self) -> Vec<J> {
        CELLS
            .iter()
            .filter_map(|cell| {
                let (mut zero, mut one): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
                for r in self.recs.iter().filter(|r| r.p == cell.p && r.arm == "ap_chain") {
                    let f = r.giant as f64 / r.n_cols as f64;
                    if r.t_in_diffset == Some(false) {
                        zero.push(f)
                    } else {
                        one.push(f)
                    }
                }
                if zero.len() < 2 || one.len() < 2 {
                    return None;
                }
                let (d, degen) = cohen_d(&one, &zero);
                Some(J::obj(vec![
                    ("p", J::U(cell.p)),
                    ("n_t_out_of_d", J::U(zero.len() as u64)),
                    ("n_t_in_d", J::U(one.len() as u64)),
                    ("giant_frac_mean_t_out", J::N(mean(&zero))),
                    ("giant_frac_mean_t_in", J::N(mean(&one))),
                    ("d_in_vs_out", J::N(d)),
                    ("degenerate", J::B(degen)),
                ]))
            })
            .collect()
    }

    /// Apply the pre-registered rules; returns (json, decision word).
    pub fn decisions(&self, cmps: &[Cmp]) -> (J, String) {
        let ge3neg = |d: f64| d <= -3.0;
        let lt3 = |d: f64| d.abs() < 3.0;
        let lt1 = |d: f64| d.abs() < 1.0;
        let dv = |stat: &str, a: &str, b: &str| self.d_vec(cmps, stat, a, b);
        let jv = |v: &[f64]| J::A(v.iter().map(|x| J::N(*x)).collect());

        // R0
        let r0_count = self.count(cmps, "giant", "ap_chain", "iid", &ge3neg);
        let r0 = r0_count >= 4 && self.aa.0 == self.aa.1; // (matched, present): vacuous when present = 0
        // P1
        let d_a = dv("giant", "ap_chain", "iid");
        let p1a = d_a.windows(2).all(|w| w[0].abs() >= w[1].abs() - 1e-12) && d_a.len() == 5;
        let p_tin: Vec<f64> = self.instances.iter().map(|i| i.p_tin).collect();
        let abs_d: Vec<f64> = d_a.iter().map(|x| x.abs()).collect();
        let rho = spearman(&p_tin, &abs_d);
        let p1b = self.count(cmps, "giant", "ap_chain_TinV", "iid", &ge3neg) == 5;
        let p1c_count = self.count(cmps, "giant", "ap_chain_ToutV", "iid", &ge3neg);
        let p1c = self.count(cmps, "giant", "ap_chain_ToutV", "iid", &lt3) == 5;
        let h1 = if p1a && p1b && p1c {
            "H1 identified"
        } else if p1c_count >= 3 {
            "H1 excluded (the effect survives with T outside the difference set)"
        } else {
            "H1 not supported"
        };
        // P2
        let p2lit: Vec<J> = ["ap_chain_noQ", "ap_chain_randrep"]
            .iter()
            .map(|x| {
                let a: &'static str = x;
                let removes = self.count(cmps, "rank", a, "iid", &lt3) >= 4;
                let keeps = self.count(cmps, "giant", a, "iid", &ge3neg) >= 4;
                J::obj(vec![
                    ("arm", J::s(a)),
                    ("removes_rank_deficit", J::B(removes)),
                    ("keeps_giant_effect", J::B(keeps)),
                    ("rank_d_vs_iid", jv(&dv("rank", a, "iid"))),
                    ("giant_d_vs_iid", jv(&dv("giant", a, "iid"))),
                ])
            })
            .collect();
        // frozen form: d(rank_gain, a vs f) <= -3 at 5 of 5 sizes; PAIRS carries the pair as (f, a), so the
        // sign flips: d(randrep vs ap_chain) >= 3 at 5 of 5 sizes
        let gain = dv("rank_gain", "ap_chain_randrep", "ap_chain");
        let p2carrier = gain.len() == 5 && gain.iter().all(|d| *d >= 3.0);
        let carrier_claim = if p2carrier { "carrier claim supported" } else { "carrier claim not supported" };
        let h2 = if r0 { "H2 excluded as the mechanism of the factor-base effect" } else { "H2 not decided (R0 failed)" };
        // P3
        let link1_c_zero = self.recs.iter().filter(|r| r.arm == "ap_chain_ToutV").all(|r| r.link1_frac == Some(0.0));
        let p3a = self.count(cmps, "overlap_rate", "ap_chain_TinV", "iid", &|d: f64| d >= 3.0) == 5;
        let p3b = link1_c_zero;
        let p3c = p1c;
        let h3 = if p3a && p3b && p3c {
            "H3 identified"
        } else if link1_c_zero && p1c_count >= 3 {
            "H3 excluded (the effect exists with zero same-sign lag-1 linkage)"
        } else {
            "H3 not supported"
        };
        // O
        let o1 = p1c_count == 5;
        let o2 = self.count(cmps, "link_frac", "ap_chain_ToutV", "ap_chain", &lt1) == 5;
        let orbit_fit: Vec<J> = CELLS
            .iter()
            .map(|cell| {
                let fit = |arm: &str| -> Option<(f64, f64, f64)> {
                    let od = self.series("orbit_degree", arm, cell.p)?;
                    let pr = self.series("probes", arm, cell.p)?;
                    let pred = 4.0 * mean(&pr) * cell.n_cols as f64 / cell.r as f64;
                    Some((mean(&od), pred, (mean(&od) - pred).abs() / pred))
                };
                let fa = fit("ap_chain");
                let fc = fit("ap_chain_ToutV");
                J::obj(vec![
                    ("p", J::U(cell.p)),
                    ("ap_chain", opt3(fa)),
                    ("ap_chain_ToutV", opt3(fc)),
                ])
            })
            .collect();
        let fit_ok = |arm: &str| {
            CELLS.iter().all(|cell| {
                let od = self.series("orbit_degree", arm, cell.p);
                let pr = self.series("probes", arm, cell.p);
                match (od, pr) {
                    (Some(od), Some(pr)) => {
                        let pred = 4.0 * mean(&pr) * cell.n_cols as f64 / cell.r as f64;
                        (mean(&od) - pred).abs() / pred < 0.10
                    }
                    _ => false,
                }
            })
        };
        let o3 = fit_ok("ap_chain") && fit_ok("ap_chain_ToutV");
        let o4 = link1_c_zero;
        let orbit = if o1 && o2 && o3 && o4 { "O supported" } else { "O not supported" };
        let supported = [h1 == "H1 identified", h3 == "H3 identified", orbit == "O supported"]
            .iter()
            .filter(|&&b| b)
            .count();
        let decision = if !r0 {
            "not replicated".to_string()
        } else if supported == 1 && h2.starts_with("H2 excluded") {
            "mechanism identified".to_string()
        } else if supported > 1 {
            "several mechanisms".to_string()
        } else {
            "none identified".to_string()
        };
        let name = if decision == "mechanism identified" {
            if h1 == "H1 identified" {
                "difference set (T ∈ V − V, lag 1)"
            } else if h3 == "H3 identified" {
                "row linkage (edge overlap of consecutive targets)"
            } else {
                "step-orbit linkage (weight-2 relations of [k]T over all small lags)"
            }
        } else {
            ""
        };
        let json = J::obj(vec![
            ("R0", J::obj(vec![
                ("giant_d_ap_chain_vs_iid", jv(&d_a)),
                ("sizes_with_d_le_minus3", J::U(r0_count as u64)),
                ("aa_fixture_matched", J::U(self.aa.0 as u64)),
                ("aa_fixture_present", J::U(self.aa.1 as u64)),
                ("passes", J::B(r0)),
            ])),
            ("P1", J::obj(vec![
                ("P1a_tracks_p_tin", J::B(p1a)),
                ("spearman_p_tin_vs_abs_d", J::N(rho)),
                ("p_tin", jv(&p_tin)),
                ("abs_d_giant_ap_chain_vs_iid", jv(&abs_d)),
                ("P1b_TinV_effect_at_all_sizes", J::B(p1b)),
                ("giant_d_TinV_vs_iid", jv(&dv("giant", "ap_chain_TinV", "iid"))),
                ("P1c_ToutV_no_effect_at_all_sizes", J::B(p1c)),
                ("giant_d_ToutV_vs_iid", jv(&dv("giant", "ap_chain_ToutV", "iid"))),
                ("sizes_ToutV_shows_effect", J::U(p1c_count as u64)),
                ("within_ap_chain_t_in_vs_out", J::A(self.within_a())),
                ("verdict", J::s(h1)),
            ])),
            ("P2", J::obj(vec![
                ("literal", J::A(p2lit)),
                ("rank_gain_d_randrep_vs_ap_chain", jv(&gain)),
                ("sizes_with_d_ge3", J::U(gain.iter().filter(|d| **d >= 3.0).count() as u64)),
                ("rank_gain_means_affine", jv(&mean_vec(self, "rank_gain", "ap_chain"))),
                ("rank_gain_means_noQ", jv(&mean_vec(self, "rank_gain", "ap_chain_noQ"))),
                ("rank_gain_means_randrep", jv(&mean_vec(self, "rank_gain", "ap_chain_randrep"))),
                ("rank_gain_means_iid", jv(&mean_vec(self, "rank_gain", "iid"))),
                ("carrier_form_supported", J::B(p2carrier)),
                ("carrier_statement", J::s(carrier_claim)),
                ("verdict", J::s(h2)),
            ])),
            ("P3", J::obj(vec![
                ("P3a_overlap_rate_TinV_vs_iid_ge3_all_sizes", J::B(p3a)),
                ("overlap_rate_d_TinV_vs_iid", jv(&dv("overlap_rate", "ap_chain_TinV", "iid"))),
                ("overlap_rate_d_ToutV_vs_iid", jv(&dv("overlap_rate", "ap_chain_ToutV", "iid"))),
                ("overlap_rate_d_ap_chain_vs_iid", jv(&dv("overlap_rate", "ap_chain", "iid"))),
                ("P3b_link1_frac_ToutV_zero_everywhere", J::B(p3b)),
                ("P3c_ToutV_no_effect", J::B(p3c)),
                ("verdict", J::s(h3)),
            ])),
            ("O", J::obj(vec![
                ("O1_ToutV_effect_all_sizes", J::B(o1)),
                ("O2_link_frac_ToutV_equals_ap_chain", J::B(o2)),
                ("link_frac_d_ToutV_vs_ap_chain", jv(&dv("link_frac", "ap_chain_ToutV", "ap_chain"))),
                ("O3_orbit_degree_fit", J::B(o3)),
                ("orbit_fit", J::A(orbit_fit)),
                ("O4_link1_ToutV_zero", J::B(o4)),
                ("verdict", J::s(orbit)),
            ])),
            ("supported_count", J::U(supported as u64)),
            ("mechanism", J::s(name)),
            ("decision", J::s(&decision)),
        ]);
        (json, decision)
    }

    pub fn summary_json(&self, protocol_sha: &str, seeds_sha: &str, src_sha: &str) -> J {
        let cmps = self.comparisons();
        let (decisions, decision) = self.decisions(&cmps);
        let cells = self.cells_jsonl();
        let arm_summaries: Vec<J> = CELLS
            .iter()
            .flat_map(|cell| {
                crate::harvest::ARMS.iter().map(move |arm| {
                    let recs: Vec<&MatrixRec> =
                        self.recs.iter().filter(|r| r.p == cell.p && r.arm == arm.name()).collect();
                    let mut o: Vec<(String, J)> = vec![
                        ("p".to_string(), J::U(cell.p)),
                        ("bits".to_string(), J::U(cell.bits as u64)),
                        ("n_cols".to_string(), J::U(cell.n_cols as u64)),
                        ("arm".to_string(), J::s(arm.name())),
                        ("reps".to_string(), J::U(recs.len() as u64)),
                    ];
                    for stat in STATS {
                        let v: Vec<f64> = recs.iter().filter_map(|r| r.stat(stat)).collect();
                        if !v.is_empty() {
                            o.push((format!("{}_mean", stat), J::N(mean(&v))));
                            o.push((format!("{}_sd", stat), J::N(sd(&v))));
                        }
                    }
                    o.push(("shortfall_any".to_string(), J::B(recs.iter().any(|r| r.shortfall))));
                    o.push(("identity_i_mismatches".to_string(), J::U(recs.iter().filter(|r| r.rank_uf != r.rank_gauss).count() as u64)));
                    J::O(o)
                })
            })
            .collect();
        let comparisons: Vec<J> = cmps
            .iter()
            .map(|c| {
                J::obj(vec![
                    ("p", J::U(c.p)),
                    ("stat", J::s(c.stat)),
                    ("a", J::s(c.a)),
                    ("b", J::s(c.b)),
                    ("d", J::N(c.d)),
                    ("degenerate", J::B(c.degenerate)),
                    ("welch_t", J::N(c.t)),
                    ("df", J::N(c.df)),
                    ("p_welch", J::N(c.p_welch)),
                    ("p_perm", J::N(c.p_perm)),
                ])
            })
            .collect();
        let aa_counts = {
            // calibration: the pair (ap_chain_noQ, ap_chain) is identical by construction on every factor-base
            // statistic, so any |d| >= 1 there is a harness defect; the carrier statistics may differ.
            let sel: Vec<&Cmp> = cmps.iter().filter(|c| c.a == "ap_chain_noQ" && c.b == "ap_chain").collect();
            let fb_sel: Vec<f64> = sel.iter().filter(|c| c.stat != "rank_full" && c.stat != "rank_gain").map(|c| c.d).collect();
            let cnt = |v: &[f64], t: f64| v.iter().filter(|d| d.abs() >= t).count();
            J::obj(vec![
                ("pair", J::s("ap_chain_noQ vs ap_chain, factor-base statistics (identity by construction)")),
                ("n_comparisons", J::U(fb_sel.len() as u64)),
                ("abs_d_ge1", J::U(cnt(&fb_sel, 1.0) as u64)),
                ("abs_d_ge2", J::U(cnt(&fb_sel, 2.0) as u64)),
                ("abs_d_ge3", J::U(cnt(&fb_sel, 3.0) as u64)),
            ])
        };
        let costs: Vec<J> = CELLS
            .iter()
            .map(|cell| {
                let cost = |arm: &str| -> J {
                    let recs: Vec<&MatrixRec> = self.recs.iter().filter(|r| r.p == cell.p && r.arm == arm).collect();
                    J::obj(vec![
                        ("arm", J::s(arm)),
                        ("setup_adds", J::N(mean_u(recs.iter().map(|r| r.setup_adds).collect::<Vec<_>>()))),
                        ("setup_muls", J::N(mean_u(recs.iter().map(|r| r.setup_muls).collect::<Vec<_>>()))),
                        ("setup_invs", J::N(mean_u(recs.iter().map(|r| r.setup_invs).collect::<Vec<_>>()))),
                        ("adds", J::N(mean_u(recs.iter().map(|r| r.adds).collect::<Vec<_>>()))),
                        ("muls", J::N(mean_u(recs.iter().map(|r| r.muls).collect::<Vec<_>>()))),
                        ("invs", J::N(mean_u(recs.iter().map(|r| r.invs).collect::<Vec<_>>()))),
                        ("wall_s", J::N(mean(&recs.iter().map(|r| r.wall_s).collect::<Vec<_>>()))),
                    ])
                };
                J::obj(vec![
                    ("p", J::U(cell.p)),
                    ("pair_hash_adds_once", J::U(self.instances.iter().find(|i| i.cell.p == cell.p).unwrap().pairhash_adds)),
                    ("ap_chain", cost("ap_chain")),
                    ("ap_chain_TinV", cost("ap_chain_TinV")),
                    ("ap_chain_ToutV", cost("ap_chain_ToutV")),
                    ("iid", cost("iid")),
                ])
            })
            .collect();
        J::obj(vec![
            ("schema", J::s("apm.results/v1")),
            ("study", J::s(STUDY)),
            ("follows_up", J::s("isogeny-labs/crypto#8170")),
            ("panel", J::s(&self.panel)),
            ("protocol_sha256", J::s(protocol_sha)),
            ("seeds_sha256", J::s(seeds_sha)),
            ("sources_sha256", J::s(src_sha)),
            ("root", J::s(ROOT)),
            ("root_8170", J::s(ROOT_8170)),
            ("permutations", J::U(PERMUTATIONS as u64)),
            ("reps", J::A(self.reps.iter().map(|r| J::U(*r as u64)).collect())),
            ("wall_s", J::N(self.wall_s)),
            ("cells_jsonl_sha256", J::s(&sha256_hex(cells.as_bytes()))),
            ("censored_cells", J::A(vec![])),
            ("replay_byte_identical", J::B(self.replay_byte_identical)),
            ("aa_fixture", J::obj(vec![("matched", J::U(self.aa.0 as u64)), ("present", J::U(self.aa.1 as u64))])),
            ("instances", J::A(self.instances.iter().map(instance_json).collect())),
            ("arm_summaries", J::A(arm_summaries)),
            ("comparisons", J::A(comparisons)),
            ("calibration", J::A(vec![aa_counts])),
            ("costs", J::A(costs)),
            ("decisions", decisions),
            ("decision", J::s(&decision)),
        ])
    }
}

fn mean_vec(panel: &PanelOut, stat: &str, arm: &str) -> Vec<f64> {
    CELLS.iter().filter_map(|c| panel.series(stat, arm, c.p).map(|v| mean(&v))).collect()
}

fn mean_u(v: Vec<u64>) -> f64 {
    if v.is_empty() {
        f64::NAN
    } else {
        v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64
    }
}

fn opt3(v: Option<(f64, f64, f64)>) -> J {
    match v {
        Some((m, p, e)) => J::obj(vec![("orbit_degree_mean", J::N(m)), ("predicted", J::N(p)), ("rel_err", J::N(e))]),
        None => J::Null,
    }
}

fn instance_json(i: &InstanceInfo) -> J {
    J::obj(vec![
        ("p", J::U(i.cell.p)),
        ("bits", J::U(i.cell.bits as u64)),
        ("n_cols", J::U(i.cell.n_cols as u64)),
        ("d_x_size", J::U(i.d_x_size as u64)),
        ("p_tin", J::N(i.p_tin)),
        ("brief_formula_n_n_minus_1_over_2r", J::N(i.brief_formula)),
        ("pairhash_adds", J::U(i.pairhash_adds)),
        ("pairhash_muls", J::U(i.pairhash_muls)),
        ("pairhash_invs", J::U(i.pairhash_invs)),
    ])
}

#[derive(Clone)]
pub struct Cmp {
    pub p: u64,
    pub stat: &'static str,
    pub a: &'static str,
    pub b: &'static str,
    pub d: f64,
    pub degenerate: bool,
    pub t: f64,
    pub df: f64,
    pub p_welch: f64,
    pub p_perm: f64,
    pub n_a: usize,
    pub n_b: usize,
}

/// Run one panel (reps offset..offset+n); with `replay` the panel is run twice and compared byte for byte.
pub fn run_panel(panel: &str, replay: bool) -> PanelOut {
    let (offset, n) = match panel {
        "primary" => (0usize, 10usize),
        "confirm" => (10, 10),
        "smoke" => (0, 1),
        _ => panic!("unknown panel {}", panel),
    };
    let t0 = Instant::now();
    let instances = instances();
    let pass = |cells: &[Cell]| -> Vec<MatrixRec> {
        let mut recs = Vec::new();
        for cell in cells {
            let (cv, g) = verified_curve(cell);
            let fb = build_fb(&cv, cell.n_cols);
            let ds = DiffSet::build(&cv, &fb);
            for rep in offset..offset + n {
                for r in measure_all(cell, &cv, g, &fb, &ds, rep) {
                    recs.push(r);
                }
            }
        }
        recs
    };
    let cells: Vec<Cell> = if panel == "smoke" { CELLS[..1].to_vec() } else { CELLS.to_vec() };
    let recs = pass(&cells);
    let replay_byte_identical = if replay {
        let again = pass(&cells);
        let strip = |rs: &[MatrixRec]| -> Vec<String> {
            rs.iter()
                .map(|r| {
                    let mut c = r.clone();
                    c.wall_s = 0.0;
                    c.to_json().to_string_compact()
                })
                .collect()
        };
        strip(&recs) == strip(&again)
    } else {
        false
    };
    let mut out = PanelOut {
        panel: panel.to_string(),
        reps: (offset..offset + n).collect(),
        recs,
        wall_s: t0.elapsed().as_secs_f64(),
        instances,
        aa: (0, 0),
        replay_byte_identical,
    };
    out.aa = out.aa_check();
    out
}

/// sha256 of every source file of the crate (sorted by path).
pub fn sources_sha256() -> String {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/src");
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().to_string())
        .filter(|n| n.ends_with(".rs"))
        .collect();
    names.sort();
    let mut h = String::new();
    for n in &names {
        let txt = std::fs::read_to_string(format!("{}/{}", dir, n)).unwrap();
        h.push_str(&format!("{}:{};", n, sha256_hex(txt.as_bytes())));
    }
    sha256_hex(h.as_bytes())
}

/// The per-cell comparison table used by the figure module: `(bits, mean, sd)` per arm and statistic.
pub type Series = (&'static str, Vec<SeriesItem>);
pub type SeriesItem = (u32, f64, f64);

pub fn figure_data(panel: &PanelOut, stat: &str) -> Vec<Series> {
    crate::harvest::ARMS
        .iter()
        .filter(|a| **a != Arm::ApNoQ)
        .map(|arm| {
            let pts = CELLS
                .iter()
                .filter_map(|c| panel.series(stat, arm.name(), c.p).map(|v| (c.bits, mean(&v), sd(&v))))
                .collect();
            (arm.name(), pts)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_instances_all_reproduce() {
        for c in &CELLS {
            let _ = verified_curve(c);
        }
    }

    #[test]
    fn a_smoke_cell_runs_and_identity_i_holds() {
        let cell = &CELLS[0];
        let (cv, g) = verified_curve(cell);
        let fb = build_fb(&cv, cell.n_cols);
        let ds = DiffSet::build(&cv, &fb);
        let mut gains = Vec::new();
        for r in measure_all(cell, &cv, g, &fb, &ds, 0) {
            assert_eq!(r.rank_uf, r.rank_gauss);
            assert!(!r.shortfall, "{} short", r.arm);
            if r.arm != "er_null" {
                let expect = match r.arm {
                    "iid" | "ap_chain_randrep" => 1,
                    _ => 0,
                };
                assert_eq!(r.rank_gain, Some(expect), "{} gain {:?}", r.arm, r.rank_gain);
                gains.push((r.arm, r.rank_gain));
            }
        }
        assert_eq!(gains.len(), 6);
    }

    /// The A/A against #8170's committed receipts, on the primary panel's first two sizes.
    #[test]
    fn aa_fixture_reproduces_two_sizes() {
        let mut recs = Vec::new();
        for cell in &CELLS[..2] {
            let (cv, g) = verified_curve(cell);
            let fb = build_fb(&cv, cell.n_cols);
            let ds = DiffSet::build(&cv, &fb);
            for rep in 0..10 {
                let (mut a, ha) = measure_harvested(cell, &cv, g, &fb, &ds, Arm::ApChain, rep);
                measure_carrier(cell, &cv, &ha, &mut a, rep);
                let (mut i, hi) = measure_harvested(cell, &cv, g, &fb, &ds, Arm::Iid, rep);
                measure_carrier(cell, &cv, &hi, &mut i, rep);
                recs.push(a);
                recs.push(i);
            }
        }
        let panel = PanelOut {
            panel: "test".into(),
            reps: (0..10).collect(),
            recs,
            wall_s: 0.0,
            instances: instances(),
            aa: (0, 0),
            replay_byte_identical: false,
        };
        let (ok, total) = panel.aa_check();
        // 20 ap_chain + 20 iid records exist in the fixture for the first two sizes; the rest are absent
        let _ = total;
        assert_eq!(ok, 40, "every fixture record with a matching record in the panel must reproduce");
    }
}
