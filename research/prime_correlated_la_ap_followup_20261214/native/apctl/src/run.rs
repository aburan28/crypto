//! Panel driver: runs the frozen cells, computes the frozen statistics and comparisons, applies the
//! pre-registered decision rules of PROTOCOL.md, and writes the receipts.
use crate::ec::{find_curve, generator, is_prime, Curve, Pt};
use crate::graph::graph_stats;
use crate::harvest::{
    build_fb, consecutive_overlap, er_null, harvest, planted_block, planted_star, Arm, Row, Seeds,
};
use crate::json::J;
use crate::linalg::rank_fp;
use crate::rho;
use crate::rng::child_seed;
use crate::sha256::sha256_hex;
use crate::stats::{cohen_d, mean, permutation_p, sd, welch_t};
use std::collections::BTreeMap;

pub const ROOT: &str = "0x20261214AFC0DE01";
pub const ROOT_AA: &str = "0x20261214AFC0DE0A";
pub const PERMUTATIONS: usize = 10_000;

/// The four instance sizes `PROTOCOL.md` inherits from isogeny-labs/crypto#8148; its decision rules are
/// phrased over exactly these, with the new 22-bit rung reported alongside.
pub const FROZEN_MAX_P: u64 = 1_048_573;

/// A frozen cell of the panel (SEEDS.json `cells` / `density_cells`).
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
    pub delta: f64,
    /// stream-name suffix; "" for the main ladder, "|nc=<n>" in the density sub-panel
    pub suffix: &'static str,
}

pub const ARMS: [Arm; 14] = [
    Arm::Iid,
    Arm::IidAa,
    Arm::ErNull,
    Arm::ApChain,
    Arm::ApShuffled,
    Arm::ApDedup,
    Arm::ApNonconsec,
    Arm::ApStepG,
    Arm::ApStep2G,
    Arm::ApStepFb,
    Arm::ApCycle,
    Arm::ApReorder,
    Arm::PlantedBlock,
    Arm::PlantedStar,
];

pub const DENSITY_ARMS: [Arm; 3] = [Arm::Iid, Arm::ApChain, Arm::ErNull];

/// Statistics compared across arms. All are exact integers or an exact ratio of integers.
pub const STATS: [&str; 15] = [
    "rank",
    "giant",
    "components",
    "balanced",
    "tree_components",
    "cols_touched",
    "distinct_pairs",
    "parallel_rate",
    "targets_used",
    "max_rows_per_target",
    "core_rows",
    "sge_muls",
    "peak_nnz",
    "consec_overlap",
    "probes",
];

/// Arms whose matrix is allowed to fall short of the row quota, so their statistics are reported
/// descriptively and are never fed to a `|d|` comparison against a shape-matched arm.
pub const SHORTFALL_ARMS: [&str; 1] = ["ap_cycle"];

fn main_cells() -> Vec<Cell> {
    vec![
        Cell { p: 16381, bits: 14, b: 12, r: 16493, gx: 1, gy: 4, n_cols: 160, rows: 200, window: 3200, delta: 3.0849, suffix: "" },
        Cell { p: 65537, bits: 16, b: 73, r: 65983, gx: 1, gy: 8894, n_cols: 260, rows: 325, window: 5200, delta: 2.0411, suffix: "" },
        Cell { p: 262147, bits: 18, b: 16, r: 262027, gx: 5, gy: 50820, n_cols: 420, rows: 525, window: 8400, delta: 1.3432, suffix: "" },
        Cell { p: 1048573, bits: 20, b: 20, r: 1046993, gx: 5, gy: 231632, n_cols: 700, rows: 875, window: 14000, delta: 0.9347, suffix: "" },
        Cell { p: 4194301, bits: 22, b: 13, r: 4196809, gx: 2, gy: 6144, n_cols: 1200, rows: 1500, window: 24000, delta: 0.6856, suffix: "" },
    ]
}

fn density_cells() -> Vec<Cell> {
    let base = main_cells()[2];
    let specs: [(usize, usize, usize, f64, &'static str); 5] = [
        (210, 263, 4208, 0.3352, "|nc=210"),
        (297, 372, 5952, 0.6711, "|nc=297"),
        (420, 525, 8400, 1.3432, "|nc=420"),
        (594, 743, 11888, 2.6866, "|nc=594"),
        (840, 1050, 16800, 5.3787, "|nc=840"),
    ];
    specs
        .iter()
        .map(|&(n_cols, rows, window, delta, suffix)| Cell { n_cols, rows, window, delta, suffix, ..base })
        .collect()
}

/// Verify a frozen instance by recomputing it from the deterministic rule.
fn verified_curve(c: &Cell) -> (Curve, Pt) {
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

#[derive(Clone)]
pub struct MatrixRec {
    pub p: u64,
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
    pub sge_muls: u64,
    pub peak_nnz: usize,
    pub consec_overlap: f64,
    pub rows_target: usize,
    pub targets_used: usize,
    pub max_rows_per_target: usize,
    pub probes: usize,
    pub dup_targets: usize,
    pub shortfall: bool,
    pub setup_adds: u64,
    pub setup_muls: u64,
    pub setup_invs: u64,
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
    pub t_scalar: u64,
    pub start_scalar: u64,
    pub rows_sha256: String,
}

impl MatrixRec {
    pub fn stat(&self, name: &str) -> f64 {
        match name {
            "rank" => self.rank_uf as f64,
            "giant" => self.giant as f64,
            "components" => self.components as f64,
            "balanced" => self.balanced as f64,
            "tree_components" => self.tree_components as f64,
            "cols_touched" => self.cols_touched as f64,
            "distinct_pairs" => self.distinct_pairs as f64,
            "parallel_rate" => 1.0 - self.distinct_pairs as f64 / self.rows_n as f64,
            "targets_used" => self.targets_used as f64,
            "max_rows_per_target" => self.max_rows_per_target as f64,
            "core_rows" => self.core_rows as f64,
            "sge_muls" => self.sge_muls as f64,
            "peak_nnz" => self.peak_nnz as f64,
            "consec_overlap" => self.consec_overlap,
            "probes" => self.probes as f64,
            other => panic!("unknown statistic {}", other),
        }
    }
    pub fn to_json(&self) -> J {
        J::obj(vec![
            ("p", J::U(self.p)),
            ("n_cols", J::U(self.n_cols as u64)),
            ("rows", J::U(self.rows_n as u64)),
            ("arm", J::s(self.arm)),
            ("rep", J::U(self.rep as u64)),
            ("rank_uf", J::U(self.rank_uf as u64)),
            ("rank_gauss", J::U(self.rank_gauss as u64)),
            ("giant", J::U(self.giant as u64)),
            ("components", J::U(self.components as u64)),
            ("balanced", J::U(self.balanced as u64)),
            ("tree_components", J::U(self.tree_components as u64)),
            ("cols_touched", J::U(self.cols_touched as u64)),
            ("distinct_pairs", J::U(self.distinct_pairs as u64)),
            ("core_rows", J::U(self.core_rows as u64)),
            ("sge_muls", J::U(self.sge_muls)),
            ("peak_nnz", J::U(self.peak_nnz as u64)),
            ("consec_overlap", J::N(self.consec_overlap)),
            ("rows_target", J::U(self.rows_target as u64)),
            ("targets_used", J::U(self.targets_used as u64)),
            ("max_rows_per_target", J::U(self.max_rows_per_target as u64)),
            ("probes", J::U(self.probes as u64)),
            ("dup_targets", J::U(self.dup_targets as u64)),
            ("shortfall", J::B(self.shortfall)),
            ("setup_adds", J::U(self.setup_adds)),
            ("setup_muls", J::U(self.setup_muls)),
            ("setup_invs", J::U(self.setup_invs)),
            ("adds", J::U(self.adds)),
            ("muls", J::U(self.muls)),
            ("invs", J::U(self.invs)),
            ("t_scalar", J::U(self.t_scalar)),
            ("start_scalar", J::U(self.start_scalar)),
            ("rows_sha256", J::s(&self.rows_sha256)),
        ])
    }
}

fn rows_hash(rows: &[Row]) -> String {
    let mut s = String::with_capacity(rows.len() * 12);
    for r in rows {
        for (c, v) in r {
            s.push_str(&format!("{}:{},", c, v));
        }
        s.push(';');
    }
    sha256_hex(s.as_bytes())
}

fn seeds_for(cell: &Cell, rep: usize, root: &str) -> Seeds {
    let sx = cell.suffix;
    Seeds {
        ap_params: child_seed(&format!("ap_params|p={}|rep={}{}", cell.p, rep, sx), root),
        iid: child_seed(&format!("iid|p={}|rep={}{}", cell.p, rep, sx), root),
        shuffle: child_seed(&format!("shuffle|p={}|rep={}{}", cell.p, rep, sx), root),
        nonconsec: child_seed(&format!("nonconsec|p={}|rep={}{}", cell.p, rep, sx), root),
    }
}

/// Measure one matrix. Panics if identity I fails: a mismatch voids the cell (PROTOCOL.md).
fn measure(cell: &Cell, cv: &Curve, g: Pt, fb: &[Pt], arm: Arm, rep: usize) -> MatrixRec {
    let sx = cell.suffix;
    let mut consec = f64::NAN;
    let (rows, probes, dup_targets, shortfall, targets_used, max_rpt, sa, sm, si, a, m, i, t_sc, s_sc) =
        if arm.is_curve_arm() {
            let root = if arm == Arm::IidAa { ROOT_AA } else { ROOT };
            // ap_reorder needs ap_chain's probe count first: same seeds, so the prefix is exactly the
            // target set ap_chain consumed, and only the visiting order differs.
            let prefix = if arm == Arm::ApReorder {
                Some(
                    harvest(cv, g, fb, Arm::ApChain, cell.rows, cell.window, &seeds_for(cell, rep, root), None)
                        .probes,
                )
            } else {
                None
            };
            let h = harvest(cv, g, fb, arm, cell.rows, cell.window, &seeds_for(cell, rep, root), prefix);
            let mut per: BTreeMap<usize, usize> = BTreeMap::new();
            for &t in &h.row_targets {
                *per.entry(t).or_insert(0) += 1;
            }
            let used = per.len();
            let mx = per.values().copied().max().unwrap_or(0);
            if let Some(v) = consecutive_overlap(&h.rows, &h.row_targets) {
                consec = v;
            }
            (
                h.rows, h.probes, h.dup_targets, h.shortfall, used, mx, h.setup_adds, h.setup_muls,
                h.setup_invs, h.adds, h.muls, h.invs, h.t_scalar, h.start_scalar,
            )
        } else {
            let name = match arm {
                Arm::ErNull => "er_null",
                Arm::PlantedBlock => "planted|planted_block",
                _ => "planted|planted_star",
            };
            let seed = child_seed(&format!("{}|p={}|rep={}{}", name, cell.p, rep, sx), ROOT);
            let rows = match arm {
                Arm::ErNull => er_null(cell.rows, cell.n_cols, seed),
                Arm::PlantedBlock => planted_block(cell.rows, cell.n_cols, seed),
                _ => planted_star(cell.rows, cell.n_cols, seed),
            };
            (rows, 0, 0, false, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
        };
    if !SHORTFALL_ARMS.contains(&arm.name()) {
        assert_eq!(rows.len(), cell.rows, "{} short at p={}", arm.name(), cell.p);
    }
    let gs = graph_stats(&rows, cell.n_cols);
    let rk = rank_fp(&rows, cell.r);
    assert_eq!(
        gs.rank_uf, rk,
        "identity I failed (cell voided): p={} n_cols={} arm={} rep={} rank_uf={} rank_gauss={}",
        cell.p, cell.n_cols, arm.name(), rep, gs.rank_uf, rk
    );
    MatrixRec {
        p: cell.p,
        n_cols: cell.n_cols,
        rows_n: rows.len(),
        rows_target: cell.rows,
        arm: arm.name(),
        rep,
        rank_uf: gs.rank_uf,
        rank_gauss: rk,
        giant: gs.giant,
        components: gs.components,
        balanced: gs.balanced,
        tree_components: gs.tree_components,
        cols_touched: gs.cols_touched,
        distinct_pairs: gs.distinct_pairs,
        core_rows: gs.core_rows,
        sge_muls: gs.sge_muls,
        peak_nnz: gs.peak_nnz,
        consec_overlap: consec,
        targets_used,
        max_rows_per_target: max_rpt,
        probes,
        dup_targets,
        shortfall,
        setup_adds: sa,
        setup_muls: sm,
        setup_invs: si,
        adds: a,
        muls: m,
        invs: i,
        t_scalar: t_sc,
        start_scalar: s_sc,
        rows_sha256: rows_hash(&rows),
    }
}

/// One `(stat, arm_a, arm_b)` comparison in one cell.
pub struct Cmp {
    pub p: u64,
    pub n_cols: usize,
    pub stat: &'static str,
    pub a: &'static str,
    pub b: &'static str,
    pub mean_a: f64,
    pub mean_b: f64,
    pub sd_a: f64,
    pub sd_b: f64,
    pub d: f64,
    pub degenerate: bool,
    pub t: f64,
    pub df: f64,
    pub p_t: f64,
    pub p_perm: f64,
}

impl Cmp {
    fn to_json(&self) -> J {
        J::obj(vec![
            ("p", J::U(self.p)),
            ("n_cols", J::U(self.n_cols as u64)),
            ("stat", J::s(self.stat)),
            ("a", J::s(self.a)),
            ("b", J::s(self.b)),
            ("mean_a", J::N(self.mean_a)),
            ("mean_b", J::N(self.mean_b)),
            ("sd_a", J::N(self.sd_a)),
            ("sd_b", J::N(self.sd_b)),
            ("d", J::N(self.d)),
            ("degenerate", J::B(self.degenerate)),
            ("t", J::N(self.t)),
            ("df", J::N(self.df)),
            ("p_welch", J::N(self.p_t)),
            ("p_perm", J::N(self.p_perm)),
        ])
    }
    /// |d| >= 3, with a degenerate pooled sd counting as a hit (frozen rule).
    pub fn hit(&self) -> bool {
        self.degenerate || self.d.abs() >= 3.0
    }
}

type Series = BTreeMap<(u64, usize, &'static str, &'static str), Vec<f64>>;

#[allow(clippy::too_many_arguments)]
fn compare(series: &Series, cell: &Cell, stat: &'static str, a: &'static str, b: &'static str) -> Option<Cmp> {
    let va = series.get(&(cell.p, cell.n_cols, a, stat))?;
    let vb = series.get(&(cell.p, cell.n_cols, b, stat))?;
    if va.is_empty() || vb.is_empty() {
        return None;
    }
    let (d, degenerate) = cohen_d(va, vb);
    let (t, df, p_t) = welch_t(va, vb);
    let pseed = child_seed(&format!("perm|p={}|{}|{}|{}", cell.p, a, b, stat), ROOT);
    let p_perm = permutation_p(va, vb, PERMUTATIONS, pseed);
    Some(Cmp {
        p: cell.p,
        n_cols: cell.n_cols,
        stat,
        a,
        b,
        mean_a: mean(va),
        mean_b: mean(vb),
        sd_a: sd(va),
        sd_b: sd(vb),
        d,
        degenerate,
        t,
        df,
        p_t,
        p_perm,
    })
}

/// The comparison pairs the protocol names.
fn pairs_for(arms: &[Arm]) -> Vec<(&'static str, &'static str)> {
    let has = |a: Arm| arms.contains(&a);
    let mut v: Vec<(&'static str, &'static str)> = Vec::new();
    if has(Arm::ApChain) {
        v.push(("ap_chain", "iid"));
        v.push(("ap_chain", "er_null"));
    }
    if has(Arm::ApShuffled) {
        v.push(("ap_shuffled", "ap_chain"));
        v.push(("ap_shuffled", "iid"));
    }
    if has(Arm::ApReorder) {
        v.push(("ap_reorder", "ap_chain"));
        v.push(("ap_reorder", "iid"));
    }
    if has(Arm::ApDedup) {
        v.push(("ap_dedup", "ap_chain"));
    }
    if has(Arm::ApNonconsec) {
        v.push(("ap_nonconsec", "iid"));
        v.push(("ap_nonconsec", "ap_chain"));
    }
    for (arm, name) in [
        (Arm::ApStepG, "ap_step_g"),
        (Arm::ApStep2G, "ap_step_2g"),
        (Arm::ApStepFb, "ap_step_fb"),
    ] {
        if has(arm) {
            v.push((name, "iid"));
            v.push((name, "ap_chain"));
        }
    }
    if has(Arm::PlantedBlock) {
        v.push(("planted_block", "iid"));
        v.push(("planted_block", "er_null"));
    }
    if has(Arm::PlantedStar) {
        v.push(("planted_star", "iid"));
        v.push(("planted_star", "er_null"));
    }
    if has(Arm::IidAa) {
        v.push(("iid_AA", "iid"));
    }
    v.push(("iid", "er_null"));
    v
}

pub struct PanelOut {
    pub records: Vec<MatrixRec>,
    pub comparisons: Vec<Cmp>,
    pub cells: Vec<Cell>,
    /// cells of the frozen panel that were not run, with the reason recorded in the receipt
    pub censored: Vec<Cell>,
    pub arms: Vec<Arm>,
    pub reps: Vec<usize>,
    pub rho: Vec<J>,
    pub wall_s: f64,
}

/// Post-hoc component-geometry diagnostic over the frozen cells, for the arms that matter to the
/// mechanism question. Chosen AFTER the frozen panels were read; it decides nothing and is reported as a
/// labelled addendum, exactly as isogeny-labs/crypto#8148 reported its own post-hoc component counts.
pub fn run_diag(reps: usize) -> J {
    use crate::graph::component_spans;
    let mut out: Vec<J> = Vec::new();
    for cell in main_cells() {
        let (cv, g) = verified_curve(&cell);
        let fb = build_fb(&cv, cell.n_cols);
        for arm in [Arm::Iid, Arm::ApChain, Arm::ApReorder, Arm::ApShuffled, Arm::PlantedBlock] {
            let mut ratios: Vec<f64> = Vec::new();
            let mut big_ratios: Vec<f64> = Vec::new();
            let mut sizes: Vec<f64> = Vec::new();
            for rep in 0..reps {
                let rows = rows_for(&cell, &cv, g, &fb, arm, rep);
                for (size, span) in component_spans(&rows, cell.n_cols) {
                    if size < 2 {
                        continue;
                    }
                    ratios.push(span as f64 / size as f64);
                    sizes.push(size as f64);
                    if size >= 5 {
                        big_ratios.push(span as f64 / size as f64);
                    }
                }
            }
            out.push(J::obj(vec![
                ("p", J::U(cell.p)),
                ("n_cols", J::U(cell.n_cols as u64)),
                ("arm", J::s(arm.name())),
                ("components_measured", J::U(ratios.len() as u64)),
                ("span_over_size_mean", J::N(mean(&ratios))),
                ("span_over_size_mean_size_ge_5", J::N(mean(&big_ratios))),
                ("component_size_mean", J::N(mean(&sizes))),
                (
                    "spread_if_uniform",
                    J::N(cell.n_cols as f64 / mean(&sizes).max(1.0)),
                ),
            ]));
        }
    }
    J::obj(vec![
        ("schema", J::s("apctl.addendum.components/v1")),
        ("status", J::s("POST HOC: chosen after the frozen panels were read; decides nothing [pcc:unverified]")),
        (
            "reading",
            J::s("span_over_size near 1 means a component's columns are a contiguous run of factor-base indices; `spread_if_uniform` is what the ratio would be if a component of the same mean size were spread uniformly over the base"),
        ),
        ("reps", J::U(reps as u64)),
        ("cells", J::A(out)),
    ])
}

/// Rows for one (cell, arm, rep), shared by `measure` and the post-hoc diagnostic.
fn rows_for(cell: &Cell, cv: &Curve, g: Pt, fb: &[Pt], arm: Arm, rep: usize) -> Vec<Row> {
    let sx = cell.suffix;
    if arm.is_curve_arm() {
        let root = if arm == Arm::IidAa { ROOT_AA } else { ROOT };
        let prefix = if arm == Arm::ApReorder {
            Some(
                harvest(cv, g, fb, Arm::ApChain, cell.rows, cell.window, &seeds_for(cell, rep, root), None)
                    .probes,
            )
        } else {
            None
        };
        harvest(cv, g, fb, arm, cell.rows, cell.window, &seeds_for(cell, rep, root), prefix).rows
    } else {
        let name = match arm {
            Arm::ErNull => "er_null",
            Arm::PlantedBlock => "planted|planted_block",
            _ => "planted|planted_star",
        };
        let seed = child_seed(&format!("{}|p={}|rep={}{}", name, cell.p, rep, sx), ROOT);
        match arm {
            Arm::ErNull => er_null(cell.rows, cell.n_cols, seed),
            Arm::PlantedBlock => planted_block(cell.rows, cell.n_cols, seed),
            _ => planted_star(cell.rows, cell.n_cols, seed),
        }
    }
}

/// Run one panel end to end.
pub fn run_panel(panel: &str, reps_override: Option<usize>, with_rho: bool, max_p: u64) -> PanelOut {
    let t0 = std::time::Instant::now();
    let (all_cells, arms, offset, reps) = match panel {
        "primary" => (main_cells(), ARMS.to_vec(), 0usize, 10usize),
        "confirm" => (main_cells(), ARMS.to_vec(), 10, 10),
        "density" => (density_cells(), DENSITY_ARMS.to_vec(), 0, 5),
        other => panic!("unknown panel {}", other),
    };
    // A cell above `max_p` is CENSORED, not dropped: it is listed with its reason in the receipt.
    let censored: Vec<Cell> = all_cells.iter().copied().filter(|c| c.p > max_p).collect();
    let cells: Vec<Cell> = all_cells.into_iter().filter(|c| c.p <= max_p).collect();
    for c in &censored {
        eprintln!(
            "[{}] CENSORED p={} ({} bit) n_cols={}: above --max-p={} (host build/compute slice contention)",
            panel, c.p, c.bits, c.n_cols, max_p
        );
    }
    let reps = reps_override.unwrap_or(reps);
    let rep_ids: Vec<usize> = (offset..offset + reps).collect();
    let mut records: Vec<MatrixRec> = Vec::new();
    let mut rho_recs: Vec<J> = Vec::new();

    for cell in &cells {
        let (cv, g) = verified_curve(cell);
        let fb = build_fb(&cv, cell.n_cols);
        eprintln!(
            "[{}] p={} ({} bit) n_cols={} rows={} window={} delta={:.4}",
            panel, cell.p, cell.bits, cell.n_cols, cell.rows, cell.window, cell.delta
        );
        for &arm in &arms {
            for &rep in &rep_ids {
                records.push(measure(cell, &cv, g, &fb, arm, rep));
            }
        }
        if with_rho && cell.suffix.is_empty() {
            for &rep in &rep_ids {
                let seed = child_seed(&format!("rho|p={}|rep={}", cell.p, rep), ROOT);
                let mut rr = crate::rng::Rng::new(seed);
                let d = 1 + rr.below(cv.r - 1);
                let q = cv.mul(d, g);
                for (label, neg) in [("plain", false), ("negation", true)] {
                    let run = rho::solve(&cv, g, q, seed ^ 0xA5A5_A5A5, neg, 400_000_000);
                    assert!(run.solved && run.d == d, "rho {} failed at p={}", label, cell.p);
                    rho_recs.push(J::obj(vec![
                        ("p", J::U(cell.p)),
                        ("rep", J::U(rep as u64)),
                        ("variant", J::s(label)),
                        ("solved", J::B(run.solved)),
                        ("steps", J::U(run.steps)),
                        ("escapes", J::U(run.escapes)),
                        ("restarts", J::U(run.restarts)),
                        ("adds", J::U(run.adds)),
                        ("muls", J::U(run.muls)),
                        ("invs", J::U(run.invs)),
                    ]));
                }
            }
        }
    }

    // per-(cell, arm, stat) series
    let mut series: Series = BTreeMap::new();
    for rec in &records {
        if SHORTFALL_ARMS.contains(&rec.arm) {
            continue; // reported descriptively; its shape is not matched, so no |d| comparison is formed
        }
        for stat in STATS {
            let v = rec.stat(stat);
            if v.is_nan() {
                continue; // the statistic does not exist for this arm (kept empty, never set to zero)
            }
            if !rec.arm.starts_with("ap")
                && !rec.arm.starts_with("iid")
                && matches!(stat, "targets_used" | "max_rows_per_target" | "probes")
            {
                continue; // synthetic arms probe no targets; the cell stays empty rather than zero
            }
            series.entry((rec.p, rec.n_cols, rec.arm, stat)).or_default().push(v);
        }
    }
    let mut comparisons: Vec<Cmp> = Vec::new();
    for cell in &cells {
        for (a, b) in pairs_for(&arms) {
            for stat in STATS {
                if let Some(c) = compare(&series, cell, stat, a, b) {
                    comparisons.push(c);
                }
            }
        }
    }
    PanelOut {
        records,
        comparisons,
        cells,
        censored,
        arms,
        reps: rep_ids,
        rho: rho_recs,
        wall_s: t0.elapsed().as_secs_f64(),
    }
}

impl PanelOut {
    pub fn cells_jsonl(&self) -> String {
        let mut s = String::new();
        for r in &self.records {
            s.push_str(&r.to_json().to_string_compact());
            s.push('\n');
        }
        s
    }
    /// `PROTOCOL.md` freezes its rules over "4 primary sizes" - the four instances shared with
    /// isogeny-labs/crypto#8148 - while the instance table also carries the new 22-bit rung. Every rule is
    /// therefore evaluated on the frozen four (`FROZEN_MAX_P`) and the 22-bit rung is reported next to it,
    /// never folded in silently.
    fn find_in(&self, stat: &str, a: &str, b: &str, max_p: u64) -> Vec<&Cmp> {
        self.comparisons
            .iter()
            .filter(|c| c.stat == stat && c.a == a && c.b == b && c.p <= max_p)
            .collect()
    }
    fn find(&self, stat: &str, a: &str, b: &str) -> Vec<&Cmp> {
        self.find_in(stat, a, b, u64::MAX)
    }
    fn count_hits_in(&self, stat: &str, a: &str, b: &str, sign: Option<f64>, max_p: u64) -> usize {
        self.find_in(stat, a, b, max_p)
            .iter()
            .filter(|c| c.hit() && sign.map(|s| c.d.signum() == s).unwrap_or(true))
            .count()
    }
    fn count_hits(&self, stat: &str, a: &str, b: &str, sign: Option<f64>) -> usize {
        self.count_hits_in(stat, a, b, sign, u64::MAX)
    }
    fn n_cells(&self) -> usize {
        self.cells.len()
    }
    fn n_frozen_cells(&self) -> usize {
        self.cells.iter().filter(|c| c.p <= FROZEN_MAX_P).count()
    }

    /// Apply the pre-registered rules of PROTOCOL.md. Nothing here reads a number it was not frozen to read.
    pub fn decisions(&self) -> J {
        let mut out: Vec<(&str, J)> = Vec::new();

        // R - replication gate: ap_chain vs iid on `giant`, |d| >= 3 and negative at >= 2 sizes.
        let r_hits = self.count_hits_in("giant", "ap_chain", "iid", Some(-1.0), FROZEN_MAX_P);
        let r_all = self.count_hits("giant", "ap_chain", "iid", Some(-1.0));
        let r_pass = r_hits >= 2;
        out.push((
            "R_replication",
            J::obj(vec![
                ("rule", J::s("ap_chain vs iid on giant: |d| >= 3 and negative at >= 2 of the 4 frozen sizes")),
                ("negative_hits_frozen_sizes", J::U(r_hits as u64)),
                ("of_frozen_cells", J::U(self.n_frozen_cells() as u64)),
                ("negative_hits_all_sizes", J::U(r_all as u64)),
                ("of_cells", J::U(self.n_cells() as u64)),
                ("verdict", J::s(if r_pass { "replicated" } else { "not replicated" })),
            ]),
        ));

        // A1 - target order.
        let n = self.n_frozen_cells();
        let near_chain = self.find_in("giant", "ap_shuffled", "ap_chain", FROZEN_MAX_P).iter().filter(|c| !c.hit()).count();
        let dev_iid = self.count_hits_in("giant", "ap_shuffled", "iid", None, FROZEN_MAX_P);
        let near_iid = self.find_in("giant", "ap_shuffled", "iid", FROZEN_MAX_P).iter().filter(|c| !c.hit()).count();
        let dev_chain = self.count_hits_in("giant", "ap_shuffled", "ap_chain", None, FROZEN_MAX_P);
        // `ap_reorder` is the literal control (identical target set, shuffled order); `ap_shuffled` keeps
        // the window but not consecutiveness, so it reads the second question.
        let ro_near_chain =
            self.find_in("giant", "ap_reorder", "ap_chain", FROZEN_MAX_P).iter().filter(|c| !c.hit()).count();
        let ro_dev_iid = self.count_hits_in("giant", "ap_reorder", "iid", None, FROZEN_MAX_P);
        let ro_near_iid =
            self.find_in("giant", "ap_reorder", "iid", FROZEN_MAX_P).iter().filter(|c| !c.hit()).count();
        let ro_dev_chain = self.count_hits_in("giant", "ap_reorder", "ap_chain", None, FROZEN_MAX_P);
        let a1 = if ro_near_chain >= n.saturating_sub(1) && ro_dev_iid >= 2 {
            "order is not the cause"
        } else if ro_near_iid >= n.saturating_sub(1) && ro_dev_chain >= 2 {
            "order is the cause"
        } else {
            "inconclusive on order"
        };
        let a1_consec = if near_chain >= n.saturating_sub(1) && dev_iid >= 2 {
            "consecutiveness is not needed: shuffling the whole window keeps the deviation"
        } else if near_iid >= n.saturating_sub(1) && dev_chain >= 2 {
            "consecutiveness is needed: a random subset of the same window behaves like iid"
        } else {
            "inconclusive on consecutiveness"
        };
        out.push((
            "A1_order",
            J::obj(vec![
                ("shuffled_vs_chain_within_noise", J::U(near_chain as u64)),
                ("shuffled_vs_iid_deviating", J::U(dev_iid as u64)),
                ("shuffled_vs_iid_within_noise", J::U(near_iid as u64)),
                ("shuffled_vs_chain_deviating", J::U(dev_chain as u64)),
                ("of_frozen_cells", J::U(n as u64)),
                ("shuffled_vs_chain_deviating_all_sizes", J::U(self.count_hits("giant", "ap_shuffled", "ap_chain", None) as u64)),
                ("shuffled_vs_iid_deviating_all_sizes", J::U(self.count_hits("giant", "ap_shuffled", "iid", None) as u64)),
                ("reorder_vs_chain_within_noise", J::U(ro_near_chain as u64)),
                ("reorder_vs_iid_deviating", J::U(ro_dev_iid as u64)),
                ("reorder_vs_iid_within_noise", J::U(ro_near_iid as u64)),
                ("reorder_vs_chain_deviating", J::U(ro_dev_chain as u64)),
                ("verdict", J::s(a1)),
                ("verdict_consecutiveness", J::s(a1_consec)),
            ]),
        ));

        // A2 - duplicate targets (exact).
        let dup_total: u64 = self
            .records
            .iter()
            .filter(|r| r.arm == "ap_chain")
            .map(|r| r.dup_targets as u64)
            .sum();
        let dedup_near = self.find("giant", "ap_dedup", "ap_chain").iter().filter(|c| !c.hit()).count();
        out.push((
            "A2_duplicate_targets",
            J::obj(vec![
                ("ap_chain_dup_targets_total", J::U(dup_total)),
                ("ap_dedup_vs_chain_within_noise", J::U(dedup_near as u64)),
                ("of_cells", J::U(n as u64)),
                (
                    "verdict",
                    J::s(if dup_total == 0 {
                        "excluded: ap_chain probed no duplicate +-class in any cell"
                    } else if dedup_near >= n {
                        "excluded: removing duplicates changes nothing"
                    } else {
                        "duplicates matter"
                    }),
                ),
            ]),
        ));

        // A3 - the AP code path (distributional identity with iid).
        let mut a3_dev = 0usize;
        let mut a3_tot = 0usize;
        for stat in STATS {
            for c in self.find(stat, "ap_nonconsec", "iid") {
                a3_tot += 1;
                if c.hit() {
                    a3_dev += 1;
                }
            }
        }
        out.push((
            "A3_ap_code_path",
            J::obj(vec![
                ("rule", J::s("ap_nonconsec is distributionally identical to iid (r prime, <T> = whole group): |d| < 3 everywhere")),
                ("deviating_comparisons", J::U(a3_dev as u64)),
                ("of_comparisons", J::U(a3_tot as u64)),
                (
                    "verdict",
                    J::s(if a3_dev == 0 {
                        "clean: the AP code path alone produces no deviation"
                    } else {
                        "the AP code path deviates from iid - inspect the harness"
                    }),
                ),
            ]),
        ));

        // A4 - the step.
        let mut a4: Vec<(String, J)> = Vec::new();
        for name in ["ap_step_g", "ap_step_2g", "ap_step_fb"] {
            let vs_iid = self.count_hits("giant", name, "iid", None);
            let vs_chain = self.count_hits("giant", name, "ap_chain", None);
            a4.push((
                name.to_string(),
                J::obj(vec![
                    ("deviates_from_iid_at", J::U(vs_iid as u64)),
                    ("differs_from_ap_chain_at", J::U(vs_chain as u64)),
                    ("of_cells", J::U(n as u64)),
                ]),
            ));
        }
        let step_dep = ["ap_step_g", "ap_step_2g", "ap_step_fb"]
            .iter()
            .any(|nm| self.count_hits("giant", nm, "ap_chain", None) >= 2);
        a4.push((
            "verdict".to_string(),
            J::s(if step_dep { "step-dependent" } else { "step-independent" }),
        ));
        out.push(("A4_step", J::O(a4)));

        // Instrument power on the connectivity channel.
        let nc = self.n_cells();
        let pb_iid = self.count_hits("giant", "planted_block", "iid", None);
        let pb_er = self.count_hits("giant", "planted_block", "er_null", None);
        let ps_iid = self.count_hits("components", "planted_star", "iid", None);
        let ps_er = self.count_hits("components", "planted_star", "er_null", None);
        let powered = pb_iid == nc && pb_er == nc && ps_iid == nc && ps_er == nc;
        out.push((
            "power_planted_controls",
            J::obj(vec![
                ("rule", J::s("planted_block separates on giant and planted_star on components, |d| >= 3 against BOTH nulls at every cell")),
                ("block_vs_iid_on_giant", J::U(pb_iid as u64)),
                ("block_vs_er_null_on_giant", J::U(pb_er as u64)),
                ("star_vs_iid_on_components", J::U(ps_iid as u64)),
                ("star_vs_er_null_on_components", J::U(ps_er as u64)),
                ("of_cells", J::U(nc as u64)),
                (
                    "verdict",
                    J::s(if powered {
                        "the connectivity instrument has power at every cell"
                    } else {
                        "inconclusive (instrument lacks power)"
                    }),
                ),
            ]),
        ));

        // A/A calibration.
        let aa: Vec<&Cmp> = STATS.iter().flat_map(|s| self.find(s, "iid_AA", "iid")).collect();
        let c1 = aa.iter().filter(|c| c.hit() || c.d.abs() >= 1.0).count();
        let c2 = aa.iter().filter(|c| c.hit() || c.d.abs() >= 2.0).count();
        let c3 = aa.iter().filter(|c| c.hit()).count();
        out.push((
            "calibration_AA",
            J::obj(vec![
                ("comparisons", J::U(aa.len() as u64)),
                ("abs_d_ge_1", J::U(c1 as u64)),
                ("abs_d_ge_2", J::U(c2 as u64)),
                ("abs_d_ge_3", J::U(c3 as u64)),
            ]),
        ));

        // Harness self-checks.
        let void = self.records.iter().filter(|r| r.rank_uf != r.rank_gauss).count();
        let short: Vec<&MatrixRec> = self.records.iter().filter(|r| r.shortfall).collect();
        let short_non_cycle = short.iter().filter(|r| !SHORTFALL_ARMS.contains(&r.arm)).count();
        out.push((
            "harness",
            J::obj(vec![
                ("identity_I_mismatches", J::U(void as u64)),
                ("matrices", J::U(self.records.len() as u64)),
                ("shortfall_matrices", J::U(short.len() as u64)),
                ("shortfall_matrices_outside_ap_cycle", J::U(short_non_cycle as u64)),
            ]),
        ));

        // ap_cycle, the forced-duplicate arm, reported descriptively per cell (its shape is not matched).
        let mut cyc: Vec<(String, J)> = Vec::new();
        for cell in &self.cells {
            let rs: Vec<&MatrixRec> = self
                .records
                .iter()
                .filter(|r| r.p == cell.p && r.n_cols == cell.n_cols && r.arm == "ap_cycle")
                .collect();
            if rs.is_empty() {
                continue;
            }
            let got: Vec<f64> = rs.iter().map(|r| r.rows_n as f64).collect();
            let dup: Vec<f64> = rs.iter().map(|r| r.dup_targets as f64).collect();
            let rk: Vec<f64> = rs.iter().map(|r| r.rank_uf as f64).collect();
            cyc.push((
                format!("p={}", cell.p),
                J::obj(vec![
                    ("rows_target", J::U(cell.rows as u64)),
                    ("rows_obtained_mean", J::N(mean(&got))),
                    ("dup_targets_mean", J::N(mean(&dup))),
                    ("rank_mean", J::N(mean(&rk))),
                ]),
            ));
        }
        out.push(("ap_cycle_descriptive", J::O(cyc)));
        J::O(out.into_iter().map(|(k, v)| (k.to_string(), v)).collect())
    }

    pub fn summary_json(&self, panel: &str, protocol_sha: &str, seeds_sha: &str, src_sha: &str) -> J {
        let mut arm_summaries: Vec<J> = Vec::new();
        for cell in &self.cells {
            for arm in &self.arms {
                let mut per: Vec<(String, J)> = vec![
                    ("p".into(), J::U(cell.p)),
                    ("n_cols".into(), J::U(cell.n_cols as u64)),
                    ("delta".into(), J::N(cell.delta)),
                    ("arm".into(), J::s(arm.name())),
                ];
                for stat in STATS {
                    let v: Vec<f64> = self
                        .records
                        .iter()
                        .filter(|r| r.p == cell.p && r.n_cols == cell.n_cols && r.arm == arm.name())
                        .map(|r| r.stat(stat))
                        .filter(|x| !x.is_nan())
                        .collect();
                    if v.is_empty() {
                        continue;
                    }
                    per.push((format!("{}_mean", stat), J::N(mean(&v))));
                    per.push((format!("{}_sd", stat), J::N(sd(&v))));
                }
                arm_summaries.push(J::O(per));
            }
        }
        J::obj(vec![
            ("schema", J::s("apctl.results/v1")),
            ("study", J::s("prime_correlated_la_ap_followup_20261214")),
            ("follows_up", J::s("isogeny-labs/crypto#8148")),
            ("panel", J::s(panel)),
            ("protocol_sha256", J::s(protocol_sha)),
            ("seeds_sha256", J::s(seeds_sha)),
            ("sources_sha256", J::s(src_sha)),
            ("root", J::s(ROOT)),
            ("root_aa", J::s(ROOT_AA)),
            ("permutations", J::U(PERMUTATIONS as u64)),
            ("reps", J::A(self.reps.iter().map(|&r| J::U(r as u64)).collect())),
            ("wall_s", J::N(self.wall_s)),
            ("cells_jsonl_sha256", J::s(&sha256_hex(self.cells_jsonl().as_bytes()))),
            (
                "censored_cells",
                J::A(self
                    .censored
                    .iter()
                    .map(|c| {
                        J::obj(vec![
                            ("p", J::U(c.p)),
                            ("bits", J::U(c.bits as u64)),
                            ("n_cols", J::U(c.n_cols as u64)),
                            ("rows", J::U(c.rows as u64)),
                            ("reason", J::s("not run: above --max-p (shared-host build/compute slice contention); frozen cell retained, never dropped")),
                        ])
                    })
                    .collect()),
            ),
            ("arm_summaries", J::A(arm_summaries)),
            ("comparisons", J::A(self.comparisons.iter().map(|c| c.to_json()).collect())),
            ("rho_reference", J::A(self.rho.clone())),
            ("decisions", self.decisions()),
            (
                "claim_standing",
                J::s("[pcc:unverified] - no PCC-* id is minted; no coordinate-input evaluator is built; no solver, speed-up, sub-rho or NIST-size claim is made or implied"),
            ),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_instances_all_reproduce() {
        for cell in main_cells() {
            let (cv, g) = verified_curve(&cell);
            assert_eq!(cv.r, cell.r);
            assert!(cv.on_curve(g));
        }
    }

    #[test]
    fn a_two_rep_primary_cell_runs_and_identity_i_holds() {
        let cell = main_cells()[0];
        let (cv, g) = verified_curve(&cell);
        let fb = build_fb(&cv, cell.n_cols);
        for arm in ARMS {
            for rep in 0..2 {
                let r = measure(&cell, &cv, g, &fb, arm, rep);
                assert_eq!(r.rank_uf, r.rank_gauss, "identity I at {}", arm.name());
                if SHORTFALL_ARMS.contains(&arm.name()) {
                    // ap_cycle is short by construction; that is the arm's point, see PROTOCOL_ADDENDUM.md
                    assert!(r.rows_n < cell.rows, "ap_cycle should fall short");
                    assert!(r.dup_targets > 0, "ap_cycle should revisit targets");
                } else {
                    assert_eq!(r.rows_n, cell.rows);
                    assert!(!r.shortfall, "{} short", arm.name());
                }
            }
        }
    }

    #[test]
    fn measurement_is_byte_reproducible() {
        let cell = main_cells()[1];
        let (cv, g) = verified_curve(&cell);
        let fb = build_fb(&cv, cell.n_cols);
        let a = measure(&cell, &cv, g, &fb, Arm::ApShuffled, 4);
        let b = measure(&cell, &cv, g, &fb, Arm::ApShuffled, 4);
        assert_eq!(a.rows_sha256, b.rows_sha256);
        assert_eq!(a.to_json().to_string_compact(), b.to_json().to_string_compact());
    }
}
