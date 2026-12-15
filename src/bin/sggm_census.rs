//! `sggm_census`: the SGGM delta-census over committed IC relation records.
//!
//! The definition follows `research/sggm_census_20261201/SPEC.md`.  δ is a
//! **fraction** of subgroup labels, not an exponent:
//!
//! ```text
//! δ_capacity = min(1, h · Σ_{j=1..m} C(B+j−1, j) / N)
//! f          = relations / attempts
//! δ_used     = max(δ_capacity, f)
//! 1/δ_used   = the SGGM group-operation coefficient, compared with √N
//! ```
//!
//! `delta_exponent = −ln(f)/ln(N)` is emitted only as a derived descriptor.
//! A `kill` says the lab's mapping of ePrint 2026/384 to EC IC gives no
//! sub-√N exponent bound; the paper's EC statement is unextracted, so this is
//! not a theorem about ECDLP.  The same caveat is printed by `--help` and in
//! the output's `definitions.ec_scope`.
//!
//! ## Deviations from the landed specification (recorded, not silent)
//!
//! 1. **Session status.**  §4.3 says to sum only `outcome.status ==
//!    "verified"`.  But §3.2 and §4.8 require six session arms, and the two
//!    `koblitz17-algebraic` algebraic arms are committed as
//!    `"exhausted"` (200 attempts, 0 relations).  Filtering them out would
//!    leave four arms and three kills, contradicting the spec's own
//!    `summary.kills = 5`.  This bin accepts `verified` **or** `exhausted`
//!    when both counters are present, and flags such rows
//!    `record_status_exhausted`.  The browser mirror carries the same
//!    `exhausted` rows, so the §4.6 check remains exact.
//!
//! 2. **Session scan universe.**  §3.1 and §4.8 expect exactly six direct
//!    session arms.  At this worktree's `main` (`0156512`, 2026-12-02) a
//!    whole-`research/` scan finds 28,298 verified IC records with counters
//!    across many arms.  To preserve the spec's landed 122-row
//!    default (116 leaderboard + 6 session), the session reader is scoped to
//!    the study the spec names in §2.4/§3.2:
//!    `research/ecbench_factor_bases_20261013/sessions/`.  Widening the
//!    scan is a deliberate future change, not a silent one.
//!
//! 3. **`mapping_assumption`.**  §5.2 says the capacity mapping is flagged
//!    per row.  The §4.5 sample row for `icv1-fp10-t5-192cb216/...` has
//!    `"flags": []`, so this bin states the assumption once in
//!    `definitions.mapping_assumption` instead of adding a flag to all 116
//!    capacity-bearing rows.
//!
//! 4. **`--source yields` mirror rows.**  When raw session records and the
//!    browser mirror describe the same `(session_id, curve, arm)`, the
//!    mirror is not summed into the raw row.  Equal mirrors are skipped by
//!    default; `--check-overlap` keeps them with a `mirror_duplicate` flag.
//!    A disagreement keeps both rows and flags both `source_disagreement`.
//!
//! 5. **`bound_group_ops_A` sample value.**  §4.5's sample row prints
//!    `"bound_group_ops_A": 20.285462775100793`, which is exactly
//!    `sqrt_N_over_A`, while §4.4 and the field notes define
//!    `bound_group_ops_A = min(sqrt(N/A), 1/delta)` (and the audit example's
//!    `bound_theta` is 12.6615).  This bin implements the stated minimum;
//!    the sample's 20.285 is treated as a transcription error, not as a
//!    second definition.
//!
//! 6. **`f = 0` with no capacity.**  §4.4's guard table says
//!    `verdict: "provisional"`; §4.5's verdict table defines
//!    `censored_zero` for exactly this case, and §5.3 says "δ = 0" must be
//!    refused.  This bin emits `censored_zero`, with no finite `1/δ` and
//!    the one-sided `fraction_upper_95`.
//!
//! 7. **Boundary `delta_measured`.**  A reconstructed boundary fraction is
//!    not a measured count; it stays in `fraction` with
//!    `fraction_source: "derived_from_yield_over_ceiling"`, and
//!    `delta_measured` is null, matching the golden table.  `delta_used`
//!    still uses the reconstructed fraction.
//!
//! 8. **Summary counter.**  `summary.skipped_schema` exposes the counter
//!    §4.3 requires for non-`ecbench.record/v1` lines; the §4.5 sample
//!    summary did not print it.
//!
//! Everything else is the spec's closest faithful reading.  Rows are sorted
//! by `(family, curve, arm_id)`, flags are sorted, and no timestamp is
//! emitted unless `--stamp` is passed.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

use serde::Serialize;
use serde_json::{json, Value};

// ── Errors ─────────────────────────────────────────────────────────────

#[derive(Debug)]
pub struct AppError {
    pub code: String,
    pub msg: String,
    pub exit: i32,
}

impl AppError {
    pub fn input(code: &str, msg: impl Into<String>) -> Self {
        Self {
            code: code.to_string(),
            msg: msg.into(),
            exit: 2,
        }
    }
    pub fn no_rows() -> Self {
        Self {
            code: "E_NO_ROWS".to_string(),
            msg: "no rows after filters".to_string(),
            exit: 4,
        }
    }
}

pub type AppResult<T> = Result<T, AppError>;

// ── model ──────────────────────────────────────────────────────────────

mod model {
    use super::*;

    pub const SCHEMA: &str = "sggm-census/v1";
    pub const TOOL: &str = "sggm_census 0.1.0";

    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize)]
    #[serde(rename_all = "snake_case")]
    pub enum Verdict {
        #[default]
        Kill,
        Permissive,
        Vacuous,
        Provisional,
        BatchSecondary,
        #[allow(dead_code)]
        NoData,
        CensoredZero,
    }

    impl Verdict {
        pub fn as_str(self) -> &'static str {
            match self {
                Verdict::Kill => "kill",
                Verdict::Permissive => "permissive",
                Verdict::Vacuous => "vacuous",
                Verdict::Provisional => "provisional",
                Verdict::BatchSecondary => "batch_secondary",
                Verdict::NoData => "no_data",
                Verdict::CensoredZero => "censored_zero",
            }
        }
    }

    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize)]
    #[serde(rename_all = "snake_case")]
    pub enum SourceKind {
        #[default]
        Leaderboard,
        Sessions,
        Yields,
        Boundary,
    }

    impl SourceKind {
        pub fn as_str(self) -> &'static str {
            match self {
                SourceKind::Leaderboard => "leaderboard",
                SourceKind::Sessions => "sessions",
                SourceKind::Yields => "yields",
                SourceKind::Boundary => "boundary",
            }
        }
        pub fn parse(s: &str) -> Option<Self> {
            match s.trim() {
                "leaderboard" => Some(SourceKind::Leaderboard),
                "sessions" => Some(SourceKind::Sessions),
                "yields" => Some(SourceKind::Yields),
                "boundary" => Some(SourceKind::Boundary),
                _ => None,
            }
        }
    }

    #[derive(Serialize)]
    pub struct RepoInfo {
        pub root: String,
        pub commit: Option<String>,
        pub dirty: Option<bool>,
    }

    #[derive(Serialize)]
    pub struct Definitions {
        pub delta: &'static str,
        pub delta_used: &'static str,
        pub one_over_delta: &'static str,
        pub delta_exponent: &'static str,
        pub ec_scope: &'static str,
        pub mapping_assumption: &'static str,
        pub sources: &'static str,
    }

    impl Default for Definitions {
        fn default() -> Self {
            Self {
                delta: "fraction of subgroup labels constrained by star; used as max(capacity, measured)",
                delta_used: "max(counting upper bound, measured relations/trials): the weakest bound any record admits",
                one_over_delta: "1/delta_used; group-operation coefficient, comparable with sqrt(N)",
                delta_exponent: "-ln(fraction)/ln(N); derived descriptor, not the SGGM delta",
                ec_scope: "lab mapping of ePrint 2026/384 to EC IC; the paper's EC statement is unextracted. A kill is in-model, not a theorem about ECDLP.",
                mapping_assumption: "the capacity bound assumes the factor base is the constrained set and that torsion contributes h classes; a different oracle may constrain a different set",
                sources: "leaderboard=docs/ic/leaderboard.json; sessions=research/ecbench_factor_bases_20261013/sessions/*/records.jsonl; yields=docs/browser/data.json .yields[]; boundary=docs/ic/boundary_targets.json (derived only)",
            }
        }
    }

    #[derive(Clone, Debug, Serialize)]
    pub struct ArmRow {
        pub arm: String,
        pub arm_id: String,
        pub source: String,
        pub source_path: String,
        pub source_pointer: String,
        pub family: String,
        pub curve: String,
        #[serde(rename = "N")]
        pub n: u128,
        #[serde(rename = "N_source")]
        pub n_source: String,
        pub cofactor: Option<f64>,
        pub m: Option<u32>,
        pub base_points: Option<f64>,
        pub attempts: Option<f64>,
        pub relations: Option<f64>,
        pub repetitions: Option<f64>,
        pub fraction: Option<f64>,
        pub delta: Option<f64>,
        pub one_over_delta: Option<f64>,
        pub delta_measured: Option<f64>,
        pub delta_capacity: Option<f64>,
        pub delta_capacity_capped: bool,
        pub delta_exponent: Option<f64>,
        pub one_over_delta_exponent: Option<f64>,
        #[serde(rename = "A")]
        pub a: f64,
        #[serde(rename = "sqrt_N")]
        pub sqrt_n: f64,
        #[serde(rename = "sqrt_N_over_A")]
        pub sqrt_n_over_a: f64,
        pub bound_group_ops: Option<f64>,
        #[serde(rename = "bound_group_ops_A")]
        pub bound_group_ops_a: Option<f64>,
        pub bound_group_ops_aut: Option<f64>,
        pub verdict: Verdict,
        pub flags: Vec<String>,
        pub target_mode: String,
        pub targets: u32,
        pub rho_reference: Option<String>,
        pub rho_reference_path: Option<String>,
        #[serde(rename = "rho_S")]
        pub rho_s: Option<f64>,
        #[serde(rename = "rho_S_unit")]
        pub rho_s_unit: Option<String>,
        #[serde(rename = "arm_S")]
        pub arm_s: Option<f64>,
        pub ratio_rho: Option<f64>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub delta_capacity_uniform: Option<f64>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub bound_group_ops_uniform: Option<f64>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub fraction_upper_95: Option<f64>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub fraction_ci95_low: Option<f64>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub fraction_ci95_high: Option<f64>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub fraction_source: Option<String>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub session_id: Option<String>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub record_status: Option<String>,
    }

    #[derive(Clone, Debug, Serialize)]
    pub struct Unmeasurable {
        pub source: String,
        pub arm: String,
        pub reason: String,
        pub path: String,
    }

    #[derive(Serialize)]
    pub struct Summary {
        pub rows: usize,
        pub kills: usize,
        pub permissive: usize,
        pub vacuous: usize,
        pub provisional: usize,
        pub batch_secondary: usize,
        pub censored_zero: usize,
        pub no_data: usize,
        pub skipped_schema: usize,
        pub by_source: BTreeMap<String, usize>,
    }

    impl Summary {
        pub fn from_rows(rows: &[ArmRow]) -> Self {
            let mut s = Summary {
                rows: rows.len(),
                kills: 0,
                permissive: 0,
                vacuous: 0,
                provisional: 0,
                batch_secondary: 0,
                censored_zero: 0,
                no_data: 0,
                skipped_schema: 0,
                by_source: BTreeMap::new(),
            };
            for r in rows {
                match r.verdict {
                    Verdict::Kill => s.kills += 1,
                    Verdict::Permissive => s.permissive += 1,
                    Verdict::Vacuous => s.vacuous += 1,
                    Verdict::Provisional => s.provisional += 1,
                    Verdict::BatchSecondary => s.batch_secondary += 1,
                    Verdict::CensoredZero => s.censored_zero += 1,
                    Verdict::NoData => s.no_data += 1,
                }
                *s.by_source.entry(r.source.clone()).or_insert(0) += 1;
            }
            s
        }
    }

    #[derive(Serialize)]
    pub struct Census {
        pub schema: &'static str,
        pub tool: &'static str,
        pub repo: RepoInfo,
        pub definitions: Definitions,
        pub rows: Vec<ArmRow>,
        pub summary: Summary,
        pub unmeasurable: Vec<Unmeasurable>,
        pub checks: Vec<Value>,
        #[serde(skip_serializing_if = "Option::is_none")]
        pub stamp: Option<String>,
    }
}

// ── read ───────────────────────────────────────────────────────────────

mod read {
    use super::model::Unmeasurable;
    use super::*;
    use serde::de::DeserializeOwned;
    use serde::Deserialize;

    #[derive(Deserialize)]
    pub struct Leaderboard {
        #[serde(default)]
        pub board: Vec<BoardEntry>,
    }

    #[derive(Deserialize)]
    pub struct BoardEntry {
        #[serde(default)]
        pub regime: String,
        pub slug: String,
        #[serde(default)]
        pub log2_r: Option<f64>,
        #[serde(default)]
        pub cofactor: Option<f64>,
        #[serde(default)]
        pub reference: String,
        #[serde(default)]
        pub reference_s: Option<f64>,
        #[serde(default = "one_u32")]
        pub targets: u32,
        #[serde(default)]
        pub recipes: Vec<Recipe>,
    }

    #[derive(Clone, Deserialize)]
    pub struct Recipe {
        pub variant: String,
        #[serde(default)]
        pub m: Option<u32>,
        #[serde(default)]
        pub base_points: Option<f64>,
        #[serde(default)]
        pub trials: Option<f64>,
        #[serde(default)]
        pub relations: Option<f64>,
        #[serde(default = "one_f64")]
        pub repetitions: f64,
        #[serde(default)]
        pub s: Option<f64>,
        #[serde(default)]
        pub ratio_rho: Option<f64>,
        #[serde(default)]
        pub verified: Option<bool>,
    }

    fn one_u32() -> u32 {
        1
    }
    fn one_f64() -> f64 {
        1.0
    }

    #[derive(Deserialize)]
    pub struct Registry {
        #[serde(default)]
        pub curves: Vec<Curve>,
    }

    #[derive(Deserialize)]
    pub struct Curve {
        pub slug: String,
        #[serde(default)]
        pub cofactor: Option<f64>,
        #[serde(default)]
        pub family: Option<String>,
        #[serde(default)]
        pub representations: Vec<Repr>,
    }

    #[derive(Deserialize)]
    pub struct Repr {
        pub curve: CurveRepr,
    }

    #[derive(Deserialize)]
    pub struct CurveRepr {
        #[serde(default)]
        pub subgroup_order: Value,
        #[serde(default)]
        pub cofactor: Option<f64>,
    }

    #[derive(Clone, Debug)]
    pub struct RegEntry {
        pub n: u128,
        pub h: Option<f64>,
        pub family: Option<String>,
    }

    pub struct RegistryIndex {
        map: BTreeMap<String, RegEntry>,
    }

    impl RegistryIndex {
        pub fn load(path: &Path) -> AppResult<Self> {
            let reg: Registry = load_json(path)?;
            let mut map = BTreeMap::new();
            for c in reg.curves {
                let mut order = None;
                let mut h = c.cofactor;
                for r in &c.representations {
                    if let Some(n) = value_u128(&r.curve.subgroup_order) {
                        order = Some(n);
                        h = r.curve.cofactor.or(h);
                        break;
                    }
                }
                if let Some(n) = order {
                    map.insert(
                        c.slug,
                        RegEntry {
                            n,
                            h,
                            family: c.family,
                        },
                    );
                }
            }
            Ok(Self { map })
        }

        pub fn get(&self, slug: &str) -> Option<&RegEntry> {
            self.map.get(slug)
        }
    }

    #[derive(Deserialize, Default, Clone)]
    pub struct Record {
        #[serde(default)]
        pub arm: String,
        #[serde(default)]
        pub warmup: bool,
        #[serde(default)]
        pub method: Method,
        #[serde(default)]
        pub workload: Workload,
        #[serde(default)]
        pub outcome: Outcome,
        #[serde(default)]
        pub counters: Option<Counters>,
        #[serde(default)]
        pub factor_base: Option<FactorBase>,
        #[serde(default)]
        pub detail: Value,
        #[serde(default)]
        pub cost: Option<Cost>,
        #[serde(default)]
        pub session_id: Option<String>,
    }

    #[derive(Deserialize, Default, Clone)]
    pub struct Method {
        #[serde(default)]
        pub family: String,
        #[serde(default)]
        pub params: Value,
    }

    #[derive(Deserialize, Default, Clone)]
    pub struct Workload {
        #[serde(default)]
        pub curve: RecordCurve,
    }

    #[derive(Deserialize, Default, Clone)]
    pub struct RecordCurve {
        #[serde(default)]
        pub slug: String,
        #[serde(default)]
        pub r: Option<u64>,
        #[serde(default)]
        pub cofactor: Option<f64>,
        #[serde(default)]
        pub family: String,
    }

    #[derive(Deserialize, Default, Clone)]
    pub struct Outcome {
        #[serde(default)]
        pub status: String,
    }

    #[derive(Deserialize, Default, Clone)]
    pub struct Counters {
        #[serde(default)]
        pub targets_tried: Option<u64>,
        #[serde(default)]
        pub relations_found: Option<u64>,
    }

    #[derive(Deserialize, Default, Clone)]
    pub struct FactorBase {
        #[serde(default)]
        pub signed_points: Option<u64>,
    }

    #[derive(Deserialize, Default, Clone)]
    pub struct Cost {
        #[serde(default)]
        pub total_gae: Option<f64>,
        #[serde(default)]
        pub s: Option<f64>,
    }

    #[derive(Deserialize)]
    struct BrowserRaw {
        #[serde(default)]
        yields: Vec<YieldRow>,
    }

    #[derive(Deserialize)]
    struct YieldRow {
        #[serde(default)]
        session_id: String,
        #[serde(default)]
        arm: String,
        #[serde(default)]
        status: String,
        #[serde(default)]
        curve: String,
        #[serde(default)]
        target_index: Option<u32>,
        #[serde(default)]
        trials: Option<f64>,
        #[serde(default)]
        relations: Option<f64>,
        #[serde(default)]
        fb_signed_points: Option<f64>,
        #[serde(default)]
        summands: Option<u32>,
        #[serde(default)]
        oracle: Option<String>,
        #[serde(default)]
        s: Option<f64>,
        #[serde(default)]
        total_gae: Option<f64>,
    }

    #[derive(Clone, Debug)]
    pub struct SessionGroup {
        pub session_id: String,
        pub session_name: String,
        pub curve: String,
        pub family: String,
        pub arm: String,
        pub n: Option<u128>,
        pub h: Option<f64>,
        pub b: Option<f64>,
        pub m: Option<u32>,
        pub n_conflict: bool,
        pub b_conflict: bool,
        pub m_conflict: bool,
        pub attempts: f64,
        pub relations: f64,
        pub records: usize,
        pub statuses: BTreeSet<String>,
        pub gae_sum: f64,
        pub gae_n: usize,
        pub s_sum: f64,
        pub s_n: usize,
        pub path: String,
    }

    #[derive(Clone, Debug)]
    pub struct RhoRef {
        pub arm: String,
        pub gae_mean: Option<f64>,
        pub s_mean: Option<f64>,
        pub path: String,
    }

    pub struct SessionScan {
        pub groups: Vec<SessionGroup>,
        pub rho: BTreeMap<(String, String), RhoRef>,
        pub skipped_schema: usize,
    }

    #[derive(Clone, Debug)]
    pub struct YieldGroup {
        pub session_id: String,
        pub curve: String,
        pub arm: String,
        pub attempts: f64,
        pub relations: f64,
        pub rows: usize,
        pub statuses: BTreeSet<String>,
        pub b: Option<f64>,
        pub m: Option<u32>,
        pub b_conflict: bool,
        pub m_conflict: bool,
        pub s_sum: f64,
        pub s_n: usize,
        pub gae_sum: f64,
        pub gae_n: usize,
        pub targets: BTreeSet<u32>,
    }

    pub struct BrowserScan {
        pub groups: Vec<YieldGroup>,
    }

    #[derive(Clone, Debug)]
    pub struct BoundaryRow {
        pub instance: String,
        pub variant: String,
        pub log2_r: f64,
        pub h: Option<f64>,
        pub b: Option<f64>,
        pub m: Option<u32>,
        pub s: Option<f64>,
        pub rho_s: Option<f64>,
        pub yield_over_ceiling: Option<f64>,
        pub pointer: String,
    }

    pub struct BoundaryScan {
        pub rows: Vec<BoundaryRow>,
        pub skipped: Vec<Unmeasurable>,
    }

    #[derive(Deserialize)]
    pub struct AuditTable {
        #[serde(default)]
        pub rows: Vec<AuditRow>,
    }

    #[derive(Deserialize)]
    pub struct AuditRow {
        pub id: String,
        #[serde(default)]
        pub delta_used: Option<f64>,
        #[serde(default)]
        pub inv_delta: Option<f64>,
        #[serde(default)]
        pub delta_measured: Option<f64>,
        #[serde(default)]
        pub delta_counting_upper: Option<f64>,
    }

    pub fn load_json<T: DeserializeOwned>(path: &Path) -> AppResult<T> {
        let s = fs::read_to_string(path)
            .map_err(|e| AppError::input("E_IO", format!("{}: {e}", path.display())))?;
        serde_json::from_str(&s)
            .map_err(|e| AppError::input("E_SCHEMA", format!("{}: {e}", path.display())))
    }

    pub fn load_jsonl<T: DeserializeOwned>(path: &Path) -> AppResult<Vec<T>> {
        let s = fs::read_to_string(path)
            .map_err(|e| AppError::input("E_IO", format!("{}: {e}", path.display())))?;
        let mut out = Vec::new();
        for (i, line) in s.lines().enumerate() {
            let line = line.trim();
            if line.is_empty() {
                continue;
            }
            let v = serde_json::from_str(line).map_err(|e| {
                AppError::input("E_SCHEMA", format!("{}:{}: {e}", path.display(), i + 1))
            })?;
            out.push(v);
        }
        Ok(out)
    }

    pub fn load_leaderboard(root: &Path) -> AppResult<Leaderboard> {
        load_json(&root.join("docs/ic/leaderboard.json"))
    }

    pub fn load_audit(path: &Path) -> AppResult<AuditTable> {
        load_json(path)
    }

    fn value_u128(v: &Value) -> Option<u128> {
        match v {
            Value::String(s) => s.trim().parse::<u128>().ok(),
            Value::Number(n) => n.as_u64().map(u128::from),
            _ => None,
        }
    }

    pub fn value_f64(v: &Value) -> Option<f64> {
        match v {
            Value::Number(n) => n.as_f64(),
            Value::String(s) => s.trim().parse::<f64>().ok(),
            _ => None,
        }
    }

    pub fn value_u32(v: &Value) -> Option<u32> {
        match v {
            Value::Number(n) => n.as_u64().map(|x| x as u32),
            Value::String(s) => s.trim().parse::<u32>().ok(),
            _ => None,
        }
    }

    pub fn path_get<'a>(v: &'a Value, path: &str) -> Option<&'a Value> {
        let mut cur = v;
        for key in path.split('.') {
            cur = cur.get(key)?;
        }
        Some(cur)
    }

    /// Parse `m=2`, `m:2` (oracle strings).  Does not parse `_m2`.
    pub fn parse_m_token(s: &str) -> Option<u32> {
        let b = s.as_bytes();
        for i in 0..b.len() {
            if b[i] == b'm' && i + 1 < b.len() && (b[i + 1] == b'=' || b[i + 1] == b':') {
                let mut j = i + 2;
                let mut n = 0u32;
                let mut any = false;
                while j < b.len() && b[j].is_ascii_digit() {
                    n = n.saturating_mul(10).saturating_add((b[j] - b'0') as u32);
                    any = true;
                    j += 1;
                }
                if any && (2..=6).contains(&n) {
                    return Some(n);
                }
            }
        }
        None
    }

    /// Parse the binary field degree from `f2m17` (also `GF(2^17)` in a
    /// caller that strips the prefix).
    pub fn parse_f2m_bits(s: &str) -> Option<u32> {
        let i = s.find("f2m")?;
        s[i + 3..]
            .chars()
            .take_while(|c| c.is_ascii_digit())
            .collect::<String>()
            .parse::<u32>()
            .ok()
    }

    /// Parse `m2`/`m3`/`m4` from a variant name or slug.
    pub fn parse_m_variant(s: &str) -> Option<u32> {
        let b = s.as_bytes();
        for i in 0..b.len().saturating_sub(1) {
            if b[i] == b'm' && b[i + 1].is_ascii_digit() {
                let d = (b[i + 1] - b'0') as u32;
                if (2..=6).contains(&d) {
                    return Some(d);
                }
            }
        }
        None
    }

    pub fn record_m(rec: &Record) -> Option<u32> {
        path_get(&rec.detail, "decomposition.summands")
            .and_then(value_u32)
            .or_else(|| path_get(&rec.method.params, "summands").and_then(value_u32))
            .or_else(|| {
                path_get(&rec.method.params, "oracle")
                    .and_then(Value::as_str)
                    .and_then(parse_m_token)
            })
    }

    fn session_id_from_dir(dir: &Path) -> Option<String> {
        let p = dir.join("session.json");
        let s = fs::read_to_string(p).ok()?;
        let v: Value = serde_json::from_str(&s).ok()?;
        v.get("session_id")?.as_str().map(str::to_string)
    }

    /// The spec's direct-record study (§2.4/§3.2).  See deviation 2 in the
    /// crate doc comment: this is deliberately narrower than all of
    /// `research/*/sessions/*`.
    pub const SESSION_STUDY: &str = "research/ecbench_factor_bases_20261013/sessions";

    pub fn load_sessions(root: &Path) -> AppResult<SessionScan> {
        let base = root.join(SESSION_STUDY);
        let mut dirs = Vec::new();
        if base.is_dir() {
            for e in fs::read_dir(&base)
                .map_err(|e| AppError::input("E_IO", format!("{}: {e}", base.display())))?
            {
                let e =
                    e.map_err(|e| AppError::input("E_IO", format!("{}: {e}", base.display())))?;
                let p = e.path();
                if p.is_dir() && p.join("records.jsonl").is_file() {
                    dirs.push(p);
                }
            }
        }
        dirs.sort();

        let mut groups: BTreeMap<(String, String, String), SessionGroup> = BTreeMap::new();
        struct RhoAcc {
            arm: String,
            gae_sum: f64,
            gae_n: usize,
            s_sum: f64,
            s_n: usize,
            records: usize,
            path: String,
        }
        let mut rho_acc: BTreeMap<(String, String, String), RhoAcc> = BTreeMap::new();
        let mut skipped_schema = 0usize;

        for dir in dirs {
            let path = dir.join("records.jsonl");
            let raw: Vec<Value> = load_jsonl(&path)?;
            let mut recs = Vec::new();
            for v in raw {
                let schema = v.get("schema").and_then(Value::as_str).unwrap_or("");
                if schema != "ecbench.record/v1" {
                    skipped_schema += 1;
                    continue;
                }
                let rec: Record = serde_json::from_value(v)
                    .map_err(|e| AppError::input("E_SCHEMA", format!("{}: {e}", path.display())))?;
                recs.push(rec);
            }
            let session_name = dir
                .file_name()
                .map(|s| s.to_string_lossy().to_string())
                .unwrap_or_else(|| "?".to_string());
            let session_id = recs
                .iter()
                .find_map(|r| r.session_id.clone())
                .or_else(|| session_id_from_dir(&dir))
                .unwrap_or_else(|| session_name.clone());
            let path_s = path
                .strip_prefix(root)
                .unwrap_or(&path)
                .to_string_lossy()
                .to_string();

            for rec in recs {
                if rec.warmup {
                    continue;
                }
                let curve = rec.workload.curve.slug.clone();
                if rec.method.family == "rho" {
                    if rec.outcome.status != "verified" && rec.outcome.status != "exhausted" {
                        continue;
                    }
                    let key = (session_id.clone(), curve.clone(), rec.arm.clone());
                    let e = rho_acc.entry(key).or_insert_with(|| RhoAcc {
                        arm: rec.arm.clone(),
                        gae_sum: 0.0,
                        gae_n: 0,
                        s_sum: 0.0,
                        s_n: 0,
                        records: 0,
                        path: path_s.clone(),
                    });
                    if let Some(c) = &rec.cost {
                        if let Some(g) = c.total_gae {
                            e.gae_sum += g;
                            e.gae_n += 1;
                        }
                        if let Some(s) = c.s {
                            e.s_sum += s;
                            e.s_n += 1;
                        }
                    }
                    e.records += 1;
                    continue;
                }
                if rec.method.family != "ic" {
                    continue;
                }
                if rec.outcome.status != "verified" && rec.outcome.status != "exhausted" {
                    continue;
                }
                let (Some(c), Some(t), Some(r)) = (
                    rec.counters.as_ref(),
                    rec.counters.as_ref().and_then(|c| c.targets_tried),
                    rec.counters.as_ref().and_then(|c| c.relations_found),
                ) else {
                    continue;
                };
                let _ = c;
                if t == 0 {
                    continue;
                }
                let key = (session_id.clone(), curve.clone(), rec.arm.clone());
                let g = groups.entry(key).or_insert_with(|| SessionGroup {
                    session_id: session_id.clone(),
                    session_name: session_name.clone(),
                    curve: curve.clone(),
                    family: rec.workload.curve.family.clone(),
                    arm: rec.arm.clone(),
                    n: None,
                    h: rec.workload.curve.cofactor,
                    b: None,
                    m: None,
                    n_conflict: false,
                    b_conflict: false,
                    m_conflict: false,
                    attempts: 0.0,
                    relations: 0.0,
                    records: 0,
                    statuses: BTreeSet::new(),
                    gae_sum: 0.0,
                    gae_n: 0,
                    s_sum: 0.0,
                    s_n: 0,
                    path: path_s.clone(),
                });
                g.attempts += t as f64;
                g.relations += r as f64;
                g.records += 1;
                g.statuses.insert(rec.outcome.status.clone());
                if let Some(n) = rec.workload.curve.r {
                    let n = n as u128;
                    if !g.n_conflict {
                        match g.n {
                            Some(old) if old != n => {
                                g.n_conflict = true;
                                g.n = None;
                            }
                            None => g.n = Some(n),
                            _ => {}
                        }
                    }
                }
                if let Some(h) = rec.workload.curve.cofactor {
                    g.h.get_or_insert(h);
                }
                let b = rec.factor_base.as_ref().and_then(|f| f.signed_points);
                if let Some(b) = b {
                    let b = b as f64;
                    if !g.b_conflict {
                        match g.b {
                            Some(old) if old != b => {
                                g.b_conflict = true;
                                g.b = None;
                            }
                            None => g.b = Some(b),
                            _ => {}
                        }
                    }
                }
                let m = record_m(&rec);
                if let Some(m) = m {
                    if !g.m_conflict {
                        match g.m {
                            Some(old) if old != m => {
                                g.m_conflict = true;
                                g.m = None;
                            }
                            None => g.m = Some(m),
                            _ => {}
                        }
                    }
                }
                if let Some(c) = &rec.cost {
                    if let Some(x) = c.total_gae {
                        g.gae_sum += x;
                        g.gae_n += 1;
                    }
                    if let Some(x) = c.s {
                        g.s_sum += x;
                        g.s_n += 1;
                    }
                }
            }
        }

        // The best-populated non-warmup rho arm per (session, curve).
        let mut best: BTreeMap<(String, String), RhoRef> = BTreeMap::new();
        let mut best_count: BTreeMap<(String, String), usize> = BTreeMap::new();
        for ((sid, curve, _arm), a) in rho_acc {
            let key = (sid.clone(), curve);
            let better = match best_count.get(&key) {
                None => true,
                Some(&c) => a.records > c,
            };
            if better {
                best_count.insert(key.clone(), a.records);
                best.insert(
                    key,
                    RhoRef {
                        arm: a.arm,
                        gae_mean: if a.gae_n > 0 {
                            Some(a.gae_sum / a.gae_n as f64)
                        } else {
                            None
                        },
                        s_mean: if a.s_n > 0 {
                            Some(a.s_sum / a.s_n as f64)
                        } else {
                            None
                        },
                        path: a.path,
                    },
                );
            }
        }

        Ok(SessionScan {
            groups: groups.into_values().collect(),
            rho: best,
            skipped_schema,
        })
    }

    pub fn load_browser(root: &Path) -> AppResult<BrowserScan> {
        let raw: BrowserRaw = load_json(&root.join("docs/browser/data.json"))?;
        let mut groups: BTreeMap<(String, String, String), YieldGroup> = BTreeMap::new();
        for y in raw.yields {
            if y.status != "verified" && y.status != "exhausted" {
                continue;
            }
            let (Some(t), Some(r)) = (y.trials, y.relations) else {
                continue;
            };
            if !t.is_finite() || t <= 0.0 || !r.is_finite() || r < 0.0 {
                continue;
            }
            let key = (y.session_id.clone(), y.curve.clone(), y.arm.clone());
            let g = groups.entry(key).or_insert_with(|| YieldGroup {
                session_id: y.session_id.clone(),
                curve: y.curve.clone(),
                arm: y.arm.clone(),
                attempts: 0.0,
                relations: 0.0,
                rows: 0,
                statuses: BTreeSet::new(),
                b: None,
                m: None,
                b_conflict: false,
                m_conflict: false,
                s_sum: 0.0,
                s_n: 0,
                gae_sum: 0.0,
                gae_n: 0,
                targets: BTreeSet::new(),
            });
            g.attempts += t;
            g.relations += r;
            g.rows += 1;
            g.statuses.insert(y.status.clone());
            if let Some(ti) = y.target_index {
                g.targets.insert(ti);
            }
            if !g.b_conflict {
                match (g.b, y.fb_signed_points) {
                    (Some(a), Some(b)) if a != b => {
                        g.b_conflict = true;
                        g.b = None;
                    }
                    (None, Some(b)) => g.b = Some(b),
                    _ => {}
                }
            }
            let m = y
                .summands
                .or_else(|| y.oracle.as_deref().and_then(parse_m_token));
            if !g.m_conflict {
                match (g.m, m) {
                    (Some(a), Some(b)) if a != b => {
                        g.m_conflict = true;
                        g.m = None;
                    }
                    (None, Some(b)) => g.m = Some(b),
                    _ => {}
                }
            }
            if let Some(s) = y.s {
                g.s_sum += s;
                g.s_n += 1;
            }
            if let Some(x) = y.total_gae {
                g.gae_sum += x;
                g.gae_n += 1;
            }
        }
        Ok(BrowserScan {
            groups: groups.into_values().collect(),
        })
    }

    pub fn load_boundary(root: &Path) -> AppResult<BoundaryScan> {
        let v: Value = load_json(&root.join("docs/ic/boundary_targets.json"))?;
        let arr = v
            .pointer("/supplementary_charged_ledger/data/regimes/koblitz/records/vs_rho/current/metrics/operation_counted_whole_process_2026_09_22_round5/by_instance")
            .and_then(Value::as_array)
            .ok_or_else(|| {
                AppError::input(
                    "E_SCHEMA",
                    "docs/ic/boundary_targets.json: missing by_instance",
                )
            })?;
        let mut rows = Vec::new();
        let mut skipped = Vec::new();
        for (i, x) in arr.iter().enumerate() {
            let instance = x
                .get("instance")
                .and_then(Value::as_str)
                .unwrap_or("?")
                .to_string();
            let variant = x
                .get("variant")
                .and_then(Value::as_str)
                .unwrap_or("?")
                .to_string();
            let pointer = format!(
                "docs/ic/boundary_targets.json supplementary_charged_ledger.data.regimes.koblitz.records.vs_rho.current.metrics.operation_counted_whole_process_2026_09_22_round5.by_instance[{i}]"
            );
            let m = parse_m_variant(&variant);
            let log2_r = x.get("log2_r").and_then(value_f64);
            let yoc = x.get("yield_over_ceiling_exact").and_then(value_f64);
            if m.is_none() || log2_r.is_none() || yoc.is_none() {
                skipped.push(Unmeasurable {
                    source: "boundary".to_string(),
                    arm: format!("{instance}/{variant}"),
                    reason: if m.is_none() {
                        "unparseable_m".to_string()
                    } else {
                        "missing_ratio_or_log2_r".to_string()
                    },
                    path: pointer,
                });
                continue;
            }
            rows.push(BoundaryRow {
                instance,
                variant,
                log2_r: log2_r.unwrap(),
                h: x.get("cofactor").and_then(value_f64),
                b: x.get("signed_points").and_then(value_f64),
                m,
                s: x.get("S").and_then(value_f64),
                rho_s: x.get("rho_S").and_then(value_f64),
                yield_over_ceiling: yoc,
                pointer,
            });
        }
        Ok(BoundaryScan { rows, skipped })
    }
}

// ── calc ───────────────────────────────────────────────────────────────

mod calc {
    use super::*;

    /// `ln C(f + j − 1, j)`: multisets of `j` factor-base points.
    pub fn ln_multiset(f: f64, j: u32) -> f64 {
        let mut acc = 0.0;
        for i in 0..j {
            acc += (f + i as f64).ln() - (i as f64 + 1.0).ln();
        }
        acc
    }

    /// Upper bound on δ for an `m`-term decomposition oracle over a factor
    /// base of `f` (signed) points, in a subgroup of order `r`, with `c`
    /// torsion classes a relation may absorb:
    /// `δ ≤ min(1, c · Σ_{j=1..m} C(f + j − 1, j) / r)`.
    ///
    /// Exact port of `examples/lit2026_w3_ggm_audit.rs:72-95`, including the
    /// `min(1, …)` cap and the `ln C` accumulation.
    pub fn delta_upper(f: f64, m: u32, r: f64, c: f64) -> f64 {
        let mut s = 0.0f64;
        for j in 1..=m {
            s += (ln_multiset(f, j) + c.ln() - r.ln()).exp();
        }
        s.min(1.0)
    }

    pub fn delta_exponent(f: f64, n: f64) -> Option<f64> {
        if f > 0.0 && f < 1.0 && n > 1.0 && n.is_finite() {
            Some(-f.ln() / n.ln())
        } else if f == 1.0 {
            Some(0.0)
        } else {
            None
        }
    }

    pub fn one_over_delta_exponent(f: f64, n: f64) -> Option<f64> {
        if f > 0.0 && f < 1.0 && n > 1.0 && n.is_finite() {
            Some(-n.ln() / f.ln())
        } else {
            None
        }
    }

    /// Wilson score interval at 95 %, with `x` successes in `n` trials.
    pub fn wilson_interval(x: f64, n: f64) -> Option<(f64, f64)> {
        if n.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater)
            || !x.is_finite()
            || !n.is_finite()
        {
            return None;
        }
        let z = 1.959_963_984_540_054f64;
        let p = (x / n).clamp(0.0, 1.0);
        let z2 = z * z;
        let denom = 1.0 + z2 / n;
        let center = (p + z2 / (2.0 * n)) / denom;
        let half = z * ((p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt()) / denom;
        Some(((center - half).max(0.0), (center + half).min(1.0)))
    }

    #[derive(Clone, Debug, Default)]
    pub struct Input {
        pub n: f64,
        pub h: Option<f64>,
        pub b: Option<f64>,
        pub m: Option<u32>,
        pub attempts: Option<f64>,
        pub relations: Option<f64>,
        /// Derived fraction (boundary rows).  When set, `attempts`/`relations`
        /// are descriptive only.
        pub derived_fraction: Option<f64>,
        pub repetitions: f64,
        pub a: Option<f64>,
        pub a_defaulted: bool,
    }

    #[derive(Clone, Debug)]
    pub struct Metrics {
        pub fraction: Option<f64>,
        pub delta_measured: Option<f64>,
        pub delta_capacity: Option<f64>,
        pub delta_capacity_capped: bool,
        pub delta_used: Option<f64>,
        pub one_over_delta: Option<f64>,
        pub delta_exponent: Option<f64>,
        pub one_over_delta_exponent: Option<f64>,
        pub fraction_upper_95: Option<f64>,
        pub ci: Option<(f64, f64)>,
        pub a: f64,
        pub sqrt_n: f64,
        pub sqrt_n_over_a: f64,
        pub bound_group_ops: Option<f64>,
        pub bound_group_ops_a: Option<f64>,
        pub bound_group_ops_aut: Option<f64>,
        pub verdict: model::Verdict,
        pub flags: Vec<String>,
    }

    #[allow(clippy::redundant_guards)]
    pub fn compute(inp: &Input) -> AppResult<Metrics> {
        if !inp.n.is_finite() || inp.n <= 1.0 {
            return Err(AppError::input(
                "E_BAD_N",
                format!("subgroup order N must be > 1, got {}", inp.n),
            ));
        }
        let a = inp.a.unwrap_or(2.0);
        if !a.is_finite() || a < 1.0 {
            return Err(AppError::input(
                "E_BAD_A",
                format!("A must be >= 1, got {a}"),
            ));
        }
        let mut flags = Vec::new();
        if inp.h.is_none() {
            flags.push("cofactor_defaulted".to_string());
        }
        if inp.a_defaulted {
            flags.push("A_defaulted".to_string());
        }
        let h = inp.h.unwrap_or(1.0);
        if !h.is_finite() || h < 0.0 {
            return Err(AppError::input(
                "E_BAD_COFACTOR",
                format!("cofactor must be finite and >= 0, got {h}"),
            ));
        }

        let mut delta_capacity = None;
        let mut delta_capacity_capped = false;
        if let (Some(b), Some(m)) = (inp.b, inp.m) {
            if m > 0 && b.is_finite() && b >= 0.0 {
                let raw = delta_upper(b, m, inp.n, h);
                delta_capacity_capped = raw >= 1.0;
                delta_capacity = Some(raw.min(1.0));
                if delta_capacity_capped {
                    flags.push("capacity_capped".to_string());
                }
            } else {
                flags.push("no_capacity_bound".to_string());
            }
        } else {
            flags.push("no_capacity_bound".to_string());
        }

        let mut fraction = inp.derived_fraction;
        if fraction.is_none() {
            match (inp.attempts, inp.relations) {
                (Some(t), Some(r)) => {
                    if !t.is_finite() || t <= 0.0 {
                        return Err(AppError::input(
                            "E_NO_ATTEMPTS",
                            format!("attempts must be positive, got {t}"),
                        ));
                    }
                    if !r.is_finite() || r < 0.0 {
                        return Err(AppError::input(
                            "E_BAD_RELATIONS",
                            format!("relations must be finite and >= 0, got {r}"),
                        ));
                    }
                    if r > t * (1.0 + 1e-9) {
                        return Err(AppError::input(
                            "E_REL_GT_TRIALS",
                            format!("relations {r} > attempts {t}"),
                        ));
                    }
                    fraction = Some(r / t);
                }
                (None, Some(_)) => {
                    return Err(AppError::input(
                        "E_NO_ATTEMPTS",
                        "relations present but attempts missing",
                    ));
                }
                _ => {}
            }
        }

        let mut delta_exponent = None;
        let mut one_over_delta_exponent = None;
        let mut fraction_upper_95 = None;
        let mut ci = None;
        if let Some(f) = fraction {
            if !f.is_finite() || !(0.0..=1.0 + 1e-12).contains(&f) {
                return Err(AppError::input(
                    "E_BAD_FRACTION",
                    format!("fraction must be in [0,1], got {f}"),
                ));
            }
            let f = f.clamp(0.0, 1.0);
            fraction = Some(f);
            if f == 0.0 {
                flags.push("zero_hits".to_string());
                if let Some(t) = inp.attempts {
                    if t > 0.0 {
                        fraction_upper_95 = Some(1.0 - 0.05f64.powf(1.0 / t));
                    }
                }
            } else if f == 1.0 {
                flags.push("fraction_at_ceiling".to_string());
                delta_exponent = Some(0.0);
            } else {
                delta_exponent = self::delta_exponent(f, inp.n);
                one_over_delta_exponent = self::one_over_delta_exponent(f, inp.n);
            }
            if f > 0.0 && f < 1.0 {
                if let Some(t) = inp.attempts {
                    let reps = if inp.repetitions > 0.0 {
                        inp.repetitions
                    } else {
                        1.0
                    };
                    let n_eff = t * reps;
                    ci = wilson_interval(f * n_eff, n_eff);
                    if reps > 1.0 {
                        flags.push("interval_on_means".to_string());
                    }
                }
            }
        }

        let delta_used = match (delta_capacity, fraction) {
            (Some(c), Some(f)) => Some(c.max(f)),
            (Some(c), None) => Some(c),
            (None, Some(f)) if f > 0.0 => Some(f),
            _ => None,
        };
        let one_over_delta = delta_used.filter(|d| *d > 0.0).map(|d| 1.0 / d);
        let sqrt_n = inp.n.sqrt();
        let sqrt_n_over_a = (inp.n / a).sqrt();
        let bound_group_ops = one_over_delta.map(|x| sqrt_n.min(x));
        let bound_group_ops_a = one_over_delta.map(|x| sqrt_n_over_a.min(x));
        let bound_group_ops_aut = delta_used
            .filter(|d| *d > 0.0)
            .map(|d| sqrt_n_over_a.min(1.0 / (a * d)));

        if let (Some(c), Some(f)) = (delta_capacity, fraction) {
            if f > 0.0 {
                let inv_used = 1.0 / c.max(f);
                if 1.0 / f > sqrt_n && inv_used <= sqrt_n {
                    flags.push("kill_measured_only".to_string());
                }
            }
        }
        if fraction.is_none() && delta_capacity.is_some() {
            flags.push("capacity_only".to_string());
        }
        if let Some((lo, hi)) = ci {
            let threshold = 1.0 / sqrt_n;
            if lo < threshold && threshold < hi {
                flags.push("ci_crosses_kill_threshold".to_string());
            }
        }

        let verdict = if delta_used.map(|d| d >= 1.0).unwrap_or(false) {
            model::Verdict::Vacuous
        } else if delta_capacity.is_none() {
            match fraction {
                Some(f) if f == 0.0 => model::Verdict::CensoredZero,
                Some(_) => model::Verdict::Provisional,
                None => model::Verdict::Provisional,
            }
        } else {
            let inv = one_over_delta.expect("capacity with finite delta");
            if inv > sqrt_n {
                model::Verdict::Kill
            } else if inv < sqrt_n {
                model::Verdict::Permissive
            } else {
                flags.push("bound_equals_sqrt_n".to_string());
                model::Verdict::Permissive
            }
        };

        flags.sort();
        flags.dedup();
        Ok(Metrics {
            fraction,
            delta_measured: fraction,
            delta_capacity,
            delta_capacity_capped,
            delta_used,
            one_over_delta,
            delta_exponent,
            one_over_delta_exponent,
            fraction_upper_95,
            ci,
            a,
            sqrt_n,
            sqrt_n_over_a,
            bound_group_ops,
            bound_group_ops_a,
            bound_group_ops_aut,
            verdict,
            flags,
        })
    }
}

// ── emit ───────────────────────────────────────────────────────────────

mod emit {
    use super::*;

    pub fn write(census: &model::Census, out: Option<&Path>, format: &Format) -> AppResult<()> {
        match format {
            Format::Json => {
                let s = serde_json::to_string_pretty(census)
                    .map_err(|e| AppError::input("E_SERIALIZE", e.to_string()))?;
                write_text(out, &s)
            }
            Format::Table => {
                let mut s = String::new();
                s.push_str("arm\tN\tattempts\trelations\tfraction\tdelta\t1/delta\tsqrt_N\trho_S\trho_S_unit\tverdict\n");
                for r in &census.rows {
                    s.push_str(&format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.9}\t{}\t{}\t{}\n",
                        r.arm,
                        r.n,
                        fmt_opt(r.attempts),
                        fmt_opt(r.relations),
                        fmt_opt(r.fraction),
                        fmt_opt(r.delta),
                        fmt_opt(r.one_over_delta),
                        r.sqrt_n,
                        fmt_opt(r.rho_s),
                        r.rho_s_unit.as_deref().unwrap_or("-"),
                        r.verdict.as_str(),
                    ));
                }
                for c in &census.checks {
                    s.push_str(&format!(
                        "# check {} {} {}\n",
                        c["check"].as_str().unwrap_or("?"),
                        if c["ok"].as_bool().unwrap_or(false) {
                            "ok"
                        } else {
                            "FAIL"
                        },
                        c["detail"].as_str().unwrap_or("")
                    ));
                }
                write_text(out, &s)
            }
        }
    }

    fn fmt_opt(v: Option<f64>) -> String {
        match v {
            Some(x) => format!("{x:.9}"),
            None => "-".to_string(),
        }
    }

    fn write_text(out: Option<&Path>, s: &str) -> AppResult<()> {
        match out {
            Some(p) if p.as_os_str() != "-" => {
                fs::write(p, s)
                    .map_err(|e| AppError::input("E_IO", format!("{}: {e}", p.display())))?;
                Ok(())
            }
            _ => {
                let mut stdout = io::stdout().lock();
                stdout
                    .write_all(s.as_bytes())
                    .and_then(|_| stdout.write_all(b"\n"))
                    .map_err(|e| AppError::input("E_IO", format!("stdout: {e}")))
            }
        }
    }
}

// ── check ──────────────────────────────────────────────────────────────

mod check {
    use super::*;

    fn rel_close(a: f64, b: f64, tol: f64) -> bool {
        if a == b {
            return true;
        }
        if !a.is_finite() || !b.is_finite() {
            return false;
        }
        let scale = a.abs().max(b.abs());
        if scale == 0.0 {
            return false;
        }
        (a - b).abs() <= tol * scale
    }

    fn cmp_opt(
        id: &str,
        field: &str,
        ours: Option<f64>,
        theirs: Option<f64>,
        out: &mut Vec<String>,
    ) {
        match (ours, theirs) {
            (Some(a), Some(b)) => {
                if !rel_close(a, b, 1e-12) {
                    out.push(format!("{id} {field}: ours {a:?} table {b:?}"));
                }
            }
            (None, None) => {}
            _ => out.push(format!("{id} {field}: ours {ours:?} table {theirs:?}")),
        }
    }

    pub fn session_vs_yields(
        sessions: &read::SessionScan,
        browser: &read::BrowserScan,
    ) -> Vec<Value> {
        let mut map: BTreeMap<(String, String, String), (u64, u64)> = BTreeMap::new();
        for g in &browser.groups {
            map.insert(
                (g.session_id.clone(), g.curve.clone(), g.arm.clone()),
                (g.attempts.round() as u64, g.relations.round() as u64),
            );
        }
        let mut out = Vec::new();
        for g in &sessions.groups {
            let key = (g.session_id.clone(), g.curve.clone(), g.arm.clone());
            let rec_t = g.attempts.round() as u64;
            let rec_r = g.relations.round() as u64;
            match map.get(&key) {
                Some(&(yt, yr)) => {
                    let ok = yt == rec_t && yr == rec_r;
                    out.push(json!({
                        "check": "session_vs_yields",
                        "arm": g.arm,
                        "session_id": g.session_id,
                        "ok": ok,
                        "detail": format!("records {rec_t}/{rec_r} == yields {yt}/{yr}"),
                    }));
                }
                None => out.push(json!({
                    "check": "session_vs_yields",
                    "arm": g.arm,
                    "session_id": g.session_id,
                    "ok": false,
                    "detail": format!("no yields rows for {}/{}/{}", g.session_id, g.curve, g.arm),
                })),
            }
        }
        out
    }

    pub fn manual(rows: &[model::ArmRow]) -> Value {
        let mut bad = Vec::new();
        let fp = rows
            .iter()
            .find(|r| r.arm_id == "icv1-fp10-t5-192cb216/mitm_m2_negfold_walk_balanced");
        let f: f64 = 5.66666666667f64 / 92.0;
        let cap: f64 = (10.0 + 55.0) / 823.0;
        let used: f64 = cap.max(f);
        let inv: f64 = 1.0 / used;
        let exp: f64 = -f.ln() / 823f64.ln();
        let inv_exp: f64 = 1.0 / exp;
        match fp {
            None => bad.push("missing fp10 row".to_string()),
            Some(r) => {
                let checks = [
                    ("fraction", r.fraction, Some(f)),
                    ("delta_capacity", r.delta_capacity, Some(cap)),
                    ("delta", r.delta, Some(used)),
                    ("one_over_delta", r.one_over_delta, Some(inv)),
                    ("delta_exponent", r.delta_exponent, Some(exp)),
                    (
                        "one_over_delta_exponent",
                        r.one_over_delta_exponent,
                        Some(inv_exp),
                    ),
                ];
                for (name, ours, want) in checks {
                    match (ours, want) {
                        (Some(a), Some(b)) if rel_close(a, b, 1e-9) => {}
                        _ => bad.push(format!("fp10 {name}: ours {ours:?} want {want:?}")),
                    }
                }
            }
        }

        let p20 = rows
            .iter()
            .find(|r| r.source == "sessions" && r.arm == "ic-p20-abscissa");
        let sf: f64 = 82.0 / 22946.0;
        let scap: f64 = (64.0 + 65.0 * 64.0 / 2.0) / 562427.0;
        let sused: f64 = scap.max(sf);
        let sinv: f64 = 1.0 / sused;
        let sexp: f64 = -sf.ln() / 562427f64.ln();
        let sinv_exp: f64 = 1.0 / sexp;
        let ssqrt: f64 = 562427f64.sqrt();
        match p20 {
            None => bad.push("missing prime20 abscissa row".to_string()),
            Some(r) => {
                let checks = [
                    ("fraction", r.fraction, Some(sf)),
                    ("delta_capacity", r.delta_capacity, Some(scap)),
                    ("delta", r.delta, Some(sused)),
                    ("one_over_delta", r.one_over_delta, Some(sinv)),
                    ("sqrt_N", Some(r.sqrt_n), Some(ssqrt)),
                    ("delta_exponent", r.delta_exponent, Some(sexp)),
                    (
                        "one_over_delta_exponent",
                        r.one_over_delta_exponent,
                        Some(sinv_exp),
                    ),
                ];
                for (name, ours, want) in checks {
                    match (ours, want) {
                        (Some(a), Some(b)) if rel_close(a, b, 1e-9) => {}
                        _ => bad.push(format!("prime20 {name}: ours {ours:?} want {want:?}")),
                    }
                }
            }
        }

        let ok = bad.is_empty();
        json!({
            "check": "manual_arithmetic",
            "ok": ok,
            "detail": if ok {
                "fp10 and prime20 by-hand values match to 1e-9 relative".to_string()
            } else {
                bad.join("; ")
            },
        })
    }

    pub fn audit(
        rows: &[model::ArmRow],
        expected_ids: &BTreeSet<String>,
        path: &Path,
    ) -> AppResult<Value> {
        let table = read::load_audit(path)?;
        let mut by_id: BTreeMap<&str, &read::AuditRow> = BTreeMap::new();
        for r in &table.rows {
            by_id.insert(r.id.as_str(), r);
        }
        let mut mismatches = Vec::new();
        let mut matched = 0usize;
        let mut overlapping = 0usize;
        let row_by_id: BTreeMap<&str, &model::ArmRow> =
            rows.iter().map(|r| (r.arm_id.as_str(), r)).collect();
        for id in expected_ids {
            if !row_by_id.contains_key(id.as_str()) {
                mismatches.push(format!("{id}: missing from census"));
            }
        }
        for (id, r) in &row_by_id {
            if let Some(t) = by_id.get(id) {
                overlapping += 1;
                let before = mismatches.len();
                cmp_opt(id, "delta_used", r.delta, t.delta_used, &mut mismatches);
                cmp_opt(
                    id,
                    "inv_delta",
                    r.one_over_delta,
                    t.inv_delta,
                    &mut mismatches,
                );
                cmp_opt(
                    id,
                    "delta_counting_upper",
                    r.delta_capacity,
                    t.delta_counting_upper,
                    &mut mismatches,
                );
                cmp_opt(
                    id,
                    "delta_measured",
                    r.delta_measured,
                    t.delta_measured,
                    &mut mismatches,
                );
                if mismatches.len() == before {
                    matched += 1;
                }
            }
        }
        let ok = mismatches.is_empty();
        Ok(json!({
            "check": "audit_table",
            "rows": table.rows.len(),
            "expected": expected_ids.len(),
            "overlapping": overlapping,
            "matched": matched,
            "ok": ok,
            "detail": if ok {
                "all overlapping ids match delta_used and inv_delta to 1e-12".to_string()
            } else {
                format!("{} mismatch(es): {}", mismatches.len(), mismatches.join("; "))
            },
        }))
    }
}

// ── command line ───────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Format {
    Json,
    Table,
}

#[derive(Clone)]
struct Opts {
    repo_root: PathBuf,
    out: Option<PathBuf>,
    arms: Vec<String>,
    sources: BTreeSet<model::SourceKind>,
    include_derived: bool,
    include_batch: bool,
    include_capacity_only: bool,
    uniform_landing: bool,
    check: bool,
    audit: Option<PathBuf>,
    format: Format,
    strict: bool,
    stamp: bool,
    check_overlap: bool,
}

impl Default for Opts {
    fn default() -> Self {
        Self {
            repo_root: PathBuf::from("."),
            out: None,
            arms: Vec::new(),
            sources: BTreeSet::new(),
            include_derived: false,
            include_batch: false,
            include_capacity_only: false,
            uniform_landing: false,
            check: false,
            audit: None,
            format: Format::Json,
            strict: false,
            stamp: false,
            check_overlap: false,
        }
    }
}

fn help() -> &'static str {
    "sggm_census 0.1.0 — SGGM delta-census over committed IC relation records

USAGE:
  sggm_census [OPTIONS]

OPTIONS:
  --repo-root <PATH>      Repository root (default: current directory)
  --out <PATH>            Output JSON (default: stdout; \"-\" means stdout)
  --arm <SUBSTR>          Repeatable; keep rows whose arm or arm_id contains it
  --source <LIST>         leaderboard,sessions,yields,boundary
                          (default: leaderboard,sessions)
  --include-derived       Include boundary rows reconstructed from ratios
  --include-batch         Include 32-target batch rows in the kill count
  --include-capacity-only Include rows with delta_capacity but no measured f
  --uniform-landing       Also emit the c = 1 (uniform-landing) capacity
  --check                 Run the independent checks and exit 0/3
  --audit <PATH>          Golden table for --check (default:
                          research/lit2026_w3_ggm_audit_20261011/reports/
                          run-20261011T2012Z/table.json)
  --format <json|table>   Output format (default: json; table to stdout)
  --strict                Turn schema tolerances into errors
  --stamp                 Add a unix timestamp (default output is deterministic)
  --check-overlap         Keep yields mirrors of raw session rows
  -h, --help              Print this help

DEFINITION.  delta is a FRACTION of subgroup labels, not an exponent:
  delta_capacity = min(1, h * sum_j C(B+j-1,j) / N)
  f              = relations / attempts
  delta_used     = max(delta_capacity, f)
  1/delta_used   is compared with sqrt(N).  If 1/delta_used > sqrt(N) the
  in-model bound collapses to the generic sqrt(N); a kill is not a statement
  that the arm is dead, nor that a constant-factor win is impossible.

EC SCOPE.  Every kill is a statement about the lab's mapping of ePrint
2026/384 to EC IC.  The paper's EC statement is unextracted in the copy the
lab read; this is not a theorem about ECDLP.
"
}

fn parse_args() -> AppResult<Opts> {
    let mut opts = Opts::default();
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        let (key, inline) = match arg.split_once('=') {
            Some((k, v)) => (k.to_string(), Some(v.to_string())),
            None => (arg.clone(), None),
        };
        let mut need = |name: &str| -> AppResult<String> {
            if let Some(v) = inline.clone() {
                return Ok(v);
            }
            args.next()
                .ok_or_else(|| AppError::input("E_ARGS", format!("{name} needs a value")))
        };
        match key.as_str() {
            "-h" | "--help" => {
                print!("{}", help());
                std::process::exit(0);
            }
            "--repo-root" => opts.repo_root = PathBuf::from(need("--repo-root")?),
            "--out" => opts.out = Some(PathBuf::from(need("--out")?)),
            "--arm" => opts.arms.push(need("--arm")?),
            "--source" => {
                for s in need("--source")?.split(',') {
                    let k = model::SourceKind::parse(s).ok_or_else(|| {
                        AppError::input("E_ARGS", format!("unknown source {s:?}"))
                    })?;
                    opts.sources.insert(k);
                }
            }
            "--include-derived" => opts.include_derived = true,
            "--include-batch" => opts.include_batch = true,
            "--include-capacity-only" => opts.include_capacity_only = true,
            "--uniform-landing" => opts.uniform_landing = true,
            "--check" => opts.check = true,
            "--audit" => opts.audit = Some(PathBuf::from(need("--audit")?)),
            "--format" => {
                let v = need("--format")?;
                opts.format = match v.as_str() {
                    "json" => Format::Json,
                    "table" => Format::Table,
                    _ => return Err(AppError::input("E_ARGS", format!("unknown format {v:?}"))),
                };
            }
            "--strict" => opts.strict = true,
            "--stamp" => opts.stamp = true,
            "--check-overlap" => opts.check_overlap = true,
            _ => {
                return Err(AppError::input(
                    "E_ARGS",
                    format!("unknown argument {arg:?}"),
                ))
            }
        }
    }
    if opts.sources.is_empty() {
        opts.sources.insert(model::SourceKind::Leaderboard);
        opts.sources.insert(model::SourceKind::Sessions);
    }
    if opts.include_derived {
        opts.sources.insert(model::SourceKind::Boundary);
    }
    Ok(opts)
}

// ── row construction ───────────────────────────────────────────────────

#[derive(Clone, Default)]
struct RowSpec {
    arm: String,
    arm_id: String,
    source: model::SourceKind,
    source_path: String,
    source_pointer: String,
    family: String,
    curve: String,
    n: u128,
    n_source: String,
    h: Option<f64>,
    m: Option<u32>,
    b: Option<f64>,
    attempts: Option<f64>,
    relations: Option<f64>,
    derived_fraction: Option<f64>,
    repetitions: Option<f64>,
    a: Option<f64>,
    a_defaulted: bool,
    target_mode: String,
    targets: u32,
    rho_reference: Option<String>,
    rho_reference_path: Option<String>,
    rho_s: Option<f64>,
    rho_s_unit: Option<String>,
    arm_s: Option<f64>,
    ratio_rho: Option<f64>,
    fraction_source: Option<String>,
    session_id: Option<String>,
    record_status: Option<String>,
    uniform_landing: bool,
    include_batch: bool,
    extra_flags: Vec<String>,
}

fn build_row(spec: RowSpec) -> AppResult<model::ArmRow> {
    let input = calc::Input {
        n: spec.n as f64,
        h: spec.h,
        b: spec.b,
        m: spec.m,
        attempts: spec.attempts,
        relations: spec.relations,
        derived_fraction: spec.derived_fraction,
        repetitions: spec.repetitions.unwrap_or(1.0),
        a: spec.a,
        a_defaulted: spec.a_defaulted,
    };
    let metrics = calc::compute(&input)?;
    let mut flags = metrics.flags.clone();
    flags.extend(spec.extra_flags.iter().cloned());
    if spec.targets > 1 {
        if spec.include_batch {
            flags.push("batch_included".to_string());
        } else {
            flags.push("batch_secondary".to_string());
        }
    }
    let verdict = if spec.targets > 1 && !spec.include_batch {
        model::Verdict::BatchSecondary
    } else {
        metrics.verdict
    };

    let mut delta_capacity_uniform = None;
    let mut bound_group_ops_uniform = None;
    if spec.uniform_landing {
        if let (Some(b), Some(m)) = (spec.b, spec.m) {
            let u = calc::delta_upper(b, m, spec.n as f64, 1.0).min(1.0);
            delta_capacity_uniform = Some(u);
            let d = match metrics.fraction {
                Some(f) => u.max(f),
                None => u,
            };
            if d > 0.0 {
                bound_group_ops_uniform = Some(metrics.sqrt_n.min(1.0 / d));
            }
        }
    }

    flags.sort();
    flags.dedup();
    Ok(model::ArmRow {
        arm: spec.arm,
        arm_id: spec.arm_id,
        source: spec.source.as_str().to_string(),
        source_path: spec.source_path,
        source_pointer: spec.source_pointer,
        family: spec.family,
        curve: spec.curve,
        n: spec.n,
        n_source: spec.n_source,
        cofactor: spec.h,
        m: spec.m,
        base_points: spec.b,
        attempts: spec.attempts,
        relations: spec.relations,
        repetitions: spec.repetitions,
        fraction: metrics.fraction,
        delta: metrics.delta_used,
        one_over_delta: metrics.one_over_delta,
        // A derived fraction is not a measured count: keep it in `fraction`
        // and `fraction_source`, and leave the measured field null, as the
        // golden audit table does for boundary rows.
        delta_measured: if spec.derived_fraction.is_some() {
            None
        } else {
            metrics.delta_measured
        },
        delta_capacity: metrics.delta_capacity,
        delta_capacity_capped: metrics.delta_capacity_capped,
        delta_exponent: metrics.delta_exponent,
        one_over_delta_exponent: metrics.one_over_delta_exponent,
        a: metrics.a,
        sqrt_n: metrics.sqrt_n,
        sqrt_n_over_a: metrics.sqrt_n_over_a,
        bound_group_ops: metrics.bound_group_ops,
        bound_group_ops_a: metrics.bound_group_ops_a,
        bound_group_ops_aut: metrics.bound_group_ops_aut,
        verdict,
        flags,
        target_mode: spec.target_mode,
        targets: spec.targets,
        rho_reference: spec.rho_reference,
        rho_reference_path: spec.rho_reference_path,
        rho_s: spec.rho_s,
        rho_s_unit: spec.rho_s_unit,
        arm_s: spec.arm_s,
        ratio_rho: spec.ratio_rho,
        delta_capacity_uniform,
        bound_group_ops_uniform,
        fraction_upper_95: metrics.fraction_upper_95,
        fraction_ci95_low: metrics.ci.map(|x| x.0),
        fraction_ci95_high: metrics.ci.map(|x| x.1),
        fraction_source: spec.fraction_source,
        session_id: spec.session_id,
        record_status: spec.record_status,
    })
}

fn n_from_log2(log2_r: f64) -> u128 {
    let x = 2f64.powf(log2_r);
    if x.is_finite() && x > 0.0 {
        x.round() as u128
    } else {
        0
    }
}

fn leaderboard_rows(
    lb: &read::Leaderboard,
    reg: &read::RegistryIndex,
    opts: &Opts,
) -> AppResult<(Vec<model::ArmRow>, Vec<model::Unmeasurable>)> {
    let mut rows = Vec::new();
    let mut unmeasurable = Vec::new();
    for entry in &lb.board {
        let Some(re) = reg.get(&entry.slug) else {
            if opts.strict {
                return Err(AppError::input(
                    "E_NO_REGISTRY",
                    format!("{}: no registry entry", entry.slug),
                ));
            }
            for rec in &entry.recipes {
                unmeasurable.push(model::Unmeasurable {
                    source: "leaderboard".to_string(),
                    arm: format!("{}/{}", entry.slug, rec.variant),
                    reason: "no_registry_order".to_string(),
                    path: "docs/ic/leaderboard.json".to_string(),
                });
            }
            continue;
        };
        let n = re.n;
        let h = re.h.or(entry.cofactor);
        if opts.strict && h.is_none() {
            return Err(AppError::input(
                "E_NO_COFACTOR",
                format!("{}: cofactor missing", entry.slug),
            ));
        }
        let mut extra_flags = Vec::new();
        if let Some(log2) = entry.log2_r {
            let exact = (n as f64).log2();
            if (log2 - exact).abs() > 0.05 {
                if opts.strict {
                    return Err(AppError::input(
                        "E_LOG2_MISMATCH",
                        format!("{}: log2_r {log2} vs {exact}", entry.slug),
                    ));
                }
                extra_flags.push("log2_r_mismatch".to_string());
            }
        }
        let family = if entry.regime.is_empty() {
            re.family.clone().unwrap_or_else(|| "unknown".to_string())
        } else {
            entry.regime.clone()
        };
        let mut a_defaulted = false;
        let a = if family.starts_with("koblitz") {
            match read::parse_f2m_bits(&entry.slug) {
                Some(nbits) => Some(2.0 * nbits as f64),
                None => {
                    a_defaulted = true;
                    Some(2.0)
                }
            }
        } else {
            Some(2.0)
        };
        for rec in &entry.recipes {
            let arm = format!("{}/{}", entry.slug, rec.variant);
            let pointer = format!(
                "board[slug={}].recipes[variant={}]",
                entry.slug, rec.variant
            );
            let attempts = rec.trials;
            let relations = rec.relations;
            let has_counts = matches!((attempts, relations), (Some(t), Some(_)) if t > 0.0);
            if !has_counts && !opts.include_capacity_only {
                unmeasurable.push(model::Unmeasurable {
                    source: "leaderboard".to_string(),
                    arm,
                    reason: if attempts.is_none() {
                        "no_attempts".to_string()
                    } else if relations.is_none() {
                        "no_relations".to_string()
                    } else {
                        "no_attempts".to_string()
                    },
                    path: "docs/ic/leaderboard.json".to_string(),
                });
                continue;
            }
            let ratio_rho = rec.ratio_rho.or_else(|| match (rec.s, entry.reference_s) {
                (Some(a), Some(r)) if r != 0.0 => Some(a / r),
                _ => None,
            });
            let mut rf = extra_flags.clone();
            if let Some(v) = rec.verified {
                if !v {
                    rf.push("unverified".to_string());
                }
            }
            rows.push(build_row(RowSpec {
                arm: arm.clone(),
                arm_id: arm,
                source: model::SourceKind::Leaderboard,
                source_path: "docs/ic/leaderboard.json".to_string(),
                source_pointer: pointer,
                family: family.clone(),
                curve: entry.slug.clone(),
                n,
                n_source: format!(
                    "docs/curves/registry.json curves[slug={}].representations[0].curve.subgroup_order",
                    entry.slug
                ),
                h,
                m: rec.m,
                b: rec.base_points,
                attempts,
                relations,
                derived_fraction: None,
                repetitions: Some(rec.repetitions),
                a,
                a_defaulted,
                target_mode: if entry.targets > 1 { "batch32" } else { "single" }.to_string(),
                targets: entry.targets,
                rho_reference: if entry.reference.is_empty() {
                    None
                } else {
                    Some(entry.reference.clone())
                },
                rho_reference_path: Some(format!(
                    "docs/ic/leaderboard.json board[slug={}].reference",
                    entry.slug
                )),
                rho_s: entry.reference_s,
                rho_s_unit: Some("s".to_string()),
                arm_s: rec.s,
                ratio_rho,
                fraction_source: Some(if has_counts {
                    "relations_over_trials_means".to_string()
                } else {
                    "capacity_only".to_string()
                }),
                session_id: None,
                record_status: None,
                uniform_landing: opts.uniform_landing,
                include_batch: opts.include_batch,
                extra_flags: rf,
            })?);
        }
    }
    Ok((rows, unmeasurable))
}

fn session_rows(
    scan: &read::SessionScan,
    reg: &read::RegistryIndex,
    opts: &Opts,
) -> AppResult<(Vec<model::ArmRow>, Vec<model::Unmeasurable>)> {
    let mut rows = Vec::new();
    let mut unmeasurable = Vec::new();
    for g in &scan.groups {
        let re = reg.get(&g.curve);
        let n = g.n.or_else(|| re.map(|r| r.n));
        let Some(n) = n else {
            unmeasurable.push(model::Unmeasurable {
                source: "sessions".to_string(),
                arm: g.arm.clone(),
                reason: "no_subgroup_order".to_string(),
                path: g.path.clone(),
            });
            continue;
        };
        let h = g.h.or_else(|| re.and_then(|r| r.h));
        let family = if g.family.is_empty() {
            re.and_then(|r| r.family.clone())
                .unwrap_or_else(|| "unknown".to_string())
        } else {
            g.family.clone()
        };
        let mut a_defaulted = false;
        let a = if family.starts_with("koblitz") || g.curve.contains("f2m") {
            match read::parse_f2m_bits(&g.curve) {
                Some(nbits) => Some(2.0 * nbits as f64),
                None => {
                    a_defaulted = true;
                    Some(2.0)
                }
            }
        } else {
            Some(2.0)
        };
        let rho = scan
            .rho
            .get(&(g.session_id.clone(), g.curve.clone()))
            .cloned();
        let (rho_s, rho_unit, arm_s) = match &rho {
            Some(r) => {
                if let Some(gae) = r.gae_mean {
                    (
                        Some(gae),
                        Some("GAE".to_string()),
                        if g.gae_n > 0 {
                            Some(g.gae_sum / g.gae_n as f64)
                        } else {
                            None
                        },
                    )
                } else {
                    (
                        r.s_mean,
                        Some("s".to_string()),
                        if g.s_n > 0 {
                            Some(g.s_sum / g.s_n as f64)
                        } else {
                            None
                        },
                    )
                }
            }
            None => (None, None, None),
        };
        let ratio_rho = match (arm_s, rho_s) {
            (Some(a), Some(r)) if r != 0.0 => Some(a / r),
            _ => None,
        };
        let status = if g.statuses.contains("verified") && g.statuses.contains("exhausted") {
            "mixed"
        } else if g.statuses.contains("exhausted") {
            "exhausted"
        } else {
            "verified"
        };
        let mut extra_flags = Vec::new();
        if status != "verified" {
            extra_flags.push("record_status_exhausted".to_string());
        }
        rows.push(build_row(RowSpec {
            arm: g.arm.clone(),
            arm_id: format!("{}/{}/{}", g.session_name, g.curve, g.arm),
            source: model::SourceKind::Sessions,
            source_path: g.path.clone(),
            source_pointer: format!("records.jsonl[arm={}&warmup=false&family=ic]", g.arm),
            family,
            curve: g.curve.clone(),
            n,
            n_source: format!("{}:workload.curve.r", g.path),
            h,
            m: g.m,
            b: g.b,
            attempts: Some(g.attempts),
            relations: Some(g.relations),
            derived_fraction: None,
            repetitions: None,
            a,
            a_defaulted,
            target_mode: "single".to_string(),
            targets: 1,
            rho_reference: rho
                .as_ref()
                .map(|r| format!("{} (same session, non-warmup)", r.arm)),
            rho_reference_path: rho.as_ref().map(|r| r.path.clone()),
            rho_s,
            rho_s_unit: rho_unit,
            arm_s,
            ratio_rho,
            fraction_source: Some("relations_over_targets".to_string()),
            session_id: Some(g.session_id.clone()),
            record_status: Some(status.to_string()),
            uniform_landing: opts.uniform_landing,
            include_batch: opts.include_batch,
            extra_flags,
        })?);
    }
    Ok((rows, unmeasurable))
}

fn yield_rows(
    scan: &read::BrowserScan,
    reg: &read::RegistryIndex,
    lb: &read::Leaderboard,
    opts: &Opts,
) -> AppResult<(Vec<model::ArmRow>, Vec<model::Unmeasurable>)> {
    let mut rows = Vec::new();
    let mut unmeasurable = Vec::new();
    let mut board: BTreeMap<&str, &read::BoardEntry> = BTreeMap::new();
    for e in &lb.board {
        board.insert(e.slug.as_str(), e);
    }
    for g in &scan.groups {
        let Some(re) = reg.get(&g.curve) else {
            unmeasurable.push(model::Unmeasurable {
                source: "yields".to_string(),
                arm: format!("{}/{}/{}", g.session_id, g.curve, g.arm),
                reason: "no_registry_order".to_string(),
                path: "docs/browser/data.json".to_string(),
            });
            continue;
        };
        let family = re.family.clone().unwrap_or_else(|| "unknown".to_string());
        let mut a_defaulted = false;
        let a = if family.starts_with("koblitz") || g.curve.contains("f2m") {
            match read::parse_f2m_bits(&g.curve) {
                Some(nbits) => Some(2.0 * nbits as f64),
                None => {
                    a_defaulted = true;
                    Some(2.0)
                }
            }
        } else {
            Some(2.0)
        };
        let e = board.get(g.curve.as_str());
        // The leaderboard's reference_s is in seconds.  Compare it only with
        // the arm's `s` mean, never with a GAE mean.
        let (arm_s, rho_s, unit, ratio_rho) = if g.s_n > 0 {
            let a = g.s_sum / g.s_n as f64;
            let r = e.and_then(|x| x.reference_s);
            let ratio = match r {
                Some(r) if r != 0.0 => Some(a / r),
                _ => None,
            };
            (Some(a), r, "s", ratio)
        } else if g.gae_n > 0 {
            (Some(g.gae_sum / g.gae_n as f64), None, "GAE", None)
        } else {
            (None, None, "s", None)
        };
        let rho_reference = if rho_s.is_some() {
            e.map(|x| x.reference.clone()).filter(|s| !s.is_empty())
        } else {
            None
        };
        let rho_reference_path = if rho_s.is_some() {
            e.map(|x| format!("docs/ic/leaderboard.json board[slug={}].reference", x.slug))
        } else {
            None
        };
        let targets = g.targets.len() as u32;
        rows.push(build_row(RowSpec {
            arm: g.arm.clone(),
            arm_id: format!("{}/{}/{}", g.session_id, g.curve, g.arm),
            source: model::SourceKind::Yields,
            source_path: "docs/browser/data.json".to_string(),
            source_pointer: format!(
                "yields[session_id={}&curve={}&arm={}&status=verified|exhausted]",
                g.session_id, g.curve, g.arm
            ),
            family,
            curve: g.curve.clone(),
            n: re.n,
            n_source: format!(
                "docs/curves/registry.json curves[slug={}].representations[0].curve.subgroup_order",
                g.curve
            ),
            h: re.h,
            m: g.m,
            b: g.b,
            attempts: Some(g.attempts),
            relations: Some(g.relations),
            derived_fraction: None,
            repetitions: None,
            a,
            a_defaulted,
            target_mode: if targets > 1 {
                "multi_target_aggregate".to_string()
            } else {
                "single".to_string()
            },
            targets: targets.max(1),
            rho_reference,
            rho_reference_path,
            rho_s,
            rho_s_unit: rho_s.map(|_| unit.to_string()),
            arm_s,
            ratio_rho,
            fraction_source: Some("relations_over_trials".to_string()),
            session_id: Some(g.session_id.clone()),
            record_status: if g.statuses.contains("exhausted") {
                Some("exhausted".to_string())
            } else {
                Some("verified".to_string())
            },
            uniform_landing: opts.uniform_landing,
            include_batch: true, // yields groups are not leaderboard batch rows
            extra_flags: vec!["mirror_of_artifact_store".to_string()],
        })?);
    }
    Ok((rows, unmeasurable))
}

fn boundary_rows(
    scan: &read::BoundaryScan,
    opts: &Opts,
) -> AppResult<(Vec<model::ArmRow>, Vec<model::Unmeasurable>)> {
    let mut rows = Vec::new();
    let mut unmeasurable = scan.skipped.clone();
    for g in &scan.rows {
        let n = n_from_log2(g.log2_r);
        if n <= 1 {
            unmeasurable.push(model::Unmeasurable {
                source: "boundary".to_string(),
                arm: format!("{}/{}", g.instance, g.variant),
                reason: "bad_log2_r".to_string(),
                path: g.pointer.clone(),
            });
            continue;
        }
        let h = g.h.unwrap_or(1.0);
        let b = g.b;
        let m = g.m;
        let p_exact = match (b, m) {
            (Some(b), Some(m)) => {
                let e = n as f64 * h;
                if e <= 0.0 {
                    None
                } else {
                    // p_exact is the m-term counting ceiling, not the sum
                    // over all j <= m; the latter is delta_capacity.
                    Some((calc::ln_multiset(b, m).exp() / e).min(1.0))
                }
            }
            _ => None,
        };
        let derived_fraction = match (g.yield_over_ceiling, p_exact) {
            (Some(y), Some(p)) if y.is_finite() && y >= 0.0 && p.is_finite() => {
                Some((y * p).min(1.0))
            }
            _ => None,
        };
        let Some(f) = derived_fraction else {
            unmeasurable.push(model::Unmeasurable {
                source: "boundary".to_string(),
                arm: format!("{}/{}", g.instance, g.variant),
                reason: "non_finite_p_exact".to_string(),
                path: g.pointer.clone(),
            });
            continue;
        };
        let family = "koblitz".to_string();
        let a = g
            .instance
            .find("2^")
            .and_then(|i| {
                g.instance[i + 2..]
                    .chars()
                    .take_while(|c| c.is_ascii_digit())
                    .collect::<String>()
                    .parse::<u32>()
                    .ok()
            })
            .map(|nbits| 2.0 * nbits as f64);
        let mut rf = vec![
            "derived_rounded".to_string(),
            "raw_counts_not_committed".to_string(),
            "N_rounded_from_log2_r".to_string(),
        ];
        if g.h.is_none() {
            rf.push("cofactor_defaulted".to_string());
        }
        if a.is_none() {
            rf.push("A_defaulted".to_string());
        }
        rows.push(build_row(RowSpec {
            arm: format!("{}/{}", g.instance, g.variant),
            arm_id: format!("{}/{}", g.instance, g.variant),
            source: model::SourceKind::Boundary,
            source_path: "docs/ic/boundary_targets.json".to_string(),
            source_pointer: g.pointer.clone(),
            family,
            curve: g.instance.clone(),
            n,
            n_source: "2^log2_r (recorded to 4 decimals)".to_string(),
            h: Some(h),
            m,
            b,
            attempts: None,
            relations: None,
            derived_fraction: Some(f),
            repetitions: None,
            a,
            a_defaulted: a.is_none(),
            target_mode: "single".to_string(),
            targets: 1,
            rho_reference: Some("charged ledger rho_S".to_string()),
            rho_reference_path: Some(g.pointer.clone()),
            rho_s: g.rho_s,
            rho_s_unit: Some("S_normalized".to_string()),
            arm_s: g.s,
            ratio_rho: match (g.s, g.rho_s) {
                (Some(a), Some(r)) if r != 0.0 => Some(a / r),
                _ => None,
            },
            fraction_source: Some("derived_from_yield_over_ceiling".to_string()),
            session_id: None,
            record_status: None,
            uniform_landing: opts.uniform_landing,
            include_batch: opts.include_batch,
            extra_flags: rf,
        })?);
    }
    Ok((rows, unmeasurable))
}

fn expected_leaderboard_ids(lb: &read::Leaderboard) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    for e in &lb.board {
        for r in &e.recipes {
            if matches!((r.trials, r.relations), (Some(t), Some(_)) if t > 0.0) {
                out.insert(format!("{}/{}", e.slug, r.variant));
            }
        }
    }
    out
}

fn repo_info(root: &Path) -> model::RepoInfo {
    let commit = Command::new("git")
        .arg("-C")
        .arg(root)
        .args(["rev-parse", "HEAD"])
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        .filter(|s| !s.is_empty());
    let dirty = Command::new("git")
        .arg("-C")
        .arg(root)
        .args(["status", "--porcelain"])
        .output()
        .ok()
        .map(|o| !o.stdout.is_empty());
    model::RepoInfo {
        root: root.to_string_lossy().to_string(),
        commit,
        dirty,
    }
}

fn ensure_out_allowed(root: &Path, out: &Path) -> AppResult<()> {
    if out.as_os_str() == "-" {
        return Ok(());
    }
    let cwd = std::env::current_dir()
        .map_err(|e| AppError::input("E_IO", format!("current_dir: {e}")))?;
    let out_abs = if out.is_absolute() {
        out.to_path_buf()
    } else {
        cwd.join(out)
    };
    let root_canon = fs::canonicalize(root).unwrap_or_else(|_| root.to_path_buf());
    let parent = out_abs.parent().unwrap_or_else(|| Path::new("."));
    let parent_canon = fs::canonicalize(parent).unwrap_or_else(|_| parent.to_path_buf());
    let out_norm = parent_canon.join(
        out_abs
            .file_name()
            .unwrap_or_else(|| std::ffi::OsStr::new("out")),
    );
    if out_norm.starts_with(&root_canon) {
        let land = root_canon.join("research/sggm_census_20261201");
        if !out_norm.starts_with(&land) {
            return Err(AppError::input(
                "E_OUTSIDE_LAND",
                format!(
                    "{} is inside the repository; write outside it or under research/sggm_census_20261201/",
                    out.display()
                ),
            ));
        }
        if let Ok(rel) = out_norm.strip_prefix(&root_canon) {
            let tracked = Command::new("git")
                .arg("-C")
                .arg(root)
                .args(["ls-files", "--error-unmatch"])
                .arg(rel)
                .status()
                .map(|s| s.success())
                .unwrap_or(false);
            if tracked {
                return Err(AppError::input(
                    "E_TRACKED_OUT",
                    format!("refusing to overwrite tracked file {}", out.display()),
                ));
            }
        }
    }
    Ok(())
}

// ── main ───────────────────────────────────────────────────────────────

fn run() -> AppResult<i32> {
    let opts = parse_args()?;
    let root = opts.repo_root.clone();

    let reg = read::RegistryIndex::load(&root.join("docs/curves/registry.json"))?;
    let lb = read::load_leaderboard(&root)?;
    let sessions = read::load_sessions(&root)?;
    let browser = if opts.check || opts.sources.contains(&model::SourceKind::Yields) {
        Some(read::load_browser(&root)?)
    } else {
        None
    };
    let boundary = if opts.sources.contains(&model::SourceKind::Boundary) {
        Some(read::load_boundary(&root)?)
    } else {
        None
    };

    let mut rows = Vec::new();
    let mut unmeasurable = Vec::new();

    if opts.sources.contains(&model::SourceKind::Leaderboard) {
        let (mut r, mut u) = leaderboard_rows(&lb, &reg, &opts)?;
        rows.append(&mut r);
        unmeasurable.append(&mut u);
    }
    if opts.sources.contains(&model::SourceKind::Sessions) {
        let (mut r, mut u) = session_rows(&sessions, &reg, &opts)?;
        rows.append(&mut r);
        unmeasurable.append(&mut u);
    }
    if opts.sources.contains(&model::SourceKind::Yields) {
        if let Some(b) = &browser {
            let (mut r, mut u) = yield_rows(b, &reg, &lb, &opts)?;
            rows.append(&mut r);
            unmeasurable.append(&mut u);
        }
    }
    if let Some(b) = &boundary {
        let (mut r, mut u) = boundary_rows(b, &opts)?;
        rows.append(&mut r);
        unmeasurable.append(&mut u);
    }

    // Deduplicate/annotate yields mirrors of raw session rows.  The mirror is
    // never summed into the raw row.
    if opts.sources.contains(&model::SourceKind::Yields)
        && opts.sources.contains(&model::SourceKind::Sessions)
    {
        let raw: BTreeMap<(String, String, String), (u64, u64)> = sessions
            .groups
            .iter()
            .map(|g| {
                (
                    (g.session_id.clone(), g.curve.clone(), g.arm.clone()),
                    (g.attempts.round() as u64, g.relations.round() as u64),
                )
            })
            .collect();
        let mut drop = BTreeSet::new();
        let mut disagree: BTreeSet<(String, String, String)> = BTreeSet::new();
        let mut mirror: BTreeSet<(String, String, String)> = BTreeSet::new();
        for r in &rows {
            if r.source != "yields" {
                continue;
            }
            let (Some(sid), Some(attempts), Some(relations)) =
                (&r.session_id, r.attempts, r.relations)
            else {
                continue;
            };
            let key = (sid.clone(), r.curve.clone(), r.arm.clone());
            if let Some(&(rt, rr)) = raw.get(&key) {
                let equal = rt == attempts.round() as u64 && rr == relations.round() as u64;
                if equal {
                    if opts.check_overlap {
                        mirror.insert(key);
                    } else {
                        drop.insert(r.arm_id.clone());
                    }
                } else {
                    disagree.insert(key);
                }
            }
        }
        rows.retain(|r| !drop.contains(&r.arm_id));
        for r in &mut rows {
            if r.source != "sessions" && r.source != "yields" {
                continue;
            }
            let Some(sid) = &r.session_id else {
                continue;
            };
            let key = (sid.clone(), r.curve.clone(), r.arm.clone());
            if disagree.contains(&key) {
                r.flags.push("source_disagreement".to_string());
            } else if mirror.contains(&key) && r.source == "yields" {
                r.flags.push("mirror_duplicate".to_string());
            }
            r.flags.sort();
            r.flags.dedup();
        }
    }

    if !opts.arms.is_empty() {
        rows.retain(|r| {
            opts.arms
                .iter()
                .any(|a| r.arm.contains(a) || r.arm_id.contains(a))
        });
        unmeasurable.retain(|u| opts.arms.iter().any(|a| u.arm.contains(a)));
    }

    rows.sort_by(|a, b| {
        (a.family.as_str(), a.curve.as_str(), a.arm_id.as_str()).cmp(&(
            b.family.as_str(),
            b.curve.as_str(),
            b.arm_id.as_str(),
        ))
    });
    unmeasurable.sort_by(|a, b| {
        (a.source.as_str(), a.arm.as_str()).cmp(&(b.source.as_str(), b.arm.as_str()))
    });
    unmeasurable.dedup_by(|a, b| a.source == b.source && a.arm == b.arm && a.reason == b.reason);

    let mut check_values = Vec::new();
    let mut check_ok = true;
    if opts.check {
        let check_opts = Opts {
            sources: [model::SourceKind::Leaderboard, model::SourceKind::Sessions]
                .into_iter()
                .collect(),
            include_batch: true,
            ..opts.clone()
        };
        let (mut ref_rows, _) = leaderboard_rows(&lb, &reg, &check_opts)?;
        let (mut sr, _) = session_rows(&sessions, &reg, &check_opts)?;
        ref_rows.append(&mut sr);
        if let Some(b) = &boundary {
            let (mut br, _) = boundary_rows(b, &check_opts)?;
            ref_rows.append(&mut br);
        }
        let expected = expected_leaderboard_ids(&lb);
        let b = browser
            .as_ref()
            .ok_or_else(|| AppError::input("E_NO_YIELDS", "browser data unavailable"))?;
        check_values.extend(check::session_vs_yields(&sessions, b));
        check_values.push(check::manual(&ref_rows));
        let audit_path = opts.audit.clone().unwrap_or_else(|| {
            root.join(
                "research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json",
            )
        });
        check_values.push(check::audit(&ref_rows, &expected, &audit_path)?);
        check_ok = check_values
            .iter()
            .all(|v| v.get("ok").and_then(Value::as_bool).unwrap_or(false));
    }

    if rows.is_empty() {
        return Ok(4);
    }

    let mut summary = model::Summary::from_rows(&rows);
    summary.skipped_schema = sessions.skipped_schema;
    let census = model::Census {
        schema: model::SCHEMA,
        tool: model::TOOL,
        repo: repo_info(&root),
        definitions: model::Definitions::default(),
        rows,
        summary,
        unmeasurable,
        checks: check_values,
        stamp: if opts.stamp {
            Some(format!(
                "unix:{}",
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map(|d| d.as_secs())
                    .unwrap_or(0)
            ))
        } else {
            None
        },
    };

    if let Some(out) = &opts.out {
        ensure_out_allowed(&root, out)?;
    }
    emit::write(&census, opts.out.as_deref(), &opts.format)?;

    if opts.check && !check_ok {
        return Ok(3);
    }
    Ok(0)
}

fn main() {
    match run() {
        Ok(code) => std::process::exit(code),
        Err(e) => {
            eprintln!("sggm_census: [{}] {}", e.code, e.msg);
            std::process::exit(e.exit);
        }
    }
}

// ── tests ──────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * a.abs().max(b.abs()).max(1.0)
    }

    #[test]
    fn delta_upper_fp10() {
        let d = calc::delta_upper(10.0, 2, 823.0, 1.0);
        assert!((d - 0.07897934386391253).abs() <= 1e-15, "d = {d}");
        assert!(close(1.0 / d, 12.66153846153846, 1e-15));
    }

    #[test]
    fn delta_exponent_fp10() {
        let e = calc::delta_exponent(0.06159420289858696, 823.0).unwrap();
        assert!((e - 0.415195249).abs() <= 1e-9, "e = {e}");
    }

    #[test]
    fn zero_hits_guard() {
        let m = calc::compute(&calc::Input {
            n: 65587.0,
            h: Some(2.0),
            b: Some(11.0),
            m: Some(2),
            attempts: Some(200.0),
            relations: Some(0.0),
            derived_fraction: None,
            repetitions: 1.0,
            a: Some(34.0),
            a_defaulted: false,
        })
        .unwrap();
        assert_eq!(m.delta_exponent, None);
        assert_eq!(m.one_over_delta_exponent, None);
        assert!(m.flags.iter().any(|f| f == "zero_hits"));
        assert!(m.fraction_upper_95.unwrap() > 0.014 && m.fraction_upper_95.unwrap() < 0.015);
        assert_eq!(m.verdict, model::Verdict::Kill);
        assert!(close(m.one_over_delta.unwrap(), 425.89, 1e-3));

        let no_cap = calc::compute(&calc::Input {
            n: 65587.0,
            h: Some(2.0),
            b: None,
            m: None,
            attempts: Some(200.0),
            relations: Some(0.0),
            derived_fraction: None,
            repetitions: 1.0,
            a: Some(34.0),
            a_defaulted: false,
        })
        .unwrap();
        assert_eq!(no_cap.verdict, model::Verdict::CensoredZero);
        assert_eq!(no_cap.one_over_delta, None);
        assert!(no_cap.flags.iter().any(|f| f == "zero_hits"));
    }

    #[test]
    fn fraction_at_ceiling_guard() {
        let m = calc::compute(&calc::Input {
            n: 1000.0,
            h: Some(1.0),
            b: Some(10.0),
            m: Some(2),
            attempts: Some(10.0),
            relations: Some(10.0),
            derived_fraction: None,
            repetitions: 1.0,
            a: Some(2.0),
            a_defaulted: false,
        })
        .unwrap();
        assert_eq!(m.delta_exponent, Some(0.0));
        assert_eq!(m.one_over_delta_exponent, None);
        assert!(m.flags.iter().any(|f| f == "fraction_at_ceiling"));
        assert_eq!(m.verdict, model::Verdict::Vacuous);
        assert_eq!(m.delta_used, Some(1.0));
    }

    #[test]
    fn relations_above_attempts_errors() {
        let e = calc::compute(&calc::Input {
            n: 1000.0,
            h: Some(1.0),
            b: Some(10.0),
            m: Some(2),
            attempts: Some(10.0),
            relations: Some(11.0),
            derived_fraction: None,
            repetitions: 1.0,
            a: Some(2.0),
            a_defaulted: false,
        })
        .unwrap_err();
        assert_eq!(e.code, "E_REL_GT_TRIALS");
    }

    #[test]
    fn capacity_cap() {
        let d = calc::delta_upper(274.0, 3, 2097533.0, 8.0);
        assert_eq!(d, 1.0);
        let m = calc::compute(&calc::Input {
            n: 2097533.0,
            h: Some(8.0),
            b: Some(274.0),
            m: Some(3),
            attempts: Some(1000.0),
            relations: Some(1.0),
            derived_fraction: None,
            repetitions: 1.0,
            a: Some(2.0),
            a_defaulted: false,
        })
        .unwrap();
        assert!(m.delta_capacity_capped);
        assert!(m.flags.iter().any(|f| f == "capacity_capped"));
        assert_eq!(m.verdict, model::Verdict::Vacuous);
    }

    #[test]
    fn parsed_leaderboard_row_fp10() {
        let rec: read::Recipe = serde_json::from_str(
            r#"{
              "variant": "mitm_m2_negfold_walk_balanced",
              "m": 2,
              "base_points": 10.0,
              "trials": 92.0,
              "relations": 5.66666666667,
              "repetitions": 3,
              "s": 22.8490996547,
              "ratio_rho": 6.33838293956
            }"#,
        )
        .unwrap();
        let m = calc::compute(&calc::Input {
            n: 823.0,
            h: Some(1.0),
            b: rec.base_points,
            m: rec.m,
            attempts: rec.trials,
            relations: rec.relations,
            derived_fraction: None,
            repetitions: rec.repetitions,
            a: Some(2.0),
            a_defaulted: false,
        })
        .unwrap();
        assert!(close(m.fraction.unwrap(), 0.06159420289858696, 1e-15));
        assert!(close(m.delta_capacity.unwrap(), 0.07897934386391253, 1e-15));
        assert!(close(m.one_over_delta.unwrap(), 12.66153846153846, 1e-15));
        assert_eq!(m.verdict, model::Verdict::Permissive);
        assert!(close(m.one_over_delta_exponent.unwrap(), 2.408505, 1e-6));
    }
}
