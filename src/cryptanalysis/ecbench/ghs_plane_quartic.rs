//! Native ECBench adapter for the restricted GHS-weak `E_0/F_{q^3}`
//! plane-quartic family.
//!
//! This is deliberately distinct from [`super::ghs_cover`], whose Joux--Vitse
//! workloads live over `F_{p^6}`. The implementation reuses the research
//! source that the frozen matched protocol names, while the public solver
//! boundary accepts target coordinates rather than a planted scalar.

#[allow(clippy::all)]
#[path = "../../../research/quartic_n4_20261019/common.rs"]
mod common;
#[allow(clippy::all)]
#[path = "../../../research/quartic_n4_20261019/ghs.rs"]
mod ghs;
mod pic {
    pub use crate::cryptanalysis::plane_quartic_pic::{mons_of_degree, smoothness_certificate};
}
#[allow(dead_code, clippy::all)]
#[path = "../../../research/quartic_ghs_strong_rho_20261114/strong_rho.rs"]
mod strong_rho;

use std::collections::BTreeMap;
use std::sync::{Mutex, MutexGuard};
use std::time::Instant;

use serde_json::{json, Value};

use super::canonical::sha256_hex;
use super::exact_scalar::ExactScalar;
use super::methods::{PhaseRecord, ResolvedMethod, SolveReport};
use crate::cryptanalysis::ic_boundary::FieldOps;
use crate::cryptanalysis::ic_measurement::{self as measurement, Phase};

use common::{is_prime, Rng, K};
use ghs::{Inst, EP};
use strong_rho::{strong_rho_target, FieldCounts, NativeCounts, StrongOpts};

pub const SEARCH_LIMIT: u64 = 200_000;
pub const TARGET_LAW: &str = "ghs_ic_repeat_v1";
pub const METHOD_ID: &str = "rho.ghs_plane_strong_v1";

// The shared research field implementation retains historical counters in
// `static mut` variables. Serialize every adapter call into that arithmetic;
// the counted strong-rho core has its own per-run counters and needs no lock.
static RESEARCH_ARITHMETIC: Mutex<()> = Mutex::new(());

fn research_arithmetic() -> MutexGuard<'static, ()> {
    RESEARCH_ARITHMETIC
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

/// One restricted GHS-weak source curve and its plane-quartic receipt.
#[derive(Clone)]
pub struct GhsPlaneQuarticInstance {
    inner: Inst,
}

fn check_q(q: u64) -> Result<(), String> {
    if q >= (1u64 << 31) || q % 12 != 7 || !is_prime(q) {
        return Err(format!(
            "a restricted plane-quartic GHS workload needs a prime q < 2^31 with q = 7 mod 12, not {q}"
        ));
    }
    Ok(())
}

fn parse_hex(s: &str) -> Result<u128, String> {
    let digits = s
        .strip_prefix("0x")
        .ok_or_else(|| format!("coordinate `{s}` needs a 0x prefix"))?;
    if digits.is_empty()
        || !digits
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        return Err(format!("coordinate `{s}` is not lowercase hexadecimal"));
    }
    let value = u128::from_str_radix(digits, 16)
        .map_err(|_| format!("bad hexadecimal coordinate `{s}`"))?;
    if format!("0x{value:x}") != s {
        return Err(format!("coordinate `{s}` is not canonical"));
    }
    Ok(value)
}

fn pack(q: u64, value: &K) -> u128 {
    value
        .iter()
        .rev()
        .fold(0u128, |acc, &digit| acc * u128::from(q) + u128::from(digit))
}

fn unpack(q: u64, mut value: u128) -> K {
    let mut out = [0u64; 3];
    for digit in &mut out {
        *digit = (value % u128::from(q)) as u64;
        value /= u128::from(q);
    }
    out
}

impl GhsPlaneQuarticInstance {
    /// The historical deterministic search with its frozen 200,000-attempt
    /// cap. Search happens while the plan is built, never in the solve.
    pub fn search(q: u64, seed: u64) -> Result<Self, String> {
        check_q(q)?;
        let _guard = research_arithmetic();
        Inst::search(q, seed, SEARCH_LIMIT)
            .map(|inner| Self { inner })
            .ok_or_else(|| {
                format!(
                    "no restricted GHS instance for q={q}, seed={seed} in {SEARCH_LIMIT} attempts"
                )
            })
    }

    /// Rebuild the exact searched result without searching. The research
    /// constructor re-derives the curve and quartic from `u`. The full order
    /// and search-attempt count are trusted receipts; the `4*ell` relation,
    /// prime subgroup, generator, coefficients, and smoothness are checked.
    pub fn explicit(
        q: u64,
        u: [K; 2],
        order: &str,
        ell: u64,
        generator: &[String; 2],
        f: [u32; 15],
        tries: u64,
    ) -> Result<Self, String> {
        check_q(q)?;
        let order: u128 = order
            .parse()
            .map_err(|_| format!("bad full curve order `{order}`"))?;
        let top = u128::from(q).pow(3);
        let x = parse_hex(&generator[0])?;
        let y = parse_hex(&generator[1])?;
        if x >= top || y >= top {
            return Err("a coordinate is not three canonical base-q digits".into());
        }
        let g = EP::A(unpack(q, x), unpack(q, y));
        let _guard = research_arithmetic();
        Inst::explicit(q, u, order, ell, g, f, tries)
            .map(|inner| Self { inner })
            .ok_or_else(|| "explicit restricted-GHS data failed reconstruction checks".into())
    }

    pub fn explicit_parts(&self) -> ([K; 2], String, u64, [String; 2], [u32; 15], u64) {
        (
            self.inner.u,
            self.inner.order.to_string(),
            self.inner.ell,
            self.encode(self.inner.g),
            self.inner.f,
            self.inner.tries,
        )
    }

    pub fn q(&self) -> u64 {
        self.inner.q
    }

    pub fn ell(&self) -> u64 {
        self.inner.ell
    }

    pub fn group_order(&self) -> u128 {
        self.inner.order
    }

    pub fn generator_hex(&self) -> [String; 2] {
        self.encode(self.inner.g)
    }

    pub fn encode(&self, point: EP) -> [String; 2] {
        let EP::A(x, y) = point else {
            panic!("the identity has no two-coordinate ECBench encoding")
        };
        [
            format!("0x{:x}", pack(self.inner.q, &x)),
            format!("0x{:x}", pack(self.inner.q, &y)),
        ]
    }

    pub fn decode(&self, encoded: &[String; 2]) -> Result<EP, String> {
        let top = u128::from(self.inner.q).pow(3);
        let x = parse_hex(&encoded[0])?;
        let y = parse_hex(&encoded[1])?;
        if x >= top || y >= top {
            return Err("a coordinate is not three canonical base-q digits".into());
        }
        let point = EP::A(unpack(self.inner.q, x), unpack(self.inner.q, y));
        let _guard = research_arithmetic();
        if !self.inner.ec.on(&point) {
            return Err("the point is not on the restricted GHS curve".into());
        }
        if self.inner.ec.mul(&point, u128::from(self.inner.ell)) != EP::Inf {
            return Err("the point is not in the recorded prime-order subgroup".into());
        }
        Ok(point)
    }

    pub fn mul_generator_hex(&self, scalar: u64) -> Option<[String; 2]> {
        let _guard = research_arithmetic();
        self.mul_generator_hex_unlocked(scalar)
    }

    fn mul_generator_hex_unlocked(&self, scalar: u64) -> Option<[String; 2]> {
        let point = self
            .inner
            .ec
            .mul(&self.inner.g, u128::from(scalar % self.inner.ell));
        (point != EP::Inf).then(|| self.encode(point))
    }

    /// Reproduce the historical N4-v2 preamble and first public synthetic
    /// target. The scalar is intentionally not returned across the workload
    /// boundary and every target index repeats the same point.
    pub fn ic_repeat_target(&self, seed: u64) -> [String; 2] {
        let _guard = research_arithmetic();
        let mut rng = Rng::new(seed ^ 0x1234);
        let p = self.inner.ec.rand_point(&mut rng);
        let p2 = self.inner.ec.rand_point(&mut rng);
        let mut acc = p;
        for _ in 0..100 {
            acc = self.inner.ec.add(&acc, &p2);
        }
        std::hint::black_box(acc);
        let scalar = rng.below(self.inner.ell - 1) + 1;
        self.mul_generator_hex_unlocked(scalar)
            .expect("the historical scalar is nonzero modulo the prime order")
    }

    /// Custom identity for a curve that has no ICV1 representation.
    pub fn names(&self) -> (String, String) {
        let u = self
            .inner
            .u
            .iter()
            .flatten()
            .map(u64::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let identity = format!(
            "GHSQ1:fq{}x3:u={}:order={}",
            self.inner.q, u, self.inner.order
        );
        let short = &sha256_hex(identity.as_bytes())[..8];
        (identity, format!("ghs-e0-fq{}x3-{short}", self.inner.q))
    }
}

fn field_native(counts: FieldCounts) -> BTreeMap<String, u64> {
    BTreeMap::from([
        ("fq_mul".into(), counts.fq_mul),
        ("fq_inv".into(), counts.fq_inv),
        ("fq_add".into(), counts.fq_add),
        ("fq_small_div".into(), counts.fq_small_div),
        ("f3_mul".into(), counts.f3_mul),
        ("f3_sq".into(), counts.f3_sq),
        ("f3_inv".into(), counts.f3_inv),
        ("batch_inv".into(), counts.batch_inv),
        ("group_add".into(), counts.group_add),
    ])
}

fn append_native(map: &mut BTreeMap<String, u64>, counts: NativeCounts) {
    map.extend([
        ("rng_draws".into(), counts.rng_draws),
        ("hashes".into(), counts.hashes),
        ("canonicalisations".into(), counts.canonicalisations),
        ("lookahead_tests".into(), counts.lookahead_tests),
        ("dp_tests".into(), counts.dp_tests),
        ("table_ops".into(), counts.table_ops),
        ("cycle_compares".into(), counts.cycle_compares),
        ("scalar_adds".into(), counts.scalar_adds),
        ("scalar_muls".into(), counts.scalar_muls),
        ("scalar_invs".into(), counts.scalar_invs),
    ]);
}

fn phase(name: &str, field: FieldCounts, native_counts: NativeCounts) -> PhaseRecord {
    let mut native = field_native(field);
    append_native(&mut native, native_counts);
    PhaseRecord {
        name: name.into(),
        adds: field.group_add,
        doubles: 0,
        scalar_mults: 0,
        gae: field.group_add as f64,
        wall_ns: None,
        native,
        work_native: BTreeMap::new(),
    }
}

fn field_json(counts: FieldCounts) -> Value {
    json!({
        "fq_mul": counts.fq_mul,
        "fq_inv": counts.fq_inv,
        "fq_add": counts.fq_add,
        "fq_small_div": counts.fq_small_div,
        "f3_mul": counts.f3_mul,
        "f3_sq": counts.f3_sq,
        "f3_inv": counts.f3_inv,
        "batch_inv": counts.batch_inv,
        "group_add": counts.group_add,
    })
}

fn sum_field(parts: &[FieldCounts]) -> FieldCounts {
    let mut total = FieldCounts::default();
    for part in parts {
        total.fq_mul += part.fq_mul;
        total.fq_inv += part.fq_inv;
        total.fq_add += part.fq_add;
        total.fq_small_div += part.fq_small_div;
        total.f3_mul += part.f3_mul;
        total.f3_sq += part.f3_sq;
        total.f3_inv += part.f3_inv;
        total.batch_inv += part.batch_inv;
        total.group_add += part.group_add;
    }
    total
}

fn sum_native(parts: &[NativeCounts]) -> NativeCounts {
    let mut total = NativeCounts::default();
    for part in parts {
        total.rng_draws += part.rng_draws;
        total.hashes += part.hashes;
        total.canonicalisations += part.canonicalisations;
        total.lookahead_tests += part.lookahead_tests;
        total.dp_tests += part.dp_tests;
        total.table_ops += part.table_ops;
        total.cycle_compares += part.cycle_compares;
        total.scalar_adds += part.scalar_adds;
        total.scalar_muls += part.scalar_muls;
        total.scalar_invs += part.scalar_invs;
    }
    total
}

fn parse_usize(method: &ResolvedMethod, name: &str) -> Result<usize, String> {
    method.params[name]
        .parse()
        .map_err(|_| format!("bad `{name}` = `{}`", method.params[name]))
}

fn parse_bool(method: &ResolvedMethod, name: &str) -> Result<bool, String> {
    match method.params[name].as_str() {
        "true" | "1" => Ok(true),
        "false" | "0" => Ok(false),
        value => Err(format!("bad `{name}` = `{value}`; expected true or false")),
    }
}

pub fn applicable(method: &ResolvedMethod) -> Result<(), String> {
    let batch = parse_usize(method, "batch_width")?;
    let partitions = parse_usize(method, "partitions")?;
    if !(1..=64).contains(&batch) {
        return Err(format!("batch_width must be in 1..=64, not {batch}"));
    }
    if !(1..=1024).contains(&partitions) {
        return Err(format!("partitions must be in 1..=1024, not {partitions}"));
    }
    match method.params["dp_bits"].as_str() {
        "auto" => {}
        value => {
            let bits: u32 = value
                .parse()
                .map_err(|_| format!("bad `dp_bits` = `{value}`"))?;
            if bits == 0 || bits >= 63 {
                return Err(format!("dp_bits must be in 1..63, not {bits}"));
            }
        }
    }
    match method.params["max_steps"].as_str() {
        "auto" => {}
        value => {
            let steps: u64 = value
                .parse()
                .map_err(|_| format!("bad `max_steps` = `{value}`"))?;
            if steps == 0 {
                return Err("max_steps must be positive".into());
            }
        }
    }
    match method.params["field_kernel"].as_str() {
        "mul5" | "mul6" => {}
        value => return Err(format!("field_kernel must be mul5 or mul6, not `{value}`")),
    }
    parse_bool(method, "reuse_setup_table")?;
    Ok(())
}

/// Run the counted strong rho on a coordinate-only target.
pub fn solve(
    method: &ResolvedMethod,
    instance: &GhsPlaneQuarticInstance,
    target: &[String; 2],
    seed: u64,
) -> Result<SolveReport, String> {
    applicable(method)?;
    let target = instance.decode(target)?;
    debug_assert_ne!(target, EP::Inf);
    let mut options =
        StrongOpts::for_instance(&instance.inner, parse_usize(method, "batch_width")?);
    options.r = parse_usize(method, "partitions")?;
    if method.params["dp_bits"] != "auto" {
        options.dp_bits = method.params["dp_bits"]
            .parse()
            .map_err(|_| "bad dp_bits".to_string())?;
    }
    if method.params["max_steps"] != "auto" {
        options.max_steps = method.params["max_steps"]
            .parse()
            .map_err(|_| "bad max_steps".to_string())?;
    }
    options.use_mul5 = method.params["field_kernel"] == "mul5";
    options.reuse_setup_table_for_walkers = parse_bool(method, "reuse_setup_table")?;
    options.batch_setup = true;

    measurement::begin_online(Phase::RhoSolve);
    let started = Instant::now();
    let output = strong_rho_target(&instance.inner, target, seed, options);
    let solve_wall_ns = started.elapsed().as_nanos() as u64;
    measurement::end_online();

    let total_field = sum_field(&[output.setup_field, output.walk_field, output.verify_field]);
    let total_native = sum_native(&[output.setup_native, output.walk_native]);
    let phases = vec![
        phase("setup", output.setup_field, output.setup_native),
        phase(
            "walk_collision_recovery",
            output.walk_field,
            output.walk_native,
        ),
        phase(
            "internal_verification",
            output.verify_field,
            NativeCounts::default(),
        ),
    ];
    let total_gae = phases.iter().map(|record| record.gae).sum();

    let mut counters: BTreeMap<String, u64> = BTreeMap::from([
        ("steps".into(), output.steps),
        ("distinguished_points_stored".into(), output.dps),
        ("restarts".into(), output.restarts),
        ("lookahead_additions".into(), output.lookahead),
        ("cycles".into(), output.cycles),
        ("cycle_escape_additions".into(), output.cycle_adds),
        ("batch_width".into(), options.batch as u64),
        ("partitions".into(), options.r as u64),
        ("dp_bits".into(), u64::from(options.dp_bits)),
        ("fq_multiplications".into(), total_field.fq_mul),
        ("fq_inversions".into(), total_field.fq_inv),
        ("f3_multiplications".into(), total_field.f3_mul),
        ("f3_squarings".into(), total_field.f3_sq),
        ("f3_inversions".into(), total_field.f3_inv),
        ("batch_inversions".into(), total_field.batch_inv),
        ("base_field_additions_uncharged".into(), total_field.fq_add),
        (
            "base_field_small_divisions_uncharged".into(),
            total_field.fq_small_div,
        ),
        (
            "setup_reciprocal_divisions_uncharged".into(),
            output.setup_reciprocal_div,
        ),
        ("rng_draws_uncharged".into(), total_native.rng_draws),
        ("hashes_uncharged".into(), total_native.hashes),
        (
            "canonicalisations_uncharged".into(),
            total_native.canonicalisations,
        ),
        (
            "lookahead_tests_uncharged".into(),
            total_native.lookahead_tests,
        ),
        (
            "distinguished_point_tests_uncharged".into(),
            total_native.dp_tests,
        ),
        ("table_operations_uncharged".into(), total_native.table_ops),
        (
            "cycle_compares_uncharged".into(),
            total_native.cycle_compares,
        ),
        (
            "scalar_additions_uncharged".into(),
            total_native.scalar_adds,
        ),
        (
            "scalar_multiplications_uncharged".into(),
            total_native.scalar_muls,
        ),
        (
            "scalar_inversions_uncharged".into(),
            total_native.scalar_invs,
        ),
    ]);
    counters.retain(|_, value| *value > 0);
    let unpriced = counters
        .keys()
        .filter(|name| name.ends_with("_uncharged"))
        .cloned()
        .collect();

    Ok(SolveReport {
        recovered: output.found.map(ExactScalar::from),
        exhausted: output.found.is_none(),
        phases,
        total_gae,
        automorphisms_used: 2,
        counters,
        unpriced,
        deterministic: true,
        nondeterminism: Vec::new(),
        solve_wall_ns,
        factor_base: None,
        detail: json!({
            "adapter": "restricted_ghs_plane_quartic_v1",
            "source_curve": "E_0/F_{q^3}",
            "target_boundary": "coordinates_only",
            "known_answer_available_to_solver": false,
            "pre_solve_target_validation": {
                "canonical_decode": true,
                "curve_check": true,
                "subgroup_check": true,
                "included_in_solve_wall_ns": false,
                "included_in_phase_counters": false,
            },
            "internal_candidate_check": output.ok,
            "field_kernel": method.params["field_kernel"],
            "setup_table_reused_for_walkers": options.reuse_setup_table_for_walkers,
            "phase_field_counts": {
                "setup": field_json(output.setup_field),
                "walk_collision_recovery": field_json(output.walk_field),
                "internal_verification": field_json(output.verify_field),
            },
            "accounting": {
                "logical_group_additions_charged_as_gae": true,
                "doublings_collapsed_into_group_additions": true,
                "raw_base_field_counts_complete": true,
                "matched_m_eq_pricing_applied": false,
                "calibrated_r_inv_available": false,
                "calibrated_r_lmul_available": false,
                "phase_wall_complete": false,
                "leaderboard_eligible": false,
            },
        }),
        online: None,
        online_error: None,
        solver: None,
        field_ops: Some(FieldOps {
            muls: total_field.fq_mul,
            sqrs: 0,
            invs: total_field.fq_inv,
        }),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn method() -> ResolvedMethod {
        super::super::methods::resolve(&super::super::methods::MethodSpec {
            id: METHOD_ID.into(),
            params: BTreeMap::new(),
        })
        .unwrap()
    }

    #[test]
    fn searched_instance_round_trips_through_checked_explicit_data() {
        let searched = GhsPlaneQuarticInstance::search(223, 1).unwrap();
        let (u, order, ell, generator, f, tries) = searched.explicit_parts();
        let explicit =
            GhsPlaneQuarticInstance::explicit(223, u, &order, ell, &generator, f, tries).unwrap();
        assert_eq!(searched.names(), explicit.names());
        assert_eq!(searched.generator_hex(), explicit.generator_hex());
        assert_eq!(searched.ic_repeat_target(1), explicit.ic_repeat_target(1));
    }

    #[test]
    fn point_input_recovers_and_corruption_fails_the_independent_equation() {
        let instance = GhsPlaneQuarticInstance::search(223, 1).unwrap();
        let target = instance.ic_repeat_target(1);
        let report = solve(&method(), &instance, &target, 3).unwrap();
        let replay = solve(&method(), &instance, &target, 3).unwrap();
        let recovered = report.recovered.unwrap().checked_u64().unwrap();
        assert_eq!(
            instance.mul_generator_hex(recovered).as_ref(),
            Some(&target)
        );
        let corrupt = (recovered + 1) % instance.ell();
        assert_ne!(instance.mul_generator_hex(corrupt).as_ref(), Some(&target));
        let outside_field = [
            format!("0x{:x}", u128::from(223u64).pow(3)),
            target[1].clone(),
        ];
        assert!(solve(&method(), &instance, &outside_field, 3).is_err());
        let noncanonical = ["0x00".into(), target[1].clone()];
        assert!(solve(&method(), &instance, &noncanonical, 3).is_err());
        assert_eq!(
            report.total_gae,
            report.phases.iter().map(|p| p.gae).sum::<f64>()
        );
        assert!(!report.unpriced.is_empty());
        assert_eq!(report.detail["known_answer_available_to_solver"], false);
        assert_eq!(report.detail["accounting"]["leaderboard_eligible"], false);
        assert_eq!(report.recovered, replay.recovered);
        assert_eq!(report.phases, replay.phases);
        assert_eq!(report.total_gae, replay.total_gae);
        assert_eq!(report.counters, replay.counters);
        assert_eq!(report.unpriced, replay.unpriced);
        assert_eq!(report.field_ops, replay.field_ops);
        assert_eq!(
            report.detail["phase_field_counts"],
            replay.detail["phase_field_counts"]
        );
        let phase_field = &report.detail["phase_field_counts"];
        let sum = |name: &str| {
            ["setup", "walk_collision_recovery", "internal_verification"]
                .iter()
                .map(|phase| phase_field[*phase][name].as_u64().unwrap())
                .sum::<u64>()
        };
        let field_ops = report.field_ops.unwrap();
        assert_eq!(sum("fq_mul"), field_ops.muls);
        assert_eq!(sum("fq_inv"), field_ops.invs);
        assert_eq!(sum("group_add") as f64, report.total_gae);
    }
}
