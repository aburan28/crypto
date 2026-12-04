//! Fully charged reusable-Kummer complete Prime31 control.
//!
//! This module is intentionally generic-equivalent.  It tests whether the
//! held-out Kummer stage constant survives rank collection and target recovery;
//! it does not claim a non-generic discrete-log algorithm.

use crate::algebra::AffinePoint;
use crate::circuit::SelectorWitness;
use crate::kummer_tensor::{
    ReusableKummerIndex, ReusableQueryReport, ReusableTensorSetupReport, RootTopology,
};
use crate::panel::{prime31_weighted_relation, PanelTarget, PANEL_SEED};
use crate::{prime31_curve, PRIME31_GENERATOR, PRIME31_N, W8_ODD_WEIGHTS};
use serde::Serialize;
use std::collections::HashMap;
use std::mem::size_of;
use std::time::Instant;

pub const COMPLETE_CANDIDATE_SCHEMA: &str = "prime31.kummer-complete-candidate/v1";
pub const COMPLETE_BSGS_SCHEMA: &str = "prime31.kummer-complete-bsgs-control/v1";
const TRAIN_XOR: u64 = 0x5749_4e44_4f57_5338;
const TARGET_XOR: u64 = 0x5441_5247_4554_5338;
const TARGET_SECRET_XOR: u64 = 0x7365_6372_6574_0001;
const TARGET_OFFSET_XOR: u64 = 0x6f66_6673_6574_0002;
const TARGET_INDEX_MIX: u64 = 0xa076_1d64_78bd_642f;
const OFFSET_INDEX_MIX: u64 = 0xe703_7ed1_a0b4_28db;
const OFFSET_ATTEMPT_MIX: u64 = 0x8ebc_6af0_9c88_c6e3;
const TARGET_SHIFT_CAP: usize = 32;
const RELATION_QUERY_CAP: usize = 32;
const PREFIXES: [usize; 3] = [1, 64, 1024];

type Row = [u64; 32];

#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize)]
pub struct ScalarMultiplicationWork {
    pub calls: u64,
    pub point_add_calls: u64,
    pub doubling_calls: u64,
    pub selected_add_calls: u64,
}

impl ScalarMultiplicationWork {
    fn add_assign(&mut self, other: &Self) {
        self.calls += other.calls;
        self.point_add_calls += other.point_add_calls;
        self.doubling_calls += other.doubling_calls;
        self.selected_add_calls += other.selected_add_calls;
    }
}

#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize)]
pub struct ModularWork {
    pub additions_or_subtractions: u64,
    pub multiplications: u64,
    pub inversions: u64,
    pub inversion_pow_multiplications: u64,
}

impl ModularWork {
    fn add_assign(&mut self, other: &Self) {
        self.additions_or_subtractions += other.additions_or_subtractions;
        self.multiplications += other.multiplications;
        self.inversions += other.inversions;
        self.inversion_pow_multiplications += other.inversion_pow_multiplications;
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct TargetFixture {
    pub target_index: usize,
    pub public_q: AffinePoint,
    pub test_secret: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct AcceptedRelation {
    pub known_target_scalar: u64,
    pub public_target: AffinePoint,
    pub witness: SelectorWitness,
    pub row: Vec<u64>,
    pub rank_after: usize,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct TrainingQuery {
    pub known_target_scalar: u64,
    pub public_target: AffinePoint,
    pub decoded_rows: usize,
    pub independent_rows: usize,
    pub rank_after: usize,
    pub oracle: ReusableQueryReport,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct RelationCollectionReport {
    pub query_count: usize,
    pub decoded_rows: usize,
    pub dependent_rows: usize,
    pub accepted_rows: Vec<AcceptedRelation>,
    pub rank: usize,
    pub queries: Vec<TrainingQuery>,
    pub modular_work: ModularWork,
    pub known_target_scalar_work: ScalarMultiplicationWork,
    pub factor_log_verification_work: ScalarMultiplicationWork,
    pub factor_base_logs: Vec<u64>,
    pub all_factor_logs_replay: bool,
    pub elapsed_ns: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct TargetRecovery {
    pub target_index: usize,
    pub public_q: AffinePoint,
    pub test_secret: u64,
    pub recovered_log: u64,
    pub offset: u64,
    pub failed_prior_queries: usize,
    pub witness: SelectorWitness,
    pub queries: Vec<ReusableQueryReport>,
    pub modular_work: ModularWork,
    pub scalar_work: ScalarMultiplicationWork,
    pub translated_point_add_calls: u64,
    pub final_replay_ok: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct CandidatePrefixReport {
    pub target_count: usize,
    pub verified_targets: usize,
    pub failed_oracle_queries: usize,
    pub compatibility_probes: u64,
    pub compatible_outputs: u64,
    pub root_point_add_calls: u64,
    pub binary_searches: u64,
    pub lookup_hits: u64,
    pub sign_vectors_tested: u64,
    pub sign_replay_point_add_calls: u64,
    pub translated_point_add_calls: u64,
    pub online_scalar_work: ScalarMultiplicationWork,
    pub online_modular_work: ModularWork,
    pub online_elapsed_ns: u64,
    pub fully_charged_point_add_calls: u64,
    pub fully_charged_elapsed_ns: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct CompleteCandidateReport {
    pub schema: &'static str,
    pub status: &'static str,
    pub generic_equivalent: bool,
    pub claim_of_nongeneric_speedup: bool,
    pub target_count: usize,
    pub fixture_generation_elapsed_ns: u64,
    pub fixture_generation_excluded_from_solver: bool,
    pub setup: ReusableTensorSetupReport,
    pub setup_phase_elapsed_ns: u64,
    pub relation_collection: RelationCollectionReport,
    pub recoveries: Vec<TargetRecovery>,
    pub prefixes: Vec<CandidatePrefixReport>,
    pub verified_target_count: usize,
    pub total_elapsed_ns: u64,
    pub pcc: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct BsgsSolution {
    pub target_index: usize,
    pub public_q: AffinePoint,
    pub test_secret: u64,
    pub recovered_log: u64,
    pub giant_probes: u64,
    pub giant_point_add_calls: u64,
    pub verification_work: ScalarMultiplicationWork,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct BsgsPrefixReport {
    pub target_count: usize,
    pub verified_targets: usize,
    pub giant_probes: u64,
    pub giant_point_add_calls: u64,
    pub verification_work: ScalarMultiplicationWork,
    pub online_elapsed_ns: u64,
    pub fully_charged_point_add_calls: u64,
    pub fully_charged_elapsed_ns: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct CompleteBsgsReport {
    pub schema: &'static str,
    pub status: &'static str,
    pub generic_algorithm: bool,
    pub target_count: usize,
    pub m: u64,
    pub step: u64,
    pub maximum_giant_index: u64,
    pub table_entries: usize,
    pub estimated_retained_bytes: u64,
    pub fixture_generation_elapsed_ns: u64,
    pub fixture_generation_excluded_from_solver: bool,
    pub setup_point_add_calls: u64,
    pub stride_scalar_work: ScalarMultiplicationWork,
    pub setup_elapsed_ns: u64,
    pub solutions: Vec<BsgsSolution>,
    pub prefixes: Vec<BsgsPrefixReport>,
    pub verified_target_count: usize,
    pub total_elapsed_ns: u64,
    pub pcc: &'static str,
}

fn elapsed_ns(start: Instant) -> u64 {
    start.elapsed().as_nanos().try_into().unwrap_or(u64::MAX)
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

fn nonzero_scalar(state: &mut u64) -> u64 {
    let threshold = PRIME31_N.wrapping_neg() % PRIME31_N;
    loop {
        let value = splitmix64(state);
        if value >= threshold {
            let scalar = value % PRIME31_N;
            if scalar != 0 {
                return scalar;
            }
        }
    }
}

fn counted_scalar_mul(
    scalar: u64,
    point: AffinePoint,
    work: &mut ScalarMultiplicationWork,
) -> Option<AffinePoint> {
    let curve = prime31_curve();
    let mut scalar = scalar;
    let mut result = None;
    let mut addend = Some(point);
    work.calls += 1;
    while scalar != 0 {
        if scalar & 1 != 0 {
            result = curve.point_add(result, addend);
            work.point_add_calls += 1;
            work.selected_add_calls += 1;
        }
        addend = curve.point_add(addend, addend);
        work.point_add_calls += 1;
        work.doubling_calls += 1;
        scalar >>= 1;
    }
    result
}

pub fn target_fixtures(count: usize) -> Result<Vec<TargetFixture>, String> {
    if count == 0 || count > 1024 {
        return Err("target count must be in 1..=1024".into());
    }
    let curve = prime31_curve();
    (0..count)
        .map(|target_index| {
            let mut state = PANEL_SEED
                ^ TARGET_XOR
                ^ (target_index as u64).wrapping_mul(TARGET_INDEX_MIX)
                ^ TARGET_SECRET_XOR;
            let test_secret = nonzero_scalar(&mut state);
            let public_q = curve
                .scalar_mul(test_secret, PRIME31_GENERATOR)
                .ok_or("nonzero target scalar produced infinity")?;
            Ok(TargetFixture {
                target_index,
                public_q,
                test_secret,
            })
        })
        .collect()
}

fn add_mod(left: u64, right: u64, work: &mut ModularWork) -> u64 {
    work.additions_or_subtractions += 1;
    (u128::from(left) + u128::from(right)).rem_euclid(u128::from(PRIME31_N)) as u64
}

fn sub_mod(left: u64, right: u64, work: &mut ModularWork) -> u64 {
    add_mod(left, PRIME31_N - right, work)
}

fn mul_mod(left: u64, right: u64, work: &mut ModularWork) -> u64 {
    work.multiplications += 1;
    (u128::from(left) * u128::from(right) % u128::from(PRIME31_N)) as u64
}

fn inverse_mod(value: u64, work: &mut ModularWork) -> Result<u64, String> {
    if value == 0 {
        return Err("attempted to invert zero modulo subgroup order".into());
    }
    work.inversions += 1;
    let mut base = value;
    let mut exponent = PRIME31_N - 2;
    let mut result = 1u64;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul_mod(result, base, work);
            work.inversion_pow_multiplications += 1;
        }
        base = mul_mod(base, base, work);
        work.inversion_pow_multiplications += 1;
        exponent >>= 1;
    }
    Ok(result)
}

fn witness_row(
    witness: &SelectorWitness,
    right_hand_side: u64,
    work: &mut ModularWork,
) -> Result<Row, String> {
    let mut row = [0u64; 32];
    for (slot, weight) in W8_ODD_WEIGHTS.iter().copied().enumerate() {
        let index = witness.indices[slot];
        if index >= 31 {
            return Err(format!("witness index {index} is outside B31"));
        }
        let coefficient = if witness.signs[slot] {
            PRIME31_N - weight
        } else {
            weight
        };
        row[index] = add_mod(row[index], coefficient, work);
    }
    row[31] = right_hand_side;
    Ok(row)
}

#[derive(Default)]
struct Rref {
    rows: Vec<(usize, Row)>,
}

impl Rref {
    fn rank(&self) -> usize {
        self.rows.len()
    }

    fn insert(&mut self, mut row: Row, work: &mut ModularWork) -> Result<bool, String> {
        for (pivot, basis) in &self.rows {
            let factor = row[*pivot];
            if factor != 0 {
                for column in 0..32 {
                    let product = mul_mod(factor, basis[column], work);
                    row[column] = sub_mod(row[column], product, work);
                }
            }
        }
        let Some(pivot) = (0..31).find(|column| row[*column] != 0) else {
            if row[31] != 0 {
                return Err("decoded relation is inconsistent with accepted rows".into());
            }
            return Ok(false);
        };
        let inverse = inverse_mod(row[pivot], work)?;
        for value in &mut row {
            *value = mul_mod(*value, inverse, work);
        }
        for (_, basis) in &mut self.rows {
            let factor = basis[pivot];
            if factor != 0 {
                for column in 0..32 {
                    let product = mul_mod(factor, row[column], work);
                    basis[column] = sub_mod(basis[column], product, work);
                }
            }
        }
        self.rows.push((pivot, row));
        self.rows.sort_unstable_by_key(|(column, _)| *column);
        Ok(true)
    }

    fn logs(&self) -> Result<[u64; 31], String> {
        if self.rank() != 31 {
            return Err(format!("factor-base rank is {}; expected 31", self.rank()));
        }
        let mut logs = [0u64; 31];
        for (expected, (pivot, row)) in self.rows.iter().enumerate() {
            if *pivot != expected {
                return Err("full-rank RREF has a missing pivot".into());
            }
            for (column, coefficient) in row.iter().take(31).enumerate() {
                if *coefficient != u64::from(column == *pivot) {
                    return Err("factor-base system is not in reduced row-echelon form".into());
                }
            }
            logs[*pivot] = row[31];
        }
        Ok(logs)
    }
}

fn offset_for(target_index: usize, attempt: usize) -> u64 {
    let mut state = PANEL_SEED
        ^ TARGET_XOR
        ^ (target_index as u64).wrapping_mul(OFFSET_INDEX_MIX)
        ^ (attempt as u64).wrapping_mul(OFFSET_ATTEMPT_MIX)
        ^ TARGET_OFFSET_XOR;
    nonzero_scalar(&mut state)
}

fn aggregate_candidate_prefix(
    target_count: usize,
    setup: &ReusableTensorSetupReport,
    relation_collection: &RelationCollectionReport,
    recoveries: &[TargetRecovery],
    online_elapsed_ns: u64,
    fully_charged_elapsed_ns: u64,
) -> CandidatePrefixReport {
    let selected = &recoveries[..target_count];
    let mut online_scalar_work = ScalarMultiplicationWork::default();
    let mut online_modular_work = ModularWork::default();
    for recovery in selected {
        online_scalar_work.add_assign(&recovery.scalar_work);
        online_modular_work.add_assign(&recovery.modular_work);
    }
    let query_iter = selected.iter().flat_map(|recovery| recovery.queries.iter());
    let compatibility_probes = query_iter
        .clone()
        .map(|query| query.compatibility_probes)
        .sum();
    let compatible_outputs = query_iter
        .clone()
        .map(|query| query.compatible_outputs)
        .sum();
    let root_point_add_calls = query_iter
        .clone()
        .map(|query| query.root_point_add_calls)
        .sum();
    let binary_searches = query_iter.clone().map(|query| query.binary_searches).sum();
    let lookup_hits = query_iter.clone().map(|query| query.lookup_hits).sum();
    let sign_vectors_tested = query_iter
        .clone()
        .map(|query| query.sign_vectors_tested)
        .sum();
    let sign_replay_point_add_calls = query_iter
        .clone()
        .map(|query| query.sign_replay_point_add_calls)
        .sum();
    let translated_point_add_calls = selected
        .iter()
        .map(|recovery| recovery.translated_point_add_calls)
        .sum::<u64>();
    let failed_oracle_queries = selected
        .iter()
        .map(|recovery| recovery.failed_prior_queries)
        .sum();
    let training_query_point_add_calls = relation_collection
        .queries
        .iter()
        .map(|query| query.oracle.root_point_add_calls + query.oracle.sign_replay_point_add_calls)
        .sum::<u64>();
    let fully_charged_point_add_calls = setup.construction_point_add_calls
        + training_query_point_add_calls
        + relation_collection.known_target_scalar_work.point_add_calls
        + relation_collection
            .factor_log_verification_work
            .point_add_calls
        + root_point_add_calls
        + sign_replay_point_add_calls
        + translated_point_add_calls
        + online_scalar_work.point_add_calls;
    CandidatePrefixReport {
        target_count,
        verified_targets: target_count,
        failed_oracle_queries,
        compatibility_probes,
        compatible_outputs,
        root_point_add_calls,
        binary_searches,
        lookup_hits,
        sign_vectors_tested,
        sign_replay_point_add_calls,
        translated_point_add_calls,
        online_scalar_work,
        online_modular_work,
        online_elapsed_ns,
        fully_charged_point_add_calls,
        fully_charged_elapsed_ns,
    }
}

pub fn run_complete_candidate(
    topology: &RootTopology,
    target_count: usize,
) -> Result<CompleteCandidateReport, String> {
    if target_count == 0 || target_count > 1024 {
        return Err("target count must be in 1..=1024".into());
    }
    let fixture_start = Instant::now();
    let fixtures = target_fixtures(target_count)?;
    let fixture_generation_elapsed_ns = elapsed_ns(fixture_start);
    let relation = prime31_weighted_relation(31, PanelTarget::Natural(0))?;
    let overall_start = Instant::now();
    let setup_start = Instant::now();
    let index = ReusableKummerIndex::build(&relation, topology)?;
    let setup_phase_elapsed_ns = elapsed_ns(setup_start);
    let setup = index.setup().clone();

    let training_start = Instant::now();
    let mut training_state = PANEL_SEED ^ TRAIN_XOR;
    let mut elimination = Rref::default();
    let mut modular_work = ModularWork::default();
    let mut known_target_scalar_work = ScalarMultiplicationWork::default();
    let mut accepted_rows = Vec::new();
    let mut training_queries = Vec::new();
    let mut decoded_rows = 0usize;
    for _ in 0..RELATION_QUERY_CAP {
        if elimination.rank() == 31 {
            break;
        }
        let known_target_scalar = nonzero_scalar(&mut training_state);
        let public_target = counted_scalar_mul(
            known_target_scalar,
            PRIME31_GENERATOR,
            &mut known_target_scalar_work,
        )
        .ok_or("known nonzero training scalar produced infinity")?;
        let rank_before = elimination.rank();
        let decoded_before = decoded_rows;
        let query = index.visit_witnesses(public_target, |witness| {
            decoded_rows += 1;
            let row = witness_row(witness, known_target_scalar, &mut modular_work)?;
            if elimination.insert(row, &mut modular_work)? {
                accepted_rows.push(AcceptedRelation {
                    known_target_scalar,
                    public_target,
                    witness: witness.clone(),
                    row: row.to_vec(),
                    rank_after: elimination.rank(),
                });
            }
            Ok(elimination.rank() == 31)
        })?;
        training_queries.push(TrainingQuery {
            known_target_scalar,
            public_target,
            decoded_rows: decoded_rows - decoded_before,
            independent_rows: elimination.rank() - rank_before,
            rank_after: elimination.rank(),
            oracle: query,
        });
    }
    let logs = elimination.logs()?;
    let base = prime31_curve().canonical_base(31)?;
    let mut factor_log_verification_work = ScalarMultiplicationWork::default();
    for (point, log) in base.iter().zip(logs) {
        if counted_scalar_mul(log, PRIME31_GENERATOR, &mut factor_log_verification_work)
            != Some(*point)
        {
            return Err("recovered factor-base logarithm failed replay".into());
        }
    }
    let relation_collection = RelationCollectionReport {
        query_count: training_queries.len(),
        decoded_rows,
        dependent_rows: decoded_rows - accepted_rows.len(),
        accepted_rows,
        rank: elimination.rank(),
        queries: training_queries,
        modular_work,
        known_target_scalar_work,
        factor_log_verification_work,
        factor_base_logs: logs.to_vec(),
        all_factor_logs_replay: true,
        elapsed_ns: elapsed_ns(training_start),
    };

    let online_start = Instant::now();
    let mut recoveries = Vec::with_capacity(target_count);
    let mut prefix_times: HashMap<usize, (u64, u64)> = HashMap::new();
    for fixture in &fixtures {
        let mut queries = Vec::new();
        let mut witness_and_offset = None;
        let mut scalar_work = ScalarMultiplicationWork::default();
        let mut translated_point_add_calls = 0u64;
        for query_index in 0..=TARGET_SHIFT_CAP {
            let (translated, offset) = if query_index == 0 {
                (fixture.public_q, 0)
            } else {
                let offset = offset_for(fixture.target_index, query_index - 1);
                let shift = counted_scalar_mul(offset, PRIME31_GENERATOR, &mut scalar_work)
                    .ok_or("nonzero public offset produced infinity")?;
                translated_point_add_calls += 1;
                (
                    prime31_curve()
                        .point_add(Some(fixture.public_q), Some(shift))
                        .ok_or("public target plus offset produced infinity")?,
                    offset,
                )
            };
            let query = index.query_first(translated)?;
            if let Some(witness) = query.first_witness.clone() {
                witness_and_offset = Some((witness, offset));
                queries.push(query);
                break;
            }
            queries.push(query);
        }
        let (witness, offset) = witness_and_offset.ok_or_else(|| {
            format!(
                "target {} exceeded direct plus {TARGET_SHIFT_CAP} shifted queries",
                fixture.target_index
            )
        })?;
        let mut online_modular_work = ModularWork::default();
        let row = witness_row(&witness, 0, &mut online_modular_work)?;
        let mut recovered = 0u64;
        for column in 0..31 {
            let product = mul_mod(row[column], logs[column], &mut online_modular_work);
            recovered = add_mod(recovered, product, &mut online_modular_work);
        }
        recovered = sub_mod(recovered, offset, &mut online_modular_work);
        let replay = counted_scalar_mul(recovered, PRIME31_GENERATOR, &mut scalar_work);
        let final_replay_ok = replay == Some(fixture.public_q) && recovered == fixture.test_secret;
        if !final_replay_ok {
            return Err(format!(
                "target {} recovery failed replay",
                fixture.target_index
            ));
        }
        recoveries.push(TargetRecovery {
            target_index: fixture.target_index,
            public_q: fixture.public_q,
            test_secret: fixture.test_secret,
            recovered_log: recovered,
            offset,
            failed_prior_queries: queries.len() - 1,
            witness,
            queries,
            modular_work: online_modular_work,
            scalar_work,
            translated_point_add_calls,
            final_replay_ok,
        });
        let completed = recoveries.len();
        if PREFIXES.contains(&completed) || completed == target_count {
            prefix_times.insert(
                completed,
                (elapsed_ns(online_start), elapsed_ns(overall_start)),
            );
        }
    }
    let prefixes = PREFIXES
        .into_iter()
        .filter(|prefix| *prefix <= target_count)
        .chain(std::iter::once(target_count))
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .map(|prefix| {
            let (online_ns, full_ns) = prefix_times[&prefix];
            aggregate_candidate_prefix(
                prefix,
                &setup,
                &relation_collection,
                &recoveries,
                online_ns,
                full_ns,
            )
        })
        .collect::<Vec<_>>();
    Ok(CompleteCandidateReport {
        schema: COMPLETE_CANDIDATE_SCHEMA,
        status: "producer-side [pcc:unverified]",
        generic_equivalent: true,
        claim_of_nongeneric_speedup: false,
        target_count,
        fixture_generation_elapsed_ns,
        fixture_generation_excluded_from_solver: true,
        setup,
        setup_phase_elapsed_ns,
        relation_collection,
        recoveries,
        prefixes,
        verified_target_count: target_count,
        total_elapsed_ns: elapsed_ns(overall_start),
        pcc: "unverified",
    })
}

struct SignedBsgs {
    step: u64,
    maximum_giant_index: u64,
    baby: HashMap<u64, (u64, u64)>,
    negative_stride: AffinePoint,
    setup_point_add_calls: u64,
    stride_scalar_work: ScalarMultiplicationWork,
}

impl SignedBsgs {
    fn build(m: u64) -> Result<Self, String> {
        if m == 0 || m >= PRIME31_N / 2 {
            return Err("signed BSGS m must be in 1..n/2".into());
        }
        let curve = prime31_curve();
        let mut baby = HashMap::with_capacity(m as usize + 1);
        let mut point = None;
        for index in 1..=m {
            point = curve.point_add(point, Some(PRIME31_GENERATOR));
            let point = point.ok_or("baby sequence reached infinity before m")?;
            if baby.insert(point.x, (index, point.y)).is_some() {
                return Err("signed baby table contains an unexpected x collision".into());
            }
        }
        let step = m
            .checked_mul(2)
            .and_then(|value| value.checked_add(1))
            .ok_or("signed BSGS step overflow")?;
        let mut stride_scalar_work = ScalarMultiplicationWork::default();
        let stride = counted_scalar_mul(step, PRIME31_GENERATOR, &mut stride_scalar_work)
            .ok_or("signed BSGS stride is infinity")?;
        let negative_stride = curve
            .point_neg(Some(stride))
            .ok_or("negated stride is infinity")?;
        Ok(Self {
            step,
            maximum_giant_index: (PRIME31_N - 1 + m) / step,
            baby,
            negative_stride,
            setup_point_add_calls: m,
            stride_scalar_work,
        })
    }

    fn solve(
        &self,
        target: AffinePoint,
    ) -> Result<(u64, u64, u64, ScalarMultiplicationWork), String> {
        let curve = prime31_curve();
        let mut giant = Some(target);
        let mut giant_point_add_calls = 0u64;
        for index in 0..=self.maximum_giant_index {
            let probes = index + 1;
            if giant.is_none() {
                return Ok((
                    index * self.step % PRIME31_N,
                    probes,
                    giant_point_add_calls,
                    ScalarMultiplicationWork::default(),
                ));
            }
            let point = giant.expect("checked finite");
            if let Some(&(baby_index, baby_y)) = self.baby.get(&point.x) {
                let positive = point.y == baby_y;
                let negative = point.y == (crate::PRIME31_P - baby_y) % crate::PRIME31_P;
                if !positive && !negative {
                    return Err("x table hit is neither baby point nor its negative".into());
                }
                let base = index * self.step % PRIME31_N;
                let candidate = if positive {
                    (base + baby_index) % PRIME31_N
                } else {
                    (base + PRIME31_N - baby_index) % PRIME31_N
                };
                let mut verification = ScalarMultiplicationWork::default();
                if counted_scalar_mul(candidate, PRIME31_GENERATOR, &mut verification)
                    != Some(target)
                {
                    return Err("signed BSGS candidate failed hit-recovery replay".into());
                }
                return Ok((candidate, probes, giant_point_add_calls, verification));
            }
            if index < self.maximum_giant_index {
                giant = curve.point_add(giant, Some(self.negative_stride));
                giant_point_add_calls += 1;
            }
        }
        Err("signed BSGS exhausted its complete giant range".into())
    }
}

pub fn run_complete_bsgs(m: u64, target_count: usize) -> Result<CompleteBsgsReport, String> {
    if target_count == 0 || target_count > 1024 {
        return Err("target count must be in 1..=1024".into());
    }
    let fixture_start = Instant::now();
    let fixtures = target_fixtures(target_count)?;
    let fixture_generation_elapsed_ns = elapsed_ns(fixture_start);
    let overall_start = Instant::now();
    let setup_start = Instant::now();
    let bsgs = SignedBsgs::build(m)?;
    let setup_elapsed_ns = elapsed_ns(setup_start);
    let online_start = Instant::now();
    let mut solutions = Vec::with_capacity(target_count);
    let mut prefix_times: HashMap<usize, (u64, u64)> = HashMap::new();
    for fixture in &fixtures {
        let (recovered_log, giant_probes, giant_point_add_calls, mut verification_work) =
            bsgs.solve(fixture.public_q)?;
        let final_replay =
            counted_scalar_mul(recovered_log, PRIME31_GENERATOR, &mut verification_work);
        if final_replay != Some(fixture.public_q) || recovered_log != fixture.test_secret {
            return Err(format!(
                "BSGS target {} failed replay",
                fixture.target_index
            ));
        }
        solutions.push(BsgsSolution {
            target_index: fixture.target_index,
            public_q: fixture.public_q,
            test_secret: fixture.test_secret,
            recovered_log,
            giant_probes,
            giant_point_add_calls,
            verification_work,
        });
        let completed = solutions.len();
        if PREFIXES.contains(&completed) || completed == target_count {
            prefix_times.insert(
                completed,
                (elapsed_ns(online_start), elapsed_ns(overall_start)),
            );
        }
    }
    let prefixes = PREFIXES
        .into_iter()
        .filter(|prefix| *prefix <= target_count)
        .chain(std::iter::once(target_count))
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .map(|prefix| {
            let selected = &solutions[..prefix];
            let mut verification_work = ScalarMultiplicationWork::default();
            for solution in selected {
                verification_work.add_assign(&solution.verification_work);
            }
            let giant_probes = selected.iter().map(|row| row.giant_probes).sum();
            let giant_point_add_calls = selected
                .iter()
                .map(|row| row.giant_point_add_calls)
                .sum::<u64>();
            let (online_elapsed_ns, fully_charged_elapsed_ns) = prefix_times[&prefix];
            BsgsPrefixReport {
                target_count: prefix,
                verified_targets: prefix,
                giant_probes,
                giant_point_add_calls,
                fully_charged_point_add_calls: bsgs.setup_point_add_calls
                    + bsgs.stride_scalar_work.point_add_calls
                    + giant_point_add_calls
                    + verification_work.point_add_calls,
                verification_work,
                online_elapsed_ns,
                fully_charged_elapsed_ns,
            }
        })
        .collect::<Vec<_>>();
    Ok(CompleteBsgsReport {
        schema: COMPLETE_BSGS_SCHEMA,
        status: "producer-side [pcc:unverified]",
        generic_algorithm: true,
        target_count,
        m,
        step: bsgs.step,
        maximum_giant_index: bsgs.maximum_giant_index,
        table_entries: bsgs.baby.len(),
        estimated_retained_bytes: (bsgs.baby.capacity()
            * (size_of::<u64>() + size_of::<(u64, u64)>()))
            as u64,
        fixture_generation_elapsed_ns,
        fixture_generation_excluded_from_solver: true,
        setup_point_add_calls: bsgs.setup_point_add_calls,
        stride_scalar_work: bsgs.stride_scalar_work,
        setup_elapsed_ns,
        solutions,
        prefixes,
        verified_target_count: target_count,
        total_elapsed_ns: elapsed_ns(overall_start),
        pcc: "unverified",
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rref_recovers_identity_system_and_rejects_bad_rhs() {
        let mut rref = Rref::default();
        let mut work = ModularWork::default();
        for column in 0..31 {
            let mut row = [0u64; 32];
            row[column] = 1;
            row[31] = column as u64 + 7;
            assert!(rref.insert(row, &mut work).unwrap());
        }
        assert_eq!(rref.logs().unwrap()[30], 37);
        let mut bad = [0u64; 32];
        bad[31] = 1;
        assert!(rref.insert(bad, &mut work).is_err());
    }

    #[test]
    fn target_stream_is_deterministic_and_public_points_replay() {
        let first = target_fixtures(4).unwrap();
        let second = target_fixtures(4).unwrap();
        assert_eq!(first, second);
        for fixture in first {
            assert_eq!(
                prime31_curve().scalar_mul(fixture.test_secret, PRIME31_GENERATOR),
                Some(fixture.public_q)
            );
        }
    }

    #[test]
    fn signed_bsgs_solves_frozen_first_target() {
        let report = run_complete_bsgs(32_768, 1).unwrap();
        assert_eq!(report.verified_target_count, 1);
        assert_eq!(report.table_entries, 32_768);
        assert_eq!(report.prefixes[0].target_count, 1);
    }
}
