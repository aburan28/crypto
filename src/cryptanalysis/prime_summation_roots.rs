//! Structure-aware roots of specialized prime-field Semaev summation polynomials.
//!
//! For lifted points `P_1, ..., P_k` on a short-Weierstrass curve, the finite
//! roots of the point-origin specialization are the x-coordinates of
//! `P_1 + e_2 P_2 + ... + e_k P_k`, where each `e_i` is `-1` or `+1`.
//!
//! This is not a generic factorizer for an arbitrary coefficient vector.  It
//! also excludes point lifting, relation collection, and end-to-end ECDLP cost.

use std::collections::HashMap;
use std::error::Error;
use std::fmt::{Display, Formatter};

use super::prime_fast::{BatchAddScratch, FastCurve, Fp64, Pt};

/// Imported conservative crossover for coefficient construction.  Callers can
/// select either method explicitly; this is not a per-host calibration.
pub const PRODUCT_TREE_AUTO_THRESHOLD: usize = 256;

/// A public affine point in canonical (non-Montgomery) coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CanonicalPoint {
    pub x: u64,
    pub y: u64,
}

/// Finite roots retain multiplicity. Infinite signed sums are counted
/// separately because they lower the degree of the affine specialization.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SummationRootSet {
    pub finite_x: Vec<u64>,
    pub infinity_multiplicity: usize,
}

impl SummationRootSet {
    pub fn sort_finite(&mut self) {
        self.finite_x.sort_unstable();
    }

    pub fn distinct_finite_count(&self) -> usize {
        if self.finite_x.is_empty() {
            return 0;
        }
        let mut sorted = self.finite_x.clone();
        sorted.sort_unstable();
        1 + sorted.windows(2).filter(|w| w[0] != w[1]).count()
    }
}

/// Reusable storage for repeated all-root and target queries.
#[derive(Default)]
pub struct SummationRootWorkspace {
    current: Vec<Option<Pt>>,
    left: Vec<Option<Pt>>,
    right: Vec<Option<Pt>>,
    batch: BatchAddScratch,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct RightWitness {
    sign_mask: u64,
    canonical_negated: bool,
}

/// Coefficient construction for `prod (X - r_i)`, low degree first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CoefficientMethod {
    Auto,
    Quadratic,
    ProductTree,
}

impl CoefficientMethod {
    pub fn resolved(self, roots: usize) -> Self {
        match self {
            Self::Auto if roots < PRODUCT_TREE_AUTO_THRESHOLD => Self::Quadratic,
            Self::Auto => Self::ProductTree,
            explicit => explicit,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Quadratic => "quadratic",
            Self::ProductTree => "product-tree",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TargetSearchResult {
    pub target_count: usize,
    pub liftable_targets: usize,
    pub unliftable_targets: usize,
    pub left_count: usize,
    /// Nominal right-half signed sums before the global-negation quotient.
    pub right_signed_count: usize,
    /// Stored right-half representatives after the global-negation quotient.
    pub right_count: usize,
    pub matched_target_x: Option<u64>,
    pub sign_mask: Option<u64>,
    pub sum: Option<CanonicalPoint>,
}

impl TargetSearchResult {
    pub fn found(&self) -> bool {
        self.matched_target_x.is_some()
    }
}

/// Right-table representation used by a prepared target search.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TargetTableMode {
    /// Store every signed right-half sum and look up exact points.
    Full,
    /// Store one representative of each global-negation pair.
    #[default]
    NegationFolded,
}

impl TargetTableMode {
    pub fn name(self) -> &'static str {
        match self {
            Self::Full => "full",
            Self::NegationFolded => "global-negation",
        }
    }
}

/// Table layout for target search. `left_bits = None` retains the production
/// folded search's cost-based split; controlled comparisons should pin it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TargetSearchConfig {
    pub table_mode: TargetTableMode,
    pub left_bits: Option<usize>,
}

/// Algebraic shape of a direct summation polynomial rewritten as a chain of
/// `S_3` constraints with auxiliary bridge abscissas.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AuxiliaryChainShape {
    /// Number of factor-base summands before the fixed target point.
    pub summands: usize,
    /// Per-variable degree of direct `S_(summands+1)`.
    pub direct_per_variable_degree: usize,
    /// New bridge-abscissa variables in the chained presentation.
    pub auxiliary_variables: usize,
    /// Number of chained `S_3` constraints.
    pub s3_constraints: usize,
    /// Per-variable degree of every chained `S_3` constraint.
    pub chained_per_variable_degree: usize,
}

/// Exact branch and residual-system shape after fixing factor-base variables.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VariableSplitShape {
    /// Original factor-base summand count.
    pub summands: usize,
    /// Number of signed variables assigned outside the residual system.
    pub fixed_variables: usize,
    /// Number of signed choices for each fixed variable.
    pub signed_domain_size: usize,
    /// Exhaustive fixed-prefix branches.
    pub branches: u128,
    /// Factor-base variables retained in each residual system.
    pub remaining_variables: usize,
    /// Auxiliary bridge variables retained in each residual chained system.
    pub remaining_auxiliary_variables: usize,
    /// `S_3` constraints retained in each residual chained system.
    pub remaining_s3_constraints: usize,
}

/// One meet-in-the-middle split for a prepared target-root search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TargetSplitPlan {
    /// Sign variables enumerated on the probe side.
    pub left_bits: usize,
    /// Sign variables represented by the reusable table.
    pub right_bits: usize,
    /// Signed sums materialized on the left.
    pub left_states: u128,
    /// Nominal signed sums represented on the right before quotienting.
    pub right_signed_states: u128,
    /// Auxiliary bridge states actually enumerated on the right.
    pub right_enumerated_states: u128,
    /// Left plus enumerated-right setup states.
    pub setup_states: u128,
    /// Worst-case lookups for both target orientations and every requested target.
    pub max_table_lookups: u128,
    /// Setup states plus worst-case lookups.
    pub cold_state_visits_upper_bound: u128,
    /// Whether the existing preparation heuristic selects this split.
    pub selected_by_heuristic: bool,
}

/// Exhaustive structural cost of the maintained canonical fixed-prefix batch
/// route with a reused signed pair index.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CanonicalPrefixBatchPlan {
    /// Three- or four-summand relation arity.
    pub summands: usize,
    /// One fixed variable for `m=3`, or two for `m=4`.
    pub fixed_variables: usize,
    /// Negation-folded factor-base columns.
    pub factor_base_columns: usize,
    /// Public targets sharing prefix setup and the pair index.
    pub targets: usize,
    /// Maximum residual candidates in one affine batch.
    pub chunk_size: usize,
    /// Canonical noncancelling prefixes per target.
    pub canonical_prefixes: u128,
    /// Signed pair additions used once to construct the pair index.
    pub pair_index_setup_pairs: u128,
    /// Group additions used once to form all prefix bridge points.
    pub prefix_setup_group_additions: u128,
    /// Nonempty affine batches used once to form two-term prefix bridges.
    pub prefix_setup_batches: u128,
    /// Exhaustive target-minus-bridge residual candidates.
    pub exhaustive_residual_candidates: u128,
    /// Nonempty residual batches in an exhaustive no-early-stop panel.
    pub exhaustive_residual_batches: u128,
    /// Residual group additions for one exhaustive target.
    pub warm_group_additions_per_target: u128,
    /// Pair-index, prefix-setup, and exhaustive residual group additions.
    /// Hashing, bitmap probes, witness replay, and linear algebra are excluded.
    pub exhaustive_cold_group_additions: u128,
}

/// Target-independent signed-sum tables. Setup and target queries are separate
/// so callers can account for cold construction and online work independently.
pub struct PreparedTargetSearch {
    points: Vec<Pt>,
    left_sums: Vec<Option<Pt>>,
    right_index: HashMap<Option<Pt>, RightWitness>,
    table_mode: TargetTableMode,
    left_bits: usize,
    right_bits: usize,
    right_signed_count: usize,
    right_enumerated_count: usize,
}

impl PreparedTargetSearch {
    pub fn table_mode(&self) -> TargetTableMode {
        self.table_mode
    }

    pub fn left_bits(&self) -> usize {
        self.left_bits
    }

    pub fn right_bits(&self) -> usize {
        self.right_bits
    }

    pub fn left_count(&self) -> usize {
        self.left_sums.len()
    }

    pub fn right_signed_count(&self) -> usize {
        self.right_signed_count
    }

    pub fn right_enumerated_count(&self) -> usize {
        self.right_enumerated_count
    }

    pub fn right_unique_count(&self) -> usize {
        self.right_index.len()
    }
}

/// A target lookup result before certificate replay.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TargetQueryResult {
    pub target_count: usize,
    pub liftable_targets: usize,
    pub unliftable_targets: usize,
    pub matched_target_x: Option<u64>,
    pub sign_mask: Option<u64>,
    pub signed_targets_examined: usize,
    pub table_lookups: usize,
}

impl TargetQueryResult {
    pub fn found(&self) -> bool {
        self.matched_target_x.is_some()
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SummationRootError {
    NoInputPoints,
    TooManySignBits(usize),
    StateLimit {
        requested: usize,
        limit: usize,
    },
    AllocationFailed(usize),
    InvalidPoint(usize),
    UnliftableInput(u64),
    SignMaskOutOfRange {
        mask: u64,
        sign_bits: usize,
    },
    InvalidTargetSplit {
        left_bits: usize,
        sign_bits: usize,
    },
    InvalidSummandCount(usize),
    InvalidVariableSplit {
        summands: usize,
        fixed_variables: usize,
    },
    InvalidPrefixBatchPlan {
        summands: usize,
        factor_base_columns: usize,
        targets: usize,
        chunk_size: usize,
    },
    SplitArithmeticOverflow,
    InvalidTargetCertificate,
}

impl Display for SummationRootError {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoInputPoints => f.write_str("at least one lifted input point is required"),
            Self::TooManySignBits(bits) => {
                write!(f, "{bits} sign bits do not fit the u64 certificate format")
            }
            Self::StateLimit { requested, limit } => {
                write!(
                    f,
                    "query needs {requested} signed states, above limit {limit}"
                )
            }
            Self::AllocationFailed(states) => {
                write!(f, "could not allocate storage for {states} signed states")
            }
            Self::InvalidPoint(index) => write!(f, "input point {index} is not on the curve"),
            Self::UnliftableInput(x) => {
                write!(f, "x={x} is not a point x-coordinate on the curve")
            }
            Self::SignMaskOutOfRange { mask, sign_bits } => write!(
                f,
                "sign mask {mask} uses bits outside the {sign_bits}-bit input certificate"
            ),
            Self::InvalidTargetSplit {
                left_bits,
                sign_bits,
            } => write!(
                f,
                "target split uses {left_bits} left bits, but only {sign_bits} sign bits exist"
            ),
            Self::InvalidSummandCount(summands) => {
                write!(f, "summation system requires at least two summands, got {summands}")
            }
            Self::InvalidVariableSplit {
                summands,
                fixed_variables,
            } => write!(
                f,
                "cannot fix {fixed_variables} of {summands} summation variables while retaining a two-variable residual"
            ),
            Self::InvalidPrefixBatchPlan {
                summands,
                factor_base_columns,
                targets,
                chunk_size,
            } => write!(
                f,
                "invalid canonical prefix batch plan: m={summands}, columns={factor_base_columns}, targets={targets}, chunk={chunk_size}"
            ),
            Self::SplitArithmeticOverflow => {
                f.write_str("summation split accounting exceeds the integer format")
            }
            Self::InvalidTargetCertificate => {
                f.write_str("target search returned a certificate that does not replay")
            }
        }
    }
}

/// Describe the direct and chained-auxiliary presentations of an
/// `m`-summand point decomposition equation.
pub fn auxiliary_chain_shape(summands: usize) -> Result<AuxiliaryChainShape, SummationRootError> {
    if summands < 2 {
        return Err(SummationRootError::InvalidSummandCount(summands));
    }
    let exponent =
        u32::try_from(summands - 1).map_err(|_| SummationRootError::SplitArithmeticOverflow)?;
    let direct_per_variable_degree = 1usize
        .checked_shl(exponent)
        .ok_or(SummationRootError::SplitArithmeticOverflow)?;
    Ok(AuxiliaryChainShape {
        summands,
        direct_per_variable_degree,
        auxiliary_variables: summands - 2,
        s3_constraints: summands - 1,
        chained_per_variable_degree: 2,
    })
}

/// Account for exhaustive fixed-prefix branching followed by a chained-S3
/// residual system. `signed_domain_size` is normally twice the unfolded
/// factor-base size, or the exact signed-choice count of a quotient base.
pub fn variable_split_shape(
    summands: usize,
    fixed_variables: usize,
    signed_domain_size: usize,
) -> Result<VariableSplitShape, SummationRootError> {
    if summands < 2 {
        return Err(SummationRootError::InvalidSummandCount(summands));
    }
    if fixed_variables > summands - 2 {
        return Err(SummationRootError::InvalidVariableSplit {
            summands,
            fixed_variables,
        });
    }
    let mut branches = 1u128;
    for _ in 0..fixed_variables {
        branches = branches
            .checked_mul(signed_domain_size as u128)
            .ok_or(SummationRootError::SplitArithmeticOverflow)?;
    }
    let remaining_variables = summands - fixed_variables;
    let residual = auxiliary_chain_shape(remaining_variables)?;
    Ok(VariableSplitShape {
        summands,
        fixed_variables,
        signed_domain_size,
        branches,
        remaining_variables,
        remaining_auxiliary_variables: residual.auxiliary_variables,
        remaining_s3_constraints: residual.s3_constraints,
    })
}

/// Price the executable canonical-prefix route used by the paired
/// `prime-field-auxiliary-ic` integration.
///
/// For `m=3`, the prefix set has both signs of every column (`2K`). For
/// `m=4`, commutativity and explicit-cancellation rejection reduce the ordered
/// signed domain from `4K²` to exactly `2K²` canonical prefixes. The retained
/// negation-folded pair index constructs exactly `K²` signed pair sums once.
pub fn canonical_prefix_batch_plan(
    summands: usize,
    factor_base_columns: usize,
    targets: usize,
    chunk_size: usize,
) -> Result<CanonicalPrefixBatchPlan, SummationRootError> {
    if !matches!(summands, 3 | 4)
        || factor_base_columns == 0
        || targets == 0
        || !(1..=16_384).contains(&chunk_size)
    {
        return Err(SummationRootError::InvalidPrefixBatchPlan {
            summands,
            factor_base_columns,
            targets,
            chunk_size,
        });
    }
    let columns = factor_base_columns as u128;
    let fixed_variables = summands - 2;
    let pair_index_setup_pairs = columns
        .checked_mul(columns)
        .ok_or(SummationRootError::SplitArithmeticOverflow)?;
    let canonical_prefixes = if fixed_variables == 1 {
        2u128
            .checked_mul(columns)
            .ok_or(SummationRootError::SplitArithmeticOverflow)?
    } else {
        2u128
            .checked_mul(pair_index_setup_pairs)
            .ok_or(SummationRootError::SplitArithmeticOverflow)?
    };
    let prefix_setup_group_additions = if fixed_variables == 1 {
        0
    } else {
        canonical_prefixes
    };
    let target_count = targets as u128;
    let exhaustive_residual_candidates = canonical_prefixes
        .checked_mul(target_count)
        .ok_or(SummationRootError::SplitArithmeticOverflow)?;
    let chunk = chunk_size as u128;
    let batches_per_target = canonical_prefixes
        .checked_add(chunk - 1)
        .ok_or(SummationRootError::SplitArithmeticOverflow)?
        / chunk;
    let exhaustive_residual_batches = batches_per_target
        .checked_mul(target_count)
        .ok_or(SummationRootError::SplitArithmeticOverflow)?;
    let exhaustive_cold_group_additions = pair_index_setup_pairs
        .checked_add(prefix_setup_group_additions)
        .and_then(|setup| setup.checked_add(exhaustive_residual_candidates))
        .ok_or(SummationRootError::SplitArithmeticOverflow)?;
    let prefix_setup_batches = if fixed_variables == 1 {
        0
    } else {
        batches_per_target
    };
    Ok(CanonicalPrefixBatchPlan {
        summands,
        fixed_variables,
        factor_base_columns,
        targets,
        chunk_size,
        canonical_prefixes,
        pair_index_setup_pairs,
        prefix_setup_group_additions,
        prefix_setup_batches,
        exhaustive_residual_candidates,
        exhaustive_residual_batches,
        warm_group_additions_per_target: canonical_prefixes,
        exhaustive_cold_group_additions,
    })
}

impl Error for SummationRootError {}

fn checked_state_count(bits: usize, limit: usize) -> Result<usize, SummationRootError> {
    if bits >= u64::BITS as usize || bits >= usize::BITS as usize {
        return Err(SummationRootError::TooManySignBits(bits));
    }
    let requested = 1usize << bits;
    if requested > limit {
        return Err(SummationRootError::StateLimit { requested, limit });
    }
    Ok(requested)
}

fn validate_points(curve: &FastCurve, points: &[Pt]) -> Result<(), SummationRootError> {
    if points.is_empty() {
        return Err(SummationRootError::NoInputPoints);
    }
    for (index, &point) in points.iter().enumerate() {
        if !curve.is_on_curve(point) {
            return Err(SummationRootError::InvalidPoint(index));
        }
    }
    Ok(())
}

/// Lift canonical x-coordinates with [`FastCurve`]'s deterministic y-sign
/// convention, rejecting the first non-residue.
pub fn lift_input_xs(curve: &FastCurve, xs: &[u64]) -> Result<Vec<Pt>, SummationRootError> {
    if xs.is_empty() {
        return Err(SummationRootError::NoInputPoints);
    }
    xs.iter()
        .map(|&x| {
            curve
                .lift_x(x)
                .ok_or(SummationRootError::UnliftableInput(x))
        })
        .collect()
}

/// Expand every signed sum with one batched affine addition per level.
/// `max_states` is an explicit caller memory bound on the nominal root count.
pub fn all_roots_into(
    curve: &FastCurve,
    points: &[Pt],
    max_states: usize,
    workspace: &mut SummationRootWorkspace,
    out: &mut SummationRootSet,
) -> Result<(), SummationRootError> {
    validate_points(curve, points)?;
    checked_state_count(points.len() - 1, max_states)?;

    workspace.current.clear();
    workspace.current.push(Some(points[0]));
    for &point in &points[1..] {
        let next_len = workspace.current.len() * 2;
        workspace.left.clear();
        workspace.right.clear();
        workspace
            .left
            .try_reserve_exact(next_len)
            .map_err(|_| SummationRootError::AllocationFailed(next_len))?;
        workspace
            .right
            .try_reserve_exact(next_len)
            .map_err(|_| SummationRootError::AllocationFailed(next_len))?;
        let negated = curve.neg(point);
        for &sum in &workspace.current {
            workspace.left.push(sum);
            workspace.right.push(Some(point));
            workspace.left.push(sum);
            workspace.right.push(Some(negated));
        }
        curve.add_many_batched(&mut workspace.left, &workspace.right, &mut workspace.batch);
        std::mem::swap(&mut workspace.current, &mut workspace.left);
    }

    out.finite_x.clear();
    out.infinity_multiplicity = 0;
    out.finite_x
        .try_reserve_exact(workspace.current.len())
        .map_err(|_| SummationRootError::AllocationFailed(workspace.current.len()))?;
    for &sum in &workspace.current {
        match sum {
            Some(point) => out.finite_x.push(curve.canonical(point).0),
            None => out.infinity_multiplicity += 1,
        }
    }
    Ok(())
}

pub fn all_roots(
    curve: &FastCurve,
    points: &[Pt],
    max_states: usize,
) -> Result<SummationRootSet, SummationRootError> {
    let mut workspace = SummationRootWorkspace::default();
    let mut out = SummationRootSet::default();
    all_roots_into(curve, points, max_states, &mut workspace, &mut out)?;
    Ok(out)
}

/// One certified signed sum. Bit `j-1` selects `+P_j` when set and
/// `-P_j` when clear; `P_0` is fixed positive.
pub fn one_root(
    curve: &FastCurve,
    points: &[Pt],
    sign_mask: u64,
) -> Result<Option<CanonicalPoint>, SummationRootError> {
    validate_points(curve, points)?;
    let sign_bits = points.len() - 1;
    if sign_bits >= u64::BITS as usize {
        return Err(SummationRootError::TooManySignBits(sign_bits));
    }
    if (sign_mask >> sign_bits) != 0 {
        return Err(SummationRootError::SignMaskOutOfRange {
            mask: sign_mask,
            sign_bits,
        });
    }
    let mut sum = Some(points[0]);
    for (bit, &point) in points[1..].iter().enumerate() {
        let term = if (sign_mask >> bit) & 1 == 1 {
            point
        } else {
            curve.neg(point)
        };
        sum = curve.add(sum, Some(term));
    }
    Ok(sum.map(|point| {
        let (x, y) = curve.canonical(point);
        CanonicalPoint { x, y }
    }))
}

fn enumerate_gray_into(
    curve: &FastCurve,
    base: Option<Pt>,
    vars: &[Pt],
    limit: usize,
    out: &mut Vec<Option<Pt>>,
) -> Result<(), SummationRootError> {
    let count = checked_state_count(vars.len(), limit)?;
    out.clear();
    out.try_reserve_exact(count)
        .map_err(|_| SummationRootError::AllocationFailed(count))?;
    let mut sum = base;
    let mut twice = Vec::new();
    twice
        .try_reserve_exact(vars.len())
        .map_err(|_| SummationRootError::AllocationFailed(vars.len()))?;
    for &point in vars {
        sum = curve.add(sum, Some(curve.neg(point)));
        twice.push(curve.double(point));
    }
    out.push(sum);
    let mut old_gray = 0usize;
    for i in 1..count {
        let gray = i ^ (i >> 1);
        let changed = gray ^ old_gray;
        let bit = changed.trailing_zeros() as usize;
        let step = if (gray >> bit) & 1 == 1 {
            twice[bit]
        } else {
            twice[bit].map(|point| curve.neg(point))
        };
        sum = curve.add(sum, step);
        out.push(sum);
        old_gray = gray;
    }
    Ok(())
}

fn target_split_bits(sign_bits: usize, targets: usize, table_mode: TargetTableMode) -> usize {
    let targets = targets.max(1) as u128;
    let mut best = 0;
    let mut best_cost = u128::MAX;
    for left_bits in 0..=sign_bits {
        let right_bits = sign_bits - left_bits;
        let left = 1u128 << left_bits;
        let stored_right_bits = match table_mode {
            TargetTableMode::Full => right_bits,
            TargetTableMode::NegationFolded => right_bits.saturating_sub(1),
        };
        let right = 1u128 << stored_right_bits;
        let cost = right.saturating_add(2u128.saturating_mul(targets).saturating_mul(left));
        if cost < best_cost {
            best_cost = cost;
            best = left_bits;
        }
    }
    best
}

/// Enumerate every feasible left/right split and its exact structural state
/// counts. Lookup work is a worst-case upper bound because a query may stop at
/// its first witness and some requested abscissas may not lift.
pub fn target_split_frontier(
    sign_bits: usize,
    expected_targets: usize,
    table_mode: TargetTableMode,
) -> Result<Vec<TargetSplitPlan>, SummationRootError> {
    if sign_bits >= u64::BITS as usize || sign_bits >= usize::BITS as usize {
        return Err(SummationRootError::TooManySignBits(sign_bits));
    }
    let selected = target_split_bits(sign_bits, expected_targets, table_mode);
    let target_orientations = 2u128
        .checked_mul(expected_targets.max(1) as u128)
        .ok_or(SummationRootError::SplitArithmeticOverflow)?;
    let mut plans = Vec::with_capacity(sign_bits + 1);
    for left_bits in 0..=sign_bits {
        let right_bits = sign_bits - left_bits;
        let left_states = 1u128 << left_bits;
        let right_signed_states = 1u128 << right_bits;
        let right_enumerated_states = match table_mode {
            TargetTableMode::Full => right_signed_states,
            TargetTableMode::NegationFolded if right_bits == 0 => 1,
            TargetTableMode::NegationFolded => right_signed_states / 2,
        };
        let setup_states = left_states
            .checked_add(right_enumerated_states)
            .ok_or(SummationRootError::SplitArithmeticOverflow)?;
        let max_table_lookups = target_orientations
            .checked_mul(left_states)
            .ok_or(SummationRootError::SplitArithmeticOverflow)?;
        let cold_state_visits_upper_bound = setup_states
            .checked_add(max_table_lookups)
            .ok_or(SummationRootError::SplitArithmeticOverflow)?;
        plans.push(TargetSplitPlan {
            left_bits,
            right_bits,
            left_states,
            right_signed_states,
            right_enumerated_states,
            setup_states,
            max_table_lookups,
            cold_state_visits_upper_bound,
            selected_by_heuristic: left_bits == selected,
        });
    }
    Ok(plans)
}

fn negation_key(curve: &FastCurve, point: Option<Pt>) -> (Option<Pt>, bool) {
    match point {
        Some(point) => {
            let (canonical, negated) = curve.canonical_sign(point);
            (Some(canonical), negated)
        }
        None => (None, false),
    }
}

/// Build target-independent left sums and a right lookup table.
pub fn prepare_target_search(
    curve: &FastCurve,
    points: &[Pt],
    expected_targets: usize,
    max_states: usize,
    config: TargetSearchConfig,
) -> Result<PreparedTargetSearch, SummationRootError> {
    validate_points(curve, points)?;
    let sign_bits = points.len() - 1;
    if sign_bits >= u64::BITS as usize || sign_bits >= usize::BITS as usize {
        return Err(SummationRootError::TooManySignBits(sign_bits));
    }
    let left_bits = config
        .left_bits
        .unwrap_or_else(|| target_split_bits(sign_bits, expected_targets, config.table_mode));
    if left_bits > sign_bits {
        return Err(SummationRootError::InvalidTargetSplit {
            left_bits,
            sign_bits,
        });
    }
    let right_bits = sign_bits - left_bits;
    let left_count = checked_state_count(left_bits, max_states)?;
    let right_signed_count = 1usize << right_bits;
    let right_enumerated_bits = match config.table_mode {
        TargetTableMode::Full => right_bits,
        TargetTableMode::NegationFolded => right_bits.saturating_sub(1),
    };
    let right_enumerated_count = checked_state_count(right_enumerated_bits, max_states)?;
    if left_count.saturating_add(right_enumerated_count) > max_states {
        return Err(SummationRootError::StateLimit {
            requested: left_count.saturating_add(right_enumerated_count),
            limit: max_states,
        });
    }

    let mut left_sums = Vec::new();
    enumerate_gray_into(
        curve,
        Some(points[0]),
        &points[1..1 + left_bits],
        max_states,
        &mut left_sums,
    )?;
    let right_begin = 1 + left_bits;
    let mut right_sums = Vec::new();
    match config.table_mode {
        TargetTableMode::Full => enumerate_gray_into(
            curve,
            None,
            &points[right_begin..],
            max_states,
            &mut right_sums,
        )?,
        TargetTableMode::NegationFolded if right_bits == 0 => {
            enumerate_gray_into(curve, None, &[], max_states, &mut right_sums)?
        }
        TargetTableMode::NegationFolded => enumerate_gray_into(
            curve,
            Some(points[right_begin]),
            &points[right_begin + 1..],
            max_states,
            &mut right_sums,
        )?,
    }
    let mut right_index = HashMap::new();
    right_index
        .try_reserve(right_sums.len())
        .map_err(|_| SummationRootError::AllocationFailed(right_sums.len()))?;
    for (index, &point) in right_sums.iter().enumerate() {
        let gray = index ^ (index >> 1);
        let (sign_mask, key, canonical_negated) = match config.table_mode {
            TargetTableMode::Full => (gray as u64, point, false),
            TargetTableMode::NegationFolded => {
                let sign_mask = if right_bits == 0 {
                    0
                } else {
                    1 | ((gray as u64) << 1)
                };
                let (key, canonical_negated) = negation_key(curve, point);
                (sign_mask, key, canonical_negated)
            }
        };
        right_index.entry(key).or_insert(RightWitness {
            sign_mask,
            canonical_negated,
        });
    }

    Ok(PreparedTargetSearch {
        points: points.to_vec(),
        left_sums,
        right_index,
        table_mode: config.table_mode,
        left_bits,
        right_bits,
        right_signed_count,
        right_enumerated_count,
    })
}

/// Query liftable target x-coordinates without replaying a hit certificate.
pub fn query_prepared_target(
    curve: &FastCurve,
    prepared: &PreparedTargetSearch,
    target_xs: &[u64],
    workspace: &mut SummationRootWorkspace,
) -> Result<TargetQueryResult, SummationRootError> {
    let mut targets = Vec::new();
    for &x in target_xs {
        if let Some(point) = curve.lift_x(x) {
            targets.push((x, point));
        }
    }
    let unliftable_targets = target_xs.len() - targets.len();
    let right_complement = (1u64 << prepared.right_bits).wrapping_sub(1);
    let mut signed_targets_examined = 0usize;
    let mut table_lookups = 0usize;

    for &(target_x, target) in &targets {
        for signed_target in [target, curve.neg(target)] {
            signed_targets_examined += 1;
            workspace.left.clear();
            workspace.right.clear();
            workspace
                .left
                .resize(prepared.left_sums.len(), Some(signed_target));
            workspace.right.extend(
                prepared
                    .left_sums
                    .iter()
                    .map(|point| point.map(|p| curve.neg(p))),
            );
            curve.add_many_batched(&mut workspace.left, &workspace.right, &mut workspace.batch);
            for (left_index, needed) in workspace.left.iter().enumerate() {
                table_lookups += 1;
                let (key, needed_negated) = match prepared.table_mode {
                    TargetTableMode::Full => (*needed, false),
                    TargetTableMode::NegationFolded => negation_key(curve, *needed),
                };
                let Some(&witness) = prepared.right_index.get(&key) else {
                    continue;
                };
                let left_gray = left_index ^ (left_index >> 1);
                let right_mask = match prepared.table_mode {
                    TargetTableMode::Full => witness.sign_mask,
                    TargetTableMode::NegationFolded
                        if needed_negated != witness.canonical_negated =>
                    {
                        witness.sign_mask ^ right_complement
                    }
                    TargetTableMode::NegationFolded => witness.sign_mask,
                };
                let sign_mask = (left_gray as u64) | (right_mask << prepared.left_bits);
                return Ok(TargetQueryResult {
                    target_count: target_xs.len(),
                    liftable_targets: targets.len(),
                    unliftable_targets,
                    matched_target_x: Some(target_x),
                    sign_mask: Some(sign_mask),
                    signed_targets_examined,
                    table_lookups,
                });
            }
        }
    }

    Ok(TargetQueryResult {
        target_count: target_xs.len(),
        liftable_targets: targets.len(),
        unliftable_targets,
        matched_target_x: None,
        sign_mask: None,
        signed_targets_examined,
        table_lookups,
    })
}

/// Replay and validate a target-query certificate outside the lookup clock.
pub fn verify_target_query(
    curve: &FastCurve,
    prepared: &PreparedTargetSearch,
    query: &TargetQueryResult,
) -> Result<Option<CanonicalPoint>, SummationRootError> {
    match (query.matched_target_x, query.sign_mask) {
        (None, None) => Ok(None),
        (Some(target_x), Some(sign_mask)) => {
            let sum = one_root(curve, &prepared.points, sign_mask)?;
            if sum.is_some_and(|point| point.x == target_x) {
                Ok(sum)
            } else {
                Err(SummationRootError::InvalidTargetCertificate)
            }
        }
        _ => Err(SummationRootError::InvalidTargetCertificate),
    }
}

/// Search liftable target x-coordinates without materializing every root.
/// A hit returns a replayed sign-mask certificate.
pub fn find_target_root_with_config(
    curve: &FastCurve,
    points: &[Pt],
    target_xs: &[u64],
    max_states: usize,
    config: TargetSearchConfig,
    workspace: &mut SummationRootWorkspace,
) -> Result<TargetSearchResult, SummationRootError> {
    let prepared = prepare_target_search(curve, points, target_xs.len(), max_states, config)?;
    let query = query_prepared_target(curve, &prepared, target_xs, workspace)?;
    let sum = verify_target_query(curve, &prepared, &query)?;
    Ok(TargetSearchResult {
        target_count: query.target_count,
        liftable_targets: query.liftable_targets,
        unliftable_targets: query.unliftable_targets,
        left_count: prepared.left_count(),
        right_signed_count: prepared.right_signed_count(),
        right_count: prepared.right_enumerated_count(),
        matched_target_x: query.matched_target_x,
        sign_mask: query.sign_mask,
        sum,
    })
}

/// Backward-compatible production search: negation-folded table and automatic
/// split selection.
pub fn find_target_root(
    curve: &FastCurve,
    points: &[Pt],
    target_xs: &[u64],
    max_states: usize,
    workspace: &mut SummationRootWorkspace,
) -> Result<TargetSearchResult, SummationRootError> {
    find_target_root_with_config(
        curve,
        points,
        target_xs,
        max_states,
        TargetSearchConfig::default(),
        workspace,
    )
}

fn trim(poly: &mut Vec<u64>) {
    while poly.len() > 1 && poly.last() == Some(&0) {
        poly.pop();
    }
    if poly.is_empty() {
        poly.push(0);
    }
}

fn poly_is_zero(poly: &[u64]) -> bool {
    poly.len() == 1 && poly[0] == 0
}

fn poly_add(f: &Fp64, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0; a.len().max(b.len())];
    for (index, value) in out.iter_mut().enumerate() {
        *value = f.add(
            a.get(index).copied().unwrap_or(0),
            b.get(index).copied().unwrap_or(0),
        );
    }
    trim(&mut out);
    out
}

fn poly_sub(f: &Fp64, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0; a.len().max(b.len())];
    for (index, value) in out.iter_mut().enumerate() {
        *value = f.sub(
            a.get(index).copied().unwrap_or(0),
            b.get(index).copied().unwrap_or(0),
        );
    }
    trim(&mut out);
    out
}

fn poly_mul_quadratic(f: &Fp64, a: &[u64], b: &[u64]) -> Vec<u64> {
    if poly_is_zero(a) || poly_is_zero(b) {
        return vec![0];
    }
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &left) in a.iter().enumerate() {
        for (j, &right) in b.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(left, right));
        }
    }
    trim(&mut out);
    out
}

const KARATSUBA_THRESHOLD: usize = 32;

fn poly_slice(poly: &[u64], begin: usize, end: usize) -> Vec<u64> {
    if begin >= poly.len() || begin >= end {
        return vec![0];
    }
    let mut out = poly[begin..end.min(poly.len())].to_vec();
    trim(&mut out);
    out
}

fn accumulate_shifted(f: &Fp64, out: &mut Vec<u64>, input: &[u64], shift: usize) {
    if poly_is_zero(input) {
        return;
    }
    out.resize(out.len().max(input.len() + shift), 0);
    for (index, &value) in input.iter().enumerate() {
        out[index + shift] = f.add(out[index + shift], value);
    }
}

fn poly_mul_fast(f: &Fp64, a: &[u64], b: &[u64]) -> Vec<u64> {
    if poly_is_zero(a) || poly_is_zero(b) {
        return vec![0];
    }
    let small = a.len().min(b.len());
    let large = a.len().max(b.len());
    if small <= KARATSUBA_THRESHOLD || large > 2 * small {
        return poly_mul_quadratic(f, a, b);
    }
    let split = large / 2;
    let a0 = poly_slice(a, 0, split);
    let a1 = poly_slice(a, split, a.len());
    let b0 = poly_slice(b, 0, split);
    let b1 = poly_slice(b, split, b.len());
    if poly_is_zero(&a1) || poly_is_zero(&b1) {
        return poly_mul_quadratic(f, a, b);
    }
    let z0 = poly_mul_fast(f, &a0, &b0);
    let z2 = poly_mul_fast(f, &a1, &b1);
    let z1 = poly_mul_fast(f, &poly_add(f, &a0, &a1), &poly_add(f, &b0, &b1));
    let z1 = poly_sub(f, &poly_sub(f, &z1, &z0), &z2);
    let mut out = vec![0; a.len() + b.len() - 1];
    accumulate_shifted(f, &mut out, &z0, 0);
    accumulate_shifted(f, &mut out, &z1, split);
    accumulate_shifted(f, &mut out, &z2, 2 * split);
    trim(&mut out);
    out
}

fn coefficients_quadratic(f: &Fp64, roots: &[u64]) -> Vec<u64> {
    let mut out = vec![f.one];
    for &root in roots {
        out.push(0);
        for index in (1..out.len()).rev() {
            out[index] = f.sub(out[index - 1], f.mul(root, out[index]));
        }
        out[0] = f.neg(f.mul(root, out[0]));
    }
    out
}

fn coefficients_product_tree(f: &Fp64, roots: &[u64]) -> Vec<u64> {
    if roots.is_empty() {
        return vec![f.one];
    }
    let mut level: Vec<Vec<u64>> = roots.iter().map(|&root| vec![f.neg(root), f.one]).collect();
    while level.len() > 1 {
        let mut next = Vec::with_capacity(level.len().div_ceil(2));
        let mut pairs = level.chunks_exact(2);
        for pair in &mut pairs {
            next.push(poly_mul_fast(f, &pair[0], &pair[1]));
        }
        if let Some(last) = pairs.remainder().first() {
            next.push(last.clone());
        }
        level = next;
    }
    level.pop().expect("non-empty product tree")
}

/// Materialize the monic polynomial with the supplied canonical finite roots.
/// Coefficients are returned canonical and low degree first.
pub fn coefficients_from_roots(
    curve: &FastCurve,
    roots_canonical: &[u64],
    method: CoefficientMethod,
) -> Vec<u64> {
    let roots: Vec<u64> = roots_canonical
        .iter()
        .map(|&root| curve.f.to_mont(root))
        .collect();
    let selected = method.resolved(roots.len());
    let montgomery = match selected {
        CoefficientMethod::Auto => unreachable!("resolved above"),
        CoefficientMethod::Quadratic => coefficients_quadratic(&curve.f, &roots),
        CoefficientMethod::ProductTree => coefficients_product_tree(&curve.f, &roots),
    };
    montgomery
        .into_iter()
        .map(|coefficient| curve.f.from_mont(coefficient))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::semaev_prime_poly;

    fn curve() -> FastCurve {
        FastCurve::for_arithmetic("summation-roots-test", 1009, 2, 3)
    }

    fn points(curve: &FastCurve, count: usize) -> Vec<Pt> {
        (0..curve.f.p)
            .filter_map(|x| curve.lift_x(x))
            .take(count)
            .collect()
    }

    fn naive(curve: &FastCurve, points: &[Pt]) -> SummationRootSet {
        let mut out = SummationRootSet::default();
        for mask in 0..(1usize << (points.len() - 1)) {
            match one_root(curve, points, mask as u64).unwrap() {
                Some(point) => out.finite_x.push(point.x),
                None => out.infinity_multiplicity += 1,
            }
        }
        out.sort_finite();
        out
    }

    #[test]
    fn batched_tree_matches_naive_signed_sums_and_s3() {
        let curve = curve();
        let all = points(&curve, 7);
        for count in 1..=7 {
            let mut got = all_roots(&curve, &all[..count], 1 << 12).unwrap();
            got.sort_finite();
            assert_eq!(got, naive(&curve, &all[..count]), "point count {count}");
        }
        let mut roots = all_roots(&curve, &all[..2], 4).unwrap();
        roots.sort_finite();
        let reference = semaev_prime_poly::Curve::new(1009, 2, 3);
        let x0 = curve.canonical(all[0]).0;
        let x1 = curve.canonical(all[1]).0;
        for root in roots.finite_x {
            assert_eq!(reference.s3(x0, x1, root), 0);
        }
    }

    #[test]
    fn infinity_and_multiplicity_are_preserved() {
        let curve = curve();
        let point = points(&curve, 1)[0];
        let roots = all_roots(&curve, &[point, point], 2).unwrap();
        assert_eq!(roots.infinity_multiplicity, 1);
        assert_eq!(roots.finite_x.len(), 1);
        let repeated = all_roots(&curve, &[point, point, point], 4).unwrap();
        assert_eq!(repeated.finite_x.len() + repeated.infinity_multiplicity, 4);
    }

    #[test]
    fn one_root_masks_and_target_certificates_replay() {
        let curve = curve();
        let points = points(&curve, 6);
        let roots = all_roots(&curve, &points, 64).unwrap();
        for mask in 0..(1u64 << (points.len() - 1)) {
            let root = one_root(&curve, &points, mask).unwrap();
            match root {
                Some(point) => assert!(roots.finite_x.contains(&point.x)),
                None => assert!(roots.infinity_multiplicity > 0),
            }
        }
        let hit = one_root(&curve, &points, 9).unwrap().unwrap();
        let mut workspace = SummationRootWorkspace::default();
        let result = find_target_root(&curve, &points, &[hit.x], 64, &mut workspace).unwrap();
        assert!(result.found());
        let replay = one_root(&curve, &points, result.sign_mask.unwrap())
            .unwrap()
            .unwrap();
        assert_eq!(replay.x, hit.x);
        assert_eq!(result.sum.unwrap().x, hit.x);
    }

    #[test]
    fn target_miss_and_unliftable_target_are_exact() {
        let curve = curve();
        let points = points(&curve, 4);
        let mut roots = all_roots(&curve, &points, 16).unwrap();
        roots.sort_finite();
        let miss = (0..curve.f.p)
            .find(|&x| curve.lift_x(x).is_some() && roots.finite_x.binary_search(&x).is_err())
            .unwrap();
        let unliftable = (0..curve.f.p).find(|&x| curve.lift_x(x).is_none()).unwrap();
        let mut workspace = SummationRootWorkspace::default();
        let result =
            find_target_root(&curve, &points, &[miss, unliftable], 32, &mut workspace).unwrap();
        assert!(!result.found());
        assert_eq!(result.liftable_targets, 1);
        assert_eq!(result.unliftable_targets, 1);
        assert_eq!(result.right_signed_count, 2 * result.right_count);
    }

    #[test]
    fn target_negation_fold_replays_hits_and_infinity_orientation() {
        let curve = curve();
        let points = points(&curve, 7);
        let mut roots = all_roots(&curve, &points, 64).unwrap();
        roots.sort_finite();
        roots.finite_x.dedup();
        let mut workspace = SummationRootWorkspace::default();
        for target_x in roots.finite_x {
            let result =
                find_target_root(&curve, &points, &[target_x], 64, &mut workspace).unwrap();
            assert!(result.found(), "target x={target_x}");
            assert_eq!(result.right_signed_count, 2 * result.right_count);
            let replay = one_root(&curve, &points, result.sign_mask.unwrap())
                .unwrap()
                .unwrap();
            assert_eq!(replay.x, target_x);
        }

        let point = points[0];
        let target_x = curve.canonical(point).0;
        let degenerate = [point, points[1], points[1]];
        let result = find_target_root(&curve, &degenerate, &[target_x], 8, &mut workspace).unwrap();
        assert!(result.found());
        assert_eq!(result.right_signed_count, 2 * result.right_count);
        assert_eq!(
            one_root(&curve, &degenerate, result.sign_mask.unwrap())
                .unwrap()
                .unwrap()
                .x,
            target_x
        );
    }

    #[test]
    fn full_and_folded_tables_match_for_every_split() {
        let curve = curve();
        let points = points(&curve, 6);
        let mut roots = all_roots(&curve, &points, 64).unwrap();
        roots.sort_finite();
        roots.finite_x.dedup();
        let miss = (0..curve.f.p)
            .find(|&x| curve.lift_x(x).is_some() && roots.finite_x.binary_search(&x).is_err())
            .unwrap();
        let mut workspace = SummationRootWorkspace::default();

        for left_bits in 0..points.len() {
            let full = prepare_target_search(
                &curve,
                &points,
                1,
                64,
                TargetSearchConfig {
                    table_mode: TargetTableMode::Full,
                    left_bits: Some(left_bits),
                },
            )
            .unwrap();
            let folded = prepare_target_search(
                &curve,
                &points,
                1,
                64,
                TargetSearchConfig {
                    table_mode: TargetTableMode::NegationFolded,
                    left_bits: Some(left_bits),
                },
            )
            .unwrap();
            assert_eq!(full.left_count(), 1 << left_bits);
            assert_eq!(full.right_signed_count(), 1 << full.right_bits());
            assert_eq!(full.right_enumerated_count(), full.right_signed_count());
            assert_eq!(
                folded.right_enumerated_count(),
                if folded.right_bits() == 0 {
                    1
                } else {
                    folded.right_signed_count() / 2
                }
            );
            assert!(full.right_unique_count() <= full.right_enumerated_count());
            assert!(folded.right_unique_count() <= folded.right_enumerated_count());

            for &target_x in roots.finite_x.iter().chain(std::iter::once(&miss)) {
                let full_query =
                    query_prepared_target(&curve, &full, &[target_x], &mut workspace).unwrap();
                let folded_query =
                    query_prepared_target(&curve, &folded, &[target_x], &mut workspace).unwrap();
                assert_eq!(full_query.found(), folded_query.found());
                assert_eq!(full_query.found(), target_x != miss);
                let full_sum = verify_target_query(&curve, &full, &full_query).unwrap();
                let folded_sum = verify_target_query(&curve, &folded, &folded_query).unwrap();
                assert_eq!(full_sum.map(|sum| sum.x), folded_sum.map(|sum| sum.x));
            }
        }
    }

    #[test]
    fn folded_layout_has_a_strict_state_cap_advantage() {
        let curve = curve();
        let points = points(&curve, 7);
        let full = prepare_target_search(
            &curve,
            &points,
            1,
            33,
            TargetSearchConfig {
                table_mode: TargetTableMode::Full,
                left_bits: Some(0),
            },
        );
        assert!(matches!(full, Err(SummationRootError::StateLimit { .. })));
        let folded = prepare_target_search(
            &curve,
            &points,
            1,
            33,
            TargetSearchConfig {
                table_mode: TargetTableMode::NegationFolded,
                left_bits: Some(0),
            },
        )
        .unwrap();
        assert_eq!(folded.left_count(), 1);
        assert_eq!(folded.right_signed_count(), 64);
        assert_eq!(folded.right_enumerated_count(), 32);
        assert!(matches!(
            prepare_target_search(
                &curve,
                &points,
                1,
                128,
                TargetSearchConfig {
                    table_mode: TargetTableMode::Full,
                    left_bits: Some(points.len()),
                }
            ),
            Err(SummationRootError::InvalidTargetSplit { .. })
        ));
    }

    #[test]
    fn auxiliary_chain_and_fixed_prefix_shapes_charge_every_branch() {
        assert!(matches!(
            auxiliary_chain_shape(1),
            Err(SummationRootError::InvalidSummandCount(1))
        ));
        assert!(matches!(
            auxiliary_chain_shape(usize::BITS as usize + 1),
            Err(SummationRootError::SplitArithmeticOverflow)
        ));
        let direct = auxiliary_chain_shape(4).unwrap();
        assert_eq!(direct.direct_per_variable_degree, 8);
        assert_eq!(direct.auxiliary_variables, 2);
        assert_eq!(direct.s3_constraints, 3);
        assert_eq!(direct.chained_per_variable_degree, 2);

        let one_fixed = variable_split_shape(4, 1, 116).unwrap();
        assert_eq!(one_fixed.branches, 116);
        assert_eq!(one_fixed.remaining_variables, 3);
        assert_eq!(one_fixed.remaining_auxiliary_variables, 1);
        assert_eq!(one_fixed.remaining_s3_constraints, 2);

        let two_fixed = variable_split_shape(4, 2, 116).unwrap();
        assert_eq!(two_fixed.branches, 13_456);
        assert_eq!(two_fixed.remaining_variables, 2);
        assert_eq!(two_fixed.remaining_auxiliary_variables, 0);
        assert_eq!(two_fixed.remaining_s3_constraints, 1);
        assert!(matches!(
            variable_split_shape(4, 3, 116),
            Err(SummationRootError::InvalidVariableSplit { .. })
        ));
    }

    #[test]
    fn canonical_prefix_batch_plan_prices_quotient_and_amortized_setup() {
        let three = canonical_prefix_batch_plan(3, 58, 8, 64).unwrap();
        assert_eq!(three.canonical_prefixes, 116);
        assert_eq!(three.pair_index_setup_pairs, 3_364);
        assert_eq!(three.prefix_setup_group_additions, 0);
        assert_eq!(three.prefix_setup_batches, 0);
        assert_eq!(three.exhaustive_residual_candidates, 928);
        assert_eq!(three.exhaustive_residual_batches, 16);
        assert_eq!(three.warm_group_additions_per_target, 116);
        assert_eq!(three.exhaustive_cold_group_additions, 4_292);

        let four = canonical_prefix_batch_plan(4, 58, 8, 64).unwrap();
        assert_eq!(four.canonical_prefixes, 6_728);
        assert_eq!(four.canonical_prefixes * 2, 13_456);
        assert_eq!(four.pair_index_setup_pairs, 3_364);
        assert_eq!(four.prefix_setup_group_additions, 6_728);
        assert_eq!(four.prefix_setup_batches, 106);
        assert_eq!(four.exhaustive_residual_candidates, 53_824);
        assert_eq!(four.exhaustive_residual_batches, 848);
        assert_eq!(four.warm_group_additions_per_target, 6_728);
        assert_eq!(four.exhaustive_cold_group_additions, 63_916);

        let one_target = canonical_prefix_batch_plan(4, 58, 1, 64).unwrap();
        assert_eq!(one_target.exhaustive_cold_group_additions, 16_820);
        assert_eq!(
            four.exhaustive_cold_group_additions - one_target.exhaustive_cold_group_additions,
            7 * four.warm_group_additions_per_target
        );
        assert!(matches!(
            canonical_prefix_batch_plan(5, 58, 8, 64),
            Err(SummationRootError::InvalidPrefixBatchPlan { .. })
        ));
        assert!(matches!(
            canonical_prefix_batch_plan(4, 58, 8, 0),
            Err(SummationRootError::InvalidPrefixBatchPlan { .. })
        ));
    }

    #[test]
    fn target_split_frontier_matches_preparation_heuristic_and_exact_counts() {
        let curve = curve();
        let points = points(&curve, 6);
        let sign_bits = points.len() - 1;
        for table_mode in [TargetTableMode::Full, TargetTableMode::NegationFolded] {
            let plans = target_split_frontier(sign_bits, 8, table_mode).unwrap();
            assert_eq!(plans.len(), sign_bits + 1);
            assert_eq!(
                plans
                    .iter()
                    .filter(|plan| plan.selected_by_heuristic)
                    .count(),
                1
            );
            for plan in &plans {
                assert_eq!(plan.left_states, 1u128 << plan.left_bits);
                assert_eq!(plan.right_signed_states, 1u128 << plan.right_bits);
                assert_eq!(
                    plan.setup_states,
                    plan.left_states + plan.right_enumerated_states
                );
                assert_eq!(plan.max_table_lookups, 16 * plan.left_states);
                assert_eq!(
                    plan.cold_state_visits_upper_bound,
                    plan.setup_states + plan.max_table_lookups
                );
            }
            let selected = plans
                .iter()
                .find(|plan| plan.selected_by_heuristic)
                .unwrap();
            // The production heuristic (`target_split_bits`) minimises
            // table + lookup cost and never consults `max_states`, so the
            // caller's cap must cover the whole split frontier: in Full mode
            // it picks `left_bits = 0`, which needs `1 + (1 << sign_bits)`
            // states. `1 << (sign_bits + 1)` is the cap the sibling
            // `full_and_folded_tables_match_for_every_split` uses.
            let prepared = prepare_target_search(
                &curve,
                &points,
                8,
                1 << (sign_bits + 1),
                TargetSearchConfig {
                    table_mode,
                    left_bits: None,
                },
            )
            .unwrap();
            assert_eq!(prepared.left_bits(), selected.left_bits);
            assert_eq!(prepared.right_bits(), selected.right_bits);
            assert_eq!(prepared.left_count() as u128, selected.left_states);
            assert_eq!(
                prepared.right_enumerated_count() as u128,
                selected.right_enumerated_states
            );
        }
    }

    #[test]
    fn coefficient_builders_match_and_roots_evaluate_to_zero() {
        let curve = curve();
        for count in [0, 1, 2, 3, 7, 31, 32, 127, 256] {
            let roots: Vec<u64> = (0..count).map(|i| (i as u64 * 17) % 1009).collect();
            let quadratic = coefficients_from_roots(&curve, &roots, CoefficientMethod::Quadratic);
            let product = coefficients_from_roots(&curve, &roots, CoefficientMethod::ProductTree);
            let automatic = coefficients_from_roots(&curve, &roots, CoefficientMethod::Auto);
            assert_eq!(quadratic, product, "root count {count}");
            assert_eq!(quadratic, automatic, "auto root count {count}");
            for &root in &roots {
                let value = quadratic.iter().rev().fold(0u64, |acc, &coefficient| {
                    ((acc as u128 * root as u128 + coefficient as u128) % 1009) as u64
                });
                assert_eq!(value, 0, "root {root}, count {count}");
            }
        }
    }

    #[test]
    fn bounds_and_invalid_inputs_are_rejected() {
        let curve = curve();
        let points = points(&curve, 4);
        assert!(matches!(
            all_roots(&curve, &points, 2),
            Err(SummationRootError::StateLimit { .. })
        ));
        assert!(matches!(
            one_root(&curve, &points, 1 << 3),
            Err(SummationRootError::SignMaskOutOfRange { .. })
        ));
        assert!(matches!(
            lift_input_xs(&curve, &[]),
            Err(SummationRootError::NoInputPoints)
        ));
    }
}
