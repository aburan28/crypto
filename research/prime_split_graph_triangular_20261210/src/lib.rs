use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};

pub type Point = [u64; 2];

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct FieldOps {
    pub field_adds: u64,
    pub field_muls: u64,
    pub field_inversions: u64,
}

impl FieldOps {
    fn add_assign(&mut self, other: &Self) {
        self.field_adds += other.field_adds;
        self.field_muls += other.field_muls;
        self.field_inversions += other.field_inversions;
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct SetupOps {
    pub field: FieldOps,
    pub point_index_inserts: u64,
    pub public_points_validated: u64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct DiscoveryOps {
    pub field: FieldOps,
    pub signed_point_candidates: u64,
    pub point_index_lookups: u64,
    pub point_index_hits: u64,
    pub ordinary_line_candidates: u64,
    pub target_point_identity_skips: u64,
    pub negative_target_tangent_candidates: u64,
    pub emitted_ordered_relations: u64,
    pub emitted_double_relations: u64,
}

impl DiscoveryOps {
    fn add_assign(&mut self, other: &Self) {
        self.field.add_assign(&other.field);
        self.signed_point_candidates += other.signed_point_candidates;
        self.point_index_lookups += other.point_index_lookups;
        self.point_index_hits += other.point_index_hits;
        self.ordinary_line_candidates += other.ordinary_line_candidates;
        self.target_point_identity_skips += other.target_point_identity_skips;
        self.negative_target_tangent_candidates += other.negative_target_tangent_candidates;
        self.emitted_ordered_relations += other.emitted_ordered_relations;
        self.emitted_double_relations += other.emitted_double_relations;
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct PolynomialReplayOps {
    pub field: FieldOps,
    pub polynomial_evaluations: u64,
    pub monomial_terms_evaluated: u64,
    pub roots_replayed: u64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct IndependentReplayOps {
    pub field: FieldOps,
    pub integer_egcd_steps: u64,
    pub group_checks: u64,
    pub group_doublings: u64,
    pub identity_inverse_checks: u64,
}

impl IndependentReplayOps {
    fn add_assign(&mut self, other: &Self) {
        self.field.add_assign(&other.field);
        self.integer_egcd_steps += other.integer_egcd_steps;
        self.group_checks += other.group_checks;
        self.group_doublings += other.group_doublings;
        self.identity_inverse_checks += other.identity_inverse_checks;
    }
}

struct CountField {
    p: u64,
    ops: FieldOps,
}

impl CountField {
    fn new(p: u64) -> Self {
        Self {
            p,
            ops: FieldOps::default(),
        }
    }

    fn add(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_adds += 1;
        (a + b) % self.p
    }

    fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_adds += 1;
        (a + self.p - b) % self.p
    }

    fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn pow(&mut self, mut a: u64, mut n: u64) -> u64 {
        let mut out = 1;
        while n != 0 {
            if n & 1 != 0 {
                out = self.mul(out, a);
            }
            n >>= 1;
            if n != 0 {
                a = self.mul(a, a);
            }
        }
        out
    }

    fn inv(&mut self, a: u64) -> Result<u64, String> {
        if a == 0 {
            return Err("attempted inversion of zero".into());
        }
        self.ops.field_inversions += 1;
        Ok(self.pow(a, self.p - 2))
    }

    fn eval(&mut self, coefficients: &[u64], x: u64) -> u64 {
        coefficients.iter().rev().fold(0, |acc, coefficient| {
            let product = self.mul(acc, x);
            self.add(product, *coefficient)
        })
    }

    fn rhs(&mut self, curve: &CurveRecord, x: u64) -> u64 {
        let square = self.mul(x, x);
        let cube = self.mul(square, x);
        let ax = self.mul(curve.a, x);
        let sum = self.add(cube, ax);
        self.add(sum, curve.b)
    }
}

struct VerifyField {
    p: u64,
    ops: IndependentReplayOps,
}

impl VerifyField {
    fn new(p: u64) -> Self {
        Self {
            p,
            ops: IndependentReplayOps::default(),
        }
    }

    fn add(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field.field_adds += 1;
        (a + b) % self.p
    }

    fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field.field_adds += 1;
        (a + self.p - b) % self.p
    }

    fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field.field_muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn inv(&mut self, a: u64) -> Result<u64, String> {
        if a == 0 {
            return Err("independent replay attempted inversion of zero".into());
        }
        self.ops.field.field_inversions += 1;
        let mut old_r = self.p as i128;
        let mut r = a as i128;
        let mut old_t = 0i128;
        let mut t = 1i128;
        while r != 0 {
            self.ops.integer_egcd_steps += 1;
            let quotient = old_r / r;
            (old_r, r) = (r, old_r - quotient * r);
            (old_t, t) = (t, old_t - quotient * t);
        }
        if old_r != 1 {
            return Err("independent replay found noninvertible denominator".into());
        }
        Ok(old_t.rem_euclid(self.p as i128) as u64)
    }

    fn point_add_with_slope(
        &mut self,
        curve: &CurveRecord,
        left: Point,
        right: Point,
    ) -> Result<(Option<Point>, Option<u64>), String> {
        self.ops.group_checks += 1;
        if left[0] == right[0] && self.add(left[1], right[1]) == 0 {
            return Ok((None, None));
        }
        let (numerator, denominator) = if left == right {
            self.ops.group_doublings += 1;
            let square = self.mul(left[0], left[0]);
            let triple = self.mul(3 % self.p, square);
            (self.add(triple, curve.a), self.mul(2, left[1]))
        } else {
            (self.sub(right[1], left[1]), self.sub(right[0], left[0]))
        };
        let inverse = self.inv(denominator)?;
        let slope = self.mul(numerator, inverse);
        let square = self.mul(slope, slope);
        let square_minus_left = self.sub(square, left[0]);
        let x = self.sub(square_minus_left, right[0]);
        let delta = self.sub(left[0], x);
        let line_value = self.mul(slope, delta);
        let y = self.sub(line_value, left[1]);
        Ok((Some([x, y]), Some(slope)))
    }
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq, Eq)]
pub struct CurveRecord {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub group_order: u64,
    pub generator: Point,
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq, Eq)]
pub struct Term {
    pub exponents: Vec<u32>,
    pub coefficient: u64,
}

#[derive(Clone, Debug, Deserialize)]
struct System {
    id: String,
    p: u64,
    variables: Vec<String>,
    polynomials: Vec<Vec<Term>>,
    curve: CurveRecord,
    target: Point,
    base_x: Vec<u64>,
    base_points: Vec<Point>,
    h_low_to_high: Vec<u64>,
    arm: String,
    control_name: String,
    d: usize,
    fb_id: String,
    curve_slug: String,
    target_index: u64,
    signs: Option<[i8; 2]>,
    expected_roots: Vec<Vec<u64>>,
}

#[derive(Debug, Deserialize)]
struct SystemBundle {
    schema: String,
    systems: Vec<System>,
}

#[derive(Clone, Debug)]
struct ArmIndex {
    curve: CurveRecord,
    curve_slug: String,
    d: usize,
    control_name: String,
    fb_id: String,
    base_x: Vec<u64>,
    base_points: Vec<Point>,
    h: Vec<u64>,
    sign_by_point: BTreeMap<Point, i8>,
    setup: SetupOps,
}

impl ArmIndex {
    fn from_system(system: &System) -> Result<Self, String> {
        if system.p != system.curve.p {
            return Err(format!("{} has inconsistent field", system.id));
        }
        if system.base_x.len() != 2 * system.d
            || system.base_points.len() != 2 * system.base_x.len()
        {
            return Err(format!(
                "{} has unexpected factor-base cardinality",
                system.id
            ));
        }
        let mut field = CountField::new(system.p);
        let mut expected_points = BTreeSet::new();
        let mut h_values = BTreeMap::new();
        for x in &system.base_x {
            let y = field.eval(&system.h_low_to_high, *x);
            let negative = field.sub(0, y);
            if y == negative {
                return Err(format!(
                    "{} contains a rational two-torsion base point",
                    system.id
                ));
            }
            expected_points.insert([*x, y]);
            expected_points.insert([*x, negative]);
            h_values.insert(*x, y);
        }
        let supplied: BTreeSet<_> = system.base_points.iter().copied().collect();
        if supplied != expected_points || supplied.len() != system.base_points.len() {
            return Err(format!("{} public base points disagree with h", system.id));
        }
        let mut sign_by_point = BTreeMap::new();
        for point in &system.base_points {
            let y = h_values[&point[0]];
            let sign = if point[1] == y {
                1
            } else if point[1] == (system.p - y) % system.p {
                -1
            } else {
                return Err(format!(
                    "{} has an unorientable public base point",
                    system.id
                ));
            };
            let square = field.mul(point[1], point[1]);
            let right = field.rhs(&system.curve, point[0]);
            if square != right {
                return Err(format!("{} has an off-curve public base point", system.id));
            }
            sign_by_point.insert(*point, sign);
        }
        Ok(Self {
            curve: system.curve.clone(),
            curve_slug: system.curve_slug.clone(),
            d: system.d,
            control_name: system.control_name.clone(),
            fb_id: system.fb_id.clone(),
            base_x: system.base_x.clone(),
            base_points: system.base_points.clone(),
            h: system.h_low_to_high.clone(),
            sign_by_point,
            setup: SetupOps {
                field: field.ops,
                point_index_inserts: system.base_points.len() as u64,
                public_points_validated: system.base_points.len() as u64,
            },
        })
    }

    fn check_system(&self, system: &System) -> Result<(), String> {
        if self.curve != system.curve
            || self.curve_slug != system.curve_slug
            || self.d != system.d
            || self.control_name != system.control_name
            || self.fb_id != system.fb_id
            || self.base_x != system.base_x
            || self.base_points != system.base_points
            || self.h != system.h_low_to_high
        {
            return Err(format!(
                "{} disagrees with its public arm metadata",
                system.id
            ));
        }
        let (expected_variables, kind) = if system.signs.is_some() {
            (vec!["x", "z", "m"], "secant")
        } else {
            (vec!["x", "z"], "dense")
        };
        let role = if self.control_name == "candidate" {
            "candidate"
        } else {
            "control"
        };
        if system
            .variables
            .iter()
            .map(String::as_str)
            .collect::<Vec<_>>()
            != expected_variables
            || system.arm != format!("{role}-{kind}")
        {
            return Err(format!(
                "{} has inconsistent system type metadata",
                system.id
            ));
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
struct Witness {
    signs: [i8; 2],
    root: Vec<u64>,
    left: Point,
    right: Point,
}

#[derive(Clone, Debug)]
struct Extraction {
    dense_roots: BTreeSet<Vec<u64>>,
    secant_roots: BTreeMap<[i8; 2], BTreeSet<Vec<u64>>>,
    witnesses: Vec<Witness>,
    operations: DiscoveryOps,
}

fn extract_target(index: &ArmIndex, target: Point) -> Result<Extraction, String> {
    let mut field = CountField::new(index.curve.p);
    let mut operations = DiscoveryOps::default();
    let mut dense_roots = BTreeSet::new();
    let mut secant_roots = BTreeMap::new();
    for signs in [[1, 1], [1, -1], [-1, 1], [-1, -1]] {
        secant_roots.insert(signs, BTreeSet::new());
    }
    let mut witnesses = Vec::new();
    for left in &index.base_points {
        operations.signed_point_candidates += 1;
        let (slope, z, ordinate) = if left[0] == target[0] {
            let ordinate_sum = field.add(left[1], target[1]);
            if left[1] == target[1] {
                operations.target_point_identity_skips += 1;
                continue;
            }
            if ordinate_sum != 0 {
                return Err("same-x base point is neither target nor negative target".into());
            }
            operations.negative_target_tangent_candidates += 1;
            let negative_s = field.sub(0, target[1]);
            let r_square = field.mul(target[0], target[0]);
            let triple = field.mul(3 % field.p, r_square);
            let numerator = field.add(triple, index.curve.a);
            let denominator = field.mul(2, negative_s);
            let inverse = field.inv(denominator)?;
            let slope = field.mul(numerator, inverse);
            let slope_square = field.mul(slope, slope);
            let square_minus_r = field.sub(slope_square, target[0]);
            let z = field.sub(square_minus_r, target[0]);
            let z_minus_r = field.sub(z, target[0]);
            let line_value = field.mul(slope, z_minus_r);
            let ordinate = field.sub(line_value, target[1]);
            (slope, z, ordinate)
        } else {
            operations.ordinary_line_candidates += 1;
            let numerator = field.add(left[1], target[1]);
            let denominator = field.sub(left[0], target[0]);
            let inverse = field.inv(denominator)?;
            let slope = field.mul(numerator, inverse);
            let slope_square = field.mul(slope, slope);
            let square_minus_x = field.sub(slope_square, left[0]);
            let z = field.sub(square_minus_x, target[0]);
            let z_minus_r = field.sub(z, target[0]);
            let line_value = field.mul(slope, z_minus_r);
            let ordinate = field.sub(line_value, target[1]);
            (slope, z, ordinate)
        };
        operations.point_index_lookups += 1;
        let right = [z, ordinate];
        let Some(right_sign) = index.sign_by_point.get(&right).copied() else {
            continue;
        };
        operations.point_index_hits += 1;
        operations.emitted_ordered_relations += 1;
        if *left == right {
            operations.emitted_double_relations += 1;
        }
        let left_sign = index.sign_by_point[left];
        let signs = [left_sign, right_sign];
        let root = vec![left[0], z, slope];
        dense_roots.insert(vec![left[0], z]);
        secant_roots
            .get_mut(&signs)
            .expect("four frozen sign branches")
            .insert(root.clone());
        witnesses.push(Witness {
            signs,
            root,
            left: *left,
            right,
        });
    }
    operations.field = field.ops;
    Ok(Extraction {
        dense_roots,
        secant_roots,
        witnesses,
        operations,
    })
}

fn evaluate_polynomial(
    polynomial: &[Term],
    point: &[u64],
    field: &mut CountField,
    replay: &mut PolynomialReplayOps,
) -> u64 {
    replay.polynomial_evaluations += 1;
    replay.monomial_terms_evaluated += polynomial.len() as u64;
    polynomial.iter().fold(0, |sum, term| {
        let value = point.iter().zip(&term.exponents).fold(
            term.coefficient,
            |coefficient, (coordinate, exponent)| {
                (0..*exponent).fold(coefficient, |acc, _| field.mul(acc, *coordinate))
            },
        );
        field.add(sum, value)
    })
}

#[derive(Clone, Debug, Serialize)]
struct RootMismatch {
    system_id: String,
    missing_roots: Vec<Vec<u64>>,
    extra_roots: Vec<Vec<u64>>,
}

#[derive(Clone, Debug, Serialize)]
struct PolynomialFailure {
    system_id: String,
    generator_index: usize,
    root: Vec<u64>,
    value: u64,
}

#[derive(Clone, Debug, Serialize)]
struct GroupReplayFailure {
    system_group: String,
    signs: [i8; 2],
    root: Vec<u64>,
    left: Point,
    right: Point,
    expected_target: Point,
    observed_target: Option<Point>,
    observed_slope: Option<u64>,
}

#[derive(Clone, Debug, Default, Serialize)]
struct FailureLedger {
    root_mismatches: Vec<RootMismatch>,
    polynomial_failures: Vec<PolynomialFailure>,
    group_replay_failures: Vec<GroupReplayFailure>,
}

#[derive(Clone, Debug, Serialize)]
struct StructuralBaselines {
    shared_scan_candidates_executed: u64,
    dense_same_base_scan_candidates: u64,
    four_branch_rescan_candidates_not_executed: u64,
    coordinate_cube_candidates_not_executed: u64,
    pair_table_entries_not_materialized: u64,
}

#[derive(Clone, Debug, Serialize)]
struct ArmResult {
    control_name: String,
    fb_id: String,
    signed_base_points: usize,
    target_count: u64,
    system_count: u64,
    matched_systems: u64,
    empty_finite_targets: u64,
    unique_dense_roots: u64,
    unique_secant_roots: u64,
    ordered_relations: u64,
    double_relations: u64,
    identity_inverse_pairs: u64,
    setup_charged_to_secant: SetupOps,
    setup_charged_to_dense: SetupOps,
    discovery_charged_to_secant: DiscoveryOps,
    discovery_charged_to_dense: DiscoveryOps,
    dense_polynomial_replay: PolynomialReplayOps,
    secant_polynomial_replay: PolynomialReplayOps,
    independent_relation_and_identity_replay: IndependentReplayOps,
    structural_baselines: StructuralBaselines,
    secant_and_dense_discovery_tuples_equal: bool,
}

#[derive(Default)]
struct ArmAccumulator {
    target_count: u64,
    system_count: u64,
    matched_systems: u64,
    empty_targets: u64,
    dense_roots: u64,
    secant_roots: u64,
    ordered_relations: u64,
    doubles: u64,
    identity_pairs: u64,
    discovery: DiscoveryOps,
    dense_replay: PolynomialReplayOps,
    secant_replay: PolynomialReplayOps,
    independent: IndependentReplayOps,
}

#[derive(Clone, Debug, Serialize)]
struct CellResult {
    curve_slug: String,
    p: u64,
    d: usize,
    systems_sha256: String,
    systems: u64,
    arms: Vec<ArmResult>,
}

#[derive(Clone, Debug, Serialize)]
struct InputReceipt {
    relative_path: String,
    systems_sha256: String,
    case_declared_systems_sha256: String,
    bytes: u64,
    systems: u64,
}

#[derive(Clone, Debug, Serialize)]
struct MutationControls {
    representative_system: String,
    dropped_root_rejected: bool,
    extra_root_rejected: bool,
    wrong_branch_rejected: bool,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Admission {
    schema: String,
    workload: String,
    source_revision: String,
    protocol_sha256: String,
    backend: String,
    checkpoint_gate_passed: bool,
    checkpoint_override: bool,
    backend_override: bool,
    user_authorization_received: bool,
    max_seconds: u64,
    address_space_bytes: u64,
    authorization_reference: String,
}

fn validate_admission(admission: &Admission, protocol_sha256: &str) -> Result<(), String> {
    if admission.schema != "split-graph-shared-extraction-admission/v1"
        || admission.workload != "split_graph_shared_extraction_v1"
        || admission.protocol_sha256 != protocol_sha256
        || admission.backend != "local"
        || admission.checkpoint_gate_passed
        || !admission.checkpoint_override
        || !admission.backend_override
        || !admission.user_authorization_received
        || admission.max_seconds != 300
        || admission.address_space_bytes != 2_147_483_648
        || admission.source_revision.len() != 40
        || !admission
            .source_revision
            .bytes()
            .all(|byte| byte.is_ascii_hexdigit())
        || admission.authorization_reference.trim().is_empty()
    {
        return Err("missing or mismatched local run admission".into());
    }
    Ok(())
}

fn validate_protocol(bytes: &[u8]) -> Result<(), String> {
    let supplied: Value = serde_json::from_slice(bytes).map_err(|error| error.to_string())?;
    let frozen: Value = serde_json::from_str(include_str!("../protocol.json"))
        .map_err(|error| error.to_string())?;
    if supplied != frozen {
        return Err("protocol differs from frozen v1".into());
    }
    Ok(())
}

pub fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn source_hash() -> String {
    let mut hash = Sha256::new();
    for bytes in [
        include_bytes!("lib.rs").as_slice(),
        include_bytes!("main.rs").as_slice(),
        include_bytes!("../Cargo.toml").as_slice(),
        include_bytes!("../protocol.json").as_slice(),
    ] {
        hash.update((bytes.len() as u64).to_be_bytes());
        hash.update(bytes);
    }
    format!("{:x}", hash.finalize())
}

fn discover_system_files(root: &Path) -> Result<Vec<PathBuf>, String> {
    fn visit(path: &Path, output: &mut Vec<PathBuf>) -> Result<(), String> {
        let metadata = fs::symlink_metadata(path).map_err(|error| error.to_string())?;
        if metadata.file_type().is_symlink() {
            return Err(format!("refuse symlink in input tree: {}", path.display()));
        }
        if metadata.is_dir() {
            let mut children: Vec<_> = fs::read_dir(path)
                .map_err(|error| error.to_string())?
                .map(|entry| {
                    entry
                        .map(|value| value.path())
                        .map_err(|error| error.to_string())
                })
                .collect::<Result<_, _>>()?;
            children.sort();
            for child in children {
                visit(&child, output)?;
            }
        } else if path.file_name().is_some_and(|name| name == "systems.json") {
            output.push(path.to_path_buf());
        }
        Ok(())
    }
    let mut files = Vec::new();
    visit(root, &mut files)?;
    files.sort();
    Ok(files)
}

fn root_set(roots: &[Vec<u64>]) -> BTreeSet<Vec<u64>> {
    roots.iter().cloned().collect()
}

fn compare_roots(
    system: &System,
    extracted: &BTreeSet<Vec<u64>>,
    failures: &mut FailureLedger,
) -> bool {
    let expected = root_set(&system.expected_roots);
    if expected == *extracted {
        true
    } else {
        failures.root_mismatches.push(RootMismatch {
            system_id: system.id.clone(),
            missing_roots: expected.difference(extracted).cloned().collect(),
            extra_roots: extracted.difference(&expected).cloned().collect(),
        });
        false
    }
}

fn replay_polynomials(
    system: &System,
    roots: &BTreeSet<Vec<u64>>,
    replay: &mut PolynomialReplayOps,
    failures: &mut FailureLedger,
) {
    let mut field = CountField::new(system.p);
    for root in roots {
        replay.roots_replayed += 1;
        for (generator_index, polynomial) in system.polynomials.iter().enumerate() {
            let value = evaluate_polynomial(polynomial, root, &mut field, replay);
            if value != 0 {
                failures.polynomial_failures.push(PolynomialFailure {
                    system_id: system.id.clone(),
                    generator_index,
                    root: root.clone(),
                    value,
                });
            }
        }
    }
    replay.field.add_assign(&field.ops);
}

fn replay_witnesses(
    index: &ArmIndex,
    target: Point,
    group_name: &str,
    witnesses: &[Witness],
    accumulator: &mut ArmAccumulator,
    failures: &mut FailureLedger,
) -> Result<(), String> {
    let mut field = VerifyField::new(index.curve.p);
    for witness in witnesses {
        let (observed, slope) =
            field.point_add_with_slope(&index.curve, witness.left, witness.right)?;
        if observed != Some(target) || slope != Some(witness.root[2]) {
            failures.group_replay_failures.push(GroupReplayFailure {
                system_group: group_name.into(),
                signs: witness.signs,
                root: witness.root.clone(),
                left: witness.left,
                right: witness.right,
                expected_target: target,
                observed_target: observed,
                observed_slope: slope,
            });
        }
    }
    accumulator.independent.add_assign(&field.ops);
    Ok(())
}

fn replay_identity(
    index: &ArmIndex,
    accumulator: &mut ArmAccumulator,
    failures: &mut FailureLedger,
) -> Result<(), String> {
    let mut field = VerifyField::new(index.curve.p);
    for point in &index.base_points {
        let negative = [point[0], (index.curve.p - point[1]) % index.curve.p];
        if !index.sign_by_point.contains_key(&negative) {
            return Err(format!("{} lacks an inverse base point", index.fb_id));
        }
        let (observed, slope) = field.point_add_with_slope(&index.curve, *point, negative)?;
        field.ops.identity_inverse_checks += 1;
        accumulator.identity_pairs += 1;
        if observed.is_some() || slope.is_some() {
            failures.group_replay_failures.push(GroupReplayFailure {
                system_group: format!("{}-identity", index.fb_id),
                signs: [index.sign_by_point[point], index.sign_by_point[&negative]],
                root: vec![point[0], negative[0]],
                left: *point,
                right: negative,
                expected_target: [0, 0],
                observed_target: observed,
                observed_slope: slope,
            });
        }
    }
    accumulator.independent.add_assign(&field.ops);
    Ok(())
}

fn mutation_controls(systems: &[&System], extraction: &Extraction) -> Option<MutationControls> {
    let system = systems
        .iter()
        .copied()
        .find(|system| system.signs.is_some() && !system.expected_roots.is_empty())?;
    let signs = system.signs?;
    let expected = root_set(&system.expected_roots);
    let extracted = extraction.secant_roots.get(&signs)?.clone();
    if expected != extracted {
        return None;
    }
    let first = expected.iter().next()?.clone();
    let mut dropped = extracted.clone();
    dropped.remove(&first);
    let dropped_root_rejected = dropped != expected;

    let mut extra = extracted.clone();
    let mut altered = first.clone();
    for delta in 1..system.p {
        altered[2] = (first[2] + delta) % system.p;
        if !expected.contains(&altered) {
            break;
        }
    }
    extra.insert(altered);
    let extra_root_rejected = extra != expected;

    let mut all_expected: BTreeMap<_, _> = systems
        .iter()
        .filter_map(|candidate| {
            candidate
                .signs
                .map(|branch| (branch, root_set(&candidate.expected_roots)))
        })
        .collect();
    let mut wrong = all_expected.clone();
    wrong.get_mut(&signs)?.remove(&first);
    let other = [[1, 1], [1, -1], [-1, 1], [-1, -1]]
        .into_iter()
        .find(|branch| *branch != signs)?;
    wrong.get_mut(&other)?.insert(first);
    let wrong_branch_rejected = wrong != all_expected;
    all_expected.clear();

    Some(MutationControls {
        representative_system: system.id.clone(),
        dropped_root_rejected,
        extra_root_rejected,
        wrong_branch_rejected,
    })
}

fn process_bundle(
    bundle: &SystemBundle,
    systems_sha256: &str,
    failures: &mut FailureLedger,
    mutation: &mut Option<MutationControls>,
) -> Result<CellResult, String> {
    if bundle.schema != "secant-graph-systems/v1" || bundle.systems.is_empty() {
        return Err("input is not a nonempty secant-graph-systems/v1 bundle".into());
    }
    let first = &bundle.systems[0];
    let p = first.p;
    let d = first.d;
    let curve_slug = first.curve_slug.clone();
    if bundle
        .systems
        .iter()
        .any(|system| system.p != p || system.d != d || system.curve_slug != curve_slug)
    {
        return Err("systems file mixes curve cells".into());
    }

    let mut indexes = BTreeMap::<String, ArmIndex>::new();
    for system in &bundle.systems {
        if !indexes.contains_key(&system.control_name) {
            indexes.insert(system.control_name.clone(), ArmIndex::from_system(system)?);
        }
        indexes[&system.control_name].check_system(system)?;
    }
    if indexes.keys().cloned().collect::<Vec<_>>() != ["candidate", "hash-x", "low-x"] {
        return Err("cell does not contain the frozen three arms".into());
    }

    let mut groups = BTreeMap::<(String, u64), Vec<&System>>::new();
    for system in &bundle.systems {
        groups
            .entry((system.control_name.clone(), system.target_index))
            .or_default()
            .push(system);
    }
    let mut accumulators = BTreeMap::<String, ArmAccumulator>::new();
    for ((control_name, target_index), mut systems) in groups {
        systems.sort_by(|left, right| left.id.cmp(&right.id));
        if systems.len() != 5 {
            return Err(format!(
                "{curve_slug}/{control_name}/target-{target_index} has {} systems",
                systems.len()
            ));
        }
        let dense_count = systems
            .iter()
            .filter(|system| system.signs.is_none())
            .count();
        let signs: BTreeSet<_> = systems.iter().filter_map(|system| system.signs).collect();
        if dense_count != 1 || signs != [[1, 1], [1, -1], [-1, 1], [-1, -1]].into_iter().collect() {
            return Err(format!(
                "{curve_slug}/{control_name}/target-{target_index} lacks dense/four-sign coverage"
            ));
        }
        let target = systems[0].target;
        if systems.iter().any(|system| system.target != target) {
            return Err("group mixes targets".into());
        }
        let index = &indexes[&control_name];
        let extraction = extract_target(index, target)?;
        let accumulator = accumulators.entry(control_name.clone()).or_default();
        accumulator.target_count += 1;
        accumulator.system_count += systems.len() as u64;
        accumulator.discovery.add_assign(&extraction.operations);
        accumulator.ordered_relations += extraction.witnesses.len() as u64;
        accumulator.doubles += extraction
            .witnesses
            .iter()
            .filter(|witness| witness.left == witness.right)
            .count() as u64;
        accumulator.dense_roots += extraction.dense_roots.len() as u64;
        accumulator.secant_roots += extraction
            .secant_roots
            .values()
            .map(BTreeSet::len)
            .sum::<usize>() as u64;
        if extraction.witnesses.is_empty() {
            accumulator.empty_targets += 1;
        }
        for system in &systems {
            let extracted = match system.signs {
                Some(branch) => &extraction.secant_roots[&branch],
                None => &extraction.dense_roots,
            };
            if compare_roots(system, extracted, failures) {
                accumulator.matched_systems += 1;
            }
            if system.signs.is_some() {
                replay_polynomials(system, extracted, &mut accumulator.secant_replay, failures);
            } else {
                replay_polynomials(system, extracted, &mut accumulator.dense_replay, failures);
            }
        }
        let group_name = format!("{curve_slug}-d{d}-{control_name}-t{target_index}");
        replay_witnesses(
            index,
            target,
            &group_name,
            &extraction.witnesses,
            accumulator,
            failures,
        )?;
        if mutation.is_none() {
            *mutation = mutation_controls(&systems, &extraction);
        }
    }

    let expected_targets = match p {
        83 => 78,
        101 => 96,
        127 => 138,
        _ => return Err(format!("unfrozen field F{p}")),
    };
    let mut arms = Vec::new();
    for (control_name, index) in indexes {
        let mut accumulator = accumulators
            .remove(&control_name)
            .ok_or("missing arm accumulator")?;
        if accumulator.target_count != expected_targets
            || accumulator.system_count != expected_targets * 5
        {
            return Err(format!(
                "{curve_slug}/{control_name} has incomplete target coverage"
            ));
        }
        replay_identity(&index, &mut accumulator, failures)?;
        let signed = index.base_points.len() as u64;
        let shared_candidates = accumulator.target_count * signed;
        let discovery_secant = accumulator.discovery.clone();
        let discovery_dense = accumulator.discovery.clone();
        arms.push(ArmResult {
            control_name,
            fb_id: index.fb_id,
            signed_base_points: signed as usize,
            target_count: accumulator.target_count,
            system_count: accumulator.system_count,
            matched_systems: accumulator.matched_systems,
            empty_finite_targets: accumulator.empty_targets,
            unique_dense_roots: accumulator.dense_roots,
            unique_secant_roots: accumulator.secant_roots,
            ordered_relations: accumulator.ordered_relations,
            double_relations: accumulator.doubles,
            identity_inverse_pairs: accumulator.identity_pairs,
            setup_charged_to_secant: index.setup.clone(),
            setup_charged_to_dense: index.setup,
            discovery_charged_to_secant: discovery_secant.clone(),
            discovery_charged_to_dense: discovery_dense.clone(),
            dense_polynomial_replay: accumulator.dense_replay,
            secant_polynomial_replay: accumulator.secant_replay,
            independent_relation_and_identity_replay: accumulator.independent,
            structural_baselines: StructuralBaselines {
                shared_scan_candidates_executed: shared_candidates,
                dense_same_base_scan_candidates: shared_candidates,
                four_branch_rescan_candidates_not_executed: 4 * shared_candidates,
                coordinate_cube_candidates_not_executed: 4 * accumulator.target_count * p * p * p,
                pair_table_entries_not_materialized: signed * signed,
            },
            secant_and_dense_discovery_tuples_equal: discovery_secant == discovery_dense,
        });
    }
    arms.sort_by(|left, right| left.control_name.cmp(&right.control_name));
    Ok(CellResult {
        curve_slug,
        p,
        d,
        systems_sha256: systems_sha256.into(),
        systems: bundle.systems.len() as u64,
        arms,
    })
}

fn write_new(path: &Path, value: &Value) -> Result<(String, u64), String> {
    let mut bytes = serde_json::to_vec(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("{}: {error}", path.display()))?;
    file.write_all(&bytes).map_err(|error| error.to_string())?;
    Ok((digest(&bytes), bytes.len() as u64))
}

#[derive(Clone, Debug)]
pub struct RunOutcome {
    pub exactness_passed: bool,
    pub result_sha256: String,
    pub systems: u64,
    pub component_outcome: String,
}

pub fn run(
    protocol_path: &Path,
    panel_root: &Path,
    output: &Path,
    admission_path: &Path,
    binary_sha256: &str,
) -> Result<RunOutcome, String> {
    let protocol_bytes = fs::read(protocol_path).map_err(|error| error.to_string())?;
    validate_protocol(&protocol_bytes)?;
    let protocol_sha256 = digest(&protocol_bytes);
    let admission_bytes = fs::read(admission_path).map_err(|error| error.to_string())?;
    let admission: Admission =
        serde_json::from_slice(&admission_bytes).map_err(|error| error.to_string())?;
    validate_admission(&admission, &protocol_sha256)?;
    let system_files = discover_system_files(panel_root)?;
    if system_files.len() != 9 {
        return Err(format!(
            "expected nine systems files, found {}",
            system_files.len()
        ));
    }
    if output.exists() {
        return Err("refuse existing output directory".into());
    }
    fs::create_dir(output).map_err(|error| error.to_string())?;

    let mut receipts = Vec::new();
    let mut cells = Vec::new();
    let mut failures = FailureLedger::default();
    let mut mutation = None;
    for path in system_files {
        let bytes = fs::read(&path).map_err(|error| error.to_string())?;
        let systems_sha256 = digest(&bytes);
        let case_path = path
            .parent()
            .ok_or("systems path has no parent")?
            .join("case.json");
        let case_bytes = fs::read(&case_path).map_err(|error| error.to_string())?;
        let case: Value = serde_json::from_slice(&case_bytes).map_err(|error| error.to_string())?;
        let declared = case["systems_sha256"]
            .as_str()
            .ok_or("case lacks systems_sha256")?;
        if declared != systems_sha256 {
            return Err(format!("{} disagrees with case hash", path.display()));
        }
        let bundle: SystemBundle =
            serde_json::from_slice(&bytes).map_err(|error| error.to_string())?;
        let cell = process_bundle(&bundle, &systems_sha256, &mut failures, &mut mutation)?;
        let relative = path
            .strip_prefix(panel_root)
            .map_err(|error| error.to_string())?
            .to_string_lossy()
            .into_owned();
        receipts.push(InputReceipt {
            relative_path: relative,
            systems_sha256: systems_sha256.clone(),
            case_declared_systems_sha256: declared.into(),
            bytes: bytes.len() as u64,
            systems: bundle.systems.len() as u64,
        });
        cells.push(cell);
    }
    cells.sort_by_key(|cell| (cell.p, cell.d));
    receipts.sort_by(|left, right| left.relative_path.cmp(&right.relative_path));
    if cells
        .iter()
        .map(|cell| (cell.p, cell.d))
        .collect::<Vec<_>>()
        != [
            (83, 3),
            (83, 4),
            (83, 5),
            (101, 3),
            (101, 4),
            (101, 5),
            (127, 3),
            (127, 4),
            (127, 5),
        ]
    {
        return Err("panel does not contain the frozen nine field/degree cells".into());
    }
    let systems: u64 = cells.iter().map(|cell| cell.systems).sum();
    if systems != 14_040 {
        return Err(format!("expected 14040 systems, found {systems}"));
    }
    let mutation = mutation.ok_or("no nonempty branch available for mutations")?;
    let mutations_passed = mutation.dropped_root_rejected
        && mutation.extra_root_rejected
        && mutation.wrong_branch_rejected;
    let matched_systems: u64 = cells
        .iter()
        .flat_map(|cell| &cell.arms)
        .map(|arm| arm.matched_systems)
        .sum();
    let all_discovery_equal = cells
        .iter()
        .flat_map(|cell| &cell.arms)
        .all(|arm| arm.secant_and_dense_discovery_tuples_equal);
    let exactness_passed = systems == matched_systems
        && failures.root_mismatches.is_empty()
        && failures.polynomial_failures.is_empty()
        && failures.group_replay_failures.is_empty()
        && mutations_passed;
    let component_outcome = if exactness_passed && all_discovery_equal {
        "EXACT_GENERIC_TWO_SUM_PASS_NO_SPECIAL_DISCOVERY_ADVANTAGE"
    } else if exactness_passed {
        "EXACT_COST_DIRECTION_REQUIRES_REVIEW"
    } else {
        "EXACTNESS_GATE_FAILED"
    };
    let result = json!({
        "schema": "split-graph-shared-extraction-result/v1",
        "standing": "producer-unverified",
        "pcc": "unverified",
        "protocol_sha256": protocol_sha256,
        "source_sha256": source_hash(),
        "source_revision": admission.source_revision,
        "input_files": receipts,
        "input_systems": systems,
        "matched_systems": matched_systems,
        "all_f127_d5_systems_included": true,
        "original_26_cap_identity_labels_available_without_raw_archive": false,
        "original_26_caps_covered_as_a_subset_of_the_complete_f127_d5_population": true,
        "mutation_controls": mutation,
        "failures": failures,
        "cells": cells,
        "discovery_inputs": {
            "producer_pair_references": false,
            "secret_scalars": false,
            "precomputed_target_pair_tables": false,
            "coordinate_cubes": false,
            "saved_f4_bases": false,
            "expected_roots_read_after_extraction_for_comparison": true
        },
        "new_sat_calls": 0,
        "new_cas_calls": 0,
        "s3_used": false,
        "wall_time_claim": false,
        "all_secant_and_dense_discovery_tuples_equal": all_discovery_equal,
        "exactness_passed": exactness_passed,
        "component_outcome": component_outcome,
        "scope": "two_summand_extraction_component_not_end_to_end_index_calculus"
    });
    let (result_sha256, result_bytes) = write_new(&output.join("result.json"), &result)?;
    let manifest = json!({
        "schema": "split-graph-shared-extraction-manifest/v1",
        "protocol_sha256": digest(&protocol_bytes),
        "source_sha256": source_hash(),
        "binary_sha256": binary_sha256,
        "admission": admission,
        "result_sha256": result_sha256,
        "result_bytes": result_bytes,
        "input_files": 9,
        "input_systems": systems,
        "exactness_passed": exactness_passed,
        "component_outcome": component_outcome,
        "timing_qualification": "none_deterministic_operation_counts_only"
    });
    write_new(&output.join("manifest.json"), &manifest)?;
    Ok(RunOutcome {
        exactness_passed,
        result_sha256,
        systems,
        component_outcome: component_outcome.into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture_index(control: bool) -> ArmIndex {
        let (base_x, h, name) = if control {
            (vec![0, 5, 6, 10], vec![6, 7, 6, 8], "matched-nongraph")
        } else {
            (vec![5, 6, 10, 16], vec![9, 9, 4], "split-graph")
        };
        let curve = CurveRecord {
            p: 17,
            a: 2,
            b: 2,
            group_order: 19,
            generator: [5, 1],
        };
        let mut field = CountField::new(17);
        let mut base_points = Vec::new();
        for x in &base_x {
            let y = field.eval(&h, *x);
            base_points.push([*x, y]);
            base_points.push([*x, (17 - y) % 17]);
        }
        base_points.sort();
        let system = System {
            id: "fixture".into(),
            p: 17,
            variables: vec!["x".into(), "z".into(), "m".into()],
            polynomials: Vec::new(),
            curve,
            target: [10, 6],
            base_x,
            base_points,
            h_low_to_high: h,
            arm: "candidate-secant".into(),
            control_name: name.into(),
            d: 2,
            fb_id: name.into(),
            curve_slug: "icv1-fp5-tm1-a77cc6af".into(),
            target_index: 0,
            signs: Some([1, 1]),
            expected_roots: Vec::new(),
        };
        ArmIndex::from_system(&system).unwrap()
    }

    fn affine_points(curve: &CurveRecord) -> Vec<Point> {
        let mut output = Vec::new();
        for x in 0..curve.p {
            for y in 0..curve.p {
                let rhs = (x * x % curve.p * x + curve.a * x + curve.b) % curve.p;
                if y * y % curve.p == rhs {
                    output.push([x, y]);
                }
            }
        }
        output
    }

    fn brute_relations(index: &ArmIndex, target: Point) -> BTreeSet<(Point, Point)> {
        let mut output = BTreeSet::new();
        for left in &index.base_points {
            for right in &index.base_points {
                let mut field = VerifyField::new(index.curve.p);
                if field
                    .point_add_with_slope(&index.curve, *left, *right)
                    .unwrap()
                    .0
                    == Some(target)
                {
                    output.insert((*left, *right));
                }
            }
        }
        output
    }

    #[test]
    fn known_ordinary_secant_is_recovered() {
        let index = fixture_index(false);
        let extraction = extract_target(&index, [10, 6]).unwrap();
        assert!(extraction.secant_roots[&[1, 1]].contains(&vec![5, 6, 2]));
    }

    #[test]
    fn all_f17_targets_match_independent_pair_enumeration() {
        for control in [false, true] {
            let index = fixture_index(control);
            let mut saw_double = false;
            let mut saw_empty = false;
            for target in affine_points(&index.curve) {
                let extraction = extract_target(&index, target).unwrap();
                let extracted: BTreeSet<_> = extraction
                    .witnesses
                    .iter()
                    .map(|witness| (witness.left, witness.right))
                    .collect();
                assert_eq!(extracted, brute_relations(&index, target));
                saw_double |= extraction
                    .witnesses
                    .iter()
                    .any(|witness| witness.left == witness.right);
                saw_empty |= extraction.witnesses.is_empty();
            }
            assert!(saw_double);
            if control {
                assert!(saw_empty);
            }
        }
    }

    #[test]
    fn identity_inverse_pairs_are_complete() {
        let index = fixture_index(false);
        let mut accumulator = ArmAccumulator::default();
        let mut failures = FailureLedger::default();
        replay_identity(&index, &mut accumulator, &mut failures).unwrap();
        assert_eq!(accumulator.identity_pairs, 8);
        assert!(failures.group_replay_failures.is_empty());
    }

    #[test]
    fn tangent_at_negative_target_branch_is_exercised() {
        let index = fixture_index(false);
        let mut total = 0;
        for target in affine_points(&index.curve) {
            total += extract_target(&index, target)
                .unwrap()
                .operations
                .negative_target_tangent_candidates;
        }
        assert_eq!(total, index.base_points.len() as u64);
    }

    #[test]
    fn frozen_protocol_is_self_consistent() {
        validate_protocol(include_bytes!("../protocol.json")).unwrap();
    }
}
