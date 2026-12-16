//! `ic bench` — run index-calculus configurations and compare them.
//!
//! ```text
//! ic bench --list                       what can be plugged in where
//! ic bench --bits 16 --factor-base prime-abscissa:size=24 \
//!          --oracle mitm:negation_folded=1 --targets walk
//! ic bench --sweep sweep.json --out docs/ic/runs/sweep-YYYY-MM-DD.json
//! ic bench --bits 24 --auto             the stages `ic plan` picks for the curve
//! ```
//!
//! A configuration is a choice at each stage.  The table it prints
//! carries every stage's numbers, so the effect of a choice is visible
//! where it lands: change the factor base and the hit rate moves, which
//! moves the trials, which moves the matrix.
//!
//! See `docs/ic/FRAMEWORK.md`.

use clap::Args;
use crypto_lib::cryptanalysis::curve25519_wide::scan_row;
use crypto_lib::cryptanalysis::ic_framework::archive::{
    self, ArchiveInstance, BinaryArchiveBase, PrimeArchiveBase,
};
use serde_json::{json, Value};

#[path = "prime_workload.rs"]
mod prime_workload;

use crypto_lib::cryptanalysis::glv_invariant_base::{generate_cm_instance, CmFamily};
use crypto_lib::cryptanalysis::ic_boundary::{
    calibrate_binary_instance, calibrate_group, calibrate_row_ops, calibrate_word_xor,
    curve25519_family_instance, find_prime_order_curve, fp_p31_subexp_mersenne_instance,
    generic_floor_ops, koblitz_floor_instance, koblitz_instance, random_binary_instance,
    rho_reference, rho_reference_negation, roster_prime_instance, signed_frobenius_rho,
    BinaryGroup, BinaryInstance, Calibration, CountedGroup, GroupOps, PinOutcome, PrimeInstance,
    RhoResult,
};
use crypto_lib::cryptanalysis::ic_framework::genroot::GenRootOracle;
use crypto_lib::cryptanalysis::ic_framework::hashed::{HashedAffineBase, HashedTensorOracle};
use crypto_lib::cryptanalysis::ic_framework::indexed_resultant::IndexedResultantOracle;
use crypto_lib::cryptanalysis::ic_framework::linalg::MATRIX_NAMES;
use crypto_lib::cryptanalysis::ic_framework::pkm_semaev::{PkmSemaevOracle, PrimeIntervalBase};
use crypto_lib::cryptanalysis::ic_framework::planner::{self, CurveProfile, PlanOptions};
use crypto_lib::cryptanalysis::ic_framework::plugins::{
    BinaryMultiplierBase, BinarySubspaceBase, ChainedXOracle, CmMultiplierBase,
    CompactOrbitScanBase, DescentAlgebraicOracle, FrobeniusMitmOracle, GlvOrbitBase, KnownLogBase,
    KoblitzClosureBase, KoblitzOrbitBase, KoblitzSymmetrisedBase, KoblitzTraceZeroBase, MitmOracle,
    PrimeAbscissaBase, PrimeBatchMitmOracle, RootfindSubtractOracle, SubtractOracle,
    SymmetrisedOracle,
};
use crypto_lib::cryptanalysis::ic_framework::prime_tower::{
    PrimeDicksonBase, PrimeIsogenyBase, PrimeKummerBase,
};
use crypto_lib::cryptanalysis::ic_framework::rootfind_floor::RootfindFloorOracle;
use crypto_lib::cryptanalysis::ic_framework::rootfind_kmitm::RootfindKMitmOracle;
use crypto_lib::cryptanalysis::ic_framework::solvers::{
    solver_by_name, solver_registry, validate_solver_params,
};
use crypto_lib::cryptanalysis::ic_framework::stages::{
    DecompositionOracle, FactorBaseBuilder, InstanceCtx, Params, Targets,
};
use crypto_lib::cryptanalysis::ic_framework::{
    format_markdown, run_pipeline, run_pipeline_with_progress, PipelineSpec, RunReport,
};

#[derive(Args, Clone)]
pub struct BenchArgs {
    /// Immutable prime curve and known-answer scalar/point panel. Replaces curve
    /// generation and repeat count; IC and rho both use these exact targets.
    #[arg(long, conflicts_with_all = ["bits", "char2_degree", "koblitz_degree", "archive_store", "archive_manifest", "efd_model", "sweep", "auto", "repeats", "family"])]
    pub prime_workload: Option<std::path::PathBuf>,
    #[arg(skip)]
    pub workload_scalars: Vec<u64>,
    #[arg(skip)]
    pub workload_instance: Option<PrimeInstance>,
    #[arg(skip)]
    pub workload_sha256: Option<String>,
    #[arg(skip)]
    pub workload_curve_validation: Option<Value>,
    /// Print what can be plugged in at each stage, with the parameters
    /// each plug-in reads, and exit.
    #[arg(long)]
    pub list: bool,
    /// Verified local factory cache (populate with factor-base fetch).
    #[arg(long, requires = "archive_manifest", conflicts_with_all = ["bits", "char2_degree", "koblitz_degree", "sweep", "model_b", "koblitz_a", "auto"])]
    pub archive_store: Option<std::path::PathBuf>,
    /// Content-addressed manifest: supplies the exact curve and generator.
    #[arg(long, requires = "archive_store")]
    pub archive_manifest: Option<String>,
    /// Archive column symmetry: none, negation, frobenius, cubic or quartic.
    /// Every multiplier is verified; Frobenius needs a closed Koblitz archive.
    #[arg(long, requires = "archive_manifest", value_parser = ["none", "negation", "frobenius", "cubic", "quartic"])]
    pub archive_symmetry: Option<String>,
    /// Verify every relation and retain useful-rank receipts (automatic for archives).
    #[arg(long)]
    pub audit_rank: bool,
    /// Let the planner (`ic plan`) choose every stage this command line
    /// leaves at its default: factor base and size, oracle, relation
    /// matrix and target source, from the measured evidence for this
    /// curve.  A stage given explicitly (a non-default `--targets` or
    /// `--linalg`, any `--factor-base` or `--oracle`) wins.  Not with
    /// `--sweep`.
    #[arg(long)]
    pub auto: bool,
    /// With `--auto`: memory the planned pair table may take, in GiB.
    #[arg(long, default_value_t = 8.0)]
    pub max_table_gib: f64,
    /// With `--auto`: plan for this AGENTS.md §5a weight (GAE per unpriced
    /// native operation); 0 plans for counted S.
    #[arg(long, default_value_t = 0.0)]
    pub native_weight: f64,
    /// With `--auto`: plan the 8-lane batch walk (`walk-prime-batch-8`) on
    /// prime curves. It is about 18% faster in row wall at 802 abscissae and
    /// recovers the same target, but it changes the counted trial stream
    /// (1,302,826 trials / 453 relations against 1,469,901 / 457), so it is
    /// opt-in and never the default.
    #[arg(long, requires = "auto")]
    pub fast: bool,
    /// Prime-field instance of this subgroup bit length.
    #[arg(long)]
    pub bits: Option<u32>,
    /// With `--bits`: the prime-field curve family.  `generic` takes the
    /// roster's curve at that size; `j0`, `j1728`, `d7` and `d8` generate
    /// a CM curve of that family (order certified against the Cornacchia
    /// candidates, deterministic in `--seed`) so that `glv-orbit` has an
    /// automorphism group to fold by.  `curve25519` takes the committed
    /// Curve25519-family miniature at that size (20, 24, 28, 32 bits):
    /// `p ≡ 5 (mod 8)`, `#E = 8r`, `#E' = 4r'`, smallest Montgomery `A`.
    /// `p31-subexp` is the frozen ordinary Mersenne p = 2³¹−1 curve for the
    /// exponent-lead gate (`--bits 31` only).
    #[arg(long, default_value = "generic")]
    pub family: String,
    /// EFD model for the prime instance (`montgom`, `edwards`, `twisted`,
    /// `twistedhessian`, `hessian`, `jintersect`, `jquartic`, `2dik`, `3dik`).
    /// When set, the short-Weierstrass bench engine is built from the EFD
    /// bridge and `--efd-chart` controls input/output.
    #[arg(long)]
    pub efd_model: Option<String>,
    /// EFD chart id (`affine`, `xz`, `jacobian`, `extended`, ...).
    #[arg(long, default_value = "affine")]
    pub efd_chart: String,
    /// Prime field modulus of the EFD curve (`5 <= p < 2^62`).
    #[arg(long)]
    pub efd_p: Option<String>,
    /// EFD model parameter, `NAME=VALUE`; repeatable.
    #[arg(long = "efd-param", value_name = "NAME=VALUE")]
    pub efd_params: Vec<String>,
    /// Prime subgroup order of the EFD curve.
    #[arg(long)]
    pub efd_order: Option<String>,
    /// Cofactor of the EFD curve.
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u64).range(1..))]
    pub efd_cofactor: u64,
    /// Generator in `--efd-chart` coordinates, comma-separated.
    #[arg(long)]
    pub efd_generator: Option<String>,
    /// Lift index for quotient EFD charts.
    #[arg(long, default_value_t = 0)]
    pub efd_lift: u32,
    /// Binary-field instance of this field degree (random curve).
    #[arg(long)]
    pub char2_degree: Option<u32>,
    /// Koblitz instance of this field degree.
    #[arg(long)]
    pub koblitz_degree: Option<u32>,
    /// Which Koblitz curve at that degree: `0` for `K_0` (`a = 0`) or `1`
    /// for `K_1`.  Without it the bench takes `K_1` and falls back to
    /// `K_0`, so a ladder over both curves at one degree needs this.
    #[arg(long)]
    pub koblitz_a: Option<u8>,
    /// With `--koblitz-degree` and `--koblitz-a`: run on the curve
    /// `y² + xy = x³ + a x² + b` of the same isogeny class instead of the
    /// Koblitz model (`b` a bitmask in the sparse modulus; built by
    /// `research/ic_leads_20261010/e2_floor_curves_polclass.sage`).  No
    /// Frobenius endomorphism: the floor-curve control of the lead ladder.
    #[arg(long)]
    pub model_b: Option<u64>,
    /// Largest cofactor a random binary curve may have.  The boundary
    /// ladders use 8, so `S = ops / sqrt(r)` is taken over a subgroup
    /// close to the whole group, as on every ledger row; a larger bound
    /// finds a curve faster but can hand back a tiny `r` that makes `S`
    /// meaningless against rho.
    #[arg(long, default_value_t = 8)]
    pub max_cofactor: u64,
    /// `name` or `name:k=v,k=v`.
    #[arg(long)]
    pub factor_base: Option<String>,
    /// `name` or `name:k=v,k=v`.
    #[arg(long)]
    pub oracle: Option<String>,
    /// The polynomial solver, for oracles that use one.
    #[arg(long)]
    pub solver: Option<String>,
    /// Target source: `random`, `walk`, or a `walk-prime-*` variant
    /// (`--fast` selects the 8-lane batch walk with `--auto`).
    #[arg(long, default_value = "walk")]
    pub targets: String,
    /// The relation matrix: `incremental-gauss`, `structured-gauss`,
    /// `sparse-cado`, … (`ic bench --list` prints them all).
    #[arg(long, default_value = "incremental-gauss")]
    pub linalg: String,
    #[arg(long, default_value_t = 2_000_000)]
    pub max_trials: u64,
    #[arg(long, default_value_t = 0x1C_B0_0B_DA_7A)]
    pub seed: u64,
    /// Repeats per configuration; each draws a fresh target.
    #[arg(long, default_value_t = 1)]
    pub repeats: usize,
    /// Per-solver-call budget in seconds; 0 for none.
    #[arg(long, default_value_t = 120)]
    pub solver_budget_seconds: u64,
    /// Counted Pollard-rho runs on the same instance and planted targets,
    /// averaged into the `vs rho` column; 0 leaves the column empty.
    #[arg(long, default_value_t = 16)]
    pub rho_runs: usize,
    /// A JSON file of configurations to sweep.  See the framework
    /// documentation for the schema.
    #[arg(long)]
    pub sweep: Option<std::path::PathBuf>,
    /// Write every factor base the run builds, point by point, to this
    /// JSON file (a new file; an existing one is never overwritten), so
    /// the base a report's rows were taken over can be frozen next to
    /// the report.  Binary and Koblitz instances only.
    #[arg(long)]
    pub factor_base_out: Option<std::path::PathBuf>,
    /// Large primes a `mitm-frobenius:m=3` partial relation may carry:
    /// 0 (the classic oracle), 1 or 2.  Injected as the oracle's
    /// `large_primes` parameter into every configuration that does not
    /// set it; see `ic_framework::large_prime`.
    #[arg(long, value_parser = clap::value_parser!(u32).range(0..=2))]
    pub large_primes: Option<u32>,
    /// Size of the large-prime domain `D` as a multiple of `|F|` in signed
    /// points; injected as `lp_domain_factor` where the configuration
    /// does not set it (the oracle's default is 10).
    #[arg(long)]
    pub lp_domain_factor: Option<f64>,
}

/// The factor base a configuration builds, frozen point by point: the
/// curve it was built on, the builder and its parameters, the column
/// each point folds onto, and a hash of the point list so two reports
/// can be checked against the same base.
fn frozen_factor_base<'c>(
    inst: &BinaryInstance,
    spec: &PipelineSpec,
    base: &dyn FactorBaseBuilder<BinaryGroup<'c>>,
    ctx: &InstanceCtx<'_, BinaryGroup<'c>>,
) -> Result<Value, String> {
    let mut ops = GroupOps::default();
    let fb = base.build(ctx, &spec.factor_base_params, &mut ops)?;
    let f = &inst.fast.field;
    let mut hasher = blake3::Hasher::new();
    let points: Vec<Value> = fb
        .points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            hasher.update(&p.x.to_le_bytes());
            hasher.update(&p.y.to_le_bytes());
            // The frame the symmetrised system works in: u = 1/(x + 1),
            // in which the rational 2-torsion acts as u ↦ u + 1.
            let u = (inst.koblitz.is_some() && p.x != 1).then(|| f.inv(p.x ^ 1));
            json!({
                "i": i,
                "x": format!("{:#x}", p.x),
                "y": format!("{:#x}", p.y),
                "u": u.map(|u| format!("{u:#x}")),
                "col": fb.col_of.get(i),
                "coef": fb.coef_of.get(i),
                "neg": fb.neg_index.get(i),
            })
        })
        .collect();
    Ok(json!({
        "schema_version": 1,
        "what_this_is": "The factor base one `ic bench` configuration was run over, frozen point by point on the curve it was built on.",
        "instance": inst.name,
        "curve": {
            "degree": inst.n,
            "irreducible_low_terms": inst.irreducible.low_terms,
            "a": format!("{:#x}", inst.a),
            "b": format!("{:#x}", inst.b),
            "koblitz_a": inst.koblitz.as_ref().map(|k| k.a),
            "group_order": inst.group_order,
            "r": inst.r,
            "cofactor": inst.cofactor,
            "generator": {"x": format!("{:#x}", inst.generator.x), "y": format!("{:#x}", inst.generator.y)},
        },
        "factor_base": spec.factor_base,
        "factor_base_params": spec.factor_base_params,
        "description": fb.description,
        "dimension": fb.dimension,
        "columns": fb.columns,
        "abscissae": fb.abscissae,
        "points": fb.points.len(),
        "subspace_basis": fb.subspace_basis.as_ref().map(|b| b.iter().map(|w| format!("{w:#x}")).collect::<Vec<_>>()),
        "build_cost": fb.cost,
        "point_list_blake3": hasher.finalize().to_hex().to_string(),
        "point_list": points,
    }))
}

/// `name:k=v,k=v` → `(name, params)`; list values use `;`.
fn parse_plugin(spec: &str) -> Result<(String, Params), String> {
    Params::parse_spec(spec)
}

fn listing() -> Value {
    let solvers: Vec<Value> = solver_registry()
        .iter()
        .map(|s| {
            json!({
                "name": s.name(),
                "describes": s.describe(),
                "parameters": s.parameters().iter()
                    .map(|(k, d)| json!({"name": k, "means": d}))
                    .collect::<Vec<_>>(),
            })
        })
        .collect();
    json!({
        "archive_techniques": [
            {"technique": "column_symmetry", "options": archive::SYMMETRIES,
             "status": "implemented", "gate": "exact curve action and every point multiplier; signed closure for Frobenius"},
            {"technique": "one_or_two_large_primes", "options": [0, 1, 2],
             "status": "implemented_for_closed_koblitz_archives",
             "gate": "symmetry=frobenius; mitm-frobenius or mitm-frobenius-counted; m=3; bounded disjoint residual domain; only fully eliminated verified rows contribute rank"},
            {"technique": "torsion_symmetrisation", "status": "native_control_base",
             "gate": "koblitz-symmetrised with its matching symmetrised oracle and divisor; explicit factor-base replacement on the imported instance; not an archive point translation"},
            {"technique": "subspaces_trace_zero_offsets_orbit_recipes", "status": "factory_recipes",
             "gate": "recipe field checks; algebraic oracles additionally need a supported exact domain encoding"},
            {"technique": "mitm_batching_walk_targets_and_polynomial_solvers", "status": "stage_plugins",
             "gate": "see the registered stages and each plugin's parameters"},
            {"technique": "gls_subfield_maps_isogenies_covers_and_new_models", "status": "extension_required",
             "gate": "exact field/model codec, certified subgroup map and counted native backend; no transfer inferred from a curve label"}
        ],
        "stages": [
            {
                "stage": "factor base",
                "trait": "FactorBaseBuilder",
                "what_it_chooses": "which points relations are written over, and which unknown each point contributes to",
                "plugins": [
                    {"name": "archive", "regimes": ["prime", "char2", "koblitz"],
                     "parameters": [{"name": "store", "means": "local verified factory cache"}, {"name": "manifest", "means": "immutable SHA-256 manifest"},
                                    {"name": "symmetry", "means": "none, negation (default), frobenius (certified closed Koblitz archive), cubic (j=0), quartic (j=1728); every point coefficient is replayed"}]},
                    {"name": "prime-abscissa", "regimes": ["prime"],
                     "parameters": [{"name": "size", "means": "abscissae in the base; the family optimum is about #E^(1/3)"},
                                    {"name": "below", "means": "instead of size: every abscissa in [1, below) carrying a point; with below = 2^T it is pkm-semaev's bits=T interval (the naive algebraic arm)"}]},
                    {"name": "prime-kummer", "regimes": ["prime"],
                     "parameters": [
                        {"name": "t", "means": "tower height: abscissae in g*mu_{2^t}, the zeros of t squarings; needs 2^t | p - 1"},
                        {"name": "g", "means": "coset representative; default 1"}],
                     "needs": "oracle pkm-semaev for the algebraic track; any other oracle treats it as a plain abscissa set"},
                    {"name": "prime-isogeny", "regimes": ["prime"],
                     "parameters": [
                        {"name": "t", "means": "tower height: abscissae x(R' + <Q>) for Q of order 2^t on an auxiliary curve E'/F_p, the zeros of t Velu 2-isogeny x-maps; no condition on p"},
                        {"name": "seed", "means": "public seed of the auxiliary-curve search (or of R' on a supersingular E'); default 0"},
                        {"name": "aux", "means": "ordinary (searched, charged to the factor-base phase), supersingular, ss-j1728, ss-j1728-twist, ss-j0 or ss-j0-twist (#E' = p + 1, no search)"}],
                     "needs": "oracle pkm-semaev for the algebraic track"},
                    {"name": "known-log", "regimes": ["prime"],
                     "parameters": [
                        {"name": "size", "means": "columns B (need 2*B < r): multiples [i]G or seeded scalars, one column each, every logarithm known so linear algebra is skipped"},
                        {"name": "scalars", "means": "progression (default): s_i = i, built by B-1 additions; random: s_i uniform in [1, r-1], one charged scalar multiplication each"},
                        {"name": "seed", "means": "random only: seed of the scalar stream (default 20261019); the base is fixed per (G, size, seed)"}]},
                    {"name": "glv-orbit", "regimes": ["prime"],
                     "parameters": [
                        {"name": "size", "means": "seed abscissae; the base is their closure under the curve's automorphism group"},
                        {"name": "group", "means": "auto, negation, j0 or j1728 (use --family j0 or j1728 for a curve that has one)"},
                        {"name": "no_fold", "means": "1 to fold the same points by negation only: the control that shows what the fold buys"}]},
                    {"name": "cm-multiplier", "regimes": ["prime"],
                     "parameters": [
                        {"name": "size", "means": "seed abscissae (columns)"},
                        {"name": "norm", "means": "include alpha(P) = [a]P + [b]phi(P) for every alpha = a + b*phi of norm <= this (needs --family j0, j1728, d7 or d8); 0 for the seeds alone"},
                        {"name": "endo", "means": "index of the curve's CM endomorphism; default 0"},
                        {"name": "mult", "means": "also include [m]P for m = 2..=mult with weight m (needs no endomorphism); default 1"}]},
                    {"name": "hashed-affine", "regimes": ["prime"],
                     "parameters": [
                        {"name": "slots", "means": "independent affine-hashed slot bases, 2..=8; must match the oracle"},
                        {"name": "seed", "means": "SplitMix64 seed for the affine hash seeds; default 1"},
                        {"name": "tau", "means": "shared threshold; default the Lemma 13 integer ceiling"},
                        {"name": "s", "means": "shared hash prime in [2p,4p]; default the first prime there"},
                        {"name": "steps", "means": "enumeration work budget in charged primitive steps"}]},
                    {"name": "gls-line", "regimes": ["gls (examples/glv_invariant_bench.rs)"],
                     "parameters": [
                        {"name": "no_fold", "means": "1 to fold the same points by negation only"}],
                     "needs": "a GLS instance over F_{p^2}: not selectable from `ic bench` (the prime dispatch has no arm for it); run examples/glv_invariant_bench.rs"},
                    {"name": "binary-multiplier", "regimes": ["char2", "koblitz"],
                     "parameters": [
                        {"name": "size", "means": "seed abscissae (columns)"},
                        {"name": "mult", "means": "include [m]P for m = 2..=mult with weight m; 1 for the seeds alone"}]},
                    {"name": "binary-subspace", "regimes": ["char2", "koblitz"],
                     "parameters": [{"name": "dimension", "means": "F_2-dimension of the abscissa subspace"}]},
                    {"name": "koblitz-orbit", "regimes": ["koblitz"],
                     "parameters": [
                        {"name": "divisor", "means": "`;`-separated factor indices selecting the Frobenius-invariant subspace, e.g. divisor=1;2 (a `,` would end the parameter)"},
                        {"name": "no_fold", "means": "1 for one column per abscissa: the control that shows what the fold buys"}]},
                    {"name": "koblitz-trace-zero", "regimes": ["koblitz"],
                     "parameters": [
                        {"name": "divisor", "means": "`;`-separated factor indices; the selected invariant abscissa subspace must lie entirely in the absolute-trace kernel"}]},
                    {"name": "koblitz-symmetrised", "regimes": ["koblitz"],
                     "parameters": [
                        {"name": "divisor", "means": "`;`-separated factor indices, e.g. divisor=0;1; must include 0 (x + 1) so that 1 ∈ V; the base is F_u = {P : 1/(x+1) ∈ V}, T = (0,1) included"},
                        {"name": "no_fold", "means": "1 for one column per abscissa"}]},
                    {"name": "koblitz-closure", "regimes": ["koblitz"],
                     "parameters": [
                        {"name": "dimension", "means": "the Frobenius closure of the prefix subspace of this dimension: the ordered tau-slot relation space, one column per signed orbit, subspace basis kept for descent-algebraic:slots=all"}]},
                    {"name": "compact-orbit-scan", "regimes": ["koblitz"],
                     "parameters": [
                        {"name": "columns", "means": "number of distinct signed Frobenius orbits (the orbit-union base, the shape that exists where no invariant subspace does)"},
                        {"name": "raw_x_cap", "means": "inclusive maximum raw abscissa scanned; exhaustion is an error"}]},
                ],
            },
            {
                "stage": "targets",
                "trait": "Targets",
                "what_it_chooses": "how each trial point is produced",
                "plugins": [
                    {"name": "random", "means": "a fresh [a]G + [b]Q per trial: two scalar multiplications"},
                    {"name": "walk", "means": "an r-adding walk: one addition per trial, with a repeat guard"},
                ],
            },
            {
                "stage": "point decomposition",
                "trait": "DecompositionOracle",
                "what_it_chooses": "how a target is written as a sum of factor-base points",
                "plugins": [
                    {"name": "subtract", "summands": 2, "regimes": ["prime", "char2", "koblitz"],
                     "parameters": []},
                    {"name": "subtract-mu4-fast", "summands": "2..4", "regimes": ["char2", "koblitz"],
                     "parameters": [{"name": "m", "means": "2 through 4"}],
                     "needs": "variable-time word-sized μ4 arithmetic; conversion and field arithmetic are unpriced"},
                    {"name": "subtract-mu4", "summands": "2..4", "regimes": ["char2", "koblitz"],
                     "parameters": [{"name": "m", "means": "2 through 4"}],
                     "needs": "variable-time binary μ4 reference arithmetic; conversion and validation costs are unpriced"},
                    {"name": "subtract-binary-batch", "summands": 2, "regimes": ["char2", "koblitz"],
                     "parameters": [{"name": "block", "means": "batch size 1..4096, default 32"},
                                    {"name": "lazy", "means": "1 (default) to finish only candidate ordinates; 0 for full batch"}]},
                    {"name": "mitm", "summands": "2 or 3", "regimes": ["prime", "char2", "koblitz"],
                     "parameters": [{"name": "negation_folded", "means": "1 to halve the table's additions"},
                                    {"name": "m", "means": "summands, 2 or 3"}]},
                    {"name": "genroot", "summands": "2 to 6", "regimes": ["prime", "char2", "koblitz"],
                     "parameters": [{"name": "m", "means": "summands, 2 to 6"},
                                    {"name": "left", "means": "sources in the target-independent table, 1..m-1; default ceil(m/2)"},
                                    {"name": "max_table", "means": "left-table record cap, default 4000000"}],
                     "needs": "the generalized root-finder's exact S3 chain (tools/generalized-rootfinder); fiber root-finding is counted, not priced, so S is marked partial"},
                    {"name": "indexed-s3", "summands": 5, "regimes": ["prime"],
                     "parameters": [{"name": "m", "means": "summands, fixed at 5 (default)"}],
                     "needs": "a finite prime-field factor base; indexes quadratic S3 roots once and probes them with signed triples"},
                    {"name": "pkm-semaev", "summands": "2 or 3", "regimes": ["prime"],
                     "parameters": [
                        {"name": "m", "means": "summands, 2 or 3"},
                        {"name": "mode", "means": "chain (S3 chain with free unknowns, default) or full (S_{m+1})"},
                        {"name": "engine", "means": "f4 (algebraic track) or exhaustive (the grid reference: the control an algebraic engine has to beat)"},
                        {"name": "degree", "means": "F4 degree bound; default 12"},
                        {"name": "max_nnz", "means": "F4 matrix size bound"},
                        {"name": "bits", "means": "on a base other than prime-kummer/prime-isogeny: membership in [lo, lo + 2^bits) written in bits"}],
                     "needs": "prime-kummer or prime-isogeny (it solves on the base's own tower), or bits=T; F4 multiply-adds are native work priced across the AGENTS.md 5a band"},
                    {"name": "hashed-tensor", "summands": "2..8", "regimes": ["prime"],
                     "parameters": [
                        {"name": "slots", "means": "independent affine-hashed slot bases, 2..=8; must match hashed-affine"},
                        {"name": "seed", "means": "SplitMix64 seed for the affine hash seeds; default 1"},
                        {"name": "tau", "means": "shared threshold; must match hashed-affine"},
                        {"name": "s", "means": "shared hash prime; must match hashed-affine"},
                        {"name": "steps", "means": "per-target contraction budget in charged primitive steps"}],
                     "needs": "the hashed-affine factor base with identical slots, seed, tau and s; contraction steps are reported uncalibrated, so do not read its S as a priced end-to-end cost"},
                    {"name": "mitm-frobenius", "summands": "2 or 3", "regimes": ["koblitz"],
                     "parameters": [{"name": "m", "means": "summands, 2 or 3"},
                                    {"name": "large_primes", "means": "0, 1 or 2 residuals outside the base a partial relation may carry (m=3 only); --large-primes sets it for every configuration"},
                                    {"name": "lp_domain_factor", "means": "the large-prime domain as a multiple of |F| in signed points (default 10); --lp-domain-factor sets it"},
                                    {"name": "lp_raw_x_cap", "means": "raw-abscissa cap of the scan that materialises the domain"}]},
                    {"name": "descent-algebraic", "summands": "2 or 3", "regimes": ["char2", "koblitz"],
                     "parameters": [{"name": "m", "means": "summands, 2 (descends S3) or 3 (descends S4)"}],
                     "needs": "a subspace factor base (binary-subspace or koblitz-orbit) and --solver"},
                    {"name": "symmetrised", "summands": "2 or 3", "regimes": ["koblitz"],
                     "parameters": [{"name": "m", "means": "summands, 2 (symmetrised S3) or 3 (symmetrised S4)"},
                                    {"name": "divisor", "means": "the base's divisor; copied from koblitz-symmetrised when omitted"},
                                    {"name": "engine", "means": "inherited-f4 (default), matrix-f4 or matrix-f5"},
                                    {"name": "max_degree", "means": "Macaulay cap before splitting (default 3)"},
                                    {"name": "node_budget", "means": "algebraic reduction calls before a solve gives up (default 4096)"}],
                     "needs": "the koblitz-symmetrised factor base; solves in w = u² + u, s = Σu with koblitz_groebner"},
                    {"name": "chained-x", "summands": "2, 3 or 4", "regimes": ["koblitz"],
                     "parameters": [{"name": "m", "means": "summands, 2, 3 or 4 (m − 1 chained Semaev S3 links)"},
                                    {"name": "engine", "means": "inherited-f4 (default), matrix-f4 or matrix-f5"},
                                    {"name": "max_degree", "means": "Macaulay cap before splitting (default 3)"},
                                    {"name": "node_budget", "means": "algebraic reduction calls before a solve gives up (default 4096)"},
                                    {"name": "trace", "means": "1 keeps a per-call record (outcome, reductions, XORs) on the oracle"}],
                     "needs": "a Koblitz instance and a subspace factor base (binary-subspace or koblitz-orbit); the layout has m·dimension + (m − 2)·n unknowns and is refused above 64"},
                ],
            },
            {
                "stage": "polynomial system solver",
                "trait": "SystemSolver",
                "what_it_chooses": "how an algebraic oracle decides its system; the plug point for F4, F5, XL, SAT",
                "plugins": solvers,
            },
            {
                "stage": "relation matrix",
                "trait": "RelationSolver",
                "what_it_chooses": "how relations are accumulated and the logarithm read off",
                "plugins": MATRIX_NAMES.iter().map(|(n, d)| json!({"name": n, "means": d})).collect::<Vec<_>>(),
            },
        ],
        "how_to_add_one": "implement the stage's trait and register it; docs/ic/FRAMEWORK.md walks through a solver end to end",
    })
}

/// Measure this host, then pin every ratio the repository's table
/// carries, so two runs of the same counts price the same (§12 of the
/// ledger note).
/// The prime regime's calibration: the group, the matrix and the word
/// XOR measured here, the prime-only units (square roots, Legendre
/// symbols, inversions) taken from the pinned table for the roster
/// curves, and every unit the table carries pinned over the measured
/// value.
fn calibration_for<G: CountedGroup>(
    g: &G,
    points: &[G::Elt],
    regime: &str,
    instance: &str,
    modulus: u64,
) -> (Calibration, PinOutcome) {
    let mut calib = Calibration::default();
    if !points.is_empty() {
        calibrate_group(g, points, &mut calib);
    }
    calibrate_row_ops(modulus, &mut calib);
    calib.ns_per_word_xor = Some(calibrate_word_xor());
    let pins = calib.pin(regime, instance);
    (calib, pins)
}

/// The binary regimes' calibration: the ledger's own measurement of
/// the group, the Artin–Schreier solve, the Frobenius map, the matrix
/// and the word XOR, then the pinned ratios where the table has this
/// instance.  A freshly generated random curve is not in the table, so
/// its base build is priced at the measured Artin–Schreier factor
/// rather than left at zero.
fn calibration_for_binary(inst: &BinaryInstance, regime: &str) -> (Calibration, PinOutcome) {
    let mut calib = calibrate_binary_instance(inst);
    calibrate_row_ops(inst.r, &mut calib);
    let pins = calib.pin(regime, &inst.name);
    (calib, pins)
}

fn sample_prime_points(
    inst: &PrimeInstance,
) -> Vec<crypto_lib::cryptanalysis::ic_boundary::PrimePoint> {
    let g = inst.generator_point();
    let mut ops = GroupOps::default();
    (1..=8u64).map(|k| inst.curve.mul(&mut ops, g, k)).collect()
}

/// The logarithm a configuration's `rep`-th repeat plants.
fn planted_log(seed: u64, rep: usize, r: u64) -> u64 {
    prime_workload::scalar_for(&[], seed, rep, r)
}

/// One counted rho run.
#[derive(serde::Serialize)]
struct RhoRun {
    planted: u64,
    seed: u64,
    s: f64,
    /// Walk operations over `√r`: the part the `√(πr/2A)` floor is about.
    s_walk: f64,
    steps: u64,
    steps_over_expected: f64,
    verified: bool,
}

/// **The method boundary, measured on the instance.**  A counted Pollard
/// rho run on the logarithms the configurations plant, several walks
/// averaged because one rho run's cost is a draw from a wide
/// distribution.
#[derive(serde::Serialize)]
struct RhoReference {
    method: String,
    /// Automorphisms the walk uses: `2` for the negation map, `2n` for
    /// the signed Frobenius, `1` for the plain walk.
    automorphisms: u32,
    runs: usize,
    mean_s: f64,
    min_s: f64,
    max_s: f64,
    mean_s_walk: f64,
    all_verified: bool,
    per_run: Vec<RhoRun>,
}

/// `runs` rho runs of one walk on the configurations' planted
/// logarithms.  `walk(target, planted, seed, max_steps)` runs one; the
/// seeds and targets are the same for every walk, so two references on
/// one instance are paired.
#[allow(clippy::too_many_arguments)]
fn rho_reference_for<G: CountedGroup>(
    g: &G,
    generator: G::Elt,
    r: u64,
    seed: u64,
    repeats: usize,
    runs: usize,
    frozen_scalars: &[u64],
    mut walk: impl FnMut(G::Elt, u64, u64, u64) -> RhoResult,
) -> Option<RhoReference> {
    if runs == 0 || r < 3 {
        return None;
    }
    let max_steps = (generic_floor_ops(r as f64, 1.0) * 64.0) as u64 + 4096;
    let mut per_run = Vec::with_capacity(runs);
    let (mut method, mut automorphisms) = (String::new(), 1);
    for k in 0..runs {
        let planted = prime_workload::scalar_for(frozen_scalars, seed, k % repeats.max(1), r);
        let mut ops = GroupOps::default();
        let target = g.mul(&mut ops, generator, planted);
        let run_seed = seed ^ (0x5248_4F00 + k as u64);
        let res = walk(target, planted, run_seed, max_steps);
        method = res.method.clone();
        automorphisms = res.automorphisms;
        per_run.push(RhoRun {
            planted,
            seed: run_seed,
            s: res.s,
            s_walk: res.s_walk,
            steps: res.steps,
            steps_over_expected: res.steps_over_expected,
            verified: res.verified && res.recovered == Some(planted),
        });
    }
    let s: Vec<f64> = per_run.iter().map(|r| r.s).collect();
    Some(RhoReference {
        method,
        automorphisms,
        runs,
        mean_s: s.iter().sum::<f64>() / runs as f64,
        min_s: s.iter().copied().fold(f64::INFINITY, f64::min),
        max_s: s.iter().copied().fold(0.0, f64::max),
        mean_s_walk: per_run.iter().map(|r| r.s_walk).sum::<f64>() / runs as f64,
        all_verified: per_run.iter().all(|r| r.verified),
        per_run,
    })
}

/// The references an instance is priced against.
struct RhoReferences {
    /// The matched reference: the `vs rho` column divides by its mean.
    matched: Option<RhoReference>,
    /// The plain walk (`A = 1`) every run was priced against through
    /// ledger §17, on the same seeds: the before mark.
    plain: Option<RhoReference>,
    /// The other eligible automorphism-aware walks that were run on the
    /// same seeds (Koblitz curves), kept beside the one chosen.
    candidates: Vec<RhoReference>,
    /// How the matched reference was chosen.
    rule: &'static str,
}

/// **The matched rho** (accounting contract, `comparison_contract.rho`):
/// the negation map on the prime and random binary curves; on a Koblitz
/// curve both eligible walks — the repository's signed-Frobenius walk
/// (`A = 2n`) and the negation walk — and the one with the lower mean
/// `S`, because on toy subgroups the signed walk's set-up (thirty-two
/// parallel walks started by scalar multiplications) outweighs what
/// the Frobenius saves.  The plain walk rides along as the before mark.
fn matched_rho(
    instance: &Instance,
    seed: u64,
    repeats: usize,
    runs: usize,
    frozen_scalars: &[u64],
) -> RhoReferences {
    match instance {
        Instance::Prime(i) => {
            let (g, gen, r) = (&i.curve, i.generator_point(), i.r);
            RhoReferences {
                matched: rho_reference_for(
                    g,
                    gen,
                    r,
                    seed,
                    repeats,
                    runs,
                    frozen_scalars,
                    |t, _, s, cap| rho_reference_negation(g, gen, t, r, s, cap),
                ),
                plain: rho_reference_for(
                    g,
                    gen,
                    r,
                    seed,
                    repeats,
                    runs,
                    frozen_scalars,
                    |t, _, s, cap| rho_reference(g, gen, t, r, s, cap),
                ),
                candidates: Vec::new(),
                rule: "negation map (A = 2): the only eligible automorphism of this curve",
            }
        }
        Instance::Wide255 => RhoReferences {
            matched: None,
            plain: None,
            candidates: Vec::new(),
            rule: "no matched rho reference is wired for the 255-bit wide group",
        },
        Instance::Binary(i) => {
            let bg = BinaryGroup(&i.fast);
            let (gen, r) = (i.generator, i.r);
            let negation =
                rho_reference_for(&bg, gen, r, seed, repeats, runs, &[], |t, _, s, cap| {
                    rho_reference_negation(&bg, gen, t, r, s, cap)
                });
            let plain = rho_reference_for(&bg, gen, r, seed, repeats, runs, &[], |t, _, s, cap| {
                rho_reference(&bg, gen, t, r, s, cap)
            });
            if i.koblitz.is_none() {
                return RhoReferences {
                    matched: negation,
                    plain,
                    candidates: Vec::new(),
                    rule: "negation map (A = 2): the only eligible automorphism of this curve",
                };
            }
            let signed =
                rho_reference_for(&bg, gen, r, seed, repeats, runs, &[], |t, planted, s, _| {
                    signed_frobenius_rho(i, t, planted, s)
                        .expect("a Koblitz instance carries its curve")
                });
            let mut candidates: Vec<RhoReference> = signed.into_iter().chain(negation).collect();
            // The cheaper of the eligible walks, among those that verified.
            let best = candidates
                .iter()
                .enumerate()
                .filter(|(_, c)| c.all_verified)
                .min_by(|a, b| a.1.mean_s.total_cmp(&b.1.mean_s))
                .map(|(k, _)| k);
            let matched = best.map(|k| candidates.remove(k));
            RhoReferences {
                matched,
                plain,
                candidates,
                rule: "Koblitz curve: the signed-Frobenius walk (A = 2n) and the negation walk (A = 2) on the same seeds; the lower mean S prices the column, the other is kept in rho_reference_candidates",
            }
        }
    }
}

/// One prime-field configuration, over `repeats` targets.
/// The wide Curve25519 path: the relation phase runs, no relation exists, and
/// the row is `exhausted`.  It exists so `ic bench`/`ic sweep` have an honest
/// 255-bit measurement instead of a refusal.
fn run_wide255(specs: &[PipelineSpec], args: &BenchArgs) -> Result<Value, String> {
    let size_of = |spec: &PipelineSpec| -> usize {
        spec.factor_base
            .split([':', ','])
            .find_map(|kv| kv.strip_prefix("size="))
            .and_then(|v| v.parse().ok())
            .unwrap_or(1024)
    };
    let mut rows = Vec::new();
    for spec in specs {
        for rep in 0..args.repeats.max(1) {
            let seed = args.seed ^ (rep as u64).wrapping_mul(0x9E37_79B9);
            rows.push(scan_row(size_of(spec), args.max_trials, seed));
        }
    }
    Ok(json!({
        "schema_version": 1,
        "operation": "bench",
        "status": "complete",
        "instance": "curve25519-wide",
        "regime": "prime",
        "rows": rows,
        "configurations_skipped": [],
        "rho_reference": Value::Null,
        "calibration": Value::Null,
        "what_this_is": "The real 255-bit Curve25519 relation phase, counted. With N base points and T probes the expected hits are T·N/ℓ, so no relation exists at any feasible size; the row is exhausted, not a solve.",
        "what_this_is_not": [
            "not a solved ECDLP: no relation was found",
            "not a speed claim: operation counts only",
            "not a claim about any deployed key",
        ],
    }))
}

fn run_prime(
    inst: &PrimeInstance,
    spec: &PipelineSpec,
    args: &BenchArgs,
    calib: &Calibration,
    rho_s: Option<f64>,
) -> Result<Vec<RunReport>, String> {
    let fb_name = spec.factor_base.as_str();
    let or_name = spec.oracle.as_str();
    let abscissa = PrimeAbscissaBase { instance: inst };
    let interval = PrimeIntervalBase { instance: inst };
    let orbit = GlvOrbitBase { instance: inst };
    let archive = PrimeArchiveBase { instance: inst };
    let known_log = KnownLogBase;
    let multiplier = CmMultiplierBase { instance: inst };
    let hashed = HashedAffineBase { instance: inst };
    let kummer = PrimeKummerBase { instance: inst };
    let dickson = PrimeDicksonBase { instance: inst };
    let isogeny = PrimeIsogenyBase { instance: inst };
    let base: &dyn FactorBaseBuilder<_> = match fb_name {
        "archive" => &archive,
        "prime-abscissa" => &abscissa,
        "prime-interval" => &interval,
        "glv-orbit" => &orbit,
        "known-log" => &known_log,
        "cm-multiplier" => &multiplier,
        "hashed-affine" => &hashed,
        "prime-kummer" => &kummer,
        "prime-dickson" => &dickson,
        "prime-isogeny" => &isogeny,
        other => {
            return Err(format!(
                "factor base `{other}` is not available on a prime-field curve; try prime-abscissa, prime-interval, glv-orbit, known-log, cm-multiplier, hashed-affine, prime-kummer, prime-dickson or prime-isogeny"
            ))
        }
    };
    let mut out = Vec::new();
    for rep in 0..args.repeats.max(1) {
        let mut ops = GroupOps::default();
        let g = inst.generator_point();
        let planted = prime_workload::scalar_for(&args.workload_scalars, spec.seed, rep, inst.r);
        let q = inst.curve.mul(&mut ops, g, planted);
        let ctx = InstanceCtx {
            group: &inst.curve,
            generator: g,
            target: q,
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: None,
        };
        let mut spec = spec.clone();
        spec.seed = spec.seed.wrapping_add(rep as u64 * 0x9E37);
        let m = spec.oracle_params.u64_or("m", 2)? as u32;
        let mut subtract = SubtractOracle;
        let mut mitm = MitmOracle::new(m);
        let mut batch = PrimeBatchMitmOracle::new();
        let mut blocked = PrimeBatchMitmOracle::blocked();
        let mut rootfind = RootfindSubtractOracle::new(m, inst);
        let mut rootfind_floor = if or_name == "rootfind-floor-batch-v1" {
            RootfindFloorOracle::new_batch_v1(m, inst)
        } else if or_name == "rootfind-floor-batch-v2" {
            let threads = spec.oracle_params.u64_or("threads", 8)? as usize;
            RootfindFloorOracle::new_batch_v2(m, inst, threads)
        } else {
            RootfindFloorOracle::new(m, inst)
        };
        let mut rootfind_kmitm = if or_name == "rootfind-kmitm-batch-v1" {
            RootfindKMitmOracle::new_prime_batch_v1(m, inst)
        } else {
            RootfindKMitmOracle::new_prime(m, inst)
        };
        let mut rootfind_gpu = if or_name == "rootfind-gpu-batch-v1" {
            crypto_lib::cryptanalysis::ic_framework::rootfind_gpu::RootfindSubtractGpuOracle::new_batch_v1(
                m, inst,
            )
        } else {
            crypto_lib::cryptanalysis::ic_framework::rootfind_gpu::RootfindSubtractGpuOracle::new(
                m, inst,
            )
        };
        let mut hashed = HashedTensorOracle::new();
        let mut pkm_mixed =
            crypto_lib::cryptanalysis::ic_framework::pkm_mixed::PkmMixedOracle::new(m);
        let mut genroot = GenRootOracle::new(m);
        let mut indexed_s3 = IndexedResultantOracle::default();
        // Built on the base's own tower, so it refuses any other base.
        let mut pkm = match or_name {
            "pkm-semaev" => Some(PkmSemaevOracle::from_spec(m, &spec, inst)?),
            _ => None,
        };
        let oracle: &mut dyn DecompositionOracle<_> = match or_name {
            "indexed-s3" => &mut indexed_s3,
            "pkm-semaev" => pkm.as_mut().expect("built above"),
            "pkm-mixed" => &mut pkm_mixed,
            "subtract" => &mut subtract,
            "mitm" => &mut mitm,
            "mitm-prime-batch" => &mut batch,
            "mitm-prime-blocked" => &mut blocked,
            "rootfind-subtract" => &mut rootfind,
            "rootfind-floor" | "rootfind-floor-batch-v1" | "rootfind-floor-batch-v2" => {
                &mut rootfind_floor
            }
            "rootfind-kmitm" | "rootfind-kmitm-batch-v1" => &mut rootfind_kmitm,
            "rootfind-subtract-gpu" | "rootfind-gpu-batch-v1" => &mut rootfind_gpu,
            "hashed-tensor" => &mut hashed,
            "genroot" => &mut genroot,
            other => {
                return Err(format!(
                    "oracle `{other}` is not available on a prime-field curve; try subtract, mitm, \
                     mitm-prime-batch, mitm-prime-blocked, rootfind-subtract, rootfind-floor, \
                     rootfind-floor-batch-v1, rootfind-floor-batch-v2, rootfind-kmitm, \
                     rootfind-kmitm-batch-v1, rootfind-subtract-gpu, rootfind-gpu-batch-v1, \
                     hashed-tensor, genroot, indexed-s3 or pkm-semaev"
                ))
            }
        };
        out.push(run_traced(
            &ctx, &spec, base, oracle, planted, calib, rho_s,
        )?);
    }
    Ok(out)
}

/// One binary or Koblitz configuration, over `repeats` targets.
fn run_binary(
    inst: &BinaryInstance,
    spec: &PipelineSpec,
    args: &BenchArgs,
    calib: &Calibration,
    rho_s: Option<f64>,
    frozen: &mut Vec<Value>,
) -> Result<Vec<RunReport>, String> {
    let fb_name = spec.factor_base.as_str();
    let or_name = spec.oracle.as_str();
    let g = BinaryGroup(&inst.fast);
    if fb_name == "archive" && matches!(or_name, "mitm-frobenius" | "mitm-frobenius-counted") {
        if inst.koblitz.is_none() {
            return Err("archive Frobenius oracle requires a certified Koblitz instance".into());
        }
        if spec.factor_base_params.get("symmetry") != Some("frobenius") {
            return Err("archive Frobenius oracle requires --archive-symmetry frobenius (including closure verification)".into());
        }
    }
    let archive = BinaryArchiveBase { instance: inst };
    let subspace = BinarySubspaceBase { instance: inst };
    let orbit = KoblitzOrbitBase { instance: inst };
    let trace_zero = KoblitzTraceZeroBase { instance: inst };
    let symmetrised_base = KoblitzSymmetrisedBase { instance: inst };
    let compact_orbit = CompactOrbitScanBase { instance: inst };
    let closure = KoblitzClosureBase { instance: inst };
    let multiplier = BinaryMultiplierBase { instance: inst };
    let base: &dyn FactorBaseBuilder<BinaryGroup> = match fb_name {
        "archive" => &archive,
        "binary-multiplier" => &multiplier,
        "koblitz-closure" => &closure,
        "binary-subspace" => &subspace,
        "koblitz-orbit" => &orbit,
        "koblitz-trace-zero" => &trace_zero,
        "koblitz-symmetrised" => &symmetrised_base,
        "compact-orbit-scan" => &compact_orbit,
        other => {
            return Err(format!(
                "factor base `{other}` is not available on a binary curve; try binary-subspace, koblitz-orbit, koblitz-trace-zero, koblitz-symmetrised or compact-orbit-scan"
            ))
        }
    };
    let mut out = Vec::new();
    for rep in 0..args.repeats.max(1) {
        let mut ops = GroupOps::default();
        let planted = planted_log(spec.seed, rep, inst.r);
        let q = g.mul(&mut ops, inst.generator, planted);
        let ctx = InstanceCtx {
            group: &g,
            generator: inst.generator,
            target: q,
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: Some(inst.n),
        };
        let mut spec = spec.clone();
        spec.seed = spec.seed.wrapping_add(rep as u64 * 0x9E37);
        // The base does not depend on the target, so the first repeat's
        // is the one every repeat ran over.
        if rep == 0 && args.factor_base_out.is_some() {
            let mut doc = frozen_factor_base(inst, &spec, base, &ctx)?;
            doc["configuration"] = json!(spec.label());
            frozen.push(doc);
        }
        let m = spec.oracle_params.u64_or("m", 2)? as u32;
        // The symmetrised oracle rebuilds F_u from the base's divisor and
        // checks it point for point; spare the user typing it twice.
        if or_name == "symmetrised" && spec.oracle_params.get("divisor").is_none() {
            if let Some(d) = spec.factor_base_params.get("divisor") {
                let d = d.to_string();
                spec.oracle_params.set("divisor", d);
            }
        }
        let mut subtract = SubtractOracle;
        let mut subtract_mu4_fast = (or_name == "subtract-mu4-fast").then(|| {
            crypto_lib::cryptanalysis::ic_framework::mu4_subtract_fast::FastMu4SubtractOracle::new(
                inst, m,
            )
        });
        let mut subtract_mu4 = (or_name == "subtract-mu4").then(|| {
            crypto_lib::cryptanalysis::ic_framework::mu4_subtract::Mu4SubtractOracle::with_summands(
                inst, m,
            )
        });
        let mut subtract_binary =
            crypto_lib::cryptanalysis::ic_framework::binary_subtract::BinarySubtractOracle::new();
        let mut mitm = MitmOracle::new(m);
        let mut frob = FrobeniusMitmOracle::new(m, inst);
        let mut frob_counted = FrobeniusMitmOracle::new_counted(m, inst);
        let mut symmetrised = match or_name {
            "symmetrised" => Some(SymmetrisedOracle::new(m, inst)),
            _ => None,
        };
        let mut algebraic = match or_name {
            "descent-algebraic" => {
                let raw = spec.solver.as_deref().unwrap_or(
                    crypto_lib::cryptanalysis::ic_framework::solvers::DEFAULT_DESCENT_SOLVER,
                );
                let (sname, sparams) = parse_plugin(raw)?;
                let budget = (spec.solver_budget_seconds > 0)
                    .then(|| std::time::Duration::from_secs(spec.solver_budget_seconds));
                Some(DescentAlgebraicOracle::new(
                    m,
                    inst,
                    solver_by_name(&sname)?,
                    sparams,
                    budget,
                ))
            }
            _ => None,
        };
        let mut chained = match or_name {
            "chained-x" => Some(ChainedXOracle::new(m, inst)),
            _ => None,
        };
        let mut genroot = GenRootOracle::new(m);
        let oracle: &mut dyn DecompositionOracle<BinaryGroup> = match or_name {
            "genroot" => &mut genroot,
            "subtract" => &mut subtract,
            "subtract-binary-batch" => &mut subtract_binary,
            "subtract-mu4" => subtract_mu4.as_mut().expect("built above"),
            "subtract-mu4-fast" => subtract_mu4_fast.as_mut().expect("built above"),
            "mitm" => &mut mitm,
            "mitm-frobenius" => &mut frob,
            "mitm-frobenius-counted" => &mut frob_counted,
            "descent-algebraic" => algebraic.as_mut().expect("built above"),
            "symmetrised" => symmetrised.as_mut().expect("built above"),
            "chained-x" => chained.as_mut().expect("built above"),
            other => return Err(format!("oracle `{other}` is not available here")),
        };
        out.push(run_traced(
            &ctx, &spec, base, oracle, planted, calib, rho_s,
        )?);
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn run_traced<G: CountedGroup>(
    ctx: &InstanceCtx<G>,
    spec: &PipelineSpec,
    base: &dyn FactorBaseBuilder<G>,
    oracle: &mut dyn DecompositionOracle<G>,
    planted: u64,
    calib: &Calibration,
    rho_s: Option<f64>,
) -> Result<RunReport, String> {
    if super::progress::enabled() {
        super::progress::line(format_args!(
            "bench: {}; factor base {}; oracle {}; matrix {}",
            ctx.name, spec.factor_base, spec.oracle, spec.linalg
        ));
        if super::progress::level() >= 2 {
            super::progress::line(format_args!(
                "bench: G = {:?}; Q = {:?}",
                ctx.generator, ctx.target
            ));
        }
        if spec.targets == Targets::Residual {
            super::progress::line(format_args!("bench: residual collector reports setup and final rank; per-query equations are unavailable for this query law"));
        }
        run_pipeline_with_progress(
            ctx,
            spec,
            base,
            oracle,
            planted,
            calib,
            rho_s,
            &mut |event| super::progress::pipeline(event, spec.max_trials, ctx.cofactor, ctx.r),
        )
    } else {
        run_pipeline(ctx, spec, base, oracle, planted, calib, rho_s)
    }
}

/// The instance a sweep runs every configuration on, built once.
#[allow(clippy::large_enum_variant)]
enum Instance {
    Prime(PrimeInstance),
    Binary(BinaryInstance),
    /// The real 255-bit Curve25519 group (`--bits 255 --family curve25519`).
    Wide255,
}

impl Instance {
    fn name(&self) -> &str {
        match self {
            Instance::Prime(i) => &i.name,
            Instance::Binary(i) => &i.name,
            Instance::Wide255 => "curve25519-wide",
        }
    }

    fn representation_json(&self) -> Result<Option<Value>, String> {
        match self {
            Instance::Prime(i) => i.representation_json(),
            _ => Ok(None),
        }
    }
}

/// A sweep file: one instance, and either an explicit list of
/// configurations or a matrix to take the product of.
#[derive(serde::Deserialize)]
struct SweepFile {
    instance: SweepInstance,
    #[serde(default)]
    repeats: Option<usize>,
    #[serde(default)]
    seed: Option<u64>,
    #[serde(default)]
    max_trials: Option<u64>,
    /// Explicit configurations, each a map of stage to plug-in spec.
    #[serde(default)]
    configurations: Vec<std::collections::BTreeMap<String, String>>,
    /// A matrix: every combination of the listed choices is run.
    #[serde(default)]
    matrix: std::collections::BTreeMap<String, Vec<String>>,
}

#[derive(serde::Deserialize)]
struct SweepInstance {
    regime: String,
    degree: u32,
    /// `prime` only: the curve family (`generic`, `j0`, `j1728`, `d7`,
    /// `d8`); the `--family` default when absent.
    #[serde(default)]
    family: Option<String>,
    /// `char2` only: the largest cofactor the random curve may have;
    /// the `--max-cofactor` default when absent.
    #[serde(default)]
    max_cofactor: Option<u64>,
}

/// Every combination of the matrix, in a stable order.
fn expand_matrix(
    matrix: &std::collections::BTreeMap<String, Vec<String>>,
) -> Vec<std::collections::BTreeMap<String, String>> {
    let mut out = vec![std::collections::BTreeMap::new()];
    for (key, choices) in matrix {
        if choices.is_empty() {
            continue;
        }
        let mut next = Vec::with_capacity(out.len() * choices.len());
        for base in &out {
            for choice in choices {
                let mut row = base.clone();
                row.insert(key.clone(), choice.clone());
                next.push(row);
            }
        }
        out = next;
    }
    out
}

fn spec_from(
    cfg: &std::collections::BTreeMap<String, String>,
    defaults: &BenchArgs,
) -> Result<PipelineSpec, String> {
    let fb = cfg
        .get("factor_base")
        .cloned()
        .or_else(|| defaults.factor_base.clone())
        .or_else(|| defaults.archive_manifest.as_ref().map(|_| "archive".into()))
        .ok_or("a configuration needs a `factor_base`")?;
    let or = cfg
        .get("oracle")
        .cloned()
        .or_else(|| defaults.oracle.clone())
        .ok_or("a configuration needs an `oracle`")?;
    let tg = cfg
        .get("targets")
        .cloned()
        .unwrap_or_else(|| defaults.targets.clone());
    let (fb_name, mut fb_params) = parse_plugin(&fb)?;
    let (or_name, mut or_params) = parse_plugin(&or)?;
    if fb_name == "archive" {
        if let (Some(root), Some(id)) = (&defaults.archive_store, &defaults.archive_manifest) {
            fb_params.set("store", root.to_string_lossy().into_owned());
            fb_params.set("manifest", id.clone());
        }
    }
    if let Some(selected) = &defaults.archive_symmetry {
        if fb_name != "archive" {
            return Err("--archive-symmetry requires the archive factor base".into());
        }
        if fb_params
            .get("symmetry")
            .is_some_and(|value| value != selected)
        {
            return Err("conflicting archive symmetry selections".into());
        }
        fb_params.set("symmetry", selected.clone());
    }
    if defaults.audit_rank {
        or_params.set("audit_rank", "true");
    }
    // The large-prime flags are defaults for the Frobenius table oracle;
    // a configuration that names them itself wins.
    if matches!(
        or_name.as_str(),
        "mitm-frobenius" | "mitm-frobenius-counted"
    ) {
        if let Some(lp) = defaults.large_primes {
            if or_params.get("large_primes").is_none() {
                or_params.set("large_primes", lp.to_string());
            }
        }
        if let Some(c) = defaults.lp_domain_factor {
            if or_params.get("lp_domain_factor").is_none() {
                or_params.set("lp_domain_factor", c.to_string());
            }
        }
    } else if defaults.large_primes.is_some()
        || defaults.lp_domain_factor.is_some()
        || or_params.get("large_primes").is_some()
        || or_params.get("lp_domain_factor").is_some()
    {
        return Err("large-prime options require mitm-frobenius or mitm-frobenius-counted; no generic prime/binary residual collector is registered".into());
    }
    Ok(PipelineSpec {
        factor_base: fb_name,
        factor_base_params: fb_params,
        oracle: or_name,
        oracle_params: or_params,
        solver: cfg
            .get("solver")
            .cloned()
            .or_else(|| defaults.solver.clone()),
        solver_params: Params::default(),
        targets: Targets::parse(&tg)?,
        linalg: cfg
            .get("linalg")
            .cloned()
            .unwrap_or_else(|| defaults.linalg.clone()),
        max_trials: defaults.max_trials,
        seed: defaults.seed,
        solver_budget_seconds: defaults.solver_budget_seconds,
    })
}

fn parse_efd_u64(value: &str) -> Result<u64, String> {
    let value = value.trim();
    if let Some(hex) = value
        .strip_prefix("0x")
        .or_else(|| value.strip_prefix("0X"))
    {
        u64::from_str_radix(hex, 16).map_err(|_| format!("bad integer {value}"))
    } else {
        value
            .parse::<u64>()
            .map_err(|_| format!("bad integer {value}"))
    }
}

fn parse_efd_params(items: &[String]) -> Result<std::collections::BTreeMap<String, u64>, String> {
    let mut out = std::collections::BTreeMap::new();
    for item in items {
        let (name, value) = item
            .split_once('=')
            .ok_or_else(|| format!("--efd-param expects NAME=VALUE, got {item}"))?;
        out.insert(name.trim().to_owned(), parse_efd_u64(value)?);
    }
    Ok(out)
}

fn parse_efd_coords(value: &str) -> Result<Vec<u64>, String> {
    value.split(',').map(parse_efd_u64).collect()
}

/// The instance `--bits`, `--char2-degree` or `--koblitz-degree` names.
fn build_instance(regime: &str, degree: u32, args: &BenchArgs) -> Result<Instance, String> {
    Ok(match regime {
        "archive" => {
            let root = args.archive_store.as_deref().ok_or("archive store required")?;
            let id = args.archive_manifest.as_deref().ok_or("archive manifest required")?;
            match archive::instance(root, id)? {
                ArchiveInstance::Prime(i) => Instance::Prime(i),
                ArchiveInstance::Binary(i) => Instance::Binary(*i),
            }
        }
        "prime" if args.family == "p31-subexp" => {
            if degree != 31 {
                return Err("--family p31-subexp requires --bits 31".into());
            }
            Instance::Prime(fp_p31_subexp_mersenne_instance())
        }
        "prime" if args.efd_model.is_some() => {
            let model = args.efd_model.as_deref().ok_or("--efd-model required")?;
            let p = parse_efd_u64(args.efd_p.as_deref().ok_or("--efd-model requires --efd-p")?)?;
            let order = parse_efd_u64(
                args.efd_order
                    .as_deref()
                    .ok_or("--efd-model requires --efd-order")?,
            )?;
            let generator = parse_efd_coords(
                args.efd_generator
                    .as_deref()
                    .ok_or("--efd-model requires --efd-generator")?,
            )?;
            Instance::Prime(PrimeInstance::from_efd(
                model,
                &args.efd_chart,
                p,
                &parse_efd_params(&args.efd_params)?,
                order,
                args.efd_cofactor,
                &generator,
                args.efd_lift,
            )?)
        }
        "prime" if args.family == "curve25519" && degree == 255 => {
            // The real curve, over the generic Fp256 backend.  The relation
            // phase runs; no relation exists at this size, so the row is an
            // honest `exhausted` measurement.
            Instance::Wide255
        }
        "prime" => Instance::Prime(if args.family == "curve25519" {
            // The Curve25519-family miniatures keep Curve25519's structure
            // (p ≡ 5 mod 8, #E = 8r, #E' = 4r', smallest Montgomery A) at a
            // field size the u64 engine can hold.
            curve25519_family_instance(degree).ok_or_else(|| {
                format!(
                    "no Curve25519-family miniature at {degree} bits (the committed ones are 20, 24, 28, 32, or 255 for the real curve)"
                )
            })?
        } else {
            match CmFamily::parse(&args.family)? {
                CmFamily::Generic => roster_prime_instance(degree)
                    .or_else(|| {
                        (8..=32)
                            .contains(&degree)
                            .then(|| find_prime_order_curve(degree, args.seed))
                    })
                    .ok_or_else(|| format!("no prime instance at {degree} bits"))?,
                family => generate_cm_instance(family, degree, args.seed, args.max_cofactor)?,
            }
        }),
        "char2" => Instance::Binary(
            random_binary_instance(degree, args.seed, args.max_cofactor).ok_or_else(|| {
                format!(
                    "no random binary instance at degree {degree} with cofactor at most {}",
                    args.max_cofactor
                )
            })?,
        ),
        "koblitz" => Instance::Binary(match (args.koblitz_a, args.model_b) {
            (Some(a), Some(b)) => koblitz_floor_instance(a, degree, b).ok_or_else(|| {
                format!(
                    "no curve y^2 + xy = x^3 + {a}x^2 + b with b = {b:#x} of the K_{a} class at degree {degree} (b is a bitmask in the sparse modulus)"
                )
            })?,
            (None, Some(_)) => return Err("--model-b needs --koblitz-a".into()),
            (Some(a), None) => koblitz_instance(a, degree)
                .ok_or_else(|| format!("no Koblitz instance K_{a} at degree {degree}"))?,
            (None, None) => koblitz_instance(1, degree)
                .or_else(|| koblitz_instance(0, degree))
                .ok_or_else(|| format!("no Koblitz instance at degree {degree}"))?,
        }),
        other => {
            return Err(format!(
                "unknown regime `{other}`; try prime, char2 or koblitz"
            ))
        }
    })
}

pub fn run(mut args: BenchArgs, json_only: bool) -> Result<Value, String> {
    if let Some(path) = &args.prime_workload {
        // Also check programmatic callers, which do not pass through clap.
        if args.bits.is_some()
            || args.char2_degree.is_some()
            || args.koblitz_degree.is_some()
            || args.archive_store.is_some()
            || args.archive_manifest.is_some()
            || args.efd_model.is_some()
            || args.sweep.is_some()
            || args.auto
        {
            return Err("--prime-workload requires an exclusive fixed prime curve source".into());
        }
        let validated = prime_workload::load(path)?;
        let curve = &validated.curve;
        let word = |s: &str| -> Result<u64, String> {
            use num_traits::ToPrimitive;
            factor_base::arithmetic::parse(s)
                .map_err(|e| e.to_string())?
                .to_u64()
                .ok_or_else(|| "workload integer exceeds u64".into())
        };
        let factor_base::arithmetic::FieldSpec::Prime { modulus } = &curve.spec.field else {
            return Err("prime workload has a nonprime field".into());
        };
        let mut inst = PrimeInstance {
            name: String::new(),
            curve: crypto_lib::cryptanalysis::ic_boundary::PrimeCurve {
                p: word(modulus)?,
                a: word(&curve.spec.a)?,
                b: word(&curve.spec.b)?,
            },
            group_order: word(&curve.spec.group_order)?,
            r: word(&curve.spec.subgroup_order)?,
            cofactor: word(&curve.spec.cofactor)?,
            generator: (
                word(&curve.spec.generator.x)?,
                word(&curve.spec.generator.y)?,
            ),
            representation: None,
        };
        inst.name = inst.curve_id().slug;
        // Cross-check the loaded target points through the actual solver backend.
        for target in &validated.document.targets {
            let mut ops = GroupOps::default();
            let point = inst
                .curve
                .mul(&mut ops, inst.generator_point(), target.scalar);
            if point.x != word(&target.point.x)? || point.y != word(&target.point.y)? {
                return Err("workload target differs between factory and solver arithmetic".into());
            }
        }
        args.workload_scalars = validated
            .document
            .targets
            .iter()
            .map(|t| t.scalar)
            .collect();
        args.repeats = args.workload_scalars.len();
        if args.rho_runs != 0 && args.rho_runs != args.repeats {
            return Err(format!(
                "fixed workloads require --rho-runs 0 or {} to cover every target",
                args.repeats
            ));
        }
        args.workload_instance = Some(inst);
        args.workload_curve_validation = Some(validated.curve.validation);
        args.workload_sha256 = Some(validated.sha256);
    }
    if args.auto && args.archive_manifest.is_some() {
        return Err("--auto cannot be combined with an archive source".into());
    }
    if args.list {
        let l = listing();
        if !json_only {
            eprintln!("{}", serde_json::to_string_pretty(&l).unwrap_or_default());
        }
        return Ok(json!({
            "schema_version": 1,
            "operation": "bench-list",
            "status": "complete",
            "registry": l,
        }));
    }

    // Validate the solver name up front, so a typo fails before a long
    // run rather than after it.
    if let Some(name) = &args.solver {
        let (n, params) = parse_plugin(name)?;
        solver_by_name(&n)?;
        validate_solver_params(&n, &params)?;
    }

    // Either a sweep file or the flags describe the work.
    let (instance_spec, configs, args) = match &args.sweep {
        Some(path) => {
            let raw = std::fs::read_to_string(path)
                .map_err(|e| format!("cannot read sweep file {}: {e}", path.display()))?;
            let file: SweepFile = serde_json::from_str(&raw)
                .map_err(|e| format!("sweep file {} is not valid: {e}", path.display()))?;
            let mut a = args.clone();
            if let Some(v) = file.repeats {
                a.repeats = v;
            }
            if let Some(v) = file.seed {
                a.seed = v;
            }
            if let Some(v) = file.max_trials {
                a.max_trials = v;
            }
            if let Some(v) = file.instance.max_cofactor {
                a.max_cofactor = v;
            }
            if let Some(v) = &file.instance.family {
                a.family = v.clone();
            }
            let mut configs = file.configurations.clone();
            configs.extend(expand_matrix(&file.matrix));
            if configs.is_empty() {
                return Err("the sweep file lists no configurations and no matrix".into());
            }
            (
                (file.instance.regime.clone(), file.instance.degree),
                configs,
                a,
            )
        }
        None => {
            let (regime, degree) = if let Some(inst) = &args.workload_instance {
                ("prime".to_string(), u64::BITS - inst.r.leading_zeros())
            } else if args.efd_model.is_some() {
                let p = parse_efd_u64(
                    args.efd_p
                        .as_deref()
                        .ok_or("--efd-model requires --efd-p")?,
                )?;
                ("prime".to_string(), u64::BITS - p.leading_zeros())
            } else if args.archive_manifest.is_some() {
                ("archive".to_string(), 0)
            } else {
                match (args.bits, args.char2_degree, args.koblitz_degree) {
                    (Some(b), None, None) => ("prime".to_string(), b),
                    (None, Some(n), None) => ("char2".to_string(), n),
                    (None, None, Some(n)) => ("koblitz".to_string(), n),
                    _ => return Err("choose exactly one curve source (see ic bench --help)".into()),
                }
            };
            let mut one = std::collections::BTreeMap::new();
            if let Some(v) = &args.factor_base {
                one.insert("factor_base".to_string(), v.clone());
            }
            if let Some(v) = &args.oracle {
                one.insert("oracle".to_string(), v.clone());
            }
            one.insert("targets".to_string(), args.targets.clone());
            ((regime, degree), vec![one], args.clone())
        }
    };

    // `--auto`: the instance first, then the planner's stages for it.
    let mut early_instance = None;
    let mut plan_report = Value::Null;
    if !(args.native_weight.is_finite() && args.native_weight >= 0.0) {
        return Err(
            "--native-weight must be a finite number of GAE per native operation, at least 0"
                .into(),
        );
    }
    let (configs, args) = if args.auto {
        if args.sweep.is_some() {
            return Err(
                "--auto plans one configuration for one curve; it does not combine with --sweep"
                    .into(),
            );
        }
        let (regime, degree) = &instance_spec;
        let inst = build_instance(regime, *degree, &args)?;
        let profile = match &inst {
            Instance::Prime(i) => CurveProfile::of_prime(i),
            Instance::Binary(i) => CurveProfile::of_binary(i),
            Instance::Wide255 => return Err(
                "--auto has no planner profile for the 255-bit curve; give the stages explicitly"
                    .into(),
            ),
        };
        let plan = planner::plan(
            &profile,
            &PlanOptions {
                max_table_bytes: args.max_table_gib * (1u64 << 30) as f64,
                native_weight: args.native_weight,
                fast_targets: args.fast,
                ..PlanOptions::default()
            },
        );
        let mut a = args.clone();
        let chosen = |stage: &str| plan.get(stage).map(str::to_string);
        if a.factor_base.is_none() {
            a.factor_base = chosen("factor_base");
        }
        if a.oracle.is_none() {
            a.oracle = chosen("oracle");
        }
        if a.targets == "walk" {
            a.targets = chosen("targets").unwrap_or(a.targets);
        }
        if a.linalg == "incremental-gauss" {
            a.linalg = chosen("linalg").unwrap_or(a.linalg);
        }
        if !json_only {
            eprintln!("  plan ({}): {}", planner::PLANNER_VERSION, plan.verdict);
            for c in &plan.choices {
                eprintln!(
                    "    {:<12} {}  [{} · {:?}]",
                    c.stage, c.value, c.rule, c.support
                );
            }
            for w in &plan.warnings {
                eprintln!("    warning: {w}");
            }
        }
        if a.factor_base.is_none() || a.oracle.is_none() {
            return Err(format!(
                "no index-calculus recipe for this curve: {}",
                plan.verdict
            ));
        }
        let mut one = std::collections::BTreeMap::new();
        one.insert("factor_base".to_string(), a.factor_base.clone().unwrap());
        one.insert("oracle".to_string(), a.oracle.clone().unwrap());
        one.insert("targets".to_string(), a.targets.clone());
        plan_report = serde_json::to_value(&plan).unwrap_or(Value::Null);
        early_instance = Some(inst);
        (vec![one], a)
    } else {
        (configs, args)
    };

    // A sweep may override the CLI default solver per configuration.
    // Reject malformed SAT encoding before calibrations, rho or a target.
    for cfg in &configs {
        if let Some(raw) = cfg.get("solver").or(args.solver.as_ref()) {
            let (name, params) = parse_plugin(raw)?;
            solver_by_name(&name)?;
            validate_solver_params(&name, &params)?;
        }
    }

    // Parse every configuration's plug-in specs now too: a malformed one
    // (a `,` list, a missing `=`) fails before the instance, calibration
    // or rho reference rather than after them.
    let specs = configs
        .iter()
        .map(|cfg| spec_from(cfg, &args))
        .collect::<Result<Vec<_>, _>>()?;

    // A CUDA worker creates its context before it reads its first request (about 150 ms on an A100).  Start it
    // now, so that this overlaps the instance build, calibration and the rho reference instead of being waited
    // for by the first `fes-f2-gpu` call.  Only a configuration that will call it (`descent-algebraic` with that
    // solver) starts one.
    let default_solver = crypto_lib::cryptanalysis::ic_framework::solvers::DEFAULT_DESCENT_SOLVER;
    if specs.iter().any(|s| {
        s.oracle == "descent-algebraic"
            && s.solver
                .as_deref()
                .unwrap_or(default_solver)
                .split(':')
                .next()
                == Some("fes-f2-gpu")
    }) {
        crypto_lib::cryptanalysis::fes_gpu::prewarm_shared_server();
    }

    let (mut regime, degree) = instance_spec;
    let instance = match early_instance {
        Some(i) => i,
        None => match &args.workload_instance {
            Some(i) => Instance::Prime(i.clone()),
            None => build_instance(&regime, degree, &args)?,
        },
    };

    if let Instance::Wide255 = &instance {
        return run_wide255(&specs, &args);
    }

    if regime == "archive" {
        regime = match &instance {
            Instance::Prime(_) | Instance::Wide255 => "prime",
            Instance::Binary(i) if i.koblitz.is_some() => "koblitz",
            Instance::Binary(_) => "char2",
        }
        .into();
    }
    let (calib, pins) = match &instance {
        Instance::Prime(i) => {
            calibration_for(&i.curve, &sample_prime_points(i), "prime", &i.name, i.r)
        }
        Instance::Binary(i) => calibration_for_binary(i, &regime),
        Instance::Wide255 => unreachable!("the wide path returns before calibration"),
    };

    let started = std::time::Instant::now();
    // The method boundary on this instance, before any configuration:
    // every row's `vs rho` is its S over the matched reference's mean.
    let references = matched_rho(
        &instance,
        args.seed,
        args.repeats,
        args.rho_runs,
        &args.workload_scalars,
    );
    let rho = &references.matched;
    let rho_s = rho.as_ref().filter(|r| r.all_verified).map(|r| r.mean_s);
    if !json_only {
        if let Some(r) = rho {
            eprintln!(
                "  rho reference (A = {}): S = {:.3} (mean of {}, {:.3}–{:.3}){}",
                r.automorphisms,
                r.mean_s,
                r.runs,
                r.min_s,
                r.max_s,
                if r.all_verified {
                    ""
                } else {
                    " — a run failed to verify; the column is left empty"
                }
            );
        }
        if let Some(p) = &references.plain {
            eprintln!("  before mark, plain walk (A = 1): S = {:.3}", p.mean_s);
        }
        for c in &references.candidates {
            eprintln!("  also run (A = {}): S = {:.3}", c.automorphisms, c.mean_s);
        }
    }
    if args.factor_base_out.is_some() && matches!(instance, Instance::Prime(_)) {
        return Err("--factor-base-out freezes binary and Koblitz bases only".into());
    }
    let mut rows: Vec<RunReport> = Vec::new();
    let mut failures: Vec<Value> = Vec::new();
    let mut frozen: Vec<Value> = Vec::new();
    for spec in &specs {
        if !json_only {
            eprintln!("  {} …", spec.label());
        }
        // A configuration that does not apply to this regime is
        // reported, not fatal: a sweep over a matrix will contain
        // combinations that do not exist, and the useful output is the
        // ones that do plus a note on the ones that do not.
        let outcome = match &instance {
            Instance::Prime(i) => run_prime(i, spec, &args, &calib, rho_s),
            Instance::Binary(i) => run_binary(i, spec, &args, &calib, rho_s, &mut frozen),
            Instance::Wide255 => unreachable!("the wide path returns before the row loop"),
        };
        match outcome {
            Ok(mut got) => rows.append(&mut got),
            Err(why) => failures.push(json!({"configuration": spec.label(), "why": why})),
        }
    }

    if let Some(path) = &args.factor_base_out {
        let doc = json!({
            "schema_version": 1,
            "operation": "bench-factor-bases",
            "instance": instance.name(),
            "seed": args.seed,
            "factor_bases": frozen,
        });
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .map_err(|e| format!("cannot create {}: {e}", path.display()))?;
        serde_json::to_writer_pretty(file, &doc).map_err(|e| e.to_string())?;
    }
    let all_verified = failures.is_empty() && !rows.is_empty() && rows.iter().all(|r| r.verified);
    let markdown = format_markdown(&rows);
    if !json_only {
        eprintln!("\n{markdown}");
        for f in &failures {
            eprintln!("  skipped: {}", f["configuration"].as_str().unwrap_or("?"));
        }
    }
    let representation = instance.representation_json()?;
    let mut report = json!({
        "schema_version": 1,
        "operation": "bench",
        "status": if all_verified { "complete" } else { "incomplete" },
        "cost_qualification": rows.iter().find_map(|r| r.cost_qualification.as_ref()),
        "what_this_is": "Index-calculus configurations -- each a choice of factor base, target source, decomposition oracle, polynomial solver and relation matrix -- run end to end against a planted logarithm, with counted phase costs in group-addition equivalents divided by sqrt(r); consult cost_qualification for unpriced work.",
        "what_this_is_not": [
            "not a speed claim: a configuration on a known-answer instance is a measurement, and a comparison needs the matched reference rows AGENTS.md section 1 asks for",
            "not a wall-clock benchmark: operation counts are the metric, wall time rides along",
            "not a claim about any deployed curve"
        ],
        "instance": instance.name(),
        "prime_workload_sha256": args.workload_sha256,
        "prime_workload_curve_validation": args.workload_curve_validation,
        "frozen_target_scalars": args.workload_scalars,
        "regime": regime,
        // The conversion every non-addition unit was priced at, so a
        // frozen report re-derives its own GAE: nanoseconds per unit on
        // this host, with the units the repository's table pinned over
        // the measurement named apart from the ones left measured.
        "calibration": calib,
        "calibration_pins": pins,
        "rho_reference": rho,
        "rho_reference_rule": references.rule,
        "rho_reference_plain": references.plain,
        "rho_reference_candidates": references.candidates,
        "configurations_run": rows.len(),
        "configurations_skipped": failures,
        "all_verified": all_verified,
        "elapsed_seconds": started.elapsed().as_secs_f64(),
        "markdown": markdown,
        "rows": rows,
        "plan": plan_report,
    });
    if let Some(representation) = representation {
        report["representation"] = representation;
    }
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    #[derive(Parser)]
    struct Cli {
        #[command(flatten)]
        bench: BenchArgs,
    }

    fn bench_args(flags: &[&str]) -> BenchArgs {
        Cli::parse_from(std::iter::once("ic-bench").chain(flags.iter().copied())).bench
    }

    #[test]
    fn mu4_oracle_dispatches_through_binary_tooling() {
        let inst = koblitz_instance(1, 11).unwrap();
        let mut spec = PipelineSpec {
            factor_base: "binary-subspace".into(),
            oracle: "subtract-mu4".into(),
            targets: Targets::Walk,
            max_trials: 200_000,
            seed: 7,
            ..Default::default()
        };
        spec.factor_base_params.set("dimension", "5");
        let rows = run_binary(
            &inst,
            &spec,
            &bench_args(&[]),
            &Calibration::default(),
            Some(1.0),
            &mut Vec::new(),
        )
        .unwrap();
        assert_eq!(rows.len(), 1);
        assert!(rows[0].verified);
        assert!(rows[0].cost_qualification.is_some());
        assert!(rows[0].s_over_rho.is_none());
    }

    #[test]
    fn fast_mu4_oracle_dispatches_through_binary_tooling() {
        let inst = koblitz_instance(1, 11).unwrap();
        let mut spec = PipelineSpec {
            factor_base: "binary-subspace".into(),
            oracle: "subtract-mu4-fast".into(),
            targets: Targets::Walk,
            max_trials: 200_000,
            seed: 7,
            ..Default::default()
        };
        spec.factor_base_params.set("dimension", "5");
        let rows = run_binary(
            &inst,
            &spec,
            &bench_args(&[]),
            &Calibration::default(),
            Some(1.0),
            &mut Vec::new(),
        )
        .unwrap();
        assert_eq!(rows.len(), 1);
        assert!(rows[0].verified);
        assert!(rows[0].cost_qualification.is_some());
        assert!(rows[0].s_over_rho.is_none());
    }

    #[test]
    fn mu4_oracle_is_listed_for_binary_curves_only() {
        let listing = listing();
        let stage = listing["stages"]
            .as_array()
            .unwrap()
            .iter()
            .find(|stage| stage["stage"] == "point decomposition")
            .unwrap();
        let entry = stage["plugins"]
            .as_array()
            .unwrap()
            .iter()
            .find(|entry| entry["name"] == "subtract-mu4")
            .unwrap();
        assert_eq!(entry["summands"], "2..4");
        let regimes = entry["regimes"].as_array().unwrap();
        assert!(regimes.iter().any(|v| v == "char2"));
        assert!(regimes.iter().any(|v| v == "koblitz"));
        assert!(!regimes.iter().any(|v| v == "prime"));
    }

    #[test]
    fn frozen_prime_workload_rejects_alternate_curve_and_repeat_flags() {
        for extra in [
            vec!["--bits", "14"],
            vec!["--repeats", "2"],
            vec!["--family", "j0"],
            vec!["--auto"],
        ] {
            let mut flags = vec!["ic-bench", "--prime-workload", "fixture.json"];
            flags.extend(extra);
            assert!(Cli::try_parse_from(flags).is_err());
        }
    }

    #[test]
    fn frozen_prime_workload_pairs_actual_ic_and_rho_targets() {
        let fixture: prime_workload::Workload = serde_json::from_str(include_str!(
            "../../../research/pkm_larger_scale_20261123/native/fixtures/toy-workload.json"
        ))
        .unwrap();
        let path =
            std::env::temp_dir().join(format!("ic-frozen-panel-{}.json", std::process::id()));
        let sha = fixture.write_new(&path).unwrap();
        let mut outputs = Vec::new();
        for seed in ["1", "98765"] {
            let args = bench_args(&[
                "--prime-workload",
                path.to_str().unwrap(),
                "--seed",
                seed,
                "--factor-base",
                "known-log:size=2",
                "--oracle",
                "subtract",
                "--max-trials",
                "1000",
                "--rho-runs",
                "8",
            ]);
            outputs.push(run(args, true).unwrap());
        }
        std::fs::remove_file(path).unwrap();
        let scalars: Vec<u64> = fixture.targets.iter().map(|t| t.scalar).collect();
        for output in &outputs {
            assert_eq!(output["prime_workload_sha256"], sha);
            assert_eq!(output["frozen_target_scalars"], json!(scalars));
            let rows = output["rows"].as_array().unwrap();
            assert_eq!(rows.len(), scalars.len());
            for (row, scalar) in rows.iter().zip(&scalars) {
                assert_eq!(row["recovered"], *scalar);
                assert_eq!(row["verified"], true);
            }
            for reference in ["rho_reference", "rho_reference_plain"] {
                let runs = output[reference]["per_run"].as_array().unwrap();
                assert_eq!(
                    runs.iter()
                        .map(|r| r["planted"].as_u64().unwrap())
                        .collect::<Vec<_>>(),
                    scalars
                );
            }
        }
        assert_eq!(outputs[0]["instance"], outputs[1]["instance"]);
    }

    #[test]
    fn archive_flags_bind_instance_and_base_without_parsing_the_path_as_a_plugin() {
        let args = bench_args(&[
            "--archive-store",
            "/tmp/cache,with spaces",
            "--archive-manifest",
            "abc",
            "--oracle",
            "subtract",
        ]);
        let spec = spec_from(&Default::default(), &args).unwrap();
        assert_eq!(spec.factor_base, "archive");
        assert_eq!(
            spec.factor_base_params.get("store"),
            Some("/tmp/cache,with spaces")
        );
        assert_eq!(spec.factor_base_params.get("manifest"), Some("abc"));
    }

    #[test]
    fn archive_flags_require_a_pair_and_reject_generated_instance_flags() {
        assert!(Cli::try_parse_from(["ic-bench", "--archive-manifest", "abc"]).is_err());
        assert!(Cli::try_parse_from([
            "ic-bench",
            "--archive-store",
            "/tmp/cache",
            "--archive-manifest",
            "abc",
            "--bits",
            "16"
        ])
        .is_err());
    }

    #[test]
    fn auto_cannot_replace_an_explicit_archive() {
        let flags = [
            "--archive-store",
            "/nonexistent-cache",
            "--archive-manifest",
            "abc",
        ];
        assert!(
            Cli::try_parse_from(std::iter::once("ic-bench").chain(flags).chain(["--auto"]))
                .is_err()
        );
        // Check callers that construct BenchArgs without clap as well, before
        // any archive lookup or calibration can occur.
        let mut args = bench_args(&flags);
        args.auto = true;
        assert!(run(args, true).unwrap_err().contains("archive source"));
    }

    #[test]
    fn symmetry_and_large_prime_options_are_explicit_and_never_ignored() {
        let mut args = bench_args(&[
            "--archive-store",
            "/tmp/cache",
            "--archive-manifest",
            "abc",
            "--archive-symmetry",
            "frobenius",
            "--oracle",
            "mitm-frobenius-counted:m=3",
            "--large-primes",
            "2",
            "--lp-domain-factor",
            "3",
        ]);
        let spec = spec_from(&Default::default(), &args).unwrap();
        assert_eq!(spec.factor_base_params.get("symmetry"), Some("frobenius"));
        assert_eq!(spec.oracle_params.get("large_primes"), Some("2"));
        assert_eq!(spec.oracle_params.get("lp_domain_factor"), Some("3"));
        args.oracle = Some("subtract".into());
        assert!(spec_from(&Default::default(), &args)
            .unwrap_err()
            .contains("large-prime options"));
        args.large_primes = None;
        args.lp_domain_factor = None;
        args.factor_base = Some("binary-subspace:dim=3".into());
        assert!(spec_from(&Default::default(), &args)
            .unwrap_err()
            .contains("archive factor base"));
        args.factor_base = Some("archive:symmetry=negation".into());
        assert!(spec_from(&Default::default(), &args)
            .unwrap_err()
            .contains("conflicting archive symmetry"));
        assert!(Cli::try_parse_from(["ic-bench", "--large-primes", "3"]).is_err());
        assert!(Cli::try_parse_from(["ic-bench", "--archive-symmetry", "frobenius"]).is_err());
    }

    /// `--model-b` without `--koblitz-a` is refused when the instance is
    /// chosen, before anything is built: a stand-in for "the long part of
    /// the run starts here".
    const INSTANCE_STAGE: [&str; 4] = ["--koblitz-degree", "17", "--model-b", "1"];

    /// The control: with every spec well formed, the run reaches the
    /// instance stage and stops there, so the test below is telling the
    /// two stages apart.
    #[test]
    fn a_well_formed_spec_reaches_the_instance_stage() {
        let mut flags = INSTANCE_STAGE.to_vec();
        flags.extend(["--factor-base", "koblitz-orbit:divisor=1;2"]);
        flags.extend(["--oracle", "mitm-frobenius:m=2"]);
        let err = run(bench_args(&flags), true).unwrap_err();
        assert_eq!(err, "--model-b needs --koblitz-a");
    }

    /// A comma list in a plug-in spec is refused before the instance, the
    /// calibration or the rho reference, so a typo costs nothing.
    #[test]
    fn a_malformed_spec_fails_before_the_instance_stage() {
        let mut flags = INSTANCE_STAGE.to_vec();
        flags.extend(["--factor-base", "koblitz-orbit:divisor=1,2"]);
        flags.extend(["--oracle", "mitm-frobenius:m=2"]);
        let err = run(bench_args(&flags), true).unwrap_err();
        assert!(err.contains("stray token `2`"), "{err}");
    }

    /// `--auto` fills every stage from the planner and runs it.
    #[test]
    fn auto_runs_the_planned_configuration() {
        let report = run(
            bench_args(&["--bits", "14", "--auto", "--repeats", "1"]),
            true,
        )
        .unwrap();
        assert_eq!(report["plan"]["planner"], planner::PLANNER_VERSION);
        let row = &report["rows"][0];
        let label = row["label"].as_str().unwrap_or_default().to_string();
        assert!(label.contains("mitm-prime-blocked"), "{label}");
        assert!(label.contains("prime-abscissa"), "{label}");
        assert_eq!(row["verified"], true);
    }

    /// A stage named on the command line wins over the plan.
    #[test]
    fn auto_keeps_an_explicit_stage() {
        let flags = [
            "--bits",
            "14",
            "--auto",
            "--repeats",
            "1",
            "--oracle",
            "mitm:m=2,negation_folded=1",
        ];
        let report = run(bench_args(&flags), true).unwrap();
        let label = report["rows"][0]["label"]
            .as_str()
            .unwrap_or_default()
            .to_string();
        assert!(
            label.contains("mitm[") && !label.contains("blocked"),
            "{label}"
        );
    }

    /// `--auto --fast` plans the 8-lane batch walk and still verifies.
    #[test]
    fn auto_fast_plans_the_batch_walk() {
        let report = run(
            bench_args(&["--bits", "14", "--auto", "--fast", "--repeats", "1"]),
            true,
        )
        .unwrap();
        let row = &report["rows"][0];
        assert_eq!(row["spec"]["targets"], "WalkPrimeBatch8");
        let label = row["label"].as_str().unwrap_or_default();
        assert!(label.contains("walk-prime-batch-8"), "{label}");
        assert_eq!(row["verified"], true);
    }

    /// `--fast` without `--auto` is refused: the explicit target is `--targets`.
    #[test]
    fn fast_requires_auto() {
        assert!(Cli::try_parse_from(["ic-bench", "--bits", "14", "--fast"]).is_err());
    }

    /// `ic bench --list` names `chained-x` among the decomposition oracles,
    /// with the parameters its `prepare` reads.
    #[test]
    fn the_listing_registers_chained_x() {
        let listing = listing();
        let stage = listing["stages"]
            .as_array()
            .unwrap()
            .iter()
            .find(|s| s["stage"] == "point decomposition")
            .expect("the decomposition stage is listed");
        let entry = stage["plugins"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == "chained-x")
            .expect("chained-x is listed");
        let params: Vec<&str> = entry["parameters"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| p["name"].as_str().unwrap())
            .collect();
        assert_eq!(
            params,
            ["m", "engine", "max_degree", "node_budget", "trace"]
        );
        assert_eq!(entry["regimes"], json!(["koblitz"]));
    }

    /// `chained-x` is dispatched, not just listed: a small Koblitz instance
    /// over a subspace base recovers and verifies the logarithm, and the
    /// row carries the oracle's name.
    #[test]
    fn chained_x_runs_through_the_bench_pipeline() {
        let report = run(
            bench_args(&[
                "--koblitz-degree",
                "13",
                "--koblitz-a",
                "0",
                "--factor-base",
                "binary-subspace:dimension=6",
                "--oracle",
                "chained-x:m=3",
                "--repeats",
                "1",
                "--rho-runs",
                "1",
            ]),
            true,
        )
        .unwrap();
        let row = &report["rows"][0];
        let label = row["label"].as_str().unwrap_or_default().to_string();
        assert!(label.contains("chained-x[m=3"), "{label}");
        assert_eq!(row["verified"], true, "{row}");
    }

    #[test]
    fn auto_refuses_a_sweep() {
        let err = run(
            bench_args(&["--auto", "--sweep", "/nonexistent.json"]),
            true,
        )
        .unwrap_err();
        assert!(err.contains("sweep"), "{err}");
    }

    #[test]
    fn efd_flags_build_a_prime_instance_with_a_chart() {
        let args = bench_args(&[
            "--efd-model",
            "montgom",
            "--efd-p",
            "1019",
            "--efd-param",
            "a=131",
            "--efd-param",
            "b=1",
            "--efd-order",
            "269",
            "--efd-cofactor",
            "4",
            "--efd-generator",
            "604,1",
            "--efd-chart",
            "xz",
        ]);
        let instance = build_instance("prime", 10, &args).unwrap();
        let Instance::Prime(prime) = instance else {
            panic!("EFD flags must build a prime instance");
        };
        assert_eq!(prime.curve.a, 55);
        assert_eq!(prime.curve.b, 762);
        assert_eq!(prime.r, 269);
        assert!(prime.representation.is_some());
        assert!(prime.representation_json().unwrap().is_some());
    }
}
