//! Bounded, replayable enumeration of the explicit cover shapes implemented
//! by this repository.
//!
//! A sweep is exhaustive only inside the request's finite family and
//! parameter bounds.  An empty result never establishes that no cover or
//! transfer exists.

#[path = "curve_cover_check/checker.rs"]
#[allow(dead_code)]
mod checker;
#[path = "curve_transfer_sweep/frontier_provider.rs"]
mod frontier_provider;
#[path = "curve_cover_check/models.rs"]
mod models;
#[path = "curve_cover_check/transfer.rs"]
mod transfer;
#[path = "curve_transfer_sweep/typed_closure_cli.rs"]
mod typed_closure_cli;
#[path = "curve_transfer_sweep/typed_frontier_cli.rs"]
#[allow(dead_code)]
mod typed_frontier_cli;

use clap::{Parser, Subcommand};
use crypto_lib::binary_ecc::{
    BinaryPoint, ClosedPointPushforwardCertificate, CoverTransferError, F2mElement, F2mPoly,
    MumfordDivisor, OrdinaryBinaryCover, PullbackFiberKind,
};
use crypto_lib::cryptanalysis::chained_transfer::bielliptic::{
    Bielliptic, BiellipticError, CompanionQuotientGeometry, Quotient,
};
use crypto_lib::cryptanalysis::chained_transfer::field::MAX_P as BIELLIPTIC_MAX_P;
use crypto_lib::cryptanalysis::curve_id;
use crypto_lib::cryptanalysis::plane_quartic_transfer::{
    PlaneQuarticTransfer, TargetPoint as QuarticTargetPoint, TransferError as QuarticTransferError,
};
use crypto_lib::cryptanalysis::transfer_frontier::{SearchPlan, ShardResult};
use crypto_lib::prime_hyperelliptic::rational_cover::{
    PrimeGenus3QuadraticCoverError, PrimeGenus3QuadraticCoverP,
};
use crypto_lib::prime_hyperelliptic::{
    assess_direct_prime_named_subgroup, prime_proof_evidence, prime_proof_status, BalancedDivisorP,
    CatalogReplayFailure, DirectPrimeNamedSubgroupAssessment, DirectPrimeNamedSubgroupBinding,
    PrimeEdwardsModelP, PrimeEdwardsQuadraticCoverP, PrimeEllipticPointP,
    PrimeMontgomeryQuadraticCoverP, PrimeProofStatus, PrimePullPushCertificate,
    PrimePushPullCertificate, PrimeQuadraticCoverP, QuadraticCoverK2, QuadraticField,
};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
};

const REQUEST_SCHEMA: &str = "curve-transfer-sweep-request/v1";
const REQUEST_SCHEMA_V2: &str = "curve-transfer-sweep-request/v2";
const REQUEST_SCHEMA_V3: &str = "curve-transfer-sweep-request/v3";
const RESULT_SCHEMA: &str = "curve-transfer-sweep/v1";
const RESULT_SCHEMA_V2: &str = "curve-transfer-sweep/v2";
const VERIFY_SCHEMA: &str = "curve-transfer-sweep-verification/v1";
const CAPABILITIES_SCHEMA: &str = "curve-transfer-sweep-capabilities/v1";
const PLAN_VERIFY_SCHEMA: &str = "curve-transfer-search-plan-verification/v1";
const RESULT_V3_VERIFY_SCHEMA: &str = "curve-transfer-sweep-result-verification/v1";
const COMMAND_ERROR_SCHEMA: &str = "curve-transfer-command-error/v1";
const TYPED_IO_ERROR_PREFIX: &str = "curve-transfer-typed-io:";
const MAX_INPUT_BYTES: u64 = 64 * 1024 * 1024;
const HARD_MAX_ATTEMPTS: u32 = 100_000;
const COMPANION_RUNTIME_REPLAY_MAX_P: u64 = 4_096;

#[derive(Parser)]
#[command(
    name = "curve-transfer-sweep",
    about = "Enumerate and replay bounded explicit curve-cover transfer candidates",
    long_about = "Enumerates only the finite families and parameter interval declared in the request. A failed or empty sweep means no candidate was found inside that search space; it is never a proof that no cover exists."
)]
struct Args {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Report constructive families and separately routed candidate searches.
    Capabilities {
        /// Result path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Resolve one target and enumerate the requested finite search space.
    Sweep {
        /// Strict JSON request, or `-` for stdin.
        #[arg(long)]
        request: PathBuf,
        /// EC1/ICV1 registry used for exact identity resolution.
        #[arg(long, default_value = "docs/curves/registry.json")]
        registry: PathBuf,
        /// Result path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Regenerate a saved result and compare the complete JSON value.
    Verify {
        /// Saved sweep result, or `-` for stdin.
        #[arg(long)]
        input: PathBuf,
        /// Exact registry used by the original sweep.
        #[arg(long, default_value = "docs/curves/registry.json")]
        registry: PathBuf,
        /// Verification response path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Compose one exact typed, certificate-backed transfer path.
    Compose {
        /// Strict curve-transfer-compose-request/v1 JSON, or `-` for stdin.
        #[arg(long)]
        request: PathBuf,
        /// Result path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Replay a saved typed composition from its embedded normalized request.
    VerifyComposition {
        /// Saved curve-transfer-composition/v1 JSON, or `-` for stdin.
        #[arg(long)]
        input: PathBuf,
        /// Verification path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Canonicalize a finite transfer search into a content-addressed plan.
    Plan {
        /// Strict curve-transfer-search-request/v1 or v2 JSON, or `-` for stdin.
        #[arg(long)]
        request: PathBuf,
        /// EC1/ICV1 registry pinned into the plan.
        #[arg(long, default_value = "docs/curves/registry.json")]
        registry: PathBuf,
        /// Plan path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Execute or resume one deterministic shard of a typed search plan.
    Run {
        /// Saved curve-transfer-search-plan/v1 JSON.
        #[arg(long)]
        plan: PathBuf,
        /// Zero-based `INDEX/COUNT`, for example `0/2`.
        #[arg(long)]
        shard: String,
        /// Optional budget-exhausted shard whose exact attempt prefix is resumed.
        #[arg(long)]
        resume_shard: Option<PathBuf>,
        /// Canonical attempt JSONL output (one record per evaluated ordinal).
        #[arg(long)]
        attempt_log: PathBuf,
        /// Exact registry bound by the plan.
        #[arg(long, default_value = "docs/curves/registry.json")]
        registry: PathBuf,
        /// Shard-result path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Strictly merge a complete, non-overlapping shard assignment.
    Merge {
        /// Saved curve-transfer-search-plan/v1 JSON.
        #[arg(long)]
        plan: PathBuf,
        /// Shard result; repeat for every assignment.
        #[arg(long, required = true)]
        shard: Vec<PathBuf>,
        /// Exact registry bound by the plan.
        #[arg(long, default_value = "docs/curves/registry.json")]
        registry: PathBuf,
        /// Sweep-result path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Summarize any non-overlapping shard subset without fabricating coverage.
    Frontier {
        /// Saved curve-transfer-search-plan/v1 JSON.
        #[arg(long)]
        plan: PathBuf,
        /// Available shard result; repeat as needed. Zero shards is allowed.
        #[arg(long)]
        shard: Vec<PathBuf>,
        /// Exact registry bound by the plan.
        #[arg(long, default_value = "docs/curves/registry.json")]
        registry: PathBuf,
        /// Frontier path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Verify a plan UID, canonical parameter order, and runtime snapshots.
    VerifyPlan {
        /// Saved curve-transfer-search-plan/v1 JSON.
        #[arg(long)]
        input: PathBuf,
        /// Exact registry bound by the plan.
        #[arg(long, default_value = "docs/curves/registry.json")]
        registry: PathBuf,
        /// Verification path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Reconstruct and verify a saved v3 result from its complete shard set.
    VerifyResult {
        /// Saved curve-transfer-sweep-result/v3 JSON.
        #[arg(long)]
        input: PathBuf,
        /// Saved curve-transfer-search-plan/v1 JSON.
        #[arg(long)]
        plan: PathBuf,
        /// Complete shard set; repeat for every assignment.
        #[arg(long, required = true)]
        shard: Vec<PathBuf>,
        /// Exact registry bound by the plan.
        #[arg(long, default_value = "docs/curves/registry.json")]
        registry: PathBuf,
        /// Verification path; omit for stdout.
        #[arg(long)]
        output: Option<PathBuf>,
    },
}

fn capabilities() -> Value {
    json!({
        "schema_version": CAPABILITIES_SCHEMA,
        "integrated_request_families": [
            "binary_cubic_pullback_v1",
            "prime_quadratic_pullback_v1",
            "prime_rational_quadratic_pullback_genus3_v1",
            "prime_plane_quartic_picard_v1",
        ],
        "request_schemas": [REQUEST_SCHEMA, REQUEST_SCHEMA_V2, REQUEST_SCHEMA_V3],
        "result_schemas": [RESULT_SCHEMA, RESULT_SCHEMA_V2],
        "typed_workflow": {
            "commands": [
                "compose",
                "verify-composition",
                "plan",
                "verify-plan",
                "run",
                "frontier",
                "merge",
                "verify-result",
            ],
            "schemas": [
                crypto_lib::cryptanalysis::transfer_closure::COMPOSE_REQUEST_SCHEMA,
                typed_closure_cli::COMPOSITION_SCHEMA,
                typed_closure_cli::COMPOSITION_VERIFICATION_SCHEMA,
                frontier_provider::SEARCH_REQUEST_SCHEMA,
                frontier_provider::SEARCH_REQUEST_SCHEMA_V2,
                frontier_provider::ATOMIC_PARAMETER_SCHEMA,
                crypto_lib::cryptanalysis::transfer_frontier::SEARCH_PLAN_SCHEMA,
                crypto_lib::cryptanalysis::transfer_frontier::ATTEMPT_SCHEMA,
                crypto_lib::cryptanalysis::transfer_frontier::SHARD_RESULT_SCHEMA,
                crypto_lib::cryptanalysis::transfer_frontier::FRONTIER_SCHEMA,
                crypto_lib::cryptanalysis::transfer_frontier::SWEEP_RESULT_SCHEMA,
                PLAN_VERIFY_SCHEMA,
                RESULT_V3_VERIFY_SCHEMA,
                COMMAND_ERROR_SCHEMA,
            ],
            "provider_id": frontier_provider::PROVIDER_ID,
            "provider_version": frontier_provider::PROVIDER_VERSION,
            "enforced_stop_policy": "outer_legacy_request_count_only",
            "provider_parameter_unit": "whole_legacy_sweep_request_batch",
            "inner_work_accounting": "bounded_inside_each_legacy_request_but_not_atomically_checkpointed_by_provider_v1",
            "providers": [
                {
                    "provider_id": frontier_provider::PROVIDER_ID,
                    "provider_version": frontier_provider::PROVIDER_VERSION,
                    "parameter_unit": "whole_legacy_sweep_request_batch",
                    "enforced_stop_policy": "new_outer_request_count_per_invocation",
                },
                {
                    "provider_id": frontier_provider::PROVIDER_ID_V2,
                    "provider_version": frontier_provider::PROVIDER_VERSION_V2,
                    "parameter_unit": "one_canonical_atomic_family_coordinate",
                    "enforced_stop_policy": "new_atomic_ordinal_count_per_invocation",
                },
            ],
            "composition_input": "explicit_caller_supplied_typed_claims_structural_only",
            "provider_source_custody": "selected_replay_source_manifest_not_full_transitive_executable_closure",
            "run_receipt": "schema_only_not_emitted_by_v1_cli",
            "claim_boundary": crypto_lib::cryptanalysis::transfer_frontier::CLAIM_BOUNDARY,
        },
        "families": [
            {
                "id": "binary_cubic_pullback_v1",
                "routing": "integrated_constructive_sweep",
                "shape": "genus_3_hyperelliptic_one_infinity",
                "field_scope": "same_binary_field",
                "map_degree": 3,
                "construction": "explicit_equations_and_map",
                "jacobian_arithmetic": "implemented_checked_reduced_divisors",
                "induced_maps": "implemented_pullback_and_arbitrary_class_pushforward",
                "subgroup_evidence": "separate_map_bound_certificate_corpus_plus_opt_in_request_v3_exact_registry_named_subgroup_runtime_replay",
                "implementation": "src/binary_ecc/cover_transfer.rs",
                "limits": "v1 and v2 requests construct the family without named-subgroup replay; opt-in request/v3 replays only exact registry named generated subgroups and does not certify family-wide subgroup preservation, exact order without separate proof, or solver advantage",
            },
            {
                "id": "prime_quadratic_pullback_v1",
                "routing": "integrated_constructive_sweep",
                "shape": "genus_2_hyperelliptic_split_two_infinity",
                "field_scope": "same_field_geometry_over_odd_prime_and_declared_odd_extensions; transfer_runtime_over_odd_prime_and_exact_polynomial_basis_quadratic_extensions",
                "map_degree": 2,
                "construction": "explicit_equations_and_map",
                "companion_quotient": "each admitted-primality-proof prime-field candidate retains the same genus-2 source and adds the exact second elliptic quotient w^2=z^3+g1*z^2+g2*g0*z+g0^2 with (z,w)=(g0/u^2,g0*v/u^3); other prime-field and declared odd-extension candidates retain structured unsupported blocks",
                "jacobian_arithmetic": "implemented_on_checked_balanced_genus_2_split_sextic_sources_over_admitted_prime_and_quadratic_fields",
                "target_coordinate_models": "prime_fields: direct_short_weierstrass_plus_checked_montgomery_and_projective_edwards_adapters; exact_quadratic_extensions: direct_short_weierstrass_only",
                "induced_maps": "direct_short_weierstrass_pullback_and_arbitrary_class_pushforward_over_admitted_prime_and_quadratic_fields; checked_degree_one_montgomery_and_projective_edwards_target_adapters_over_prime_fields_only; admitted_prime_field_companion_quotient_has_exact_map_metadata_plus_bounded_legacy_backend_replay",
                "subgroup_evidence": "opt_in_request_v3_exact_registry_named_generated_subgroup_runtime_replay_for_direct_short_weierstrass_prime_targets; other target models and odd extensions remain separate",
                "implementation": "src/prime_hyperelliptic/cover_transfer.rs",
                "implementation_paths": [
                    "src/prime_hyperelliptic/cover_transfer.rs",
                    "src/prime_hyperelliptic/catalog_replay.rs",
                    "src/prime_hyperelliptic/extension_field.rs",
                    "src/prime_hyperelliptic/balanced_k2.rs",
                    "src/prime_hyperelliptic/cover_transfer_k2.rs",
                    "src/prime_hyperelliptic/model_transfer.rs",
                    "src/prime_hyperelliptic/normalized_cover_transfer.rs",
                    "src/cryptanalysis/chained_transfer/atlas.rs",
                    "src/cryptanalysis/chained_transfer/bielliptic.rs",
                    "src/cryptanalysis/chained_transfer/ec.rs",
                    "src/cryptanalysis/chained_transfer/field.rs",
                    "src/cryptanalysis/genus2_fp.rs"
                ],
                "limits": "the geometry checker retains declared odd extensions, while Jacobian arithmetic and induced-transfer runtime support only prime fields and exact recorded quadratic extensions; request/v3 replay is currently bound only to direct short-Weierstrass prime-field representations and exact named generated subgroups, not normalized targets or extensions; every odd candidate retains a companion quotient outcome, exact companion geometry requires an admitted prime field, extension fields retain a structured unsupported block, bounded companion runtime replay requires p<=4096 inside the legacy p<2^31 and rational-Weierstrass-point boundary, and both natural cross composites are zero rather than subgroup transports; higher extension degrees and characteristics outside the accepted deterministic proof range remain structured unsupported for runtime transfer; family-wide subgroup preservation, a solver, and an advantage claim are separate",
            },
            {
                "id": "prime_bielliptic_genus2_atlas_v1",
                "routing": "separate_bounded_constructor",
                "shape": "genus_2_hyperelliptic_with_two_elliptic_quotients",
                "field_scope": "bounded_odd_prime_fields",
                "map_degree": 2,
                "construction": "explicit_bielliptic_curve_and_quotient_maps",
                "jacobian_arithmetic": "separate_chained_transfer_backend",
                "induced_maps": "separate_checked_pullback_pushforward_hops",
                "subgroup_evidence": "per_instance_only",
                "implementation": "src/bin/transfer_atlas.rs",
                "supporting_module": "src/cryptanalysis/chained_transfer/bielliptic.rs",
                "limits": "not integrated into the EC1/ICV1 sweep result schema; its own finite parameters and receipts govern completeness",
            },
            {
                "id": "nist_genus3_hyperelliptic_cover_v1",
                "routing": "separate_bounded_constructor",
                "shape": "genus_3_hyperelliptic",
                "field_scope": "selected_odd_prime_short_weierstrass_models",
                "map_degree": 2,
                "construction": "explicit_cover_and_pullback",
                "jacobian_arithmetic": "separate_genus3_backend",
                "induced_maps": "bounded_instance_checks",
                "subgroup_evidence": "per_instance_only",
                "implementation": "src/bin/nist_cover_quartic_map.rs",
                "supporting_module": "src/cryptanalysis/nist_cover_quartic.rs",
                "limits": "not a general catalog constructor and not evidence for every odd-prime curve",
            },
            {
                "id": "prime_rational_quadratic_pullback_genus3_v1",
                "routing": "integrated_constructive_sweep_v2",
                "shape": "genus_3_hyperelliptic_one_infinity",
                "field_scope": "direct_short_weierstrass_models_over_admitted_odd_prime_fields",
                "map_degree": 2,
                "construction": "typed_explicit_rational_cover_with_retained_gamma_attempts",
                "jacobian_arithmetic": "checked_one_infinity_genus_3_backend_available_not_replayed_by_sweep",
                "induced_maps": "legacy_bounded_nonexceptional_point_class_pullback_not_bound_to_typed_sweep_candidates",
                "subgroup_evidence": "unsupported_not_verified",
                "implementation": "src/prime_hyperelliptic/rational_cover.rs",
                "supporting_module": "src/cryptanalysis/nist_cover_quartic.rs",
                "parameter_box": {
                    "gamma_start_type": "u32",
                    "gamma_end_type": "u32",
                    "interval": "inclusive",
                    "canonical_requirement": "gamma_end_less_than_prime_characteristic",
                    "hard_max_attempts": HARD_MAX_ATTEMPTS,
                },
                "admission_gate": {
                    "target_model": "direct_short_weierstrass",
                    "characteristic": "prime_greater_than_3",
                    "primality_proof": "proved_u64_or_proved_psi13",
                },
                "limits": "request/v2 geometry provider only; gamma bounds are inclusive u32 canonical representatives, max_attempts is capped at 100000, and direct short-Weierstrass p>3 requires the deterministic u64/psi13 proof gate; the legacy u64/toy point pullback is not bound to arbitrary typed sweep candidates, and arbitrary-class pushforward, composition identities, subgroup transfer, solver evidence, DLP advantage, and HC1/CV1 catalog promotion are not implemented",
            },
            {
                "id": "prime_plane_quartic_picard_v1",
                "routing": "integrated_constructive_sweep",
                "shape": "genus_3_non_hyperelliptic_smooth_plane_quartic",
                "field_scope": "direct_short_weierstrass_models_over_proved_primes_3_lt_p_lt_2_pow_31",
                "map_degree": 2,
                "construction": "typed_explicit_kummer_cover_with_chartwise_extension_at_infinity",
                "jacobian_arithmetic": "genuine_canonical_plane_quartic_picard_arithmetic",
                "induced_maps": "elliptic_point_class_pullback_deck_norm_rational_source_point_pushforward_and_exact_provenance_push_pull; arbitrary_class_pushforward_structured_unsupported",
                "subgroup_evidence": "per_exact_registry_odd_order_generator_replay_only",
                "implementation": "src/cryptanalysis/plane_quartic_transfer.rs",
                "picard_backend": "src/cryptanalysis/plane_quartic_pic.rs",
                "limits": "prime fields below 2^31 and direct short-Weierstrass models only; the displayed projective tuple has a basepoint at the unique source infinity and its extension there is recorded by the exact-family local-parameter derivation; arbitrary Picard-class pushforward awaits a divisor-support decoder; the independent divisor-map oracle, cryptanalysis mirror, solver, scaling, and DLP advantage remain separate",
            },
            {
                "id": "bielliptic_plane_quartic_diagnostic_v1",
                "routing": "separate_diagnostic_only",
                "shape": "genus_3_non_hyperelliptic_plane_quartic",
                "field_scope": "prime_fields_5_through_257",
                "map_degree": 2,
                "construction": "explicit_quartic_cover",
                "jacobian_arithmetic": "not_implemented_as_a_full_quartic_jacobian_group",
                "induced_maps": "elliptic_norm_projection_only",
                "subgroup_evidence": "not_a_full_jacobian_transfer_certificate",
                "implementation": "src/bin/quartic_ic.rs",
                "supporting_module": "src/cryptanalysis/bielliptic_quartic.rs",
                "limits": "the diagnostic's passing relation tests do not establish general quartic Jacobian arithmetic or a Jacobian index_calculus solver",
            },
            {
                "id": "gf2_small_genus_factor_search_v1",
                "routing": "candidate_filter_not_transfer",
                "shape": "hyperelliptic_genus_2_through_5_and_non_hyperelliptic_genus_3_through_4",
                "field_scope": "curves_over_F2_with_bounded_complete_model_enumeration",
                "map_degree": null,
                "construction": "curve_model_enumeration_and_frobenius_polynomial_divisibility",
                "jacobian_arithmetic": "not_supplied_by_the_factor_search",
                "induced_maps": "not_constructed",
                "subgroup_evidence": "not_constructed",
                "implementation": "src/cryptanalysis/curve_construction/enumerate.rs",
                "limits": "a matching characteristic-polynomial factor is a decomposition candidate, not an explicit cover, correspondence, or logarithm transfer",
            },
        ],
        "failure_semantics": "an unsupported family or empty bounded search is not a proof that no transfer exists",
        "claim_boundary": "this inventory distinguishes routing and implemented evidence; it does not promote a candidate filter, norm projection, or curve construction into a full Jacobian transfer or solver",
    })
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct SweepRequest {
    schema: String,
    selector: TargetSelector,
    families: Vec<SweepFamily>,
    bounds: SweepBounds,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum TargetSelector {
    /// A full ICV1 identity or its ICV1 slug.
    Icv1 {
        value: String,
    },
    Ec1 {
        value: String,
    },
    /// An exact model object.  It is linked to the registry only on equality.
    Model {
        value: Value,
    },
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "snake_case")]
enum SweepFamily {
    BinaryCubicPullbackV1,
    PrimeQuadraticPullbackV1,
    PrimeRationalQuadraticPullbackGenus3V1,
    PrimePlaneQuarticPicardV1,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct SweepBounds {
    /// Inclusive prime-subfield shift interval in `x = u^2 + c`.
    prime_shift_start: u32,
    prime_shift_end: u32,
    /// Fail closed rather than silently truncate a larger request.
    max_attempts: u32,
    max_field_bits: u32,
    max_genus: u32,
    max_degree: u32,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct SweepRequestV2 {
    schema: String,
    selector: TargetSelector,
    families: Vec<SweepFamily>,
    bounds: SweepBoundsV2,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct SweepRequestV3 {
    schema: String,
    selector: TargetSelector,
    families: Vec<SweepFamily>,
    bounds: SweepBoundsV2,
    evidence: SweepEvidence,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct SweepEvidence {
    certificate_replay: CertificateReplayMode,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
enum CertificateReplayMode {
    ExactRegistryNamedSubgroups,
}

#[derive(Deserialize)]
struct RequestSchemaProbe {
    schema: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct SweepBoundsV2 {
    /// Retained for the v1 prime-quadratic provider.
    prime_shift_start: u32,
    prime_shift_end: u32,
    /// Inclusive integer representatives for the genus-three parameter.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    gamma_start: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    gamma_end: Option<u32>,
    max_attempts: u32,
    max_field_bits: u32,
    max_genus: u32,
    max_degree: u32,
}

#[derive(Clone, Serialize)]
#[serde(untagged)]
enum SweepRequestRecord {
    V1(SweepRequest),
    V2(SweepRequestV2),
    V3(SweepRequestV3),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum EvidenceProfile {
    ConstructionOnly,
    ExactRegistryNamedSubgroups,
}

#[derive(Clone)]
struct SweepPlan {
    request: SweepRequestRecord,
    selector: TargetSelector,
    families: Vec<SweepFamily>,
    bounds: SweepBounds,
    gamma_bounds: Option<(u32, u32)>,
    evidence_profile: EvidenceProfile,
    result_schema: &'static str,
}

#[derive(Clone)]
struct ResolvedTarget {
    model: Value,
    model_json: String,
    model_sha256: String,
    slug: Option<String>,
    icv1: Option<String>,
    representations: Value,
    standard_names: Value,
    registry_status: &'static str,
    registry_row: Option<Value>,
}

type Poly = Vec<BigUint>;

fn read_bytes(path: &Path) -> Result<Vec<u8>, String> {
    let (reader, source): (Box<dyn Read>, String) = if path.as_os_str() == "-" {
        (Box::new(std::io::stdin()), "stdin".into())
    } else {
        (
            Box::new(fs::File::open(path).map_err(|e| format!("read {}: {e}", path.display()))?),
            path.display().to_string(),
        )
    };
    let mut bytes = Vec::new();
    reader
        .take(MAX_INPUT_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(|e| format!("read {source}: {e}"))?;
    if bytes.len() as u64 > MAX_INPUT_BYTES {
        return Err(format!("input exceeds the {MAX_INPUT_BYTES}-byte limit"));
    }
    Ok(bytes)
}

fn write_json(value: &Value, output: Option<PathBuf>) -> Result<(), String> {
    let encoded = serde_json::to_string_pretty(value).map_err(|e| e.to_string())? + "\n";
    if let Some(path) = output {
        fs::write(&path, encoded).map_err(|e| format!("write {}: {e}", path.display()))
    } else {
        std::io::stdout()
            .lock()
            .write_all(encoded.as_bytes())
            .map_err(|e| format!("write stdout: {e}"))
    }
}

fn strict_model(value: &Value) -> Result<(), String> {
    let object = value
        .as_object()
        .ok_or_else(|| "elliptic model must be a JSON object".to_string())?;
    let allowed: &[&str] = match value.get("form").and_then(Value::as_str) {
        Some("y^2=x^3+a*x+b") if value.get("k").is_some() => {
            &["v", "form", "p", "k", "modulus", "field", "a", "b"]
        }
        Some("y^2=x^3+a*x+b") => &["v", "form", "p", "field", "a", "b"],
        Some("y^2+xy=x^3+a*x^2+b") => &["v", "form", "modulus", "field", "a", "b"],
        Some("B*y^2=x^3+A*x^2+x") => &["v", "form", "p", "field", "A", "B"],
        Some("a*x^2+y^2=1+d*x^2*y^2") => &["v", "form", "p", "field", "a", "d"],
        Some("x^2+y^2=c^2*(1+d*x^2*y^2)") => &["v", "form", "p", "field", "c", "d"],
        _ => return Err("unsupported elliptic model form".into()),
    };
    if let Some(name) = object.keys().find(|name| !allowed.contains(&name.as_str())) {
        return Err(format!("unexpected elliptic model field `{name}`"));
    }
    Ok(())
}

fn parse_registry(bytes: &[u8]) -> Result<Value, String> {
    let registry: Value =
        serde_json::from_slice(bytes).map_err(|e| format!("registry JSON: {e}"))?;
    if registry["schema_version"] != 1 || !registry["curves"].is_array() {
        return Err("unsupported curve registry schema".into());
    }
    Ok(registry)
}

fn target_from_row(row: &Value) -> Result<ResolvedTarget, String> {
    let model_json = row["model_json"]
        .as_str()
        .ok_or("registry row is missing model_json")?
        .to_string();
    let model: Value = serde_json::from_str(&model_json).map_err(|e| e.to_string())?;
    strict_model(&model)?;
    Ok(ResolvedTarget {
        model,
        model_sha256: checker::digest(model_json.as_bytes()),
        model_json,
        slug: Some(
            row["slug"]
                .as_str()
                .ok_or("registry row is missing slug")?
                .to_string(),
        ),
        icv1: Some(
            row["icv1"]
                .as_str()
                .ok_or("registry row is missing ICV1")?
                .to_string(),
        ),
        representations: row["representations"].clone(),
        standard_names: row["standard_names"].clone(),
        registry_status: "exact_registry_match",
        registry_row: Some(row.clone()),
    })
}

fn resolve_target(registry: &Value, selector: &TargetSelector) -> Result<ResolvedTarget, String> {
    let rows = registry["curves"].as_array().expect("checked registry");
    let matching: Vec<&Value> = match selector {
        TargetSelector::Icv1 { value } => rows
            .iter()
            .filter(|row| {
                row["icv1"].as_str() == Some(value.as_str())
                    || row["slug"].as_str() == Some(value.as_str())
            })
            .collect(),
        TargetSelector::Ec1 { value } => rows
            .iter()
            .filter(|row| {
                row["representations"].as_array().is_some_and(|reps| {
                    reps.iter()
                        .any(|rep| rep["ec1"].as_str() == Some(value.as_str()))
                })
            })
            .collect(),
        TargetSelector::Model { value } => {
            strict_model(value)?;
            rows.iter()
                .filter(|row| {
                    row["model_json"]
                        .as_str()
                        .and_then(|raw| serde_json::from_str::<Value>(raw).ok())
                        .is_some_and(|registered| &registered == value)
                })
                .collect()
        }
    };
    if matching.len() > 1 {
        return Err("selector is ambiguous in the supplied registry".into());
    }
    if let Some(row) = matching.first() {
        return target_from_row(row);
    }
    if let TargetSelector::Model { value } = selector {
        let model_json = serde_json::to_string(value).map_err(|e| e.to_string())?;
        return Ok(ResolvedTarget {
            model: value.clone(),
            model_sha256: checker::digest(model_json.as_bytes()),
            model_json,
            slug: None,
            icv1: None,
            representations: json!([]),
            standard_names: json!([]),
            registry_status: "unregistered_exact_model",
            registry_row: None,
        });
    }
    Err("selector did not resolve to exactly one registry row".into())
}

fn model_error(error: checker::ModelError) -> String {
    match error {
        checker::ModelError::Unsupported(reason) => format!("unsupported: {reason}"),
        checker::ModelError::Invalid(reason) => format!("invalid: {reason}"),
    }
}

fn trim(mut polynomial: Poly) -> Poly {
    while polynomial.last().is_some_and(Zero::is_zero) {
        polynomial.pop();
    }
    polynomial
}

fn poly_add(field: &checker::Field, left: &[BigUint], right: &[BigUint]) -> Poly {
    let mut result = vec![BigUint::zero(); left.len().max(right.len())];
    for (i, coefficient) in left.iter().enumerate() {
        result[i] = coefficient.clone();
    }
    for (i, coefficient) in right.iter().enumerate() {
        result[i] = field.add(&result[i], coefficient);
    }
    trim(result)
}

fn poly_mul(field: &checker::Field, left: &[BigUint], right: &[BigUint]) -> Poly {
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let mut result = vec![BigUint::zero(); left.len() + right.len() - 1];
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            result[i + j] = field.add(&result[i + j], &field.mul(a, b));
        }
    }
    trim(result)
}

fn encoded(polynomial: Poly) -> Vec<String> {
    trim(polynomial)
        .iter()
        .map(|coefficient| format!("0x{coefficient:x}"))
        .collect()
}

fn prime_certificate(model: &checker::Model, shift: u32) -> checker::Certificate {
    let field = &model.field;
    let x = vec![field.constant(shift), BigUint::zero(), BigUint::one()];
    let x2 = poly_mul(field, &x, &x);
    let x3 = poly_mul(field, &x2, &x);
    let f = poly_add(
        field,
        &poly_add(
            field,
            &x3,
            &poly_mul(field, std::slice::from_ref(&model.a), &x),
        ),
        std::slice::from_ref(&model.b),
    );
    checker::Certificate {
        target_model_map: model.normalization.clone(),
        construction: "prime_quadratic_pullback_v1".into(),
        genus: 2,
        degree: 2,
        h: vec![],
        f: encoded(f),
        x: encoded(x),
        y_v: vec!["0x1".into()],
        y_0: vec![],
    }
}

fn field_bits(field: &checker::Field) -> u64 {
    match field {
        checker::Field::Prime(p) => p.bits(),
        checker::Field::Binary(modulus) => modulus.degree as u64,
        checker::Field::Extension { p, low } => p.pow(low.len() as u32).bits(),
    }
}

fn family_compatible(field: &checker::Field, family: SweepFamily) -> bool {
    matches!(
        (field, family),
        (
            checker::Field::Binary(_),
            SweepFamily::BinaryCubicPullbackV1
        ) | (
            checker::Field::Prime(_) | checker::Field::Extension { .. },
            SweepFamily::PrimeQuadraticPullbackV1
        ) | (
            checker::Field::Prime(_),
            SweepFamily::PrimePlaneQuarticPicardV1
        )
    )
}

fn source_and_map_identities(
    target: &ResolvedTarget,
    certificate: &checker::Certificate,
) -> (Value, Value) {
    let mut field = json!({"label": target.model["field"]});
    for key in ["p", "modulus"] {
        if !target.model[key].is_null() {
            field[key] = target.model[key].clone();
        }
    }
    let source_record = json!({
        "schema_version": "hyperelliptic-model/v1",
        "field": field,
        "form": "v^2+h(u)*v=f(u)",
        "h": certificate.h,
        "f": certificate.f,
        "genus": certificate.genus,
    });
    let cover_hash = checker::digest(source_record.to_string().as_bytes());
    let cover_uid = format!("urn:hc-model:1:sha256:{cover_hash}");
    let map_record = json!({
        "schema_version": "curve-cover-map/v1",
        "source_cover_uid": cover_uid.clone(),
        "target_model_sha256": target.model_sha256,
        "target_model_json": target.model_json,
        "degree": certificate.degree,
        "x": certificate.x,
        "y_v": certificate.y_v,
        "y_0": certificate.y_0,
        "target_model_map": certificate.target_model_map,
    });
    let map_hash = checker::digest(map_record.to_string().as_bytes());
    (
        json!({
            "cover_uid": cover_uid,
            "cover_id": format!("HC1G{}h{}", certificate.genus, &cover_hash[..12]),
            "record": source_record,
        }),
        json!({
            "map_uid": format!("urn:curve-cover-map:1:sha256:{map_hash}"),
            "map_id": format!("CV1D{}h{}", certificate.degree, &map_hash[..12]),
            "record": map_record,
        }),
    )
}

fn subgroup_obligations(target: &ResolvedTarget, degree: u32) -> Value {
    let mut rows = Vec::new();
    if let Some(representations) = target.representations.as_array() {
        for representation in representations {
            let order_text = representation["curve"]["subgroup_order"].as_str();
            let common_factor = order_text
                .and_then(|order| checker::number(order).ok())
                .map(|order| {
                    let mut left = degree;
                    let mut right = (&order % degree)
                        .to_u32_digits()
                        .first()
                        .copied()
                        .unwrap_or(0);
                    while right != 0 {
                        (left, right) = (right, left % right);
                    }
                    left
                });
            rows.push(json!({
                "ec1": representation["ec1"],
                "curve_uid": representation["curve_uid"],
                "declared_order": order_text,
                "degree_common_factor": common_factor,
                "status": "not_verified_by_sweep",
                "conditions": "requires exact subgroup order, induced-map certificates, kernel-intersection proof, and recovery replay",
            }));
        }
    }
    Value::Array(rows)
}

fn exact_json_integer(value: &Value) -> Result<BigUint, String> {
    match value {
        Value::String(value) => checker::number(value),
        Value::Number(value) => checker::number(&value.to_string()),
        _ => Err("expected a nonnegative integer or integer string".into()),
    }
}

fn encoded_f2m_polynomial(polynomial: &F2mPoly) -> Vec<String> {
    encoded(
        polynomial
            .coeffs
            .iter()
            .map(F2mElement::to_biguint)
            .collect(),
    )
}

fn binary_point_value(point: &BinaryPoint) -> Value {
    match point {
        BinaryPoint::Infinity => json!({"kind": "infinity"}),
        BinaryPoint::Affine { x, y } => json!({
            "kind": "affine",
            "x": format!("0x{:x}", x.to_biguint()),
            "y": format!("0x{:x}", y.to_biguint()),
        }),
    }
}

fn prime_point_value(point: &PrimeEllipticPointP) -> Value {
    match point {
        PrimeEllipticPointP::Infinity => json!({"kind": "infinity"}),
        PrimeEllipticPointP::Affine { x, y } => json!({
            "kind": "affine",
            "x": format!("0x{x:x}"),
            "y": format!("0x{y:x}"),
        }),
    }
}

fn balanced_divisor_value(divisor: &BalancedDivisorP) -> Value {
    json!({
        "u": divisor
            .u
            .coeffs
            .iter()
            .map(|value| format!("0x{value:x}"))
            .collect::<Vec<_>>(),
        "v": divisor
            .v
            .coeffs
            .iter()
            .map(|value| format!("0x{value:x}"))
            .collect::<Vec<_>>(),
        "n_plus": divisor.n_plus,
    })
}

fn prime_pull_push_value(certificate: &PrimePullPushCertificate) -> Value {
    json!({
        "input": prime_point_value(&certificate.input),
        "pullback": balanced_divisor_value(&certificate.pullback),
        "pushforward": prime_point_value(&certificate.pushforward),
        "degree_times_input": prime_point_value(&certificate.twice_input),
        "identity_holds": certificate.identity_holds,
    })
}

fn prime_push_pull_value(certificate: &PrimePushPullCertificate) -> Value {
    json!({
        "input": balanced_divisor_value(&certificate.input),
        "pushforward": prime_point_value(&certificate.pushforward),
        "pullback": balanced_divisor_value(&certificate.pullback),
        "deck_transform": balanced_divisor_value(&certificate.deck_transform),
        "input_plus_deck": balanced_divisor_value(&certificate.input_plus_deck),
        "identity_holds": certificate.identity_holds,
    })
}

fn mumford_value(divisor: &MumfordDivisor) -> Value {
    json!({
        "u": encoded_f2m_polynomial(&divisor.u),
        "v": encoded_f2m_polynomial(&divisor.v),
    })
}

fn pullback_fiber_value(fiber: &PullbackFiberKind) -> Value {
    match fiber {
        PullbackFiberKind::InfinityRamified { ramification_index } => json!({
            "kind": "infinity_ramified",
            "ramification_index": ramification_index,
        }),
        PullbackFiberKind::ExceptionalTwoTorsionRamified { ramification_index } => json!({
            "kind": "exceptional_two_torsion_ramified",
            "ramification_index": ramification_index,
        }),
        PullbackFiberKind::GenericSeparable { geometric_degree } => json!({
            "kind": "generic_separable",
            "geometric_degree": geometric_degree,
        }),
    }
}

fn closed_point_pushforward_value(component: &ClosedPointPushforwardCertificate) -> Value {
    json!({
        "support": encoded_f2m_polynomial(&component.support),
        "degree": component.degree,
        "image": binary_point_value(&component.image),
    })
}

fn binary_replay_source_manifest() -> Value {
    let sources = [
        ("Cargo.lock", include_str!("../../Cargo.lock")),
        ("Cargo.toml", include_str!("../../Cargo.toml")),
        (
            "src/bin/curve_cover_check/checker.rs",
            include_str!("curve_cover_check/checker.rs"),
        ),
        (
            "src/bin/curve_cover_check/models.rs",
            include_str!("curve_cover_check/models.rs"),
        ),
        (
            "src/bin/curve_cover_check/transfer.rs",
            include_str!("curve_cover_check/transfer.rs"),
        ),
        (
            "src/bin/curve_transfer_sweep.rs",
            include_str!("curve_transfer_sweep.rs"),
        ),
        (
            "src/binary_ecc/cover_transfer.rs",
            include_str!("../binary_ecc/cover_transfer.rs"),
        ),
        (
            "src/binary_ecc/curve.rs",
            include_str!("../binary_ecc/curve.rs"),
        ),
        (
            "src/binary_ecc/f2m.rs",
            include_str!("../binary_ecc/f2m.rs"),
        ),
        (
            "src/binary_ecc/hyperelliptic.rs",
            include_str!("../binary_ecc/hyperelliptic.rs"),
        ),
        (
            "src/binary_ecc/mod.rs",
            include_str!("../binary_ecc/mod.rs"),
        ),
        (
            "src/binary_ecc/operation_tally.rs",
            include_str!("../binary_ecc/operation_tally.rs"),
        ),
        (
            "src/binary_ecc/poly_f2m.rs",
            include_str!("../binary_ecc/poly_f2m.rs"),
        ),
        (
            "src/cryptanalysis/curve_aliases.json",
            include_str!("../cryptanalysis/curve_aliases.json"),
        ),
        (
            "src/cryptanalysis/curve_id.rs",
            include_str!("../cryptanalysis/curve_id.rs"),
        ),
        (
            "src/cryptanalysis/ecc2k130_guard.rs",
            include_str!("../cryptanalysis/ecc2k130_guard.rs"),
        ),
        (
            "src/cryptanalysis/group_op_count.rs",
            include_str!("../cryptanalysis/group_op_count.rs"),
        ),
        (
            "src/cryptanalysis/mod.rs",
            include_str!("../cryptanalysis/mod.rs"),
        ),
        ("src/gcd/gf2.rs", include_str!("../gcd/gf2.rs")),
        ("src/gcd/hgcd.rs", include_str!("../gcd/hgcd.rs")),
        ("src/gcd/mod.rs", include_str!("../gcd/mod.rs")),
        ("src/hash/mod.rs", include_str!("../hash/mod.rs")),
        ("src/hash/sha256.rs", include_str!("../hash/sha256.rs")),
        ("src/lib.rs", include_str!("../lib.rs")),
        (
            "src/prime_hyperelliptic/fp2.rs",
            include_str!("../prime_hyperelliptic/fp2.rs"),
        ),
        (
            "src/prime_hyperelliptic/mod.rs",
            include_str!("../prime_hyperelliptic/mod.rs"),
        ),
        (
            "src/prime_hyperelliptic/primality.rs",
            include_str!("../prime_hyperelliptic/primality.rs"),
        ),
        ("src/utils/mod.rs", include_str!("../utils/mod.rs")),
    ];
    let mut framed = Vec::new();
    let entries = sources
        .iter()
        .map(|(path, source)| {
            framed.extend_from_slice(&(path.len() as u64).to_be_bytes());
            framed.extend_from_slice(path.as_bytes());
            framed.extend_from_slice(&(source.len() as u64).to_be_bytes());
            framed.extend_from_slice(source.as_bytes());
            json!({
                "path": path,
                "bytes": source.len(),
                "sha256": checker::digest(source.as_bytes()),
            })
        })
        .collect::<Vec<_>>();
    json!({
        "schema_version": "curve-transfer-sweep-source-manifest/v1",
        "scope": "complete repository source and build-pin closure directly exercised by binary request/v3 replay",
        "ordering": "lexicographic UTF-8 path order",
        "framing": "u64be(path_bytes)||path||u64be(source_bytes)||source for each entry",
        "aggregate_sha256": checker::digest(&framed),
        "entries": entries,
        "external_dependencies": "exact package versions and registry checksums are pinned by Cargo.lock",
        "attestation_boundary": "source custody only; compiler, linker, executable bytes, and execution environment are not attested",
    })
}

fn prime_replay_source_manifest() -> Value {
    let sources = [
        ("Cargo.lock", include_str!("../../Cargo.lock")),
        ("Cargo.toml", include_str!("../../Cargo.toml")),
        (
            "src/bin/curve_cover_check/checker.rs",
            include_str!("curve_cover_check/checker.rs"),
        ),
        (
            "src/bin/curve_cover_check/models.rs",
            include_str!("curve_cover_check/models.rs"),
        ),
        (
            "src/bin/curve_cover_check/transfer.rs",
            include_str!("curve_cover_check/transfer.rs"),
        ),
        (
            "src/bin/curve_transfer_sweep.rs",
            include_str!("curve_transfer_sweep.rs"),
        ),
        (
            "src/binary_ecc/cover_transfer.rs",
            include_str!("../binary_ecc/cover_transfer.rs"),
        ),
        (
            "src/binary_ecc/curve.rs",
            include_str!("../binary_ecc/curve.rs"),
        ),
        (
            "src/binary_ecc/f2m.rs",
            include_str!("../binary_ecc/f2m.rs"),
        ),
        (
            "src/binary_ecc/hyperelliptic.rs",
            include_str!("../binary_ecc/hyperelliptic.rs"),
        ),
        (
            "src/binary_ecc/mod.rs",
            include_str!("../binary_ecc/mod.rs"),
        ),
        (
            "src/binary_ecc/operation_tally.rs",
            include_str!("../binary_ecc/operation_tally.rs"),
        ),
        (
            "src/binary_ecc/poly_f2m.rs",
            include_str!("../binary_ecc/poly_f2m.rs"),
        ),
        (
            "src/cryptanalysis/bitops.rs",
            include_str!("../cryptanalysis/bitops.rs"),
        ),
        (
            "src/cryptanalysis/chained_transfer/bielliptic.rs",
            include_str!("../cryptanalysis/chained_transfer/bielliptic.rs"),
        ),
        (
            "src/cryptanalysis/chained_transfer/ec.rs",
            include_str!("../cryptanalysis/chained_transfer/ec.rs"),
        ),
        (
            "src/cryptanalysis/chained_transfer/field.rs",
            include_str!("../cryptanalysis/chained_transfer/field.rs"),
        ),
        (
            "src/cryptanalysis/chained_transfer/mod.rs",
            include_str!("../cryptanalysis/chained_transfer/mod.rs"),
        ),
        (
            "src/cryptanalysis/curve_aliases.json",
            include_str!("../cryptanalysis/curve_aliases.json"),
        ),
        (
            "src/cryptanalysis/curve_id.rs",
            include_str!("../cryptanalysis/curve_id.rs"),
        ),
        (
            "src/cryptanalysis/ecc2k130_guard.rs",
            include_str!("../cryptanalysis/ecc2k130_guard.rs"),
        ),
        (
            "src/cryptanalysis/fx_hash.rs",
            include_str!("../cryptanalysis/fx_hash.rs"),
        ),
        (
            "src/cryptanalysis/genus2_fp.rs",
            include_str!("../cryptanalysis/genus2_fp.rs"),
        ),
        (
            "src/cryptanalysis/group_op_count.rs",
            include_str!("../cryptanalysis/group_op_count.rs"),
        ),
        (
            "src/cryptanalysis/mod.rs",
            include_str!("../cryptanalysis/mod.rs"),
        ),
        (
            "src/cryptanalysis/residual_walk.rs",
            include_str!("../cryptanalysis/residual_walk.rs"),
        ),
        ("src/ct_bignum.rs", include_str!("../ct_bignum.rs")),
        ("src/gcd/gf2.rs", include_str!("../gcd/gf2.rs")),
        ("src/gcd/hgcd.rs", include_str!("../gcd/hgcd.rs")),
        ("src/gcd/mod.rs", include_str!("../gcd/mod.rs")),
        ("src/gcd/poly.rs", include_str!("../gcd/poly.rs")),
        ("src/hash/mod.rs", include_str!("../hash/mod.rs")),
        ("src/hash/sha256.rs", include_str!("../hash/sha256.rs")),
        ("src/lib.rs", include_str!("../lib.rs")),
        (
            "src/prime_hyperelliptic/balanced.rs",
            include_str!("../prime_hyperelliptic/balanced.rs"),
        ),
        (
            "src/prime_hyperelliptic/catalog_replay.rs",
            include_str!("../prime_hyperelliptic/catalog_replay.rs"),
        ),
        (
            "src/prime_hyperelliptic/cover_transfer.rs",
            include_str!("../prime_hyperelliptic/cover_transfer.rs"),
        ),
        (
            "src/prime_hyperelliptic/fp2.rs",
            include_str!("../prime_hyperelliptic/fp2.rs"),
        ),
        (
            "src/prime_hyperelliptic/fp_poly.rs",
            include_str!("../prime_hyperelliptic/fp_poly.rs"),
        ),
        (
            "src/prime_hyperelliptic/mod.rs",
            include_str!("../prime_hyperelliptic/mod.rs"),
        ),
        (
            "src/prime_hyperelliptic/ops.rs",
            include_str!("../prime_hyperelliptic/ops.rs"),
        ),
        (
            "src/prime_hyperelliptic/primality.rs",
            include_str!("../prime_hyperelliptic/primality.rs"),
        ),
        ("src/utils/mod.rs", include_str!("../utils/mod.rs")),
    ];
    let mut framed = Vec::new();
    let entries = sources
        .iter()
        .map(|(path, source)| {
            framed.extend_from_slice(&(path.len() as u64).to_be_bytes());
            framed.extend_from_slice(path.as_bytes());
            framed.extend_from_slice(&(source.len() as u64).to_be_bytes());
            framed.extend_from_slice(source.as_bytes());
            json!({
                "path": path,
                "bytes": source.len(),
                "sha256": checker::digest(source.as_bytes()),
            })
        })
        .collect::<Vec<_>>();
    json!({
        "schema_version": "curve-transfer-sweep-source-manifest/v1",
        "scope": "complete repository source and build-pin closure directly exercised by direct-prime request/v3 replay",
        "ordering": "lexicographic UTF-8 path order",
        "framing": "u64be(path_bytes)||path||u64be(source_bytes)||source for each entry",
        "aggregate_sha256": checker::digest(&framed),
        "entries": entries,
        "external_dependencies": "exact package versions and registry checksums are pinned by Cargo.lock",
        "attestation_boundary": "source custody only; compiler, linker, executable bytes, and execution environment are not attested",
    })
}

fn binary_runtime_cover(
    model: &checker::Model,
    certificate: &checker::Certificate,
) -> Result<OrdinaryBinaryCover, String> {
    let checker::Field::Binary(irreducible) = &model.field else {
        return Err("binary transfer replay requires a binary target field".into());
    };
    let cover = OrdinaryBinaryCover::new(
        irreducible.degree,
        irreducible.clone(),
        F2mElement::from_biguint(&model.a, irreducible.degree),
        F2mElement::from_biguint(&model.b, irreducible.degree),
    )
    .map_err(|error| format!("runtime binary transfer construction: {error}"))?;
    cover
        .verify_certificate()
        .map_err(|error| format!("runtime binary transfer certificate: {error}"))?;
    if encoded_f2m_polynomial(&cover.source_curve().h) != certificate.h
        || encoded_f2m_polynomial(&cover.source_curve().f) != certificate.f
        || certificate.x != vec!["0x0", "0x0", "0x0", "0x1"]
        || certificate.y_v != vec!["0x0", "0x1"]
        || certificate.y_0 != vec![format!("0x{:x}", cover.square_root_b().to_biguint())]
        || certificate.genus != cover.source_curve().genus
        || certificate.degree != cover.certificate().map_degree
    {
        return Err("runtime binary transfer differs from the verified family certificate".into());
    }
    Ok(cover)
}

fn prime_runtime_cover(
    model: &checker::Model,
    certificate: &checker::Certificate,
) -> Result<PrimeQuadraticCoverP, String> {
    if model.normalization.is_some() {
        return Err("direct-prime transfer replay does not accept a normalized target".into());
    }
    let checker::Field::Prime(p) = &model.field else {
        return Err("direct-prime transfer replay requires a prime target field".into());
    };
    let coordinate_map = checker::decoded(&certificate.x, &model.field)
        .map_err(|reason| format!("decode verified coordinate map: {reason}"))?;
    if coordinate_map.len() != 3
        || !coordinate_map[1].is_zero()
        || coordinate_map[2] != BigUint::one()
    {
        return Err("verified prime candidate has an unexpected coordinate map".into());
    }
    let cover = PrimeQuadraticCoverP::try_new(
        p.clone(),
        model.a.clone(),
        model.b.clone(),
        coordinate_map[0].clone(),
    )
    .map_err(|error| format!("runtime prime transfer construction: {error}"))?;
    cover
        .validate()
        .map_err(|error| format!("runtime prime transfer validation: {error}"))?;
    if encoded(cover.source_curve().f.coeffs.clone()) != certificate.f {
        return Err(
            "runtime prime transfer source differs from the verified family certificate".into(),
        );
    }
    Ok(cover)
}

struct BinaryRepresentationBinding {
    ec1: String,
    curve_uid: String,
    target_group: Option<String>,
    order: BigUint,
    generator: BinaryPoint,
}

#[derive(Debug)]
enum BinaryBindingError {
    Unsupported(String),
    Malformed(String),
}

fn binary_modulus(cover: &OrdinaryBinaryCover) -> BigUint {
    let mut modulus = BigUint::one() << cover.field_degree();
    for exponent in &cover.irreducible_polynomial().low_terms {
        modulus.set_bit(u64::from(*exponent), true);
    }
    modulus
}

fn binary_registry_end(row: &Value) -> Result<Option<i64>, String> {
    match row.get("end") {
        Some(Value::String(value)) if value == "unk" => Ok(None),
        Some(Value::String(value)) => value
            .parse::<i64>()
            .map(Some)
            .map_err(|_| "registry end must be `unk` or a signed 64-bit integer".into()),
        _ => Err("registry row is missing string end".into()),
    }
}

fn valid_binary_ec1_alias(alias: &str, degree: u32, record_hash: &str) -> bool {
    let Some(rest) = alias.strip_prefix(&format!("EC1N{degree}C")) else {
        return false;
    };
    let Some((tag, displayed_hash)) = rest.rsplit_once('h') else {
        return false;
    };
    tag.as_bytes().first().is_some_and(u8::is_ascii_lowercase)
        && tag
            .bytes()
            .all(|byte| byte.is_ascii_lowercase() || byte.is_ascii_digit())
        && (12..=64).contains(&displayed_hash.len())
        && displayed_hash
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
        && record_hash.starts_with(displayed_hash)
}

fn valid_prime_ec1_alias(alias: &str, field_bits: u64, record_hash: &str) -> bool {
    let Some(rest) = alias.strip_prefix(&format!("EC1P{field_bits}C")) else {
        return false;
    };
    let Some((tag, displayed_hash)) = rest.rsplit_once('h') else {
        return false;
    };
    tag.as_bytes().first().is_some_and(u8::is_ascii_lowercase)
        && tag
            .bytes()
            .all(|byte| byte.is_ascii_lowercase() || byte.is_ascii_digit())
        && (12..=64).contains(&displayed_hash.len())
        && displayed_hash
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
        && record_hash.starts_with(displayed_hash)
}

fn validate_prime_registry_identity(
    target: &ResolvedTarget,
    representation: &Value,
    p: &BigUint,
    a: &BigUint,
    b: &BigUint,
) -> Result<(), String> {
    let row = target
        .registry_row
        .as_ref()
        .ok_or_else(|| "named subgroup is not backed by a registry row".to_string())?;
    let row_order = row
        .get("order")
        .ok_or_else(|| "registry row is missing order".to_string())
        .and_then(exact_json_integer)?;
    let expected = curve_id::prime(p, a, b, &row_order).ok_or_else(|| {
        "registry row does not define a valid canonical prime-field ICV1 model".to_string()
    })?;
    if target.model_json != expected.model_json
        || target.icv1.as_deref() != Some(expected.icv1.as_str())
        || target.slug.as_deref() != Some(expected.slug.as_str())
    {
        return Err(
            "registry model_json, ICV1, or slug differs from its canonical prime-field identity"
                .into(),
        );
    }

    let field = representation
        .get("field")
        .ok_or_else(|| "representation is missing field".to_string())?;
    let curve = representation
        .get("curve")
        .ok_or_else(|| "representation is missing curve".to_string())?;
    let field_hash = checker::digest(field.to_string().as_bytes());
    if representation.get("field_sha256").and_then(Value::as_str) != Some(field_hash.as_str()) {
        return Err("field_sha256 differs from the exact EC1 field preimage".into());
    }
    let preimage = json!({"field": field, "curve": curve});
    let record_hash = checker::digest(preimage.to_string().as_bytes());
    let expected_uid = format!("urn:ec-record:1:sha256:{record_hash}");
    if representation.get("curve_uid").and_then(Value::as_str) != Some(expected_uid.as_str()) {
        return Err("curve_uid differs from the exact EC1 field/curve preimage".into());
    }
    let ec1 = representation
        .get("ec1")
        .and_then(Value::as_str)
        .ok_or_else(|| "representation is missing string ec1".to_string())?;
    if !valid_prime_ec1_alias(ec1, p.bits(), &record_hash) {
        return Err("EC1 alias differs from the exact field/curve preimage".into());
    }

    let subgroup_order = curve
        .get("subgroup_order")
        .ok_or_else(|| "curve is missing subgroup_order".to_string())
        .and_then(exact_json_integer)?;
    let cofactor = curve
        .get("cofactor")
        .ok_or_else(|| "curve is missing cofactor".to_string())
        .and_then(exact_json_integer)?;
    if subgroup_order * cofactor != row_order {
        return Err(
            "EC1 subgroup order times cofactor differs from the linked ICV1 group order".into(),
        );
    }
    Ok(())
}

fn validate_binary_registry_identity(
    target: &ResolvedTarget,
    representation: &Value,
    cover: &OrdinaryBinaryCover,
) -> Result<(), String> {
    let row = target
        .registry_row
        .as_ref()
        .ok_or_else(|| "named subgroup is not backed by a registry row".to_string())?;
    let row_order = row
        .get("order")
        .ok_or_else(|| "registry row is missing order".to_string())
        .and_then(exact_json_integer)?;
    let expected = curve_id::binary(
        cover.field_degree(),
        &binary_modulus(cover),
        &cover.target_a().to_biguint(),
        &cover.target_b().to_biguint(),
        &row_order,
        binary_registry_end(row)?,
    )
    .ok_or_else(|| {
        "registry row does not define a valid canonical binary ICV1 model".to_string()
    })?;
    if target.model_json != expected.model_json
        || target.icv1.as_deref() != Some(expected.icv1.as_str())
        || target.slug.as_deref() != Some(expected.slug.as_str())
    {
        return Err(
            "registry model_json, ICV1, or slug differs from its canonical binary identity".into(),
        );
    }

    let field = representation
        .get("field")
        .ok_or_else(|| "representation is missing field".to_string())?;
    let curve = representation
        .get("curve")
        .ok_or_else(|| "representation is missing curve".to_string())?;
    let field_hash = checker::digest(field.to_string().as_bytes());
    if representation.get("field_sha256").and_then(Value::as_str) != Some(field_hash.as_str()) {
        return Err("field_sha256 differs from the exact EC1 field preimage".into());
    }
    let preimage = json!({"field": field, "curve": curve});
    let record_hash = checker::digest(preimage.to_string().as_bytes());
    let expected_uid = format!("urn:ec-record:1:sha256:{record_hash}");
    if representation.get("curve_uid").and_then(Value::as_str) != Some(expected_uid.as_str()) {
        return Err("curve_uid differs from the exact EC1 field/curve preimage".into());
    }
    let ec1 = representation
        .get("ec1")
        .and_then(Value::as_str)
        .ok_or_else(|| "representation is missing string ec1".to_string())?;
    if !valid_binary_ec1_alias(ec1, cover.field_degree(), &record_hash) {
        return Err("EC1 alias differs from the exact field/curve preimage".into());
    }

    let subgroup_order = curve
        .get("subgroup_order")
        .ok_or_else(|| "curve is missing subgroup_order".to_string())
        .and_then(exact_json_integer)?;
    let cofactor = curve
        .get("cofactor")
        .ok_or_else(|| "curve is missing cofactor".to_string())
        .and_then(exact_json_integer)?;
    if subgroup_order * cofactor != row_order {
        return Err(
            "EC1 subgroup order times cofactor differs from the linked ICV1 group order".into(),
        );
    }
    Ok(())
}

fn bind_binary_representation(
    target: &ResolvedTarget,
    representation: &Value,
    cover: &OrdinaryBinaryCover,
) -> Result<BinaryRepresentationBinding, BinaryBindingError> {
    let malformed = |reason: &str| BinaryBindingError::Malformed(reason.to_string());
    let unsupported = |reason: &str| BinaryBindingError::Unsupported(reason.to_string());
    let ec1 = representation["ec1"]
        .as_str()
        .ok_or_else(|| malformed("missing string ec1"))?
        .to_string();
    let curve_uid = representation["curve_uid"]
        .as_str()
        .ok_or_else(|| malformed("missing string curve_uid"))?
        .to_string();
    validate_binary_registry_identity(target, representation, cover)
        .map_err(BinaryBindingError::Malformed)?;
    let field = representation["field"]
        .as_object()
        .ok_or_else(|| malformed("missing field object"))?;
    let characteristic = field
        .get("characteristic")
        .ok_or_else(|| malformed("missing field characteristic"))
        .and_then(|value| exact_json_integer(value).map_err(BinaryBindingError::Malformed))?;
    let degree = field
        .get("degree")
        .ok_or_else(|| malformed("missing field degree"))
        .and_then(|value| exact_json_integer(value).map_err(BinaryBindingError::Malformed))?
        .to_u32()
        .ok_or_else(|| malformed("field degree does not fit u32"))?;
    if characteristic != BigUint::from(2u32)
        || degree != cover.field_degree()
        || field.get("representation").and_then(Value::as_str) != Some("polynomial")
        || field.get("element_encoding").and_then(Value::as_str)
            != Some("hex polynomial coefficient bitset, least significant bit is constant")
    {
        return Err(unsupported(
            "field characteristic, degree, representation, or element encoding does not exactly match the runtime binary target",
        ));
    }
    let modulus_exponents = field
        .get("modulus_exponents")
        .and_then(Value::as_array)
        .ok_or_else(|| malformed("missing modulus_exponents array"))?
        .iter()
        .map(|value| {
            exact_json_integer(value)
                .map_err(BinaryBindingError::Malformed)?
                .to_u32()
                .ok_or_else(|| malformed("modulus exponent does not fit u32"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut expected_modulus = vec![cover.field_degree()];
    expected_modulus.extend(
        cover
            .irreducible_polynomial()
            .low_terms
            .iter()
            .rev()
            .copied(),
    );
    if modulus_exponents != expected_modulus {
        return Err(unsupported(
            "polynomial-basis modulus does not exactly match the runtime binary target",
        ));
    }
    let curve = representation["curve"]
        .as_object()
        .ok_or_else(|| malformed("missing curve object"))?;
    if curve.get("model").and_then(Value::as_str) != Some("binary Weierstrass") {
        return Err(unsupported(
            "curve model does not exactly match binary Weierstrass",
        ));
    }
    let coefficients = curve
        .get("coefficients")
        .and_then(Value::as_array)
        .ok_or_else(|| malformed("missing curve coefficients"))?
        .iter()
        .map(|value| exact_json_integer(value).map_err(BinaryBindingError::Malformed))
        .collect::<Result<Vec<_>, _>>()?;
    let expected_coefficients = vec![
        BigUint::one(),
        cover.target_a().to_biguint(),
        BigUint::zero(),
        BigUint::zero(),
        cover.target_b().to_biguint(),
    ];
    if coefficients != expected_coefficients {
        return Err(unsupported(
            "curve coefficients do not exactly match the runtime binary target",
        ));
    }
    let order = curve
        .get("subgroup_order")
        .ok_or_else(|| malformed("missing subgroup_order"))
        .and_then(|value| exact_json_integer(value).map_err(BinaryBindingError::Malformed))?;
    let generator = curve
        .get("generator")
        .and_then(Value::as_array)
        .filter(|coordinates| coordinates.len() == 2)
        .ok_or_else(|| malformed("generator must contain two coordinates"))?;
    let x = exact_json_integer(&generator[0]).map_err(BinaryBindingError::Malformed)?;
    let y = exact_json_integer(&generator[1]).map_err(BinaryBindingError::Malformed)?;
    if x.bits() > u64::from(cover.field_degree()) || y.bits() > u64::from(cover.field_degree()) {
        return Err(BinaryBindingError::Malformed(
            "generator coordinate exceeds the declared binary field width".into(),
        ));
    }
    Ok(BinaryRepresentationBinding {
        ec1,
        curve_uid,
        target_group: curve
            .get("target_group")
            .and_then(Value::as_str)
            .map(str::to_string),
        order,
        generator: BinaryPoint::Affine {
            x: F2mElement::from_biguint(&x, cover.field_degree()),
            y: F2mElement::from_biguint(&y, cover.field_degree()),
        },
    })
}

fn binary_replay_failure_row(
    representation: &Value,
    map_uid: &Value,
    source_uid: &Value,
    replay_state: &'static str,
    status: &'static str,
    reason: String,
) -> Value {
    json!({
        "ec1": representation["ec1"],
        "curve_uid": representation["curve_uid"],
        "map_uid": map_uid,
        "source_cover_uid": source_uid,
        "declared_order": representation["curve"]["subgroup_order"],
        "degree_common_factor": Value::Null,
        "replay_state": replay_state,
        "status": status,
        "scope": "named_generated_subgroup_only",
        "certificate": Value::Null,
        "failures": [reason],
    })
}

fn binary_replay_error_row(
    representation: &Value,
    map_uid: &Value,
    source_uid: &Value,
    error: CoverTransferError,
) -> Value {
    let (replay_state, status) = match &error {
        CoverTransferError::AnnihilatorNotCoprime { .. }
        | CoverTransferError::ProjectorOrderNotCoprime { .. } => {
            ("unsupported", "unsupported_kernel_intersection")
        }
        CoverTransferError::PointNotOnTarget => ("failed", "failed_invalid_target_generator"),
        CoverTransferError::InvalidSubgroupOrder
        | CoverTransferError::GeneratorIsIdentity
        | CoverTransferError::AnnihilatorDoesNotKillGenerator => {
            ("failed", "failed_invalid_named_subgroup_data")
        }
        _ => ("failed", "failed_transfer_arithmetic"),
    };
    binary_replay_failure_row(
        representation,
        map_uid,
        source_uid,
        replay_state,
        status,
        error.to_string(),
    )
}

fn binary_subgroup_obligations(
    target: &ResolvedTarget,
    cover: &OrdinaryBinaryCover,
    source_uid: &Value,
    map_uid: &Value,
) -> Value {
    let Some(representations) = target.representations.as_array() else {
        return Value::Array(Vec::new());
    };
    let mut ec1_counts = BTreeMap::<&str, usize>::new();
    let mut uid_counts = BTreeMap::<&str, usize>::new();
    for representation in representations {
        if let Some(ec1) = representation.get("ec1").and_then(Value::as_str) {
            *ec1_counts.entry(ec1).or_default() += 1;
        }
        if let Some(uid) = representation.get("curve_uid").and_then(Value::as_str) {
            *uid_counts.entry(uid).or_default() += 1;
        }
    }
    Value::Array(
        representations
            .iter()
            .map(|representation| {
                let duplicate_identity = representation
                    .get("ec1")
                    .and_then(Value::as_str)
                    .is_some_and(|ec1| ec1_counts.get(ec1).copied().unwrap_or_default() > 1)
                    || representation
                        .get("curve_uid")
                        .and_then(Value::as_str)
                        .is_some_and(|uid| {
                            uid_counts.get(uid).copied().unwrap_or_default() > 1
                        });
                if duplicate_identity {
                    return binary_replay_failure_row(
                        representation,
                        map_uid,
                        source_uid,
                        "failed",
                        "failed_invalid_named_subgroup_data",
                        "duplicate EC1 alias or curve_uid in the resolved registry row".into(),
                    );
                }
                let binding = match bind_binary_representation(target, representation, cover) {
                    Ok(binding) => binding,
                    Err(BinaryBindingError::Unsupported(reason)) => {
                        return binary_replay_failure_row(
                            representation,
                            map_uid,
                            source_uid,
                            "unsupported",
                            "unsupported_representation_not_exact_binary_target_model",
                            reason,
                        );
                    }
                    Err(BinaryBindingError::Malformed(reason)) => {
                        return binary_replay_failure_row(
                            representation,
                            map_uid,
                            source_uid,
                            "failed",
                            "failed_invalid_named_subgroup_data",
                            reason,
                        );
                    }
                };
                if binding.target_group.as_deref() == Some("prime-order subgroup")
                    && prime_proof_status(&binding.order) == PrimeProofStatus::Composite
                {
                    return binary_replay_failure_row(
                        representation,
                        map_uid,
                        source_uid,
                        "failed",
                        "failed_invalid_named_subgroup_data",
                        "target_group declares a prime-order subgroup but the declared order is deterministically composite"
                            .into(),
                    );
                }
                let generated = match cover.generated_subgroup_transfer_certificate(
                    &binding.generator,
                    &binding.order,
                ) {
                    Ok(certificate) => certificate,
                    Err(error) => {
                        return binary_replay_error_row(
                            representation,
                            map_uid,
                            source_uid,
                            error,
                        );
                    }
                };
                let closed = match cover.pullback_closed_point_certificate(&binding.generator) {
                    Ok(certificate) => certificate,
                    Err(error) => {
                        return binary_replay_error_row(
                            representation,
                            map_uid,
                            source_uid,
                            error,
                        );
                    }
                };
                let pushforward = match cover.jacobian_pushforward_certificate(&generated.pullback)
                {
                    Ok(certificate) => certificate,
                    Err(error) => {
                        return binary_replay_error_row(
                            representation,
                            map_uid,
                            source_uid,
                            error,
                        );
                    }
                };
                let endomorphism = match cover.image_endomorphism_certificate(&generated.pullback) {
                    Ok(certificate) => certificate,
                    Err(error) => {
                        return binary_replay_error_row(
                            representation,
                            map_uid,
                            source_uid,
                            error,
                        );
                    }
                };
                let projector = match cover
                    .torsion_projector_certificate(&generated.pullback, &binding.order)
                {
                    Ok(certificate) => certificate,
                    Err(error) => {
                        return binary_replay_error_row(
                            representation,
                            map_uid,
                            source_uid,
                            error,
                        );
                    }
                };
                let component_degrees_match = closed
                    .components
                    .iter()
                    .chain(pushforward.components.iter())
                    .all(|component| component.support.degree() == Some(component.degree));
                let witnesses_are_consistent = generated.generator == generated.composition.input
                    && generated.pullback == generated.composition.pullback
                    && closed.input == generated.generator
                    && closed.pullback == generated.pullback
                    && pushforward.input == generated.pullback
                    && pushforward.general_pushforward == generated.arbitrary_pushforward
                    && generated.arbitrary_pushforward
                        == generated.composition.formal_pushforward
                    && endomorphism.input == generated.pullback
                    && projector.input == generated.pullback
                    && projector.order == generated.annihilator
                    && projector.degree_inverse_mod_order
                        == generated.degree_inverse_mod_annihilator
                    && component_degrees_match;
                if !witnesses_are_consistent {
                    return binary_replay_failure_row(
                        representation,
                        map_uid,
                        source_uid,
                        "failed",
                        "failed_transfer_arithmetic",
                        "runtime certificate surfaces produced inconsistent shared witnesses"
                            .into(),
                    );
                }
                let order_proof = prime_proof_evidence(&binding.order);
                let exact_order_proved = binding.target_group.as_deref()
                    == Some("prime-order subgroup")
                    && matches!(
                        order_proof.status,
                        PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13
                    );
                let common_factor = if (&binding.order % 3u32).is_zero() {
                    3
                } else {
                    1
                };
                let binding_record = json!({
                    "target_model_sha256": target.model_sha256,
                    "coordinate_model": "binary_weierstrass_polynomial_basis",
                    "polynomial_encoding": "coefficient_list_constant_term_first_hex_field_elements",
                    "field_basis": {
                        "degree": cover.field_degree(),
                        "modulus_exponents": std::iter::once(cover.field_degree())
                            .chain(cover.irreducible_polynomial().low_terms.iter().rev().copied())
                            .collect::<Vec<_>>(),
                    },
                });
                let exact_order_evidence = json!({
                    "generated_subgroup_cardinality": if exact_order_proved {"proved"} else {"unknown"},
                    "annihilator_primality": order_proof,
                    "target_group_label": binding.target_group,
                });
                let pull_push = json!({
                    "input": binary_point_value(&generated.composition.input),
                    "pullback": mumford_value(&generated.composition.pullback),
                    "fiber": pullback_fiber_value(&generated.composition.fiber_kind),
                    "formal_pushforward": binary_point_value(&generated.composition.formal_pushforward),
                    "degree_times_input": binary_point_value(&generated.composition.three_times_input),
                    "identity_holds": generated.composition.identity_holds,
                });
                let closed_point_pullback = json!({
                    "input": binary_point_value(&closed.input),
                    "pullback": mumford_value(&closed.pullback),
                    "fiber": pullback_fiber_value(&closed.fiber_kind),
                    "reduced_support_degree": closed.reduced_support_degree,
                    "components": closed.components.iter().map(closed_point_pushforward_value).collect::<Vec<_>>(),
                    "component_image_sum": binary_point_value(&closed.component_image_sum),
                    "degree_times_input": binary_point_value(&closed.three_times_input),
                    "every_component_is_degree_times_input": closed.every_component_is_degree_times_input,
                    "total_matches_degree_times_input": closed.total_matches_three_times_input,
                });
                let jacobian_pushforward = json!({
                    "input": mumford_value(&pushforward.input),
                    "components": pushforward.components.iter().map(closed_point_pushforward_value).collect::<Vec<_>>(),
                    "reconstructed_support": encoded_f2m_polynomial(&pushforward.reconstructed_support),
                    "component_image_sum": binary_point_value(&pushforward.component_image_sum),
                    "general_pushforward": binary_point_value(&pushforward.general_pushforward),
                    "support_reconstruction_holds": pushforward.support_reconstruction_holds,
                    "component_sum_holds": pushforward.component_sum_holds,
                });
                let image_endomorphism = json!({
                    "input": mumford_value(&endomorphism.input),
                    "pushforward": binary_point_value(&endomorphism.pushforward),
                    "endomorphism": mumford_value(&endomorphism.endomorphism),
                    "endomorphism_squared": mumford_value(&endomorphism.endomorphism_squared),
                    "degree_times_endomorphism": mumford_value(&endomorphism.three_times_endomorphism),
                    "quadratic_identity_holds": endomorphism.quadratic_identity_holds,
                    "pushforward_kernel_member": endomorphism.pushforward_kernel_member,
                });
                let torsion_projector = json!({
                    "order": projector.order.to_string(),
                    "degree_inverse_mod_order": projector.degree_inverse_mod_order.to_string(),
                    "input": mumford_value(&projector.input),
                    "normalized_projection": mumford_value(&projector.normalized_projection),
                    "complementary_component": mumford_value(&projector.complementary_component),
                    "projection_is_idempotent": projector.projection_is_idempotent,
                    "projected_component_is_in_image": projector.projected_component_is_in_image,
                    "complementary_component_is_in_pushforward_kernel": projector.complementary_component_is_in_pushforward_kernel,
                    "input_is_in_image": projector.input_is_in_image,
                    "input_is_in_pushforward_kernel": projector.input_is_in_pushforward_kernel,
                    "decomposition_holds": projector.decomposition_holds,
                });
                let certificate_record = json!({
                    "claim_scope": generated.claim_scope,
                    "annihilator": generated.annihilator.to_string(),
                    "map_degree": generated.map_degree,
                    "degree_inverse_mod_annihilator": generated.degree_inverse_mod_annihilator.to_string(),
                    "generator": binary_point_value(&generated.generator),
                    "generator_is_on_target": generated.generator_is_on_target,
                    "generator_is_nonidentity": generated.generator_is_nonidentity,
                    "annihilator_kills_target_generator": generated.generator_is_annihilated,
                    "pullback": mumford_value(&generated.pullback),
                    "pullback_is_nonidentity": generated.pullback_is_nonidentity,
                    "annihilator_kills_pullback": generated.pullback_is_annihilated,
                    "pull_push": pull_push,
                    "arbitrary_pushforward": binary_point_value(&generated.arbitrary_pushforward),
                    "arbitrary_norm_matches_composition": generated.arbitrary_norm_matches_composition,
                    "recovered_generator": binary_point_value(&generated.recovered_generator),
                    "degree_inverse_recovers_generator": generated.recovery_matches_generator,
                    "exact_order_or_primality_claimed_by_transfer_backend": generated.exact_order_or_primality_claimed,
                    "cross_certificate_witness_consistency": witnesses_are_consistent,
                    "closed_point_pullback": closed_point_pullback,
                    "jacobian_pushforward": jacobian_pushforward,
                    "image_endomorphism": image_endomorphism,
                    "torsion_projector": torsion_projector,
                });
                json!({
                    "ec1": binding.ec1,
                    "curve_uid": binding.curve_uid,
                    "map_uid": map_uid,
                    "source_cover_uid": source_uid,
                    "declared_order": binding.order.to_string(),
                    "degree_common_factor": common_factor,
                    "replay_state": "verified",
                    "status": "supported_on_named_generated_subgroup",
                    "scope": "named_generated_subgroup_only",
                    "binding": binding_record,
                    "exact_order_evidence": exact_order_evidence,
                    "certificate": certificate_record,
                    "failures": [],
                })
            })
            .collect(),
    )
}

fn prime_replay_disposition_row(
    representation: &Value,
    binding: Option<&DirectPrimeNamedSubgroupBinding>,
    map_uid: &Value,
    source_uid: &Value,
    replay_state: &'static str,
    status: &'static str,
    obligation: &'static str,
    reason: String,
    p: &BigUint,
) -> Value {
    let declared_order = binding
        .map(|binding| json!(binding.annihilator.to_string()))
        .unwrap_or_else(|| representation["curve"]["subgroup_order"].clone());
    let common_factor = binding.map(|binding| {
        if binding.annihilator.bit(0) {
            1u32
        } else {
            2u32
        }
    });
    let failures = if replay_state == "failed" {
        json!([{"obligation": obligation, "reason": reason.clone()}])
    } else {
        json!([])
    };
    json!({
        "ec1": binding
            .map(|binding| Value::String(binding.ec1.clone()))
            .unwrap_or_else(|| representation["ec1"].clone()),
        "curve_uid": binding
            .map(|binding| Value::String(binding.curve_uid.clone()))
            .unwrap_or_else(|| representation["curve_uid"].clone()),
        "map_uid": map_uid,
        "source_cover_uid": source_uid,
        "declared_order": declared_order,
        "degree_common_factor": common_factor,
        "replay_state": replay_state,
        "status": status,
        "scope": "named_generated_subgroup_only",
        "field_primality": prime_proof_evidence(p),
        "annihilator_primality": binding.map(|binding| prime_proof_evidence(&binding.annihilator)),
        "certificate": Value::Null,
        "reason": reason,
        "failures": failures,
    })
}

fn prime_replay_failure_row(
    representation: &Value,
    binding: Option<&DirectPrimeNamedSubgroupBinding>,
    map_uid: &Value,
    source_uid: &Value,
    failure: &CatalogReplayFailure,
    p: &BigUint,
) -> Value {
    let replay_state = if failure.status.starts_with("unsupported_") {
        "unsupported"
    } else {
        "failed"
    };
    prime_replay_disposition_row(
        representation,
        binding,
        map_uid,
        source_uid,
        replay_state,
        failure.status,
        failure.obligation,
        failure.reason.clone(),
        p,
    )
}

fn prime_subgroup_obligations(
    target: &ResolvedTarget,
    model: &checker::Model,
    cover: Option<&PrimeQuadraticCoverP>,
    source_uid: &Value,
    map_uid: &Value,
) -> Value {
    let checker::Field::Prime(p) = &model.field else {
        return Value::Array(Vec::new());
    };
    let Some(representations) = target.representations.as_array() else {
        return Value::Array(Vec::new());
    };
    let mut ec1_counts = BTreeMap::<&str, usize>::new();
    let mut uid_counts = BTreeMap::<&str, usize>::new();
    for representation in representations {
        if let Some(ec1) = representation.get("ec1").and_then(Value::as_str) {
            *ec1_counts.entry(ec1).or_default() += 1;
        }
        if let Some(uid) = representation.get("curve_uid").and_then(Value::as_str) {
            *uid_counts.entry(uid).or_default() += 1;
        }
    }

    Value::Array(
        representations
            .iter()
            .map(|representation| {
                let duplicate_identity = representation
                    .get("ec1")
                    .and_then(Value::as_str)
                    .is_some_and(|ec1| ec1_counts.get(ec1).copied().unwrap_or_default() > 1)
                    || representation
                        .get("curve_uid")
                        .and_then(Value::as_str)
                        .is_some_and(|uid| {
                            uid_counts.get(uid).copied().unwrap_or_default() > 1
                        });
                if duplicate_identity {
                    return prime_replay_disposition_row(
                        representation,
                        None,
                        map_uid,
                        source_uid,
                        "failed",
                        "failed_invalid_named_subgroup_data",
                        "exact_identity_join",
                        "duplicate EC1 alias or curve_uid in the resolved registry row".into(),
                        p,
                    );
                }
                if let Err(reason) = validate_prime_registry_identity(
                    target,
                    representation,
                    p,
                    &model.a,
                    &model.b,
                ) {
                    return prime_replay_disposition_row(
                        representation,
                        None,
                        map_uid,
                        source_uid,
                        "failed",
                        "failed_invalid_named_subgroup_data",
                        "exact_identity_join",
                        reason,
                        p,
                    );
                }

                match assess_direct_prime_named_subgroup(
                    cover,
                    representation,
                    p,
                    &model.a,
                    &model.b,
                ) {
                    DirectPrimeNamedSubgroupAssessment::Supported(certificate) => {
                        let push_pull = match cover
                            .expect("supported assessment requires a checked cover")
                            .push_pull_composition_certificate(&certificate.pull_push.pullback)
                        {
                            Ok(push_pull) => push_pull,
                            Err(error) => {
                                let failure = CatalogReplayFailure::transfer_arithmetic(
                                    "push_pull_composition",
                                    format!(
                                        "{}: push-pull certificate: {error}",
                                        certificate.binding.ec1
                                    ),
                                );
                                return prime_replay_failure_row(
                                    representation,
                                    Some(&certificate.binding),
                                    map_uid,
                                    source_uid,
                                    &failure,
                                    p,
                                );
                            }
                        };
                        let witnesses_are_consistent =
                            push_pull.input == certificate.pull_push.pullback
                                && push_pull.pushforward == certificate.pull_push.pushforward;
                        if !witnesses_are_consistent {
                            let failure = CatalogReplayFailure::transfer_arithmetic(
                                "cross_certificate_witness_consistency",
                                format!(
                                    "{}: pull-push and push-pull certificates disagree",
                                    certificate.binding.ec1
                                ),
                            );
                            return prime_replay_failure_row(
                                representation,
                                Some(&certificate.binding),
                                map_uid,
                                source_uid,
                                &failure,
                                p,
                            );
                        }
                        let binding_record = json!({
                            "target_model_sha256": target.model_sha256,
                            "coordinate_model": "short_weierstrass_prime_field",
                            "element_encoding": "canonical_lowercase_hex_integer_modulo_characteristic",
                            "field": {
                                "characteristic": p.to_string(),
                                "degree": 1,
                            },
                        });
                        let exact_order_evidence = json!({
                            "generated_subgroup_cardinality": "proved",
                            "argument": "proved-prime annihilator plus checked affine nonidentity and annihilation",
                            "annihilator_primality": prime_proof_evidence(&certificate.binding.annihilator),
                            "ambient_group_order_claimed": false,
                        });
                        let pull_push = prime_pull_push_value(&certificate.pull_push);
                        let push_pull = prime_push_pull_value(&push_pull);
                        let corpus_projection = json!({
                            "schema": "odd-subgroup-transfer-certificates/v1-named-subgroup-projection",
                            "fiber_kind": certificate.fiber_kind.as_str(),
                            "pullback_witness": balanced_divisor_value(&certificate.pull_push.pullback),
                            "typed_pushforward": prime_point_value(&certificate.pull_push.pushforward),
                            "twice_generator": prime_point_value(&certificate.pull_push.twice_input),
                            "recovered_generator": prime_point_value(&certificate.recovered_generator),
                            "runtime_comparison": "projection_fields_are_checked_against_the_committed_odd_corpus_by_the_test_suite",
                        });
                        let independent_reference_coverage = if p == &BigUint::from(5u32)
                            && model.a.is_zero()
                            && model.b == BigUint::one()
                            && cover.is_some_and(|cover| cover.shift().is_zero())
                        {
                            "production pushforward and both compositions are exhaustively checked on all 36 canonical source classes against the F25 root-orbit oracle"
                        } else {
                            "no candidate-specific arbitrary-class independent oracle replay is attached to this sweep row"
                        };
                        let certificate_record = json!({
                            "claim_scope": "named_generated_subgroup_of_exact_prime_order",
                            "annihilator": certificate.binding.annihilator.to_string(),
                            "map_degree": 2,
                            "degree_inverse_mod_annihilator": certificate.degree_inverse_mod_annihilator.to_string(),
                            "generator": prime_point_value(&certificate.binding.generator),
                            "generator_is_on_target": true,
                            "generator_is_nonidentity": true,
                            "annihilator_kills_target_generator": true,
                            "pullback": balanced_divisor_value(&certificate.pull_push.pullback),
                            "pullback_is_nonidentity": true,
                            "annihilator_kills_pullback": true,
                            "pull_push": pull_push,
                            "push_pull": push_pull,
                            "arbitrary_class_pushforward_backend": "implemented; this runtime certificate evaluates the named pullback witness only",
                            "independent_reference_coverage": independent_reference_coverage,
                            "recovered_generator": prime_point_value(&certificate.recovered_generator),
                            "degree_inverse_recovers_generator": true,
                            "exact_order_or_primality_claimed_by_transfer_backend": false,
                            "cross_certificate_witness_consistency": witnesses_are_consistent,
                            "odd_catalog_projection": corpus_projection,
                        });
                        json!({
                            "ec1": certificate.binding.ec1,
                            "curve_uid": certificate.binding.curve_uid,
                            "map_uid": map_uid,
                            "source_cover_uid": source_uid,
                            "declared_order": certificate.binding.annihilator.to_string(),
                            "degree_common_factor": 1,
                            "replay_state": "verified",
                            "status": "supported_on_named_generated_subgroup",
                            "scope": "named_generated_subgroup_only",
                            "binding": binding_record,
                            "field_primality": prime_proof_evidence(p),
                            "exact_order_evidence": exact_order_evidence,
                            "certificate": certificate_record,
                            "failures": [],
                        })
                    }
                    DirectPrimeNamedSubgroupAssessment::UnsupportedNonprimeOrder(binding) => {
                        prime_replay_disposition_row(
                            representation,
                            Some(&binding),
                            map_uid,
                            source_uid,
                            "unsupported",
                            "unsupported_nonprime_named_subgroup_order",
                            "exact_prime_order_certificate_family",
                            "the declared subgroup order is composite and lies outside the exact-prime-order certificate family; this is not a claim that the declared subgroup or transfer does not exist".into(),
                            p,
                        )
                    }
                    DirectPrimeNamedSubgroupAssessment::UnsupportedWithoutPrimalityCertificate(binding) => {
                        prime_replay_disposition_row(
                            representation,
                            Some(&binding),
                            map_uid,
                            source_uid,
                            "unsupported",
                            "unsupported_without_primality_certificate",
                            "deterministic_primality",
                            "field modulus or annihilator is outside the accepted deterministic proof range".into(),
                            p,
                        )
                    }
                    DirectPrimeNamedSubgroupAssessment::UnsupportedKernelIntersection {
                        binding,
                        failure,
                    } => prime_replay_failure_row(
                        representation,
                        Some(&binding),
                        map_uid,
                        source_uid,
                        &failure,
                        p,
                    ),
                    DirectPrimeNamedSubgroupAssessment::Failed(failure) => prime_replay_failure_row(
                        representation,
                        None,
                        map_uid,
                        source_uid,
                        &failure,
                        p,
                    ),
                }
            })
            .collect(),
    )
}

fn replay_aggregate_status(obligations: &Value) -> &'static str {
    let Some(rows) = obligations.as_array() else {
        return "not_applicable_no_named_subgroup";
    };
    if rows.is_empty() {
        return "not_applicable_no_named_subgroup";
    }
    let verified = rows
        .iter()
        .filter(|row| row["replay_state"] == "verified")
        .count();
    let unsupported = rows
        .iter()
        .filter(|row| row["replay_state"] == "unsupported")
        .count();
    let failed = rows
        .iter()
        .filter(|row| row["replay_state"] == "failed")
        .count();
    if failed > 0 {
        "failed_for_one_or_more_named_subgroups"
    } else if verified == rows.len() {
        "verified_on_all_named_generated_subgroups"
    } else if verified > 0 {
        "partially_verified_mixed_dispositions"
    } else if unsupported == rows.len() {
        "unsupported_for_all_named_subgroups"
    } else {
        "not_applicable_no_named_subgroup"
    }
}

fn rational_genus3_candidate(
    target: &ResolvedTarget,
    model: &checker::Model,
    cover: &PrimeGenus3QuadraticCoverP,
    gamma: u32,
) -> Result<Value, String> {
    let p = match &model.field {
        checker::Field::Prime(p) => p,
        _ => return Err("genus-three rational cover requires a prime field".into()),
    };
    let source_record = json!({
        "record_kind": "curve_transfer_sweep_internal_hyperelliptic_model",
        "catalog_schema_status": "not_an_hc1_or_hyperelliptic_infrastructure_record",
        "field": {
            "label": target.model["field"],
            "p": target.model["p"],
        },
        "form": "v^2=f(u)",
        "h": [],
        "f": encoded(cover.source_coefficients().to_vec()),
        "genus": 3,
        "infinity": {
            "configuration": "one_rational_point",
            "source_degree": 7,
        },
    });
    let source_hash = checker::digest(source_record.to_string().as_bytes());
    let source_uid = format!("urn:curve-transfer-sweep-source:1:sha256:{source_hash}");
    let map_record = json!({
        "record_kind": "curve_transfer_sweep_internal_rational_cover_map",
        "catalog_schema_status": "not_a_cv1_or_hyperelliptic_infrastructure_record",
        "source_model_uid": source_uid.clone(),
        "target_model_sha256": target.model_sha256,
        "target_model_json": target.model_json,
        "degree": 2,
        "source_coordinates": ["u", "v"],
        "target_coordinates": ["x", "y"],
        "coordinate_map": {
            "x": {
                "numerator_ascending_u": [format!("0x{:x}", cover.gamma()), "0x0", "0x1"],
                "denominator_ascending_u": ["0x0", "0x1"],
            },
            "y": {
                "v_multiplier_numerator_ascending_u": ["0x1"],
                "v_multiplier_denominator_ascending_u": ["0x0", "0x0", "0x1"],
                "offset": [],
            },
        },
        "infinity_behavior": {
            "fiber_over_target_infinity": ["source_(0,0)", "source_infinity"],
            "ramification": "both_points_unramified",
        },
    });
    let map_hash = checker::digest(map_record.to_string().as_bytes());
    let map_uid = format!("urn:curve-transfer-sweep-map:1:sha256:{map_hash}");
    let geometry_certificate = cover
        .geometry_certificate()
        .map_err(|error| format!("replay genus-three geometry certificate: {error}"))?;
    if !geometry_certificate.validates_family() {
        return Err(
            "genus-three geometry certificate does not validate every family witness".into(),
        );
    }
    let geometry_certificate = serde_json::to_value(geometry_certificate)
        .map_err(|error| format!("serialize genus-three geometry certificate: {error}"))?;
    let prime_proof = serde_json::to_value(prime_proof_evidence(p))
        .map_err(|error| format!("serialize prime proof: {error}"))?;
    Ok(json!({
        "candidate_id": map_uid.clone(),
        "family": SweepFamily::PrimeRationalQuadraticPullbackGenus3V1,
        "parameters": {"gamma": gamma},
        "catalog_record_status": "not_promoted_to_hc1_or_cv1",
        "target": {
            "model": target.model,
            "model_sha256": target.model_sha256,
            "icv1_slug": target.slug,
            "icv1": target.icv1,
        },
        "source": {
            "source_uid": source_uid,
            "record": source_record,
        },
        "map": {
            "map_uid": map_uid,
            "record": map_record,
        },
        "certificate": geometry_certificate,
        "field_of_definition": {
            "relation": "same_as_target",
            "field": target.model["field"],
            "prime_proof": prime_proof,
            "extension_field": null,
        },
        "statuses": {
            "explicit_construction": "verified",
            "smoothness_and_genus": "verified_by_typed_constructor",
            "defining_equation_identity": "verified_cleared_denominator_polynomial_identity",
            "map_degree": "theorem_derived_degree_2_from_checked_family_witness",
            "map_separability": "theorem_derived_separable_in_admitted_odd_characteristic",
            "infinity_behavior": "theorem_derived_from_checked_family_witness",
            "transfer_runtime_constructor": "typed_geometry_constructor_replayed",
            "jacobian_arithmetic": "checked_one_infinity_genus_3_backend_available_not_replayed_by_sweep",
            "point_class_pullback": "legacy_bounded_backend_not_bound_to_this_typed_candidate",
            "arbitrary_class_pushforward": "unsupported_not_implemented",
            "composition_identities": "unsupported_not_verified",
            "subgroup_transfer": "unsupported_not_verified",
            "solver_evidence": "unsupported_not_implemented",
            "dlp_advantage": "unsupported_not_evaluated",
        },
        "subgroup_obligations": subgroup_obligations(target, 2),
    }))
}

fn plane_quartic_candidate(
    target: &ResolvedTarget,
    transfer: &PlaneQuarticTransfer,
) -> Result<Value, String> {
    let certificate = transfer.certificate();
    if !certificate.target_nonsingular_verified
        || !certificate.source_smoothness_verified
        || !certificate.defining_equation_identity_verified
        || !certificate.separable_in_odd_characteristic
        || !certificate.unique_source_infinity_verified
        || !certificate.infinity_maps_to_target_infinity
        || !certificate.displayed_tuple_has_basepoint_at_infinity
        || !certificate.infinity_extension_verified_by_local_parameter
        || certificate.infinity_extension_ramification_index != 2
    {
        return Err("plane-quartic typed certificate did not replay every witness".into());
    }
    let fingerprint = transfer.fingerprint();
    let adapter_sha256 =
        checker::digest(include_bytes!("../cryptanalysis/plane_quartic_transfer.rs"));
    let picard_sha256 = checker::digest(include_bytes!("../cryptanalysis/plane_quartic_pic.rs"));
    let coefficients: Vec<String> = transfer
        .source_model()
        .iter()
        .map(|coefficient| format!("0x{coefficient:x}"))
        .collect();
    let source_record = json!({
        "record_kind": "curve_transfer_sweep_internal_plane_quartic_model",
        "catalog_schema_status": "not_an_hc1_or_hyperelliptic_infrastructure_record",
        "content_identity": {
            "hash": "sha256",
            "preimage": "compact sorted-key UTF-8 JSON of this complete record with no trailing newline",
        },
        "field": {"label": target.model["field"], "p": target.model["p"]},
        "coordinate_order": ["X", "V", "Z"],
        "form": "V^4-X^3*Z-a*X*Z^3-b*Z^4=0",
        "coefficient_monomial_exponents_X_V_Z": [
            [4,0,0], [3,1,0], [3,0,1], [2,2,0], [2,1,1],
            [2,0,2], [1,3,0], [1,2,1], [1,1,2], [1,0,3],
            [0,4,0], [0,3,1], [0,2,2], [0,1,3], [0,0,4]
        ],
        "coefficients_mons_of_degree_4": coefficients,
        "coefficient_parameters": {
            "a": format!("0x{:x}", fingerprint.a),
            "b": format!("0x{:x}", fingerprint.b),
        },
        "genus": 3,
        "curve_type": "smooth_plane_quartic_non_hyperelliptic",
        "infinity": {
            "configuration": "one_rational_point",
            "point_X_V_Z": ["0x1", "0x0", "0x0"],
            "smoothness_witness": "F_Z(P0)=-1",
        },
    });
    let source_hash = checker::digest(source_record.to_string().as_bytes());
    let source_uid = format!("urn:curve-transfer-sweep-source:1:sha256:{source_hash}");
    let picard_record = json!({
        "record_kind": "curve_transfer_sweep_internal_plane_quartic_picard_context",
        "catalog_schema_status": "not_a_curve_catalog_or_jacobian_catalog_record",
        "content_identity": {
            "hash": "sha256",
            "preimage": "compact sorted-key UTF-8 JSON of this complete record with no trailing newline",
        },
        "source_model_uid": source_uid.clone(),
        "base_point_X_V_Z": ["0x1", "0x0", "0x0"],
        "backend": "plane_quartic_pic",
        "backend_module": "src/cryptanalysis/plane_quartic_pic.rs",
        "backend_source_sha256": picard_sha256,
        "canonical_representation": "Exc(P) or reduced-row-echelon 3x6 conic matrix",
        "operations": ["zero", "canonical_equality", "addition", "negation", "subtraction", "scalar_multiplication", "deck_action"],
    });
    let picard_hash = checker::digest(picard_record.to_string().as_bytes());
    let picard_uid = format!("urn:curve-transfer-sweep-picard:1:sha256:{picard_hash}");
    let map_record = json!({
        "record_kind": "curve_transfer_sweep_internal_plane_quartic_map",
        "catalog_schema_status": "not_a_cv1_or_hyperelliptic_infrastructure_record",
        "content_identity": {
            "hash": "sha256",
            "preimage": "compact sorted-key UTF-8 JSON of this complete record with no trailing newline",
        },
        "source_model_uid": source_uid.clone(),
        "picard_context_uid": picard_uid.clone(),
        "target_model_sha256": target.model_sha256,
        "target_model_json": target.model_json,
        "degree": 2,
        "source_coordinates": ["X", "V", "Z"],
        "target_projective_coordinates": ["X_E", "Y_E", "Z_E"],
        "affine_formula": "(x,v)->(x,v^2)",
        "projective_rational_formula_off_infinity": ["X*Z", "V^2", "Z^2"],
        "infinity_behavior": {
            "source_point_X_V_Z": ["0x1", "0x0", "0x0"],
            "raw_projective_tuple_at_source_infinity": ["0x0", "0x0", "0x0"],
            "raw_tuple_is_everywhere_defined": false,
            "extended_image": "target_infinity",
            "local_chart": "X=1, w=V/X, z=Z/X",
            "source_relation": "z=w^4+O(w^12)",
            "target_uniformizer": "-x/y=-z/w^2",
            "ramification_index": 2,
        },
    });
    let map_hash = checker::digest(map_record.to_string().as_bytes());
    let map_uid = format!("urn:curve-transfer-sweep-map:1:sha256:{map_hash}");
    let subgroup_obligations = plane_quartic_subgroup_obligations(target, transfer);
    let subgroup_status = if subgroup_obligations.as_array().is_some_and(|rows| {
        rows.iter()
            .any(|row| row["status"] == "tested_injective_exact_odd_order")
    }) {
        "tested_for_at_least_one_exact_registry_odd_order_generator"
    } else {
        "not_verified_no_supported_exact_registry_generator"
    };
    Ok(json!({
        "candidate_id": map_uid.clone(),
        "family": SweepFamily::PrimePlaneQuarticPicardV1,
        "parameters": {},
        "catalog_record_status": "not_promoted_to_hc1_cv1_or_a_jacobian_catalog_schema",
        "target": {
            "model": target.model,
            "model_sha256": target.model_sha256,
            "icv1_slug": target.slug,
            "icv1": target.icv1,
            "representations": target.representations,
        },
        "source": {"source_uid": source_uid, "record": source_record},
        "picard": {"picard_uid": picard_uid, "record": picard_record},
        "map": {"map_uid": map_uid, "record": map_record},
        "implementation": {
            "adapter_module": "src/cryptanalysis/plane_quartic_transfer.rs",
            "adapter_source_sha256": adapter_sha256,
            "picard_module": "src/cryptanalysis/plane_quartic_pic.rs",
            "picard_source_sha256": picard_sha256,
            "package_version": env!("CARGO_PKG_VERSION"),
        },
        "certificate": {
            "target_nonsingular_verified": certificate.target_nonsingular_verified,
            "source_smoothness_verified": certificate.source_smoothness_verified,
            "source_genus": certificate.source_genus,
            "target_genus": certificate.target_genus,
            "defining_equation_identity_verified": certificate.defining_equation_identity_verified,
            "map_degree": certificate.map_degree,
            "separable_in_odd_characteristic": certificate.separable_in_odd_characteristic,
            "unique_source_infinity_verified": certificate.unique_source_infinity_verified,
            "infinity_maps_to_target_infinity": certificate.infinity_maps_to_target_infinity,
            "displayed_tuple_has_basepoint_at_infinity": certificate.displayed_tuple_has_basepoint_at_infinity,
            "infinity_extension_verified_by_local_parameter": certificate.infinity_extension_verified_by_local_parameter,
            "infinity_extension_ramification_index": certificate.infinity_extension_ramification_index,
            "field_of_definition": certificate.field_of_definition,
            "evidence_scope": certificate.evidence_scope,
        },
        "field_of_definition": {
            "relation": "same_as_target",
            "field": target.model["field"],
            "prime_admission": "proved_by_complete_deterministic_trial_division_below_2_pow_31",
            "extension_field": null,
        },
        "statuses": {
            "proved_existence": "explicit_elementary_family_for_supported_input",
            "explicit_construction": "verified",
            "smoothness_and_genus": "verified_by_runtime_plane_quartic_smoothness_certificate_and_family_theorem",
            "defining_equation_identity": "verified_exact_substitution_identity",
            "map_degree": "verified_degree_2_function_field_extension",
            "map_separability": "verified_in_supported_odd_characteristic",
            "infinity_behavior": "exact_family_chartwise_derivation_with_ramification_index_2_not_independent_oracle",
            "jacobian_arithmetic": "genuine_canonical_plane_quartic_picard_backend_constructed",
            "point_class_pullback": "implemented_including_split_nonsplit_ramified_and_infinity_fibres",
            "deck_and_norm_operators": "implemented_on_canonical_classes",
            "rational_source_point_class_pushforward": "implemented",
            "exact_provenance_pullback_pushforward": "implemented_pi_star_pi_star_equals_2",
            "arbitrary_class_pushforward": "unsupported_divisor_support_decoder_not_implemented",
            "composition_identities": "implemented_on_exact_provenance_domains_not_independently_replayed",
            "subgroup_transfer": subgroup_status,
            "independent_divisor_map_oracle": "open_obligation_independent_plane_quartic_divisor_map_oracle",
            "solver_evidence": "unsupported_not_implemented",
            "dlp_advantage": "unsupported_not_evaluated",
        },
        "subgroup_obligations": subgroup_obligations,
        "claim_boundary": "the explicit construction and typed arithmetic do not establish arbitrary-class pushforward, family-wide subgroup preservation, an independent oracle, a solver, scaling, or DLP advantage",
    }))
}

fn plane_quartic_subgroup_obligations(
    target: &ResolvedTarget,
    transfer: &PlaneQuarticTransfer,
) -> Value {
    let mut rows = Vec::new();
    let Some(representations) = target.representations.as_array() else {
        return Value::Array(rows);
    };
    for representation in representations {
        let mut row = json!({
            "ec1": representation["ec1"],
            "curve_uid": representation["curve_uid"],
            "declared_order": representation["curve"]["subgroup_order"],
            "declared_generator": representation["curve"]["generator"],
            "status": "unsupported_missing_or_malformed_generator_or_order",
            "conditions": "requires an exact direct-short-Weierstrass representation binding, canonical affine generator coordinates, an exact odd order within the Hasse bound, complete order factorization, target annihilation, nonzero exact-order pullback, and retained-provenance pi_*pi^*=[2] replay; this is not the independent divisor-map oracle",
        });
        if let Err(reason) = representation_matches_plane_quartic_target(representation, transfer) {
            row["status"] = json!("unsupported_representation_not_exact_direct_target_model");
            row["reason"] = json!(reason);
            rows.push(row);
            continue;
        }
        let parsed = (|| -> Result<(QuarticTargetPoint, u64), String> {
            let generator = representation["curve"]["generator"]
                .as_array()
                .filter(|coordinates| coordinates.len() == 2)
                .ok_or_else(|| "generator is not two affine coordinates".to_string())?;
            let x = checker::number(
                generator[0]
                    .as_str()
                    .ok_or_else(|| "generator x is not a string".to_string())?,
            )?
            .to_u32()
            .ok_or_else(|| "generator x does not fit the backend".to_string())?;
            let y = checker::number(
                generator[1]
                    .as_str()
                    .ok_or_else(|| "generator y is not a string".to_string())?,
            )?
            .to_u32()
            .ok_or_else(|| "generator y does not fit the backend".to_string())?;
            let order = checker::number(
                representation["curve"]["subgroup_order"]
                    .as_str()
                    .ok_or_else(|| "subgroup order is not a string".to_string())?,
            )?
            .to_u64()
            .ok_or_else(|| "subgroup order does not fit the backend".to_string())?;
            Ok((QuarticTargetPoint::Affine { x, y }, order))
        })();
        let (generator, order) = match parsed {
            Ok(value) => value,
            Err(reason) => {
                row["reason"] = json!(reason);
                rows.push(row);
                continue;
            }
        };
        if order.is_multiple_of(2) {
            row["status"] = json!("unsupported_even_order_degree_not_coprime");
            row["reason"] =
                json!("degree two does not prove injectivity on an even-order subgroup");
            rows.push(row);
            continue;
        }
        match transfer.certify_exact_odd_subgroup(generator, order) {
            Ok(certificate) => {
                row["status"] = json!("tested_injective_exact_odd_order");
                row["certificate"] = json!({
                    "order": certificate.order.to_string(),
                    "order_is_odd": certificate.order_is_odd,
                    "distinct_prime_factors": certificate.distinct_prime_factors,
                    "factorization_verified": certificate.factorization_verified,
                    "target_generator_has_exact_order": certificate.target_generator_has_exact_order,
                    "pullback_is_nonzero": certificate.pullback_is_nonzero,
                    "pullback_is_annihilated_by_order": certificate.pullback_is_annihilated_by_order,
                    "pullback_has_exact_order": certificate.pullback_has_exact_order,
                    "push_pull_provenance_replay_equals_degree_two": certificate.push_pull_provenance_replay_equals_degree_two,
                    "push_pull_evidence_scope": "retained_provenance_replay_not_independent_divisor_map_oracle",
                    "conclusion": certificate.conclusion,
                });
            }
            Err(QuarticTransferError::UnsupportedSubgroupOrder { reason }) => {
                row["status"] = json!("unsupported_exact_odd_order_not_certified");
                row["reason"] = json!(reason);
            }
            Err(QuarticTransferError::IncorrectSubgroupOrder) => {
                row["status"] = json!("rejected_declared_order_not_exact_for_generator");
                row["reason"] = json!("the declared order failed exact target-order replay");
            }
            Err(error) => {
                row["status"] = json!("rejected_invalid_registry_generator_or_transfer_replay");
                row["reason"] = json!(error.to_string());
            }
        }
        rows.push(row);
    }
    Value::Array(rows)
}

fn representation_matches_plane_quartic_target(
    representation: &Value,
    transfer: &PlaneQuarticTransfer,
) -> Result<(), &'static str> {
    if !representation["ec1"].is_string() || !representation["curve_uid"].is_string() {
        return Err("representation is missing its EC1 or curve UID identity");
    }
    let fingerprint = transfer.fingerprint();
    let field = &representation["field"];
    if field["characteristic"].as_u64() != Some(u64::from(fingerprint.p))
        || field["degree"].as_u64() != Some(1)
        || field["representation"].as_str() != Some("prime")
    {
        return Err("representation field is not the exact target prime field");
    }
    let curve = &representation["curve"];
    if curve["model"].as_str() != Some("short Weierstrass") {
        return Err("representation is not in direct short-Weierstrass coordinates");
    }
    let coefficients = curve["coefficients"]
        .as_array()
        .filter(|coefficients| coefficients.len() == 5)
        .ok_or("representation does not have five Weierstrass coefficients")?;
    let parsed = coefficients
        .iter()
        .map(Value::as_u64)
        .collect::<Option<Vec<_>>>()
        .ok_or("representation coefficients are not prime-field integers")?;
    if parsed != [0, 0, 0, u64::from(fingerprint.a), u64::from(fingerprint.b)] {
        return Err("representation coefficients do not equal the resolved target model");
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CompanionRuntimeDisposition {
    Verified {
        e1_generic_fibers: usize,
        e2_generic_fibers: usize,
    },
    NoRationalWeierstrassPoint,
    AboveBoundedReplayLimit,
    WordSizeUnsupported,
    NoGenericRationalFiber {
        e1_generic_fibers: usize,
        e2_generic_fibers: usize,
    },
}

fn replay_companion_runtime(
    geometry: &CompanionQuotientGeometry,
) -> Result<CompanionRuntimeDisposition, String> {
    let Some(p) = geometry.characteristic().to_u64() else {
        return Ok(CompanionRuntimeDisposition::WordSizeUnsupported);
    };
    if p >= BIELLIPTIC_MAX_P {
        return Ok(CompanionRuntimeDisposition::WordSizeUnsupported);
    }
    if p > COMPANION_RUNTIME_REPLAY_MAX_P {
        return Ok(CompanionRuntimeDisposition::AboveBoundedReplayLimit);
    }
    let coefficients = geometry
        .shifted_cubic_u64()
        .ok_or_else(|| "word-sized companion coefficients failed to encode".to_string())?;
    let runtime = match Bielliptic::new(p, coefficients) {
        Ok(runtime) => runtime,
        Err(BiellipticError::NoRationalWeierstrassPoint) => {
            return Ok(CompanionRuntimeDisposition::NoRationalWeierstrassPoint);
        }
        Err(error) => {
            return Err(format!(
                "legacy companion quotient runtime rejected checked geometry: {error:?}"
            ));
        }
    };
    let [expected_a2, expected_a4, expected_a6] =
        geometry
            .companion_coefficients()
            .each_ref()
            .map(|coefficient| {
                coefficient
                    .to_u64()
                    .expect("p < 2^31 makes every reduced coefficient word-sized")
            });
    if runtime.e2.a2 != expected_a2 || runtime.e2.a4 != expected_a4 || runtime.e2.a6 != expected_a6
    {
        return Err("legacy runtime companion coefficients differ from checked geometry".into());
    }
    let shifted = geometry.shifted_cubic();
    let expected_e1 = [
        shifted[2].to_u64().unwrap(),
        shifted[1].to_u64().unwrap(),
        shifted[0].to_u64().unwrap(),
    ];
    if [runtime.e1.a2, runtime.e1.a4, runtime.e1.a6] != expected_e1 {
        return Err("legacy runtime primary quotient differs from shifted target cubic".into());
    }

    let mut generic_fibers = [0usize; 2];
    for quotient in [Quotient::E1, Quotient::E2] {
        let other = match quotient {
            Quotient::E1 => Quotient::E2,
            Quotient::E2 => Quotient::E1,
        };
        let curve = *runtime.curve(quotient);
        for point in curve.rational_points() {
            if !runtime.fiber_generic(quotient, &point) {
                continue;
            }
            let pulled = runtime.pull(quotient, &point);
            if !runtime.jac.is_valid(&pulled) {
                return Err("legacy runtime produced an invalid pulled-back divisor".into());
            }
            if runtime.push(quotient, &pulled) != curve.mul(&point, 2) {
                return Err("legacy runtime same-factor push-pull identity failed".into());
            }
            if runtime.push(other, &pulled).is_some() {
                return Err("legacy runtime cross-factor composite was nonzero".into());
            }
            generic_fibers[match quotient {
                Quotient::E1 => 0,
                Quotient::E2 => 1,
            }] += 1;
        }
    }
    if generic_fibers.contains(&0) {
        Ok(CompanionRuntimeDisposition::NoGenericRationalFiber {
            e1_generic_fibers: generic_fibers[0],
            e2_generic_fibers: generic_fibers[1],
        })
    } else {
        Ok(CompanionRuntimeDisposition::Verified {
            e1_generic_fibers: generic_fibers[0],
            e2_generic_fibers: generic_fibers[1],
        })
    }
}

fn companion_quotient_record(
    target: &ResolvedTarget,
    model: &checker::Model,
    certificate: &checker::Certificate,
    source_identity: &Value,
) -> Result<Value, String> {
    let p = match &model.field {
        checker::Field::Prime(p) => p,
        checker::Field::Extension { p, low } => {
            let disposition = "unsupported_non_prime_field_companion_backend";
            return Ok(json!({
                "relation_to_primary_candidate": "same_genus_2_source_companion_lane_unavailable",
                "disposition": disposition,
                "catalog_record_status": "not_promoted_to_ec1_icv1_or_cv1",
                "source_cover_uid": source_identity["cover_uid"],
                "declared_field_scope": {
                    "label": target.model["field"],
                    "kind": "odd_polynomial_basis_extension",
                    "base_characteristic": p.to_string(),
                    "extension_degree": low.len(),
                    "modulus_low_coefficients": low.iter().map(ToString::to_string).collect::<Vec<_>>(),
                    "basis_policy": "exact_recorded_power_basis_no_change_of_basis",
                },
                "target": null,
                "map": null,
                "certificate": {
                    "support_boundary": "companion_quotient_geometry_and_runtime_are_currently_prime_field_only",
                    "failed_search_semantics": "unsupported_does_not_establish_nonexistence",
                },
                "cross_map_boundary": {
                    "composites": [
                        {"composite": "pi2_*_after_pi1^*", "value": disposition},
                        {"composite": "pi1_*_after_pi2^*", "value": disposition},
                    ],
                    "value": disposition,
                    "transport_disposition": "not_evaluated",
                },
                "statuses": {
                    "explicit_construction": disposition,
                    "smoothness_and_genus": disposition,
                    "defining_equation_identity": disposition,
                    "map_degree": disposition,
                    "map_separability": disposition,
                    "field_of_definition": disposition,
                    "infinity_behavior": disposition,
                    "runtime_replay": disposition,
                    "same_factor_push_pull": disposition,
                    "cross_factor_composition": disposition,
                    "jacobian_factor_decomposition": disposition,
                    "arbitrary_class_pushforward": disposition,
                    "subgroup_transfer_from_primary_target": "not_evaluated",
                    "solver_evidence": "not_evaluated",
                    "dlp_advantage": "not_evaluated",
                },
            }));
        }
        checker::Field::Binary(_) => {
            return Err("companion quotient record received a binary-field candidate".into());
        }
    };
    let unsupported_primality = match prime_proof_status(p) {
        PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13 => None,
        PrimeProofStatus::Composite => Some("unsupported_composite_modulus"),
        PrimeProofStatus::UnsupportedWithoutPrimalityCertificate => {
            Some("unsupported_without_primality_certificate")
        }
    };
    if let Some(disposition) = unsupported_primality {
        return Ok(json!({
            "relation_to_primary_candidate": "same_genus_2_source_second_degree_2_quotient_family",
            "disposition": disposition,
            "catalog_record_status": "not_promoted_to_ec1_icv1_or_cv1",
            "source_cover_uid": source_identity["cover_uid"],
            "target": null,
            "map": null,
            "certificate": {
                "primality_gate": "requires_proved_u64_or_proved_psi13",
                "modulus_decimal": p.to_string(),
            },
            "cross_map_boundary": {
                "composites": [
                    {"composite": "pi2_*_after_pi1^*", "value": "unsupported_without_an_admitted_prime_field"},
                    {"composite": "pi1_*_after_pi2^*", "value": "unsupported_without_an_admitted_prime_field"},
                ],
                "value": "unsupported_without_an_admitted_prime_field",
                "transport_disposition": "not_evaluated",
            },
            "statuses": {
                "explicit_construction": disposition,
                "smoothness_and_genus": disposition,
                "defining_equation_identity": disposition,
                "map_degree": disposition,
                "map_separability": disposition,
                "field_of_definition": disposition,
                "infinity_behavior": disposition,
                "runtime_replay": disposition,
                "same_factor_push_pull": disposition,
                "cross_factor_composition": disposition,
                "jacobian_factor_decomposition": disposition,
                "arbitrary_class_pushforward": disposition,
                "subgroup_transfer_from_primary_target": "not_evaluated",
                "solver_evidence": "not_evaluated",
                "dlp_advantage": "not_evaluated",
            },
        }));
    }
    let coordinate_map = checker::decoded(&certificate.x, &model.field)
        .map_err(|reason| format!("decode companion quotient shift: {reason}"))?;
    if coordinate_map.len() != 3
        || !coordinate_map[1].is_zero()
        || coordinate_map[2] != BigUint::one()
    {
        return Err("verified prime candidate has an unexpected coordinate map".into());
    }
    let geometry = CompanionQuotientGeometry::try_new(
        p.clone(),
        model.a.clone(),
        model.b.clone(),
        coordinate_map[0].clone(),
    )
    .map_err(|error| format!("construct checked companion quotient: {error}"))?;
    if !geometry.validates_identities() {
        return Err("checked companion quotient failed deterministic replay".into());
    }
    if encoded(geometry.source_sextic_coefficients().to_vec()) != certificate.f {
        return Err("companion quotient source differs from the primary sweep candidate".into());
    }
    let checked_short_model = json!({
        "v": "1",
        "form": "y^2=x^3+a*x+b",
        "p": p.to_string(),
        "field": format!("fp-{p}"),
        "a": model.a.to_string(),
        "b": model.b.to_string(),
    });
    let primary_intermediate_model = if let Some(target_model_map) = &certificate.target_model_map {
        if target_model_map.get("source_model") != Some(&checked_short_model)
            || target_model_map.get("target_model") != Some(&target.model)
        {
            return Err(
                "companion primary-quotient provenance differs from the checked target adapter"
                    .into(),
            );
        }
        checked_short_model
    } else {
        // With no degree-one adapter the resolved target itself is the checked
        // short-Weierstrass codomain; retain its exact input encoding.
        target.model.clone()
    };

    let shifted_cubic = geometry
        .shifted_cubic()
        .iter()
        .map(|coefficient| format!("0x{coefficient:x}"))
        .collect::<Vec<_>>();
    let [a2, a4, a6] = geometry.companion_coefficients().each_ref();
    let companion_model = json!({
        "record_kind": "curve_transfer_sweep_internal_companion_elliptic_model",
        "catalog_schema_status": "not_an_ec1_or_icv1_record",
        "v": "1",
        "form": "y^2=x^3+a2*x^2+a4*x+a6",
        "field": target.model["field"],
        "p": p.to_string(),
        "a2": a2.to_string(),
        "a4": a4.to_string(),
        "a6": a6.to_string(),
    });
    let model_hash = checker::digest(companion_model.to_string().as_bytes());
    let model_uid = format!("urn:curve-transfer-sweep-companion-target:1:sha256:{model_hash}");
    let g0 = &geometry.shifted_cubic()[0];
    let map_record = json!({
        "record_kind": "curve_transfer_sweep_internal_companion_quotient_map",
        "catalog_schema_status": "not_a_cv1_or_hyperelliptic_infrastructure_record",
        "source_cover_uid": source_identity["cover_uid"],
        "target_model_uid": model_uid.clone(),
        "degree": 2,
        "source_coordinates": ["u", "v"],
        "target_coordinates": ["z", "w"],
        "coordinate_map": {
            "z": {
                "numerator_ascending_u": [format!("0x{g0:x}")],
                "denominator_ascending_u": ["0x0", "0x0", "0x1"],
            },
            "w": {
                "v_multiplier_numerator_ascending_u": [format!("0x{g0:x}")],
                "v_multiplier_denominator_ascending_u": ["0x0", "0x0", "0x0", "0x1"],
                "offset": [],
            },
        },
        "projective_behavior": {
            "source_infinities": "map_to_(z,w)=(0,+/-g0)",
            "fiber_over_target_infinity": "the_two_geometric_points_above_u=0",
        },
    });
    let map_hash = checker::digest(map_record.to_string().as_bytes());
    let runtime = replay_companion_runtime(&geometry)?;
    let (
        runtime_status,
        same_factor_composition,
        cross_factor_composition,
        arbitrary_class_pushforward,
        e1_generic_fibers_checked,
        e2_generic_fibers_checked,
    ) = match runtime {
        CompanionRuntimeDisposition::Verified {
            e1_generic_fibers,
            e2_generic_fibers,
        } => (
            "legacy_quintic_backend_constructor_and_complete_rational_generic_fibers_replayed",
            "verified_degree_two_on_complete_rational_generic_fibers",
            "verified_zero_on_complete_rational_generic_fibers",
            "implemented_by_legacy_quintic_backend_not_replayed_on_arbitrary_classes_by_sweep",
            e1_generic_fibers,
            e2_generic_fibers,
        ),
        CompanionRuntimeDisposition::NoRationalWeierstrassPoint => (
            "quintic_conversion_requires_rational_weierstrass_point",
            "theorem_derived_degree_two_runtime_not_replayed",
            "theorem_derived_zero_runtime_not_replayed",
            "quintic_conversion_requires_rational_weierstrass_point",
            0,
            0,
        ),
        CompanionRuntimeDisposition::AboveBoundedReplayLimit => (
            "legacy_word_backend_not_invoked_above_bounded_sweep_limit",
            "theorem_derived_degree_two_runtime_not_replayed",
            "theorem_derived_zero_runtime_not_replayed",
            "implemented_by_legacy_quintic_backend_not_replayed_above_bounded_sweep_limit",
            0,
            0,
        ),
        CompanionRuntimeDisposition::WordSizeUnsupported => (
            "runtime_backend_word_size_unsupported",
            "theorem_derived_degree_two_runtime_not_replayed",
            "theorem_derived_zero_runtime_not_replayed",
            "runtime_backend_word_size_unsupported",
            0,
            0,
        ),
        CompanionRuntimeDisposition::NoGenericRationalFiber {
            e1_generic_fibers,
            e2_generic_fibers,
        } => (
            "legacy_quintic_backend_constructor_replayed_no_generic_rational_fiber",
            "theorem_derived_degree_two_runtime_not_replayed",
            "theorem_derived_zero_runtime_not_replayed",
            "implemented_by_legacy_quintic_backend_not_replayed_on_arbitrary_classes_by_sweep",
            e1_generic_fibers,
            e2_generic_fibers,
        ),
    };
    Ok(json!({
        "relation_to_primary_candidate": "same_genus_2_source_second_degree_2_quotient",
        "catalog_record_status": "not_promoted_to_ec1_icv1_or_cv1",
        "target": {
            "model_uid": model_uid,
            "model_sha256": model_hash,
            "record": companion_model,
        },
        "map": {
            "map_uid": format!("urn:curve-transfer-sweep-companion-map:1:sha256:{map_hash}"),
            "record": map_record,
        },
        "cross_map_boundary": {
            "composites": [
                {
                    "composite": "pi2_*_after_pi1^*",
                    "value": "zero",
                    "derivation": "the two primary-deck preimages are exchanged by u->-u and map to elliptic opposites under pi2",
                },
                {
                    "composite": "pi1_*_after_pi2^*",
                    "value": "zero",
                    "derivation": "the two companion-deck preimages are exchanged by (u,v)->(-u,-v) and map to elliptic opposites under pi1",
                },
            ],
            "value": "zero",
            "transport_disposition": "both_natural_cross_maps_annihilate_the_other_elliptic_factor_instead_of_transporting_it",
            "scope": "these statements concern the two natural pullback/pushforward composites and do not exclude separately constructed correspondences",
        },
        "certificate": {
            "shifted_cubic_coefficients_ascending": shifted_cubic,
            "source_identity_matches_primary_candidate": true,
            "primary_quotient": {
                "formula_to_intermediate_short_weierstrass": "(u,v)->(u^2+shift,v)",
                "intermediate_short_weierstrass_model": primary_intermediate_model,
                "intermediate_to_resolved_target_map": certificate.target_model_map,
                "resolved_target_model_sha256": target.model_sha256,
            },
            "companion_quotient_formula": "(u,v)->(g0/u^2,g0*v/u^3)",
            "companion_equation_identity": "verified_exact_cleared_denominator_polynomial_identity",
            "companion_nonsingular": true,
            "same_prime_field_definition": true,
            "separable_in_admitted_characteristic": true,
            "cross_composite_derivations": {
                "pi2_*_after_pi1^*": "primary_deck_pair_maps_to_opposites_under_companion_quotient",
                "pi1_*_after_pi2^*": "companion_deck_pair_maps_to_opposites_under_primary_quotient",
            },
            "runtime_generic_fibers_checked": {
                "primary_quotient_e1": e1_generic_fibers_checked,
                "companion_quotient_e2": e2_generic_fibers_checked,
            },
            "runtime_replay_characteristic_limit_inclusive": COMPANION_RUNTIME_REPLAY_MAX_P,
            "legacy_runtime_characteristic_exclusive_bound": BIELLIPTIC_MAX_P,
        },
        "statuses": {
            "explicit_construction": "verified",
            "smoothness_and_genus": "inherited_from_verified_primary_source_and_checked_companion_nonsingularity",
            "defining_equation_identity": "verified_exact_cleared_denominator_polynomial_identity",
            "map_degree": "theorem_derived_degree_2",
            "map_separability": "theorem_derived_separable_in_admitted_odd_characteristic",
            "field_of_definition": "verified_same_admitted_prime_field_from_exact_coefficients",
            "infinity_behavior": "theorem_derived_from_exact_projective_formulas_not_runtime_replayed_by_sweep",
            "runtime_replay": runtime_status,
            "same_factor_push_pull": same_factor_composition,
            "cross_factor_composition": cross_factor_composition,
            "jacobian_factor_decomposition": "implemented_and_focused_same_implementation_tested_not_replayed_by_sweep",
            "arbitrary_class_pushforward": arbitrary_class_pushforward,
            "subgroup_transfer_from_primary_target": "natural_cross_map_zero_so_no_nontrivial_primary_subgroup_is_injected",
            "solver_evidence": "not_evaluated",
            "dlp_advantage": "not_evaluated",
        },
    }))
}

fn candidate(
    target: &ResolvedTarget,
    model: &checker::Model,
    certificate: &checker::Certificate,
    family: SweepFamily,
    parameters: Value,
    catalog_default: bool,
    evidence_profile: EvidenceProfile,
) -> Result<Value, String> {
    let (source_identity, map_identity) = source_and_map_identities(target, certificate);
    let binary = family == SweepFamily::BinaryCubicPullbackV1;
    let binary_runtime =
        if binary && evidence_profile == EvidenceProfile::ExactRegistryNamedSubgroups {
            Some(binary_runtime_cover(model, certificate)?)
        } else {
            None
        };
    let normalized_target = model.normalization.is_some();
    let normalization_kind = model
        .normalization
        .as_ref()
        .and_then(|map| map["kind"].as_str());
    let montgomery_target = normalization_kind == Some("montgomery_from_short");
    let edwards_target = normalization_kind == Some("edwards_from_short");
    let implemented_normalized_target = montgomery_target || edwards_target;
    let unsupported_normalized_target = normalized_target && !implemented_normalized_target;
    let direct_prime_replay_requested = family == SweepFamily::PrimeQuadraticPullbackV1
        && evidence_profile == EvidenceProfile::ExactRegistryNamedSubgroups
        && !normalized_target;
    let prime_runtime = if direct_prime_replay_requested {
        match &model.field {
            checker::Field::Prime(p)
                if matches!(
                    prime_proof_status(p),
                    PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13
                ) =>
            {
                Some(prime_runtime_cover(model, certificate)?)
            }
            _ => None,
        }
    } else {
        None
    };
    let (prime_proof, extension_field_evidence, transfer_runtime_constructor) = match &model.field {
        checker::Field::Prime(p) => {
            let evidence = serde_json::to_value(prime_proof_evidence(p))
                .map_err(|error| format!("serialize prime proof: {error}"))?;
            let status = if unsupported_normalized_target {
                "unsupported_normalized_target_transfer_backend"
            } else if matches!(
                prime_proof_status(p),
                PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13
            ) {
                let coordinate_map = checker::decoded(&certificate.x, &model.field)
                    .map_err(|reason| format!("decode verified coordinate map: {reason}"))?;
                if coordinate_map.len() != 3
                    || !coordinate_map[1].is_zero()
                    || coordinate_map[2] != BigUint::one()
                {
                    return Err("verified prime candidate has an unexpected coordinate map".into());
                }
                let runtime_source = if let Some(normalization) = &model.normalization {
                    let read = |name: &str| -> Result<BigUint, String> {
                        normalization[name]
                            .as_str()
                            .ok_or_else(|| format!("normalized map is missing `{name}`"))
                            .and_then(checker::number)
                    };
                    let expected_source_model = json!({
                        "v": "1",
                        "form": "y^2=x^3+a*x+b",
                        "p": p.to_string(),
                        "field": format!("fp-{p}"),
                        "a": model.a.to_string(),
                        "b": model.b.to_string(),
                    });
                    if normalization.get("source_model") != Some(&expected_source_model)
                        || normalization.get("target_model") != Some(&target.model)
                    {
                        return Err(
                            "normalized source/target model metadata differs from the exact resolved models"
                                .into(),
                        );
                    }
                    let expected_shift = read("shift_A_over_3")?;
                    let expected_edwards_scale = read("edwards_scale")?;
                    if montgomery_target {
                        let runtime = PrimeMontgomeryQuadraticCoverP::try_new(
                            p.clone(),
                            read("montgomery_A")?,
                            read("montgomery_B")?,
                            coordinate_map[0].clone(),
                        )
                        .map_err(|error| {
                            format!("runtime normalized Montgomery construction: {error}")
                        })?;
                        runtime.validate().map_err(|error| {
                            format!("runtime normalized Montgomery validation: {error}")
                        })?;
                        if runtime.adapter().short_a() != &model.a
                            || runtime.adapter().short_b() != &model.b
                            || &expected_shift != runtime.adapter().shift_a_over_3()
                            || expected_edwards_scale != BigUint::one()
                        {
                            return Err(
                                "normalized Montgomery metadata differs from the typed adapter"
                                    .into(),
                            );
                        }
                        runtime.source_curve().f.coeffs.clone()
                    } else if edwards_target {
                        let target_form = target.model["form"]
                            .as_str()
                            .ok_or_else(|| "normalized Edwards target lacks `form`".to_string())?;
                        let coefficient = |name: &str| -> Result<BigUint, String> {
                            target.model[name]
                                .as_str()
                                .ok_or_else(|| {
                                    format!("normalized Edwards target is missing `{name}`")
                                })
                                .and_then(checker::number)
                        };
                        let edwards_model = match target_form {
                            "a*x^2+y^2=1+d*x^2*y^2" => PrimeEdwardsModelP::Twisted {
                                a: coefficient("a")?,
                                d: coefficient("d")?,
                            },
                            "x^2+y^2=c^2*(1+d*x^2*y^2)" => PrimeEdwardsModelP::Scaled {
                                c: coefficient("c")?,
                                d: coefficient("d")?,
                            },
                            _ => {
                                return Err(format!(
                                    "unsupported normalized Edwards target form `{target_form}`"
                                ));
                            }
                        };
                        let runtime = PrimeEdwardsQuadraticCoverP::try_new(
                            p.clone(),
                            edwards_model,
                            coordinate_map[0].clone(),
                        )
                        .map_err(|error| {
                            format!("runtime normalized Edwards construction: {error}")
                        })?;
                        runtime.validate().map_err(|error| {
                            format!("runtime normalized Edwards validation: {error}")
                        })?;
                        if runtime.adapter().short_a() != &model.a
                            || runtime.adapter().short_b() != &model.b
                            || runtime.adapter().montgomery_adapter().montgomery_a()
                                != &read("montgomery_A")?
                            || runtime.adapter().montgomery_adapter().montgomery_b()
                                != &read("montgomery_B")?
                            || runtime.adapter().montgomery_adapter().shift_a_over_3()
                                != &expected_shift
                            || runtime.adapter().scale() != &expected_edwards_scale
                        {
                            return Err(
                                "normalized Edwards metadata differs from the typed adapter".into(),
                            );
                        }
                        runtime.source_curve().f.coeffs.clone()
                    } else {
                        return Err("unsupported normalized target transfer backend".into());
                    }
                } else {
                    PrimeQuadraticCoverP::try_new(
                        p.clone(),
                        model.a.clone(),
                        model.b.clone(),
                        coordinate_map[0].clone(),
                    )
                    .map_err(|error| format!("runtime prime transfer construction: {error}"))?
                    .source_curve()
                    .f
                    .coeffs
                    .clone()
                };
                if encoded(runtime_source) != certificate.f {
                    return Err(
                        "runtime prime transfer source differs from the verified family certificate"
                            .into(),
                    );
                }
                "runtime_transfer_constructor_replayed"
            } else {
                "unsupported_without_primality_certificate"
            };
            (evidence, Value::Null, status)
        }
        checker::Field::Binary(_) => (
            Value::Null,
            Value::Null,
            if binary_runtime.is_some() {
                "runtime_binary_transfer_constructor_replayed"
            } else {
                "implemented_in_library_not_replayed_by_this_sweep"
            },
        ),
        checker::Field::Extension { p, low } => {
            let evidence = serde_json::to_value(prime_proof_evidence(p))
                .map_err(|error| format!("serialize base-characteristic proof: {error}"))?;
            let basis = (0..low.len())
                .map(|degree| match degree {
                    0 => "1".to_string(),
                    1 => "t".to_string(),
                    _ => format!("t^{degree}"),
                })
                .collect::<Vec<_>>();
            let mut extension_evidence = json!({
                "degree": low.len(),
                "basis": {
                    "kind": "ordered_power_basis",
                    "elements": basis,
                },
                "modulus": {
                    "shape": "t^k + low(t)",
                    "low_coefficients": low.iter().map(|value| value.to_string()).collect::<Vec<_>>(),
                },
                "basis_policy": "exact_recorded_polynomial_basis_no_change_of_basis",
                "runtime_validation": "unsupported_extension_degree",
            });
            let status = if low.len() != 2 {
                "unsupported_odd_extension_degree_transfer_backend"
            } else if let (Some(characteristic), Some(c0), Some(c1)) =
                (p.to_u64(), low[0].to_u64(), low[1].to_u64())
            {
                let field = QuadraticField::try_new(characteristic, [c0, c1])
                    .map_err(|error| format!("runtime quadratic field construction: {error}"))?;
                let coordinate_map = checker::decoded(&certificate.x, &model.field)
                    .map_err(|reason| format!("decode verified coordinate map: {reason}"))?;
                if coordinate_map.len() != 3
                    || !coordinate_map[1].is_zero()
                    || coordinate_map[2] != BigUint::one()
                {
                    return Err(
                        "verified quadratic-extension candidate has an unexpected coordinate map"
                            .into(),
                    );
                }
                let target_a = field
                    .unpack(&model.a)
                    .map_err(|error| format!("decode exact-basis target a: {error}"))?;
                let target_b = field
                    .unpack(&model.b)
                    .map_err(|error| format!("decode exact-basis target b: {error}"))?;
                let shift = field
                    .unpack(&coordinate_map[0])
                    .map_err(|error| format!("decode exact-basis map shift: {error}"))?;
                let runtime = QuadraticCoverK2::try_new(field, target_a, target_b, shift).map_err(
                    |error| format!("runtime quadratic-extension transfer construction: {error}"),
                )?;
                runtime.validate().map_err(|error| {
                    format!("runtime quadratic-extension transfer validation: {error}")
                })?;
                let runtime_source = runtime
                    .source_curve()
                    .f
                    .coefficients()
                    .iter()
                    .map(|coefficient| runtime.field().pack(*coefficient))
                    .collect::<Result<Vec<_>, _>>()
                    .map_err(|error| format!("encode runtime quadratic source: {error}"))?;
                if encoded(runtime_source) != certificate.f {
                    return Err(
                        "runtime quadratic-extension transfer source differs from the verified family certificate"
                            .into(),
                    );
                }
                extension_evidence["runtime_validation"] =
                    json!("proved_irreducible_recorded_quadratic_and_constructor_replayed");
                "runtime_k2_transfer_constructor_replayed"
            } else {
                extension_evidence["runtime_validation"] =
                    json!("unsupported_outside_word_sized_exact_basis_backend");
                "unsupported_odd_extension_field_transfer_backend"
            };
            (evidence, extension_evidence, status)
        }
    };
    let proved_runtime_prime = matches!(
        &model.field,
        checker::Field::Prime(p)
            if !unsupported_normalized_target
                && matches!(
                    prime_proof_status(p),
                    PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13
                )
    );
    let proved_runtime_k2 =
        transfer_runtime_constructor == "runtime_k2_transfer_constructor_replayed";
    let jacobian_arithmetic = match &model.field {
        checker::Field::Binary(_) => "implemented_checked_one_infinity_model",
        checker::Field::Prime(p)
            if matches!(
                prime_proof_status(p),
                PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13
            ) =>
        {
            "strict_proof_split_sextic_backend_available_not_replayed_by_sweep"
        }
        checker::Field::Prime(_) => "unsupported_without_primality_certificate",
        checker::Field::Extension { .. } if proved_runtime_k2 => {
            "exact_basis_k2_balanced_backend_available_not_replayed_by_sweep"
        }
        checker::Field::Extension { low, .. } if low.len() != 2 => {
            "unsupported_odd_extension_degree_backend"
        }
        checker::Field::Extension { .. } => "unsupported_odd_extension_field_backend",
    };
    let arbitrary_class_pushforward = match &model.field {
        checker::Field::Binary(_) => "implemented_in_library_not_replayed_by_this_sweep",
        checker::Field::Prime(_) if unsupported_normalized_target => {
            "unsupported_normalized_target_transfer_backend"
        }
        checker::Field::Prime(_) if proved_runtime_prime => {
            "runtime_constructor_replayed_operations_not_replayed_by_sweep"
        }
        checker::Field::Prime(p) if p <= &BigUint::from(3u32) => {
            "unsupported_odd_transfer_requires_characteristic_greater_than_three"
        }
        checker::Field::Prime(_) => "unsupported_without_primality_certificate",
        checker::Field::Extension { .. } if proved_runtime_k2 => {
            "runtime_k2_constructor_replayed_operations_not_replayed_by_sweep"
        }
        checker::Field::Extension { low, .. } if low.len() != 2 => {
            "unsupported_odd_extension_degree_transfer_backend"
        }
        checker::Field::Extension { .. } => "unsupported_odd_extension_field_transfer_backend",
    };
    let companion_quotient = if family == SweepFamily::PrimeQuadraticPullbackV1 {
        companion_quotient_record(target, model, certificate, &source_identity)?
    } else {
        Value::Null
    };
    let obligations = if let Some(cover) = &binary_runtime {
        binary_subgroup_obligations(
            target,
            cover,
            &source_identity["cover_uid"],
            &map_identity["map_uid"],
        )
    } else if direct_prime_replay_requested && matches!(&model.field, checker::Field::Prime(_)) {
        prime_subgroup_obligations(
            target,
            model,
            prime_runtime.as_ref(),
            &source_identity["cover_uid"],
            &map_identity["map_uid"],
        )
    } else {
        subgroup_obligations(target, certificate.degree)
    };
    let replay_runtime_requested = binary_runtime.is_some()
        || (direct_prime_replay_requested && matches!(&model.field, checker::Field::Prime(_)));
    let subgroup_status = if replay_runtime_requested {
        replay_aggregate_status(&obligations)
    } else {
        "not_verified_by_sweep"
    };
    let has_verified_binary_replay = binary_runtime.is_some()
        && obligations
            .as_array()
            .is_some_and(|rows| rows.iter().any(|row| row["replay_state"] == "verified"));
    let has_verified_prime_replay = direct_prime_replay_requested
        && obligations
            .as_array()
            .is_some_and(|rows| rows.iter().any(|row| row["replay_state"] == "verified"));
    let jacobian_arithmetic = if has_verified_binary_replay {
        "runtime_checked_one_infinity_backend_replayed_on_exact_registry_named_pullback_witnesses"
    } else if has_verified_prime_replay {
        "runtime_checked_split_two_infinity_backend_replayed_on_exact_registry_named_pullback_witnesses"
    } else {
        jacobian_arithmetic
    };
    let arbitrary_class_pushforward = if has_verified_binary_replay {
        "runtime_general_pushforward_backend_replayed_on_exact_registry_named_pullback_witnesses"
    } else if has_verified_prime_replay {
        "runtime_arbitrary_class_pushforward_backend_replayed_on_exact_registry_named_pullback_witnesses"
    } else {
        arbitrary_class_pushforward
    };
    let mut item = json!({
        "candidate_id": map_identity["map_id"],
        "family": family,
        "parameters": parameters,
        "catalog_record_status": if target.registry_status == "exact_registry_match" && catalog_default {
            "matches_current_constructor"
        } else {
            "not_asserted_present_in_catalog"
        },
        "target": {
            "model": target.model,
            "model_sha256": target.model_sha256,
            "icv1_slug": target.slug,
            "icv1": target.icv1,
        },
        "source": source_identity,
        "map": map_identity,
        "companion_quotient": companion_quotient,
        "certificate": certificate,
        "field_of_definition": {
            "relation": "same_as_target",
            "field": target.model["field"],
            "prime_proof": prime_proof,
            "extension_field": extension_field_evidence,
        },
        "statuses": {
            "explicit_construction": "verified",
            "smoothness_and_genus": "verified_by_family_checker",
            "defining_equation_identity": "verified_exact_polynomial_identity",
            "map_degree": "verified_by_family_checker",
            "transfer_runtime_constructor": transfer_runtime_constructor,
            "jacobian_arithmetic": jacobian_arithmetic,
            "arbitrary_class_pushforward": arbitrary_class_pushforward,
            "composition_identities": if has_verified_binary_replay {
                "runtime_composition_endomorphism_and_projector_replayed_on_exact_registry_named_pullback_witnesses"
            } else if has_verified_prime_replay {
                "runtime_pull_push_and_push_pull_replayed_on_exact_registry_named_pullback_witnesses"
            } else if binary {
                "implemented_in_library_not_replayed_by_this_sweep"
            } else if unsupported_normalized_target {
                "unsupported_normalized_target_transfer_backend"
            } else if proved_runtime_prime {
                "runtime_constructor_replayed_operations_not_replayed_by_sweep"
            } else if proved_runtime_k2 {
                "runtime_k2_constructor_replayed_operations_not_replayed_by_sweep"
            } else if matches!(&model.field, checker::Field::Prime(_)) {
                "unsupported_without_primality_certificate"
            } else if matches!(&model.field, checker::Field::Extension { low, .. } if low.len() != 2) {
                "unsupported_odd_extension_degree_transfer_backend"
            } else if matches!(&model.field, checker::Field::Extension { .. }) {
                "unsupported_odd_extension_field_transfer_backend"
            } else {
                "unsupported_for_this_arithmetic_backend"
            },
            "subgroup_transfer": subgroup_status,
            "solver_evidence": "not_evaluated",
            "dlp_advantage": "not_evaluated",
        },
        "subgroup_obligations": obligations,
    });
    if binary_runtime.is_some() {
        item["transfer_certificate_replay"] = json!({
            "profile": "exact_registry_named_subgroups",
            "runtime_projection_only": true,
            "aggregate_status": subgroup_status,
            "verified_named_witness_present": has_verified_binary_replay,
            "claim_scope": "exact_registry_named_generated_subgroups_only; not a complete catalog-corpus record",
        });
        item["implementation"] = json!({
            "evidence_kind": "same_implementation_runtime_replay",
            "package_version": env!("CARGO_PKG_VERSION"),
            "source_manifest": binary_replay_source_manifest(),
        });
    } else if direct_prime_replay_requested && matches!(&model.field, checker::Field::Prime(_)) {
        item["transfer_certificate_replay"] = json!({
            "profile": "exact_registry_named_subgroups",
            "runtime_projection_only": true,
            "aggregate_status": subgroup_status,
            "verified_named_witness_present": has_verified_prime_replay,
            "claim_scope": "exact_registry_named_generated_subgroups_only; not a complete catalog-corpus record",
            "supported_target_models": "direct_short_weierstrass_prime_field_only",
        });
        item["implementation"] = json!({
            "evidence_kind": "same_implementation_runtime_replay",
            "package_version": env!("CARGO_PKG_VERSION"),
            "source_manifest": prime_replay_source_manifest(),
        });
    }
    Ok(item)
}

fn validate_request(request: &SweepRequest) -> Result<(), String> {
    if request.schema != REQUEST_SCHEMA {
        return Err(format!("unsupported request schema `{}`", request.schema));
    }
    if request
        .families
        .contains(&SweepFamily::PrimeRationalQuadraticPullbackGenus3V1)
    {
        return Err(
            "prime_rational_quadratic_pullback_genus3_v1 requires curve-transfer-sweep-request/v2"
                .into(),
        );
    }
    validate_common_request(&request.families, &request.bounds)
}

fn validate_common_request(families: &[SweepFamily], bounds: &SweepBounds) -> Result<(), String> {
    if families.is_empty() {
        return Err("families must not be empty".into());
    }
    let unique: BTreeSet<_> = families.iter().copied().collect();
    if unique.len() != families.len() {
        return Err("families must not contain duplicates".into());
    }
    if bounds.prime_shift_start > bounds.prime_shift_end {
        return Err("prime_shift_start must not exceed prime_shift_end".into());
    }
    if bounds.max_attempts == 0 || bounds.max_attempts > HARD_MAX_ATTEMPTS {
        return Err(format!("max_attempts must be in 1..={HARD_MAX_ATTEMPTS}"));
    }
    if !(1..=4096).contains(&bounds.max_field_bits) {
        return Err("max_field_bits must be in 1..=4096".into());
    }
    if bounds.max_genus == 0 || bounds.max_degree == 0 {
        return Err("max_genus and max_degree must be positive".into());
    }
    Ok(())
}

fn validate_request_v2(
    request: &SweepRequestV2,
) -> Result<(SweepBounds, Option<(u32, u32)>), String> {
    if request.schema != REQUEST_SCHEMA_V2 {
        return Err(format!("unsupported request schema `{}`", request.schema));
    }
    validate_bounds_v2(&request.families, &request.bounds)
}

fn validate_request_v3(
    request: &SweepRequestV3,
) -> Result<(SweepBounds, Option<(u32, u32)>), String> {
    if request.schema != REQUEST_SCHEMA_V3 {
        return Err(format!("unsupported request schema `{}`", request.schema));
    }
    if request.evidence.certificate_replay != CertificateReplayMode::ExactRegistryNamedSubgroups {
        return Err("unsupported certificate replay profile".into());
    }
    validate_bounds_v2(&request.families, &request.bounds)
}

fn validate_bounds_v2(
    families: &[SweepFamily],
    request_bounds: &SweepBoundsV2,
) -> Result<(SweepBounds, Option<(u32, u32)>), String> {
    let bounds = SweepBounds {
        prime_shift_start: request_bounds.prime_shift_start,
        prime_shift_end: request_bounds.prime_shift_end,
        max_attempts: request_bounds.max_attempts,
        max_field_bits: request_bounds.max_field_bits,
        max_genus: request_bounds.max_genus,
        max_degree: request_bounds.max_degree,
    };
    validate_common_request(families, &bounds)?;
    let requests_genus3 = families.contains(&SweepFamily::PrimeRationalQuadraticPullbackGenus3V1);
    let gamma_bounds = match (request_bounds.gamma_start, request_bounds.gamma_end) {
        (Some(_), Some(_)) if !requests_genus3 => {
            return Err("gamma bounds require prime_rational_quadratic_pullback_genus3_v1".into())
        }
        (Some(start), Some(end)) if start > end => {
            return Err("gamma_start must not exceed gamma_end".into())
        }
        (Some(start), Some(end)) => Some((start, end)),
        (None, None) if requests_genus3 => {
            return Err(
                "gamma_start and gamma_end are required for prime_rational_quadratic_pullback_genus3_v1"
                    .into(),
            )
        }
        (None, None) => None,
        _ => return Err("gamma_start and gamma_end must be supplied together".into()),
    };
    Ok((bounds, gamma_bounds))
}

fn sweep(request: SweepRequest, registry_bytes: &[u8]) -> Result<Value, String> {
    validate_request(&request)?;
    let plan = SweepPlan {
        selector: request.selector.clone(),
        families: request.families.clone(),
        bounds: request.bounds.clone(),
        gamma_bounds: None,
        request: SweepRequestRecord::V1(request),
        evidence_profile: EvidenceProfile::ConstructionOnly,
        result_schema: RESULT_SCHEMA,
    };
    sweep_plan(plan, registry_bytes)
}

fn sweep_v2(request: SweepRequestV2, registry_bytes: &[u8]) -> Result<Value, String> {
    let (bounds, gamma_bounds) = validate_request_v2(&request)?;
    let plan = SweepPlan {
        selector: request.selector.clone(),
        families: request.families.clone(),
        bounds,
        gamma_bounds,
        request: SweepRequestRecord::V2(request),
        evidence_profile: EvidenceProfile::ConstructionOnly,
        result_schema: RESULT_SCHEMA,
    };
    sweep_plan(plan, registry_bytes)
}

fn sweep_v3(request: SweepRequestV3, registry_bytes: &[u8]) -> Result<Value, String> {
    let (bounds, gamma_bounds) = validate_request_v3(&request)?;
    let plan = SweepPlan {
        selector: request.selector.clone(),
        families: request.families.clone(),
        bounds,
        gamma_bounds,
        request: SweepRequestRecord::V3(request),
        evidence_profile: EvidenceProfile::ExactRegistryNamedSubgroups,
        result_schema: RESULT_SCHEMA_V2,
    };
    sweep_plan(plan, registry_bytes)
}

fn sweep_plan(request: SweepPlan, registry_bytes: &[u8]) -> Result<Value, String> {
    let registry = parse_registry(registry_bytes)?;
    let target = resolve_target(&registry, &request.selector)?;
    let model = checker::model(&target.model).map_err(model_error)?;
    if field_bits(&model.field) > request.bounds.max_field_bits as u64 {
        return Err("target field exceeds max_field_bits".into());
    }

    let default_certificate = if request.families.iter().any(|family| {
        matches!(
            family,
            SweepFamily::BinaryCubicPullbackV1 | SweepFamily::PrimeQuadraticPullbackV1
        )
    }) {
        let certificate = checker::construct(&model);
        checker::verify(&model, &certificate)
            .map_err(|reason| format!("default constructor failed replay: {reason}"))?;
        Some(certificate)
    } else {
        None
    };
    let mut attempts = Vec::new();
    let mut candidates = Vec::new();
    let mut attempted = 0u32;

    for family in request.families.iter().copied() {
        if family != SweepFamily::PrimeRationalQuadraticPullbackGenus3V1
            && family != SweepFamily::PrimePlaneQuarticPicardV1
            && !family_compatible(&model.field, family)
        {
            attempts.push(json!({
                "family": family,
                "parameters": {},
                "disposition": "unsupported_for_input_model",
                "reason": "family characteristic/model boundary does not match the target",
            }));
            continue;
        }
        match family {
            SweepFamily::BinaryCubicPullbackV1 => {
                let default_certificate = default_certificate
                    .as_ref()
                    .expect("legacy default constructor requested");
                attempted += 1;
                if attempted > request.bounds.max_attempts {
                    return Err(
                        "declared search exceeds max_attempts; request was not truncated".into(),
                    );
                }
                if default_certificate.genus > request.bounds.max_genus
                    || default_certificate.degree > request.bounds.max_degree
                {
                    attempts.push(json!({
                        "family": family,
                        "parameters": {},
                        "disposition": "outside_declared_shape_bounds",
                    }));
                    continue;
                }
                let item = candidate(
                    &target,
                    &model,
                    default_certificate,
                    family,
                    json!({}),
                    true,
                    request.evidence_profile,
                )?;
                attempts.push(json!({
                    "family": family,
                    "parameters": {},
                    "disposition": "verified_candidate",
                    "candidate_id": item["candidate_id"],
                }));
                candidates.push(item);
            }
            SweepFamily::PrimeQuadraticPullbackV1 => {
                let default_certificate = default_certificate
                    .as_ref()
                    .expect("legacy default constructor requested");
                let characteristic = match &model.field {
                    checker::Field::Prime(p) | checker::Field::Extension { p, .. } => p,
                    checker::Field::Binary(_) => {
                        unreachable!("binary targets are rejected by the family boundary")
                    }
                };
                let requested_shift_count = BigUint::from(
                    u64::from(request.bounds.prime_shift_end)
                        - u64::from(request.bounds.prime_shift_start)
                        + 1,
                );
                if &requested_shift_count > characteristic {
                    return Err(format!(
                        "prime shift interval contains duplicate prime-subfield residues modulo characteristic {characteristic}; request a range of at most {characteristic} consecutive shifts"
                    ));
                }
                for shift in request.bounds.prime_shift_start..=request.bounds.prime_shift_end {
                    attempted += 1;
                    if attempted > request.bounds.max_attempts {
                        return Err(
                            "declared search exceeds max_attempts; request was not truncated"
                                .into(),
                        );
                    }
                    let certificate = prime_certificate(&model, shift);
                    if certificate.genus > request.bounds.max_genus
                        || certificate.degree > request.bounds.max_degree
                    {
                        attempts.push(json!({
                            "family": family,
                            "parameters": {"prime_subfield_shift": shift},
                            "disposition": "outside_declared_shape_bounds",
                        }));
                        continue;
                    }
                    match checker::verify(&model, &certificate) {
                        Ok(()) => {
                            let catalog_default = serde_json::to_value(&certificate).ok()
                                == serde_json::to_value(default_certificate).ok();
                            let item = candidate(
                                &target,
                                &model,
                                &certificate,
                                family,
                                json!({"prime_subfield_shift": shift}),
                                catalog_default,
                                request.evidence_profile,
                            )?;
                            attempts.push(json!({
                                "family": family,
                                "parameters": {"prime_subfield_shift": shift},
                                "disposition": "verified_candidate",
                                "candidate_id": item["candidate_id"],
                            }));
                            candidates.push(item);
                        }
                        Err(reason) => attempts.push(json!({
                            "family": family,
                            "parameters": {"prime_subfield_shift": shift},
                            "disposition": "rejected_invalid_candidate",
                            "reason": reason,
                        })),
                    }
                }
            }
            SweepFamily::PrimePlaneQuarticPicardV1 => {
                attempted += 1;
                if attempted > request.bounds.max_attempts {
                    return Err(
                        "declared search exceeds max_attempts; request was not truncated".into(),
                    );
                }
                if model.normalization.is_some() {
                    attempts.push(json!({
                        "family": family,
                        "parameters": {},
                        "disposition": "unsupported_for_input_model",
                        "reason": "plane-quartic Picard transfer requires the exact direct short-Weierstrass target; normalized target adapters are not implemented",
                    }));
                    continue;
                }
                let checker::Field::Prime(p) = &model.field else {
                    attempts.push(json!({
                        "family": family,
                        "parameters": {},
                        "disposition": "unsupported_for_input_model",
                        "reason": "plane-quartic Picard transfer requires a direct short-Weierstrass target over a prime field",
                    }));
                    continue;
                };
                let Some((p, a, b)) = p
                    .to_u64()
                    .zip(model.a.to_u64())
                    .zip(model.b.to_u64())
                    .map(|((p, a), b)| (p, a, b))
                else {
                    attempts.push(json!({
                        "family": family,
                        "parameters": {},
                        "disposition": "unsupported_for_input_model",
                        "reason": "plane-quartic Picard transfer requires p,a,b to fit the bounded u32 backend",
                    }));
                    continue;
                };
                if request.bounds.max_genus < 3 || request.bounds.max_degree < 2 {
                    attempts.push(json!({
                        "family": family,
                        "parameters": {},
                        "disposition": "outside_declared_shape_bounds",
                    }));
                    continue;
                }
                match PlaneQuarticTransfer::new(p, a, b) {
                    Ok(transfer) => {
                        let item = plane_quartic_candidate(&target, &transfer)?;
                        attempts.push(json!({
                            "family": family,
                            "parameters": {},
                            "disposition": "verified_candidate",
                            "candidate_id": item["candidate_id"],
                        }));
                        candidates.push(item);
                    }
                    Err(QuarticTransferError::UnsupportedField { .. }) => attempts.push(json!({
                        "family": family,
                        "parameters": {},
                        "disposition": "unsupported_for_input_model",
                        "reason": "plane-quartic Picard backend supports only proved primes 3 < p < 2^31",
                    })),
                    Err(error) => attempts.push(json!({
                        "family": family,
                        "parameters": {},
                        "disposition": "rejected_invalid_candidate",
                        "reason": error.to_string(),
                    })),
                }
            }
            SweepFamily::PrimeRationalQuadraticPullbackGenus3V1 => {
                let (gamma_start, gamma_end) = request
                    .gamma_bounds
                    .expect("validated request/v2 genus-three parameter bounds");
                let requested_gamma_count = u64::from(gamma_end) - u64::from(gamma_start) + 1;
                if u64::from(attempted) + requested_gamma_count
                    > u64::from(request.bounds.max_attempts)
                {
                    return Err(
                        "declared search exceeds max_attempts; request was not truncated".into(),
                    );
                }
                let characteristic = match &model.field {
                    checker::Field::Prime(p) => Some(p),
                    checker::Field::Binary(_) | checker::Field::Extension { .. } => None,
                };
                // A normalized prime-field model is outside this family's
                // implemented target-coordinate scope. Retain and classify
                // every declared gamma as unsupported before imposing the
                // canonical-representative rule that applies to direct
                // short-Weierstrass targets.
                if model.normalization.is_none() {
                    if let Some(characteristic) = characteristic {
                        if &BigUint::from(gamma_end) >= characteristic {
                            return Err(format!(
                                "gamma_end must be smaller than prime characteristic {characteristic}; canonical field representatives are required"
                            ));
                        }
                    }
                }
                for gamma in gamma_start..=gamma_end {
                    attempted += 1;
                    if attempted > request.bounds.max_attempts {
                        return Err(
                            "declared search exceeds max_attempts; request was not truncated"
                                .into(),
                        );
                    }
                    let parameters = json!({"gamma": gamma});
                    let Some(characteristic) = characteristic else {
                        attempts.push(json!({
                            "family": family,
                            "parameters": parameters,
                            "disposition": "unsupported_for_input_model",
                            "reason": "genus-three rational provider requires a direct short-Weierstrass target over a prime field",
                        }));
                        continue;
                    };
                    if model.normalization.is_some() {
                        attempts.push(json!({
                            "family": family,
                            "parameters": parameters,
                            "disposition": "unsupported_for_input_model",
                            "reason": "genus-three rational provider requires a direct short-Weierstrass target; normalized target adapters are not implemented",
                        }));
                        continue;
                    }
                    if request.bounds.max_genus < 3 || request.bounds.max_degree < 2 {
                        attempts.push(json!({
                            "family": family,
                            "parameters": parameters,
                            "disposition": "outside_declared_shape_bounds",
                        }));
                        continue;
                    }
                    match PrimeGenus3QuadraticCoverP::try_new(
                        characteristic.clone(),
                        model.a.clone(),
                        model.b.clone(),
                        BigUint::from(gamma),
                    ) {
                        Ok(cover) => {
                            cover.validate().map_err(|error| {
                                format!("replay genus-three typed constructor: {error}")
                            })?;
                            let item = rational_genus3_candidate(&target, &model, &cover, gamma)?;
                            attempts.push(json!({
                                "family": family,
                                "parameters": parameters,
                                "disposition": "verified_candidate",
                                "candidate_id": item["candidate_id"],
                            }));
                            candidates.push(item);
                        }
                        Err(reason) => {
                            let disposition = match &reason {
                                PrimeGenus3QuadraticCoverError::UnsupportedCharacteristic
                                | PrimeGenus3QuadraticCoverError::UnsupportedPrimalityProofRange {
                                    ..
                                } => "unsupported_for_input_model",
                                _ => "rejected_invalid_candidate",
                            };
                            attempts.push(json!({
                                "family": family,
                                "parameters": parameters,
                                "disposition": disposition,
                                "reason": reason.to_string(),
                            }));
                        }
                    }
                }
            }
        }
    }

    let verified = candidates.len();
    let rejected = attempts
        .iter()
        .filter(|attempt| attempt["disposition"] == "rejected_invalid_candidate")
        .count();
    let unsupported = attempts
        .iter()
        .filter(|attempt| attempt["disposition"] == "unsupported_for_input_model")
        .filter_map(|attempt| attempt["family"].as_str())
        .collect::<BTreeSet<_>>()
        .len();
    let mut companion_primary_candidates = 0usize;
    let mut companion_exact_constructions = 0usize;
    let mut companion_structured_unsupported = 0usize;
    let mut companion_runtime_replayed = 0usize;
    let mut companion_runtime_dispositions = BTreeMap::<String, usize>::new();
    for candidate in &candidates {
        if candidate["family"] != "prime_quadratic_pullback_v1" {
            continue;
        }
        companion_primary_candidates += 1;
        let companion = &candidate["companion_quotient"];
        if companion["statuses"]["explicit_construction"] == "verified" {
            companion_exact_constructions += 1;
        } else {
            companion_structured_unsupported += 1;
        }
        let runtime_status = companion["statuses"]["runtime_replay"]
            .as_str()
            .ok_or_else(|| "companion quotient is missing a runtime disposition".to_string())?;
        if runtime_status.starts_with("legacy_quintic_backend_constructor") {
            companion_runtime_replayed += 1;
        }
        *companion_runtime_dispositions
            .entry(runtime_status.to_string())
            .or_default() += 1;
    }
    let has_rational_genus3 = request
        .families
        .contains(&SweepFamily::PrimeRationalQuadraticPullbackGenus3V1);
    let has_plane_quartic = request
        .families
        .contains(&SweepFamily::PrimePlaneQuarticPicardV1);
    let implemented_family_boundary = match (has_rational_genus3, has_plane_quartic) {
        (true, true) => "same-field binary cubic, polynomial odd-characteristic quadratic, direct-prime rational genus-three hyperelliptic, and direct-prime non-hyperelliptic plane-quartic Picard constructors; the plane-quartic lane binds genuine canonical Picard arithmetic but arbitrary-class pushforward and the independent divisor-map oracle remain open; each admitted direct-prime quadratic source also has one nested deterministic companion quotient outcome without an additional attempt; extension arithmetic is exact recorded-basis GF(p^2) only",
        (true, false) => "same-field binary cubic, polynomial odd-characteristic quadratic, and direct-prime rational genus-three quadratic pullback constructors; each admitted direct-prime quadratic source also has one nested deterministic companion quotient outcome without an additional attempt, with bounded legacy runtime replay and structured unsupported outcomes elsewhere; extension arithmetic is exact recorded-basis GF(p^2) only, while the rational genus-three provider exposes checked geometry only and the legacy bounded point pullback is separate and not bound to typed sweep candidates",
        (false, true) => "same-field binary cubic and odd-characteristic quadratic pullback constructors plus the direct-prime non-hyperelliptic plane-quartic Picard constructor; the plane-quartic lane binds genuine canonical Picard arithmetic but arbitrary-class pushforward and the independent divisor-map oracle remain open; each admitted direct-prime quadratic source also has one nested deterministic companion quotient outcome without an additional attempt; extension arithmetic is exact recorded-basis GF(p^2) only",
        (false, false) => "same-field binary cubic and odd-characteristic quadratic pullback constructors; each admitted direct-prime quadratic source also has one nested deterministic companion quotient outcome without an additional attempt, with bounded legacy runtime replay and structured unsupported outcomes elsewhere; extension arithmetic is exact recorded-basis GF(p^2) only",
    };
    let mut replay_candidates_with_named_subgroups = 0usize;
    let mut replay_verified_named_subgroups = 0usize;
    let mut replay_unsupported_named_subgroups = 0usize;
    let mut replay_failed_named_subgroups = 0usize;
    for candidate in &candidates {
        let Some(rows) = candidate["subgroup_obligations"].as_array() else {
            continue;
        };
        let replay_rows = rows
            .iter()
            .filter(|row| row["replay_state"].is_string())
            .collect::<Vec<_>>();
        if !replay_rows.is_empty() {
            replay_candidates_with_named_subgroups += 1;
        }
        let mut counted_ec1 = BTreeSet::new();
        let mut counted_uid = BTreeSet::new();
        for row in replay_rows {
            let new_ec1 = row["ec1"]
                .as_str()
                .map(|value| counted_ec1.insert(value))
                .unwrap_or(true);
            let new_uid = row["curve_uid"]
                .as_str()
                .map(|value| counted_uid.insert(value))
                .unwrap_or(true);
            if !new_ec1 || !new_uid {
                continue;
            }
            match row["replay_state"].as_str() {
                Some("verified") => replay_verified_named_subgroups += 1,
                Some("unsupported") => replay_unsupported_named_subgroups += 1,
                Some("failed") => replay_failed_named_subgroups += 1,
                _ => {}
            }
        }
    }
    let result_schema = request.result_schema;
    let mut result = json!({
        "schema_version": result_schema,
        "record_state": "bounded_search_result",
        "request": request.request,
        "registry_sha256": checker::digest(registry_bytes),
        "resolved_target": {
            "registry_status": target.registry_status,
            "model": target.model,
            "model_json": target.model_json,
            "model_sha256": target.model_sha256,
            "icv1_slug": target.slug,
            "icv1": target.icv1,
            "representations": target.representations,
            "standard_names": target.standard_names,
        },
        "search_space": {
            "exhaustiveness": "exhaustive_only_within_declared_families_and_finite_bounds",
            "failure_semantics": "zero candidates means no verified candidate was found in this search space; it is not a proof of nonexistence",
            "implemented_family_boundary": implemented_family_boundary,
        },
        "attempts": attempts,
        "candidates": candidates,
        "summary": {
            "parameter_points_attempted": attempted,
            "verified_candidates": verified,
            "verified_candidates_semantics": "counts_primary_source_candidates_only; nested_companion_quotient_maps_do_not_increment_this_counter",
            "rejected_invalid_candidates": rejected,
            "incompatible_families": unsupported,
            "companion_quotients": {
                "primary_candidates_with_outcome": companion_primary_candidates,
                "exact_constructions": companion_exact_constructions,
                "structured_unsupported": companion_structured_unsupported,
                "nested_map_count": companion_exact_constructions,
                "runtime_replayed": companion_runtime_replayed,
                "runtime_dispositions": companion_runtime_dispositions,
            },
        },
        "claim_boundary": "construction and equation verification do not establish family-wide subgroup preservation; only explicitly bound and replayed exact registry subgroups are certified, and no Jacobian solver or DLP advantage is established",
    });
    if result_schema == RESULT_SCHEMA_V2 {
        result["summary"]["verified_candidates_semantics"] = json!(
            "counts_primary_source_constructions_only; transfer certificate replay is counted separately; nested_companion_quotient_maps_do_not_increment_this_counter"
        );
        result["summary"]["transfer_certificate_replay"] = json!({
            "profile": "exact_registry_named_subgroups",
            "named_subgroup_counting": "unique_ec1_and_curve_uid_bindings; duplicate rows fail and are counted once",
            "constructed_candidates": verified,
            "candidates_with_named_subgroups": replay_candidates_with_named_subgroups,
            "verified_named_subgroups": replay_verified_named_subgroups,
            "unsupported_named_subgroups": replay_unsupported_named_subgroups,
            "failed_named_subgroups": replay_failed_named_subgroups,
        });
    }
    Ok(result)
}

fn verify(saved: Value, registry_bytes: &[u8]) -> Result<Value, String> {
    if saved["schema_version"] != RESULT_SCHEMA && saved["schema_version"] != RESULT_SCHEMA_V2 {
        return Err("input is not a supported curve-transfer-sweep result".into());
    }
    let request_schema = saved["request"]["schema"]
        .as_str()
        .ok_or_else(|| "saved result request is missing string field `schema`".to_string())?;
    if (request_schema == REQUEST_SCHEMA_V3 && saved["schema_version"] != RESULT_SCHEMA_V2)
        || (request_schema != REQUEST_SCHEMA_V3 && saved["schema_version"] != RESULT_SCHEMA)
    {
        return Err("saved request/result schema pairing is invalid".into());
    }
    let replay = sweep_request_value(saved["request"].clone(), registry_bytes)
        .map_err(|error| format!("embedded request: {error}"))?;
    if replay != saved {
        return Err("saved result differs from deterministic replay".into());
    }
    let compact = serde_json::to_vec(&saved).map_err(|e| e.to_string())?;
    Ok(json!({
        "schema_version": VERIFY_SCHEMA,
        "status": "verified",
        "result_sha256": checker::digest(&compact),
        "result_sha256_preimage": "compact sorted-key UTF-8 JSON of the complete result value; no trailing newline",
        "candidate_count": saved["summary"]["verified_candidates"],
        "claim_boundary": saved["claim_boundary"],
    }))
}

fn sweep_request_value(request: Value, registry_bytes: &[u8]) -> Result<Value, String> {
    match request.get("schema").and_then(Value::as_str) {
        Some(REQUEST_SCHEMA) => serde_json::from_value::<SweepRequest>(request)
            .map_err(|error| format!("request/v1 JSON: {error}"))
            .and_then(|request| sweep(request, registry_bytes)),
        Some(REQUEST_SCHEMA_V2) => serde_json::from_value::<SweepRequestV2>(request)
            .map_err(|error| format!("request/v2 JSON: {error}"))
            .and_then(|request| sweep_v2(request, registry_bytes)),
        Some(REQUEST_SCHEMA_V3) => serde_json::from_value::<SweepRequestV3>(request)
            .map_err(|error| format!("request/v3 JSON: {error}"))
            .and_then(|request| sweep_v3(request, registry_bytes)),
        Some(schema) => Err(format!("unsupported request schema `{schema}`")),
        None => Err("request JSON is missing string field `schema`".into()),
    }
}

fn sweep_request_bytes(request: &[u8], registry_bytes: &[u8]) -> Result<Value, String> {
    let schema = serde_json::from_slice::<RequestSchemaProbe>(request)
        .map_err(|error| format!("request JSON: {error}"))?
        .schema;
    match schema.as_str() {
        REQUEST_SCHEMA => serde_json::from_slice::<SweepRequest>(request)
            .map_err(|error| format!("request/v1 JSON: {error}"))
            .and_then(|request| sweep(request, registry_bytes)),
        REQUEST_SCHEMA_V2 => serde_json::from_slice::<SweepRequestV2>(request)
            .map_err(|error| format!("request/v2 JSON: {error}"))
            .and_then(|request| sweep_v2(request, registry_bytes)),
        REQUEST_SCHEMA_V3 => serde_json::from_slice::<SweepRequestV3>(request)
            .map_err(|error| format!("request/v3 JSON: {error}"))
            .and_then(|request| sweep_v3(request, registry_bytes)),
        schema => Err(format!("unsupported request schema `{schema}`")),
    }
}

fn result_schema_for_request_bytes(request: &[u8]) -> &'static str {
    match serde_json::from_slice::<RequestSchemaProbe>(request)
        .ok()
        .map(|probe| probe.schema)
        .as_deref()
    {
        Some(REQUEST_SCHEMA_V3) => RESULT_SCHEMA_V2,
        _ => RESULT_SCHEMA,
    }
}

fn json_value<T: Serialize>(value: T) -> Result<Value, String> {
    serde_json::to_value(value).map_err(|error| format!("serialize typed artifact: {error}"))
}

fn typed_read_bytes(path: &Path) -> Result<Vec<u8>, String> {
    read_bytes(path).map_err(|reason| {
        if reason.starts_with("read ") {
            format!("{TYPED_IO_ERROR_PREFIX}{reason}")
        } else {
            reason
        }
    })
}

fn parse_shard_spec(spec: &str) -> Result<(u32, u32), String> {
    let (index, count) = spec
        .split_once('/')
        .ok_or_else(|| "shard must be zero-based INDEX/COUNT, for example 0/2".to_owned())?;
    if index.is_empty() || count.is_empty() || count.contains('/') {
        return Err("shard must be zero-based INDEX/COUNT, for example 0/2".to_owned());
    }
    let index = index
        .parse::<u32>()
        .map_err(|_| "shard INDEX must be a canonical u32".to_owned())?;
    let count = count
        .parse::<u32>()
        .map_err(|_| "shard COUNT must be a canonical u32".to_owned())?;
    if spec != format!("{index}/{count}") {
        return Err("shard must use canonical decimal INDEX/COUNT".to_owned());
    }
    if count == 0 || index >= count {
        return Err("shard must satisfy COUNT > 0 and INDEX < COUNT".to_owned());
    }
    Ok((index, count))
}

fn load_runtime_plan(
    plan_path: &Path,
    registry_path: &Path,
) -> Result<(SearchPlan, Vec<u8>), String> {
    let plan_bytes = typed_read_bytes(plan_path)?;
    let plan = typed_frontier_cli::decode_plan(&plan_bytes).map_err(|error| error.to_string())?;
    let registry = typed_read_bytes(registry_path)?;
    frontier_provider::validate_runtime_plan(&plan, &registry)
        .map_err(|error| error.to_string())?;
    Ok((plan, registry))
}

fn load_typed_shards(paths: &[PathBuf], plan: &SearchPlan) -> Result<Vec<ShardResult>, String> {
    paths
        .iter()
        .map(|path| {
            typed_read_bytes(path).and_then(|bytes| {
                typed_frontier_cli::decode_shard(&bytes, plan)
                    .map_err(|error| format!("shard {}: {error}", path.display()))
            })
        })
        .collect()
}

fn verify_typed_shard_attempts(
    paths: &[PathBuf],
    plan: &SearchPlan,
    registry: &[u8],
    shards: &[ShardResult],
) -> Result<(), String> {
    for (path, shard) in paths.iter().zip(shards) {
        frontier_provider::verify_shard_attempts(plan, registry, shard)
            .map_err(|error| format!("shard {}: {error}", path.display()))?;
    }
    Ok(())
}

fn write_attempt_log(path: &Path, bytes: &[u8]) -> Result<(), String> {
    if path.as_os_str() == "-" {
        return Err("--attempt-log must be a file because the shard may use stdout".to_owned());
    }
    fs::write(path, bytes)
        .map_err(|error| format!("{TYPED_IO_ERROR_PREFIX}write {}: {error}", path.display()))
}

fn typed_error(command: &str, target_schema: &str, reason: impl Into<String>) -> Value {
    json!({
        "schema_version": COMMAND_ERROR_SCHEMA,
        "status": "invalid",
        "command": command,
        "target_schema": target_schema,
        "reason": reason.into(),
    })
}

fn resolved_artifact_path(path: &Path) -> Option<PathBuf> {
    if path.as_os_str() == "-" {
        return None;
    }
    fs::canonicalize(path).ok().or_else(|| {
        let file_name = path.file_name()?;
        let parent = path
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty());
        let parent = fs::canonicalize(parent.unwrap_or_else(|| Path::new("."))).ok()?;
        Some(parent.join(file_name))
    })
}

fn artifact_paths_alias(left: &Path, right: &Path) -> bool {
    left == right
        || resolved_artifact_path(left)
            .zip(resolved_artifact_path(right))
            .is_some_and(|(left, right)| left == right)
}

fn validate_run_artifact_paths(
    plan: &Path,
    registry: &Path,
    resume: Option<&Path>,
    attempt_log: &Path,
    output: Option<&Path>,
) -> Result<(), String> {
    if attempt_log.as_os_str() == "-" {
        return Err("--attempt-log must be a file because the shard may use stdout".to_owned());
    }
    let inputs = [("plan", plan), ("registry", registry)]
        .into_iter()
        .chain(resume.map(|path| ("resume-shard", path)));
    for (label, input) in inputs {
        if artifact_paths_alias(attempt_log, input) {
            return Err(format!("--attempt-log must not alias --{label}"));
        }
        if output.is_some_and(|output| artifact_paths_alias(output, input)) {
            return Err(format!("--output must not alias --{label}"));
        }
    }
    if output.is_some_and(|output| artifact_paths_alias(output, attempt_log)) {
        return Err("--output must not alias --attempt-log".to_owned());
    }
    Ok(())
}

fn typed_failure(command: &str, target_schema: &str, reason: String) -> (Value, i32) {
    let (reason, code) = match reason.strip_prefix(TYPED_IO_ERROR_PREFIX) {
        Some(reason) => (reason.to_owned(), 1),
        None => (reason, 3),
    };
    (typed_error(command, target_schema, reason), code)
}

fn execute(command: Command) -> (Value, i32, Option<PathBuf>) {
    match command {
        Command::Capabilities { output } => (capabilities(), 0, output),
        Command::Sweep {
            request,
            registry,
            output,
        } => {
            let mut result_schema = RESULT_SCHEMA;
            let result = read_bytes(&request).and_then(|request| {
                result_schema = result_schema_for_request_bytes(&request);
                read_bytes(&registry).and_then(|registry| sweep_request_bytes(&request, &registry))
            });
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => (
                    json!({"schema_version": result_schema, "record_state": "invalid_request", "reason": reason}),
                    3,
                    output,
                ),
            }
        }
        Command::Verify {
            input,
            registry,
            output,
        } => {
            let result = read_bytes(&input)
                .and_then(|bytes| {
                    serde_json::from_slice::<Value>(&bytes).map_err(|e| format!("result JSON: {e}"))
                })
                .and_then(|saved| read_bytes(&registry).and_then(|bytes| verify(saved, &bytes)));
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => (
                    json!({"schema_version": VERIFY_SCHEMA, "status": "invalid", "reason": reason}),
                    3,
                    output,
                ),
            }
        }
        Command::Compose { request, output } => {
            let result = typed_read_bytes(&request)
                .and_then(|bytes| {
                    typed_closure_cli::compose_request_bytes(&bytes)
                        .map_err(|error| error.to_string())
                })
                .and_then(json_value);
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => {
                    let (value, code) =
                        typed_failure("compose", typed_closure_cli::COMPOSITION_SCHEMA, reason);
                    (value, code, output)
                }
            }
        }
        Command::VerifyComposition { input, output } => {
            let result = typed_read_bytes(&input)
                .and_then(|bytes| {
                    typed_closure_cli::verify_composition_bytes(&bytes)
                        .map_err(|error| error.to_string())
                })
                .and_then(json_value);
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => {
                    let (value, code) = typed_failure(
                        "verify-composition",
                        typed_closure_cli::COMPOSITION_VERIFICATION_SCHEMA,
                        reason,
                    );
                    (value, code, output)
                }
            }
        }
        Command::Plan {
            request,
            registry,
            output,
        } => {
            let result = typed_read_bytes(&request)
                .and_then(|request| {
                    typed_read_bytes(&registry).and_then(|registry| {
                        frontier_provider::plan_from_request_bytes(&request, &registry)
                            .map_err(|error| error.to_string())
                    })
                })
                .and_then(json_value);
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => {
                    let (value, code) = typed_failure(
                        "plan",
                        crypto_lib::cryptanalysis::transfer_frontier::SEARCH_PLAN_SCHEMA,
                        reason,
                    );
                    (value, code, output)
                }
            }
        }
        Command::Run {
            plan,
            shard,
            resume_shard,
            attempt_log,
            registry,
            output,
        } => {
            let result = validate_run_artifact_paths(
                &plan,
                &registry,
                resume_shard.as_deref(),
                &attempt_log,
                output.as_deref(),
            )
            .and_then(|()| load_runtime_plan(&plan, &registry))
            .and_then(|(plan, registry)| {
                let (index, count) = parse_shard_spec(&shard)?;
                let resume = resume_shard
                    .as_ref()
                    .map(|path| {
                        typed_read_bytes(path).and_then(|bytes| {
                            typed_frontier_cli::decode_shard(&bytes, &plan)
                                .map_err(|error| error.to_string())
                        })
                    })
                    .transpose()?;
                let shard =
                    frontier_provider::run_shard(&plan, &registry, index, count, resume.as_ref())
                        .map_err(|error| error.to_string())?;
                let attempts = typed_frontier_cli::encode_attempts_jsonl(&shard.attempts, &plan)
                    .map_err(|error| error.to_string())?;
                write_attempt_log(&attempt_log, &attempts)?;
                json_value(shard)
            });
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => {
                    let (value, code) = typed_failure(
                        "run",
                        crypto_lib::cryptanalysis::transfer_frontier::SHARD_RESULT_SCHEMA,
                        reason,
                    );
                    (value, code, output)
                }
            }
        }
        Command::Merge {
            plan,
            shard,
            registry,
            output,
        } => {
            let result = load_runtime_plan(&plan, &registry).and_then(|(plan, registry)| {
                let shards = load_typed_shards(&shard, &plan)?;
                // Reject gaps, overlaps, and summary defects before invoking
                // any potentially expensive legacy request batch.
                let result = typed_frontier_cli::merge_result(&plan, &shards)
                    .map_err(|error| error.to_string())?;
                verify_typed_shard_attempts(&shard, &plan, &registry, &shards)?;
                json_value(result)
            });
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => {
                    let (value, code) = typed_failure(
                        "merge",
                        crypto_lib::cryptanalysis::transfer_frontier::SWEEP_RESULT_SCHEMA,
                        reason,
                    );
                    (value, code, output)
                }
            }
        }
        Command::Frontier {
            plan,
            shard,
            registry,
            output,
        } => {
            let result = load_runtime_plan(&plan, &registry).and_then(|(plan, registry)| {
                let shards = load_typed_shards(&shard, &plan)?;
                // Reject overlap and invalid coverage before provider replay.
                let frontier = typed_frontier_cli::partial_frontier(&plan, &shards)
                    .map_err(|error| error.to_string())?;
                verify_typed_shard_attempts(&shard, &plan, &registry, &shards)?;
                json_value(frontier)
            });
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => {
                    let (value, code) = typed_failure(
                        "frontier",
                        crypto_lib::cryptanalysis::transfer_frontier::FRONTIER_SCHEMA,
                        reason,
                    );
                    (value, code, output)
                }
            }
        }
        Command::VerifyPlan {
            input,
            registry,
            output,
        } => {
            let result = load_runtime_plan(&input, &registry).map(|(plan, registry)| {
                json!({
                    "schema_version": PLAN_VERIFY_SCHEMA,
                    "status": "verified",
                    "plan_uid": plan.plan_uid.clone(),
                    "parameter_count": plan.cardinality(),
                    "provider_id": plan.provider.provider_id.clone(),
                    "provider_source_sha256": plan.provider.semantic_source_sha256.clone(),
                    "registry_sha256": checker::digest(&registry),
                    "claim_boundary": crypto_lib::cryptanalysis::transfer_frontier::CLAIM_BOUNDARY,
                })
            });
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => {
                    let (value, code) = typed_failure("verify-plan", PLAN_VERIFY_SCHEMA, reason);
                    (value, code, output)
                }
            }
        }
        Command::VerifyResult {
            input,
            plan,
            shard,
            registry,
            output,
        } => {
            let result = load_runtime_plan(&plan, &registry).and_then(|(plan, registry)| {
                let shards = load_typed_shards(&shard, &plan)?;
                let saved = typed_read_bytes(&input)?;
                // Decode and compare the saved result, assignments, and
                // summaries before invoking provider replay.
                let result = typed_frontier_cli::verify_result(&saved, &plan, &shards)
                    .map_err(|error| error.to_string())?;
                verify_typed_shard_attempts(&shard, &plan, &registry, &shards)?;
                Ok(json!({
                    "schema_version": RESULT_V3_VERIFY_SCHEMA,
                    "status": "verified",
                    "result_uid": result.result_uid.clone(),
                    "plan_uid": result.plan_uid.clone(),
                    "parameter_count": result.parameter_count,
                    "claim_boundary": result.claim_boundary.clone(),
                }))
            });
            match result {
                Ok(value) => (value, 0, output),
                Err(reason) => {
                    let (value, code) =
                        typed_failure("verify-result", RESULT_V3_VERIFY_SCHEMA, reason);
                    (value, code, output)
                }
            }
        }
    }
}

fn main() {
    let args = Args::parse();
    let (value, mut code, output) = execute(args.command);
    if let Err(reason) = write_json(&value, output) {
        eprintln!("curve-transfer-sweep: {reason}");
        code = 1;
    }
    if code != 0 {
        std::process::exit(code);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn maybe_refresh_v3_fixture(
        result_path: &Path,
        verification_path: &Path,
        result: &Value,
        registry: &[u8],
    ) {
        if std::env::var_os("CURVE_TRANSFER_REFRESH_V3_FIXTURES").is_none() {
            return;
        }
        let verification = verify(result.clone(), registry).expect("verify refreshed fixture");
        let result_bytes =
            serde_json::to_string_pretty(result).expect("encode refreshed result") + "\n";
        let verification_bytes = serde_json::to_string_pretty(&verification)
            .expect("encode refreshed verification")
            + "\n";
        fs::write(result_path, result_bytes).expect("write refreshed result fixture");
        fs::write(verification_path, verification_bytes)
            .expect("write refreshed verification fixture");
    }

    #[test]
    fn shard_spec_is_canonical_and_zero_based() {
        assert_eq!(parse_shard_spec("0/2").unwrap(), (0, 2));
        assert_eq!(parse_shard_spec("1/2").unwrap(), (1, 2));
        for invalid in ["", "0", "0/0", "2/2", "00/2", "0/02", "0/2/3", "-1/2"] {
            assert!(parse_shard_spec(invalid).is_err(), "accepted {invalid}");
        }
    }

    #[test]
    fn run_outputs_cannot_alias_each_other_or_their_inputs() {
        let plan = Path::new("plan.json");
        let registry = Path::new("registry.json");
        let resume = Path::new("resume.json");
        let log = Path::new("attempts.jsonl");
        let output = Path::new("shard.json");
        validate_run_artifact_paths(plan, registry, Some(resume), log, Some(output)).unwrap();
        assert!(validate_run_artifact_paths(plan, registry, None, log, Some(log)).is_err());
        assert!(validate_run_artifact_paths(plan, registry, None, plan, Some(output)).is_err());
        assert!(
            validate_run_artifact_paths(plan, registry, Some(resume), log, Some(resume)).is_err()
        );
    }

    #[test]
    fn typed_command_errors_use_their_own_schema() {
        let error = typed_error("plan", "curve-transfer-search-plan/v1", "bad input");
        assert_eq!(error["schema_version"], COMMAND_ERROR_SCHEMA);
        assert_eq!(error["status"], "invalid");
        assert_eq!(error["command"], "plan");
        assert_eq!(error["target_schema"], "curve-transfer-search-plan/v1");
        assert_eq!(error["reason"], "bad input");

        let (io_error, io_code) = typed_failure(
            "run",
            "curve-transfer-shard-result/v1",
            format!("{TYPED_IO_ERROR_PREFIX}write attempts.jsonl: disk full"),
        );
        assert_eq!(io_code, 1);
        assert_eq!(io_error["reason"], "write attempts.jsonl: disk full");
        let (_, invalid_code) = typed_failure(
            "run",
            "curve-transfer-shard-result/v1",
            "invalid shard".to_owned(),
        );
        assert_eq!(invalid_code, 3);
    }

    fn empty_registry() -> Vec<u8> {
        br#"{"schema_version":1,"curves":[]}"#.to_vec()
    }

    fn binary_model() -> Value {
        let modulus = BigUint::from(0xbu32);
        let hash = checker::digest(format!("f2m-modulus:0x{modulus:x}").as_bytes());
        json!({
            "v":"1", "form":"y^2+xy=x^3+a*x^2+b", "modulus":"0xb",
            "field":format!("f2m-3-{}", &hash[..8]), "a":"1", "b":"1"
        })
    }

    fn binary_catalog_model() -> Value {
        let modulus = BigUint::from(0x83u32);
        let hash = checker::digest(format!("f2m-modulus:0x{modulus:x}").as_bytes());
        json!({
            "v":"1", "form":"y^2+xy=x^3+a*x^2+b", "modulus":"0x83",
            "field":format!("f2m-7-{}", &hash[..8]), "a":"0x0", "b":"0x1"
        })
    }

    fn binary_catalog_registry() -> Value {
        json!({
            "schema_version": 1,
            "curves": [{
                "slug": "icv1-f2m7-t13-616700dd",
                "icv1": "ICV1:f2m-7-e1a6f45a:13:116:0x1:-7:unk:r:616700ddc6fe",
                "trace": 13,
                "order": "116",
                "j": "0x1",
                "end": "-7",
                "model_json": serde_json::to_string(&binary_catalog_model()).unwrap(),
                "representations": [{
                    "ec1": "EC1N7Ce0hb6d297a2ca08",
                    "curve_uid": "urn:ec-record:1:sha256:b6d297a2ca085e9d7b8a6858df7421083e12e740c89b1647660b413e00ed02ff",
                    "field_sha256": "f6cb409ece982e1b95b14f1c804985bdf458f06f2219287957905a469f706092",
                    "field": {
                        "characteristic": 2,
                        "degree": 7,
                        "representation": "polynomial",
                        "modulus_exponents": [7, 1, 0],
                        "element_encoding": "hex polynomial coefficient bitset, least significant bit is constant"
                    },
                    "curve": {
                        "model": "binary Weierstrass",
                        "coefficients": [1, 0, 0, 0, 1],
                        "subgroup_order": "29",
                        "cofactor": 4,
                        "generator": ["0x26", "0x5"],
                        "target_group": "prime-order subgroup"
                    }
                }],
                "standard_names": []
            }]
        })
    }

    fn refresh_binary_representation_identity(registry: &mut Value) {
        let representation = &mut registry["curves"][0]["representations"][0];
        let field = representation["field"].clone();
        let curve = representation["curve"].clone();
        let field_hash = checker::digest(field.to_string().as_bytes());
        let record_hash = checker::digest(
            json!({"field": field, "curve": curve})
                .to_string()
                .as_bytes(),
        );
        representation["field_sha256"] = json!(field_hash);
        representation["curve_uid"] = json!(format!("urn:ec-record:1:sha256:{record_hash}"));
        representation["ec1"] = json!(format!("EC1N7Ce0h{}", &record_hash[..12]));
    }

    fn binary_v3_request(selector: TargetSelector) -> SweepRequestV3 {
        SweepRequestV3 {
            schema: REQUEST_SCHEMA_V3.into(),
            selector,
            families: vec![SweepFamily::BinaryCubicPullbackV1],
            bounds: SweepBoundsV2 {
                prime_shift_start: 0,
                prime_shift_end: 0,
                gamma_start: None,
                gamma_end: None,
                max_attempts: 1,
                max_field_bits: 8,
                max_genus: 3,
                max_degree: 3,
            },
            evidence: SweepEvidence {
                certificate_replay: CertificateReplayMode::ExactRegistryNamedSubgroups,
            },
        }
    }

    fn prime_catalog_model() -> Value {
        json!({
            "v": "1",
            "form": "y^2=x^3+a*x+b",
            "p": "5",
            "field": "fp-5",
            "a": "0",
            "b": "1",
        })
    }

    fn prime_catalog_registry() -> Value {
        json!({
            "schema_version": 1,
            "curves": [{
                "slug": "icv1-fp3-t0-0388b21e",
                "icv1": "ICV1:fp-5:0:6:0:unk:unk:r:0388b21e05d1",
                "family": "prime",
                "params": {"p": "5", "a": "0", "b": "1"},
                "model_json": serde_json::to_string(&prime_catalog_model()).unwrap(),
                "trace": 0,
                "order": "6",
                "j": "0",
                "end": "unk",
                "aliases": [],
                "standard_names": [],
                "representations": [{
                    "ec1": "EC1P3Cfphe20cb33f3186",
                    "curve_uid": "urn:ec-record:1:sha256:e20cb33f3186b70438ea6cbb73835323433b59250ccc521360aa8328a31c296c",
                    "field_sha256": "033503938f462b3d1988aa045e8be30b686de52757148500655b4b4a2252e726",
                    "field": {
                        "characteristic": 5,
                        "degree": 1,
                        "representation": "prime",
                        "element_encoding": "hex integer modulo the characteristic"
                    },
                    "curve": {
                        "model": "short Weierstrass",
                        "coefficients": [0, 0, 0, 0, 1],
                        "subgroup_order": "3",
                        "cofactor": 2,
                        "generator": ["0x0", "0x1"],
                        "target_group": "prime-order subgroup"
                    }
                }],
                "sources": [],
            }]
        })
    }

    fn refresh_prime_representation_identity(registry: &mut Value) {
        let representation = &mut registry["curves"][0]["representations"][0];
        let field = representation["field"].clone();
        let curve = representation["curve"].clone();
        let characteristic = exact_json_integer(&field["characteristic"]).unwrap();
        let field_hash = checker::digest(field.to_string().as_bytes());
        let record_hash = checker::digest(
            json!({"field": field, "curve": curve})
                .to_string()
                .as_bytes(),
        );
        representation["field_sha256"] = json!(field_hash);
        representation["curve_uid"] = json!(format!("urn:ec-record:1:sha256:{record_hash}"));
        representation["ec1"] = json!(format!(
            "EC1P{}Cfph{}",
            characteristic.bits(),
            &record_hash[..12]
        ));
    }

    fn prime_v3_request(selector: TargetSelector) -> SweepRequestV3 {
        SweepRequestV3 {
            schema: REQUEST_SCHEMA_V3.into(),
            selector,
            families: vec![SweepFamily::PrimeQuadraticPullbackV1],
            bounds: SweepBoundsV2 {
                prime_shift_start: 0,
                prime_shift_end: 0,
                gamma_start: None,
                gamma_end: None,
                max_attempts: 1,
                max_field_bits: 3,
                max_genus: 2,
                max_degree: 2,
            },
            evidence: SweepEvidence {
                certificate_replay: CertificateReplayMode::ExactRegistryNamedSubgroups,
            },
        }
    }

    fn prime_model() -> Value {
        json!({"v":"1","form":"y^2=x^3+a*x+b","p":"5","field":"fp-5","a":"1","b":"1"})
    }

    fn quadratic_model(p: u64, modulus: [u64; 2], a: [u64; 2], b: [u64; 2]) -> Value {
        let listed = format!("{},{}", modulus[0], modulus[1]);
        let hash = checker::digest(format!("fpk-modulus:{p}:{listed}").as_bytes());
        json!({
            "v":"1", "form":"y^2=x^3+a*x+b", "p":p.to_string(), "k":"2",
            "field":format!("fpk-{p}-2-{}", &hash[..8]),
            "modulus":[modulus[0].to_string(), modulus[1].to_string()],
            "a":[a[0].to_string(), a[1].to_string()],
            "b":[b[0].to_string(), b[1].to_string()],
        })
    }

    fn cubic_model() -> Value {
        let hash = checker::digest(b"fpk-modulus:5:1,1,0");
        json!({
            "v":"1", "form":"y^2=x^3+a*x+b", "p":"5", "k":"3",
            "field":format!("fpk-5-3-{}", &hash[..8]),
            "modulus":["1","1","0"],
            "a":["1","0","0"], "b":["1","0","0"],
        })
    }

    fn request(model: Value, family: SweepFamily, start: u32, end: u32) -> SweepRequest {
        SweepRequest {
            schema: REQUEST_SCHEMA.into(),
            selector: TargetSelector::Model { value: model },
            families: vec![family],
            bounds: SweepBounds {
                prime_shift_start: start,
                prime_shift_end: end,
                max_attempts: 32,
                max_field_bits: 64,
                max_genus: 3,
                max_degree: 3,
            },
        }
    }

    fn genus3_request(model: Value, start: u32, end: u32) -> SweepRequestV2 {
        SweepRequestV2 {
            schema: REQUEST_SCHEMA_V2.into(),
            selector: TargetSelector::Model { value: model },
            families: vec![SweepFamily::PrimeRationalQuadraticPullbackGenus3V1],
            bounds: SweepBoundsV2 {
                prime_shift_start: 0,
                prime_shift_end: 0,
                gamma_start: Some(start),
                gamma_end: Some(end),
                max_attempts: 32,
                max_field_bits: 64,
                max_genus: 3,
                max_degree: 2,
            },
        }
    }

    #[test]
    fn capability_inventory_separates_constructors_filters_and_diagnostics() {
        let inventory = capabilities();
        assert_eq!(inventory["schema_version"], CAPABILITIES_SCHEMA);
        assert_eq!(
            inventory["integrated_request_families"]
                .as_array()
                .unwrap()
                .len(),
            4
        );
        let typed = &inventory["typed_workflow"];
        assert_eq!(typed["providers"].as_array().unwrap().len(), 2);
        assert!(typed["schemas"]
            .as_array()
            .unwrap()
            .contains(&json!(frontier_provider::SEARCH_REQUEST_SCHEMA_V2)));
        assert!(typed["schemas"]
            .as_array()
            .unwrap()
            .contains(&json!(frontier_provider::ATOMIC_PARAMETER_SCHEMA)));
        let families = inventory["families"].as_array().unwrap();
        assert_eq!(families.len(), 8);
        let legacy_genus3 = families
            .iter()
            .find(|family| family["id"] == "nist_genus3_hyperelliptic_cover_v1")
            .unwrap();
        assert_eq!(legacy_genus3["routing"], "separate_bounded_constructor");
        let quartic = families
            .iter()
            .find(|family| family["id"] == "bielliptic_plane_quartic_diagnostic_v1")
            .unwrap();
        assert_eq!(quartic["induced_maps"], "elliptic_norm_projection_only");
        assert_eq!(
            quartic["jacobian_arithmetic"],
            "not_implemented_as_a_full_quartic_jacobian_group"
        );
        let picard = families
            .iter()
            .find(|family| family["id"] == "prime_plane_quartic_picard_v1")
            .unwrap();
        assert_eq!(picard["routing"], "integrated_constructive_sweep");
        assert_eq!(
            picard["jacobian_arithmetic"],
            "genuine_canonical_plane_quartic_picard_arithmetic"
        );
        assert!(picard["limits"]
            .as_str()
            .unwrap()
            .contains("divisor-support decoder"));
        let factor_search = families
            .iter()
            .find(|family| family["id"] == "gf2_small_genus_factor_search_v1")
            .unwrap();
        assert_eq!(factor_search["routing"], "candidate_filter_not_transfer");
        assert_eq!(factor_search["induced_maps"], "not_constructed");
        let prime = families
            .iter()
            .find(|family| family["id"] == "prime_quadratic_pullback_v1")
            .unwrap();
        assert_eq!(
            prime["jacobian_arithmetic"],
            "implemented_on_checked_balanced_genus_2_split_sextic_sources_over_admitted_prime_and_quadratic_fields"
        );
        assert_eq!(
            prime["field_scope"],
            "same_field_geometry_over_odd_prime_and_declared_odd_extensions; transfer_runtime_over_odd_prime_and_exact_polynomial_basis_quadratic_extensions"
        );
        assert_eq!(
            prime["target_coordinate_models"],
            "prime_fields: direct_short_weierstrass_plus_checked_montgomery_and_projective_edwards_adapters; exact_quadratic_extensions: direct_short_weierstrass_only"
        );
        assert_eq!(
            prime["induced_maps"],
            "direct_short_weierstrass_pullback_and_arbitrary_class_pushforward_over_admitted_prime_and_quadratic_fields; checked_degree_one_montgomery_and_projective_edwards_target_adapters_over_prime_fields_only; admitted_prime_field_companion_quotient_has_exact_map_metadata_plus_bounded_legacy_backend_replay"
        );
        assert!(prime["companion_quotient"]
            .as_str()
            .unwrap()
            .contains("(z,w)=(g0/u^2,g0*v/u^3)"));
        assert!(prime["companion_quotient"]
            .as_str()
            .unwrap()
            .contains("admitted-primality-proof"));
        assert!(prime["companion_quotient"]
            .as_str()
            .unwrap()
            .contains("declared odd-extension"));
        let implementation_paths = prime["implementation_paths"].as_array().unwrap();
        for path in [
            "src/prime_hyperelliptic/catalog_replay.rs",
            "src/cryptanalysis/chained_transfer/atlas.rs",
            "src/cryptanalysis/chained_transfer/bielliptic.rs",
            "src/cryptanalysis/chained_transfer/ec.rs",
            "src/cryptanalysis/chained_transfer/field.rs",
            "src/cryptanalysis/genus2_fp.rs",
        ] {
            assert!(implementation_paths
                .iter()
                .any(|candidate| candidate == path));
        }
        assert_eq!(
            prime["limits"],
            "the geometry checker retains declared odd extensions, while Jacobian arithmetic and induced-transfer runtime support only prime fields and exact recorded quadratic extensions; request/v3 replay is currently bound only to direct short-Weierstrass prime-field representations and exact named generated subgroups, not normalized targets or extensions; every odd candidate retains a companion quotient outcome, exact companion geometry requires an admitted prime field, extension fields retain a structured unsupported block, bounded companion runtime replay requires p<=4096 inside the legacy p<2^31 and rational-Weierstrass-point boundary, and both natural cross composites are zero rather than subgroup transports; higher extension degrees and characteristics outside the accepted deterministic proof range remain structured unsupported for runtime transfer; family-wide subgroup preservation, a solver, and an advantage claim are separate"
        );
        let genus3 = families
            .iter()
            .find(|family| family["id"] == "prime_rational_quadratic_pullback_genus3_v1")
            .unwrap();
        assert_eq!(genus3["routing"], "integrated_constructive_sweep_v2");
        assert_eq!(
            genus3["induced_maps"],
            "legacy_bounded_nonexceptional_point_class_pullback_not_bound_to_typed_sweep_candidates"
        );
        assert_eq!(genus3["subgroup_evidence"], "unsupported_not_verified");
        assert_eq!(genus3["parameter_box"]["hard_max_attempts"], 100_000);
        assert_eq!(
            genus3["parameter_box"]["canonical_requirement"],
            "gamma_end_less_than_prime_characteristic"
        );
        assert_eq!(
            genus3["admission_gate"]["primality_proof"],
            "proved_u64_or_proved_psi13"
        );
    }

    #[test]
    fn plane_quartic_picard_candidate_binds_exact_internal_records_and_replays() {
        let model = json!({
            "v":"1", "form":"y^2=x^3+a*x+b", "p":"5",
            "field":"fp-5", "a":"0", "b":"1"
        });
        let registry = empty_registry();
        let result = sweep(
            request(model, SweepFamily::PrimePlaneQuarticPicardV1, 0, 0),
            &registry,
        )
        .unwrap();
        assert_eq!(result["summary"]["parameter_points_attempted"], 1);
        assert_eq!(result["summary"]["verified_candidates"], 1);
        let candidate = &result["candidates"][0];
        assert_eq!(candidate["family"], "prime_plane_quartic_picard_v1");
        assert_eq!(
            candidate["source"]["record"]["coefficients_mons_of_degree_4"],
            json!([
                "0x0", "0x0", "0x4", "0x0", "0x0", "0x0", "0x0", "0x0", "0x0", "0x0", "0x1", "0x0",
                "0x0", "0x0", "0x4"
            ])
        );
        assert_eq!(
            candidate["picard"]["record"]["backend"],
            "plane_quartic_pic"
        );
        assert_eq!(
            candidate["map"]["record"]["infinity_behavior"]["raw_tuple_is_everywhere_defined"],
            false
        );
        assert_eq!(
            candidate["map"]["record"]["infinity_behavior"]["ramification_index"],
            2
        );
        assert_eq!(
            candidate["statuses"]["jacobian_arithmetic"],
            "genuine_canonical_plane_quartic_picard_backend_constructed"
        );
        assert_eq!(
            candidate["statuses"]["arbitrary_class_pushforward"],
            "unsupported_divisor_support_decoder_not_implemented"
        );
        assert_eq!(
            candidate["statuses"]["independent_divisor_map_oracle"],
            "open_obligation_independent_plane_quartic_divisor_map_oracle"
        );
        assert!(candidate["implementation"]["adapter_source_sha256"]
            .as_str()
            .is_some_and(|digest| digest.len() == 64));
        assert!(candidate["implementation"]["picard_source_sha256"]
            .as_str()
            .is_some_and(|digest| digest.len() == 64));
        assert_eq!(verify(result, &registry).unwrap()["status"], "verified");
    }

    #[test]
    fn plane_quartic_picard_replays_only_supported_exact_registry_subgroups() {
        let model = json!({
            "v":"1", "form":"y^2=x^3+a*x+b", "p":"5",
            "field":"fp-5", "a":"0", "b":"1"
        });
        let raw = serde_json::to_string(&model).unwrap();
        let registry = serde_json::to_vec(&json!({
            "schema_version": 1,
            "curves": [{
                "slug": "icv1-fp3-t0-test",
                "icv1": "ICV1:test-plane-quartic",
                "model_json": raw,
                "representations": [
                    {
                        "ec1":"EC1-order3", "curve_uid":"urn:test:order3",
                        "field":{"characteristic":5,"degree":1,"representation":"prime"},
                        "curve":{"model":"short Weierstrass","coefficients":[0,0,0,0,1],"subgroup_order":"3","generator":["0x0","0x1"]}
                    },
                    {
                        "ec1":"EC1-order2", "curve_uid":"urn:test:order2",
                        "field":{"characteristic":5,"degree":1,"representation":"prime"},
                        "curve":{"model":"short Weierstrass","coefficients":[0,0,0,0,1],"subgroup_order":"2","generator":["0x4","0x0"]}
                    },
                    {
                        "ec1":"EC1-mismatched-model", "curve_uid":"urn:test:mismatch",
                        "field":{"characteristic":5,"degree":1,"representation":"prime"},
                        "curve":{"model":"short Weierstrass","coefficients":[0,0,0,0,2],"subgroup_order":"3","generator":["0x0","0x1"]}
                    }
                ],
                "standard_names": []
            }]
        }))
        .unwrap();
        let result = sweep(
            SweepRequest {
                schema: REQUEST_SCHEMA.into(),
                selector: TargetSelector::Icv1 {
                    value: "icv1-fp3-t0-test".into(),
                },
                families: vec![SweepFamily::PrimePlaneQuarticPicardV1],
                bounds: SweepBounds {
                    prime_shift_start: 0,
                    prime_shift_end: 0,
                    max_attempts: 1,
                    max_field_bits: 3,
                    max_genus: 3,
                    max_degree: 2,
                },
            },
            &registry,
        )
        .unwrap();
        let obligations = result["candidates"][0]["subgroup_obligations"]
            .as_array()
            .unwrap();
        assert_eq!(obligations[0]["status"], "tested_injective_exact_odd_order");
        assert_eq!(
            obligations[0]["certificate"]["push_pull_provenance_replay_equals_degree_two"],
            true
        );
        assert_eq!(
            obligations[1]["status"],
            "unsupported_even_order_degree_not_coprime"
        );
        assert_eq!(
            obligations[2]["status"],
            "unsupported_representation_not_exact_direct_target_model"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["subgroup_transfer"],
            "tested_for_at_least_one_exact_registry_odd_order_generator"
        );
    }

    #[test]
    fn plane_quartic_picard_replays_composite_exact_odd_registry_order() {
        let model = json!({
            "v":"1", "form":"y^2=x^3+a*x+b", "p":"5",
            "field":"fp-5", "a":"1", "b":"1"
        });
        let raw = serde_json::to_string(&model).unwrap();
        let registry = serde_json::to_vec(&json!({
            "schema_version": 1,
            "curves": [{
                "slug": "icv1-fp5-order9-test",
                "icv1": "ICV1:test-plane-quartic-order9",
                "model_json": raw,
                "representations": [{
                    "ec1":"EC1-order9", "curve_uid":"urn:test:order9",
                    "field":{"characteristic":5,"degree":1,"representation":"prime"},
                    "curve":{"model":"short Weierstrass","coefficients":[0,0,0,1,1],"subgroup_order":"9","generator":["0x0","0x1"]}
                }],
                "standard_names": []
            }]
        }))
        .unwrap();
        let result = sweep(
            SweepRequest {
                schema: REQUEST_SCHEMA.into(),
                selector: TargetSelector::Icv1 {
                    value: "icv1-fp5-order9-test".into(),
                },
                families: vec![SweepFamily::PrimePlaneQuarticPicardV1],
                bounds: SweepBounds {
                    prime_shift_start: 0,
                    prime_shift_end: 0,
                    max_attempts: 1,
                    max_field_bits: 3,
                    max_genus: 3,
                    max_degree: 2,
                },
            },
            &registry,
        )
        .unwrap();
        let certificate = &result["candidates"][0]["subgroup_obligations"][0]["certificate"];
        assert_eq!(certificate["distinct_prime_factors"], json!([3]));
        assert_eq!(certificate["pullback_has_exact_order"], true);
        assert_eq!(
            certificate["push_pull_evidence_scope"],
            "retained_provenance_replay_not_independent_divisor_map_oracle"
        );
    }

    #[test]
    fn plane_quartic_picard_retains_structured_unsupported_and_shape_outcomes() {
        for model in [
            binary_model(),
            quadratic_model(5, [2, 0], [1, 0], [1, 0]),
            json!({
                "v":"1", "form":"B*y^2=x^3+A*x^2+x", "p":"11",
                "field":"fp-11", "A":"3", "B":"1"
            }),
        ] {
            let result = sweep(
                request(model, SweepFamily::PrimePlaneQuarticPicardV1, 0, 0),
                &empty_registry(),
            )
            .unwrap();
            assert_eq!(result["summary"]["parameter_points_attempted"], 1);
            assert_eq!(result["summary"]["verified_candidates"], 0);
            assert_eq!(
                result["attempts"][0]["disposition"],
                "unsupported_for_input_model"
            );
        }

        let mut bounded = request(prime_model(), SweepFamily::PrimePlaneQuarticPicardV1, 0, 0);
        bounded.bounds.max_genus = 2;
        let result = sweep(bounded, &empty_registry()).unwrap();
        assert_eq!(
            result["attempts"][0]["disposition"],
            "outside_declared_shape_bounds"
        );
    }

    #[test]
    fn plane_quartic_picard_replay_rejects_source_map_and_status_mutations() {
        let model = json!({
            "v":"1", "form":"y^2=x^3+a*x+b", "p":"5",
            "field":"fp-5", "a":"0", "b":"1"
        });
        let registry = empty_registry();
        let result = sweep(
            request(model, SweepFamily::PrimePlaneQuarticPicardV1, 0, 0),
            &registry,
        )
        .unwrap();

        let mut source = result.clone();
        source["candidates"][0]["source"]["record"]["coefficients_mons_of_degree_4"][2] =
            json!("0x0");
        assert!(verify(source, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));

        let mut map = result.clone();
        map["candidates"][0]["map"]["record"]["infinity_behavior"]["ramification_index"] = json!(1);
        assert!(verify(map, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));

        let mut status = result;
        status["candidates"][0]["statuses"]["arbitrary_class_pushforward"] = json!("verified");
        assert!(verify(status, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));
    }

    #[test]
    fn exact_basis_quadratic_sweep_replays_the_runtime_constructor() {
        let registry = empty_registry();
        let result = sweep(
            request(
                quadratic_model(5, [1, 1], [1, 0], [1, 0]),
                SweepFamily::PrimeQuadraticPullbackV1,
                0,
                0,
            ),
            &registry,
        )
        .unwrap();
        assert_eq!(result["summary"]["verified_candidates"], 1);
        let candidate = &result["candidates"][0];
        assert_eq!(
            candidate["statuses"]["transfer_runtime_constructor"],
            "runtime_k2_transfer_constructor_replayed"
        );
        assert_eq!(
            candidate["statuses"]["jacobian_arithmetic"],
            "exact_basis_k2_balanced_backend_available_not_replayed_by_sweep"
        );
        assert_eq!(
            candidate["statuses"]["arbitrary_class_pushforward"],
            "runtime_k2_constructor_replayed_operations_not_replayed_by_sweep"
        );
        assert_eq!(
            candidate["statuses"]["composition_identities"],
            "runtime_k2_constructor_replayed_operations_not_replayed_by_sweep"
        );
        assert_eq!(
            candidate["field_of_definition"]["extension_field"]["modulus"]["low_coefficients"],
            json!(["1", "1"])
        );
        assert_eq!(
            candidate["field_of_definition"]["extension_field"]["runtime_validation"],
            "proved_irreducible_recorded_quadratic_and_constructor_replayed"
        );
        let companion = &candidate["companion_quotient"];
        assert_eq!(
            companion["disposition"],
            "unsupported_non_prime_field_companion_backend"
        );
        assert_eq!(companion["declared_field_scope"]["extension_degree"], 2);
        assert_eq!(
            companion["declared_field_scope"]["modulus_low_coefficients"],
            json!(["1", "1"])
        );
        assert!(companion["target"].is_null());
        assert!(companion["map"].is_null());
        assert_eq!(
            companion["statuses"]["field_of_definition"],
            "unsupported_non_prime_field_companion_backend"
        );
        assert_eq!(
            result["summary"]["companion_quotients"]["exact_constructions"],
            0
        );
        assert_eq!(
            result["summary"]["companion_quotients"]["structured_unsupported"],
            1
        );
        assert_eq!(verify(result, &registry).unwrap()["status"], "verified");
    }

    #[test]
    fn live_nonzero_linear_quadratic_basis_is_replayed_without_conversion() {
        let result = sweep(
            request(
                quadratic_model(
                    2_147_483_647,
                    [996_971_330, 270_963_791],
                    [459_164_876, 1_077_033_002],
                    [87_384_810, 1_624_838_696],
                ),
                SweepFamily::PrimeQuadraticPullbackV1,
                0,
                0,
            ),
            &empty_registry(),
        )
        .unwrap();
        let candidate = &result["candidates"][0];
        assert_eq!(
            candidate["statuses"]["transfer_runtime_constructor"],
            "runtime_k2_transfer_constructor_replayed"
        );
        assert_eq!(
            candidate["field_of_definition"]["extension_field"]["basis_policy"],
            "exact_recorded_polynomial_basis_no_change_of_basis"
        );
        assert_eq!(
            candidate["field_of_definition"]["extension_field"]["modulus"]["low_coefficients"],
            json!(["996971330", "270963791"])
        );
    }

    #[test]
    fn higher_odd_extension_degree_remains_structured_unsupported() {
        let result = sweep(
            request(cubic_model(), SweepFamily::PrimeQuadraticPullbackV1, 0, 0),
            &empty_registry(),
        )
        .unwrap();
        assert_eq!(result["summary"]["verified_candidates"], 1);
        let candidate = &result["candidates"][0];
        assert_eq!(
            candidate["statuses"]["transfer_runtime_constructor"],
            "unsupported_odd_extension_degree_transfer_backend"
        );
        assert_eq!(
            candidate["statuses"]["jacobian_arithmetic"],
            "unsupported_odd_extension_degree_backend"
        );
        assert_eq!(
            candidate["statuses"]["composition_identities"],
            "unsupported_odd_extension_degree_transfer_backend"
        );
        assert_eq!(
            candidate["field_of_definition"]["extension_field"]["runtime_validation"],
            "unsupported_extension_degree"
        );
        assert_eq!(
            candidate["field_of_definition"]["extension_field"]["basis"]["elements"],
            json!(["1", "t", "t^2"])
        );
    }

    #[test]
    fn binary_sweep_reports_geometry_separately_from_transfer_evidence() {
        let result = sweep(
            request(binary_model(), SweepFamily::BinaryCubicPullbackV1, 0, 0),
            &empty_registry(),
        )
        .unwrap();
        assert_eq!(result["summary"]["verified_candidates"], 1);
        assert_eq!(
            result["candidates"][0]["statuses"]["explicit_construction"],
            "verified"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["subgroup_transfer"],
            "not_verified_by_sweep"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["dlp_advantage"],
            "not_evaluated"
        );
    }

    #[test]
    fn prime_shift_interval_is_finite_and_replayable() {
        let registry = empty_registry();
        let result = sweep(
            request(prime_model(), SweepFamily::PrimeQuadraticPullbackV1, 0, 3),
            &registry,
        )
        .unwrap();
        assert_eq!(result["summary"]["parameter_points_attempted"], 4);
        assert_eq!(result["summary"]["verified_candidates"], 4);
        assert_eq!(
            result["summary"]["verified_candidates_semantics"],
            "counts_primary_source_candidates_only; nested_companion_quotient_maps_do_not_increment_this_counter"
        );
        assert_eq!(
            result["summary"]["companion_quotients"]["primary_candidates_with_outcome"],
            4
        );
        assert_eq!(
            result["summary"]["companion_quotients"]["exact_constructions"],
            4
        );
        assert_eq!(
            result["summary"]["companion_quotients"]["structured_unsupported"],
            0
        );
        assert_eq!(
            result["summary"]["companion_quotients"]["nested_map_count"],
            4
        );
        assert!(result["search_space"]["implemented_family_boundary"]
            .as_str()
            .unwrap()
            .contains(
                "nested deterministic companion quotient outcome without an additional attempt"
            ));
        assert_eq!(result["attempts"].as_array().unwrap().len(), 4);
        assert_eq!(result["candidates"].as_array().unwrap().len(), 4);
        let candidate_ids = result["candidates"]
            .as_array()
            .unwrap()
            .iter()
            .map(|candidate| candidate["candidate_id"].as_str().unwrap())
            .collect::<BTreeSet<_>>();
        assert_eq!(candidate_ids.len(), 4);
        for (attempt, candidate) in result["attempts"]
            .as_array()
            .unwrap()
            .iter()
            .zip(result["candidates"].as_array().unwrap())
        {
            assert_eq!(attempt["candidate_id"], candidate["candidate_id"]);
            assert_eq!(candidate["family"], "prime_quadratic_pullback_v1");
            assert_eq!(
                candidate["companion_quotient"]["relation_to_primary_candidate"],
                "same_genus_2_source_second_degree_2_quotient"
            );
            assert_eq!(
                candidate["companion_quotient"]["map"]["record"]["source_cover_uid"],
                candidate["source"]["cover_uid"]
            );
            assert_eq!(
                candidate["companion_quotient"]["catalog_record_status"],
                "not_promoted_to_ec1_icv1_or_cv1"
            );
            assert_eq!(
                candidate["companion_quotient"]["cross_map_boundary"]["value"],
                "zero"
            );
            assert_eq!(
                candidate["companion_quotient"]["cross_map_boundary"]["composites"]
                    .as_array()
                    .unwrap()
                    .len(),
                2
            );
            assert_eq!(
                candidate["companion_quotient"]["statuses"]
                    ["subgroup_transfer_from_primary_target"],
                "natural_cross_map_zero_so_no_nontrivial_primary_subgroup_is_injected"
            );
            assert_eq!(
                candidate["companion_quotient"]["statuses"]["map_separability"],
                "theorem_derived_separable_in_admitted_odd_characteristic"
            );
            assert_eq!(
                candidate["companion_quotient"]["statuses"]["field_of_definition"],
                "verified_same_admitted_prime_field_from_exact_coefficients"
            );
            assert_eq!(
                candidate["companion_quotient"]["statuses"]["infinity_behavior"],
                "theorem_derived_from_exact_projective_formulas_not_runtime_replayed_by_sweep"
            );
        }
        let first = &result["candidates"][0];
        assert_eq!(first["candidate_id"], "CV1D2h522486999a30");
        assert_eq!(first["companion_quotient"]["target"]["record"]["a2"], "1");
        assert_eq!(first["companion_quotient"]["target"]["record"]["a4"], "0");
        assert_eq!(first["companion_quotient"]["target"]["record"]["a6"], "1");
        assert_eq!(
            first["companion_quotient"]["certificate"]["shifted_cubic_coefficients_ascending"],
            json!(["0x1", "0x1", "0x0", "0x1"])
        );
        assert_eq!(
            first["companion_quotient"]["map"]["record"]["coordinate_map"]["z"],
            json!({
                "numerator_ascending_u": ["0x1"],
                "denominator_ascending_u": ["0x0", "0x0", "0x1"],
            })
        );
        assert_eq!(
            first["companion_quotient"]["map"]["record"]["coordinate_map"]["w"],
            json!({
                "v_multiplier_numerator_ascending_u": ["0x1"],
                "v_multiplier_denominator_ascending_u": ["0x0", "0x0", "0x0", "0x1"],
                "offset": [],
            })
        );
        assert_eq!(
            first["statuses"]["jacobian_arithmetic"],
            "strict_proof_split_sextic_backend_available_not_replayed_by_sweep"
        );
        assert_eq!(
            first["statuses"]["arbitrary_class_pushforward"],
            "runtime_constructor_replayed_operations_not_replayed_by_sweep"
        );
        assert_eq!(
            first["statuses"]["composition_identities"],
            "runtime_constructor_replayed_operations_not_replayed_by_sweep"
        );
        assert_eq!(
            first["statuses"]["transfer_runtime_constructor"],
            "runtime_transfer_constructor_replayed"
        );
        assert_eq!(verify(result, &registry).unwrap()["status"], "verified");
    }

    #[test]
    fn companion_runtime_replays_each_quotient_on_a_supported_fixture() {
        let model = json!({
            "v":"1", "form":"y^2=x^3+a*x+b", "p":"101",
            "field":"fp-101", "a":"99", "b":"1"
        });
        let result = sweep(
            request(model, SweepFamily::PrimeQuadraticPullbackV1, 0, 0),
            &empty_registry(),
        )
        .unwrap();
        let companion = &result["candidates"][0]["companion_quotient"];
        assert_eq!(
            companion["statuses"]["runtime_replay"],
            "legacy_quintic_backend_constructor_and_complete_rational_generic_fibers_replayed"
        );
        assert_eq!(
            companion["statuses"]["same_factor_push_pull"],
            "verified_degree_two_on_complete_rational_generic_fibers"
        );
        assert_eq!(
            companion["statuses"]["cross_factor_composition"],
            "verified_zero_on_complete_rational_generic_fibers"
        );
        assert_eq!(
            result["summary"]["companion_quotients"]["runtime_replayed"],
            1
        );
        assert_eq!(
            result["summary"]["companion_quotients"]["runtime_dispositions"]["legacy_quintic_backend_constructor_and_complete_rational_generic_fibers_replayed"],
            1
        );
        assert!(
            companion["certificate"]["runtime_generic_fibers_checked"]["primary_quotient_e1"]
                .as_u64()
                .unwrap()
                > 0
        );
        assert!(
            companion["certificate"]["runtime_generic_fibers_checked"]["companion_quotient_e2"]
                .as_u64()
                .unwrap()
                > 0
        );
    }

    #[test]
    fn companion_runtime_dispositions_are_structured_and_bounded() {
        let no_root = sweep(
            request(prime_model(), SweepFamily::PrimeQuadraticPullbackV1, 0, 0),
            &empty_registry(),
        )
        .unwrap();
        assert_eq!(
            no_root["candidates"][0]["companion_quotient"]["statuses"]["runtime_replay"],
            "quintic_conversion_requires_rational_weierstrass_point"
        );
        assert_eq!(
            no_root["candidates"][0]["companion_quotient"]["statuses"]["cross_factor_composition"],
            "theorem_derived_zero_runtime_not_replayed"
        );

        let above_limit_model = json!({
            "v":"1", "form":"y^2=x^3+a*x+b", "p":"5003",
            "field":"fp-5003", "a":"1", "b":"1"
        });
        let above_limit = sweep(
            request(
                above_limit_model,
                SweepFamily::PrimeQuadraticPullbackV1,
                0,
                0,
            ),
            &empty_registry(),
        )
        .unwrap();
        assert_eq!(
            above_limit["candidates"][0]["companion_quotient"]["statuses"]["runtime_replay"],
            "legacy_word_backend_not_invoked_above_bounded_sweep_limit"
        );
    }

    #[test]
    fn companion_record_mutations_fail_deterministic_replay() {
        let registry = empty_registry();
        let result = sweep(
            request(prime_model(), SweepFamily::PrimeQuadraticPullbackV1, 0, 0),
            &registry,
        )
        .unwrap();

        let mut coefficient = result.clone();
        coefficient["candidates"][0]["companion_quotient"]["target"]["record"]["a6"] = json!("2");
        assert!(verify(coefficient, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));

        let mut denominator = result.clone();
        denominator["candidates"][0]["companion_quotient"]["map"]["record"]["coordinate_map"]
            ["w"]["v_multiplier_denominator_ascending_u"][3] = json!("0x2");
        assert!(verify(denominator, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));

        let mut cross_map = result.clone();
        cross_map["candidates"][0]["companion_quotient"]["cross_map_boundary"]["value"] =
            json!("nonzero");
        assert!(verify(cross_map, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));

        let mut runtime = result;
        runtime["candidates"][0]["companion_quotient"]["statuses"]["runtime_replay"] =
            json!("verified");
        assert!(verify(runtime, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));
    }

    #[test]
    fn request_v1_embedding_remains_free_of_v2_gamma_fields() {
        let registry = empty_registry();
        let request = request(prime_model(), SweepFamily::PrimeQuadraticPullbackV1, 0, 0);
        let expected_request = serde_json::to_value(&request).unwrap();
        assert_eq!(
            serde_json::to_vec(&SweepRequestRecord::V1(request.clone())).unwrap(),
            serde_json::to_vec(&request).unwrap()
        );
        let result = sweep(request, &registry).unwrap();
        assert_eq!(result["request"], expected_request);
        assert!(result["request"]["bounds"].get("gamma_start").is_none());
        assert!(result["request"]["bounds"].get("gamma_end").is_none());
        assert_eq!(result["schema_version"], RESULT_SCHEMA);
        assert!(result["candidates"][0]
            .get("transfer_certificate_replay")
            .is_none());
        assert!(result["summary"]
            .get("transfer_certificate_replay")
            .is_none());
        assert_eq!(verify(result, &registry).unwrap()["status"], "verified");
    }

    #[test]
    fn request_v3_replays_exact_binary_registry_subgroup_and_is_mutation_bound() {
        let registry = serde_json::to_vec(&binary_catalog_registry()).unwrap();
        let result = sweep_v3(
            binary_v3_request(TargetSelector::Ec1 {
                value: "EC1N7Ce0hb6d297a2ca08".into(),
            }),
            &registry,
        )
        .unwrap();
        assert_eq!(result["schema_version"], RESULT_SCHEMA_V2);
        let candidate = &result["candidates"][0];
        let replay = &candidate["subgroup_obligations"][0];
        assert_eq!(replay["replay_state"], "verified");
        assert_eq!(replay["status"], "supported_on_named_generated_subgroup");
        assert_eq!(
            replay["exact_order_evidence"]["generated_subgroup_cardinality"],
            "proved"
        );
        assert_eq!(
            replay["certificate"]["degree_inverse_mod_annihilator"],
            "10"
        );
        let certificate = &replay["certificate"];
        assert_eq!(certificate["cross_certificate_witness_consistency"], true);
        assert_eq!(certificate["generator"], certificate["pull_push"]["input"]);
        assert_eq!(
            certificate["pullback"],
            certificate["jacobian_pushforward"]["input"]
        );
        assert_eq!(
            certificate["arbitrary_pushforward"],
            certificate["jacobian_pushforward"]["general_pushforward"]
        );
        assert_eq!(
            certificate["pullback"],
            certificate["image_endomorphism"]["input"]
        );
        assert_eq!(
            certificate["pullback"],
            certificate["torsion_projector"]["input"]
        );
        assert!(certificate["closed_point_pullback"]["components"]
            .as_array()
            .is_some_and(|components| !components.is_empty()
                && components
                    .iter()
                    .all(|component| component["support"].is_array()
                        && component["degree"].is_number()
                        && component["image"].is_object())));
        let source_manifest = &candidate["implementation"]["source_manifest"];
        assert_eq!(
            source_manifest["schema_version"],
            "curve-transfer-sweep-source-manifest/v1"
        );
        assert!(source_manifest["aggregate_sha256"]
            .as_str()
            .is_some_and(|digest| digest.len() == 64));
        let source_entries = source_manifest["entries"].as_array().unwrap();
        assert_eq!(source_entries.len(), 28);
        for required in [
            "Cargo.lock",
            "src/bin/curve_cover_check/checker.rs",
            "src/bin/curve_cover_check/models.rs",
            "src/cryptanalysis/curve_id.rs",
            "src/gcd/hgcd.rs",
            "src/hash/sha256.rs",
            "src/prime_hyperelliptic/fp2.rs",
            "src/prime_hyperelliptic/primality.rs",
            "src/utils/mod.rs",
        ] {
            assert!(source_entries.iter().any(|entry| entry["path"] == required));
        }
        assert!(source_entries.iter().all(|entry| {
            entry["bytes"].as_u64().is_some_and(|bytes| bytes > 0)
                && entry["sha256"]
                    .as_str()
                    .is_some_and(|digest| digest.len() == 64)
        }));
        assert_eq!(
            candidate["statuses"]["subgroup_transfer"],
            "verified_on_all_named_generated_subgroups"
        );
        assert_eq!(
            result["summary"]["transfer_certificate_replay"]["verified_named_subgroups"],
            1
        );
        assert_eq!(
            verify(result.clone(), &registry).unwrap()["status"],
            "verified"
        );

        let mut mutated = result;
        mutated["candidates"][0]["subgroup_obligations"][0]["certificate"]
            ["degree_inverse_recovers_generator"] = json!(false);
        assert!(verify(mutated, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));
    }

    #[test]
    fn request_v3_replays_exact_direct_prime_registry_subgroup_and_odd_projection() {
        let registry = serde_json::to_vec(&prime_catalog_registry()).unwrap();
        let result = sweep_v3(
            prime_v3_request(TargetSelector::Ec1 {
                value: "EC1P3Cfphe20cb33f3186".into(),
            }),
            &registry,
        )
        .unwrap();
        assert_eq!(result["schema_version"], RESULT_SCHEMA_V2);
        let candidate = &result["candidates"][0];
        assert_eq!(candidate["source"]["cover_id"], "HC1G2h417bded3de36");
        assert_eq!(candidate["map"]["map_id"], "CV1D2h0d8d71d2d9ee");
        let replay = &candidate["subgroup_obligations"][0];
        assert_eq!(replay["replay_state"], "verified");
        assert_eq!(replay["status"], "supported_on_named_generated_subgroup");
        assert_eq!(replay["degree_common_factor"], 1);
        assert_eq!(
            replay["exact_order_evidence"]["generated_subgroup_cardinality"],
            "proved"
        );
        let certificate = &replay["certificate"];
        assert_eq!(certificate["degree_inverse_mod_annihilator"], "2");
        assert_eq!(
            certificate["odd_catalog_projection"]["fiber_kind"],
            "ramified_repeated_support"
        );
        assert_eq!(
            certificate["pullback"],
            json!({"u": ["0x0", "0x0", "0x1"], "v": ["0x1"], "n_plus": 0})
        );
        assert_eq!(
            certificate["pull_push"]["pushforward"],
            json!({"kind": "affine", "x": "0x0", "y": "0x4"})
        );
        assert_eq!(certificate["push_pull"]["input"], certificate["pullback"]);
        assert_eq!(
            certificate["push_pull"]["pushforward"],
            certificate["pull_push"]["pushforward"]
        );
        assert_eq!(
            certificate["push_pull"]["pullback"],
            certificate["push_pull"]["input_plus_deck"]
        );
        assert_eq!(certificate["push_pull"]["identity_holds"], true);
        assert_eq!(certificate["cross_certificate_witness_consistency"], true);
        assert_eq!(
            certificate["recovered_generator"],
            json!({"kind": "affine", "x": "0x0", "y": "0x1"})
        );

        let corpus: Value = serde_json::from_slice(
            &fs::read(
                PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                    .join("docs/curves/odd-subgroup-transfer-certificates.json"),
            )
            .unwrap(),
        )
        .unwrap();
        let corpus_record = corpus["records"]
            .as_array()
            .unwrap()
            .iter()
            .find(|record| record["map_uid"] == candidate["map"]["map_uid"])
            .unwrap();
        let corpus_named = corpus_record["named_subgroups"]
            .as_array()
            .unwrap()
            .iter()
            .find(|row| row["ec1"] == replay["ec1"])
            .unwrap();
        let projection = &certificate["odd_catalog_projection"];
        assert_eq!(projection["fiber_kind"], corpus_named["fiber_kind"]);
        assert_eq!(
            projection["pullback_witness"],
            corpus_named["pullback_witness"]
        );
        assert_eq!(
            projection["typed_pushforward"],
            corpus_named["typed_pushforward"]
        );
        assert_eq!(
            projection["twice_generator"],
            corpus_named["twice_generator"]
        );
        assert_eq!(
            projection["recovered_generator"],
            corpus_named["recovered_generator"]
        );
        assert_eq!(
            certificate["degree_inverse_mod_annihilator"],
            corpus_named["degree_inverse_mod_annihilator"]
        );

        let source_entries = candidate["implementation"]["source_manifest"]["entries"]
            .as_array()
            .unwrap();
        let source_paths = source_entries
            .iter()
            .map(|entry| entry["path"].as_str().unwrap())
            .collect::<Vec<_>>();
        assert!(source_paths.windows(2).all(|pair| pair[0] < pair[1]));
        for required in [
            "Cargo.lock",
            "src/bin/curve_transfer_sweep.rs",
            "src/cryptanalysis/chained_transfer/bielliptic.rs",
            "src/cryptanalysis/curve_id.rs",
            "src/cryptanalysis/fx_hash.rs",
            "src/cryptanalysis/genus2_fp.rs",
            "src/cryptanalysis/residual_walk.rs",
            "src/gcd/poly.rs",
            "src/prime_hyperelliptic/balanced.rs",
            "src/prime_hyperelliptic/catalog_replay.rs",
            "src/prime_hyperelliptic/cover_transfer.rs",
            "src/prime_hyperelliptic/fp2.rs",
            "src/prime_hyperelliptic/primality.rs",
        ] {
            assert!(source_entries.iter().any(|entry| entry["path"] == required));
        }
        assert_eq!(
            result["summary"]["transfer_certificate_replay"]["verified_named_subgroups"],
            1
        );
        assert_eq!(verify(result, &registry).unwrap()["status"], "verified");
    }

    #[test]
    fn request_v3_direct_prime_registry_failures_remain_structured() {
        let run = |registry: Value| {
            sweep_v3(
                prime_v3_request(TargetSelector::Icv1 {
                    value: "icv1-fp3-t0-0388b21e".into(),
                }),
                &serde_json::to_vec(&registry).unwrap(),
            )
            .unwrap()
        };

        let mut off_curve = prime_catalog_registry();
        off_curve["curves"][0]["representations"][0]["curve"]["generator"] = json!(["0x0", "0x0"]);
        refresh_prime_representation_identity(&mut off_curve);
        assert_eq!(
            run(off_curve)["candidates"][0]["subgroup_obligations"][0]["status"],
            "failed_invalid_target_generator"
        );

        let mut composite_order = prime_catalog_registry();
        composite_order["curves"][0]["representations"][0]["curve"]["subgroup_order"] = json!("6");
        composite_order["curves"][0]["representations"][0]["curve"]["cofactor"] = json!(1);
        refresh_prime_representation_identity(&mut composite_order);
        let composite_order = run(composite_order);
        assert_eq!(
            composite_order["candidates"][0]["subgroup_obligations"][0]["replay_state"],
            "unsupported"
        );
        assert_eq!(
            composite_order["candidates"][0]["subgroup_obligations"][0]["status"],
            "unsupported_nonprime_named_subgroup_order"
        );

        let mut even_order = prime_catalog_registry();
        even_order["curves"][0]["representations"][0]["curve"]["subgroup_order"] = json!("2");
        even_order["curves"][0]["representations"][0]["curve"]["cofactor"] = json!(3);
        even_order["curves"][0]["representations"][0]["curve"]["generator"] = json!(["0x4", "0x0"]);
        refresh_prime_representation_identity(&mut even_order);
        let even_order = run(even_order);
        assert_eq!(
            even_order["candidates"][0]["subgroup_obligations"][0]["replay_state"],
            "unsupported"
        );
        assert_eq!(
            even_order["candidates"][0]["subgroup_obligations"][0]["status"],
            "unsupported_kernel_intersection"
        );

        let mut bad_uid = prime_catalog_registry();
        bad_uid["curves"][0]["representations"][0]["curve_uid"] = json!("urn:test:spoofed");
        assert_eq!(
            run(bad_uid)["candidates"][0]["subgroup_obligations"][0]["status"],
            "failed_invalid_named_subgroup_data"
        );

        let mut duplicate = prime_catalog_registry();
        let repeated = duplicate["curves"][0]["representations"][0].clone();
        duplicate["curves"][0]["representations"]
            .as_array_mut()
            .unwrap()
            .push(repeated);
        let duplicate = run(duplicate);
        assert_eq!(
            duplicate["summary"]["transfer_certificate_replay"]["failed_named_subgroups"],
            1
        );
        assert!(duplicate["candidates"][0]["subgroup_obligations"]
            .as_array()
            .unwrap()
            .iter()
            .all(|row| row["status"] == "failed_invalid_named_subgroup_data"));
    }

    #[test]
    fn committed_binary_v3_fixture_replays_complete_result_and_verification() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let fixture_root = root.join("research/curve_transfer_infrastructure_20261118");
        let request = fs::read(fixture_root.join("binary-sweep-v3-request.json")).unwrap();
        let registry = fs::read(root.join("docs/curves/registry.json")).unwrap();
        let actual = sweep_request_bytes(&request, &registry).unwrap();
        maybe_refresh_v3_fixture(
            &fixture_root.join("binary-sweep-v3-result.json"),
            &fixture_root.join("binary-sweep-v3-verification.json"),
            &actual,
            &registry,
        );
        let saved: Value = serde_json::from_slice(
            &fs::read(fixture_root.join("binary-sweep-v3-result.json")).unwrap(),
        )
        .unwrap();
        let expected_verification: Value = serde_json::from_slice(
            &fs::read(fixture_root.join("binary-sweep-v3-verification.json")).unwrap(),
        )
        .unwrap();

        assert_eq!(actual, saved);
        assert_eq!(verify(saved, &registry).unwrap(), expected_verification);
    }

    #[test]
    fn committed_direct_prime_v3_fixture_replays_complete_result_and_verification() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let fixture_root = root.join("research/curve_transfer_infrastructure_20261118");
        let request = fs::read(fixture_root.join("direct-prime-sweep-v3-request.json")).unwrap();
        let registry = fs::read(root.join("docs/curves/registry.json")).unwrap();
        let actual = sweep_request_bytes(&request, &registry).unwrap();
        maybe_refresh_v3_fixture(
            &fixture_root.join("direct-prime-sweep-v3-result.json"),
            &fixture_root.join("direct-prime-sweep-v3-verification.json"),
            &actual,
            &registry,
        );
        let saved: Value = serde_json::from_slice(
            &fs::read(fixture_root.join("direct-prime-sweep-v3-result.json")).unwrap(),
        )
        .unwrap();
        let expected_verification: Value = serde_json::from_slice(
            &fs::read(fixture_root.join("direct-prime-sweep-v3-verification.json")).unwrap(),
        )
        .unwrap();

        assert_eq!(actual, saved);
        assert_eq!(verify(saved, &registry).unwrap(), expected_verification);
    }

    #[test]
    fn request_v3_binary_registry_failures_remain_structured() {
        let run = |registry: Value| {
            sweep_v3(
                binary_v3_request(TargetSelector::Icv1 {
                    value: "icv1-f2m7-t13-616700dd".into(),
                }),
                &serde_json::to_vec(&registry).unwrap(),
            )
            .unwrap()
        };

        let mut wrong_order = binary_catalog_registry();
        wrong_order["curves"][0]["representations"][0]["curve"]["subgroup_order"] = json!("2");
        refresh_binary_representation_identity(&mut wrong_order);
        let wrong_order = run(wrong_order);
        assert_eq!(
            wrong_order["candidates"][0]["subgroup_obligations"][0]["status"],
            "failed_invalid_named_subgroup_data"
        );

        let mut noncoprime = binary_catalog_registry();
        noncoprime["curves"][0]["representations"][0]["curve"]["subgroup_order"] = json!("87");
        noncoprime["curves"][0]["representations"][0]["curve"]["target_group"] =
            json!("named generated subgroup");
        refresh_binary_representation_identity(&mut noncoprime);
        let noncoprime = run(noncoprime);
        assert_eq!(
            noncoprime["candidates"][0]["subgroup_obligations"][0]["replay_state"],
            "failed"
        );
        assert_eq!(
            noncoprime["candidates"][0]["subgroup_obligations"][0]["status"],
            "failed_invalid_named_subgroup_data"
        );

        let mut off_curve = binary_catalog_registry();
        off_curve["curves"][0]["representations"][0]["curve"]["generator"] = json!(["0x0", "0x0"]);
        refresh_binary_representation_identity(&mut off_curve);
        let off_curve = run(off_curve);
        assert_eq!(
            off_curve["candidates"][0]["subgroup_obligations"][0]["status"],
            "failed_invalid_target_generator"
        );

        let mut wrong_basis = binary_catalog_registry();
        wrong_basis["curves"][0]["representations"][0]["field"]["modulus_exponents"] =
            json!([7, 2, 0]);
        refresh_binary_representation_identity(&mut wrong_basis);
        let wrong_basis = run(wrong_basis);
        assert_eq!(
            wrong_basis["candidates"][0]["subgroup_obligations"][0]["status"],
            "unsupported_representation_not_exact_binary_target_model"
        );

        let mut composite_prime_label = binary_catalog_registry();
        composite_prime_label["curves"][0]["representations"][0]["curve"]["subgroup_order"] =
            json!("58");
        composite_prime_label["curves"][0]["representations"][0]["curve"]["cofactor"] = json!(2);
        refresh_binary_representation_identity(&mut composite_prime_label);
        let composite_prime_label = run(composite_prime_label);
        assert_eq!(
            composite_prime_label["candidates"][0]["subgroup_obligations"][0]["status"],
            "failed_invalid_named_subgroup_data"
        );
    }

    #[test]
    fn request_v3_binary_registry_identity_corruption_and_duplicates_fail_closed() {
        let run = |registry: Value| {
            sweep_v3(
                binary_v3_request(TargetSelector::Icv1 {
                    value: "icv1-f2m7-t13-616700dd".into(),
                }),
                &serde_json::to_vec(&registry).unwrap(),
            )
            .unwrap()
        };
        let failed = |result: &Value, index: usize| {
            assert_eq!(
                result["candidates"][0]["subgroup_obligations"][index]["replay_state"],
                "failed"
            );
            assert_eq!(
                result["candidates"][0]["subgroup_obligations"][index]["status"],
                "failed_invalid_named_subgroup_data"
            );
        };

        let mut bad_uid = binary_catalog_registry();
        bad_uid["curves"][0]["representations"][0]["curve_uid"] = json!("urn:test:spoofed");
        failed(&run(bad_uid), 0);

        let mut bad_field_hash = binary_catalog_registry();
        bad_field_hash["curves"][0]["representations"][0]["field_sha256"] = json!("00");
        failed(&run(bad_field_hash), 0);

        let mut bad_ec1 = binary_catalog_registry();
        bad_ec1["curves"][0]["representations"][0]["ec1"] = json!("EC1N7Ce0h000000000000");
        failed(&run(bad_ec1), 0);

        let mut bad_icv1 = binary_catalog_registry();
        bad_icv1["curves"][0]["icv1"] =
            json!("ICV1:f2m-7-e1a6f45a:13:116:0x1:unk:unk:r:616700ddc6fe");
        failed(&run(bad_icv1), 0);

        let mut duplicate = binary_catalog_registry();
        let repeated = duplicate["curves"][0]["representations"][0].clone();
        duplicate["curves"][0]["representations"]
            .as_array_mut()
            .unwrap()
            .push(repeated);
        let duplicate = run(duplicate);
        failed(&duplicate, 0);
        failed(&duplicate, 1);
        assert_eq!(
            duplicate["summary"]["transfer_certificate_replay"]["failed_named_subgroups"],
            1
        );
    }

    #[test]
    fn request_v3_unregistered_binary_model_replays_only_the_constructor() {
        let result = sweep_v3(
            binary_v3_request(TargetSelector::Model {
                value: binary_catalog_model(),
            }),
            &empty_registry(),
        )
        .unwrap();
        let candidate = &result["candidates"][0];
        assert_eq!(
            candidate["statuses"]["transfer_runtime_constructor"],
            "runtime_binary_transfer_constructor_replayed"
        );
        assert_eq!(
            candidate["statuses"]["subgroup_transfer"],
            "not_applicable_no_named_subgroup"
        );
        assert_eq!(
            candidate["statuses"]["jacobian_arithmetic"],
            "implemented_checked_one_infinity_model"
        );
        assert_eq!(
            candidate["statuses"]["composition_identities"],
            "implemented_in_library_not_replayed_by_this_sweep"
        );
        assert_eq!(
            candidate["transfer_certificate_replay"]["verified_named_witness_present"],
            false
        );
    }

    #[test]
    fn genus3_gamma_box_retains_every_accepted_and_rejected_parameter() {
        let registry = empty_registry();
        let result = sweep_v2(genus3_request(prime_model(), 0, 4), &registry).unwrap();
        assert_eq!(result["request"]["schema"], REQUEST_SCHEMA_V2);
        assert_eq!(result["summary"]["parameter_points_attempted"], 5);
        assert_eq!(result["attempts"].as_array().unwrap().len(), 5);
        assert_eq!(result["attempts"][0]["parameters"]["gamma"], 0);
        assert_eq!(
            result["attempts"][0]["disposition"],
            "rejected_invalid_candidate"
        );
        assert!(result["attempts"][0]["reason"]
            .as_str()
            .unwrap()
            .contains("nonzero"));
        let candidates = result["candidates"].as_array().unwrap();
        assert!(!candidates.is_empty());
        let candidate = &candidates[0];
        assert_eq!(candidate["source"]["record"]["genus"], 3);
        assert_eq!(candidate["map"]["record"]["degree"], 2);
        assert_eq!(
            candidate["source"]["record"]["catalog_schema_status"],
            "not_an_hc1_or_hyperelliptic_infrastructure_record"
        );
        assert_eq!(
            candidate["map"]["record"]["catalog_schema_status"],
            "not_a_cv1_or_hyperelliptic_infrastructure_record"
        );
        assert!(candidate["source"]["record"]
            .get("schema_version")
            .is_none());
        assert!(candidate["map"]["record"].get("schema_version").is_none());
        assert_eq!(
            candidate["statuses"]["point_class_pullback"],
            "legacy_bounded_backend_not_bound_to_this_typed_candidate"
        );
        assert_eq!(
            candidate["statuses"]["map_degree"],
            "theorem_derived_degree_2_from_checked_family_witness"
        );
        assert_eq!(
            candidate["statuses"]["map_separability"],
            "theorem_derived_separable_in_admitted_odd_characteristic"
        );
        assert_eq!(
            candidate["statuses"]["infinity_behavior"],
            "theorem_derived_from_checked_family_witness"
        );
        assert_eq!(
            candidate["statuses"]["arbitrary_class_pushforward"],
            "unsupported_not_implemented"
        );
        assert_eq!(
            candidate["statuses"]["composition_identities"],
            "unsupported_not_verified"
        );
        assert_eq!(
            candidate["statuses"]["subgroup_transfer"],
            "unsupported_not_verified"
        );
        assert_eq!(
            candidate["catalog_record_status"],
            "not_promoted_to_hc1_or_cv1"
        );
        assert_eq!(verify(result, &registry).unwrap()["status"], "verified");
    }

    #[test]
    fn genus3_empty_box_result_is_bounded_failure_not_nonexistence() {
        let result = sweep_v2(genus3_request(prime_model(), 0, 0), &empty_registry()).unwrap();
        assert_eq!(result["summary"]["parameter_points_attempted"], 1);
        assert_eq!(result["summary"]["verified_candidates"], 0);
        assert_eq!(result["summary"]["rejected_invalid_candidates"], 1);
        assert!(result["search_space"]["failure_semantics"]
            .as_str()
            .unwrap()
            .contains("not a proof of nonexistence"));
    }

    #[test]
    fn genus3_incompatible_target_retains_and_charges_every_gamma() {
        let result = sweep_v2(genus3_request(binary_model(), 1, 3), &empty_registry()).unwrap();
        assert_eq!(result["summary"]["parameter_points_attempted"], 3);
        assert_eq!(result["summary"]["verified_candidates"], 0);
        assert_eq!(result["summary"]["incompatible_families"], 1);
        let attempts = result["attempts"].as_array().unwrap();
        assert_eq!(attempts.len(), 3);
        for (index, attempt) in attempts.iter().enumerate() {
            assert_eq!(attempt["parameters"]["gamma"], (index + 1) as u64);
            assert_eq!(attempt["disposition"], "unsupported_for_input_model");
            assert!(attempt["reason"].as_str().unwrap().contains("prime field"));
        }

        let mut over_budget = genus3_request(binary_model(), 1, 3);
        over_budget.bounds.max_attempts = 2;
        assert!(sweep_v2(over_budget, &empty_registry())
            .unwrap_err()
            .contains("not truncated"));
    }

    #[test]
    fn genus3_v2_contract_rejects_missing_unused_and_noncanonical_bounds() {
        let mut missing = genus3_request(prime_model(), 1, 1);
        missing.bounds.gamma_end = None;
        assert!(sweep_v2(missing, &empty_registry())
            .unwrap_err()
            .contains("must be supplied together"));

        let mut unused = genus3_request(prime_model(), 1, 1);
        unused.families = vec![SweepFamily::PrimeQuadraticPullbackV1];
        assert!(sweep_v2(unused, &empty_registry())
            .unwrap_err()
            .contains("gamma bounds require"));

        let noncanonical = genus3_request(prime_model(), 1, 5);
        assert!(sweep_v2(noncanonical, &empty_registry())
            .unwrap_err()
            .contains("gamma_end must be smaller"));

        let reversed = genus3_request(prime_model(), 3, 1);
        assert!(sweep_v2(reversed, &empty_registry())
            .unwrap_err()
            .contains("gamma_start must not exceed gamma_end"));
    }

    #[test]
    fn genus3_constructor_reports_the_wide_prime_proof_boundary() {
        let modulus = BigUint::parse_bytes(b"3317044064679887385962123", 10).unwrap();
        assert_eq!(
            PrimeGenus3QuadraticCoverP::try_new(
                modulus,
                BigUint::one(),
                BigUint::one(),
                BigUint::one(),
            )
            .unwrap_err(),
            PrimeGenus3QuadraticCoverError::UnsupportedPrimalityProofRange {
                exclusive_upper_bound_decimal:
                    crypto_lib::prime_hyperelliptic::PSI13_EXCLUSIVE_BOUND_DECIMAL,
            }
        );
    }

    #[test]
    fn request_v2_combines_legacy_and_genus3_providers_without_truncation() {
        let registry = empty_registry();
        let mut request = genus3_request(prime_model(), 1, 1);
        request.families = vec![
            SweepFamily::PrimeQuadraticPullbackV1,
            SweepFamily::PrimeRationalQuadraticPullbackGenus3V1,
        ];
        request.bounds.max_genus = 3;
        request.bounds.max_degree = 2;

        let result = sweep_v2(request, &registry).unwrap();
        assert_eq!(result["summary"]["parameter_points_attempted"], 2);
        assert_eq!(result["summary"]["verified_candidates"], 2);
        assert_eq!(result["attempts"].as_array().unwrap().len(), 2);
        assert_eq!(
            result["attempts"][0]["family"],
            "prime_quadratic_pullback_v1"
        );
        assert_eq!(
            result["attempts"][1]["family"],
            "prime_rational_quadratic_pullback_genus3_v1"
        );
        assert_eq!(verify(result, &registry).unwrap()["status"], "verified");
    }

    #[test]
    fn genus3_box_fails_closed_before_returning_a_truncated_prefix() {
        let mut request = genus3_request(prime_model(), 0, 3);
        request.bounds.max_attempts = 2;
        assert!(sweep_v2(request, &empty_registry())
            .unwrap_err()
            .contains("not truncated"));
    }

    #[test]
    fn genus3_replay_rejects_source_map_certificate_and_infinity_mutations() {
        let registry = empty_registry();
        let result = sweep_v2(genus3_request(prime_model(), 1, 1), &registry).unwrap();
        assert_eq!(result["summary"]["verified_candidates"], 1);

        let mut source = result.clone();
        source["candidates"][0]["source"]["record"]["f"][1] = json!("0x0");
        assert!(verify(source, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));

        let mut map = result.clone();
        map["candidates"][0]["map"]["record"]["coordinate_map"]["x"]["denominator_ascending_u"]
            [1] = json!("0x2");
        assert!(verify(map, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));

        let mut certificate = result.clone();
        certificate["candidates"][0]["certificate"]["source_squarefree"] = json!(false);
        assert!(verify(certificate, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));

        let mut infinity = result;
        infinity["candidates"][0]["map"]["record"]["infinity_behavior"]["ramification"] =
            json!("altered");
        assert!(verify(infinity, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));
    }

    #[test]
    fn request_v1_rejects_the_v2_only_genus3_family() {
        let error = sweep(
            request(
                prime_model(),
                SweepFamily::PrimeRationalQuadraticPullbackGenus3V1,
                0,
                0,
            ),
            &empty_registry(),
        )
        .unwrap_err();
        assert!(error.contains("requires curve-transfer-sweep-request/v2"));
    }

    #[test]
    fn montgomery_normalized_target_replays_the_composed_constructor() {
        let model = json!({
            "v":"1", "form":"B*y^2=x^3+A*x^2+x", "p":"11",
            "field":"fp-11", "A":"3", "B":"1"
        });
        let target_model = model.clone();
        let result = sweep(
            request(model, SweepFamily::PrimeQuadraticPullbackV1, 0, 0),
            &empty_registry(),
        )
        .unwrap();
        assert_eq!(result["summary"]["verified_candidates"], 1);
        assert_eq!(
            result["candidates"][0]["statuses"]["explicit_construction"],
            "verified"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["jacobian_arithmetic"],
            "strict_proof_split_sextic_backend_available_not_replayed_by_sweep"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["arbitrary_class_pushforward"],
            "runtime_constructor_replayed_operations_not_replayed_by_sweep"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["composition_identities"],
            "runtime_constructor_replayed_operations_not_replayed_by_sweep"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["transfer_runtime_constructor"],
            "runtime_transfer_constructor_replayed"
        );
        let primary_map = &result["candidates"][0]["map"]["record"]["target_model_map"];
        let companion_primary =
            &result["candidates"][0]["companion_quotient"]["certificate"]["primary_quotient"];
        assert_eq!(
            companion_primary["formula_to_intermediate_short_weierstrass"],
            "(u,v)->(u^2+shift,v)"
        );
        assert_eq!(
            companion_primary["intermediate_to_resolved_target_map"],
            *primary_map
        );
        assert_eq!(
            companion_primary["intermediate_short_weierstrass_model"],
            primary_map["source_model"]
        );
        assert_eq!(primary_map["target_model"], target_model);
    }

    #[test]
    fn twisted_edwards_normalized_target_replays_the_composed_constructor() {
        let model = json!({
            "v":"1", "form":"a*x^2+y^2=1+d*x^2*y^2", "p":"11",
            "field":"fp-11", "a":"1", "d":"2"
        });
        let target_model = model.clone();
        let result = sweep(
            request(model, SweepFamily::PrimeQuadraticPullbackV1, 0, 0),
            &empty_registry(),
        )
        .unwrap();
        assert_eq!(result["summary"]["verified_candidates"], 1);
        assert_eq!(
            result["candidates"][0]["statuses"]["transfer_runtime_constructor"],
            "runtime_transfer_constructor_replayed"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["composition_identities"],
            "runtime_constructor_replayed_operations_not_replayed_by_sweep"
        );
        let normalization = &result["candidates"][0]["map"]["record"]["target_model_map"];
        assert_eq!(normalization["target_model"], target_model);
        assert_eq!(
            normalization["source_model"],
            json!({
                "v":"1", "form":"y^2=x^3+a*x+b", "p":"11",
                "field":"fp-11", "a":"0", "b":"4"
            })
        );
        assert_eq!(normalization["edwards_scale"], "0x1");
    }

    #[test]
    fn scaled_edwards_normalized_target_replays_the_composed_constructor() {
        let model = json!({
            "v":"1", "form":"x^2+y^2=c^2*(1+d*x^2*y^2)", "p":"7",
            "field":"fp-7", "c":"2", "d":"5"
        });
        let target_model = model.clone();
        let result = sweep(
            request(model, SweepFamily::PrimeQuadraticPullbackV1, 0, 0),
            &empty_registry(),
        )
        .unwrap();
        assert_eq!(result["summary"]["verified_candidates"], 1);
        assert_eq!(
            result["candidates"][0]["statuses"]["transfer_runtime_constructor"],
            "runtime_transfer_constructor_replayed"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["composition_identities"],
            "runtime_constructor_replayed_operations_not_replayed_by_sweep"
        );
        let normalization = &result["candidates"][0]["map"]["record"]["target_model_map"];
        assert_eq!(normalization["target_model"], target_model);
        assert_eq!(
            normalization["source_model"],
            json!({
                "v":"1", "form":"y^2=x^3+a*x+b", "p":"7",
                "field":"fp-7", "a":"3", "b":"6"
            })
        );
        assert_eq!(normalization["edwards_scale"], "0x2");
    }

    #[test]
    fn wide_montgomery_target_reports_the_proof_gate_not_a_missing_backend() {
        let model = json!({
            "v":"1", "form":"B*y^2=x^3+A*x^2+x",
            "p":"3317044064679887385962123",
            "field":"fp-3317044064679887385962123", "A":"3", "B":"1"
        });
        let mut request = request(model, SweepFamily::PrimeQuadraticPullbackV1, 0, 0);
        request.bounds.max_field_bits = 82;
        let result = sweep(request, &empty_registry()).unwrap();
        assert_eq!(
            result["candidates"][0]["statuses"]["transfer_runtime_constructor"],
            "unsupported_without_primality_certificate"
        );
        assert_eq!(
            result["candidates"][0]["statuses"]["composition_identities"],
            "unsupported_without_primality_certificate"
        );
        let companion = &result["candidates"][0]["companion_quotient"];
        assert_eq!(
            companion["disposition"],
            "unsupported_without_primality_certificate"
        );
        assert!(companion["target"].is_null());
        assert!(companion["map"].is_null());
        assert_eq!(
            companion["statuses"]["cross_factor_composition"],
            "unsupported_without_primality_certificate"
        );
    }

    #[test]
    fn strict_psi13_wide_prime_sweep_replays_every_declared_runtime_constructor() {
        let model = json!({
            "v":"1", "form":"y^2=x^3+a*x+b",
            "p":"5902977611310272157103",
            "field":"fp-5902977611310272157103",
            "a":"4168100599208664723916",
            "b":"240650161999037164785"
        });
        let mut request = request(model, SweepFamily::PrimeQuadraticPullbackV1, 0, 3);
        request.bounds.max_field_bits = 73;
        request.bounds.max_attempts = 4;
        let registry = empty_registry();
        let result = sweep(request, &registry).unwrap();
        assert_eq!(result["summary"]["parameter_points_attempted"], 4);
        assert_eq!(result["summary"]["verified_candidates"], 4);
        for candidate in result["candidates"].as_array().unwrap() {
            assert_eq!(
                candidate["field_of_definition"]["prime_proof"]["status"],
                "proved_psi13"
            );
            assert_eq!(
                candidate["statuses"]["transfer_runtime_constructor"],
                "runtime_transfer_constructor_replayed"
            );
            assert_eq!(
                candidate["statuses"]["subgroup_transfer"],
                "not_verified_by_sweep"
            );
            assert_eq!(candidate["statuses"]["dlp_advantage"], "not_evaluated");
            assert_eq!(
                candidate["companion_quotient"]["statuses"]["runtime_replay"],
                "runtime_backend_word_size_unsupported"
            );
            assert_eq!(
                candidate["companion_quotient"]["statuses"]["cross_factor_composition"],
                "theorem_derived_zero_runtime_not_replayed"
            );
        }
        assert_eq!(verify(result, &registry).unwrap()["status"], "verified");
    }

    #[test]
    fn an_empty_search_is_not_reported_as_nonexistence() {
        let model = json!({"v":"1","form":"y^2=x^3+a*x+b","p":"5","field":"fp-5","a":"0","b":"1"});
        let result = sweep(
            request(model, SweepFamily::PrimeQuadraticPullbackV1, 4, 4),
            &empty_registry(),
        )
        .unwrap();
        assert_eq!(result["summary"]["verified_candidates"], 0);
        assert_eq!(
            result["attempts"][0]["disposition"],
            "rejected_invalid_candidate"
        );
        assert!(result["search_space"]["failure_semantics"]
            .as_str()
            .unwrap()
            .contains("not a proof of nonexistence"));
    }

    #[test]
    fn max_attempts_fails_closed_without_partial_output() {
        let mut request = request(prime_model(), SweepFamily::PrimeQuadraticPullbackV1, 0, 3);
        request.bounds.max_attempts = 2;
        assert!(sweep(request, &empty_registry())
            .unwrap_err()
            .contains("not truncated"));
    }

    #[test]
    fn shift_interval_rejects_duplicate_prime_subfield_residues() {
        let error = sweep(
            request(prime_model(), SweepFamily::PrimeQuadraticPullbackV1, 0, 5),
            &empty_registry(),
        )
        .unwrap_err();
        assert!(error.contains("duplicate prime-subfield residues modulo characteristic 5"));
    }

    #[test]
    fn replay_rejects_a_changed_disposition() {
        let registry = empty_registry();
        let mut result = sweep(
            request(binary_model(), SweepFamily::BinaryCubicPullbackV1, 0, 0),
            &registry,
        )
        .unwrap();
        result["attempts"][0]["disposition"] = json!("rejected_invalid_candidate");
        assert!(verify(result, &registry)
            .unwrap_err()
            .contains("differs from deterministic replay"));
    }

    #[test]
    fn duplicate_families_are_malformed_input() {
        let mut request = request(binary_model(), SweepFamily::BinaryCubicPullbackV1, 0, 0);
        request.families.push(SweepFamily::BinaryCubicPullbackV1);
        assert!(sweep(request, &empty_registry())
            .unwrap_err()
            .contains("must not contain duplicates"));

        let mut v2 = genus3_request(prime_model(), 1, 1);
        v2.families
            .push(SweepFamily::PrimeRationalQuadraticPullbackGenus3V1);
        assert!(sweep_v2(v2, &empty_registry())
            .unwrap_err()
            .contains("must not contain duplicates"));
    }

    #[test]
    fn ec1_selector_resolves_exact_registry_row() {
        let model = binary_model();
        let raw = serde_json::to_string(&model).unwrap();
        let registry = serde_json::to_vec(&json!({
            "schema_version": 1,
            "curves": [{
                "slug": "icv1-test",
                "icv1": "ICV1:test",
                "model_json": raw,
                "representations": [{"ec1":"EC1-test","curve_uid":"urn:test","curve":{"subgroup_order":"5"}}],
                "standard_names": [],
            }]
        }))
        .unwrap();
        let result = sweep(
            SweepRequest {
                schema: REQUEST_SCHEMA.into(),
                selector: TargetSelector::Ec1 {
                    value: "EC1-test".into(),
                },
                families: vec![SweepFamily::BinaryCubicPullbackV1],
                bounds: SweepBounds {
                    prime_shift_start: 0,
                    prime_shift_end: 0,
                    max_attempts: 1,
                    max_field_bits: 8,
                    max_genus: 3,
                    max_degree: 3,
                },
            },
            &registry,
        )
        .unwrap();
        assert_eq!(result["resolved_target"]["icv1_slug"], "icv1-test");
        assert_eq!(
            result["candidates"][0]["subgroup_obligations"][0]["status"],
            "not_verified_by_sweep"
        );
        assert_eq!(
            result["candidates"][0]["subgroup_obligations"][0]["degree_common_factor"],
            1
        );
    }

    #[test]
    fn invalid_v3_cli_result_uses_v2_result_schema() {
        let mut request = serde_json::to_value(binary_v3_request(TargetSelector::Model {
            value: binary_catalog_model(),
        }))
        .unwrap();
        request["bounds"]["prime_shift_start"] = json!(2);
        request["bounds"]["prime_shift_end"] = json!(1);

        let suffix = std::process::id();
        let request_path = std::env::temp_dir().join(format!(
            "curve-transfer-sweep-invalid-v3-request-{suffix}.json"
        ));
        let registry_path = std::env::temp_dir().join(format!(
            "curve-transfer-sweep-invalid-v3-registry-{suffix}.json"
        ));
        fs::write(&request_path, serde_json::to_vec(&request).unwrap()).unwrap();
        fs::write(&registry_path, empty_registry()).unwrap();

        let (result, code, output) = execute(Command::Sweep {
            request: request_path.clone(),
            registry: registry_path.clone(),
            output: None,
        });
        fs::remove_file(request_path).unwrap();
        fs::remove_file(registry_path).unwrap();

        assert_eq!(code, 3);
        assert!(output.is_none());
        assert_eq!(result["schema_version"], RESULT_SCHEMA_V2);
        assert_eq!(result["record_state"], "invalid_request");
        assert!(result["reason"]
            .as_str()
            .unwrap()
            .contains("prime_shift_start must not exceed prime_shift_end"));
    }

    #[test]
    fn verification_rejects_mismatched_request_result_schema_pairs() {
        let registry = empty_registry();
        let mut v3 = sweep_v3(
            binary_v3_request(TargetSelector::Model {
                value: binary_catalog_model(),
            }),
            &registry,
        )
        .unwrap();
        v3["schema_version"] = json!(RESULT_SCHEMA);
        assert!(verify(v3, &registry)
            .unwrap_err()
            .contains("request/result schema pairing is invalid"));

        let mut v1 = sweep(
            request(binary_model(), SweepFamily::BinaryCubicPullbackV1, 0, 0),
            &registry,
        )
        .unwrap();
        v1["schema_version"] = json!(RESULT_SCHEMA_V2);
        assert!(verify(v1, &registry)
            .unwrap_err()
            .contains("request/result schema pairing is invalid"));
    }
}
