//! Deterministic named-subgroup transfer evidence for every odd-characteristic
//! cover-map row in the exact EC1/ICV1 registry graph.
//!
//! This corpus is deliberately separate from `cover-links.yaml`: historical
//! `subgroup_transport` fields remain `not_tested`.  Direct short-Weierstrass
//! prime-field rows inside the checked primality domain receive typed
//! degree-two pullback/pushforward witnesses.  Montgomery and total
//! projective-Edwards targets use their checked composed covers. Wide-prime,
//! exact-basis quadratic-extension targets use their separate checked
//! balanced backend. Higher-extension and invalid-data rows remain present
//! with distinct fail-closed dispositions.

#[path = "curve_cover_check/checker.rs"]
mod checker;
#[path = "curve_cover_check/transfer.rs"]
mod transfer;
#[path = "curve_cover_check/links.rs"]
mod links;
#[path = "curve_cover_check/models.rs"]
mod models;

use clap::{Parser, Subcommand};
use crypto_lib::build_provenance;
use crypto_lib::prime_hyperelliptic::{
    prime_proof_evidence, prime_proof_status, BalancedDivisorK2, BalancedDivisorP,
    PrimeEdwardsModelP, PrimeEdwardsProjectivePointP, PrimeEdwardsQuadraticCoverP,
    PrimeEllipticPointP, PrimeMontgomeryPointP, PrimeMontgomeryQuadraticCoverP, PrimeProofStatus,
    PrimeQuadraticCoverP, PrimeSubgroupTransferStatus, QuadraticCoverK2, QuadraticElement,
    QuadraticEllipticPointK2, QuadraticField, QuadraticSubgroupTransferStatusK2,
    SplitHyperellipticCurveP,
};
use num_bigint::BigUint;
use num_traits::{ToPrimitive, Zero};
use serde_json::{json, Value};
use std::{
    collections::BTreeSet,
    fs,
    io::Write,
    path::{Path, PathBuf},
    process::Command as ProcessCommand,
};

const CORPUS_SCHEMA: &str = "odd-subgroup-transfer-certificates/v1";
const VERIFICATION_SCHEMA: &str = "odd-subgroup-transfer-catalog-verification/v1";
const SOURCE_VERIFICATION_SCHEMA: &str = "odd-subgroup-transfer-source-verification/v1";
const MAX_INPUT_BYTES: u64 = 128 * 1024 * 1024;
const SOURCE_DIGEST_ENCODING: &str = "for each listed UTF-8 source in order: u64be(len(path_bytes))||path_bytes||u64be(len(content_bytes))||content_bytes";
const PROOF_ARTIFACT_ID: &str = "lean:ChainedTransfer.injective_with_recovery";
const PROOF_ARTIFACT_PATH: &str =
    "research/chained_jacobian_transfers_20261110/lean/ChainTransfer.lean";
const PROOF_DECLARATION: &str = "ChainedTransfer.injective_with_recovery";
const PROOF_LEAN_COMMIT: &str = "eb6cafb7290e8bd5f2937522d8d804f58f02bafc";

#[derive(Parser)]
#[command(
    name = "odd-transfer-catalog",
    about = "Export or replay bounded odd-characteristic named-subgroup transfer evidence",
    long_about = "Retains every odd-characteristic cover and named EC1 binding, and certifies direct short-Weierstrass plus typed Montgomery/projective-Edwards transfers inside the deterministic proof domain. This is not a DLP solver or a speed claim."
)]
struct Args {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Rebuild the retained odd-characteristic transfer corpus.
    Export {
        #[arg(long)]
        registry: PathBuf,
        #[arg(long)]
        cover_graph: PathBuf,
        /// Forty lowercase hexadecimal characters naming the producer commit.
        #[arg(long)]
        producer_commit: String,
        /// Exact compiler version used for this executable.
        #[arg(long)]
        rustc_version: String,
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Regenerate the corpus and require byte-for-byte equality.
    Verify {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        registry: PathBuf,
        #[arg(long)]
        cover_graph: PathBuf,
        #[arg(long)]
        expected_sha256: Option<String>,
        #[arg(long)]
        expected_bytes: Option<u64>,
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Bind the saved producer manifest to the exact recorded Git tree.
    VerifySource {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        repo_root: PathBuf,
        #[arg(long)]
        output: Option<PathBuf>,
    },
}

fn read_limited(path: &PathBuf) -> Result<Vec<u8>, String> {
    let metadata =
        fs::metadata(path).map_err(|error| format!("read {}: {error}", path.display()))?;
    if metadata.len() > MAX_INPUT_BYTES {
        return Err(format!(
            "{} exceeds the {} byte input limit",
            path.display(),
            MAX_INPUT_BYTES
        ));
    }
    fs::read(path).map_err(|error| format!("read {}: {error}", path.display()))
}

fn parse_unsigned(value: &str) -> Result<BigUint, String> {
    let (digits, radix) = value
        .strip_prefix("0x")
        .map_or((value, 10), |digits| (digits, 16));
    if digits.is_empty()
        || (digits.len() > 1 && digits.starts_with('0'))
        || !digits.bytes().all(|byte| match radix {
            10 => byte.is_ascii_digit(),
            16 => byte.is_ascii_hexdigit() && !byte.is_ascii_uppercase(),
            _ => false,
        })
    {
        return Err(format!("noncanonical unsigned integer `{value}`"));
    }
    BigUint::parse_bytes(digits.as_bytes(), radix)
        .ok_or_else(|| format!("invalid unsigned integer `{value}`"))
}

fn framed_source_digest(sources: &[(&str, &str)]) -> String {
    let mut framed = Vec::new();
    for (path, contents) in sources {
        framed.extend_from_slice(&(path.len() as u64).to_be_bytes());
        framed.extend_from_slice(path.as_bytes());
        framed.extend_from_slice(&(contents.len() as u64).to_be_bytes());
        framed.extend_from_slice(contents.as_bytes());
    }
    checker::digest(&framed)
}

fn producer_sources() -> Vec<(&'static str, &'static str)> {
    vec![
        ("src/lib.rs", include_str!("../lib.rs")),
        (
            "src/build_provenance.rs",
            include_str!("../build_provenance.rs"),
        ),
        ("src/ct_bignum.rs", include_str!("../ct_bignum.rs")),
        (
            "src/bin/curve_cover_check.rs",
            include_str!("curve_cover_check.rs"),
        ),
        (
            "src/bin/curve_cover_check/checker.rs",
            include_str!("curve_cover_check/checker.rs"),
        ),
        (
            "src/bin/curve_cover_check/links.rs",
            include_str!("curve_cover_check/links.rs"),
        ),
        (
            "src/bin/curve_cover_check/models.rs",
            include_str!("curve_cover_check/models.rs"),
        ),
        (
            "src/bin/odd_transfer_catalog.rs",
            include_str!("odd_transfer_catalog.rs"),
        ),
        (
            "src/binary_ecc/mod.rs",
            include_str!("../binary_ecc/mod.rs"),
        ),
        (
            "src/binary_ecc/f2m.rs",
            include_str!("../binary_ecc/f2m.rs"),
        ),
        (
            "src/binary_ecc/operation_tally.rs",
            include_str!("../binary_ecc/operation_tally.rs"),
        ),
        (
            "src/cryptanalysis/mod.rs",
            include_str!("../cryptanalysis/mod.rs"),
        ),
        (
            "src/cryptanalysis/ecc2k130_guard.rs",
            include_str!("../cryptanalysis/ecc2k130_guard.rs"),
        ),
        (
            "src/cryptanalysis/bitops.rs",
            include_str!("../cryptanalysis/bitops.rs"),
        ),
        ("src/hash/mod.rs", include_str!("../hash/mod.rs")),
        ("src/hash/sha256.rs", include_str!("../hash/sha256.rs")),
        ("src/utils/mod.rs", include_str!("../utils/mod.rs")),
        (
            "src/prime_hyperelliptic/balanced.rs",
            include_str!("../prime_hyperelliptic/balanced.rs"),
        ),
        (
            "src/prime_hyperelliptic/balanced_k2.rs",
            include_str!("../prime_hyperelliptic/balanced_k2.rs"),
        ),
        (
            "src/prime_hyperelliptic/cover_transfer.rs",
            include_str!("../prime_hyperelliptic/cover_transfer.rs"),
        ),
        (
            "src/prime_hyperelliptic/cover_transfer_k2.rs",
            include_str!("../prime_hyperelliptic/cover_transfer_k2.rs"),
        ),
        (
            "src/prime_hyperelliptic/extension_field.rs",
            include_str!("../prime_hyperelliptic/extension_field.rs"),
        ),
        (
            "src/prime_hyperelliptic/model_transfer.rs",
            include_str!("../prime_hyperelliptic/model_transfer.rs"),
        ),
        (
            "src/prime_hyperelliptic/normalized_cover_transfer.rs",
            include_str!("../prime_hyperelliptic/normalized_cover_transfer.rs"),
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
        (
            "docs/curves/odd-subgroup-transfer-certificates.schema.json",
            include_str!("../../docs/curves/odd-subgroup-transfer-certificates.schema.json"),
        ),
        ("Cargo.toml", include_str!("../../Cargo.toml")),
        ("Cargo.lock", include_str!("../../Cargo.lock")),
    ]
}

fn producer_source_digest() -> String {
    framed_source_digest(&producer_sources())
}

fn producer_source_paths() -> Vec<&'static str> {
    producer_sources().iter().map(|(path, _)| *path).collect()
}

fn producer_source_files() -> Vec<Value> {
    producer_sources()
        .iter()
        .map(|(path, contents)| {
            json!({
                "path": path,
                "bytes": contents.len(),
                "sha256": checker::digest(contents.as_bytes()),
            })
        })
        .collect()
}

fn proof_artifacts() -> Vec<Value> {
    let contents =
        include_str!("../../research/chained_jacobian_transfers_20261110/lean/ChainTransfer.lean");
    vec![json!({
        "id": PROOF_ARTIFACT_ID,
        "path": PROOF_ARTIFACT_PATH,
        "sha256": checker::digest(contents.as_bytes()),
        "bytes": contents.len(),
        "declaration": PROOF_DECLARATION,
        "toolchain": {
            "lean": "4.35.0",
            "lean_commit": PROOF_LEAN_COMMIT,
        },
        "verification_status": "local_unsigned_unverified",
        "scope": "conditional structural injectivity from explicit homomorphism, annihilator, Bezout, and norm hypotheses; it does not construct or identify the concrete geometric maps",
    })]
}

fn validate_git_commit(value: &str) -> Result<(), String> {
    if value.len() != 40
        || !value
            .bytes()
            .all(|byte| byte.is_ascii_hexdigit() && !byte.is_ascii_uppercase())
    {
        return Err("producer commit must be exactly forty lowercase hexadecimal digits".into());
    }
    Ok(())
}

fn validate_export_build_provenance(producer_commit: &str) -> Result<&'static str, String> {
    validate_git_commit(producer_commit)?;
    let embedded = build_provenance::git_commit().ok_or_else(|| {
        "export requires a build with CRYPTO_BUILD_GIT_COMMIT (or GITHUB_SHA) embedded".to_string()
    })?;
    validate_git_commit(embedded)
        .map_err(|_| "embedded build commit is not a canonical Git commit".to_string())?;
    if embedded != producer_commit {
        return Err(format!(
            "requested producer commit {producer_commit} differs from embedded build commit {embedded}"
        ));
    }
    if build_provenance::git_dirty() != Some(false) {
        return Err("export requires embedded CRYPTO_BUILD_GIT_DIRTY=false provenance".into());
    }
    build_provenance::source()
        .ok_or_else(|| "export build provenance source is unavailable".to_string())
}

fn validate_build_provenance_source(value: &str) -> Result<(), String> {
    if matches!(value, "CRYPTO_BUILD_GIT_COMMIT" | "GITHUB_SHA") {
        Ok(())
    } else {
        Err(format!(
            "unsupported build provenance source `{value}`; expected CRYPTO_BUILD_GIT_COMMIT or GITHUB_SHA"
        ))
    }
}

fn shell_quote(value: &str) -> String {
    format!("'{}'", value.replace('\'', "'\"'\"'"))
}

fn producer_command_argv(producer_commit: &str, rustc_version: &str) -> Vec<String> {
    vec![
        "odd-transfer-catalog".into(),
        "export".into(),
        "--registry".into(),
        "docs/curves/registry.json".into(),
        "--cover-graph".into(),
        "docs/curves/cover-links.yaml".into(),
        "--producer-commit".into(),
        producer_commit.into(),
        "--rustc-version".into(),
        rustc_version.into(),
        "--output".into(),
        "docs/curves/odd-subgroup-transfer-certificates.json".into(),
    ]
}

fn producer_command(producer_commit: &str, rustc_version: &str) -> String {
    producer_command_argv(producer_commit, rustc_version)
        .iter()
        .map(|argument| shell_quote(argument))
        .collect::<Vec<_>>()
        .join(" ")
}

fn git_output(repo_root: &Path, arguments: &[String]) -> Result<Vec<u8>, String> {
    let output = ProcessCommand::new("git")
        .arg("-C")
        .arg(repo_root)
        .args(arguments)
        .output()
        .map_err(|error| format!("execute git in {}: {error}", repo_root.display()))?;
    if !output.status.success() {
        return Err(format!(
            "git {} failed in {}: {}",
            arguments.join(" "),
            repo_root.display(),
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }
    Ok(output.stdout)
}

fn verify_source_tree(corpus_bytes: &[u8], repo_root: &Path) -> Result<Value, String> {
    let corpus: Value = serde_json::from_slice(corpus_bytes)
        .map_err(|error| format!("parse certificate corpus: {error}"))?;
    if corpus["schema_version"] != CORPUS_SCHEMA {
        return Err("unsupported certificate corpus schema".into());
    }
    let commit = corpus["producer"]["git_commit"]
        .as_str()
        .ok_or_else(|| "certificate corpus producer lacks git_commit".to_string())?;
    validate_git_commit(commit)?;
    let commit_object = format!("{commit}^{{commit}}");
    git_output(repo_root, &["cat-file".into(), "-e".into(), commit_object])?;

    let expected_paths = producer_source_paths();
    if corpus["producer"]["source_paths"] != json!(expected_paths) {
        return Err("saved producer source path list differs from this verifier".into());
    }
    if corpus["producer"]["source_digest_encoding"] != SOURCE_DIGEST_ENCODING {
        return Err("saved producer source framing rule differs from this verifier".into());
    }
    let saved_files = corpus["producer"]["source_files"]
        .as_array()
        .ok_or_else(|| "certificate corpus producer lacks source_files".to_string())?;
    if saved_files.len() != expected_paths.len() {
        return Err("saved producer source manifest cardinality mismatch".into());
    }
    let mut git_sources = Vec::with_capacity(expected_paths.len());
    for (index, path) in expected_paths.iter().enumerate() {
        let object = format!("{commit}:{path}");
        let bytes = git_output(repo_root, &["show".into(), object])?;
        let contents =
            String::from_utf8(bytes).map_err(|_| format!("{commit}:{path} is not valid UTF-8"))?;
        if saved_files[index]["path"] != *path
            || saved_files[index]["bytes"] != contents.len()
            || saved_files[index]["sha256"] != checker::digest(contents.as_bytes())
        {
            return Err(format!(
                "saved producer source manifest differs from {commit}:{path}"
            ));
        }
        git_sources.push((*path, contents));
    }
    let framed: Vec<(&str, &str)> = git_sources
        .iter()
        .map(|(path, contents)| (*path, contents.as_str()))
        .collect();
    let source_sha256 = framed_source_digest(&framed);
    if corpus["producer"]["source_sha256"] != source_sha256 {
        return Err("saved producer source digest differs from the recorded Git tree".into());
    }

    let saved_proofs = corpus["proof_artifacts"]
        .as_array()
        .ok_or_else(|| "certificate corpus lacks proof_artifacts".to_string())?;
    let expected_proofs = proof_artifacts();
    let expected_proof = &expected_proofs[0];
    if saved_proofs.len() != 1
        || saved_proofs[0]["id"] != expected_proof["id"]
        || saved_proofs[0]["path"] != expected_proof["path"]
        || saved_proofs[0]["declaration"] != expected_proof["declaration"]
        || saved_proofs[0]["toolchain"] != expected_proof["toolchain"]
        || saved_proofs[0]["verification_status"] != expected_proof["verification_status"]
        || saved_proofs[0]["scope"] != expected_proof["scope"]
    {
        return Err("saved proof artifact identity or toolchain metadata differs".into());
    }
    let proof_bytes = git_output(
        repo_root,
        &["show".into(), format!("{commit}:{PROOF_ARTIFACT_PATH}")],
    )?;
    if saved_proofs[0]["bytes"] != proof_bytes.len()
        || saved_proofs[0]["sha256"] != checker::digest(&proof_bytes)
    {
        return Err("saved proof artifact differs from the recorded Git tree".into());
    }

    Ok(json!({
        "schema_version": SOURCE_VERIFICATION_SCHEMA,
        "status": "source_manifest_bound_to_recorded_git_tree",
        "producer_commit": commit,
        "source_sha256": source_sha256,
        "source_files_checked": expected_paths.len(),
        "proof_artifacts_checked": 1,
        "checks": {
            "commit_object_resolved": true,
            "ordered_source_paths_equal": true,
            "individual_source_hashes_equal": true,
            "framed_source_digest_equal": true,
            "proof_artifact_hash_equal": true,
        },
        "claim_boundary": "this repository-mode check binds the saved source and conditional Lean artifact bytes to the recorded Git tree; it does not provide signed PCC standing, prove concrete geometry, or establish computational advantage",
    }))
}

fn proved(status: PrimeProofStatus) -> bool {
    matches!(
        status,
        PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13
    )
}

fn point_json(point: &PrimeEllipticPointP) -> Value {
    match point {
        PrimeEllipticPointP::Infinity => json!({"kind": "infinity"}),
        PrimeEllipticPointP::Affine { x, y } => json!({
            "kind": "affine",
            "x": format!("0x{x:x}"),
            "y": format!("0x{y:x}"),
        }),
    }
}

fn divisor_json(divisor: &BalancedDivisorP) -> Value {
    json!({
        "u": divisor.u.coeffs.iter().map(|value| format!("0x{value:x}")).collect::<Vec<_>>(),
        "v": divisor.v.coeffs.iter().map(|value| format!("0x{value:x}")).collect::<Vec<_>>(),
        "n_plus": divisor.n_plus,
    })
}

fn quadratic_element_json(value: QuadraticElement) -> Value {
    json!([value.c0.to_string(), value.c1.to_string()])
}

fn quadratic_point_json(point: &QuadraticEllipticPointK2) -> Value {
    match point {
        QuadraticEllipticPointK2::Infinity => json!({"kind": "infinity"}),
        QuadraticEllipticPointK2::Affine { x, y } => json!({
            "kind": "affine",
            "x": quadratic_element_json(*x),
            "y": quadratic_element_json(*y),
        }),
    }
}

fn quadratic_divisor_json(divisor: &BalancedDivisorK2) -> Value {
    json!({
        "u": divisor
            .u
            .coefficients()
            .iter()
            .copied()
            .map(quadratic_element_json)
            .collect::<Vec<_>>(),
        "v": divisor
            .v
            .coefficients()
            .iter()
            .copied()
            .map(quadratic_element_json)
            .collect::<Vec<_>>(),
        "n_plus": divisor.n_plus,
    })
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum NormalizedPrimeGenerator {
    Montgomery(PrimeMontgomeryPointP),
    Edwards(PrimeEdwardsProjectivePointP),
}

fn normalized_point_json(point: &NormalizedPrimeGenerator) -> Value {
    match point {
        NormalizedPrimeGenerator::Montgomery(PrimeMontgomeryPointP::Infinity) => {
            json!({"model": "montgomery", "kind": "infinity"})
        }
        NormalizedPrimeGenerator::Montgomery(PrimeMontgomeryPointP::Affine { x, y }) => json!({
            "model": "montgomery",
            "kind": "affine",
            "x": format!("0x{x:x}"),
            "y": format!("0x{y:x}"),
        }),
        NormalizedPrimeGenerator::Edwards(point) => json!({
            "model": "projective_edwards_p3",
            "kind": "projective",
            "x": format!("0x{:x}", point.x),
            "y": format!("0x{:x}", point.y),
            "z": format!("0x{:x}", point.z),
            "t": format!("0x{:x}", point.t),
        }),
    }
}

enum NormalizedPrimeCover {
    Montgomery(PrimeMontgomeryQuadraticCoverP),
    Edwards(PrimeEdwardsQuadraticCoverP),
}

struct NormalizedPullPushCertificate {
    pullback: BalancedDivisorP,
    pushforward: NormalizedPrimeGenerator,
    twice_input: NormalizedPrimeGenerator,
    identity_holds: bool,
}

impl NormalizedPrimeCover {
    fn validate(&self) -> Result<(), String> {
        match self {
            Self::Montgomery(cover) => cover.validate().map_err(|error| error.to_string()),
            Self::Edwards(cover) => cover.validate().map_err(|error| error.to_string()),
        }
    }

    fn modulus(&self) -> &BigUint {
        match self {
            Self::Montgomery(cover) => cover.modulus(),
            Self::Edwards(cover) => cover.modulus(),
        }
    }

    fn source_curve(&self) -> &SplitHyperellipticCurveP {
        match self {
            Self::Montgomery(cover) => cover.source_curve(),
            Self::Edwards(cover) => cover.source_curve(),
        }
    }

    fn short_a(&self) -> &BigUint {
        match self {
            Self::Montgomery(cover) => cover.adapter().short_a(),
            Self::Edwards(cover) => cover.adapter().short_a(),
        }
    }

    fn short_b(&self) -> &BigUint {
        match self {
            Self::Montgomery(cover) => cover.adapter().short_b(),
            Self::Edwards(cover) => cover.adapter().short_b(),
        }
    }

    fn shift(&self) -> &BigUint {
        match self {
            Self::Montgomery(cover) => cover.short_cover().shift(),
            Self::Edwards(cover) => cover.short_cover().shift(),
        }
    }

    fn normalization_parameters(&self) -> (BigUint, BigUint, BigUint, BigUint) {
        match self {
            Self::Montgomery(cover) => (
                cover.adapter().montgomery_a().clone(),
                cover.adapter().montgomery_b().clone(),
                cover.adapter().shift_a_over_3().clone(),
                BigUint::from(1u32),
            ),
            Self::Edwards(cover) => (
                cover.adapter().montgomery_adapter().montgomery_a().clone(),
                cover.adapter().montgomery_adapter().montgomery_b().clone(),
                cover
                    .adapter()
                    .montgomery_adapter()
                    .shift_a_over_3()
                    .clone(),
                cover.adapter().scale().clone(),
            ),
        }
    }

    fn model_name(&self) -> &'static str {
        match self {
            Self::Montgomery(_) => "montgomery",
            Self::Edwards(_) => "projective_edwards_p3",
        }
    }

    fn validate_generator(&self, generator: &NormalizedPrimeGenerator) -> Result<(), String> {
        match (self, generator) {
            (Self::Montgomery(cover), NormalizedPrimeGenerator::Montgomery(point)) => cover
                .validate_target_point(point)
                .map_err(|error| error.to_string()),
            (Self::Edwards(cover), NormalizedPrimeGenerator::Edwards(point)) => cover
                .validate_target_point(point)
                .map_err(|error| error.to_string()),
            _ => Err("target point model differs from runtime normalized cover".to_string()),
        }
    }

    fn checked_scalar_mul(
        &self,
        generator: &NormalizedPrimeGenerator,
        scalar: &BigUint,
    ) -> Result<NormalizedPrimeGenerator, String> {
        match (self, generator) {
            (Self::Montgomery(cover), NormalizedPrimeGenerator::Montgomery(point)) => cover
                .checked_target_scalar_mul(point, scalar)
                .map(NormalizedPrimeGenerator::Montgomery)
                .map_err(|error| error.to_string()),
            (Self::Edwards(cover), NormalizedPrimeGenerator::Edwards(point)) => cover
                .checked_target_scalar_mul(point, scalar)
                .map(NormalizedPrimeGenerator::Edwards)
                .map_err(|error| error.to_string()),
            _ => Err("target point model differs from runtime normalized cover".to_string()),
        }
    }

    fn is_identity(&self, point: &NormalizedPrimeGenerator) -> Result<bool, String> {
        match (self, point) {
            (
                Self::Montgomery(_),
                NormalizedPrimeGenerator::Montgomery(PrimeMontgomeryPointP::Infinity),
            ) => Ok(true),
            (Self::Montgomery(_), NormalizedPrimeGenerator::Montgomery(_)) => Ok(false),
            (Self::Edwards(cover), NormalizedPrimeGenerator::Edwards(point)) => cover
                .adapter()
                .projectively_equal(point, &cover.adapter().identity())
                .map_err(|error| error.to_string()),
            _ => Err("target point model differs from runtime normalized cover".to_string()),
        }
    }

    fn pull_push_composition_certificate(
        &self,
        generator: &NormalizedPrimeGenerator,
    ) -> Result<NormalizedPullPushCertificate, String> {
        match (self, generator) {
            (Self::Montgomery(cover), NormalizedPrimeGenerator::Montgomery(point)) => {
                let certificate = cover
                    .pull_push_composition_certificate(point)
                    .map_err(|error| error.to_string())?;
                Ok(NormalizedPullPushCertificate {
                    pullback: certificate.pullback,
                    pushforward: NormalizedPrimeGenerator::Montgomery(certificate.pushforward),
                    twice_input: NormalizedPrimeGenerator::Montgomery(certificate.twice_input),
                    identity_holds: certificate.identity_holds,
                })
            }
            (Self::Edwards(cover), NormalizedPrimeGenerator::Edwards(point)) => {
                let certificate = cover
                    .pull_push_composition_certificate(point)
                    .map_err(|error| error.to_string())?;
                Ok(NormalizedPullPushCertificate {
                    pullback: certificate.pullback,
                    pushforward: NormalizedPrimeGenerator::Edwards(certificate.pushforward),
                    twice_input: NormalizedPrimeGenerator::Edwards(certificate.twice_input),
                    identity_holds: certificate.identity_holds,
                })
            }
            _ => Err("target point model differs from runtime normalized cover".to_string()),
        }
    }

    fn subgroup_transfer_status(
        &self,
        annihilator: &BigUint,
    ) -> Result<PrimeSubgroupTransferStatus, String> {
        match self {
            Self::Montgomery(cover) => cover
                .subgroup_transfer_status(annihilator)
                .map_err(|error| error.to_string()),
            Self::Edwards(cover) => cover
                .subgroup_transfer_status(annihilator)
                .map_err(|error| error.to_string()),
        }
    }

    fn projectively_equal(
        &self,
        left: &NormalizedPrimeGenerator,
        right: &NormalizedPrimeGenerator,
    ) -> Result<bool, String> {
        match (self, left, right) {
            (
                Self::Montgomery(_),
                NormalizedPrimeGenerator::Montgomery(left),
                NormalizedPrimeGenerator::Montgomery(right),
            ) => Ok(left == right),
            (
                Self::Edwards(cover),
                NormalizedPrimeGenerator::Edwards(left),
                NormalizedPrimeGenerator::Edwards(right),
            ) => cover
                .adapter()
                .projectively_equal(left, right)
                .map_err(|error| error.to_string()),
            _ => Err("target point model differs from runtime normalized cover".to_string()),
        }
    }

    fn to_short(
        &self,
        generator: &NormalizedPrimeGenerator,
    ) -> Result<PrimeEllipticPointP, String> {
        match (self, generator) {
            (Self::Montgomery(cover), NormalizedPrimeGenerator::Montgomery(point)) => cover
                .adapter()
                .montgomery_to_short(point)
                .map_err(|error| error.to_string()),
            (Self::Edwards(cover), NormalizedPrimeGenerator::Edwards(point)) => cover
                .adapter()
                .edwards_to_short(point)
                .map_err(|error| error.to_string()),
            _ => Err("target point model differs from runtime normalized cover".to_string()),
        }
    }
}

fn representation_ids(representation: &Value) -> Result<(&str, &str), String> {
    let ec1 = representation["ec1"]
        .as_str()
        .ok_or_else(|| "odd representation lacks EC1".to_string())?;
    let curve_uid = representation["curve_uid"]
        .as_str()
        .ok_or_else(|| format!("{ec1}: odd representation lacks curve_uid"))?;
    Ok((ec1, curve_uid))
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct BindingFailure {
    status: &'static str,
    obligation: &'static str,
    reason: String,
}

impl BindingFailure {
    fn invalid_named_subgroup_data(obligation: &'static str, reason: String) -> Self {
        Self {
            status: "failed_invalid_named_subgroup_data",
            obligation,
            reason,
        }
    }

    fn invalid_target_generator(reason: String) -> Self {
        Self {
            status: "failed_invalid_target_generator",
            obligation: "target_generator_membership",
            reason,
        }
    }

    fn composite_field() -> Self {
        Self::invalid_named_subgroup_data(
            "deterministic_primality",
            "field modulus is composite".to_string(),
        )
    }

    fn unsupported_kernel_intersection(reason: String) -> Self {
        Self {
            status: "unsupported_kernel_intersection",
            obligation: "kernel_intersection",
            reason,
        }
    }

    fn transfer_arithmetic(obligation: &'static str, reason: String) -> Self {
        Self {
            status: "failed_transfer_arithmetic",
            obligation,
            reason,
        }
    }
}

fn declared_annihilator(representation: &Value, ec1: &str) -> Result<BigUint, BindingFailure> {
    let annihilator_text = representation["curve"]["subgroup_order"]
        .as_str()
        .ok_or_else(|| {
            BindingFailure::invalid_named_subgroup_data(
                "subgroup_order_encoding",
                format!("{ec1}: representation lacks a decimal subgroup order"),
            )
        })?;
    if annihilator_text.starts_with("0x") {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "subgroup_order_encoding",
            format!("{ec1}: subgroup order must use canonical decimal encoding"),
        ));
    }
    let annihilator = parse_unsigned(annihilator_text).map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data(
            "subgroup_order_encoding",
            format!("{ec1}: invalid subgroup order: {reason}"),
        )
    })?;
    if annihilator.is_zero() {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "subgroup_order_encoding",
            format!("{ec1}: subgroup order is zero"),
        ));
    }
    Ok(annihilator)
}

fn parse_hex_coordinate(
    value: &Value,
    ec1: &str,
    coordinate: &str,
) -> Result<BigUint, BindingFailure> {
    let text = value.as_str().ok_or_else(|| {
        BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator {coordinate} is not a string"
        ))
    })?;
    if !text.starts_with("0x") {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator {coordinate} does not use canonical hexadecimal encoding"
        )));
    }
    parse_unsigned(text).map_err(|reason| {
        BindingFailure::invalid_target_generator(format!(
            "{ec1}: invalid generator {coordinate}: {reason}"
        ))
    })
}

fn parse_model_integer(value: &Value, label: &str) -> Result<BigUint, BindingFailure> {
    parse_unsigned(
        &value
            .as_str()
            .map(str::to_owned)
            .unwrap_or_else(|| value.to_string()),
    )
    .map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data(
            "target_model_binding",
            format!("invalid {label}: {reason}"),
        )
    })
}

fn mod_add(left: &BigUint, right: &BigUint, p: &BigUint) -> BigUint {
    (left + right) % p
}

fn mod_mul(left: &BigUint, right: &BigUint, p: &BigUint) -> BigUint {
    (left * right) % p
}

fn validate_normalized_prime_generator(
    representation: &Value,
    model_value: &Value,
    p: &BigUint,
) -> Result<(NormalizedPrimeGenerator, BigUint), BindingFailure> {
    let (ec1, _) = representation_ids(representation).map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data("exact_identity_join", reason)
    })?;
    if representation["field"]["representation"] != "prime"
        || representation["field"]["element_encoding"] != "hex integer modulo the characteristic"
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_representation",
            format!("{ec1}: unsupported normalized-prime generator encoding"),
        ));
    }
    let field_characteristic = parse_model_integer(
        &representation["field"]["characteristic"],
        "representation field characteristic",
    )?;
    if representation["field"]["degree"] != 1 || &field_characteristic != p {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_representation",
            format!("{ec1}: representation field does not match the normalized prime target"),
        ));
    }
    let coordinates = representation["curve"]["generator"]
        .as_array()
        .filter(|coordinates| coordinates.len() == 2)
        .ok_or_else(|| {
            BindingFailure::invalid_target_generator(format!(
                "{ec1}: representation lacks an affine generator pair"
            ))
        })?;
    let x = parse_hex_coordinate(&coordinates[0], ec1, "x")?;
    let y = parse_hex_coordinate(&coordinates[1], ec1, "y")?;
    if &x >= p || &y >= p {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator coordinate is not canonical"
        )));
    }
    let x2 = mod_mul(&x, &x, p);
    let y2 = mod_mul(&y, &y, p);
    let form = model_value["form"].as_str().unwrap_or("");
    let (on_curve, is_identity, generator) = match form {
        "B*y^2=x^3+A*x^2+x" => {
            let a = parse_model_integer(&model_value["A"], "Montgomery A")?;
            let b = parse_model_integer(&model_value["B"], "Montgomery B")?;
            let recorded_a = parse_model_integer(
                &representation["curve"]["coefficients"]["a"],
                "representation Montgomery a",
            )?;
            let recorded_b = parse_model_integer(
                &representation["curve"]["coefficients"]["b"],
                "representation Montgomery b",
            )?;
            if representation["curve"]["model"] != "Montgomery"
                || recorded_a != a
                || recorded_b != b
            {
                return Err(BindingFailure::invalid_named_subgroup_data(
                    "target_model_binding",
                    format!(
                        "{ec1}: representation model or coefficients differ from the linked Montgomery target"
                    ),
                ));
            }
            let lhs = mod_mul(&b, &y2, p);
            let rhs = mod_add(
                &mod_add(&mod_mul(&x2, &x, p), &mod_mul(&a, &x2, p), p),
                &x,
                p,
            );
            (
                lhs == rhs,
                false,
                NormalizedPrimeGenerator::Montgomery(PrimeMontgomeryPointP::Affine {
                    x: x.clone(),
                    y: y.clone(),
                }),
            )
        }
        "a*x^2+y^2=1+d*x^2*y^2" => {
            let a = parse_model_integer(&model_value["a"], "twisted-Edwards a")?;
            let d = parse_model_integer(&model_value["d"], "twisted-Edwards d")?;
            let recorded_a = parse_model_integer(
                &representation["curve"]["coefficients"]["a"],
                "representation twisted-Edwards a",
            )?;
            let recorded_d = parse_model_integer(
                &representation["curve"]["coefficients"]["d"],
                "representation twisted-Edwards d",
            )?;
            if representation["curve"]["model"] != "TwistedEdwards"
                || recorded_a != a
                || recorded_d != d
            {
                return Err(BindingFailure::invalid_named_subgroup_data(
                    "target_model_binding",
                    format!(
                        "{ec1}: representation model or coefficients differ from the linked twisted-Edwards target"
                    ),
                ));
            }
            let lhs = mod_add(&mod_mul(&a, &x2, p), &y2, p);
            let rhs = mod_add(
                &BigUint::from(1u32),
                &mod_mul(&d, &mod_mul(&x2, &y2, p), p),
                p,
            );
            (
                lhs == rhs,
                x.is_zero() && y == BigUint::from(1u32),
                NormalizedPrimeGenerator::Edwards(PrimeEdwardsProjectivePointP {
                    x: x.clone(),
                    y: y.clone(),
                    z: BigUint::from(1u32),
                    t: mod_mul(&x, &y, p),
                }),
            )
        }
        "x^2+y^2=c^2*(1+d*x^2*y^2)" => {
            let c = parse_model_integer(&model_value["c"], "Edwards c")?;
            let d = parse_model_integer(&model_value["d"], "Edwards d")?;
            let recorded_c = parse_model_integer(
                &representation["curve"]["coefficients"]["c"],
                "representation Edwards c",
            )?;
            let recorded_d = parse_model_integer(
                &representation["curve"]["coefficients"]["d"],
                "representation Edwards d",
            )?;
            if representation["curve"]["model"] != "Edwards" || recorded_c != c || recorded_d != d {
                return Err(BindingFailure::invalid_named_subgroup_data(
                    "target_model_binding",
                    format!(
                        "{ec1}: representation model or coefficients differ from the linked Edwards target"
                    ),
                ));
            }
            let lhs = mod_add(&x2, &y2, p);
            let rhs = mod_mul(
                &mod_mul(&c, &c, p),
                &mod_add(
                    &BigUint::from(1u32),
                    &mod_mul(&d, &mod_mul(&x2, &y2, p), p),
                    p,
                ),
                p,
            );
            (
                lhs == rhs,
                x.is_zero() && y == c,
                NormalizedPrimeGenerator::Edwards(PrimeEdwardsProjectivePointP {
                    x: x.clone(),
                    y: y.clone(),
                    z: BigUint::from(1u32),
                    t: mod_mul(&x, &y, p),
                }),
            )
        }
        _ => {
            return Err(BindingFailure::invalid_named_subgroup_data(
                "target_model_binding",
                format!("{ec1}: unsupported normalized target form {form}"),
            ));
        }
    };
    if !on_curve {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator is not on the recorded normalized target curve"
        )));
    }
    if is_identity {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator is the target identity"
        )));
    }
    Ok((generator, declared_annihilator(representation, ec1)?))
}

fn normalized_runtime_cover(
    model_value: &Value,
    p: &BigUint,
    shift: &BigUint,
) -> Result<NormalizedPrimeCover, BindingFailure> {
    let form = model_value["form"].as_str().unwrap_or("");
    match form {
        "B*y^2=x^3+A*x^2+x" => {
            let a = parse_model_integer(&model_value["A"], "Montgomery A")?;
            let b = parse_model_integer(&model_value["B"], "Montgomery B")?;
            PrimeMontgomeryQuadraticCoverP::try_new(p.clone(), a, b, shift.clone())
                .map(NormalizedPrimeCover::Montgomery)
                .map_err(|error| {
                    BindingFailure::transfer_arithmetic(
                        "normalized_cover_construction",
                        format!("Montgomery composed cover construction: {error}"),
                    )
                })
        }
        "a*x^2+y^2=1+d*x^2*y^2" => {
            let a = parse_model_integer(&model_value["a"], "twisted-Edwards a")?;
            let d = parse_model_integer(&model_value["d"], "twisted-Edwards d")?;
            PrimeEdwardsQuadraticCoverP::try_new(
                p.clone(),
                PrimeEdwardsModelP::Twisted { a, d },
                shift.clone(),
            )
            .map(NormalizedPrimeCover::Edwards)
            .map_err(|error| {
                BindingFailure::transfer_arithmetic(
                    "normalized_cover_construction",
                    format!("twisted-Edwards composed cover construction: {error}"),
                )
            })
        }
        "x^2+y^2=c^2*(1+d*x^2*y^2)" => {
            let c = parse_model_integer(&model_value["c"], "Edwards c")?;
            let d = parse_model_integer(&model_value["d"], "Edwards d")?;
            PrimeEdwardsQuadraticCoverP::try_new(
                p.clone(),
                PrimeEdwardsModelP::Scaled { c, d },
                shift.clone(),
            )
            .map(NormalizedPrimeCover::Edwards)
            .map_err(|error| {
                BindingFailure::transfer_arithmetic(
                    "normalized_cover_construction",
                    format!("scaled-Edwards composed cover construction: {error}"),
                )
            })
        }
        _ => Err(BindingFailure::invalid_named_subgroup_data(
            "target_model_binding",
            format!("unsupported normalized target form {form}"),
        )),
    }
}

fn validate_normalized_runtime_metadata(
    cover: &NormalizedPrimeCover,
    short_a: &BigUint,
    short_b: &BigUint,
    normalization: &Value,
) -> Result<(), BindingFailure> {
    cover.validate().map_err(|reason| {
        BindingFailure::transfer_arithmetic(
            "normalized_cover_validation",
            format!("composed cover validation: {reason}"),
        )
    })?;
    if cover.short_a() != short_a || cover.short_b() != short_b {
        return Err(BindingFailure::transfer_arithmetic(
            "normalized_cover_coefficients",
            "runtime short-Weierstrass coefficients differ from the normalized model".to_string(),
        ));
    }
    let recorded_a =
        parse_model_integer(&normalization["montgomery_A"], "normalization Montgomery A")?;
    let recorded_b =
        parse_model_integer(&normalization["montgomery_B"], "normalization Montgomery B")?;
    let recorded_scale = parse_model_integer(
        &normalization["edwards_scale"],
        "normalization Edwards scale",
    )?;
    let recorded_shift = parse_model_integer(
        &normalization["shift_A_over_3"],
        "normalization Montgomery A-over-three shift",
    )?;
    let (runtime_a, runtime_b, runtime_shift, runtime_scale) = cover.normalization_parameters();
    if (runtime_a, runtime_b, runtime_shift, runtime_scale)
        != (recorded_a, recorded_b, recorded_shift, recorded_scale)
    {
        return Err(BindingFailure::transfer_arithmetic(
            "normalized_cover_coefficients",
            "runtime normalization parameters differ from the catalog map metadata".to_string(),
        ));
    }
    Ok(())
}

fn validate_normalized_source_polynomial(
    cover: &NormalizedPrimeCover,
    graph_cover: &Value,
    slug: &str,
) -> Result<(), String> {
    let graph_f = graph_cover["record"]["f"]
        .as_array()
        .ok_or_else(|| format!("{slug}: graph cover lacks source f"))?
        .iter()
        .map(|coefficient| {
            coefficient
                .as_str()
                .ok_or_else(|| format!("{slug}: source coefficient is not a string"))
                .and_then(parse_unsigned)
        })
        .collect::<Result<Vec<_>, _>>()?;
    if graph_f != cover.source_curve().f.coeffs {
        return Err(format!(
            "{slug}: normalized runtime source differs from graph cover"
        ));
    }
    Ok(())
}

enum QuadraticRuntimeField {
    NotQuadratic,
    Unsupported(String),
    Supported(QuadraticField),
}

fn quadratic_field_from_checker(field: &checker::Field, slug: &str) -> QuadraticRuntimeField {
    let checker::Field::Extension { p, low } = field else {
        return QuadraticRuntimeField::Unsupported(format!("{slug}: expected an extension field"));
    };
    if low.len() != 2 {
        return QuadraticRuntimeField::NotQuadratic;
    }
    let Some(characteristic) = p.to_u64() else {
        return QuadraticRuntimeField::Unsupported(
            "quadratic characteristic does not fit the proved-u64 backend".to_string(),
        );
    };
    let Some(modulus_constant) = low[0].to_u64() else {
        return QuadraticRuntimeField::Unsupported(
            "quadratic modulus constant does not fit the proved-u64 backend".to_string(),
        );
    };
    let Some(modulus_linear) = low[1].to_u64() else {
        return QuadraticRuntimeField::Unsupported(
            "quadratic modulus linear term does not fit the proved-u64 backend".to_string(),
        );
    };
    let modulus_low = [modulus_constant, modulus_linear];
    match QuadraticField::try_new(characteristic, modulus_low) {
        Ok(field) => QuadraticRuntimeField::Supported(field),
        Err(error) => QuadraticRuntimeField::Unsupported(format!(
            "exact quadratic field is outside the runtime backend: {error}"
        )),
    }
}

fn validate_quadratic_source_polynomial(
    cover: &QuadraticCoverK2,
    graph_cover: &Value,
    slug: &str,
) -> Result<(), String> {
    let graph_f = graph_cover["record"]["f"]
        .as_array()
        .ok_or_else(|| format!("{slug}: graph cover lacks source f"))?
        .iter()
        .map(|coefficient| {
            coefficient
                .as_str()
                .ok_or_else(|| format!("{slug}: source coefficient is not a string"))
                .and_then(parse_unsigned)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let runtime_f = cover
        .source_curve()
        .f
        .coefficients()
        .iter()
        .map(|coefficient| {
            cover
                .field()
                .pack(*coefficient)
                .map_err(|error| format!("{slug}: pack runtime source coefficient: {error}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if runtime_f != graph_f {
        return Err(format!(
            "{slug}: exact-basis quadratic runtime source differs from graph cover"
        ));
    }
    Ok(())
}

fn quadratic_runtime_cover(
    model: &checker::Model,
    graph_map: &Value,
    graph_cover: &Value,
    slug: &str,
) -> Result<Result<QuadraticCoverK2, String>, String> {
    let field = match quadratic_field_from_checker(&model.field, slug) {
        QuadraticRuntimeField::Supported(field) => field,
        QuadraticRuntimeField::Unsupported(reason) => return Ok(Err(reason)),
        QuadraticRuntimeField::NotQuadratic => {
            return Ok(Err("extension degree is not two".to_string()))
        }
    };
    if graph_map["record"]["y_v"] != json!(["0x1"])
        || graph_map["record"]["y_0"] != json!([])
        || !graph_map["record"]["target_model_map"].is_null()
    {
        return Err(format!(
            "{slug}: quadratic extension map is not the direct x=u^2+c,y=v family"
        ));
    }
    let shift = graph_shift(graph_map, slug)?;
    let target_a = field
        .unpack(&model.a)
        .map_err(|error| format!("{slug}: unpack target a: {error}"))?;
    let target_b = field
        .unpack(&model.b)
        .map_err(|error| format!("{slug}: unpack target b: {error}"))?;
    let shift = field
        .unpack(&shift)
        .map_err(|error| format!("{slug}: unpack cover shift: {error}"))?;
    let cover = QuadraticCoverK2::try_new(field, target_a, target_b, shift)
        .map_err(|error| format!("{slug}: checked quadratic cover construction: {error}"))?;
    cover
        .validate()
        .map_err(|error| format!("{slug}: checked quadratic cover validation: {error}"))?;
    validate_quadratic_source_polynomial(&cover, graph_cover, slug)?;
    Ok(Ok(cover))
}

fn parse_decimal_coefficient(value: &Value) -> Result<BigUint, String> {
    let encoded = value
        .as_str()
        .map(str::to_owned)
        .unwrap_or_else(|| value.to_string());
    if encoded.is_empty()
        || encoded.starts_with("0x")
        || (encoded.len() > 1 && encoded.starts_with('0'))
        || !encoded.bytes().all(|byte| byte.is_ascii_digit())
    {
        return Err(format!(
            "noncanonical decimal extension-field coefficient `{encoded}`"
        ));
    }
    BigUint::parse_bytes(encoded.as_bytes(), 10)
        .ok_or_else(|| format!("invalid decimal extension-field coefficient `{encoded}`"))
}

fn parse_extension_element(value: &Value, p: &BigUint, degree: usize) -> Result<BigUint, String> {
    let coefficients = value
        .as_array()
        .filter(|coefficients| coefficients.len() == degree)
        .ok_or_else(|| format!("element is not a {degree}-coefficient array"))?;
    let mut packed = BigUint::zero();
    let mut place = BigUint::from(1u32);
    for coefficient in coefficients {
        let coefficient = parse_decimal_coefficient(coefficient)?;
        if &coefficient >= p {
            return Err("coefficient is not canonical".to_string());
        }
        packed += &coefficient * &place;
        place *= p;
    }
    Ok(packed)
}

fn parse_extension_coordinate(
    value: &Value,
    ec1: &str,
    coordinate: &str,
    p: &BigUint,
    degree: usize,
) -> Result<BigUint, BindingFailure> {
    parse_extension_element(value, p, degree).map_err(|reason| {
        BindingFailure::invalid_target_generator(format!(
            "{ec1}: invalid generator {coordinate}: {reason}"
        ))
    })
}

fn validate_extension_generator(
    representation: &Value,
    field: &checker::Field,
    a: &BigUint,
    b: &BigUint,
) -> Result<(BigUint, BigUint), BindingFailure> {
    let (ec1, _) = representation_ids(representation).map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data("exact_identity_join", reason)
    })?;
    let checker::Field::Extension { p, low } = field else {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_binding",
            format!("{ec1}: expected an odd extension field"),
        ));
    };
    if representation["field"]["representation"] != "polynomial"
        || representation["field"]["element_encoding"]
            != "decimal coefficient list [e_0, ..., e_{k-1}] of e_0 + e_1 t + ... + e_{k-1} t^{k-1} modulo the monic modulus"
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_representation",
            format!("{ec1}: unsupported extension-field generator encoding"),
        ));
    }
    let characteristic = parse_decimal_coefficient(&representation["field"]["characteristic"])
        .map_err(|reason| {
            BindingFailure::invalid_named_subgroup_data(
                "target_field_binding",
                format!("{ec1}: invalid representation characteristic: {reason}"),
            )
        })?;
    if &characteristic != p || representation["field"]["degree"].as_u64() != Some(low.len() as u64)
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_binding",
            format!("{ec1}: representation characteristic or degree differs from target field"),
        ));
    }
    let recorded_modulus = representation["field"]["modulus"]
        .as_array()
        .filter(|coefficients| coefficients.len() == low.len() + 1)
        .ok_or_else(|| {
            BindingFailure::invalid_named_subgroup_data(
                "target_field_binding",
                format!("{ec1}: representation lacks the exact monic extension modulus"),
            )
        })?
        .iter()
        .map(parse_decimal_coefficient)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|reason| {
            BindingFailure::invalid_named_subgroup_data(
                "target_field_binding",
                format!("{ec1}: invalid representation modulus: {reason}"),
            )
        })?;
    let mut expected_modulus = low.clone();
    expected_modulus.push(BigUint::from(1u32));
    if recorded_modulus != expected_modulus {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_binding",
            format!("{ec1}: representation modulus differs from exact target basis"),
        ));
    }
    let coefficients = representation["curve"]["coefficients"]
        .as_array()
        .filter(|coefficients| coefficients.len() == 5)
        .ok_or_else(|| {
            BindingFailure::invalid_named_subgroup_data(
                "target_model_binding",
                format!("{ec1}: representation lacks five Weierstrass coefficients"),
            )
        })?
        .iter()
        .enumerate()
        .map(|(index, coefficient)| {
            parse_extension_element(coefficient, p, low.len()).map_err(|reason| {
                BindingFailure::invalid_named_subgroup_data(
                    "target_model_binding",
                    format!("{ec1}: invalid Weierstrass coefficient {index}: {reason}"),
                )
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if representation["curve"]["model"] != "short Weierstrass"
        || coefficients[..3]
            .iter()
            .any(|coefficient| !coefficient.is_zero())
        || &coefficients[3] != a
        || &coefficients[4] != b
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_model_binding",
            format!("{ec1}: representation curve coefficients differ from linked target"),
        ));
    }
    let coordinates = representation["curve"]["generator"]
        .as_array()
        .filter(|coordinates| coordinates.len() == 2)
        .ok_or_else(|| {
            BindingFailure::invalid_target_generator(format!(
                "{ec1}: representation lacks an affine generator pair"
            ))
        })?;
    let x = parse_extension_coordinate(&coordinates[0], ec1, "x", p, low.len())?;
    let y = parse_extension_coordinate(&coordinates[1], ec1, "y", p, low.len())?;
    let x2 = field.mul(&x, &x);
    let rhs = field.add(&field.add(&field.mul(&x2, &x), &field.mul(a, &x)), b);
    if field.mul(&y, &y) != rhs {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator is not on the recorded extension-field target curve"
        )));
    }
    Ok((p.clone(), declared_annihilator(representation, ec1)?))
}

fn parse_quadratic_element(
    value: &Value,
    ec1: &str,
    label: &str,
    field: &QuadraticField,
    generator_coordinate: bool,
) -> Result<QuadraticElement, BindingFailure> {
    let coefficients = value
        .as_array()
        .filter(|coefficients| coefficients.len() == 2)
        .ok_or_else(|| {
            let reason = format!("{ec1}: {label} is not a two-coefficient basis element");
            if generator_coordinate {
                BindingFailure::invalid_target_generator(reason)
            } else {
                BindingFailure::invalid_named_subgroup_data("target_model_binding", reason)
            }
        })?;
    let parsed = coefficients
        .iter()
        .map(parse_decimal_coefficient)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|reason| {
            let reason = format!("{ec1}: invalid {label}: {reason}");
            if generator_coordinate {
                BindingFailure::invalid_target_generator(reason)
            } else {
                BindingFailure::invalid_named_subgroup_data("target_model_binding", reason)
            }
        })?;
    let c0 = parsed[0].to_u64().ok_or_else(|| {
        let reason = format!("{ec1}: {label} coefficient does not fit u64");
        if generator_coordinate {
            BindingFailure::invalid_target_generator(reason)
        } else {
            BindingFailure::invalid_named_subgroup_data("target_model_binding", reason)
        }
    })?;
    let c1 = parsed[1].to_u64().ok_or_else(|| {
        let reason = format!("{ec1}: {label} coefficient does not fit u64");
        if generator_coordinate {
            BindingFailure::invalid_target_generator(reason)
        } else {
            BindingFailure::invalid_named_subgroup_data("target_model_binding", reason)
        }
    })?;
    field.element(c0, c1).map_err(|_| {
        let reason = format!("{ec1}: {label} is not canonical in the recorded basis");
        if generator_coordinate {
            BindingFailure::invalid_target_generator(reason)
        } else {
            BindingFailure::invalid_named_subgroup_data("target_model_binding", reason)
        }
    })
}

fn validate_quadratic_generator(
    representation: &Value,
    cover: &QuadraticCoverK2,
) -> Result<(QuadraticEllipticPointK2, BigUint), BindingFailure> {
    let (ec1, _) = representation_ids(representation).map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data("exact_identity_join", reason)
    })?;
    if representation["field"]["representation"] != "polynomial"
        || representation["field"]["element_encoding"]
            != "decimal coefficient list [e_0, ..., e_{k-1}] of e_0 + e_1 t + ... + e_{k-1} t^{k-1} modulo the monic modulus"
        || representation["field"]["degree"] != 2
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_representation",
            format!("{ec1}: unsupported quadratic-field generator encoding"),
        ));
    }
    let characteristic = parse_model_integer(
        &representation["field"]["characteristic"],
        "representation field characteristic",
    )?;
    if characteristic != BigUint::from(cover.field().characteristic()) {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_binding",
            format!("{ec1}: representation characteristic differs from target field"),
        ));
    }
    let modulus = representation["field"]["modulus"]
        .as_array()
        .filter(|coefficients| coefficients.len() == 3)
        .ok_or_else(|| {
            BindingFailure::invalid_named_subgroup_data(
                "target_field_binding",
                format!("{ec1}: representation lacks a monic quadratic modulus"),
            )
        })?
        .iter()
        .map(parse_decimal_coefficient)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|reason| {
            BindingFailure::invalid_named_subgroup_data(
                "target_field_binding",
                format!("{ec1}: invalid quadratic modulus: {reason}"),
            )
        })?;
    let [m0, m1] = cover.field().modulus_low();
    if modulus != vec![BigUint::from(m0), BigUint::from(m1), BigUint::from(1u32)] {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_binding",
            format!("{ec1}: representation modulus differs from exact target basis"),
        ));
    }

    let coefficients = representation["curve"]["coefficients"]
        .as_array()
        .filter(|coefficients| coefficients.len() == 5)
        .ok_or_else(|| {
            BindingFailure::invalid_named_subgroup_data(
                "target_model_binding",
                format!("{ec1}: representation lacks five Weierstrass coefficients"),
            )
        })?
        .iter()
        .enumerate()
        .map(|(index, coefficient)| {
            parse_quadratic_element(
                coefficient,
                ec1,
                &format!("Weierstrass coefficient {index}"),
                cover.field(),
                false,
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    if representation["curve"]["model"] != "short Weierstrass"
        || coefficients[..3]
            .iter()
            .any(|coefficient| *coefficient != cover.field().zero())
        || coefficients[3] != cover.target_a()
        || coefficients[4] != cover.target_b()
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_model_binding",
            format!("{ec1}: representation curve coefficients differ from linked target"),
        ));
    }

    let coordinates = representation["curve"]["generator"]
        .as_array()
        .filter(|coordinates| coordinates.len() == 2)
        .ok_or_else(|| {
            BindingFailure::invalid_target_generator(format!(
                "{ec1}: representation lacks an affine generator pair"
            ))
        })?;
    let generator = QuadraticEllipticPointK2::Affine {
        x: parse_quadratic_element(&coordinates[0], ec1, "generator x", cover.field(), true)?,
        y: parse_quadratic_element(&coordinates[1], ec1, "generator y", cover.field(), true)?,
    };
    cover.validate_target_point(&generator).map_err(|error| {
        BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator is not on the recorded quadratic target: {error}"
        ))
    })?;
    Ok((generator, declared_annihilator(representation, ec1)?))
}

fn backend_independent_checks(
    annihilator_action_checked: bool,
    exact_order_established: bool,
) -> Value {
    json!({
        "exact_identity_join": true,
        "field_and_model_binding": true,
        "generator_encoding_canonical": true,
        "generator_on_linked_target": true,
        "generator_nonidentity": true,
        "subgroup_order_encoding_canonical_nonzero": true,
        "annihilator_action_checked": annihilator_action_checked,
        "exact_order_established": exact_order_established,
    })
}

fn direct_generator(
    representation: &Value,
    p: &BigUint,
    a: &BigUint,
    b: &BigUint,
) -> Result<(PrimeEllipticPointP, BigUint), BindingFailure> {
    let (ec1, _) = representation_ids(representation).map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data("exact_identity_join", reason)
    })?;
    if representation["field"]["representation"] != "prime"
        || representation["field"]["degree"] != 1
        || representation["field"]["element_encoding"] != "hex integer modulo the characteristic"
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_representation",
            format!("{ec1}: unsupported direct-prime generator encoding"),
        ));
    }
    let characteristic = parse_unsigned(&representation["field"]["characteristic"].to_string())
        .map_err(|reason| {
            BindingFailure::invalid_named_subgroup_data(
                "target_field_binding",
                format!("{ec1}: invalid field characteristic: {reason}"),
            )
        })?;
    if &characteristic != p {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_field_binding",
            format!("{ec1}: representation characteristic differs from target field"),
        ));
    }
    let coefficients = representation["curve"]["coefficients"]
        .as_array()
        .filter(|coefficients| coefficients.len() == 5)
        .ok_or_else(|| {
            BindingFailure::invalid_named_subgroup_data(
                "target_model_binding",
                format!("{ec1}: representation lacks five Weierstrass coefficients"),
            )
        })?;
    let coefficients = coefficients
        .iter()
        .map(|coefficient| parse_unsigned(&coefficient.to_string()))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|reason| {
            BindingFailure::invalid_named_subgroup_data(
                "target_model_binding",
                format!("{ec1}: invalid Weierstrass coefficient: {reason}"),
            )
        })?;
    if representation["curve"]["model"] != "short Weierstrass"
        || coefficients[..3]
            .iter()
            .any(|coefficient| !coefficient.is_zero())
        || &coefficients[3] != a
        || &coefficients[4] != b
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "target_model_binding",
            format!("{ec1}: representation curve coefficients differ from the linked target model"),
        ));
    }
    let coordinates = representation["curve"]["generator"]
        .as_array()
        .filter(|coordinates| coordinates.len() == 2)
        .ok_or_else(|| {
            BindingFailure::invalid_target_generator(format!(
                "{ec1}: representation lacks an affine generator pair"
            ))
        })?;
    let x = parse_hex_coordinate(&coordinates[0], ec1, "x")?;
    let y = parse_hex_coordinate(&coordinates[1], ec1, "y")?;
    if &x >= p || &y >= p {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator coordinate is not canonical"
        )));
    }
    let rhs = ((&x * &x % p) * &x + a * &x + b) % p;
    if &y * &y % p != rhs {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator is not on the recorded target curve"
        )));
    }
    let annihilator = declared_annihilator(representation, ec1)?;
    Ok((PrimeEllipticPointP::Affine { x, y }, annihilator))
}

fn failed_record(representation: &Value, failure: &BindingFailure) -> Result<Value, String> {
    let (ec1, curve_uid) = representation_ids(representation)?;
    Ok(json!({
        "status": failure.status,
        "claim_scope": "named_generated_subgroup_only",
        "ec1": ec1,
        "curve_uid": curve_uid,
        "reason": failure.reason,
        "failures": [{"obligation": failure.obligation, "reason": failure.reason}],
    }))
}

fn unsupported_record(
    representation: &Value,
    status: &str,
    reason: &str,
    p: Option<&BigUint>,
    annihilator: Option<&BigUint>,
    checks: Value,
) -> Result<Value, String> {
    let (ec1, curve_uid) = representation_ids(representation)?;
    Ok(json!({
        "status": status,
        "claim_scope": "named_generated_subgroup_only",
        "ec1": ec1,
        "curve_uid": curve_uid,
        "reason": reason,
        "field_primality": p.map(prime_proof_evidence),
        "annihilator_primality": annihilator.map(prime_proof_evidence),
        "backend_independent_checks": checks,
        "failures": [],
    }))
}

fn unsupported_nonprime_order_record(
    representation: &Value,
    p: &BigUint,
    annihilator: &BigUint,
) -> Result<Value, String> {
    unsupported_record(
        representation,
        "unsupported_nonprime_named_subgroup_order",
        "the declared subgroup order is composite and lies outside the exact-prime-order certificate family; this is not a claim that the declared subgroup or transfer does not exist",
        Some(p),
        Some(annihilator),
        backend_independent_checks(false, false),
    )
}

fn supported_quadratic_record(
    cover: &QuadraticCoverK2,
    representation: &Value,
    generator: &QuadraticEllipticPointK2,
    annihilator: &BigUint,
) -> Result<Value, BindingFailure> {
    let (ec1, curve_uid) = representation_ids(representation).map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data("exact_identity_join", reason)
    })?;
    cover.validate().map_err(|error| {
        BindingFailure::transfer_arithmetic(
            "quadratic_cover_validation",
            format!("{ec1}: exact-basis quadratic cover validation: {error}"),
        )
    })?;
    cover.validate_target_point(generator).map_err(|error| {
        BindingFailure::invalid_target_generator(format!(
            "{ec1}: runtime quadratic target validation: {error}"
        ))
    })?;
    if *generator == QuadraticEllipticPointK2::Infinity {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator is the target identity"
        )));
    }
    let characteristic = BigUint::from(cover.field().characteristic());
    if !proved(prime_proof_status(&characteristic)) || !proved(prime_proof_status(annihilator)) {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "deterministic_primality",
            format!(
                "{ec1}: quadratic supported record requires proved prime characteristic and annihilator"
            ),
        ));
    }
    if cover
        .checked_target_scalar_mul(generator, annihilator)
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "annihilator_kills_target_generator",
                format!("{ec1}: quadratic target scalar multiplication: {error}"),
            )
        })?
        != QuadraticEllipticPointK2::Infinity
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "annihilator_kills_target_generator",
            format!("{ec1}: annihilator does not kill the quadratic target generator"),
        ));
    }
    if !annihilator.bit(0) {
        return Err(BindingFailure::unsupported_kernel_intersection(format!(
            "{ec1}: exact-order subgroup is not coprime to map degree two"
        )));
    }
    let composition = cover
        .pull_push_composition_certificate(generator)
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "pull_push_composition",
                format!("{ec1}: quadratic pull-push certificate: {error}"),
            )
        })?;
    if !composition.identity_holds {
        return Err(BindingFailure::transfer_arithmetic(
            "pull_push_composition",
            format!("{ec1}: quadratic pull-push composition identity failed"),
        ));
    }
    if composition.pullback.is_identity() {
        return Err(BindingFailure::transfer_arithmetic(
            "pullback_nonidentity",
            format!("{ec1}: nonidentity quadratic generator has identity pullback"),
        ));
    }
    if !composition
        .pullback
        .checked_scalar_mul(annihilator, cover.source_curve())
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "annihilator_kills_pullback",
                format!("{ec1}: quadratic pullback scalar multiplication: {error}"),
            )
        })?
        .is_identity()
    {
        return Err(BindingFailure::transfer_arithmetic(
            "annihilator_kills_pullback",
            format!("{ec1}: annihilator does not kill the quadratic pullback"),
        ));
    }
    let degree_inverse = match cover
        .subgroup_transfer_status(annihilator)
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "kernel_intersection",
                format!("{ec1}: quadratic subgroup classification: {error}"),
            )
        })? {
        QuadraticSubgroupTransferStatusK2::InjectiveIfExactSubgroupOrder {
            degree_inverse_mod_order,
            ..
        } => degree_inverse_mod_order,
        QuadraticSubgroupTransferStatusK2::KernelIntersectionUnresolved {
            common_factor, ..
        } => {
            return Err(BindingFailure::unsupported_kernel_intersection(format!(
                "{ec1}: quadratic map-degree kernel intersection remains unresolved (gcd={common_factor})"
            )));
        }
    };
    let recovered = cover
        .checked_target_scalar_mul(&composition.pushforward, &degree_inverse)
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "degree_inverse_recovery",
                format!("{ec1}: quadratic inverse-degree recovery: {error}"),
            )
        })?;
    if &recovered != generator {
        return Err(BindingFailure::transfer_arithmetic(
            "degree_inverse_recovery",
            format!("{ec1}: quadratic inverse-degree recovery did not recover generator"),
        ));
    }
    let fiber_kind = match generator {
        QuadraticEllipticPointK2::Affine { x, .. } if *x == cover.shift() => {
            "ramified_repeated_support"
        }
        _ => "ordinary_degree_two_fiber",
    };
    let [modulus_constant, modulus_linear] = cover.field().modulus_low();
    Ok(json!({
        "status": "supported_on_named_generated_subgroup",
        "claim_scope": "named_generated_subgroup_of_exact_prime_order",
        "ec1": ec1,
        "curve_uid": curve_uid,
        "generator": quadratic_point_json(generator),
        "annihilator": annihilator.to_str_radix(10),
        "map_degree": 2,
        "gcd_degree_annihilator": 1,
        "degree_inverse_mod_annihilator": degree_inverse.to_str_radix(10),
        "fiber_kind": fiber_kind,
        "pullback_witness": quadratic_divisor_json(&composition.pullback),
        "typed_pushforward": quadratic_point_json(&composition.pushforward),
        "twice_generator": quadratic_point_json(&composition.twice_input),
        "recovered_generator": quadratic_point_json(&recovered),
        "field": {
            "kind": "exact_polynomial_basis_quadratic_extension",
            "characteristic": cover.field().characteristic().to_string(),
            "degree": 2,
            "modulus_low": [
                modulus_constant.to_string(),
                modulus_linear.to_string(),
            ],
            "basis": ["1", "t"],
        },
        "field_primality": prime_proof_evidence(&characteristic),
        "exact_order_evidence": {
            "annihilator_primality": prime_proof_evidence(annihilator),
            "generated_subgroup_cardinality": {
                "status": "proved",
                "argument": "prime annihilator plus checked nonidentity and annihilation",
            },
        },
        "checks": {
            "source_cover_reconstructed_and_valid": true,
            "exact_recorded_quadratic_basis_retained": true,
            "target_generator_on_curve": true,
            "target_generator_nonidentity": true,
            "target_generator_coordinates_canonical": true,
            "annihilator_kills_target_generator": true,
            "annihilator_is_prime_and_exact_order": true,
            "pullback_valid": true,
            "pullback_nonidentity": true,
            "annihilator_kills_pullback": true,
            "pushforward_valid": true,
            "pull_push_equals_degree_times_generator": composition.identity_holds,
            "degree_inverse_recovers_generator": true,
        },
        "proof_reference": PROOF_ARTIFACT_ID,
        "failures": [],
    }))
}

fn supported_direct_record(
    cover: &PrimeQuadraticCoverP,
    representation: &Value,
    generator: &PrimeEllipticPointP,
    annihilator: &BigUint,
) -> Result<Value, BindingFailure> {
    let (ec1, curve_uid) = representation_ids(representation).map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data("exact_identity_join", reason)
    })?;
    if cover
        .checked_target_scalar_mul(generator, annihilator)
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "annihilator_kills_target_generator",
                format!("{ec1}: target scalar multiplication: {error}"),
            )
        })?
        != PrimeEllipticPointP::Infinity
    {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "annihilator_kills_target_generator",
            format!("{ec1}: annihilator does not kill the target generator"),
        ));
    }
    if !annihilator.bit(0) {
        return Err(BindingFailure::unsupported_kernel_intersection(format!(
            "{ec1}: exact-order subgroup is not coprime to map degree two"
        )));
    }
    let composition = cover
        .pull_push_composition_certificate(generator)
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "pull_push_composition",
                format!("{ec1}: pull-push certificate: {error}"),
            )
        })?;
    if !composition.identity_holds {
        return Err(BindingFailure::transfer_arithmetic(
            "pull_push_composition",
            format!("{ec1}: pull-push composition identity failed"),
        ));
    }
    if composition.pullback.is_identity() {
        return Err(BindingFailure::transfer_arithmetic(
            "pullback_nonidentity",
            format!("{ec1}: nonidentity generator has identity pullback"),
        ));
    }
    if !composition
        .pullback
        .checked_scalar_mul(annihilator, cover.source_curve())
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "annihilator_kills_pullback",
                format!("{ec1}: pullback scalar multiplication: {error}"),
            )
        })?
        .is_identity()
    {
        return Err(BindingFailure::transfer_arithmetic(
            "annihilator_kills_pullback",
            format!("{ec1}: annihilator does not kill the pullback"),
        ));
    }
    let degree_inverse = match cover
        .subgroup_transfer_status(annihilator)
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "kernel_intersection",
                format!("{ec1}: subgroup classification: {error}"),
            )
        })? {
        PrimeSubgroupTransferStatus::InjectiveIfExactSubgroupOrder {
            degree_inverse_mod_order,
            ..
        } => degree_inverse_mod_order,
        PrimeSubgroupTransferStatus::KernelIntersectionUnresolved { common_factor, .. } => {
            return Err(BindingFailure::unsupported_kernel_intersection(format!(
                "{ec1}: map-degree kernel intersection remains unresolved (gcd={common_factor})"
            )));
        }
    };
    let recovered = cover
        .checked_target_scalar_mul(&composition.pushforward, &degree_inverse)
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "degree_inverse_recovery",
                format!("{ec1}: inverse-degree recovery: {error}"),
            )
        })?;
    if &recovered != generator {
        return Err(BindingFailure::transfer_arithmetic(
            "degree_inverse_recovery",
            format!("{ec1}: inverse-degree recovery did not recover generator"),
        ));
    }
    let branch = match generator {
        PrimeEllipticPointP::Affine { x, .. } if x == cover.shift() => "ramified_repeated_support",
        _ => "ordinary_degree_two_fiber",
    };
    Ok(json!({
        "status": "supported_on_named_generated_subgroup",
        "claim_scope": "named_generated_subgroup_of_exact_prime_order",
        "ec1": ec1,
        "curve_uid": curve_uid,
        "generator": point_json(generator),
        "annihilator": annihilator.to_str_radix(10),
        "map_degree": 2,
        "gcd_degree_annihilator": 1,
        "degree_inverse_mod_annihilator": degree_inverse.to_str_radix(10),
        "fiber_kind": branch,
        "pullback_witness": divisor_json(&composition.pullback),
        "typed_pushforward": point_json(&composition.pushforward),
        "twice_generator": point_json(&composition.twice_input),
        "recovered_generator": point_json(&recovered),
        "field_primality": prime_proof_evidence(cover.modulus()),
        "exact_order_evidence": {
            "annihilator_primality": prime_proof_evidence(annihilator),
            "generated_subgroup_cardinality": {
                "status": "proved",
                "argument": "prime annihilator plus checked nonidentity and annihilation",
            },
        },
        "checks": {
            "source_cover_reconstructed_and_valid": true,
            "target_generator_on_curve": true,
            "target_generator_nonidentity": true,
            "target_generator_coordinates_canonical": true,
            "annihilator_kills_target_generator": true,
            "annihilator_is_prime_and_exact_order": true,
            "pullback_valid": true,
            "pullback_nonidentity": true,
            "annihilator_kills_pullback": true,
            "pushforward_valid": true,
            "pull_push_equals_degree_times_generator": composition.identity_holds,
            "degree_inverse_recovers_generator": true,
        },
        "proof_reference": PROOF_ARTIFACT_ID,
        "failures": [],
    }))
}

fn supported_normalized_record(
    cover: &NormalizedPrimeCover,
    representation: &Value,
    generator: &NormalizedPrimeGenerator,
    annihilator: &BigUint,
) -> Result<Value, BindingFailure> {
    let (ec1, curve_uid) = representation_ids(representation).map_err(|reason| {
        BindingFailure::invalid_named_subgroup_data("exact_identity_join", reason)
    })?;
    cover.validate().map_err(|reason| {
        BindingFailure::transfer_arithmetic(
            "normalized_cover_validation",
            format!("{ec1}: composed normalized cover validation: {reason}"),
        )
    })?;
    cover.validate_generator(generator).map_err(|reason| {
        BindingFailure::invalid_target_generator(format!(
            "{ec1}: runtime normalized target validation: {reason}"
        ))
    })?;
    if cover.is_identity(generator).map_err(|reason| {
        BindingFailure::transfer_arithmetic(
            "target_generator_membership",
            format!("{ec1}: normalized target identity comparison: {reason}"),
        )
    })? {
        return Err(BindingFailure::invalid_target_generator(format!(
            "{ec1}: generator is the target identity"
        )));
    }
    if !proved(prime_proof_status(cover.modulus())) || !proved(prime_proof_status(annihilator)) {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "deterministic_primality",
            format!(
                "{ec1}: normalized supported record requires proved prime field and annihilator"
            ),
        ));
    }
    let annihilator_multiple =
        cover
            .checked_scalar_mul(generator, annihilator)
            .map_err(|reason| {
                BindingFailure::transfer_arithmetic(
                    "annihilator_kills_target_generator",
                    format!("{ec1}: normalized target scalar multiplication: {reason}"),
                )
            })?;
    if !cover.is_identity(&annihilator_multiple).map_err(|reason| {
        BindingFailure::transfer_arithmetic(
            "annihilator_kills_target_generator",
            format!("{ec1}: normalized target identity comparison: {reason}"),
        )
    })? {
        return Err(BindingFailure::invalid_named_subgroup_data(
            "annihilator_kills_target_generator",
            format!("{ec1}: annihilator does not kill the normalized target generator"),
        ));
    }
    if !annihilator.bit(0) {
        return Err(BindingFailure::unsupported_kernel_intersection(format!(
            "{ec1}: exact-order subgroup is not coprime to map degree two"
        )));
    }
    let composition = cover
        .pull_push_composition_certificate(generator)
        .map_err(|reason| {
            BindingFailure::transfer_arithmetic(
                "pull_push_composition",
                format!("{ec1}: normalized pull-push certificate: {reason}"),
            )
        })?;
    if !composition.identity_holds {
        return Err(BindingFailure::transfer_arithmetic(
            "pull_push_composition",
            format!("{ec1}: normalized pull-push composition identity failed"),
        ));
    }
    if composition.pullback.is_identity() {
        return Err(BindingFailure::transfer_arithmetic(
            "pullback_nonidentity",
            format!("{ec1}: nonidentity normalized generator has identity pullback"),
        ));
    }
    if !composition
        .pullback
        .checked_scalar_mul(annihilator, cover.source_curve())
        .map_err(|error| {
            BindingFailure::transfer_arithmetic(
                "annihilator_kills_pullback",
                format!("{ec1}: normalized pullback scalar multiplication: {error}"),
            )
        })?
        .is_identity()
    {
        return Err(BindingFailure::transfer_arithmetic(
            "annihilator_kills_pullback",
            format!("{ec1}: annihilator does not kill the normalized pullback"),
        ));
    }
    let degree_inverse = match cover
        .subgroup_transfer_status(annihilator)
        .map_err(|reason| {
            BindingFailure::transfer_arithmetic(
                "kernel_intersection",
                format!("{ec1}: normalized subgroup classification: {reason}"),
            )
        })? {
        PrimeSubgroupTransferStatus::InjectiveIfExactSubgroupOrder {
            degree_inverse_mod_order,
            ..
        } => degree_inverse_mod_order,
        PrimeSubgroupTransferStatus::KernelIntersectionUnresolved { common_factor, .. } => {
            return Err(BindingFailure::unsupported_kernel_intersection(format!(
                "{ec1}: normalized map-degree kernel intersection remains unresolved (gcd={common_factor})"
            )));
        }
    };
    let recovered = cover
        .checked_scalar_mul(&composition.pushforward, &degree_inverse)
        .map_err(|reason| {
            BindingFailure::transfer_arithmetic(
                "degree_inverse_recovery",
                format!("{ec1}: normalized inverse-degree recovery: {reason}"),
            )
        })?;
    if !cover
        .projectively_equal(&recovered, generator)
        .map_err(|reason| {
            BindingFailure::transfer_arithmetic(
                "degree_inverse_recovery",
                format!("{ec1}: normalized recovery comparison: {reason}"),
            )
        })?
    {
        return Err(BindingFailure::transfer_arithmetic(
            "degree_inverse_recovery",
            format!("{ec1}: inverse-degree recovery did not recover normalized generator"),
        ));
    }
    let short_generator = cover.to_short(generator).map_err(|reason| {
        BindingFailure::transfer_arithmetic(
            "normalized_coordinate_isomorphism",
            format!("{ec1}: normalized-to-short coordinate isomorphism: {reason}"),
        )
    })?;
    let branch = match &short_generator {
        PrimeEllipticPointP::Affine { x, .. } if x == cover.shift() => "ramified_repeated_support",
        _ => "ordinary_degree_two_fiber",
    };
    Ok(json!({
        "status": "supported_on_named_generated_subgroup",
        "claim_scope": "named_generated_subgroup_of_exact_prime_order",
        "ec1": ec1,
        "curve_uid": curve_uid,
        "target_coordinate_model": cover.model_name(),
        "generator": normalized_point_json(generator),
        "normalized_short_generator": point_json(&short_generator),
        "annihilator": annihilator.to_str_radix(10),
        "coordinate_isomorphism": {
            "degree": 1,
            "field": format!("fp-{}", cover.modulus()),
            "status": "branch_complete_implementation_with_named_generator_roundtrip_checked",
            "distinct_from_degree_two_cover": true,
        },
        "map_degree": 2,
        "gcd_degree_annihilator": 1,
        "degree_inverse_mod_annihilator": degree_inverse.to_str_radix(10),
        "fiber_kind": branch,
        "pullback_witness": divisor_json(&composition.pullback),
        "typed_pushforward": normalized_point_json(&composition.pushforward),
        "twice_generator": normalized_point_json(&composition.twice_input),
        "recovered_generator": normalized_point_json(&recovered),
        "field_primality": prime_proof_evidence(cover.modulus()),
        "exact_order_evidence": {
            "annihilator_primality": prime_proof_evidence(annihilator),
            "generated_subgroup_cardinality": {
                "status": "proved",
                "argument": "prime annihilator plus checked nonidentity and annihilation",
            },
        },
        "checks": {
            "source_cover_reconstructed_and_valid": true,
            "target_generator_on_curve": true,
            "target_generator_nonidentity": true,
            "target_generator_coordinates_canonical": true,
            "annihilator_kills_target_generator": true,
            "annihilator_is_prime_and_exact_order": true,
            "coordinate_isomorphism_degree_one": true,
            "pullback_valid": true,
            "pullback_nonidentity": true,
            "annihilator_kills_pullback": true,
            "pushforward_valid": true,
            "pull_push_equals_degree_times_generator": composition.identity_holds,
            "degree_inverse_recovers_generator": true,
            "recovery_compared_in_original_coordinates": true,
        },
        "proof_reference": PROOF_ARTIFACT_ID,
        "failures": [],
    }))
}

fn graph_shift(map: &Value, slug: &str) -> Result<BigUint, String> {
    let x = map["record"]["x"]
        .as_array()
        .filter(|x| x.len() == 3)
        .ok_or_else(|| format!("{slug}: short-model map x polynomial is not quadratic"))?;
    if x[1] != "0x0" || x[2] != "0x1" {
        return Err(format!("{slug}: short-model map is not x=u^2+c"));
    }
    x[0].as_str()
        .ok_or_else(|| format!("{slug}: short-model map shift is not a string"))
        .and_then(parse_unsigned)
}

fn membership_digest(lines: &BTreeSet<String>) -> String {
    let mut bytes = Vec::new();
    for line in lines {
        bytes.extend_from_slice(line.as_bytes());
        bytes.push(b'\n');
    }
    checker::digest(&bytes)
}

fn binding_membership_line(map_uid: &str, representation: &Value) -> Result<String, String> {
    let (ec1, curve_uid) = representation_ids(representation)?;
    Ok(format!("{map_uid}\t{ec1}\t{curve_uid}"))
}

fn direct_map_status(
    field_status: PrimeProofStatus,
    named_subgroup_count: usize,
    every_named_subgroup_supported: bool,
    has_invalid_data: bool,
    has_transfer_failures: bool,
) -> &'static str {
    if field_status == PrimeProofStatus::Composite {
        "failed_invalid_map_field_data"
    } else if has_transfer_failures {
        "failed_transfer_arithmetic"
    } else if has_invalid_data {
        "failed_invalid_named_subgroup_data"
    } else if proved(field_status) {
        if named_subgroup_count == 0 {
            "supported_map_no_named_subgroup"
        } else if every_named_subgroup_supported {
            "supported_map_all_named_subgroups"
        } else {
            "supported_map_with_unsupported_named_subgroups"
        }
    } else {
        "unsupported_without_primality_certificate"
    }
}

fn validate_graph_link(
    row: &Value,
    graph_maps: &serde_json::Map<String, Value>,
    graph_covers: &serde_json::Map<String, Value>,
) -> Result<(String, String, String), String> {
    let slug = row["icv1_identity"]["slug"]
        .as_str()
        .ok_or_else(|| "odd graph row lacks an ICV1 slug".to_string())?;
    let model_json = row["model_json"]
        .as_str()
        .ok_or_else(|| format!("{slug}: graph row lacks model_json"))?;
    let model_sha256 = checker::digest(model_json.as_bytes());
    if row["model_sha256"] != model_sha256 {
        return Err(format!("{slug}: model digest mismatch"));
    }
    let link = row["cover_links"]
        .as_array()
        .filter(|links| links.len() == 1)
        .and_then(|links| links.first())
        .ok_or_else(|| format!("{slug}: odd row must have exactly one cover link"))?;
    let cover_uid = link["cover_uid"]
        .as_str()
        .ok_or_else(|| format!("{slug}: cover link lacks cover_uid"))?;
    let map_uid = link["map_uid"]
        .as_str()
        .ok_or_else(|| format!("{slug}: cover link lacks map_uid"))?;
    let map = graph_maps
        .get(map_uid)
        .ok_or_else(|| format!("{slug}: graph lacks linked map {map_uid}"))?;
    if !graph_covers.contains_key(cover_uid)
        || map["record"]["source_cover_uid"] != cover_uid
        || map["record"]["target_model_sha256"] != model_sha256
        || map["record"]["degree"] != 2
    {
        return Err(format!("{slug}: linked cover/map record is inconsistent"));
    }
    Ok((model_sha256, cover_uid.to_owned(), map_uid.to_owned()))
}

fn odd_transfer_catalog(
    registry_bytes: &[u8],
    graph_bytes: &[u8],
    producer_commit: &str,
    rustc_version: &str,
    build_provenance_source: &str,
) -> Result<(Value, bool), String> {
    validate_git_commit(producer_commit)?;
    if rustc_version.trim().is_empty() {
        return Err("rustc_version must not be empty".into());
    }
    validate_build_provenance_source(build_provenance_source)?;
    let registry: Value = serde_json::from_slice(registry_bytes)
        .map_err(|error| format!("parse registry: {error}"))?;
    let geometry = checker::catalog(registry_bytes)?;
    let graph: Value = serde_json::from_slice(graph_bytes)
        .map_err(|error| format!("parse cover graph: {error}"))?;
    if graph["schema_version"] != "curve-cover-graph/v1"
        || graph["registry_sha256"] != geometry["registry_sha256"]
    {
        return Err("registry and cover graph schema/digest do not match".into());
    }
    let expected_graph = links::graph(&registry, &geometry)
        .map_err(|error| format!("rebuild cover graph: {error}"))?;
    if graph != expected_graph {
        return Err("cover graph is not the exact deterministic registry graph".into());
    }
    drop(expected_graph);
    drop(geometry);
    drop(registry);
    let graph_maps = graph["maps"]
        .as_object()
        .ok_or_else(|| "cover graph lacks a map object".to_string())?;
    let graph_covers = graph["covers"]
        .as_object()
        .ok_or_else(|| "cover graph lacks a cover object".to_string())?;
    let rows = graph["curves"]
        .as_array()
        .ok_or_else(|| "cover graph lacks a curves array".to_string())?;

    let mut records = Vec::new();
    let mut map_uids = BTreeSet::new();
    let mut binding_membership = BTreeSet::new();
    let mut supported_membership = BTreeSet::new();
    let mut supported_prime_field_membership = BTreeSet::new();
    let mut unsupported_or_failed_direct_membership = BTreeSet::new();
    let mut unsupported_primality_membership = BTreeSet::new();
    let mut unsupported_nonprime_order_membership = BTreeSet::new();
    let mut unsupported_kernel_membership = BTreeSet::new();
    let unsupported_normalized_membership = BTreeSet::new();
    let mut supported_quadratic_extension_membership = BTreeSet::new();
    let mut unsupported_extension_membership = BTreeSet::new();
    let mut unsupported_higher_extension_membership = BTreeSet::new();
    let mut unsupported_quadratic_backend_membership = BTreeSet::new();
    let mut failed_invalid_membership = BTreeSet::new();
    let mut failed_transfer_membership = BTreeSet::new();
    let mut direct_maps = 0usize;
    let mut normalized_maps = 0usize;
    let mut extension_maps = 0usize;
    let mut quadratic_extension_maps = 0usize;
    let mut unsupported_higher_extension_maps = 0usize;
    let mut maps_with_named_subgroups = 0usize;
    let mut supported = 0usize;
    let mut unsupported_primality = 0usize;
    let mut unsupported_direct_primality = 0usize;
    let mut unsupported_nonprime_order = 0usize;
    let mut unsupported_direct_nonprime_order = 0usize;
    let mut unsupported_kernel_intersection = 0usize;
    let mut unsupported_direct_kernel_intersection = 0usize;
    let unsupported_normalized = 0usize;
    let mut unsupported_extension = 0usize;
    let mut unsupported_higher_extension = 0usize;
    let mut unsupported_quadratic_backend = 0usize;
    let mut failed_invalid_target_generator = 0usize;
    let mut failed_invalid_named_subgroup_data = 0usize;
    let mut failed_direct_invalid_data = 0usize;
    let mut failed_transfer_arithmetic = 0usize;
    let mut failed_direct_transfer_arithmetic = 0usize;
    let mut ramified_supported = 0usize;
    let mut ordinary_supported = 0usize;

    for row in rows {
        let model_json = row["model_json"]
            .as_str()
            .ok_or_else(|| "cover graph row lacks model_json".to_string())?;
        let model_value: Value = serde_json::from_str(model_json)
            .map_err(|error| format!("parse graph model: {error}"))?;
        if model_value["form"] == "y^2+xy=x^3+a*x^2+b" {
            continue;
        }
        let (model_sha256, cover_uid, map_uid) =
            validate_graph_link(row, graph_maps, graph_covers)?;
        let slug = row["icv1_identity"]["slug"]
            .as_str()
            .expect("validated ICV1 slug");
        if !map_uids.insert(map_uid.clone()) {
            return Err(format!("{slug}: duplicate odd map UID {map_uid}"));
        }
        let model = checker::model(&model_value).map_err(|error| match error {
            checker::ModelError::Unsupported(reason) | checker::ModelError::Invalid(reason) => {
                format!("{slug}: {reason}")
            }
        })?;
        let representations = row["representations"]
            .as_array()
            .ok_or_else(|| format!("{slug}: representations is not an array"))?;
        if !representations.is_empty() {
            maps_with_named_subgroups += 1;
        }
        for representation in representations {
            let (ec1, _) = representation_ids(representation)?;
            if representation["subgroup_transport"]["status"] != "not_tested"
                || !representation["subgroup_transport"]["evidence_ref"].is_null()
            {
                return Err(format!(
                    "{ec1}: historical graph subgroup_transport must remain not_tested/null"
                ));
            }
            if !binding_membership.insert(binding_membership_line(&map_uid, representation)?) {
                return Err(format!("duplicate odd binding tuple for {ec1}"));
            }
        }

        let graph_map = &graph_maps[&map_uid];
        let family;
        #[allow(clippy::needless_late_init)]
        let map_status;
        let mut named_subgroups = Vec::new();
        let mut failures = Vec::new();
        match &model.field {
            checker::Field::Extension { p, low } => {
                family = "odd_extension_quadratic_pullback_v1";
                extension_maps += 1;
                let field_status = prime_proof_status(p);
                if field_status == PrimeProofStatus::Composite {
                    failures.push(json!({
                        "obligation": "deterministic_primality",
                        "reason": "field characteristic is composite",
                    }));
                }
                if low.len() == 2 {
                    quadratic_extension_maps += 1;
                    let runtime_cover = quadratic_runtime_cover(
                        &model,
                        graph_map,
                        &graph_covers[&cover_uid],
                        slug,
                    )?;
                    match runtime_cover {
                        Ok(runtime_cover) => {
                            for representation in representations {
                                let membership = binding_membership_line(&map_uid, representation)?;
                                match validate_quadratic_generator(representation, &runtime_cover) {
                                    Ok((generator, annihilator)) => {
                                        let order_status = prime_proof_status(&annihilator);
                                        if field_status == PrimeProofStatus::Composite {
                                            let failure = BindingFailure::composite_field();
                                            failed_invalid_membership.insert(membership);
                                            named_subgroups
                                                .push(failed_record(representation, &failure)?);
                                            failures.push(json!({
                                                "obligation": failure.obligation,
                                                "ec1": representation["ec1"],
                                                "reason": failure.reason,
                                            }));
                                            failed_invalid_named_subgroup_data += 1;
                                        } else if order_status == PrimeProofStatus::Composite {
                                            unsupported_nonprime_order_membership
                                                .insert(membership);
                                            named_subgroups.push(
                                                unsupported_nonprime_order_record(
                                                    representation,
                                                    p,
                                                    &annihilator,
                                                )?,
                                            );
                                            unsupported_nonprime_order += 1;
                                        } else if !proved(field_status) || !proved(order_status) {
                                            unsupported_primality_membership.insert(membership);
                                            named_subgroups.push(unsupported_record(
                                        representation,
                                        "unsupported_without_primality_certificate",
                                        "the exact-basis quadratic extension transfer path is implemented, but the field characteristic or annihilator is outside the accepted deterministic proof range",
                                        Some(p),
                                        Some(&annihilator),
                                        backend_independent_checks(false, false),
                                    )?);
                                            unsupported_primality += 1;
                                        } else {
                                            match supported_quadratic_record(
                                                &runtime_cover,
                                                representation,
                                                &generator,
                                                &annihilator,
                                            ) {
                                                Ok(record) => {
                                                    supported_membership.insert(membership.clone());
                                                    supported_quadratic_extension_membership
                                                        .insert(membership);
                                                    if record["fiber_kind"]
                                                        == "ramified_repeated_support"
                                                    {
                                                        ramified_supported += 1;
                                                    } else {
                                                        ordinary_supported += 1;
                                                    }
                                                    supported += 1;
                                                    named_subgroups.push(record);
                                                }
                                                Err(failure)
                                                    if failure.status
                                                        == "unsupported_kernel_intersection" =>
                                                {
                                                    unsupported_kernel_membership
                                                        .insert(membership);
                                                    named_subgroups.push(unsupported_record(
                                                        representation,
                                                        failure.status,
                                                        &failure.reason,
                                                        Some(p),
                                                        Some(&annihilator),
                                                        backend_independent_checks(true, true),
                                                    )?);
                                                    unsupported_kernel_intersection += 1;
                                                }
                                                Err(failure) => {
                                                    if failure.status
                                                        == "failed_transfer_arithmetic"
                                                    {
                                                        failed_transfer_membership
                                                            .insert(membership);
                                                        failed_transfer_arithmetic += 1;
                                                    } else if failure.status
                                                        == "failed_invalid_target_generator"
                                                    {
                                                        failed_invalid_membership
                                                            .insert(membership);
                                                        failed_invalid_target_generator += 1;
                                                    } else {
                                                        failed_invalid_membership
                                                            .insert(membership);
                                                        failed_invalid_named_subgroup_data += 1;
                                                    }
                                                    named_subgroups.push(failed_record(
                                                        representation,
                                                        &failure,
                                                    )?);
                                                    failures.push(json!({
                                                        "obligation": failure.obligation,
                                                        "ec1": representation["ec1"],
                                                        "reason": failure.reason,
                                                    }));
                                                }
                                            }
                                        }
                                    }
                                    Err(failure) => {
                                        failed_invalid_membership.insert(membership);
                                        named_subgroups
                                            .push(failed_record(representation, &failure)?);
                                        failures.push(json!({
                                            "obligation": failure.obligation,
                                            "ec1": representation["ec1"],
                                            "reason": failure.reason,
                                        }));
                                        if failure.status == "failed_invalid_target_generator" {
                                            failed_invalid_target_generator += 1;
                                        } else {
                                            failed_invalid_named_subgroup_data += 1;
                                        }
                                    }
                                }
                            }
                            let has_invalid_data = named_subgroups.iter().any(|row| {
                                matches!(
                                    row["status"].as_str(),
                                    Some("failed_invalid_target_generator")
                                        | Some("failed_invalid_named_subgroup_data")
                                )
                            });
                            let has_transfer_failures = named_subgroups
                                .iter()
                                .any(|row| row["status"] == "failed_transfer_arithmetic");
                            map_status = direct_map_status(
                                field_status,
                                representations.len(),
                                named_subgroups.iter().all(|row| {
                                    row["status"] == "supported_on_named_generated_subgroup"
                                }),
                                has_invalid_data,
                                has_transfer_failures,
                            );
                        }
                        Err(backend_reason) => {
                            for representation in representations {
                                let membership = binding_membership_line(&map_uid, representation)?;
                                match validate_extension_generator(
                                    representation,
                                    &model.field,
                                    &model.a,
                                    &model.b,
                                ) {
                                    Ok((p, annihilator)) => {
                                        let order_status = prime_proof_status(&annihilator);
                                        if field_status == PrimeProofStatus::Composite {
                                            let failure = BindingFailure::composite_field();
                                            failed_invalid_membership.insert(membership);
                                            named_subgroups
                                                .push(failed_record(representation, &failure)?);
                                            failures.push(json!({
                                                "obligation": failure.obligation,
                                                "ec1": representation["ec1"],
                                                "reason": failure.reason,
                                            }));
                                            failed_invalid_named_subgroup_data += 1;
                                        } else if order_status == PrimeProofStatus::Composite {
                                            unsupported_nonprime_order_membership
                                                .insert(membership);
                                            named_subgroups.push(
                                                unsupported_nonprime_order_record(
                                                    representation,
                                                    &p,
                                                    &annihilator,
                                                )?,
                                            );
                                            unsupported_nonprime_order += 1;
                                        } else {
                                            unsupported_extension_membership
                                                .insert(membership.clone());
                                            unsupported_quadratic_backend_membership
                                                .insert(membership);
                                            named_subgroups.push(unsupported_record(
                                            representation,
                                            "unsupported_odd_extension_field_transfer_backend",
                                            &format!(
                                                "the exact-basis quadratic extension is valid but outside the bounded runtime backend: {backend_reason}; this is not evidence that the transfer does not exist"
                                            ),
                                            Some(&p),
                                            Some(&annihilator),
                                            backend_independent_checks(false, false),
                                        )?);
                                            unsupported_extension += 1;
                                            unsupported_quadratic_backend += 1;
                                        }
                                    }
                                    Err(failure) => {
                                        failed_invalid_membership.insert(membership);
                                        named_subgroups
                                            .push(failed_record(representation, &failure)?);
                                        failures.push(json!({
                                            "obligation": failure.obligation,
                                            "ec1": representation["ec1"],
                                            "reason": failure.reason,
                                        }));
                                        if failure.status == "failed_invalid_target_generator" {
                                            failed_invalid_target_generator += 1;
                                        } else {
                                            failed_invalid_named_subgroup_data += 1;
                                        }
                                    }
                                }
                            }
                            map_status = if field_status == PrimeProofStatus::Composite {
                                "failed_invalid_map_field_data"
                            } else if failures.is_empty() {
                                "unsupported_odd_extension_field_transfer_backend"
                            } else {
                                "failed_invalid_named_subgroup_data"
                            };
                        }
                    }
                } else {
                    unsupported_higher_extension_maps += 1;
                    for representation in representations {
                        let membership = binding_membership_line(&map_uid, representation)?;
                        match validate_extension_generator(
                            representation,
                            &model.field,
                            &model.a,
                            &model.b,
                        ) {
                            Ok((p, annihilator)) => {
                                let order_status = prime_proof_status(&annihilator);
                                if field_status == PrimeProofStatus::Composite {
                                    let failure = BindingFailure::composite_field();
                                    failed_invalid_membership.insert(membership);
                                    named_subgroups.push(failed_record(representation, &failure)?);
                                    failures.push(json!({
                                        "obligation": failure.obligation,
                                        "ec1": representation["ec1"],
                                        "reason": failure.reason,
                                    }));
                                    failed_invalid_named_subgroup_data += 1;
                                } else if order_status == PrimeProofStatus::Composite {
                                    unsupported_nonprime_order_membership.insert(membership);
                                    named_subgroups.push(unsupported_nonprime_order_record(
                                        representation,
                                        &p,
                                        &annihilator,
                                    )?);
                                    unsupported_nonprime_order += 1;
                                } else {
                                    unsupported_extension_membership.insert(membership.clone());
                                    unsupported_higher_extension_membership.insert(membership);
                                    named_subgroups.push(unsupported_record(
                                        representation,
                                        "unsupported_odd_higher_extension_degree_transfer_backend",
                                        "the catalog-basis-preserving balanced transfer backend is implemented only for extension degree two; this is not evidence that a higher-degree transfer does not exist",
                                        Some(&p),
                                        Some(&annihilator),
                                        backend_independent_checks(false, false),
                                    )?);
                                    unsupported_extension += 1;
                                    unsupported_higher_extension += 1;
                                }
                            }
                            Err(failure) => {
                                failed_invalid_membership.insert(membership);
                                named_subgroups.push(failed_record(representation, &failure)?);
                                failures.push(json!({
                                    "obligation": failure.obligation,
                                    "ec1": representation["ec1"],
                                    "reason": failure.reason,
                                }));
                                if failure.status == "failed_invalid_target_generator" {
                                    failed_invalid_target_generator += 1;
                                } else {
                                    failed_invalid_named_subgroup_data += 1;
                                }
                            }
                        }
                    }
                    map_status = if field_status == PrimeProofStatus::Composite {
                        "failed_invalid_map_field_data"
                    } else if failures.is_empty() {
                        "unsupported_odd_higher_extension_degree_transfer_backend"
                    } else {
                        "failed_invalid_named_subgroup_data"
                    };
                }
            }
            checker::Field::Prime(p) if model.normalization.is_some() => {
                family = "normalized_prime_quadratic_pullback_v1";
                normalized_maps += 1;
                let normalization = model
                    .normalization
                    .as_ref()
                    .expect("normalized branch has target-model map");
                let normalization_kind = normalization["kind"]
                    .as_str()
                    .ok_or_else(|| format!("{slug}: normalized target lacks a map kind"))?;
                let target_form = model_value["form"].as_str().unwrap_or("");
                match (normalization_kind, target_form) {
                    ("montgomery_from_short", "B*y^2=x^3+A*x^2+x")
                    | (
                        "edwards_from_short",
                        "a*x^2+y^2=1+d*x^2*y^2" | "x^2+y^2=c^2*(1+d*x^2*y^2)",
                    ) => {}
                    _ => {
                        return Err(format!(
                            "{slug}: normalization kind {normalization_kind} is inconsistent with target form {target_form}"
                        ));
                    }
                }
                let field_status = prime_proof_status(p);
                if field_status == PrimeProofStatus::Composite {
                    failures.push(json!({
                        "obligation": "deterministic_primality",
                        "reason": "field modulus is composite",
                    }));
                }
                let shift = graph_shift(graph_map, slug)?;
                let runtime_cover = if proved(field_status) {
                    let cover =
                        normalized_runtime_cover(&model_value, p, &shift).map_err(|failure| {
                            format!("{slug}: {}: {}", failure.obligation, failure.reason)
                        })?;
                    validate_normalized_runtime_metadata(&cover, &model.a, &model.b, normalization)
                        .map_err(|failure| {
                            format!("{slug}: {}: {}", failure.obligation, failure.reason)
                        })?;
                    validate_normalized_source_polynomial(&cover, &graph_covers[&cover_uid], slug)?;
                    Some(cover)
                } else {
                    None
                };
                for representation in representations {
                    let membership = binding_membership_line(&map_uid, representation)?;
                    match validate_normalized_prime_generator(representation, &model_value, p) {
                        Ok((generator, annihilator)) => {
                            let order_status = prime_proof_status(&annihilator);
                            if field_status == PrimeProofStatus::Composite {
                                let failure = BindingFailure::composite_field();
                                failed_invalid_membership.insert(membership);
                                named_subgroups.push(failed_record(representation, &failure)?);
                                failures.push(json!({
                                    "obligation": failure.obligation,
                                    "ec1": representation["ec1"],
                                    "reason": failure.reason,
                                }));
                                failed_invalid_named_subgroup_data += 1;
                            } else if order_status == PrimeProofStatus::Composite {
                                unsupported_nonprime_order_membership.insert(membership);
                                named_subgroups.push(unsupported_nonprime_order_record(
                                    representation,
                                    p,
                                    &annihilator,
                                )?);
                                unsupported_nonprime_order += 1;
                            } else if !proved(field_status) || !proved(order_status) {
                                unsupported_primality_membership.insert(membership);
                                named_subgroups.push(unsupported_record(
                                    representation,
                                    "unsupported_without_primality_certificate",
                                    "the typed Montgomery/projective-Edwards composed certificate path is implemented, but the field modulus or annihilator is outside the accepted deterministic proof range",
                                    Some(p),
                                    Some(&annihilator),
                                    backend_independent_checks(false, false),
                                )?);
                                unsupported_primality += 1;
                            } else {
                                match supported_normalized_record(
                                    runtime_cover
                                        .as_ref()
                                        .expect("proved normalized field has checked cover"),
                                    representation,
                                    &generator,
                                    &annihilator,
                                ) {
                                    Ok(record) => {
                                        supported_membership.insert(membership.clone());
                                        supported_prime_field_membership.insert(membership);
                                        if record["fiber_kind"] == "ramified_repeated_support" {
                                            ramified_supported += 1;
                                        } else {
                                            ordinary_supported += 1;
                                        }
                                        supported += 1;
                                        named_subgroups.push(record);
                                    }
                                    Err(failure)
                                        if failure.status == "unsupported_kernel_intersection" =>
                                    {
                                        unsupported_kernel_membership.insert(membership);
                                        named_subgroups.push(unsupported_record(
                                            representation,
                                            failure.status,
                                            &failure.reason,
                                            Some(p),
                                            Some(&annihilator),
                                            backend_independent_checks(true, true),
                                        )?);
                                        unsupported_kernel_intersection += 1;
                                    }
                                    Err(failure) => {
                                        if failure.status == "failed_transfer_arithmetic" {
                                            failed_transfer_membership.insert(membership);
                                            failed_transfer_arithmetic += 1;
                                        } else if failure.status
                                            == "failed_invalid_target_generator"
                                        {
                                            failed_invalid_membership.insert(membership);
                                            failed_invalid_target_generator += 1;
                                        } else {
                                            failed_invalid_membership.insert(membership);
                                            failed_invalid_named_subgroup_data += 1;
                                        }
                                        named_subgroups
                                            .push(failed_record(representation, &failure)?);
                                        failures.push(json!({
                                            "obligation": failure.obligation,
                                            "ec1": representation["ec1"],
                                            "reason": failure.reason,
                                        }));
                                    }
                                }
                            }
                        }
                        Err(failure) => {
                            failed_invalid_membership.insert(membership);
                            named_subgroups.push(failed_record(representation, &failure)?);
                            failures.push(json!({
                                "obligation": failure.obligation,
                                "ec1": representation["ec1"],
                                "reason": failure.reason,
                            }));
                            if failure.status == "failed_invalid_target_generator" {
                                failed_invalid_target_generator += 1;
                            } else {
                                failed_invalid_named_subgroup_data += 1;
                            }
                        }
                    }
                }
                let has_invalid_data = named_subgroups.iter().any(|row| {
                    matches!(
                        row["status"].as_str(),
                        Some("failed_invalid_target_generator")
                            | Some("failed_invalid_named_subgroup_data")
                    )
                });
                let has_transfer_failures = named_subgroups
                    .iter()
                    .any(|row| row["status"] == "failed_transfer_arithmetic");
                map_status = direct_map_status(
                    field_status,
                    representations.len(),
                    named_subgroups
                        .iter()
                        .all(|row| row["status"] == "supported_on_named_generated_subgroup"),
                    has_invalid_data,
                    has_transfer_failures,
                );
            }
            checker::Field::Prime(p) => {
                family = "prime_quadratic_pullback_v1";
                direct_maps += 1;
                let shift = graph_shift(graph_map, slug)?;
                let field_status = prime_proof_status(p);
                if field_status == PrimeProofStatus::Composite {
                    failures.push(json!({
                        "obligation": "deterministic_primality",
                        "reason": "field modulus is composite",
                    }));
                }
                let runtime_cover = if proved(field_status) {
                    Some(
                        PrimeQuadraticCoverP::try_new(
                            p.clone(),
                            model.a.clone(),
                            model.b.clone(),
                            shift.clone(),
                        )
                        .map_err(|error| format!("{slug}: checked cover construction: {error}"))?,
                    )
                } else {
                    None
                };
                if let Some(cover) = &runtime_cover {
                    cover
                        .validate()
                        .map_err(|error| format!("{slug}: checked cover validation: {error}"))?;
                    let graph_f = graph_covers[&cover_uid]["record"]["f"]
                        .as_array()
                        .ok_or_else(|| format!("{slug}: graph cover lacks source f"))?
                        .iter()
                        .map(|coefficient| {
                            coefficient
                                .as_str()
                                .ok_or_else(|| {
                                    format!("{slug}: source coefficient is not a string")
                                })
                                .and_then(parse_unsigned)
                        })
                        .collect::<Result<Vec<_>, _>>()?;
                    if graph_f != cover.source_curve().f.coeffs {
                        return Err(format!("{slug}: runtime source differs from graph cover"));
                    }
                }
                for representation in representations {
                    let parsed = direct_generator(representation, p, &model.a, &model.b);
                    let (generator, annihilator) = match parsed {
                        Ok(parsed) => parsed,
                        Err(failure) => {
                            unsupported_or_failed_direct_membership
                                .insert(binding_membership_line(&map_uid, representation)?);
                            failed_invalid_membership
                                .insert(binding_membership_line(&map_uid, representation)?);
                            named_subgroups.push(failed_record(representation, &failure)?);
                            failures.push(json!({
                                "obligation": failure.obligation,
                                "ec1": representation["ec1"],
                                "reason": failure.reason,
                            }));
                            if failure.status == "failed_invalid_target_generator" {
                                failed_invalid_target_generator += 1;
                            } else {
                                failed_invalid_named_subgroup_data += 1;
                            }
                            failed_direct_invalid_data += 1;
                            continue;
                        }
                    };
                    let order_status = prime_proof_status(&annihilator);
                    if field_status == PrimeProofStatus::Composite {
                        let failure = BindingFailure::composite_field();
                        unsupported_or_failed_direct_membership
                            .insert(binding_membership_line(&map_uid, representation)?);
                        failed_invalid_membership
                            .insert(binding_membership_line(&map_uid, representation)?);
                        named_subgroups.push(failed_record(representation, &failure)?);
                        failures.push(json!({
                            "obligation": failure.obligation,
                            "ec1": representation["ec1"],
                            "reason": failure.reason,
                        }));
                        failed_invalid_named_subgroup_data += 1;
                        failed_direct_invalid_data += 1;
                    } else if order_status == PrimeProofStatus::Composite {
                        let membership = binding_membership_line(&map_uid, representation)?;
                        unsupported_or_failed_direct_membership.insert(membership.clone());
                        unsupported_nonprime_order_membership.insert(membership);
                        named_subgroups.push(unsupported_nonprime_order_record(
                            representation,
                            p,
                            &annihilator,
                        )?);
                        unsupported_nonprime_order += 1;
                        unsupported_direct_nonprime_order += 1;
                    } else if !proved(field_status) || !proved(order_status) {
                        unsupported_or_failed_direct_membership
                            .insert(binding_membership_line(&map_uid, representation)?);
                        unsupported_primality_membership
                            .insert(binding_membership_line(&map_uid, representation)?);
                        named_subgroups.push(unsupported_record(
                            representation,
                            "unsupported_without_primality_certificate",
                            "field modulus or annihilator is outside the accepted deterministic proof range",
                            Some(p),
                            Some(&annihilator),
                            backend_independent_checks(false, false),
                        )?);
                        unsupported_primality += 1;
                        unsupported_direct_primality += 1;
                    } else {
                        let membership = binding_membership_line(&map_uid, representation)?;
                        match supported_direct_record(
                            runtime_cover
                                .as_ref()
                                .expect("proved field has checked cover"),
                            representation,
                            &generator,
                            &annihilator,
                        ) {
                            Ok(record) => {
                                supported_membership.insert(membership.clone());
                                supported_prime_field_membership.insert(membership);
                                if record["fiber_kind"] == "ramified_repeated_support" {
                                    ramified_supported += 1;
                                } else {
                                    ordinary_supported += 1;
                                }
                                supported += 1;
                                named_subgroups.push(record);
                            }
                            Err(failure) if failure.status == "unsupported_kernel_intersection" => {
                                unsupported_or_failed_direct_membership.insert(membership.clone());
                                unsupported_kernel_membership.insert(membership);
                                named_subgroups.push(unsupported_record(
                                    representation,
                                    failure.status,
                                    &failure.reason,
                                    Some(p),
                                    Some(&annihilator),
                                    backend_independent_checks(true, true),
                                )?);
                                unsupported_kernel_intersection += 1;
                                unsupported_direct_kernel_intersection += 1;
                            }
                            Err(failure) => {
                                unsupported_or_failed_direct_membership.insert(membership.clone());
                                if failure.status == "failed_transfer_arithmetic" {
                                    failed_transfer_membership.insert(membership);
                                    failed_transfer_arithmetic += 1;
                                    failed_direct_transfer_arithmetic += 1;
                                } else if failure.status == "failed_invalid_target_generator" {
                                    failed_invalid_membership.insert(membership);
                                    failed_invalid_target_generator += 1;
                                    failed_direct_invalid_data += 1;
                                } else {
                                    failed_invalid_membership.insert(membership);
                                    failed_invalid_named_subgroup_data += 1;
                                    failed_direct_invalid_data += 1;
                                }
                                named_subgroups.push(failed_record(representation, &failure)?);
                                failures.push(json!({
                                    "obligation": failure.obligation,
                                    "ec1": representation["ec1"],
                                    "reason": failure.reason,
                                }));
                            }
                        }
                    }
                }
                let has_invalid_data = named_subgroups.iter().any(|row| {
                    matches!(
                        row["status"].as_str(),
                        Some("failed_invalid_target_generator")
                            | Some("failed_invalid_named_subgroup_data")
                    )
                });
                let has_transfer_failures = named_subgroups
                    .iter()
                    .any(|row| row["status"] == "failed_transfer_arithmetic");
                map_status = direct_map_status(
                    field_status,
                    representations.len(),
                    named_subgroups
                        .iter()
                        .all(|row| row["status"] == "supported_on_named_generated_subgroup"),
                    has_invalid_data,
                    has_transfer_failures,
                );
            }
            checker::Field::Binary(_) => unreachable!("binary form was excluded"),
        }
        records.push(json!({
            "status": map_status,
            "family": family,
            "icv1_identity": row["icv1_identity"],
            "model_sha256": model_sha256,
            "cover_uid": cover_uid,
            "map_uid": map_uid,
            "map_degree": 2,
            "named_subgroups": named_subgroups,
            "failures": failures,
        }));
    }
    let named_subgroup_records = binding_membership.len();
    let failed_invalid_data = failed_invalid_target_generator + failed_invalid_named_subgroup_data;
    let classified = supported
        + unsupported_primality
        + unsupported_nonprime_order
        + unsupported_kernel_intersection
        + unsupported_normalized
        + unsupported_extension
        + failed_invalid_data
        + failed_transfer_arithmetic;
    if classified != named_subgroup_records {
        return Err(format!(
            "internal binding accounting mismatch: classified {classified}, retained {named_subgroup_records}"
        ));
    }
    if map_uids.len() != records.len() {
        return Err("internal odd map accounting mismatch".into());
    }
    if extension_maps != quadratic_extension_maps + unsupported_higher_extension_maps {
        return Err("internal extension-map accounting mismatch".into());
    }
    if unsupported_extension != unsupported_higher_extension + unsupported_quadratic_backend {
        return Err("internal unsupported extension-binding accounting mismatch".into());
    }
    if !supported_prime_field_membership.is_disjoint(&supported_quadratic_extension_membership) {
        return Err("internal supported-family membership sets overlap".into());
    }
    let mut supported_partition = supported_prime_field_membership.clone();
    supported_partition.extend(supported_quadratic_extension_membership.iter().cloned());
    if supported_partition != supported_membership {
        return Err("internal supported-family membership partition mismatch".into());
    }
    if binding_membership.len() != named_subgroup_records
        || supported_membership.len() != supported
        || !supported_quadratic_extension_membership.is_subset(&supported_membership)
        || unsupported_or_failed_direct_membership.len()
            != unsupported_direct_primality
                + unsupported_direct_nonprime_order
                + unsupported_direct_kernel_intersection
                + failed_direct_invalid_data
                + failed_direct_transfer_arithmetic
        || unsupported_primality_membership.len() != unsupported_primality
        || unsupported_nonprime_order_membership.len() != unsupported_nonprime_order
        || unsupported_kernel_membership.len() != unsupported_kernel_intersection
        || unsupported_normalized_membership.len() != unsupported_normalized
        || unsupported_extension_membership.len() != unsupported_extension
        || unsupported_higher_extension_membership.len() != unsupported_higher_extension
        || unsupported_quadratic_backend_membership.len() != unsupported_quadratic_backend
        || failed_invalid_membership.len() != failed_invalid_data
        || failed_transfer_membership.len() != failed_transfer_arithmetic
    {
        return Err("internal membership-set accounting mismatch".into());
    }
    let all_named_subgroup_records_supported = unsupported_primality == 0
        && unsupported_nonprime_order == 0
        && unsupported_kernel_intersection == 0
        && unsupported_normalized == 0
        && unsupported_extension == 0
        && failed_invalid_data == 0
        && failed_transfer_arithmetic == 0;
    Ok((
        json!({
            "schema_version": CORPUS_SCHEMA,
            "generated_by": "odd-transfer-catalog export",
            "producer": {
                "repository": "aburan28/crypto",
                "git_commit": producer_commit,
                "source_sha256": producer_source_digest(),
                "source_digest_encoding": SOURCE_DIGEST_ENCODING,
                "source_paths": producer_source_paths(),
                "source_files": producer_source_files(),
                "rustc_version": rustc_version,
                "rustc_version_attestation": "caller_supplied_unverified",
                "attestation": "embedded_clean_build_provenance_matches_requested_commit",
                "build_provenance_source": build_provenance_source,
                "build_git_dirty": false,
                "command": producer_command(producer_commit, rustc_version),
                "command_argv": producer_command_argv(producer_commit, rustc_version),
            },
            "proof_artifacts": proof_artifacts(),
            "inputs": {
                "registry": {"path": "docs/curves/registry.json", "sha256": checker::digest(registry_bytes)},
                "cover_graph": {"path": "docs/curves/cover-links.yaml", "sha256": checker::digest(graph_bytes)},
            },
            "scope": {
                "supported_family": "direct_short_weierstrass_typed_normalized_prime_and_exact_basis_quadratic_extension_pullback_v1",
                "source": "genus_2_split_sextic_with_two_rational_infinities",
                "map": "pi_s(u,v)=(u^2+c,v), optionally followed by a degree-one same-field target isomorphism",
                "map_degree": 2,
                "supported_claim": "exact-prime-order_named-generated-subgroup_pullback_is_injective_with_checked_recovery",
                "normalized_target_backend": "montgomery_and_projective_edwards_typed_composed_runtime_implemented_live_rows_primality_gated",
                "normalized_supported_record_certificate": "integrated_for_deterministically_admitted_exact_prime_order_named_subgroups",
                "extension_field_backend": "exact_polynomial_basis_degree_two_implemented_higher_degrees_unsupported",
                "independent_source_jacobian_oracle": "not_provided_catalog_wide",
                "solver_assessment": "not_provided",
                "computational_advantage": "not_assessed",
                "scaling_support": "not_assessed",
                "transfer_costs": "not_measured",
            },
            "summary": {
                "odd_maps": records.len(),
                "direct_prime_maps": direct_maps,
                "normalized_prime_maps": normalized_maps,
                "odd_extension_maps": extension_maps,
                "quadratic_extension_maps": quadratic_extension_maps,
                "unsupported_higher_extension_maps": unsupported_higher_extension_maps,
                "maps_with_named_subgroups": maps_with_named_subgroups,
                "maps_without_named_subgroups": records.len() - maps_with_named_subgroups,
                "named_subgroup_records": named_subgroup_records,
                "supported_named_subgroup_records": supported,
                "supported_quadratic_extension_named_subgroup_records": supported_quadratic_extension_membership.len(),
                "supported_ramified_repeated_support_records": ramified_supported,
                "supported_ordinary_fiber_records": ordinary_supported,
                "unsupported_without_primality_certificate": unsupported_primality,
                "unsupported_nonprime_named_subgroup_order": unsupported_nonprime_order,
                "unsupported_kernel_intersection": unsupported_kernel_intersection,
                "unsupported_normalized_target_transfer_backend": unsupported_normalized,
                "unsupported_odd_extension_field_transfer_backend": unsupported_extension,
                "unsupported_odd_higher_extension_degree_transfer_backend": unsupported_higher_extension,
                "unsupported_odd_quadratic_extension_backend_limit": unsupported_quadratic_backend,
                "failed_invalid_target_generator": failed_invalid_target_generator,
                "failed_invalid_named_subgroup_data": failed_invalid_named_subgroup_data,
                "failed_transfer_arithmetic": failed_transfer_arithmetic,
            },
            "membership": {
                "canonical_encoding": "C-sorted LF-terminated map UIDs and map_uid<TAB>ec1<TAB>curve_uid tuples",
                "odd_maps_sha256": membership_digest(&map_uids),
                "all_bindings_sha256": membership_digest(&binding_membership),
                "supported_bindings_sha256": membership_digest(&supported_membership),
                // Schema-v1 compatibility alias. Despite its historical name,
                // this digest covers every supported binding family.
                "supported_direct_bindings_sha256": membership_digest(&supported_membership),
                "supported_prime_field_bindings_sha256": membership_digest(&supported_prime_field_membership),
                "supported_quadratic_extension_bindings_sha256": membership_digest(&supported_quadratic_extension_membership),
                "unsupported_or_failed_direct_bindings_sha256": membership_digest(&unsupported_or_failed_direct_membership),
                "unsupported_primality_bindings_sha256": membership_digest(&unsupported_primality_membership),
                "unsupported_nonprime_order_bindings_sha256": membership_digest(&unsupported_nonprime_order_membership),
                "unsupported_kernel_intersection_bindings_sha256": membership_digest(&unsupported_kernel_membership),
                "unsupported_normalized_bindings_sha256": membership_digest(&unsupported_normalized_membership),
                "unsupported_extension_bindings_sha256": membership_digest(&unsupported_extension_membership),
                "unsupported_higher_extension_bindings_sha256": membership_digest(&unsupported_higher_extension_membership),
                "unsupported_quadratic_backend_bindings_sha256": membership_digest(&unsupported_quadratic_backend_membership),
                "failed_invalid_data_bindings_sha256": membership_digest(&failed_invalid_membership),
                "failed_transfer_arithmetic_bindings_sha256": membership_digest(&failed_transfer_membership),
            },
            "records": records,
        }),
        all_named_subgroup_records_supported,
    ))
}

fn pretty_bytes(value: &Value) -> Result<Vec<u8>, String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    Ok(bytes)
}

fn verification_status(all_named_subgroup_records_supported: bool) -> &'static str {
    if all_named_subgroup_records_supported {
        "verified_named_subgroup_complete"
    } else {
        "verified_named_subgroup_incomplete"
    }
}

fn verify_corpus(
    corpus_bytes: &[u8],
    registry_bytes: &[u8],
    graph_bytes: &[u8],
    expected_sha256: Option<&str>,
    expected_bytes: Option<u64>,
) -> Result<(Value, bool), String> {
    if expected_sha256.is_some() != expected_bytes.is_some() {
        return Err("expected_sha256 and expected_bytes must be supplied together".into());
    }
    let corpus_sha256 = checker::digest(corpus_bytes);
    if let Some(expected) = expected_sha256 {
        if expected.len() != 64
            || !expected
                .bytes()
                .all(|byte| byte.is_ascii_hexdigit() && !byte.is_ascii_uppercase())
        {
            return Err("expected_sha256 must be exactly 64 lowercase hexadecimal digits".into());
        }
        if expected != corpus_sha256 {
            return Err(format!(
                "raw certificate corpus SHA-256 mismatch: expected {expected}, got {corpus_sha256}"
            ));
        }
        if expected_bytes != Some(corpus_bytes.len() as u64) {
            return Err(format!(
                "raw certificate corpus byte-length mismatch: expected {}, got {}",
                expected_bytes.expect("paired option checked"),
                corpus_bytes.len()
            ));
        }
    }
    let saved: Value = serde_json::from_slice(corpus_bytes)
        .map_err(|error| format!("parse certificate corpus: {error}"))?;
    if saved["schema_version"] != CORPUS_SCHEMA {
        return Err("unsupported certificate corpus schema".into());
    }
    let producer_commit = saved["producer"]["git_commit"]
        .as_str()
        .ok_or_else(|| "certificate corpus producer lacks git_commit".to_string())?;
    let rustc_version = saved["producer"]["rustc_version"]
        .as_str()
        .ok_or_else(|| "certificate corpus producer lacks rustc_version".to_string())?;
    let build_provenance_source = saved["producer"]["build_provenance_source"]
        .as_str()
        .ok_or_else(|| "certificate corpus producer lacks build_provenance_source".to_string())?;
    let (regenerated, all_named_subgroup_records_supported) = odd_transfer_catalog(
        registry_bytes,
        graph_bytes,
        producer_commit,
        rustc_version,
        build_provenance_source,
    )?;
    if corpus_bytes != pretty_bytes(&regenerated)? {
        return Err(
            "certificate corpus is not the exact canonical byte serialization regenerated from the supplied inputs"
                .into(),
        );
    }
    Ok((
        json!({
            "schema_version": VERIFICATION_SCHEMA,
            "status": verification_status(all_named_subgroup_records_supported),
            "corpus": {
                "sha256": corpus_sha256,
                "bytes": corpus_bytes.len(),
                "schema_version": CORPUS_SCHEMA,
                "canonical_pretty_json_with_trailing_newline": true,
            },
            "producer": {
                "git_commit": producer_commit,
                "rustc_version": rustc_version,
                "rustc_version_attestation": "caller_supplied_unverified",
                "source_sha256": producer_source_digest(),
                "attestation": "saved_producer_claim_replayed_but_not_git_tree_checked_by_this_command",
            },
            "inputs": {
                "registry_sha256": checker::digest(registry_bytes),
                "cover_graph_sha256": checker::digest(graph_bytes),
            },
            "checks": {
                "optional_raw_hash_and_size": expected_sha256.is_some(),
                "cover_graph_rebuilt_exactly": true,
                "all_odd_maps_and_named_bindings_retained": true,
                "supported_bindings_semantically_replayed": true,
                "entire_corpus_value_regenerated": true,
                "canonical_bytes_equal": true,
                "all_named_subgroup_records_supported": all_named_subgroup_records_supported,
            },
            "summary": regenerated["summary"],
            "claim_boundary": "replay establishes only the recorded bounded construction, map, exact-prime-order named-subgroup, and structured unsupported/failure dispositions; it does not establish catalog-wide independent Jacobian arithmetic, a relation solver, or computational advantage",
        }),
        all_named_subgroup_records_supported,
    ))
}

fn write_value(value: &Value, output: Option<PathBuf>) -> Result<(), String> {
    let bytes = pretty_bytes(value)?;
    if let Some(path) = output {
        fs::write(&path, bytes).map_err(|error| format!("write {}: {error}", path.display()))
    } else {
        std::io::stdout()
            .lock()
            .write_all(&bytes)
            .map_err(|error| format!("write stdout: {error}"))
    }
}

fn run(command: Command) -> Result<(Value, bool, Option<PathBuf>), String> {
    match command {
        Command::Export {
            registry,
            cover_graph,
            producer_commit,
            rustc_version,
            output,
        } => {
            let build_provenance_source = validate_export_build_provenance(&producer_commit)?;
            let registry = read_limited(&registry)?;
            let graph = read_limited(&cover_graph)?;
            let (value, all_named_subgroup_records_supported) = odd_transfer_catalog(
                &registry,
                &graph,
                &producer_commit,
                &rustc_version,
                build_provenance_source,
            )?;
            Ok((value, all_named_subgroup_records_supported, output))
        }
        Command::Verify {
            input,
            registry,
            cover_graph,
            expected_sha256,
            expected_bytes,
            output,
        } => {
            let corpus = read_limited(&input)?;
            let registry = read_limited(&registry)?;
            let graph = read_limited(&cover_graph)?;
            let (value, all_named_subgroup_records_supported) = verify_corpus(
                &corpus,
                &registry,
                &graph,
                expected_sha256.as_deref(),
                expected_bytes,
            )?;
            Ok((value, all_named_subgroup_records_supported, output))
        }
        Command::VerifySource {
            input,
            repo_root,
            output,
        } => {
            let corpus = read_limited(&input)?;
            let value = verify_source_tree(&corpus, &repo_root)?;
            Ok((value, true, output))
        }
    }
}

fn semantic_exit_code(all_named_subgroup_records_supported: bool) -> i32 {
    if all_named_subgroup_records_supported {
        0
    } else {
        1
    }
}

fn main() {
    let args = Args::parse();
    match run(args.command) {
        Ok((value, all_named_subgroup_records_supported, output)) => {
            if let Err(error) = write_value(&value, output) {
                eprintln!("{error}");
                std::process::exit(3);
            }
            let exit_code = semantic_exit_code(all_named_subgroup_records_supported);
            if exit_code != 0 {
                std::process::exit(exit_code);
            }
        }
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(3);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_traits::One;
    use std::collections::BTreeMap;

    #[test]
    fn canonical_unsigned_parser_rejects_ambiguous_encodings() {
        assert_eq!(parse_unsigned("17").unwrap(), BigUint::from(17u32));
        assert_eq!(parse_unsigned("0x11").unwrap(), BigUint::from(17u32));
        for bad in ["", "017", "0x", "0x01", "0X11", "0xAB", "-1"] {
            assert!(parse_unsigned(bad).is_err(), "accepted {bad}");
        }
    }

    #[test]
    fn producer_manifest_and_conditional_proof_metadata_are_exact() {
        let expected_paths = vec![
            "src/lib.rs",
            "src/build_provenance.rs",
            "src/ct_bignum.rs",
            "src/bin/curve_cover_check.rs",
            "src/bin/curve_cover_check/checker.rs",
            "src/bin/curve_cover_check/links.rs",
            "src/bin/curve_cover_check/models.rs",
            "src/bin/odd_transfer_catalog.rs",
            "src/binary_ecc/mod.rs",
            "src/binary_ecc/f2m.rs",
            "src/binary_ecc/operation_tally.rs",
            "src/cryptanalysis/mod.rs",
            "src/cryptanalysis/ecc2k130_guard.rs",
            "src/cryptanalysis/bitops.rs",
            "src/hash/mod.rs",
            "src/hash/sha256.rs",
            "src/utils/mod.rs",
            "src/prime_hyperelliptic/balanced.rs",
            "src/prime_hyperelliptic/balanced_k2.rs",
            "src/prime_hyperelliptic/cover_transfer.rs",
            "src/prime_hyperelliptic/cover_transfer_k2.rs",
            "src/prime_hyperelliptic/extension_field.rs",
            "src/prime_hyperelliptic/model_transfer.rs",
            "src/prime_hyperelliptic/normalized_cover_transfer.rs",
            "src/prime_hyperelliptic/fp2.rs",
            "src/prime_hyperelliptic/fp_poly.rs",
            "src/prime_hyperelliptic/mod.rs",
            "src/prime_hyperelliptic/ops.rs",
            "src/prime_hyperelliptic/primality.rs",
            "docs/curves/odd-subgroup-transfer-certificates.schema.json",
            "Cargo.toml",
            "Cargo.lock",
        ];
        let sources = producer_sources();
        assert_eq!(producer_source_paths(), expected_paths);
        assert!(sources.iter().all(|(_, contents)| !contents.is_empty()));
        let source_files = producer_source_files();
        assert_eq!(source_files.len(), sources.len());
        for (saved, (path, contents)) in source_files.iter().zip(&sources) {
            assert_eq!(saved["path"], *path);
            assert_eq!(saved["bytes"], contents.len());
            assert_eq!(saved["sha256"], checker::digest(contents.as_bytes()));
        }
        assert_eq!(producer_source_digest(), framed_source_digest(&sources));

        let proofs = proof_artifacts();
        assert_eq!(proofs.len(), 1);
        let proof = &proofs[0];
        assert_eq!(proof["id"], PROOF_ARTIFACT_ID);
        assert_eq!(proof["path"], PROOF_ARTIFACT_PATH);
        assert_eq!(proof["declaration"], PROOF_DECLARATION);
        assert_eq!(proof["toolchain"]["lean"], "4.35.0");
        assert_eq!(proof["toolchain"]["lean_commit"], PROOF_LEAN_COMMIT);
        assert_eq!(proof["verification_status"], "local_unsigned_unverified");
        let proof_contents = include_str!(
            "../../research/chained_jacobian_transfers_20261110/lean/ChainTransfer.lean"
        );
        assert_eq!(proof["bytes"], proof_contents.len());
        assert_eq!(proof["sha256"], checker::digest(proof_contents.as_bytes()));

        assert!(validate_build_provenance_source("CRYPTO_BUILD_GIT_COMMIT").is_ok());
        assert!(validate_build_provenance_source("GITHUB_SHA").is_ok());
        assert!(validate_build_provenance_source("caller-supplied").is_err());
    }

    #[test]
    fn binding_membership_distinguishes_one_ec1_across_multiple_maps() {
        let representation = small_direct_representation();
        let first = binding_membership_line(
            "urn:curve-cover-map:1:sha256:0000000000000000000000000000000000000000000000000000000000000000",
            &representation,
        )
        .unwrap();
        let second = binding_membership_line(
            "urn:curve-cover-map:1:sha256:1111111111111111111111111111111111111111111111111111111111111111",
            &representation,
        )
        .unwrap();
        let mut bindings = BTreeSet::new();
        assert!(bindings.insert(first));
        assert!(bindings.insert(second));
        assert_eq!(bindings.len(), 2);
    }

    #[test]
    fn normalized_and_extension_preflight_fail_closed() {
        let p = BigUint::from(5u32);
        let normalized_model = json!({
            "form": "B*y^2=x^3+A*x^2+x",
            "A": "0",
            "B": "1"
        });
        let normalized = json!({
            "ec1": "EC1P2Cfph000000000000",
            "curve_uid": "urn:ec-record:1:sha256:0000000000000000000000000000000000000000000000000000000000000000",
            "field": {
                "characteristic": 5,
                "degree": 1,
                "element_encoding": "hex integer modulo the characteristic",
                "representation": "prime"
            },
            "curve": {
                "model": "Montgomery",
                "coefficients": {"a": 0, "b": 1},
                "generator": ["0x0", "0x0"],
                "subgroup_order": "2"
            }
        });
        let (generator, annihilator) =
            validate_normalized_prime_generator(&normalized, &normalized_model, &p).unwrap();
        assert_eq!(annihilator, BigUint::from(2u32));
        assert_eq!(
            generator,
            NormalizedPrimeGenerator::Montgomery(PrimeMontgomeryPointP::Affine {
                x: BigUint::zero(),
                y: BigUint::zero(),
            })
        );
        let mut wrong_degree = normalized.clone();
        wrong_degree["field"]["degree"] = json!(2);
        let failure =
            validate_normalized_prime_generator(&wrong_degree, &normalized_model, &p).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "target_field_representation");

        let mut wrong_characteristic = normalized.clone();
        wrong_characteristic["field"]["characteristic"] = json!(7);
        let failure =
            validate_normalized_prime_generator(&wrong_characteristic, &normalized_model, &p)
                .unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "target_field_representation");

        let mut wrong_model = normalized.clone();
        wrong_model["curve"]["model"] = json!("Edwards");
        let failure =
            validate_normalized_prime_generator(&wrong_model, &normalized_model, &p).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "target_model_binding");

        let mut wrong_coefficient = normalized.clone();
        wrong_coefficient["curve"]["coefficients"]["b"] = json!(2);
        let failure =
            validate_normalized_prime_generator(&wrong_coefficient, &normalized_model, &p)
                .unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "target_model_binding");

        let mut off_normalized = normalized.clone();
        off_normalized["curve"]["generator"][1] = json!("0x1");
        assert_eq!(
            validate_normalized_prime_generator(&off_normalized, &normalized_model, &p)
                .unwrap_err()
                .status,
            "failed_invalid_target_generator"
        );

        let extension = checker::Field::Extension {
            p: p.clone(),
            low: vec![BigUint::from(2u32), BigUint::zero()],
        };
        let extension_representation = json!({
            "ec1": "EC1Q5D2Cfpkh000000000000",
            "curve_uid": "urn:ec-record:1:sha256:0000000000000000000000000000000000000000000000000000000000000000",
            "field": {
                "characteristic": 5,
                "degree": 2,
                "element_encoding": "decimal coefficient list [e_0, ..., e_{k-1}] of e_0 + e_1 t + ... + e_{k-1} t^{k-1} modulo the monic modulus",
                "modulus": [2, 0, 1],
                "representation": "polynomial"
            },
            "curve": {
                "model": "short Weierstrass",
                "coefficients": [
                    [0, 0],
                    [0, 0],
                    [0, 0],
                    [0, 0],
                    [1, 0]
                ],
                "generator": [[0, 0], [1, 0]],
                "subgroup_order": "3"
            }
        });
        let (_, order) = validate_extension_generator(
            &extension_representation,
            &extension,
            &BigUint::zero(),
            &BigUint::one(),
        )
        .unwrap();
        assert_eq!(order, BigUint::from(3u32));
        let mut wrong_extension_degree = extension_representation.clone();
        wrong_extension_degree["field"]["degree"] = json!(3);
        let failure = validate_extension_generator(
            &wrong_extension_degree,
            &extension,
            &BigUint::zero(),
            &BigUint::one(),
        )
        .unwrap_err();
        assert_eq!(failure.obligation, "target_field_binding");

        let mut wrong_extension_modulus = extension_representation.clone();
        wrong_extension_modulus["field"]["modulus"][0] = json!(3);
        let failure = validate_extension_generator(
            &wrong_extension_modulus,
            &extension,
            &BigUint::zero(),
            &BigUint::one(),
        )
        .unwrap_err();
        assert_eq!(failure.obligation, "target_field_binding");

        let mut wrong_extension_model = extension_representation.clone();
        wrong_extension_model["curve"]["coefficients"][4][0] = json!(2);
        let failure = validate_extension_generator(
            &wrong_extension_model,
            &extension,
            &BigUint::zero(),
            &BigUint::one(),
        )
        .unwrap_err();
        assert_eq!(failure.obligation, "target_model_binding");

        for malformed in [json!("0x0"), json!("00"), json!("-1"), json!("1.0")] {
            let mut malformed_decimal = extension_representation.clone();
            malformed_decimal["curve"]["generator"][0][0] = malformed;
            let failure = validate_extension_generator(
                &malformed_decimal,
                &extension,
                &BigUint::zero(),
                &BigUint::one(),
            )
            .unwrap_err();
            assert_eq!(failure.status, "failed_invalid_target_generator");
        }
        let quadratic_field = QuadraticField::try_new(5, [2, 0]).unwrap();
        let quadratic_cover = QuadraticCoverK2::try_new(
            quadratic_field.clone(),
            quadratic_field.zero(),
            quadratic_field.one(),
            quadratic_field.zero(),
        )
        .unwrap();
        let mut typed_extension_representation = extension_representation.clone();
        typed_extension_representation["curve"]["model"] = json!("short Weierstrass");
        typed_extension_representation["curve"]["coefficients"] =
            json!([[0, 0], [0, 0], [0, 0], [0, 0], [1, 0]]);
        let (typed_generator, typed_order) =
            validate_quadratic_generator(&typed_extension_representation, &quadratic_cover)
                .unwrap();
        assert_eq!(typed_order, BigUint::from(3u32));
        assert_eq!(
            typed_generator,
            QuadraticEllipticPointK2::Affine {
                x: quadratic_field.zero(),
                y: quadratic_field.one(),
            }
        );
        let supported = supported_quadratic_record(
            &quadratic_cover,
            &typed_extension_representation,
            &typed_generator,
            &typed_order,
        )
        .unwrap();
        assert_eq!(supported["status"], "supported_on_named_generated_subgroup");
        assert_eq!(supported["field"]["modulus_low"], json!(["2", "0"]));
        assert_eq!(
            supported["checks"]["degree_inverse_recovers_generator"],
            true
        );

        let mut changed_basis = typed_extension_representation.clone();
        changed_basis["field"]["modulus"][1] = json!(1);
        let failure = validate_quadratic_generator(&changed_basis, &quadratic_cover).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "target_field_binding");

        let mut changed_model = typed_extension_representation.clone();
        changed_model["curve"]["coefficients"][4][0] = json!(2);
        let failure = validate_quadratic_generator(&changed_model, &quadratic_cover).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "target_model_binding");

        let mut hexadecimal_basis_coordinate = typed_extension_representation.clone();
        hexadecimal_basis_coordinate["curve"]["generator"][0][0] = json!("0x0");
        let failure = validate_quadratic_generator(&hexadecimal_basis_coordinate, &quadratic_cover)
            .unwrap_err();
        assert_eq!(failure.status, "failed_invalid_target_generator");

        let mut noncanonical_extension = extension_representation.clone();
        noncanonical_extension["curve"]["generator"][0][0] = json!(5);
        assert_eq!(
            validate_extension_generator(
                &noncanonical_extension,
                &extension,
                &BigUint::zero(),
                &BigUint::one(),
            )
            .unwrap_err()
            .status,
            "failed_invalid_target_generator"
        );
        assert_eq!(
            prime_proof_status(&BigUint::from(9u32)),
            PrimeProofStatus::Composite
        );
    }

    #[test]
    fn quadratic_runtime_capacity_failure_is_structured_unsupported() {
        let wide = checker::Field::Extension {
            p: (BigUint::from(1u32) << 127usize) - BigUint::from(1u32),
            low: vec![BigUint::from(1u32), BigUint::zero()],
        };
        match quadratic_field_from_checker(&wide, "wide-control") {
            QuadraticRuntimeField::Unsupported(reason) => {
                assert!(reason.contains("does not fit the proved-u64 backend"));
            }
            QuadraticRuntimeField::NotQuadratic => panic!("quadratic field misclassified"),
            QuadraticRuntimeField::Supported(_) => panic!("wide field was silently admitted"),
        }

        let higher = checker::Field::Extension {
            p: BigUint::from(5u32),
            low: vec![BigUint::from(2u32), BigUint::zero(), BigUint::one()],
        };
        assert!(matches!(
            quadratic_field_from_checker(&higher, "higher-control"),
            QuadraticRuntimeField::NotQuadratic
        ));
    }

    fn small_normalized_representation(
        ec1: &str,
        model: &str,
        coefficients: Value,
        x: &str,
        y: &str,
        order: &str,
    ) -> Value {
        json!({
            "ec1": ec1,
            "curve_uid": "urn:ec-record:1:sha256:0000000000000000000000000000000000000000000000000000000000000000",
            "field": {
                "characteristic": 7,
                "degree": 1,
                "element_encoding": "hex integer modulo the characteristic",
                "representation": "prime"
            },
            "curve": {
                "model": model,
                "coefficients": coefficients,
                "generator": [x, y],
                "subgroup_order": order
            }
        })
    }

    fn normalization_metadata(a: &str, b: &str, shift: &str, scale: &str) -> Value {
        json!({
            "montgomery_A": a,
            "montgomery_B": b,
            "shift_A_over_3": shift,
            "edwards_scale": scale,
        })
    }

    #[test]
    fn normalized_metadata_and_source_polynomial_controls_fail_closed() {
        let p = BigUint::from(7u32);
        let model = json!({
            "form": "B*y^2=x^3+A*x^2+x",
            "A": "3",
            "B": "1",
        });
        let cover = normalized_runtime_cover(&model, &p, &BigUint::zero()).unwrap();
        for corrupted in [
            normalization_metadata("0x4", "0x1", "0x1", "0x1"),
            normalization_metadata("0x3", "0x2", "0x1", "0x1"),
            normalization_metadata("0x3", "0x1", "0x2", "0x1"),
            normalization_metadata("0x3", "0x1", "0x1", "0x2"),
        ] {
            let failure = validate_normalized_runtime_metadata(
                &cover,
                &BigUint::from(5u32),
                &BigUint::one(),
                &corrupted,
            )
            .unwrap_err();
            assert_eq!(failure.status, "failed_transfer_arithmetic");
            assert_eq!(failure.obligation, "normalized_cover_coefficients");
        }

        let source_coefficients = cover
            .source_curve()
            .f
            .coeffs
            .iter()
            .map(|coefficient| format!("0x{coefficient:x}"))
            .collect::<Vec<_>>();
        let mut graph_cover = json!({"record": {"f": source_coefficients}});
        validate_normalized_source_polynomial(&cover, &graph_cover, "small-control").unwrap();
        graph_cover["record"]["f"][6] = json!("0x2");
        let error = validate_normalized_source_polynomial(&cover, &graph_cover, "small-control")
            .unwrap_err();
        assert!(error.contains("normalized runtime source differs from graph cover"));
    }

    #[test]
    fn normalized_montgomery_supported_record_is_typed_and_recoverable() {
        let p = BigUint::from(7u32);
        let model = json!({
            "form": "B*y^2=x^3+A*x^2+x",
            "A": "3",
            "B": "1",
        });
        let representation = small_normalized_representation(
            "EC1P3Cfphe20cb33f3186",
            "Montgomery",
            json!({"a": 3, "b": 1}),
            "0x4",
            "0x2",
            "3",
        );
        let (generator, annihilator) =
            validate_normalized_prime_generator(&representation, &model, &p).unwrap();
        let cover = normalized_runtime_cover(&model, &p, &BigUint::zero()).unwrap();
        validate_normalized_runtime_metadata(
            &cover,
            &BigUint::from(5u32),
            &BigUint::one(),
            &normalization_metadata("0x3", "0x1", "0x1", "0x1"),
        )
        .unwrap();
        assert_eq!(
            cover.source_curve().f.coeffs,
            vec![
                BigUint::one(),
                BigUint::zero(),
                BigUint::from(5u32),
                BigUint::zero(),
                BigUint::zero(),
                BigUint::zero(),
                BigUint::one(),
            ]
        );
        let record =
            supported_normalized_record(&cover, &representation, &generator, &annihilator).unwrap();
        assert_eq!(record["status"], "supported_on_named_generated_subgroup");
        assert_eq!(
            record["claim_scope"],
            "named_generated_subgroup_of_exact_prime_order"
        );
        assert_eq!(record["target_coordinate_model"], "montgomery");
        assert_eq!(record["generator"]["model"], "montgomery");
        assert_eq!(record["coordinate_isomorphism"]["degree"], 1);
        assert_eq!(
            record["coordinate_isomorphism"]["status"],
            "branch_complete_implementation_with_named_generator_roundtrip_checked"
        );
        assert_eq!(record["map_degree"], 2);
        assert_eq!(record["checks"]["degree_inverse_recovers_generator"], true);
        assert_eq!(
            record["checks"]["recovery_compared_in_original_coordinates"],
            true
        );
    }

    #[test]
    fn normalized_projective_edwards_forms_are_typed_and_recoverable() {
        let p = BigUint::from(7u32);
        let cases = [
            (
                json!({
                    "form": "a*x^2+y^2=1+d*x^2*y^2",
                    "a": "5",
                    "d": "1",
                }),
                small_normalized_representation(
                    "EC1P3Cfphe20cb33f3186",
                    "TwistedEdwards",
                    json!({"a": 5, "d": 1}),
                    "0x2",
                    "0x2",
                    "3",
                ),
                normalization_metadata("0x3", "0x1", "0x1", "0x1"),
            ),
            (
                json!({
                    "form": "x^2+y^2=c^2*(1+d*x^2*y^2)",
                    "c": "2",
                    "d": "6",
                }),
                small_normalized_representation(
                    "EC1P3Cfphe20cb33f3186",
                    "Edwards",
                    json!({"c": 2, "d": 6}),
                    "0x3",
                    "0x1",
                    "3",
                ),
                normalization_metadata("0x4", "0x6", "0x6", "0x2"),
            ),
        ];
        for (model, representation, normalization) in cases {
            let (generator, annihilator) =
                validate_normalized_prime_generator(&representation, &model, &p).unwrap();
            let cover = normalized_runtime_cover(&model, &p, &BigUint::zero()).unwrap();
            validate_normalized_runtime_metadata(
                &cover,
                &BigUint::from(5u32),
                &BigUint::one(),
                &normalization,
            )
            .unwrap();
            let record =
                supported_normalized_record(&cover, &representation, &generator, &annihilator)
                    .unwrap();
            assert_eq!(record["status"], "supported_on_named_generated_subgroup");
            assert_eq!(record["target_coordinate_model"], "projective_edwards_p3");
            for field in [
                "generator",
                "typed_pushforward",
                "twice_generator",
                "recovered_generator",
            ] {
                assert_eq!(record[field]["model"], "projective_edwards_p3");
                assert_eq!(record[field]["kind"], "projective");
                for coordinate in ["x", "y", "z", "t"] {
                    assert!(record[field][coordinate]
                        .as_str()
                        .is_some_and(|value| value.starts_with("0x")));
                }
            }
            assert_eq!(record["coordinate_isomorphism"]["degree"], 1);
            assert_eq!(
                record["coordinate_isomorphism"]["status"],
                "branch_complete_implementation_with_named_generator_roundtrip_checked"
            );
            assert_eq!(record["map_degree"], 2);
            assert_eq!(
                record["checks"]["recovery_compared_in_original_coordinates"],
                true
            );
        }
    }

    #[test]
    fn normalized_supported_record_failure_controls_are_fail_closed() {
        let p = BigUint::from(7u32);
        let montgomery_model = json!({
            "form": "B*y^2=x^3+A*x^2+x",
            "A": "3",
            "B": "1",
        });
        let mut off_curve = small_normalized_representation(
            "EC1P3Cfphe20cb33f3186",
            "Montgomery",
            json!({"a": 3, "b": 1}),
            "0x4",
            "0x4",
            "3",
        );
        assert_eq!(
            validate_normalized_prime_generator(&off_curve, &montgomery_model, &p)
                .unwrap_err()
                .status,
            "failed_invalid_target_generator"
        );
        off_curve["curve"]["generator"] = json!(["0x7", "0x0"]);
        assert_eq!(
            validate_normalized_prime_generator(&off_curve, &montgomery_model, &p)
                .unwrap_err()
                .status,
            "failed_invalid_target_generator"
        );

        let twisted_model = json!({
            "form": "a*x^2+y^2=1+d*x^2*y^2",
            "a": "5",
            "d": "1",
        });
        let identity = small_normalized_representation(
            "EC1P3Cfphe20cb33f3186",
            "TwistedEdwards",
            json!({"a": 5, "d": 1}),
            "0x0",
            "0x1",
            "3",
        );
        let failure =
            validate_normalized_prime_generator(&identity, &twisted_model, &p).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_target_generator");
        assert!(failure.reason.contains("identity"));

        let order_two = small_normalized_representation(
            "EC1P2Cfph000000000000",
            "Montgomery",
            json!({"a": 3, "b": 1}),
            "0x0",
            "0x0",
            "2",
        );
        let (generator, annihilator) =
            validate_normalized_prime_generator(&order_two, &montgomery_model, &p).unwrap();
        let montgomery_cover =
            normalized_runtime_cover(&montgomery_model, &p, &BigUint::zero()).unwrap();
        let failure =
            supported_normalized_record(&montgomery_cover, &order_two, &generator, &annihilator)
                .unwrap_err();
        assert_eq!(failure.status, "unsupported_kernel_intersection");
        assert_eq!(failure.obligation, "kernel_intersection");

        let twisted = small_normalized_representation(
            "EC1P3Cfphe20cb33f3186",
            "TwistedEdwards",
            json!({"a": 5, "d": 1}),
            "0x2",
            "0x2",
            "3",
        );
        let (twisted_generator, twisted_order) =
            validate_normalized_prime_generator(&twisted, &twisted_model, &p).unwrap();
        let failure = supported_normalized_record(
            &montgomery_cover,
            &twisted,
            &twisted_generator,
            &twisted_order,
        )
        .unwrap_err();
        assert_eq!(failure.status, "failed_invalid_target_generator");
        assert!(failure.reason.contains("model differs"));
    }

    #[test]
    fn pin_pair_is_fail_closed_before_catalog_replay() {
        let error = verify_corpus(b"{}", b"", b"", Some(&"0".repeat(64)), None)
            .expect_err("unpaired pin must fail");
        assert!(error.contains("must be supplied together"));
    }

    #[test]
    fn valid_but_incomplete_named_subgroup_scope_uses_exit_one() {
        assert_eq!(semantic_exit_code(true), 0);
        assert_eq!(semantic_exit_code(false), 1);
        assert_eq!(
            verification_status(false),
            "verified_named_subgroup_incomplete"
        );
    }

    #[test]
    fn inverse_of_two_mod_odd_annihilator_is_exact() {
        for order in [3u32, 5, 29, 101] {
            let order = BigUint::from(order);
            let inverse = (&order + BigUint::one()) / 2u32;
            assert_eq!((&inverse * 2u32) % &order, BigUint::one());
        }
    }

    fn small_direct_representation() -> Value {
        json!({
            "ec1": "EC1P3Cfphe20cb33f3186",
            "curve_uid": "urn:ec-record:1:sha256:e20cb33f3186b70438ea6cbb73835323433b59250ccc521360aa8328a31c296c",
            "field": {
                "characteristic": 5,
                "degree": 1,
                "element_encoding": "hex integer modulo the characteristic",
                "representation": "prime"
            },
            "curve": {
                "model": "short Weierstrass",
                "coefficients": [0, 0, 0, 0, 1],
                "generator": ["0x0", "0x1"],
                "subgroup_order": "3"
            }
        })
    }

    #[test]
    fn direct_fixture_and_mutations_fail_closed() {
        let p = BigUint::from(5u32);
        let a = BigUint::zero();
        let b = BigUint::one();
        let cover = PrimeQuadraticCoverP::try_new(p.clone(), a.clone(), b.clone(), BigUint::zero())
            .unwrap();
        let representation = small_direct_representation();
        let (generator, annihilator) = direct_generator(&representation, &p, &a, &b).unwrap();
        let record =
            supported_direct_record(&cover, &representation, &generator, &annihilator).unwrap();
        assert_eq!(record["status"], "supported_on_named_generated_subgroup");
        assert_eq!(record["fiber_kind"], "ramified_repeated_support");
        assert_eq!(
            record["checks"]["target_generator_coordinates_canonical"],
            true
        );
        assert_eq!(record["checks"]["pullback_valid"], true);

        let mut changed_generator = representation.clone();
        changed_generator["curve"]["generator"][1] = json!("0x0");
        let failure = direct_generator(&changed_generator, &p, &a, &b).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_target_generator");
        assert_eq!(failure.obligation, "target_generator_membership");
        assert!(failure.reason.contains("not on the recorded target curve"));
        let failed = failed_record(&changed_generator, &failure).unwrap();
        assert_eq!(failed["status"], "failed_invalid_target_generator");
        assert_eq!(
            failed["failures"][0]["obligation"],
            "target_generator_membership"
        );

        let mut changed_order = representation.clone();
        changed_order["curve"]["subgroup_order"] = json!("5");
        let (generator, annihilator) = direct_generator(&changed_order, &p, &a, &b).unwrap();
        assert!(
            supported_direct_record(&cover, &changed_order, &generator, &annihilator)
                .unwrap_err()
                .reason
                .contains("does not kill")
        );

        let mut even_order = representation.clone();
        even_order["curve"]["subgroup_order"] = json!("2");
        let (generator, annihilator) = direct_generator(&even_order, &p, &a, &b).unwrap();
        let failure =
            supported_direct_record(&cover, &even_order, &generator, &annihilator).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "annihilator_kills_target_generator");
        assert!(failure.reason.contains("does not kill"));

        let order_two_cover = PrimeQuadraticCoverP::try_new(
            p.clone(),
            BigUint::one(),
            BigUint::zero(),
            BigUint::one(),
        )
        .unwrap();
        let order_two_representation = json!({
            "ec1": "EC1P2Cfph000000000000",
            "curve_uid": "urn:ec-record:1:sha256:0000000000000000000000000000000000000000000000000000000000000000",
            "field": {
                "characteristic": 5,
                "degree": 1,
                "element_encoding": "hex integer modulo the characteristic",
                "representation": "prime"
            },
            "curve": {
                "model": "short Weierstrass",
                "coefficients": [0, 0, 0, 1, 0],
                "generator": ["0x0", "0x0"],
                "subgroup_order": "2"
            }
        });
        let (order_two_generator, order_two_annihilator) = direct_generator(
            &order_two_representation,
            &p,
            &BigUint::one(),
            &BigUint::zero(),
        )
        .unwrap();
        let failure = supported_direct_record(
            &order_two_cover,
            &order_two_representation,
            &order_two_generator,
            &order_two_annihilator,
        )
        .unwrap_err();
        assert_eq!(failure.status, "unsupported_kernel_intersection");
        assert_eq!(failure.obligation, "kernel_intersection");
        assert!(failure.reason.contains("exact-order subgroup"));

        let mut changed_field = representation;
        changed_field["field"]["element_encoding"] = json!("coerced scalar");
        let failure = direct_generator(&changed_field, &p, &a, &b).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "target_field_representation");
        assert!(failure
            .reason
            .contains("unsupported direct-prime generator encoding"));
        let failed = failed_record(&changed_field, &failure).unwrap();
        assert_eq!(failed["status"], "failed_invalid_named_subgroup_data");
        assert_eq!(
            failed["failures"][0]["obligation"],
            "target_field_representation"
        );

        let mut changed_model = small_direct_representation();
        changed_model["curve"]["coefficients"][4] = json!(2);
        let failure = direct_generator(&changed_model, &p, &a, &b).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "target_model_binding");
        assert!(failure
            .reason
            .contains("differ from the linked target model"));

        let mut changed_order_encoding = small_direct_representation();
        changed_order_encoding["curve"]["subgroup_order"] = json!("0x3");
        let failure = direct_generator(&changed_order_encoding, &p, &a, &b).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "subgroup_order_encoding");

        let failure = BindingFailure::composite_field();
        assert_eq!(failure.status, "failed_invalid_named_subgroup_data");
        assert_eq!(failure.obligation, "deterministic_primality");
        assert_eq!(failure.reason, "field modulus is composite");

        let mut composite_order = small_direct_representation();
        composite_order["curve"]["subgroup_order"] = json!("9");
        let unsupported =
            unsupported_nonprime_order_record(&composite_order, &p, &BigUint::from(9u32)).unwrap();
        assert_eq!(
            unsupported["status"],
            "unsupported_nonprime_named_subgroup_order"
        );
        assert!(unsupported["reason"]
            .as_str()
            .unwrap()
            .contains("not a claim that the declared subgroup or transfer does not exist"));
        assert_eq!(unsupported["annihilator_primality"]["status"], "composite");

        assert_eq!(
            direct_map_status(PrimeProofStatus::Composite, 0, true, true, false),
            "failed_invalid_map_field_data"
        );
    }

    #[test]
    fn live_catalog_partition_and_membership_are_exact() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let registry = fs::read(root.join("docs/curves/registry.json")).unwrap();
        let graph = fs::read(root.join("docs/curves/cover-links.yaml")).unwrap();
        let (corpus, all_named_subgroup_records_supported) = odd_transfer_catalog(
            &registry,
            &graph,
            "0000000000000000000000000000000000000000",
            "test-toolchain",
            "CRYPTO_BUILD_GIT_COMMIT",
        )
        .unwrap();
        assert!(!all_named_subgroup_records_supported);
        assert_eq!(
            corpus["summary"],
            json!({
                "odd_maps": 33_697,
                "direct_prime_maps": 32_262,
                "normalized_prime_maps": 30,
                "odd_extension_maps": 1_405,
                "quadratic_extension_maps": 63,
                "unsupported_higher_extension_maps": 1_342,
                "maps_with_named_subgroups": 1_078,
                "maps_without_named_subgroups": 32_619,
                "named_subgroup_records": 1_084,
                "supported_named_subgroup_records": 818,
                "supported_quadratic_extension_named_subgroup_records": 2,
                "supported_ramified_repeated_support_records": 152,
                "supported_ordinary_fiber_records": 666,
                "unsupported_without_primality_certificate": 258,
                "unsupported_nonprime_named_subgroup_order": 0,
                "unsupported_kernel_intersection": 0,
                "unsupported_normalized_target_transfer_backend": 0,
                "unsupported_odd_extension_field_transfer_backend": 7,
                "unsupported_odd_higher_extension_degree_transfer_backend": 7,
                "unsupported_odd_quadratic_extension_backend_limit": 0,
                "failed_invalid_target_generator": 1,
                "failed_invalid_named_subgroup_data": 0,
                "failed_transfer_arithmetic": 0,
            })
        );
        assert_eq!(
            corpus["membership"]["odd_maps_sha256"],
            "96d30325631f38d5a9130bc7ea12c104e42e36112b33081cbc8e70cfd356404a"
        );
        assert_eq!(
            corpus["membership"]["all_bindings_sha256"],
            "063dfdd4129029636d8959d340f4de9505985274d62435d498b01e41ca0a8565"
        );
        assert_eq!(
            corpus["membership"]["supported_bindings_sha256"],
            "576a6d196ee29bdbf438c2cee30a65bf84d2eea3909cfb799fa0df805ecf63ee"
        );
        assert_eq!(
            corpus["membership"]["supported_direct_bindings_sha256"],
            "576a6d196ee29bdbf438c2cee30a65bf84d2eea3909cfb799fa0df805ecf63ee"
        );
        assert_eq!(
            corpus["membership"]["supported_direct_bindings_sha256"],
            corpus["membership"]["supported_bindings_sha256"]
        );
        assert_eq!(
            corpus["membership"]["supported_prime_field_bindings_sha256"],
            "d66639bc0e76014e5ff74ad6d479c46dec21313167656e1920d59150d1096328"
        );
        assert_ne!(
            corpus["membership"]["supported_prime_field_bindings_sha256"],
            corpus["membership"]["supported_bindings_sha256"]
        );
        assert_eq!(
            corpus["membership"]["supported_quadratic_extension_bindings_sha256"],
            "ce16e93637e554fd82b9e1f3ad0e541260b3610a3e889d60f5ec5c8714b73a66"
        );
        assert_eq!(
            corpus["membership"]["unsupported_or_failed_direct_bindings_sha256"],
            "f0a608dbc408db7e7f28b1fc7ae1b1568da15368801a460f4f47bb32482c9569"
        );
        assert_eq!(
            corpus["membership"]["unsupported_primality_bindings_sha256"],
            "1c4a01ed1d79a9896c4bda0a6a603140d8ad3a1c4daafedbe55f1db0dee612aa"
        );
        assert_eq!(
            corpus["membership"]["unsupported_nonprime_order_bindings_sha256"],
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            corpus["membership"]["unsupported_kernel_intersection_bindings_sha256"],
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            corpus["membership"]["unsupported_normalized_bindings_sha256"],
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            corpus["membership"]["unsupported_extension_bindings_sha256"],
            "f96112a65b0f6801f608e8e87e0d4ac1ceb709010734acfe07e44a3e8aacf814"
        );
        assert_eq!(
            corpus["membership"]["unsupported_higher_extension_bindings_sha256"],
            "f96112a65b0f6801f608e8e87e0d4ac1ceb709010734acfe07e44a3e8aacf814"
        );
        assert_eq!(
            corpus["membership"]["unsupported_quadratic_backend_bindings_sha256"],
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            corpus["membership"]["failed_invalid_data_bindings_sha256"],
            "d591b72e559804ad8813b9cbe1ebfb43acc1de627fea1c1f586dc1d7a9bd8c41"
        );
        assert_eq!(
            corpus["membership"]["failed_transfer_arithmetic_bindings_sha256"],
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            corpus["scope"]["normalized_target_backend"],
            "montgomery_and_projective_edwards_typed_composed_runtime_implemented_live_rows_primality_gated"
        );
        assert_eq!(
            corpus["scope"]["normalized_supported_record_certificate"],
            "integrated_for_deterministically_admitted_exact_prime_order_named_subgroups"
        );
        assert_eq!(corpus["scope"]["scaling_support"], "not_assessed");
        assert_eq!(corpus["scope"]["transfer_costs"], "not_measured");
        let graph_value: Value = serde_json::from_slice(&graph).unwrap();
        let records_by_map = corpus["records"]
            .as_array()
            .unwrap()
            .iter()
            .map(|record| (record["map_uid"].as_str().unwrap(), record))
            .collect::<BTreeMap<_, _>>();
        let mut montgomery_maps = 0usize;
        let mut edwards_maps = 0usize;
        let mut montgomery_bindings = BTreeSet::new();
        let mut edwards_bindings = BTreeSet::new();
        for row in graph_value["curves"].as_array().unwrap() {
            let model: Value = serde_json::from_str(row["model_json"].as_str().unwrap()).unwrap();
            let form = model["form"].as_str().unwrap();
            let is_montgomery = form == "B*y^2=x^3+A*x^2+x";
            let is_edwards = matches!(form, "a*x^2+y^2=1+d*x^2*y^2" | "x^2+y^2=c^2*(1+d*x^2*y^2)");
            if !is_montgomery && !is_edwards {
                continue;
            }
            let map_uid = row["cover_links"][0]["map_uid"].as_str().unwrap();
            let record = records_by_map[map_uid];
            let membership = if is_montgomery {
                montgomery_maps += 1;
                assert_eq!(
                    record["status"],
                    "unsupported_without_primality_certificate"
                );
                &mut montgomery_bindings
            } else {
                edwards_maps += 1;
                assert_eq!(
                    record["status"],
                    "unsupported_without_primality_certificate"
                );
                &mut edwards_bindings
            };
            for subgroup in record["named_subgroups"].as_array().unwrap() {
                assert_eq!(
                    subgroup["status"],
                    "unsupported_without_primality_certificate"
                );
                let reason = subgroup["reason"].as_str().unwrap();
                assert!(reason.contains("outside the accepted deterministic proof range"));
                assert!(reason.contains("composed certificate path is implemented"));
            }
            for representation in row["representations"].as_array().unwrap() {
                membership.insert(binding_membership_line(map_uid, representation).unwrap());
            }
        }
        assert_eq!((montgomery_maps, montgomery_bindings.len()), (6, 7));
        assert_eq!((edwards_maps, edwards_bindings.len()), (24, 15));
        assert_eq!(
            membership_digest(&montgomery_bindings),
            "dc3677987a113316d7abb6b4529b0035d7b3250c49f3575d158bedb71664cc01"
        );
        assert_eq!(
            membership_digest(&edwards_bindings),
            "492d04af25b7b6bb0f06efb1c1f6603c579af97963bb73549452bf2c5e8f67d4"
        );
        montgomery_bindings.extend(edwards_bindings);
        assert_eq!(
            membership_digest(&montgomery_bindings),
            "e6030c86de8bea5b1504ea662368518057a784be88fd7c7f77e035f6edb3b22e"
        );

        let mut quadratic_maps = 0usize;
        let mut higher_extension_maps = 0usize;
        let mut supported_quadratic_ec1 = BTreeSet::new();
        let mut unsupported_higher_bindings = 0usize;
        for row in graph_value["curves"].as_array().unwrap() {
            let model: Value = serde_json::from_str(row["model_json"].as_str().unwrap()).unwrap();
            let Some(extension_degree) = model["k"].as_str() else {
                continue;
            };
            let map_uid = row["cover_links"][0]["map_uid"].as_str().unwrap();
            let record = records_by_map[map_uid];
            if extension_degree == "2" {
                quadratic_maps += 1;
                assert_eq!(record["family"], "odd_extension_quadratic_pullback_v1");
                assert_eq!(
                    record["status"],
                    if row["representations"].as_array().unwrap().is_empty() {
                        "supported_map_no_named_subgroup"
                    } else {
                        "supported_map_all_named_subgroups"
                    }
                );
                for subgroup in record["named_subgroups"].as_array().unwrap() {
                    assert_eq!(subgroup["status"], "supported_on_named_generated_subgroup");
                    assert_eq!(subgroup["field"]["degree"], 2);
                    assert_ne!(subgroup["field"]["modulus_low"][1], "0");
                    assert_eq!(
                        subgroup["checks"]["exact_recorded_quadratic_basis_retained"],
                        true
                    );
                    assert_eq!(
                        subgroup["checks"]["annihilator_kills_target_generator"],
                        true
                    );
                    assert_eq!(subgroup["checks"]["annihilator_kills_pullback"], true);
                    assert_eq!(
                        subgroup["checks"]["pull_push_equals_degree_times_generator"],
                        true
                    );
                    assert_eq!(
                        subgroup["checks"]["degree_inverse_recovers_generator"],
                        true
                    );
                    supported_quadratic_ec1.insert(subgroup["ec1"].as_str().unwrap());
                }
            } else {
                higher_extension_maps += 1;
                assert_eq!(
                    record["status"],
                    "unsupported_odd_higher_extension_degree_transfer_backend"
                );
                for subgroup in record["named_subgroups"].as_array().unwrap() {
                    unsupported_higher_bindings += 1;
                    assert_eq!(
                        subgroup["status"],
                        "unsupported_odd_higher_extension_degree_transfer_backend"
                    );
                    assert!(subgroup["reason"]
                        .as_str()
                        .unwrap()
                        .contains("not evidence that a higher-degree transfer does not exist"));
                }
            }
        }
        assert_eq!((quadratic_maps, higher_extension_maps), (63, 1_342));
        assert_eq!(unsupported_higher_bindings, 7);
        assert_eq!(
            supported_quadratic_ec1,
            BTreeSet::from([
                "EC1Q2147483647D2Cfpkhf7a0a063fa34",
                "EC1Q34359738421D2Cfpkh988322aa091b",
            ])
        );

        let failed = corpus["records"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|record| record["named_subgroups"].as_array().unwrap())
            .filter(|record| record["status"] == "failed_invalid_target_generator")
            .collect::<Vec<_>>();
        assert_eq!(failed.len(), 1);
        assert_eq!(failed[0]["ec1"], "EC1P224Cfph4cfa5ca71ead");
        assert_eq!(
            failed[0]["failures"][0]["obligation"],
            "target_generator_membership"
        );
        assert!(failed[0]["reason"]
            .as_str()
            .unwrap()
            .contains("not on the recorded target curve"));
    }
}
