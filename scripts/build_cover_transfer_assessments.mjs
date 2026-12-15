#!/usr/bin/env node

import { createHash } from "node:crypto";
import { readFile, writeFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";
import { dirname, resolve } from "node:path";
import { catalogSnapshotBytes, legacyFormulaSnapshotBytes } from "./catalog_snapshot.mjs";

const SCRIPT_DIR = dirname(fileURLToPath(import.meta.url));
const ROOT = resolve(SCRIPT_DIR, "..");
const OUTPUT_PATH = "docs/curves/cover-transfer-assessments.json";
const ASSESSMENT_DATE = "2026-11-18";
const CATALOG_COMMIT = "728304718cb0ab6df70da620a908a5f76f175293";
const LEGACY_FORMULA_COMMIT = "0c82a7dd1d1e6e3c847b49f8446d29d405beb0c5";
const MAP_HASH_DOMAIN = "cover-transfer-assessments/v2/map_base";
const SUBGROUP_HASH_DOMAIN = "cover-transfer-assessments/v2/subgroup_base";
const U64_EXCLUSIVE_BOUND = 1n << 64n;
const PSI13_EXCLUSIVE_BOUND = 3317044064679887385961981n;
const DETERMINISTIC_U64_BASES = [
  2n,
  325n,
  9375n,
  28178n,
  450775n,
  9780504n,
  1795265022n,
];
const PRIME_BASES_THROUGH_53 = [
  2n,
  3n,
  5n,
  7n,
  11n,
  13n,
  17n,
  19n,
  23n,
  29n,
  31n,
  37n,
  41n,
  43n,
  47n,
  53n,
];

function sha256Bytes(value) {
  return createHash("sha256").update(value).digest("hex");
}

function canonicalJson(value) {
  if (Array.isArray(value)) {
    return `[${value.map(canonicalJson).join(",")}]`;
  }
  if (value !== null && typeof value === "object") {
    return `{${Object.keys(value)
      .sort(compareText)
      .map((key) => `${JSON.stringify(key)}:${canonicalJson(value[key])}`)
      .join(",")}}`;
  }
  return JSON.stringify(value);
}

function membershipHash(domain, members) {
  return sha256Bytes(`${domain}\0${JSON.stringify(members)}`);
}

async function readJson(path) {
  return JSON.parse(catalogSnapshotBytes(ROOT, path, CATALOG_COMMIT).toString("utf8"));
}

async function fileHash(path) {
  return sha256Bytes(catalogSnapshotBytes(ROOT, path, CATALOG_COMMIT));
}

function assert(condition, message) {
  if (!condition) {
    throw new Error(message);
  }
}

function compareText(left, right) {
  if (left < right) return -1;
  if (left > right) return 1;
  return 0;
}

function modularPower(base, exponent, modulus) {
  let result = 1n;
  let factor = base % modulus;
  let power = exponent;
  while (power > 0n) {
    if ((power & 1n) === 1n) result = (result * factor) % modulus;
    factor = (factor * factor) % modulus;
    power >>= 1n;
  }
  return result;
}

function passesStrongMillerRabin(n, base) {
  const reducedBase = base % n;
  if (reducedBase === 0n) return true;
  let oddPart = n - 1n;
  let twos = 0;
  while ((oddPart & 1n) === 0n) {
    oddPart >>= 1n;
    twos += 1;
  }
  let residue = modularPower(reducedBase, oddPart, n);
  if (residue === 1n || residue === n - 1n) return true;
  for (let index = 1; index < twos; index += 1) {
    residue = (residue * residue) % n;
    if (residue === n - 1n) return true;
  }
  return false;
}

// Keep the generated ledger's catalog partition byte-for-byte aligned with
// src/prime_hyperelliptic/primality.rs. Passing the wide screen proves
// primality only below the strict Sorenson--Webster psi_13 bound.
function primeProofStatus(decimal) {
  const n = BigInt(decimal);
  if (n < 2n) return "composite";
  if (n === 2n || n === 3n) return "proved_u64";
  if ((n & 1n) === 0n) return "composite";
  if (n < U64_EXCLUSIVE_BOUND) {
    return DETERMINISTIC_U64_BASES.every((base) =>
      passesStrongMillerRabin(n, base)
    )
      ? "proved_u64"
      : "composite";
  }
  for (const base of PRIME_BASES_THROUGH_53) {
    if (n === base) return "proved_u64";
    if (n % base === 0n) return "composite";
  }
  if (!PRIME_BASES_THROUGH_53.every((base) => passesStrongMillerRabin(n, base))) {
    return "composite";
  }
  return n < PSI13_EXCLUSIVE_BOUND
    ? "proved_psi13"
    : "unsupported_without_primality_certificate";
}

function assertPrimeProofGateControls() {
  assert(primeProofStatus("59") === "proved_u64", "u64 prime control");
  assert(primeProofStatus("15") === "composite", "u64 composite control");
  assert(
    primeProofStatus("5902977611310272157103") === "proved_psi13",
    "psi13 pilot-prime control",
  );
  assert(
    primeProofStatus("318665857834031151167461") === "composite",
    "psi12 pseudoprime must be rejected by the psi13 bases",
  );
  assert(
    primeProofStatus("3317044064679887385962123") ===
      "unsupported_without_primality_certificate",
    "above-psi13 probable-prime control",
  );
}

function sortedUnique(values, label) {
  const sorted = [...values].sort(compareText);
  assert(new Set(sorted).size === sorted.length, `${label} contains duplicates`);
  return sorted;
}

function sortedUniqueTriples(values, label) {
  const sorted = [...values].sort((left, right) =>
    compareText(JSON.stringify(left), JSON.stringify(right)),
  );
  assert(
    new Set(sorted.map((value) => JSON.stringify(value))).size === sorted.length,
    `${label} contains duplicates`,
  );
  return sorted;
}

function sortedRecord(entries) {
  return Object.fromEntries([...entries].sort(([left], [right]) => compareText(left, right)));
}

function targetDeclaredFieldRecord(model) {
  if (model.field.startsWith("f2m-")) {
    return { label: model.field, modulus: model.modulus };
  }
  if (model.field.startsWith("fpk-")) {
    return {
      label: model.field,
      p: String(model.p),
      modulus: model.modulus.map(String),
    };
  }
  assert(model.field.startsWith("fp-"), `unsupported target field label ${model.field}`);
  return { label: model.field, p: String(model.p) };
}

function declaredFieldBinding(record) {
  const fieldUid = `urn:declared-field:1:sha256:${sha256Bytes(canonicalJson(record))}`;
  const binary = record.label.match(/^f2m-([1-9][0-9]*)-/u);
  if (binary !== null) {
    return {
      field_uid: fieldUid,
      record,
      characteristic: "2",
      extension_degree: Number(binary[1]),
      representation: "binary_polynomial_extension",
    };
  }
  const extension = record.label.match(/^fpk-([1-9][0-9]*)-([1-9][0-9]*)-/u);
  if (extension !== null) {
    assert(String(record.p) === extension[1], `${record.label}: characteristic mismatch`);
    assert(record.modulus.length === Number(extension[2]), `${record.label}: modulus degree mismatch`);
    return {
      field_uid: fieldUid,
      record,
      characteristic: String(record.p),
      extension_degree: Number(extension[2]),
      representation: "odd_polynomial_extension",
    };
  }
  assert(record.label === `fp-${record.p}`, `${record.label}: prime-field label mismatch`);
  return {
    field_uid: fieldUid,
    record,
    characteristic: String(record.p),
    extension_degree: 1,
    representation: "prime",
  };
}

const obligations = [
  {
    id: "current_fixed_f8_cryptanalysis_mirror",
    description:
      "Mirror or integrate the exact fixed-GF(8) arbitrary-class norm into cryptanalysis and attach a current-source parity, test, and CI receipt.",
    status: "unknown",
  },
  {
    id: "independent_map_oracle",
    description:
      "Extend the separately implemented F2 20-class pilot to the full fixed-GF(8) 486-class source law and then to representative catalog fields; the F2 pilot alone is not a catalog-wide map oracle.",
    status: "unknown",
  },
  {
    id: "prime_balanced_jacobian",
    description:
      "Extend the implemented direct-prime balanced two-infinity arithmetic and induced maps to extension fields and independently validate the source law and both composition identities.",
    status: "unknown",
  },
  {
    id: "prime_primality_certificates",
    description:
      "Add verified primality-certificate ingestion for direct prime moduli at or above the strict psi_13 bound; passing a fixed-base screen outside that bound is not proof.",
    status: "unknown",
  },
  {
    id: "normalized_prime_transfer_backend",
    description:
      "Implement and verify induced maps through the catalog Montgomery and Edwards normalizations, including affine exceptional points and projective behavior; the current CLI fails closed.",
    status: "unknown",
  },
  {
    id: "catalog_exact_subgroup_order",
    description:
      "Attach proof-grade exact-order evidence (including primality/factorization evidence where required) to every numeric EC1 subgroup-order claim.",
    status: "unknown",
  },
  {
    id: "catalog_generator_validation",
    description:
      "Replay generator membership and catalog-order annihilation for every linked odd-characteristic EC1 representation.",
    status: "unknown",
  },
  {
    id: "catalog_wide_packaged_binary",
    description:
      "Build and publish a standalone artifact that accepts every currently supported catalog input form, including odd-characteristic extension fields and normalized target models, then replay all 15,791 direct commands against that exact artifact.",
    status: "unknown",
  },
  {
    id: "coordinate_controls",
    description:
      "Add coordinate-isomorphism commutation controls for maps and divisor representations.",
    status: "unknown",
  },
  {
    id: "extension_descent",
    description:
      "Assess descent from each declared odd-characteristic extension field; same-declared-field cover geometry is not a descent certificate.",
    status: "unknown",
  },
  {
    id: "refresh_formula_inventory",
    description:
      "Regenerate jacobian-transfers.json against the current registry and preserve modeled formulas separately from transfer certificates.",
    status: "unknown",
  },
  {
    id: "full_solver",
    description:
      "If pursued separately, require genuine Jacobian relations, verified linear algebra and target decomposition, independent output checks, and complete preprocessing/failure/duplicate/memory/runtime accounting.",
    status: "unknown",
  },
];

const resultTemplates = {
  "map.geometry.catalog-supported": {
    status: "supported",
    scope:
      "Every exact map UID in the selected profile, over its declared field and subject to the catalog's explicit field-validity boundary.",
    rationale:
      "The generated HC1/CV1 row records an explicit source, target, formula, degree, and verified-over-declared-field geometry certificate.",
    evidence_refs: [
      "docs/curves/covers.json",
      "docs/curves/cover-links.yaml",
      "src/bin/curve_cover_check/checker.rs",
      "docs/curves/COVERS.md",
    ],
  },
  "map.binary-construction.supported": {
    status: "supported",
    scope:
      "Ordinary binary Weierstrass targets in the 165-row cubic-pullback profile, with exact Rabin-validated polynomial-basis fields and nonzero b.",
    rationale:
      "The uniform constructor emits H: v^2+u^2v=u^7+a*u^4+sqrt(b)*u and phi(u,v)=(u^3,u*v+sqrt(b)); all profile members match those coefficients, and the current source-level standalone constructor accepts every member of this profile.",
    evidence_refs: [
      "src/binary_ecc/cover_transfer.rs",
      "src/bin/curve_cover_check/checker.rs",
      "src/bin/hyperelliptic_cover.rs#every_current_catalog_model_reaches_the_standalone_constructor",
      "docs/curves/covers.json",
    ],
  },
  "map.binary-jacobian.supported": {
    status: "supported",
    scope:
      "Canonical reduced Mumford divisors for the one-rational-infinity binary source family.",
    rationale:
      "The checked implementation provides validity, reduction, equality, negation, addition, and scalar multiplication for this model boundary.",
    evidence_refs: [
      "src/binary_ecc/hyperelliptic.rs",
      "research/hyperelliptic_cover_infrastructure_20261006/evidence.json",
    ],
  },
  "map.binary-pullback.supported": {
    status: "supported",
    scope:
      "Rational elliptic point classes [P]-[O], including infinity and the ramified exceptional fiber, for the binary cubic family.",
    rationale:
      "The typed API constructs checked reduced Mumford representatives with an explicit generic and exceptional branch.",
    evidence_refs: ["src/binary_ecc/cover_transfer.rs#pullback_point_class"],
  },
  "map.binary-typed-pushforward.supported": {
    status: "supported",
    scope:
      "Rational source points and the implementation's own typed pullback witnesses; not arbitrary Jacobian classes.",
    rationale:
      "The implementation maps source points and evaluates its ramification-aware formal fiber witness on this bounded domain.",
    evidence_refs: ["src/binary_ecc/cover_transfer.rs"],
  },
  "map.binary-composition.supported": {
    status: "supported",
    scope:
      "phi_* phi^*=[3] on the implementation's typed rational point-class domain for the binary cubic family.",
    rationale:
      "The native composition certificate includes identity, exceptional, and generic fibers; the catalog-wide subgroup replay exercises every linked binary generator.",
    evidence_refs: [
      "src/binary_ecc/cover_transfer.rs#pull_push_composition_certificate",
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
    ],
  },
  "map.independent-oracle.unknown": {
    status: "unknown",
    scope:
      "Independent pullback additivity and composition replay for every exact catalog member.",
    rationale:
      "A separately implemented F2 oracle exhausts 20 source classes, 400 sums, 8,000 associativity triples, both induced maps, and both composition identities for one prime-field specialization of the binary formula. It is deliberately partial: it is not the fixed-GF(8) 486-class oracle and does not cover every exact catalog member.",
    evidence_refs: ["tests/binary_cover_transfer_f2_source_oracle.rs"],
    obligation_id: "independent_map_oracle",
  },
  "map.binary-arbitrary-pushforward.supported": {
    status: "supported",
    scope:
      "Arbitrary reduced Mumford classes of degree at most three for every catalog binary cubic cover, including irreducible degree-two and degree-three support.",
    rationale:
      "The public entry point factors the support over the base field, evaluates nonsplit points in the corresponding residue field, and traces Frobenius orbits to the elliptic target. The fixed-GF(8) replay cross-checks map values on all 486 classes but still uses production source addition; the separate F2 pilot supplies a genuinely independent source law only for its 20-class specialization.",
    evidence_refs: [
      "src/binary_ecc/cover_transfer.rs#pushforward_arbitrary_jacobian_class",
      "src/binary_ecc/cover_transfer.rs#image_endomorphism_certificate",
      "src/binary_ecc/cover_transfer.rs#torsion_projector_certificate",
    ],
  },
  "map.prime-construction.supported": {
    status: "supported",
    scope:
      "Odd-characteristic quadratic-pullback rows over their declared prime field, with base-field primality retained as an explicit input assumption.",
    rationale:
      "The constructor chooses the first c in {0,1,2,3} with F(c) nonzero, then emits the monic squarefree sextic F(u^2+c), degree-two formula (u,v)->(u^2+c,v), and two rational infinity points; the current source-level standalone constructor accepts every member of this profile.",
    evidence_refs: [
      "src/bin/curve_cover_check/checker.rs",
      "src/bin/hyperelliptic_cover.rs#every_current_catalog_model_reaches_the_standalone_constructor",
      "docs/curves/covers.json",
      "docs/curves/COVERS.md",
    ],
  },
  "map.prime-normalization.supported": {
    status: "supported",
    scope:
      "The 30 odd-prime rows whose catalog certificate includes an explicit degree-one target-model map.",
    rationale:
      "Each member binds the short-Weierstrass cover target to its catalog Montgomery or Edwards representation through a verified algebraic identity.",
    evidence_refs: [
      "docs/curves/covers.json",
      "src/bin/curve_cover_check/checker.rs",
    ],
  },
  "map.direct-target.not-applicable": {
    status: "not_applicable",
    scope: "Rows whose cover target is already the catalog's short-Weierstrass model.",
    rationale: "No auxiliary degree-one target normalization is required for these rows.",
    evidence_refs: [],
  },
  "map.extension-construction.supported": {
    status: "supported",
    scope:
      "Odd-characteristic quadratic-pullback rows over declared polynomial-basis extensions, conditional on the stated base-prime input assumption.",
    rationale:
      "The catalog proves the extension modulus irreducible by Rabin and verifies the cover and map over that same declared extension field; the current source-level standalone constructor accepts every member of this profile.",
    evidence_refs: [
      "src/bin/curve_cover_check/checker.rs",
      "src/bin/hyperelliptic_cover.rs#every_current_catalog_model_reaches_the_standalone_constructor",
      "docs/curves/covers.json",
      "docs/curves/COVERS.md",
    ],
  },
  "map.prime-balanced.supported": {
    status: "supported",
    scope:
      "Direct short-Weierstrass prime-field quadratic covers whose modulus is proved either by the deterministic u64 test or by the strict p < 3317044064679887385961981 psi_13 theorem gate.",
    rationale:
      "The separate split-sextic backend supplies canonical balanced (u,v,n_plus) representatives with validation, reduction, equality, negation, addition, and scalar multiplication for monic squarefree genus-two sextics with two labelled rational infinities.",
    evidence_refs: [
      "src/prime_hyperelliptic/balanced.rs",
      "src/prime_hyperelliptic/primality.rs",
    ],
  },
  "map.prime-pullback.supported": {
    status: "supported",
    scope:
      "Rational point classes on supported direct short-Weierstrass prime-field targets, including identity and ramified fibers.",
    rationale:
      "The checked direct-prime cover API constructs and validates the balanced pullback class for pi(u,v)=(u^2+c,v).",
    evidence_refs: ["src/prime_hyperelliptic/cover_transfer.rs#pullback_point_class"],
  },
  "map.prime-pushforward.supported": {
    status: "supported",
    scope:
      "Every canonical balanced genus-two class accepted by the supported direct-prime backend.",
    rationale:
      "The checked API evaluates the norm of the balanced support polynomial and returns a validated point on the direct short-Weierstrass target.",
    evidence_refs: [
      "src/prime_hyperelliptic/cover_transfer.rs#pushforward_arbitrary_balanced_class",
    ],
  },
  "map.prime-composition.supported": {
    status: "supported",
    scope:
      "Validated inputs in the supported direct-prime backend: pi_*pi^*=[2] on target point classes and pi^*pi_*=1+deck_* on canonical balanced source classes.",
    rationale:
      "The implementation exposes checked certificates for both exact functorial identities, including infinity, ramification, shared support, and non-deck-invariant controls.",
    evidence_refs: [
      "src/prime_hyperelliptic/cover_transfer.rs#pull_push_composition_certificate",
      "src/prime_hyperelliptic/cover_transfer.rs#push_pull_composition_certificate",
    ],
  },
  "map.prime-proof-backend.refuted": {
    status: "refuted",
    scope:
      "Claim that the balanced direct-prime backend accepts a probable-prime modulus at or above the exclusive psi_13 bound without a separate primality certificate.",
    rationale:
      "The shared proof gate returns unsupported_without_primality_certificate outside its theorem range, even when all configured strong Miller--Rabin bases pass. A witness still establishes compositeness.",
    evidence_refs: [
      "src/prime_hyperelliptic/primality.rs",
      "src/prime_hyperelliptic/balanced.rs",
    ],
    obligation_id: "prime_primality_certificates",
  },
  "map.prime-proof-transfer.refuted": {
    status: "refuted",
    scope:
      "Claim that induced maps execute for a direct prime-field row whose modulus lacks a deterministic u64 or strict psi_13 proof.",
    rationale:
      "Construction geometry remains recorded, but the runtime constructor and transfer command fail closed with unsupported_without_primality_certificate.",
    evidence_refs: [
      "src/prime_hyperelliptic/primality.rs",
      "src/prime_hyperelliptic/cover_transfer.rs",
      "src/bin/hyperelliptic_cover.rs",
    ],
    obligation_id: "prime_primality_certificates",
  },
  "map.prime-normalized-transfer.refuted": {
    status: "refuted",
    scope:
      "Claim that short-Weierstrass induced-map coordinates are accepted as coordinates on the original catalog Montgomery or Edwards target.",
    rationale:
      "The standalone CLI and sweeper explicitly return unsupported_normalized_target_transfer_backend. The algebraic degree-one normalization certificate proves geometry but does not supply an all-point induced-map adapter or exceptional-point handling.",
    evidence_refs: [
      "src/bin/hyperelliptic_cover.rs",
      "src/bin/curve_transfer_sweep.rs",
      "src/bin/curve_cover_check/models.rs",
    ],
    obligation_id: "normalized_prime_transfer_backend",
  },
  "map.prime-extension-balanced.refuted": {
    status: "refuted",
    scope:
      "Claim that the current balanced backend accepts the catalog's odd-characteristic polynomial-basis extension fields.",
    rationale:
      "The balanced representation and arithmetic currently operate only over checked prime fields; extension-field cover geometry does not instantiate that backend.",
    evidence_refs: [
      "src/prime_hyperelliptic/balanced.rs",
      "src/bin/hyperelliptic_cover.rs",
    ],
    obligation_id: "prime_balanced_jacobian",
  },
  "map.prime-extension-transfer.refuted": {
    status: "refuted",
    scope:
      "Claim that the current induced-map implementation accepts the catalog's odd-characteristic polynomial-basis extension fields.",
    rationale:
      "The checked induced maps use BigUint prime-field arithmetic and the standalone command reports the extension-field transfer backend as unimplemented.",
    evidence_refs: [
      "src/prime_hyperelliptic/cover_transfer.rs",
      "src/bin/hyperelliptic_cover.rs",
    ],
    obligation_id: "prime_balanced_jacobian",
  },
  "map.same-field.not-applicable": {
    status: "not_applicable",
    scope:
      "Cover, map, and elliptic target are defined over the same declared field.",
    rationale:
      "The construction introduces no additional field extension, so extension-to-source descent is not a transfer step.",
    evidence_refs: [],
  },
  "map.extension-descent.unknown": {
    status: "unknown",
    scope:
      "Descent from the declared odd-characteristic extension field to a proper subfield.",
    rationale:
      "The cover is verified over the same declared extension as its target; no proper-subfield descent or subgroup compatibility certificate was attempted.",
    evidence_refs: [],
    obligation_id: "extension_descent",
  },
  "map.advantage.unknown": {
    status: "unknown",
    scope:
      "End-to-end discrete-log cost relative to a matched generic baseline.",
    rationale:
      "No solver is integrated with these catalog cover sources, and no calibrated transfer cost, target decomposition, or matched total-runtime experiment exists. The separate bounded odd-prime one-infinity relation/linear-algebra/recovery library is outside this path.",
    evidence_refs: [],
    obligation_id: "full_solver",
  },
  "map.binary-pipeline.refuted": {
    status: "refuted",
    scope:
      "Claim that the binary implementation provides a general Jac(H)-to-E norm and end-to-end logarithm transfer.",
    rationale:
      "The catalog binary covers now expose a general arbitrary-class norm, but no relation collector, linear algebra, or individual-log solver consumes the projected classes; therefore an end-to-end transfer pipeline is still absent.",
    evidence_refs: [
      "src/binary_ecc/cover_transfer.rs#pushforward_arbitrary_jacobian_class",
      "research/hyperelliptic_cover_infrastructure_20261006/README.md",
    ],
  },
  "map.prime-pipeline.refuted": {
    status: "refuted",
    scope:
      "Claim that the implemented direct-prime balanced arithmetic and induced maps constitute an end-to-end logarithm solver or measured transfer advantage.",
    rationale:
      "The supported direct-prime subset now has checked balanced arithmetic and both induced maps, but no relation collector, verified linear algebra, target decomposition, arbitrary-result recovery run, or matched total-runtime comparison consumes those maps.",
    evidence_refs: [
      "src/prime_hyperelliptic/cover_transfer.rs",
      "docs/curves/HYPERELLIPTIC_INFRASTRUCTURE.md",
    ],
  },
  "subgroup.identity.supported": {
    status: "supported",
    scope:
      "Every exact [EC1, curve UID, map UID] triple in the selected subgroup membership.",
    rationale:
      "The current content-addressed graph binds the EC1 record, full curve UID, generator, catalog subgroup order, cofactor, target model, and exact map UID.",
    evidence_refs: ["docs/curves/cover-links.yaml"],
  },
  "subgroup.degree-coprime.supported": {
    status: "supported",
    scope:
      "The integer gcd between map degree and the catalog subgroup-order value for every selected triple.",
    rationale:
      "Every degree-three binary value is nonzero modulo 3 and every degree-two odd-characteristic value is odd.",
    evidence_refs: [
      "docs/curves/cover-links.yaml",
      "scripts/build_cover_transfer_assessments.mjs",
    ],
  },
  "subgroup.binary-generator.supported": {
    status: "supported",
    scope:
      "All 142 linked binary EC1 generators, using their exact catalog fields and curve coefficients.",
    rationale:
      "The content-addressed graph and independent semantic verifier establish each exact EC1/curve/map join; the native batch certificate then decodes that row's generator canonically and checks its binary Weierstrass equation.",
    evidence_refs: [
      "docs/curves/cover-links.yaml",
      "research/cover_transfer_assessment_20261013/verify_assessment.mjs",
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
    ],
  },
  "subgroup.binary-annihilation.supported": {
    status: "supported",
    scope:
      "All 142 linked binary generators and their numeric catalog subgroup-order values r.",
    rationale:
      "The native batch certificate checks [r]G=O. This proves ord(G) divides r, not by itself that ord(G)=r.",
    evidence_refs: [
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
    ],
  },
  "subgroup.numeric-order.unknown": {
    status: "unknown",
    scope:
      "Claim that each numeric catalog value r is the exact order of its linked generator.",
    rationale:
      "Catalog identity, [r]G=O, and a probable-prime screen do not constitute proof-grade exact-order evidence for every value.",
    evidence_refs: [],
    obligation_id: "catalog_exact_subgroup_order",
  },
  "subgroup.binary-pullback.supported": {
    status: "supported",
    scope:
      "The checked pullback image of every linked binary EC1 generator in the typed point-class domain.",
    rationale:
      "The batch certificate exercises the implementation-selected generic or exceptional branch for each generator and validates every resulting Mumford divisor.",
    evidence_refs: [
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
      "src/binary_ecc/cover_transfer.rs",
    ],
  },
  "subgroup.binary-image-annihilation.supported": {
    status: "supported",
    scope:
      "Every checked binary pullback image and its numeric catalog order value r.",
    rationale:
      "The native batch certificate checks [r]phi^*(G)=0 for all 142 exact triples.",
    evidence_refs: [
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
    ],
  },
  "subgroup.binary-composition.supported": {
    status: "supported",
    scope:
      "phi_*phi^*(G)=[3]G for every linked binary generator, within the typed fiber witness domain.",
    rationale:
      "The native batch certificate compares both sides for all 142 exact triples.",
    evidence_refs: [
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
    ],
  },
  "subgroup.binary-injective-generated.unknown": {
    status: "unknown",
    scope:
      "The actual generated subgroup <G> for each of the 142 linked binary triples.",
    rationale:
      "The checked generator identity would imply injectivity after pullback additivity and phi_*phi^*=[3] are certified on every element of <G>; the current batch test does not certify those all-element hypotheses.",
    evidence_refs: [
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
      "research/cover_transfer_assessment_20261013/lean/CoverTransfer.lean#pull_injective_on_subgroup",
    ],
    obligation_id: "independent_map_oracle",
  },
  "subgroup.binary-image-actual-order.unknown": {
    status: "unknown",
    scope:
      "Equality between the actual order of each linked binary generator and the actual order of its checked pullback image.",
    rationale:
      "Order preservation follows from injectivity of a homomorphic pullback on <G>, but pullback additivity and the all-element composition hypothesis remain uncertified catalog-wide.",
    evidence_refs: [
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
      "research/cover_transfer_assessment_20261013/lean/CoverTransfer.lean#pull_injective_on_subgroup",
    ],
    obligation_id: "independent_map_oracle",
  },
  "subgroup.image-numeric-order.unknown": {
    status: "unknown",
    scope:
      "Claim that the pullback image has exact order equal to the numeric catalog value r.",
    rationale:
      "The batch test proves that r annihilates the image, but neither equality of its actual order with ord(G) nor equality with the numeric value r is certified catalog-wide.",
    evidence_refs: [],
    obligation_id: "catalog_exact_subgroup_order",
  },
  "subgroup.binary-inverse-recovery.supported": {
    status: "supported",
    scope:
      "Recovery of G from the typed pull-push value [3]G using 3^{-1} mod r for all 142 linked binary triples.",
    rationale:
      "The batch certificate checks the modular inverse and exact point equality for each catalog value r on the typed pull-push domain; the general arbitrary-class norm is certified separately.",
    evidence_refs: [
      "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
    ],
  },
  "subgroup.prime-generator.unknown": {
    status: "unknown",
    scope:
      "Generator membership and [r]G=O replay for all 837 linked odd-characteristic EC1 representations.",
    rationale:
      "The current ledger binds their catalog identities but does not attach a catalog-wide native generator arithmetic replay.",
    evidence_refs: [],
    obligation_id: "catalog_generator_validation",
  },
  "subgroup.prime-transfer.unknown": {
    status: "unknown",
    scope:
      "Pullback validity, image order, kernel intersection, composition, and degree-inverse recovery for linked degree-two maps.",
    rationale:
      "Compatible induced maps now exist for the direct prime rows inside the deterministic u64 or strict psi_13 proof domain. This base subgroup profile also contains proof-unsupported, normalized-target, and extension-field rows, however, and no catalog-wide native replay proves generator membership, annihilation, exact order, or the composition identity on all 837 linked triples.",
    evidence_refs: [
      "src/prime_hyperelliptic/cover_transfer.rs",
      "src/prime_hyperelliptic/primality.rs",
    ],
    obligation_id: "catalog_generator_validation",
  },
  "subgroup.arbitrary-recovery.unknown": {
    status: "unknown",
    scope:
      "Operational recovery from an arbitrary class produced by a Jacobian algorithm.",
    rationale:
      "A catalog-general norm now exists for the binary cubic family, but no solver is connected to these cover sources to produce and recover an arbitrary relation result. The separate bounded odd-prime one-infinity solver library is outside this transfer path.",
    evidence_refs: [],
    obligation_id: "full_solver",
  },
  "subgroup.exact-order29.supported": {
    status: "supported",
    scope:
      "The subgroup generated by EC1N7Ce0hb6d297a2ca08's exact point over F_2^7.",
    rationale:
      "The fixture checks a nonidentity G with [29]G=O; primality of 29 proves exact source order 29.",
    evidence_refs: [
      "src/binary_ecc/cover_transfer.rs#subgroup_status_general_pushforward_and_projector",
      "research/hyperelliptic_cover_infrastructure_20261006/evidence.json#subgroup_transfer",
    ],
  },
  "subgroup.exact-image-order29.supported": {
    status: "supported",
    scope:
      "The checked pullback image of EC1N7Ce0hb6d297a2ca08's generator.",
    rationale:
      "The image is nonidentity and is killed by the prime 29, hence its exact order is 29.",
    evidence_refs: [
      "src/binary_ecc/cover_transfer.rs#subgroup_status_general_pushforward_and_projector",
    ],
  },
  "map.f2m7-geometry.supported": {
    status: "supported",
    scope:
      "The exact source v^2+u^2v=u^7+u and phi(u,v)=(u^3,u*v+1) over F_2[z]/(z^7+z+1).",
    rationale:
      "The historical detailed replay and current HC1/CV1 identities independently bind the displayed genus-three cover.",
    evidence_refs: [
      "research/hyperelliptic_cover_infrastructure_20261006/evidence.json#icv1-f2m7-t13-616700dd",
      "docs/curves/cover-links.yaml#icv1-f2m7-t13-616700dd",
    ],
  },
  "map.fp827-geometry.supported": {
    status: "supported",
    scope:
      "The exact source v^2=u^6+u^2+15 and phi(u,v)=(u^2,v) over F_827.",
    rationale:
      "The historical detailed replay and current HC1/CV1 identities independently bind the displayed genus-two two-infinity cover.",
    evidence_refs: [
      "research/hyperelliptic_cover_infrastructure_20261006/evidence.json#icv1-fp10-t5-192cb216",
      "docs/curves/cover-links.yaml#icv1-fp10-t5-192cb216",
    ],
  },
};

const profiles = {
  "map.binary-cubic.same-field": {
    kind: "map_base",
    predicate_id: "binary_cubic_same_field",
    hypotheses: [
      "certificate.construction=binary_cubic_pullback_v1",
      "field_relation=same_field",
      "field_check=irreducibility_proved_by_Rabin",
      "ordinary binary Weierstrass model with b nonzero",
    ],
    claims: {
      cover_existence: "map.geometry.catalog-supported",
      explicit_construction: "map.binary-construction.supported",
      curve_map_correctness: "map.geometry.catalog-supported",
      jacobian_arithmetic_for_cover: "map.binary-jacobian.supported",
      pullback_point_classes: "map.binary-pullback.supported",
      independent_pullback_homomorphism_oracle: "map.independent-oracle.unknown",
      pushforward_point_divisors: "map.binary-typed-pushforward.supported",
      arbitrary_jacobian_pushforward: "map.binary-arbitrary-pushforward.supported",
      composition_on_typed_domain: "map.binary-composition.supported",
      alternate_target_model_map: "map.direct-target.not-applicable",
      field_extension_or_descent: "map.same-field.not-applicable",
      computational_advantage: "map.advantage.unknown",
    },
    full_transfer_pipeline: "map.binary-pipeline.refuted",
    boundary:
      "Supported as a same-field genus-three cover with checked one-infinity arithmetic, arbitrary-class norm, and image/Prym projector. Not an end-to-end discrete-log solver.",
  },
  "map.odd-prime-quadratic.direct.proved-u64": {
    kind: "map_base",
    predicate_id: "odd_prime_quadratic_direct_proved_u64",
    hypotheses: [
      "certificate.construction=prime_quadratic_pullback_v1",
      "declared field has no extension modulus",
      "certificate.target_model_map is absent",
      "p < 2^64 and the complete deterministic u64 witness set proves p prime",
    ],
    claims: {
      cover_existence: "map.geometry.catalog-supported",
      explicit_construction: "map.prime-construction.supported",
      curve_map_correctness: "map.geometry.catalog-supported",
      jacobian_arithmetic_for_cover: "map.prime-balanced.supported",
      pullback_point_classes: "map.prime-pullback.supported",
      independent_pullback_homomorphism_oracle: "map.independent-oracle.unknown",
      pushforward_point_divisors: "map.prime-pushforward.supported",
      arbitrary_jacobian_pushforward: "map.prime-pushforward.supported",
      composition_on_typed_domain: "map.prime-composition.supported",
      alternate_target_model_map: "map.direct-target.not-applicable",
      field_extension_or_descent: "map.same-field.not-applicable",
      computational_advantage: "map.advantage.unknown",
    },
    full_transfer_pipeline: "map.prime-pipeline.refuted",
    boundary:
      "Supported direct-prime genus-two geometry, canonical balanced arithmetic, arbitrary-class pushforward, and both functorial identities. Catalog-wide subgroup preservation, an independent oracle, and transfer advantage remain unknown.",
  },
  "map.odd-prime-quadratic.direct.proved-psi13": {
    kind: "map_base",
    predicate_id: "odd_prime_quadratic_direct_proved_psi13",
    hypotheses: [
      "certificate.construction=prime_quadratic_pullback_v1",
      "declared field has no extension modulus",
      "certificate.target_model_map is absent",
      "2^64 <= p < 3317044064679887385961981 and p passes the first sixteen prime-base strong Miller--Rabin tests, including the first thirteen required by the strict psi_13 theorem",
    ],
    claims: {
      cover_existence: "map.geometry.catalog-supported",
      explicit_construction: "map.prime-construction.supported",
      curve_map_correctness: "map.geometry.catalog-supported",
      jacobian_arithmetic_for_cover: "map.prime-balanced.supported",
      pullback_point_classes: "map.prime-pullback.supported",
      independent_pullback_homomorphism_oracle: "map.independent-oracle.unknown",
      pushforward_point_divisors: "map.prime-pushforward.supported",
      arbitrary_jacobian_pushforward: "map.prime-pushforward.supported",
      composition_on_typed_domain: "map.prime-composition.supported",
      alternate_target_model_map: "map.direct-target.not-applicable",
      field_extension_or_descent: "map.same-field.not-applicable",
      computational_advantage: "map.advantage.unknown",
    },
    full_transfer_pipeline: "map.prime-pipeline.refuted",
    boundary:
      "Exactly two 73-bit catalog rows are admitted by this strict theorem-bounded pilot. Passing the same bases at or above the exclusive psi_13 bound is not a primality proof and does not enter this profile.",
  },
  "map.odd-prime-quadratic.direct.unsupported-proof": {
    kind: "map_base",
    predicate_id: "odd_prime_quadratic_direct_unsupported_without_primality_certificate",
    hypotheses: [
      "certificate.construction=prime_quadratic_pullback_v1",
      "declared field has no extension modulus",
      "certificate.target_model_map is absent",
      "the modulus is at or above the exclusive psi_13 bound and no separate primality certificate is supplied",
    ],
    claims: {
      cover_existence: "map.geometry.catalog-supported",
      explicit_construction: "map.prime-construction.supported",
      curve_map_correctness: "map.geometry.catalog-supported",
      jacobian_arithmetic_for_cover: "map.prime-proof-backend.refuted",
      pullback_point_classes: "map.prime-proof-transfer.refuted",
      independent_pullback_homomorphism_oracle: "map.independent-oracle.unknown",
      pushforward_point_divisors: "map.prime-proof-transfer.refuted",
      arbitrary_jacobian_pushforward: "map.prime-proof-transfer.refuted",
      composition_on_typed_domain: "map.prime-proof-transfer.refuted",
      alternate_target_model_map: "map.direct-target.not-applicable",
      field_extension_or_descent: "map.same-field.not-applicable",
      computational_advantage: "map.advantage.unknown",
    },
    full_transfer_pipeline: "map.prime-pipeline.refuted",
    boundary:
      "Cover geometry remains explicit under the catalog's input assumption. Arithmetic and induced maps fail closed until proof-grade primality evidence is supplied; this is not evidence that a cover or transfer cannot exist.",
  },
  "map.odd-prime-quadratic.normalized": {
    kind: "map_base",
    predicate_id: "odd_prime_quadratic_normalized_same_field",
    hypotheses: [
      "certificate.construction=prime_quadratic_pullback_v1",
      "declared field has no extension modulus",
      "certificate.target_model_map is a verified degree-one algebraic map",
      "base-field primality remains the catalog's stated input assumption",
    ],
    claims: {
      cover_existence: "map.geometry.catalog-supported",
      explicit_construction: "map.prime-construction.supported",
      curve_map_correctness: "map.geometry.catalog-supported",
      jacobian_arithmetic_for_cover: "map.prime-proof-backend.refuted",
      pullback_point_classes: "map.prime-normalized-transfer.refuted",
      independent_pullback_homomorphism_oracle: "map.independent-oracle.unknown",
      pushforward_point_divisors: "map.prime-normalized-transfer.refuted",
      arbitrary_jacobian_pushforward: "map.prime-normalized-transfer.refuted",
      composition_on_typed_domain: "map.prime-normalized-transfer.refuted",
      alternate_target_model_map: "map.prime-normalization.supported",
      field_extension_or_descent: "map.same-field.not-applicable",
      computational_advantage: "map.advantage.unknown",
    },
    full_transfer_pipeline: "map.prime-pipeline.refuted",
    boundary:
      "Supported cover geometry includes the degree-one target normalization. Every row in this dated profile is also outside the strict primality-proof range, and induced maps fail closed independently because no all-point Montgomery/Edwards coordinate adapter is implemented.",
  },
  "map.odd-extension-quadratic.direct": {
    kind: "map_base",
    predicate_id: "odd_extension_quadratic_direct_same_field",
    hypotheses: [
      "certificate.construction=prime_quadratic_pullback_v1",
      "declared field includes a Rabin-validated extension modulus",
      "certificate.target_model_map is absent",
      "base-field primality remains the catalog's stated input assumption",
    ],
    claims: {
      cover_existence: "map.geometry.catalog-supported",
      explicit_construction: "map.extension-construction.supported",
      curve_map_correctness: "map.geometry.catalog-supported",
      jacobian_arithmetic_for_cover: "map.prime-extension-balanced.refuted",
      pullback_point_classes: "map.prime-extension-transfer.refuted",
      independent_pullback_homomorphism_oracle: "map.independent-oracle.unknown",
      pushforward_point_divisors: "map.prime-extension-transfer.refuted",
      arbitrary_jacobian_pushforward: "map.prime-extension-transfer.refuted",
      composition_on_typed_domain: "map.prime-extension-transfer.refuted",
      alternate_target_model_map: "map.direct-target.not-applicable",
      field_extension_or_descent: "map.extension-descent.unknown",
      computational_advantage: "map.advantage.unknown",
    },
    full_transfer_pipeline: "map.prime-pipeline.refuted",
    boundary:
      "Supported as geometry over the exact declared extension field. Proper-subfield descent remains unknown; the current prime-field balanced arithmetic and induced maps explicitly do not accept these extension fields.",
  },
  "subgroup.binary-degree3": {
    kind: "subgroup_base",
    predicate_id: "linked_subgroup_degree3",
    hypotheses: [
      "the exact EC1/curve UID record links to a binary cubic map",
      "the catalog subgroup-order integer is coprime to 3",
      "the native batch certificate decodes and checks the linked generator",
    ],
    claims: {
      subgroup_identity: "subgroup.identity.supported",
      gcd_degree_catalog_order: "subgroup.degree-coprime.supported",
      generator_on_curve: "subgroup.binary-generator.supported",
      catalog_order_annihilates_generator: "subgroup.binary-annihilation.supported",
      numeric_exact_source_order: "subgroup.numeric-order.unknown",
      pullback_valid: "subgroup.binary-pullback.supported",
      image_annihilated_by_catalog_order:
        "subgroup.binary-image-annihilation.supported",
      composition_on_generator: "subgroup.binary-composition.supported",
      kernel_intersection_on_generated_subgroup:
        "subgroup.binary-injective-generated.unknown",
      image_order_equals_actual_source_order:
        "subgroup.binary-image-actual-order.unknown",
      image_order_equals_catalog_order: "subgroup.image-numeric-order.unknown",
      degree_inverse_recovery: "subgroup.binary-inverse-recovery.supported",
      recovery_from_arbitrary_jacobian_result:
        "subgroup.arbitrary-recovery.unknown",
      computational_advantage: "map.advantage.unknown",
    },
    boundary:
      "Catalog-wide binary checks prove the listed generator-level typed identities and degree-inverse recovery. Pullback additivity, all-element composition, generated-subgroup injectivity, and actual image-order preservation remain conditional; exact numeric-order equality is proved only where an overlay supplies proof-grade evidence.",
  },
  "subgroup.odd-degree2": {
    kind: "subgroup_base",
    predicate_id: "linked_subgroup_degree2",
    hypotheses: [
      "the exact EC1/curve UID record links to an odd-characteristic quadratic map",
      "the catalog subgroup-order integer is odd and therefore coprime to 2",
      "map-runtime support is determined separately by direct coordinates, field representation, and the deterministic primality-proof gate",
    ],
    claims: {
      subgroup_identity: "subgroup.identity.supported",
      gcd_degree_catalog_order: "subgroup.degree-coprime.supported",
      generator_on_curve: "subgroup.prime-generator.unknown",
      catalog_order_annihilates_generator: "subgroup.prime-generator.unknown",
      numeric_exact_source_order: "subgroup.numeric-order.unknown",
      pullback_valid: "subgroup.prime-transfer.unknown",
      image_annihilated_by_catalog_order: "subgroup.prime-transfer.unknown",
      composition_on_generator: "subgroup.prime-transfer.unknown",
      kernel_intersection_on_generated_subgroup: "subgroup.prime-transfer.unknown",
      image_order_equals_actual_source_order: "subgroup.prime-transfer.unknown",
      image_order_equals_catalog_order: "subgroup.prime-transfer.unknown",
      degree_inverse_recovery: "subgroup.prime-transfer.unknown",
      recovery_from_arbitrary_jacobian_result:
        "subgroup.arbitrary-recovery.unknown",
      computational_advantage: "map.advantage.unknown",
    },
    boundary:
      "The exact subgroup identities and degree/order coprimality are catalog-wide facts. Compatible maps exist for the proved direct-prime subset, but this unsplit subgroup profile has no catalog-wide generator/order/composition replay, so no kernel, image-order, or recovery claim is promoted.",
  },
};

function classifyMap(coverRow, targetModel) {
  const certificate = coverRow.certificate;
  if (certificate.construction === "binary_cubic_pullback_v1") {
    assert(coverRow.field_relation === "same_field", `${coverRow.slug}: binary field relation`);
    assert(
      coverRow.field_check === "irreducibility_proved_by_Rabin",
      `${coverRow.slug}: binary field check`,
    );
    return "map.binary-cubic.same-field";
  }
  assert(
    certificate.construction === "prime_quadratic_pullback_v1",
    `${coverRow.slug}: unknown construction`,
  );
  assert(coverRow.field_relation === "same_field", `${coverRow.slug}: odd field relation`);
  const extension = coverRow.field_check.includes("modulus over GF(p)");
  const normalized = certificate.target_model_map != null;
  assert(!(extension && normalized), `${coverRow.slug}: unmodeled normalized extension row`);
  if (extension) return "map.odd-extension-quadratic.direct";
  const proofStatus = primeProofStatus(targetModel.p);
  assert(proofStatus !== "composite", `${coverRow.slug}: composite prime-field modulus`);
  if (normalized) {
    assert(
      proofStatus === "unsupported_without_primality_certificate",
      `${coverRow.slug}: normalized profile proof boundary changed`,
    );
    return "map.odd-prime-quadratic.normalized";
  }
  if (proofStatus === "proved_u64") {
    return "map.odd-prime-quadratic.direct.proved-u64";
  }
  if (proofStatus === "proved_psi13") {
    return "map.odd-prime-quadratic.direct.proved-psi13";
  }
  assert(
    proofStatus === "unsupported_without_primality_certificate",
    `${coverRow.slug}: unexpected prime proof status ${proofStatus}`,
  );
  return "map.odd-prime-quadratic.direct.unsupported-proof";
}

function freshness(status, scope, rationale, evidenceRefs, obligationId) {
  const result = {
    status,
    scope,
    rationale,
    evidence_refs: evidenceRefs,
  };
  if (obligationId) result.obligation_id = obligationId;
  return result;
}

async function sourceArtifact(path, role, assessment, sourceCommit = undefined) {
  const artifact = {
    path,
    sha256: sourceCommit === undefined
      ? await fileHash(path)
      : sha256Bytes(legacyFormulaSnapshotBytes(ROOT, path, sourceCommit)),
    role,
    freshness: assessment,
  };
  if (sourceCommit !== undefined) artifact.source_commit = sourceCommit;
  return artifact;
}

function integrityArtifact(path, role) {
  return sourceArtifact(
    path,
    role,
    freshness(
      "supported",
      "byte identity of this assessment artifact at the generated-ledger revision",
      "The SHA-256 digest binds references to the exact repository bytes; it does not by itself promote any mathematical or performance claim.",
      [path],
    ),
  );
}

function implementationVersionArtifact(path) {
  return sourceArtifact(
    path,
    `exact implementation-version dependency: ${path}`,
    freshness(
      "supported",
      "byte identity of a local source, dependency manifest, lockfile, or toolchain workflow used by the assessed implementation",
      "The digest fixes the implementation version for replay. It does not widen arithmetic, transfer, subgroup, or performance support.",
      [path],
    ),
  );
}

const IMPLEMENTATION_VERSION_PATHS = [
  "Cargo.toml",
  "Cargo.lock",
  ".github/workflows/curve-covers.yml",
  ".github/workflows/release.yml",
  "src/lib.rs",
  "src/binary_ecc/mod.rs",
  "src/binary_ecc/f2m.rs",
  "src/binary_ecc/poly_f2m.rs",
  "src/binary_ecc/curve.rs",
  "src/cryptanalysis/mod.rs",
  "src/cryptanalysis/chained_transfer/atlas.rs",
  "src/cryptanalysis/chained_transfer/bielliptic.rs",
  "src/cryptanalysis/chained_transfer/ec.rs",
  "src/cryptanalysis/chained_transfer/field.rs",
  "src/cryptanalysis/genus2_fp.rs",
  "src/cryptanalysis/transfer_frontier.rs",
  "src/cryptanalysis/ecc2k130_guard.rs",
  "src/hash/mod.rs",
  "src/hash/sha256.rs",
  "src/prime_hyperelliptic/mod.rs",
  "src/prime_hyperelliptic/rational_cover.rs",
  "src/prime_hyperelliptic/fp2.rs",
  "src/prime_hyperelliptic/fp_poly.rs",
  "src/utils/mod.rs",
  "src/bin/curve_transfer_sweep/frontier_provider.rs",
];

async function buildSourceArtifacts() {
  return Promise.all([
    sourceArtifact(
      "docs/curves/registry.json",
      "exact ICV1/EC1 input registry",
      freshness(
        "supported",
        "the exact input registry for all 15,791 assessed map rows",
        "The digest binds the catalog_commit snapshot and every membership is joined through its model hash; later live-catalog additions are outside this assessment.",
        ["docs/curves/registry.json"],
      ),
    ),
    sourceArtifact(
      "docs/curves/covers.json",
      "generated curve-level geometry catalog",
      freshness(
        "supported",
        "all 15,791 verified-over-declared-field geometry rows in the pinned catalog snapshot",
        "The ledger derives every map profile predicate from this exact file.",
        ["docs/curves/covers.json"],
      ),
    ),
    sourceArtifact(
      "docs/curves/cover-links.yaml",
      "content-addressed ICV1/EC1/HC1/CV1 graph",
      freshness(
        "supported",
        "15,791 exact map links, 15,789 unique cover objects, and 979 EC1 triples",
        "The ledger records exact sorted UID memberships rather than count-only coverage.",
        ["docs/curves/cover-links.yaml"],
      ),
    ),
    sourceArtifact(
      "docs/curves/cover-transfer-assessment.schema.json",
      "machine-readable v2 ledger contract",
      freshness(
        "supported",
        "the schema revision used for this generated ledger",
        "The digest binds the output to its validation contract.",
        ["docs/curves/cover-transfer-assessment.schema.json"],
      ),
    ),
    sourceArtifact(
      "scripts/build_cover_transfer_assessments.mjs",
      "deterministic catalog-wide ledger generator",
      freshness(
        "supported",
        "exact profile predicates, joins, sorted memberships, and domain-separated membership hashes",
        "The script provides byte-exact --write and --check modes using Node built-ins only.",
        ["scripts/build_cover_transfer_assessments.mjs"],
      ),
    ),
    sourceArtifact(
      "scripts/test_cover_transfer_assessment.mjs",
      "catalog-membership and prime-proof partition negative controls",
      freshness(
        "supported",
        "missing, duplicate, misbound, composite, psi12-pseudoprime, above-psi13, and normalized-boundary mutations",
        "The fixtures require the generator to reject malformed joins and to preserve the strict proved-u64/proved-psi13/unsupported partition. An above-bound all-passing value is never promoted to proved primality.",
        ["scripts/test_cover_transfer_assessment.mjs"],
      ),
    ),
    sourceArtifact(
      "src/bin/curve_cover_check/checker.rs",
      "native cover constructor and geometry verifier",
      freshness(
        "supported",
        "all four map profiles at the pinned source revision",
        "The source implements the fixed-family construction and declared-field geometry checks.",
        ["src/bin/curve_cover_check/checker.rs"],
      ),
    ),
    sourceArtifact(
      "src/bin/curve_cover_check/models.rs",
      "native catalog-model parser and normalization formulas",
      freshness(
        "supported",
        "all direct, extension-field, Montgomery, and Edwards inputs used by the four map profiles",
        "The digest pins the model conversions and coefficient formulas consumed by the geometry verifier.",
        ["src/bin/curve_cover_check/models.rs"],
      ),
    ),
    sourceArtifact(
      "src/bin/curve_cover_check/links.rs",
      "native content-addressed cover-link graph builder",
      freshness(
        "supported",
        "the exact HC1/CV1/ICV1/EC1 graph joined by this assessment",
        "The digest pins the graph construction whose exact memberships are independently checked by the verifier.",
        ["src/bin/curve_cover_check/links.rs"],
      ),
    ),
    sourceArtifact(
      "src/bin/curve_cover_check/transfer.rs",
      "native prime-field named-subgroup transfer finding evaluator",
      freshness(
        "supported",
        "the registered prime_quadratic_pullback_v1 rows for which the native catalog records a declared odd-order generator and executable pull-push and push-pull witnesses",
        "The digest pins the same-implementation row-level transfer evaluator included in checker_source_sha256. Its strict or probable-field admission and declared-order checks do not provide an independent Jacobian oracle, a general relation solver, or computational-advantage evidence.",
        ["src/bin/curve_cover_check/transfer.rs"],
      ),
    ),
    sourceArtifact(
      "src/bin/curve_cover_check.rs",
      "native cover-check command entry point",
      freshness(
        "supported",
        "the deterministic catalog and graph generation command",
        "The digest pins the command wiring and byte-exact check mode used by the catalog control.",
        ["src/bin/curve_cover_check.rs"],
      ),
    ),
    sourceArtifact(
      "src/bin/hyperelliptic_cover.rs",
      "standalone construction, arithmetic, transfer, and catalog command plus native binary subgroup batch certificate",
      freshness(
        "supported",
        "all 149 exact current linked binary EC1 records, direct short-Weierstrass prime-field rows inside the deterministic proof gate, exact-basis quadratic-extension rows inside the bounded degree-two backend, and explicit fail-closed responses outside those runtime boundaries",
        "The batch and catalog certificates are cited only for the checks they perform. They do not prove that every declared binary annihilator is an exact or prime order, and they do not turn the bounded odd transfer backends into a family-wide solver or advantage result.",
        [
          "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
          "src/bin/hyperelliptic_cover.rs#strict_psi13_wide_prime_reaches_arithmetic_and_transfer_but_fails_closed_above_bound",
        ],
      ),
    ),
    sourceArtifact(
      "docs/curves/binary-subgroup-transfer-certificates.json",
      "binary named-subgroup transfer certificate corpus",
      freshness(
        "supported",
        "the exact 501,724-byte current corpus identity: 178 map records, 146 maps with named-subgroup bindings, 32 without, 149 named-subgroup records, all 149 declared-annihilator certificates supported, and zero recorded transfer failures",
        "The artifact digest pins the saved corpus and its bounded named-generated-subgroup witnesses. The corpus explicitly does not imply exact subgroup order/cardinality from a declared annihilator, independently replay arithmetic, attest a build, or establish a solver or computational advantage.",
        ["docs/curves/binary-subgroup-transfer-certificates.json"],
      ),
    ),
    sourceArtifact(
      "docs/curves/binary-subgroup-transfer-certificates.schema.json",
      "machine-readable binary transfer certificate corpus contract",
      freshness(
        "supported",
        "the exact corpus shape, typed dispositions, witness fields, and producer metadata contract",
        "The schema digest pins validation semantics only; schema conformance is not independent arithmetic or build evidence.",
        ["docs/curves/binary-subgroup-transfer-certificates.schema.json"],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-58296230.json",
      "current binary catalog canonical same-implementation replay receipt",
      freshness(
        "supported",
        "byte-exact native replay of the 501,724-byte binary corpus: 178 maps, 146 with named-subgroup bindings, 32 without, 149 named-subgroup records, all 149 supported, and zero failures",
        "The receipt records local same-implementation canonical replay. Hosted staged-package replay of this successor remains pending; the receipt is not evidence of exact subgroup order/cardinality, an independent arithmetic oracle, open build attestation, signed standing, solver, or advantage result.",
        [
          "docs/curves/binary-subgroup-transfer-certificates.json",
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-58296230.json",
        ],
      ),
    ),
    sourceArtifact(
      "scripts/verify_binary_transfer_source.mjs",
      "fail-closed binary transfer producer Git-tree verifier",
      freshness(
        "supported",
        "the recorded 21-path binary transfer producer closure at the corpus producer commit",
        "The verifier disables Git replacement objects, checks each displayed source path against its normalized include_str target, reads the exact commit blobs, and recomputes the framed source digest. This binds source provenance only; it does not attest an executable build or independently replay arithmetic.",
        [
          "scripts/verify_binary_transfer_source.mjs",
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-58296230.json",
        ],
      ),
    ),
    sourceArtifact(
      "scripts/test_verify_binary_transfer_source.mjs",
      "binary producer-source mutation/substitution and current-worktree catalog-drift controls",
      freshness(
        "supported",
        "the binary 21-path and odd 33-path current-worktree digests plus closure order, include-target drift, Git replacement objects, malformed metadata, missing/non-UTF-8 blobs, framing, bounds, and atomic-output controls",
        "These tests catch a stale checked-in producer-source digest before native catalog replay and exercise the binary provenance verifier's fail-closed behavior. They do not validate cover, Jacobian, transfer, subgroup, solver, or performance claims.",
        ["scripts/test_verify_binary_transfer_source.mjs"],
      ),
    ),
    sourceArtifact(
      "docs/curves/binary-subgroup-transfer-source-verification.schema.json",
      "machine-readable binary producer-source receipt contract",
      freshness(
        "supported",
        "the exact 21-file receipt shape and claim boundary",
        "The schema fixes ordered paths, required checks, and provenance-only status; schema conformance alone is not execution or mathematical evidence.",
        ["docs/curves/binary-subgroup-transfer-source-verification.schema.json"],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-58296230.json",
      "current deterministic binary transfer producer Git-tree receipt",
      freshness(
        "supported",
        "the binary corpus source digest a4a171e550b1d8a38e2bf26ae8dcb5cfdb979b9198377bbacde6961f29e34821 and reviewed 21-path closure at producer commit 5829623030e4b1a71b870b4cff25f99e846e2a37",
        "The receipt binds the saved source digest to exact Git blobs and the verifier version. It does not prove that the packaged executable was built from that commit, supply independent arithmetic, signed standing, a solver, or computational advantage.",
        [
          "docs/curves/binary-subgroup-transfer-certificates.json",
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-58296230.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-216248ad.json",
      "historical immediate source-custody predecessor binary canonical replay receipt",
      freshness(
        "supported",
        "the immutable 501,724-byte replay at producer 216248adc2f097ec045323a65a0e5afa5157e19b, with the same 178-map/149-named-record population as the current corpus",
        "Removing each corpus's top-level producer metadata and registry/cover-graph input custody digests makes this predecessor corpus semantically identical to the 58296230 successor. The receipt is retained as source-custody history; it is not current producer, independent-arithmetic, exact-order, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-216248ad.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-216248ad.json",
      "historical immediate source-custody predecessor binary producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable binary source digest 95de16676f9a887f7cb9df3afdb86c335ad11912cf1c40cc113e36275a6deed7 and 21-path closure at producer 216248adc2f097ec045323a65a0e5afa5157e19b",
        "The 58296230 successor changes source custody and producer metadata without changing the normalized transfer inventory. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-216248ad.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-73314225.json",
      "historical earlier source-custody predecessor binary canonical replay receipt",
      freshness(
        "supported",
        "the immutable 501,724-byte replay at producer 7331422505ee752384d5a396d8535425915119e8, with the same 178-map/149-named-record population as the current corpus",
        "Removing only each corpus's top-level producer metadata makes this predecessor corpus semantically identical to the 216248ad successor; additionally removing registry/cover-graph input custody digests from each compared corpus establishes the same normalized inventory through the current 58296230 corpus. The receipt is retained as source-custody history; it is not current producer, independent-arithmetic, exact-order, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-73314225.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-73314225.json",
      "historical earlier source-custody predecessor binary producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable binary source digest 4643f720673a90293fb6877e21d39160431eebde23e0b7169a23876eca7d9743 and 21-path closure at producer 7331422505ee752384d5a396d8535425915119e8",
        "The 216248ad and 58296230 successors change source custody and producer metadata without changing the normalized transfer inventory. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-73314225.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-9500a033.json",
      "historical older inventory-predecessor binary catalog canonical replay receipt",
      freshness(
        "supported",
        "the immutable 495,590-byte predecessor replay at producer 9500a033722e819c27e7fa55541225bb7070feb8, with its 176-map/147-named-record population",
        "The 73314225 successor added two map records and two named-subgroup records, and the current 58296230 corpus preserves that larger population. This receipt is retained as inventory-expansion history rather than semantic-equality evidence. It is not current producer, independent-arithmetic, exact-order, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-9500a033.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-9500a033.json",
      "historical older inventory-predecessor binary producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable binary source digest 50892e9496842d9c55e6b86ead4f4779a3bd6735c35376ccc0d93f0002dd0509 and 21-path closure at producer 9500a033722e819c27e7fa55541225bb7070feb8",
        "The 73314225 successor changed both inventory and source custody, and 216248ad and 58296230 later refreshed custody without changing that expanded inventory. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-9500a033.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-1f731506.json",
      "historical older source-custody predecessor binary canonical replay receipt",
      freshness(
        "supported",
        "the immutable 495,590-byte older predecessor corpus replay at producer 1f731506ba168593c0d51ec1d42faa51ee836ab7, with the same 176-map/147-named-record population",
        "The later 9500a033 successor changed producer and source custody only; the current 58296230 population is larger. This retained same-implementation receipt is not current producer, independent-arithmetic, exact-order, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-1f731506.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-1f731506.json",
      "historical older source-custody predecessor binary Git-tree receipt",
      freshness(
        "supported",
        "the immutable binary source digest 3d4ee6e7cad7361d674c433da1b2b6c901c770c00d2e85e52e5b7ac111ac708b and 21-path closure at producer 1f731506ba168593c0d51ec1d42faa51ee836ab7",
        "The later 9500a033 successor changed producer and source custody only; the current 58296230 population is larger. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-1f731506.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-fcd3eb16.json",
      "historical pre-compile-fix 176-map binary catalog canonical replay receipt",
      freshness(
        "supported",
        "the immutable 495,590-byte earlier pre-compile-fix predecessor corpus replay at producer fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb, with the same 176-map/147-named-record population",
        "This retained same-implementation receipt is historical evidence from before the test-only quadratic fixture compile correction. It is not current producer evidence and does not independently verify arithmetic, exact orders, a solver, or an advantage.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-fcd3eb16.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-fcd3eb16.json",
      "historical pre-compile-fix binary producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable earlier pre-compile-fix predecessor 21-path source closure at producer fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb",
        "This retained receipt binds the historical corpus to its recorded Git tree. It is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-fcd3eb16.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-5c6e43a6.json",
      "historical 174-map binary catalog canonical replay receipt",
      freshness(
        "supported",
        "the immutable 500,924-byte historical corpus replay at producer 5c6e43a6f0cffe0afc4c962ff54056716cf6437e",
        "This retained receipt is historical evidence for its recorded 174-map/150-binding population. It is not current-inventory evidence and does not independently verify arithmetic, exact orders, a solver, or an advantage.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-5c6e43a6.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-5c6e43a6.json",
      "historical binary producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable historical 21-path source closure at producer 5c6e43a6f0cffe0afc4c962ff54056716cf6437e",
        "This retained receipt binds the historical corpus to its recorded Git tree. It is not current-inventory, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-5c6e43a6.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/standalone-package-run-44585934651.json",
      "pre-source-verifier standalone Linux GNU package-run receipt",
      freshness(
        "supported",
        "the successful Rust GNU package job and installed-layout catalog replay at evidence head b98fb11df2353c3daf0200956190ba0764c5fff7",
        "The receipt distinguishes the successful package lane from the cancelled aggregate workflow and records the proxy-blocked independent download. It is same-implementation job-side evidence, not an independent artifact replay, source-to-binary attestation, mathematical oracle, solver, or advantage result.",
        [
          "research/curve_transfer_infrastructure_20261118/standalone-package-run-44585934651.json",
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-5c6e43a6.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/standalone-package-run-44596599220.json",
      "source-verifier standalone Linux GNU package-run receipt",
      freshness(
        "supported",
        "the successful Rust GNU package job, 21-file producer-source replay, installed-layout catalog replay, and upload at evidence head 98e4fbfef3f7887bafc87900ec636d7d88f5648b",
        "The receipt distinguishes the successful package lane from the cancelled aggregate workflow and records the repeated proxy-blocked independent download. It is same-implementation job-side evidence, not an independent artifact replay, source-to-binary attestation, mathematical oracle, solver, or advantage result.",
        [
          "research/curve_transfer_infrastructure_20261118/standalone-package-run-44596599220.json",
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-5c6e43a6.json",
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-5c6e43a6.json",
        ],
      ),
    ),
    sourceArtifact(
      "docs/curves/odd-subgroup-transfer-certificates.json",
      "current odd named-subgroup transfer certificate corpus",
      freshness(
        "supported",
        "the exact 26,139,014-byte current corpus identity: 33,767 maps (32,313 direct-prime, 30 normalized-prime, and 1,424 extension maps), 1,120 maps with named-subgroup bindings, 32,647 without, and 1,126 named-subgroup records partitioned as 850 supported, 259 unsupported without a primality certificate, 16 unsupported by the higher-extension transfer backend, and 1 invalid-target-generator failure, with zero transfer-arithmetic failures",
        "The artifact digest pins the saved corpus and its structured supported, unsupported, and failure dispositions. It does not imply support for every named record or map, independently verify catalog-wide Jacobian arithmetic, attest a packaged build, implement a relation solver, or establish computational advantage.",
        [
          "docs/curves/odd-subgroup-transfer-certificates.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-13a26504.json",
      "current odd transfer catalog canonical same-implementation replay receipt",
      freshness(
        "supported",
        "byte-exact native replay of the 26,139,014-byte current odd corpus at SHA-256 585651509164e4204b0558aa221cc6f7139bcece6c5f4d48de4a74eb20c51c08 and its 33,767-map, 1,126-named-record supported/unsupported/failure partition",
        "The receipt records local same-implementation canonical replay with an intentionally incomplete named-subgroup status. Hosted staged-package replay of this successor remains pending; the receipt is not an independent catalog-wide Jacobian arithmetic oracle, build attestation, relation solver, or advantage result.",
        [
          "docs/curves/odd-subgroup-transfer-certificates.json",
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-13a26504.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-13a26504.json",
      "current odd transfer producer Git-tree receipt",
      freshness(
        "supported",
        "the odd corpus framed source digest 6983dd662f6f3ba95bedc72c8b6f82bab14b33935ffb817ff71c282836d5bb9b, reviewed 33-path closure, and one conditional Lean proof artifact at producer commit 13a26504db9a45f1e8763ceddbdbd619d70e0d01",
        "The receipt binds the saved source manifest and conditional proof-artifact bytes to the recorded Git tree. It does not attest a packaged executable, provide signed PCC standing, independently prove the concrete geometry or arithmetic, implement a relation solver, or establish computational advantage.",
        [
          "docs/curves/odd-subgroup-transfer-certificates.json",
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-13a26504.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-f9f2d566.json",
      "historical immediate same-inventory source-custody predecessor odd canonical replay receipt",
      freshness(
        "supported",
        "the immutable 26,139,014-byte replay at producer f9f2d5662202b06314294602537b56c0908784f9, corpus SHA-256 6ae9423ff92679c450bc4b27784a23934a346b546fe330112c1d612a4c3b9d1f, and the same 33,767-map/1,126-named-record partition as the current corpus",
        "The 13a26504 successor rotates source and build custody without changing the scientific payload: removing only producer metadata retains normalized SHA-256 36f91022007df3f7512203881e1d3009a33fa0ce1e11c9930d706409f760059f, and the records array retains SHA-256 f38509b9d91a74ffe8c1b2bcc8056240043583f193303d5396ba443bd1e9ec25. This receipt is not current producer, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-f9f2d566.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-f9f2d566.json",
      "historical immediate same-inventory odd producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable odd source digest 60ae505e2da53b6d68301aaf4aa26721b241f8390864a65d200b4d3a8cba64c4, reviewed 33-path closure, and one conditional Lean proof artifact at producer commit f9f2d5662202b06314294602537b56c0908784f9",
        "The 13a26504 successor rotates source and build custody while preserving every S56-population record and status. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-f9f2d566.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-16fc9335.json",
      "historical older same-inventory source-custody predecessor odd canonical replay receipt",
      freshness(
        "supported",
        "the immutable 26,139,014-byte replay at producer 16fc9335d83af76d0d3611bba772fd4e26f8fc81, corpus SHA-256 912e79c5747acd7534a10c6977d9a2cba56613d0c2416fc3b432cf18aab1ef19, and the same 33,767-map/1,126-named-record partition as the current corpus",
        "The f9f2d566 successor corrects the live-catalog test's stale pre-S56 partition expectation after 13 of 14 focused tests passed; the failure was not transfer arithmetic. Current 13a26504 preserves the corrected S56 population while rotating source and build custody. This receipt is retained as source-custody history; it is not current producer, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-16fc9335.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-16fc9335.json",
      "historical older same-inventory odd producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable odd source digest 4093d06303d78dc3395d33d65675a3eb409158cd05e12f8e512e6e17ca6cb756, reviewed 33-path closure, and one conditional Lean proof artifact at producer commit 16fc9335d83af76d0d3611bba772fd4e26f8fc81",
        "The f9f2d566 successor changes source custody only by correcting the stale pre-S56 live-catalog test expectation; current 13a26504 preserves every S56-population record and status while rotating custody again. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-16fc9335.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-0eba829f.json",
      "historical immediate inventory predecessor odd canonical replay receipt",
      freshness(
        "supported",
        "the immutable 26,134,882-byte replay at producer 0eba829f08dc2d1406f92de5e2d88cda33fc69c3, with the predecessor 33,766-map/1,125-named-record partition",
        "The 16fc9335 successor adds exactly the restored S56 direct-prime map and its supported named binding while preserving every predecessor record; f9f2d566 corrects its stale test expectation, and current 13a26504 preserves that inventory while rotating custody. This receipt is retained as inventory history; it is not current producer, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-0eba829f.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-0eba829f.json",
      "historical immediate inventory predecessor odd producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable odd source digest 4465277e1e45e1c14cbdfc9cfbe73dab17cd0c8c5cd5a460b8c967e1bfdf6f17, reviewed 33-path closure, and one conditional Lean proof artifact at producer commit 0eba829f08dc2d1406f92de5e2d88cda33fc69c3",
        "The 16fc9335 successor changes source custody and adds the restored S56 inventory row; f9f2d566 corrects the stale live-test expectation, and current 13a26504 rotates custody again without changing that inventory. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-0eba829f.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-216248ad.json",
      "historical older source-custody predecessor odd canonical replay receipt",
      freshness(
        "supported",
        "the immutable 26,134,882-byte replay at producer 216248adc2f097ec045323a65a0e5afa5157e19b, with the predecessor 33,766-map/1,125-named-record partition",
        "Removing only the top-level producer metadata makes this predecessor corpus semantically identical to the later bd05bbb3 and 0eba829f custody layers. The receipt is retained as source-custody history; it is not current producer, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-216248ad.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-216248ad.json",
      "historical older source-custody predecessor odd producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable odd source digest 78e5dde7af39d195508a399d032e383df6cfc45b5e5349b29850f460b59dc17a, reviewed 33-path closure, and one conditional Lean proof artifact at producer commit 216248adc2f097ec045323a65a0e5afa5157e19b",
        "The bd05bbb3 and 0eba829f successors change source custody and producer metadata without changing this predecessor inventory. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-216248ad.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-73314225.json",
      "historical earlier source-custody predecessor odd canonical replay receipt",
      freshness(
        "supported",
        "the immutable 26,134,882-byte replay at producer 7331422505ee752384d5a396d8535425915119e8, with the same 33,766-map/1,125-named-record partition as the 0eba829f immediate inventory predecessor",
        "Removing only the top-level producer metadata makes this predecessor corpus semantically identical to the 216248ad, bd05bbb3, and 0eba829f custody successors. The receipt is retained as source-custody history; it is not current producer, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-73314225.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-73314225.json",
      "historical earlier source-custody predecessor odd producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable odd source digest 7c101bb25950af7281f4345e5a3f0a8ab5a5e72213dfc1115f475e761096bd87, 33-path closure, and one conditional proof artifact at producer 7331422505ee752384d5a396d8535425915119e8",
        "The 216248ad, bd05bbb3, and 0eba829f successors change source custody and producer metadata without changing this predecessor inventory. The 16fc9335 corpus then adds the restored S56 map and supported named binding; f9f2d566 corrects the stale live-test expectation, and current 13a26504 preserves that expanded inventory while rotating custody. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-73314225.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-9500a033.json",
      "historical older inventory-predecessor odd transfer catalog canonical replay receipt",
      freshness(
        "supported",
        "the immutable 25,956,782-byte predecessor replay at producer 9500a033722e819c27e7fa55541225bb7070feb8, with its 33,697-map/1,084-named-record partition",
        "The 73314225 successor expanded the map and named-record populations; bd05bbb3 and 0eba829f preserve that predecessor population, 16fc9335 adds the restored S56 map and supported named binding, f9f2d566 corrects the stale live-test expectation, and current 13a26504 preserves the S56 population while rotating custody. This receipt is retained as inventory-expansion history rather than semantic-equality evidence. It is not current producer, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-9500a033.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-9500a033.json",
      "historical older inventory-predecessor odd transfer producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable odd source digest e413040eee307d08744fbefb3ef7a705a12899aa59943abcbafb07bfddd7f4cc, 32-path closure, and proof artifact at producer 9500a033722e819c27e7fa55541225bb7070feb8",
        "The 73314225 successor changed both inventory and source custody; 216248ad, bd05bbb3, and 0eba829f later refreshed custody without changing that expanded inventory. The 16fc9335 successor changes custody and adds the restored S56 map and supported named binding; f9f2d566 corrects the stale live-test expectation, and current 13a26504 rotates custody again without changing the S56 inventory. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-9500a033.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-fcd3eb16.json",
      "historical older source-custody predecessor odd canonical replay receipt",
      freshness(
        "supported",
        "the immutable 25,956,782-byte older predecessor replay at producer fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb, with the same 33,697-map/1,084-named-record partition",
        "The later 9500a033 successor changed producer and source custody only; the current 13a26504 population is larger and additionally includes the restored S56 map and supported named binding, with f9f2d566 retained as its immediate same-inventory custody predecessor and 16fc9335 as the older S56-population layer. This retained same-implementation receipt is not current producer, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-fcd3eb16.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-fcd3eb16.json",
      "historical older source-custody predecessor odd Git-tree receipt",
      freshness(
        "supported",
        "the immutable odd source digest 427d025fa7767d41ea2869874cdb5c28288a868c2df9145002625fc17e866a78, 32-path closure, and proof artifact at producer fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb",
        "The later 9500a033 successor changed producer and source custody only; the current 13a26504 population is larger and additionally includes the restored S56 map and supported named binding, with f9f2d566 retained as its immediate same-inventory custody predecessor and 16fc9335 as the older S56-population layer. This receipt is not current producer, build-attestation, independent-arithmetic, solver, or advantage evidence.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-fcd3eb16.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-8c948314.json",
      "historical 22,243-map odd transfer catalog canonical replay receipt",
      freshness(
        "supported",
        "the immutable 17,879,292-byte historical corpus replay and its recorded 22,243-map, 940-named-record supported/unsupported/failure partition at producer 8c94831426fa35040fa7b38b1379299bf6e6d957",
        "This retained same-implementation receipt is historical evidence with an intentionally incomplete named-subgroup status. It is not current-inventory evidence and does not independently verify catalog-wide Jacobian arithmetic, source custody, a relation solver, or computational advantage.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-8c948314.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-8c948314.json",
      "historical odd transfer producer Git-tree receipt",
      freshness(
        "supported",
        "the immutable historical framed source digest, reviewed 29-path closure, and conditional Lean artifact at producer commit 8c94831426fa35040fa7b38b1379299bf6e6d957",
        "This retained receipt binds historical source and proof-artifact bytes to their recorded Git tree. It is not current-inventory or packaged-build evidence and does not provide signed standing, independently prove the concrete geometry or arithmetic, implement a solver, or establish computational advantage.",
        [
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-8c948314.json",
        ],
      ),
    ),
    sourceArtifact(
      "research/curve_transfer_infrastructure_20261118/standalone-package-run-44605953074.json",
      "latest post-run standalone Linux GNU package receipt",
      freshness(
        "supported",
        "the successful Rust GNU package job, 8/8 producer-source controls, 21-file Git-tree binding, installed-layout catalog replays, two prior staged package receipts, and artifact upload at evidence head 3f4706b21cbd25d11387de6799c4200fbfad3a1f",
        "This receipt was created after the run and was not included in the observed archive. It distinguishes the successful package lane from the cancelled aggregate workflow and records the proxy-blocked independent download. It is same-implementation job-side evidence, not an independent artifact replay, source-to-binary attestation, mathematical oracle, solver, or advantage result.",
        [
          "research/curve_transfer_infrastructure_20261118/standalone-package-run-44605953074.json",
          "research/curve_transfer_infrastructure_20261118/standalone-package-run-44585934651.json",
          "research/curve_transfer_infrastructure_20261118/standalone-package-run-44596599220.json",
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-5c6e43a6.json",
          "research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-5c6e43a6.json",
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-8c948314.json",
          "research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-8c948314.json",
        ],
      ),
    ),
    sourceArtifact(
      "src/bin/curve_transfer_sweep.rs",
      "parameter sweeper, atomic frontier provider, and runtime-constructor cross-check",
      freshness(
        "supported",
        "catalog and supplied odd-characteristic candidates plus the provider-v1 compatibility frontier and provider-v2 canonical atomic frontier over the four integrated families, including nested direct-prime companion-map identities and explicit normalized, extension, and primality-proof support statuses",
        "The sweeper instantiates the checked direct-prime runtime constructor, compares its sextic with the geometry certificate, and invokes the bounded bielliptic backend for admitted companion quotients. Provider v2 expands declared coefficient boxes before planning, binds one constructor coordinate to each resumable ordinal, rejects semantic overlap, and preserves unsupported coordinates as explicit attempts. These are deterministic construction and accounting records, not authenticated full candidate certificates, operational resource receipts, independent arithmetic replay, mirror parity, universal family coverage, a solver, or advantage evidence; failed or unavailable bounded cases do not establish nonexistence.",
        [
          "src/bin/curve_transfer_sweep.rs",
          "src/bin/curve_transfer_sweep/frontier_provider.rs",
          "src/cryptanalysis/transfer_frontier.rs",
          "src/cryptanalysis/chained_transfer/atlas.rs",
          "src/cryptanalysis/chained_transfer/bielliptic.rs",
          "src/cryptanalysis/chained_transfer/ec.rs",
          "src/cryptanalysis/chained_transfer/field.rs",
          "src/cryptanalysis/genus2_fp.rs",
        ],
      ),
    ),
    sourceArtifact(
      "docs/curves/fixed-f8-genus3-order-certificate.json",
      "exact fixed-GF(8) Jacobian-order certificate; not a transfer certificate",
      freshness(
        "supported",
        "only #Jac(H)(GF(8))=486 for the stated non-catalog polynomial-basis fixture",
        "The certificate records extension point counts and zeta reconstruction; it does not certify divisor arithmetic, the cover map, or any catalog row.",
        [
          "docs/curves/fixed-f8-genus3-order-certificate.json",
          "src/bin/ecdlp_audit/fixed_f8_order.rs",
        ],
      ),
    ),
    sourceArtifact(
      "src/bin/ecdlp_audit/fixed_f8_order.rs",
      "implementation-separated fixed-GF(8) point-count and zeta replay",
      freshness(
        "supported",
        "only the fixed certificate's extension counts and Jacobian cardinality",
        "The native verifier independently enumerates the public curve equation without importing production curve, Jacobian, or transfer arithmetic.",
        [
          "src/bin/ecdlp_audit/fixed_f8_order.rs",
          "docs/curves/fixed-f8-genus3-order-certificate.json",
        ],
      ),
    ),
    sourceArtifact(
      "src/binary_ecc/cover_transfer.rs",
      "general binary pullback, arbitrary-class norm, image/Prym projector, and composition implementation",
      freshness(
        "supported",
        "the binary cubic profile's arbitrary reduced Mumford classes of degree at most three, including nonsplit support, plus the fixed-GF(8), a=1, b=3, d=7 all-class map-value presentation",
        "The digest pins the exact current transfer API, its residue-field norm for every checked binary cubic cover, the image/Prym projector, and the exhaustive 486-class map-value comparison. That replay still obtains source sums from production, so it is not an independent source-law oracle. The fixture target has order 6 with six fibers of size 81, so degree 3 is not coprime to the full target order and no full-group injectivity claim follows.",
        ["src/binary_ecc/cover_transfer.rs"],
      ),
    ),
    sourceArtifact(
      "src/binary_ecc/hyperelliptic.rs",
      "one-infinity binary Jacobian implementation",
      freshness(
        "supported",
        "the binary cubic profile's source model",
        "The digest pins the checked divisor representation and arithmetic implementation.",
        ["src/binary_ecc/hyperelliptic.rs"],
      ),
    ),
    sourceArtifact(
      "tests/binary_cover_transfer_f2_source_oracle.rs",
      "separately implemented exact F2 source-law and induced-map pilot",
      freshness(
        "supported",
        "the single F2 fixture E: y^2+xy=x^3+1 and H: v^2+u^2v=u^7+u, with 20 source classes",
        "The test independently reconstructs the group through principal divisors, checks all 400 sums, 8,000 associativity triples, transfer maps, target fibers, and both composition identities before differential comparison with production. It is partial evidence, not the required full 486-class fixed-GF(8) oracle and not a catalog-wide subgroup certificate.",
        ["tests/binary_cover_transfer_f2_source_oracle.rs"],
      ),
    ),
    sourceArtifact(
      "src/prime_hyperelliptic/curve.rs",
      "odd-prime one-infinity Jacobian model boundary",
      freshness(
        "supported",
        "evidence that the catalog's even sextics remain outside the separate one-infinity model",
        "The model contract requires degree 2g+1 and cannot be silently applied to the two-infinity sources; those sources now use the distinct balanced backend.",
        ["src/prime_hyperelliptic/curve.rs"],
      ),
    ),
    sourceArtifact(
      "src/prime_hyperelliptic/primality.rs",
      "shared deterministic prime-proof gate and serializable proof evidence",
      freshness(
        "supported",
        "complete deterministic u64 primality and the strict p < 3317044064679887385961981 psi_13 theorem range",
        "The first sixteen prime-base strong Miller--Rabin tests include the first thirteen required by the theorem. All-passing values at or above the exclusive bound remain unsupported without a separate certificate; witnesses still prove compositeness.",
        ["src/prime_hyperelliptic/primality.rs"],
      ),
    ),
    sourceArtifact(
      "src/prime_hyperelliptic/balanced.rs",
      "canonical balanced arithmetic for split even-sextic genus-two Jacobians",
      freshness(
        "supported",
        "direct prime fields admitted by the shared deterministic proof gate",
        "The implementation validates the source, canonical (u,v,n_plus) representatives, reduction, equality, negation, addition, and scalar multiplication with both rational infinities explicit.",
        ["src/prime_hyperelliptic/balanced.rs"],
      ),
    ),
    sourceArtifact(
      "src/prime_hyperelliptic/cover_transfer.rs",
      "checked direct-prime quadratic-cover pullback, arbitrary-class pushforward, and composition certificates",
      freshness(
        "supported",
        "direct short-Weierstrass prime-field covers admitted by the shared deterministic proof gate",
        "The implementation supplies pi^*, pi_*, pi_*pi^*=[2], and pi^*pi_*=1+deck_* on their validated domains. It excludes extension fields, normalized Montgomery/Edwards coordinates, exact subgroup-order proofs, and any solver claim.",
        ["src/prime_hyperelliptic/cover_transfer.rs"],
      ),
    ),
    sourceArtifact(
      "src/prime_hyperelliptic/model_transfer.rs",
      "checked projective Montgomery/Edwards to short-Weierstrass target-model isomorphisms",
      freshness(
        "supported",
        "smooth Montgomery and declared twisted/scaled projective-Edwards prime-field targets admitted by the shared deterministic proof gate",
        "The implementation validates the selected model, every produced projective point, and the degree-one inverse identities. The bounded adapter and oracle fixtures do not establish one global formal projective-atlas theorem.",
        ["src/prime_hyperelliptic/model_transfer.rs"],
      ),
    ),
    sourceArtifact(
      "src/prime_hyperelliptic/normalized_cover_transfer.rs",
      "typed composition of the quadratic cover with projective Montgomery and Edwards target isomorphisms",
      freshness(
        "supported",
        "Montgomery and declared twisted/scaled projective-Edwards prime-field covers admitted by the shared deterministic proof gate, with original-coordinate target inputs and outputs",
        "The implementation supplies target arithmetic, pi^*, pi_*, pi_*pi^*=[2], and pi^*pi_*=1+deck_* after the degree-one model change. Its bounded F7 fixtures do not establish a family-wide theorem, exact live subgroup orders, solver integration, scaling, or advantage.",
        ["src/prime_hyperelliptic/normalized_cover_transfer.rs"],
      ),
    ),
    sourceArtifact(
      "tests/prime_montgomery_transfer_adapter.rs",
      "bounded projective Montgomery adapter differential and malformed-input controls",
      freshness(
        "supported",
        "all smooth Montgomery parameter choices over p=5,7,11 for projective-map bijections and one complete p=11,A=3,B=2 independent group-law comparison",
        "The test is bounded adapter evidence. It does not exercise the genus-two cover, live wide-prime rows, Edwards exceptional points, a solver, or computational advantage.",
        ["tests/prime_montgomery_transfer_adapter.rs"],
      ),
    ),
    sourceArtifact(
      "tests/prime_montgomery_composed_transfer.rs",
      "public-API exhaustive F7 Montgomery cover-composition control",
      freshness(
        "supported",
        "the p=7,A=3,B=1,c=0 fixture with 12 target points and 72 balanced source classes",
        "The test exhausts pullback and pushforward homomorphism pairs and both compositions through the public API. It reuses production arithmetic and is therefore not an independent divisor-map oracle or catalog-wide result.",
        ["tests/prime_montgomery_composed_transfer.rs"],
      ),
    ),
    sourceArtifact(
      "tests/common/prime_split_sextic_oracle.rs",
      "shared production-independent split-sextic Picard-class oracle core",
      freshness(
        "supported",
        "exactly the direct F5, composed-Montgomery F7, twisted-Edwards F7, and scaled-Edwards F7 wrappers configured by four separately bound test sources",
        "The shared core constructs its own finite-field arithmetic, Picard-class table, target group law, divisor maps, and both composition identities before any production comparison. Its evidence is exhaustive only for four configured tiny-field fixtures. The two Edwards wrappers share this core and replay published forward coordinate formulas; they do not establish a family-wide theorem, global inverse atlas, live subgroup certificate, scaling result, solver, or advantage.",
        [
          "tests/common/prime_split_sextic_oracle.rs",
          "tests/prime_cover_transfer_oracle.rs",
          "tests/prime_montgomery_composed_transfer_oracle.rs",
          "tests/prime_edwards_twisted_transfer_oracle.rs",
          "tests/prime_edwards_scaled_transfer_oracle.rs",
        ],
      ),
    ),
    sourceArtifact(
      "tests/prime_cover_transfer_oracle.rs",
      "direct F5 configuration wrapper for the shared independent split-sextic oracle",
      freshness(
        "supported",
        "the single direct fixture p=5, E: y^2=x^3+1, C: v^2=u^6+1, with 36 Picard classes and 6 target points",
        "Together with the shared core, this wrapper fixes the field, source, target, extension, order, principal-divisor, and support-counter expectations for the exhaustive direct fixture. It is not evidence for another field, curve, catalog row, subgroup, solver, or computational advantage.",
        [
          "tests/common/prime_split_sextic_oracle.rs",
          "tests/prime_cover_transfer_oracle.rs",
        ],
      ),
    ),
    sourceArtifact(
      "tests/prime_montgomery_composed_transfer_oracle.rs",
      "composed-Montgomery F7 configuration wrapper for the shared independent split-sextic oracle",
      freshness(
        "supported",
        "the single p=7 Montgomery fixture A=3, B=2, c=1, with short model y^2=x^3+3x+1 and source v^2=u^6+3u^4+6u^2+5",
        "The wrapper fixes N1=14, N2=58, #Jac=120, and #E=12. With the shared core it exhausts 14,400 source sums, 1,728,000 associativity triples, every pullback and pushforward, both compositions, 2,608 principal zero divisors, 21 irreducible-quadratic classes, 12 repeated-support classes, 1,989 shared-support pairs, and 1,989 conjugate-support pairs before production comparison. This one fixture promotes none of the seven proof-gated live Montgomery bindings and supplies no family-wide, catalog-wide, scaling, solver, subgroup, or advantage claim.",
        [
          "tests/common/prime_split_sextic_oracle.rs",
          "tests/prime_montgomery_composed_transfer_oracle.rs",
        ],
      ),
    ),
    sourceArtifact(
      "tests/prime_edwards_twisted_transfer_oracle.rs",
      "normalized twisted-Edwards F7 configuration wrapper for the shared independent split-sextic oracle",
      freshness(
        "supported",
        "the single p=7 twisted-Edwards fixture a=5, d=1, shift=0, with short model y^2=x^3+5x+1 and source v^2=u^6+5u^2+1",
        "The wrapper fixes N1=10, N2=58, #Jac=72, #E=12, 2,581 principal zero divisors, and support counters (22 irreducible-quadratic classes, 6 repeated-support classes, 645 shared-support ordered pairs, 645 conjugate-support ordered pairs). With the shared core it exhausts all 72 source classes, all 5,184 ordered source sums, all 373,248 associativity triples, all 12 projective target points and both induced-map compositions before production comparison. It supplies finite-fixture evidence only; it does not cover the absent rational Z=0,Y=0 branch or promote a live binding, theorem, solver, scaling, subgroup, or advantage claim.",
        [
          "tests/common/prime_split_sextic_oracle.rs",
          "tests/prime_edwards_twisted_transfer_oracle.rs",
        ],
      ),
    ),
    sourceArtifact(
      "tests/prime_edwards_scaled_transfer_oracle.rs",
      "normalized scaled-Edwards F7 configuration wrapper for the shared independent split-sextic oracle",
      freshness(
        "supported",
        "the single p=7 scaled-Edwards fixture c=2, d=5, shift=0, with short model y^2=x^3+3x+6 and source v^2=u^6+3u^2+6",
        "The wrapper fixes d*c^4=3, N1=2, N2=58, #Jac=24, #E=4, 2,479 principal zero divisors, and support counters (21 irreducible-quadratic classes, 0 repeated-support classes, 21 shared-support ordered pairs, 21 conjugate-support ordered pairs). With the shared core it exhausts all 24 source classes, all 576 ordered source sums, all 13,824 associativity triples, all four projective target points and both induced-map compositions before production comparison. The zero repeated-support count is pinned rather than treated as a missing check because this source has no rational affine point. It supplies finite-fixture evidence only; this fixture has no rational Z=0 branch and does not promote a live binding, theorem, solver, scaling, subgroup, or advantage claim.",
        [
          "tests/common/prime_split_sextic_oracle.rs",
          "tests/prime_edwards_scaled_transfer_oracle.rs",
        ],
      ),
    ),
    ...IMPLEMENTATION_VERSION_PATHS.map(implementationVersionArtifact),
    sourceArtifact(
      "research/hyperelliptic_cover_infrastructure_20261006/evidence.json",
      "immutable detailed evidence for the two retained exact overlays",
      freshness(
        "unknown",
        "full applicability of the historical replay to every row in the pinned catalog snapshot",
        "The two exact identities remain useful overlays, but the historical run is not promoted to catalog-wide execution evidence.",
        ["research/hyperelliptic_cover_infrastructure_20261006/evidence.json"],
        "independent_map_oracle",
      ),
    ),
    sourceArtifact(
      "docs/curves/jacobian-transfers.json",
      "legacy formula-screen inventory; not a transfer certificate",
      freshness(
        "refuted",
        "claim that this inventory is current for the 15,791-row registry",
        "At source_commit it pins an older registry and omits assessment slugs. This historical finding does not describe the refreshed live inventory; modeled routes remain distinct from exact HC1/CV1 subgroup certificates.",
        [
          "docs/curves/jacobian-transfers.json",
          "docs/curves/JACOBIAN_TRANSFERS.md",
        ],
        "refresh_formula_inventory",
      ),
      LEGACY_FORMULA_COMMIT,
    ),
    integrityArtifact(
      "docs/curves/JACOBIAN_TRANSFERS.md",
      "legacy formula-screen documentation pinned for the stale-inventory finding",
    ),
    sourceArtifact(
      "docs/curves/COVERS.md",
      "catalog geometry contract and proof boundary",
      freshness(
        "supported",
        "all current fixed-family geometry claims",
        "The documentation states the construction, verification, and unsupported boundaries used by the profiles.",
        ["docs/curves/COVERS.md"],
      ),
    ),
    sourceArtifact(
      "docs/curves/HYPERELLIPTIC_INFRASTRUCTURE.md",
      "standalone CLI and supported-model documentation",
      freshness(
        "supported",
        "the binary one-infinity and odd-prime two-infinity implementation boundary",
        "The documentation distinguishes explicit cover geometry from available Jacobian arithmetic.",
        ["docs/curves/HYPERELLIPTIC_INFRASTRUCTURE.md"],
      ),
    ),
    integrityArtifact(
      "research/hyperelliptic_cover_infrastructure_20261006/README.md",
      "historical exact-fixture report cited by bounded negative controls",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/lean/CoverTransfer.lean",
      "conditional group-theoretic transfer lemma source; kernel replay is tracked separately",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/lean/README.md",
      "Lean package execution boundary and non-implication record",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/verify_assessment.mjs",
      "independent catalog-wide assessment verifier",
    ),
    integrityArtifact(
      "scripts/catalog_snapshot.mjs",
      "exact dated-catalog input selector; Git failures never fall back to live inputs",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/set_pdf_metadata.py",
      "PDF coverage-marker metadata normalization source",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/README.md",
      "source-linked catalog-wide assessment report",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/release_replay.txt",
      "published-artifact replay receipt and source/package boundary",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/typed_correspondence.dot",
      "assessment diagram source",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/typed_correspondence.svg",
      "rendered assessment diagram in SVG format",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/typed_correspondence.png",
      "rendered assessment diagram in PNG format",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/typed_transfer_context.dot",
      "typed transfer-context diagram source",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/typed_transfer_context.svg",
      "rendered typed transfer-context diagram in SVG format",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/typed_transfer_context.png",
      "rendered typed transfer-context diagram in PNG format",
    ),
    integrityArtifact(
      "research/cover_transfer_assessment_20261013/cover_transfer_assessment_20261013.pdf",
      "rendered catalog-wide assessment PDF",
    ),
  ]);
}

function membership(profileId, members, domain) {
  return {
    profile_id: profileId,
    count: members.length,
    members_sha256: membershipHash(`${domain}/${profileId}`, members),
    members,
  };
}

async function buildLedger() {
  assertPrimeProofGateControls();
  const [registry, covers, graph] = await Promise.all([
    readJson("docs/curves/registry.json"),
    readJson("docs/curves/covers.json"),
    readJson("docs/curves/cover-links.yaml"),
  ]);

  const registryRowsByModel = new Map(
    registry.curves.map((row) => [sha256Bytes(row.model_json), row]),
  );
  const coverRowsByModel = new Map(
    covers.curves.map((row) => [row.model_sha256, row]),
  );
  const graphRowsByModel = new Map(
    graph.curves.map((row) => [row.model_sha256, row]),
  );
  assert(
    registryRowsByModel.size === registry.curves.length,
    "duplicate registry model",
  );
  assert(
    coverRowsByModel.size === covers.curves.length,
    "duplicate cover model",
  );
  assert(
    graphRowsByModel.size === graph.curves.length,
    "duplicate graph model",
  );

  const sortedModelHashes = (rowsByModel) => [...rowsByModel.keys()].sort(compareText);
  const registryModelHashes = sortedModelHashes(registryRowsByModel);
  assert(
    canonicalJson(sortedModelHashes(coverRowsByModel)) === canonicalJson(registryModelHashes),
    "cover rows: not the exact catalog membership",
  );
  assert(
    canonicalJson(sortedModelHashes(graphRowsByModel)) === canonicalJson(registryModelHashes),
    "graph rows: not the exact catalog membership",
  );

  const comparableRepresentation = (representation) => ({
    ec1: representation.ec1,
    curve_uid: representation.curve_uid,
    field: representation.field,
    curve: representation.curve,
  });
  for (const [modelHash, registryRow] of registryRowsByModel) {
    const graphRow = graphRowsByModel.get(modelHash);
    assert(graphRow.icv1_identity.slug === registryRow.slug, "registry slug binding mismatch");
    assert(graphRow.model_json === registryRow.model_json, "registry model binding mismatch");
    const registryRepresentations = registryRow.representations
      .map(comparableRepresentation)
      .sort((left, right) => compareText(left.ec1, right.ec1));
    const graphRepresentations = graphRow.representations
      .map(comparableRepresentation)
      .sort((left, right) => compareText(left.ec1, right.ec1));
    assert(
      canonicalJson(graphRepresentations) === canonicalJson(registryRepresentations),
      "registry representation binding mismatch",
    );
  }

  const linkedMapUids = sortedUnique(
    graph.curves.flatMap((curve) => curve.cover_links.map((link) => link.map_uid)),
    "curve map links",
  );
  assert(
    canonicalJson(Object.keys(graph.maps).sort(compareText)) === canonicalJson(linkedMapUids),
    "typed map bindings: not the exact catalog membership",
  );
  const linkedCoverUids = [...new Set(
    graph.curves.flatMap((curve) => curve.cover_links.map((link) => link.cover_uid)),
  )].sort(compareText);
  assert(
    canonicalJson(Object.keys(graph.covers).sort(compareText)) === canonicalJson(linkedCoverUids),
    "typed cover bindings: not the exact catalog membership",
  );

  assert(registry.curves.length === 15791, "unexpected registry row count");
  assert(covers.curves.length === 15791, "unexpected covers row count");
  assert(Object.keys(graph.maps).length === 15791, "unexpected graph map count");
  assert(Object.keys(graph.covers).length === 15789, "unexpected graph cover count");
  assert(graph.curves.length === 15791, "unexpected graph curve count");

  const mapMembers = new Map(
    Object.entries(profiles)
      .filter(([, profile]) => profile.kind === "map_base")
      .map(([id]) => [id, []]),
  );
  const subgroupMembers = new Map(
    Object.entries(profiles)
      .filter(([, profile]) => profile.kind === "subgroup_base")
      .map(([id]) => [id, []]),
  );
  const fieldBindings = new Map();
  const jacobianBindings = new Map();
  const typedMapBindings = new Map();

  for (const curve of graph.curves) {
    assert(curve.cover_links.length === 1, `${curve.icv1_identity.slug}: cover link count`);
    const link = curve.cover_links[0];
    const map = graph.maps[link.map_uid];
    assert(map != null, `${curve.icv1_identity.slug}: unresolved map UID`);
    assert(map.map_uid === link.map_uid, `${curve.icv1_identity.slug}: map key mismatch`);
    const sourceCover = graph.covers[link.cover_uid];
    assert(sourceCover != null, `${curve.icv1_identity.slug}: unresolved cover UID`);
    assert(
      map.record.source_cover_uid === link.cover_uid,
      `${curve.icv1_identity.slug}: source cover mismatch`,
    );
    assert(
      map.record.target_model_sha256 === curve.model_sha256,
      `${curve.icv1_identity.slug}: target model mismatch`,
    );
    const row = coverRowsByModel.get(curve.model_sha256);
    assert(row != null, `${curve.icv1_identity.slug}: missing covers row`);
    assert(row.slug === curve.icv1_identity.slug, `${curve.icv1_identity.slug}: slug mismatch`);
    assert(row.status === "verified_over_declared_field", `${row.slug}: geometry status`);
    const targetModel = JSON.parse(curve.model_json);
    const mapProfileId = classifyMap(row, targetModel);
    mapMembers.get(mapProfileId).push(link.map_uid);

    const targetFieldRecord = targetDeclaredFieldRecord(targetModel);
    assert(
      canonicalJson(sourceCover.record.field) === canonicalJson(targetFieldRecord),
      `${curve.icv1_identity.slug}: source and target declared fields differ`,
    );
    const field = declaredFieldBinding(sourceCover.record.field);
    const priorField = fieldBindings.get(field.field_uid);
    assert(
      priorField == null || canonicalJson(priorField) === canonicalJson(field),
      `${curve.icv1_identity.slug}: declared-field UID collision`,
    );
    fieldBindings.set(field.field_uid, field);

    const infinityConfiguration =
      mapProfileId === "map.binary-cubic.same-field"
        ? "one_rational_point"
        : "two_rational_points";
    const jacobianRecord = {
      schema_version: "jacobian-context/v1",
      source_cover_uid: link.cover_uid,
      declared_field_uid: field.field_uid,
      dimension: sourceCover.record.genus,
      object: "Picard_degree_zero",
      infinity_configuration: infinityConfiguration,
    };
    const jacobianUid =
      `urn:jacobian-context:1:sha256:${sha256Bytes(canonicalJson(jacobianRecord))}`;
    const jacobian = { jacobian_uid: jacobianUid, record: jacobianRecord };
    const priorJacobian = jacobianBindings.get(jacobianUid);
    assert(
      priorJacobian == null || canonicalJson(priorJacobian) === canonicalJson(jacobian),
      `${curve.icv1_identity.slug}: Jacobian-context UID collision`,
    );
    jacobianBindings.set(jacobianUid, jacobian);

    const typedMap = {
      map_uid: link.map_uid,
      target_icv1_slug: curve.icv1_identity.slug,
      target_model_sha256: curve.model_sha256,
      source_cover_uid: link.cover_uid,
      source_jacobian_uid: jacobianUid,
      field_relationship: {
        kind: "same_declared_field_identity",
        source_field_uid: field.field_uid,
        target_field_uid: field.field_uid,
        degree: 1,
      },
    };
    assert(!typedMapBindings.has(link.map_uid), `${curve.icv1_identity.slug}: duplicate typed map`);
    typedMapBindings.set(link.map_uid, typedMap);

    for (const representation of curve.representations) {
      const triple = [representation.ec1, representation.curve_uid, link.map_uid];
      const subgroupOrder = BigInt(representation.curve.subgroup_order);
      if (map.record.degree === 3) {
        assert(subgroupOrder % 3n !== 0n, `${representation.ec1}: order divisible by 3`);
        subgroupMembers.get("subgroup.binary-degree3").push(triple);
      } else {
        assert(map.record.degree === 2, `${representation.ec1}: unexpected map degree`);
        assert(subgroupOrder % 2n === 1n, `${representation.ec1}: even order`);
        subgroupMembers.get("subgroup.odd-degree2").push(triple);
      }
    }
  }

  const mapBase = [...mapMembers.entries()].map(([profileId, values]) =>
    membership(profileId, sortedUnique(values, profileId), MAP_HASH_DOMAIN),
  );
  const subgroupBase = [...subgroupMembers.entries()].map(([profileId, values]) =>
    membership(
      profileId,
      sortedUniqueTriples(values, profileId),
      SUBGROUP_HASH_DOMAIN,
    ),
  );
  const mapCount = mapBase.reduce((sum, group) => sum + group.count, 0);
  const subgroupCount = subgroupBase.reduce((sum, group) => sum + group.count, 0);
  assert(mapCount === 15791, `map membership count is ${mapCount}`);
  assert(subgroupCount === 979, `subgroup membership count is ${subgroupCount}`);
  assert(fieldBindings.size === 557, `declared-field binding count is ${fieldBindings.size}`);
  assert(jacobianBindings.size === 15789, `Jacobian binding count is ${jacobianBindings.size}`);
  assert(typedMapBindings.size === 15791, `typed map binding count is ${typedMapBindings.size}`);
  const expectedMapCounts = new Map([
    ["map.binary-cubic.same-field", 165],
    ["map.odd-prime-quadratic.direct.proved-u64", 14012],
    ["map.odd-prime-quadratic.direct.proved-psi13", 2],
    ["map.odd-prime-quadratic.direct.unsupported-proof", 258],
    ["map.odd-prime-quadratic.normalized", 30],
    ["map.odd-extension-quadratic.direct", 1324],
  ]);
  for (const group of mapBase) {
    assert(
      group.count === expectedMapCounts.get(group.profile_id),
      `${group.profile_id}: expected ${expectedMapCounts.get(group.profile_id)}, got ${group.count}`,
    );
  }
  const expectedSubgroupCounts = new Map([
    ["subgroup.binary-degree3", 142],
    ["subgroup.odd-degree2", 837],
  ]);
  for (const group of subgroupBase) {
    assert(
      group.count === expectedSubgroupCounts.get(group.profile_id),
      `${group.profile_id}: expected ${expectedSubgroupCounts.get(group.profile_id)}, got ${group.count}`,
    );
  }

  const f2Map =
    "urn:curve-cover-map:1:sha256:0dc60016b03df7d55ee829880508251fe8261c92a241b76a78987eeaa9787a03";
  const fp827Map =
    "urn:curve-cover-map:1:sha256:5768ce11909c0f56d84f05e70d71dfb6a46fb175b6f9cc0ed727eec14aef9c8e";
  const f2Triple = [
    "EC1N7Ce0hb6d297a2ca08",
    "urn:ec-record:1:sha256:b6d297a2ca085e9d7b8a6858df7421083e12e740c89b1647660b413e00ed02ff",
    f2Map,
  ];
  const fp827Triple = [
    "EC1P10Cfphcf15d87ab724",
    "urn:ec-record:1:sha256:cf15d87ab724c8d1fc74d88af320937e4c1cc7e706d4e0e8a0d11734831342a3",
    fp827Map,
  ];
  assert(mapBase.some((group) => group.members.includes(f2Map)), "missing F2 map overlay target");
  assert(mapBase.some((group) => group.members.includes(fp827Map)), "missing F827 map overlay target");
  assert(
    subgroupBase.some((group) =>
      group.members.some((value) => JSON.stringify(value) === JSON.stringify(f2Triple)),
    ),
    "missing order-29 subgroup overlay target",
  );
  assert(
    subgroupBase.some((group) =>
      group.members.some((value) => JSON.stringify(value) === JSON.stringify(fp827Triple)),
    ),
    "missing order-823 subgroup overlay target",
  );

  return {
    schema_version: "cover-transfer-assessments/v2",
    status_vocabulary: ["unknown", "supported", "refuted", "not_applicable"],
    assessment_date: ASSESSMENT_DATE,
    catalog_commit: CATALOG_COMMIT,
    source_artifacts: await buildSourceArtifacts(),
    claim_contract: {
      map: {
        cover_existence: "An explicit source cover exists over the stated field.",
        explicit_construction:
          "The source equation, target, map formula, degree, and field are constructive and recorded.",
        curve_map_correctness:
          "Smoothness, genus, defining-equation identity, degree, separability, and infinity behavior are checked.",
        jacobian_arithmetic_for_cover:
          "The current Jacobian implementation accepts the source infinity configuration and provides checked class arithmetic.",
        pullback_point_classes:
          "The current implementation constructs pullback on its stated point-class domain.",
        independent_pullback_homomorphism_oracle:
          "An implementation-independent oracle checks induced-map behavior.",
        pushforward_point_divisors:
          "The current implementation constructs pushforward on its stated source-divisor domain.",
        arbitrary_jacobian_pushforward:
          "The current implementation norms arbitrary supported Jacobian classes.",
        composition_on_typed_domain:
          "The pull-push composition equals multiplication by map degree on the stated typed domain.",
        alternate_target_model_map:
          "Any required degree-one map between the construction target and catalog target is explicit and checked.",
        field_extension_or_descent:
          "Any field extension or proper-subfield descent used by the transfer is explicit and checked.",
        computational_advantage:
          "A matched end-to-end experiment establishes a computational advantage.",
      },
      subgroup: {
        subgroup_identity:
          "The exact EC1 record, curve UID, generator data, and map UID are joined.",
        gcd_degree_catalog_order:
          "The map degree is coprime to the numeric catalog subgroup-order value.",
        generator_on_curve:
          "The exact linked generator decodes canonically and lies on the target curve.",
        catalog_order_annihilates_generator:
          "Multiplication by the numeric catalog subgroup-order value annihilates the generator.",
        numeric_exact_source_order:
          "The generator's exact order equals the numeric catalog subgroup-order value.",
        pullback_valid:
          "The exact generator has a valid pullback image in the source Jacobian representation.",
        image_annihilated_by_catalog_order:
          "The numeric catalog subgroup-order value annihilates the pullback image.",
        composition_on_generator:
          "Pull-push on the exact generator equals multiplication by map degree.",
        kernel_intersection_on_generated_subgroup:
          "The pullback kernel intersects the actual subgroup generated by G trivially.",
        image_order_equals_actual_source_order:
          "The pullback image has the same actual order as G.",
        image_order_equals_catalog_order:
          "The pullback image's exact order equals the numeric catalog value.",
        degree_inverse_recovery:
          "The typed composition value recovers G using the degree inverse modulo the catalog order.",
        recovery_from_arbitrary_jacobian_result:
          "An arbitrary source-Jacobian result can be normed and recovered on the target subgroup.",
        computational_advantage:
          "The subgroup transfer participates in a matched end-to-end speedup.",
      },
    },
    result_templates: resultTemplates,
    profiles,
    memberships: {
      map_base: mapBase,
      subgroup_base: subgroupBase,
    },
    typed_bindings: {
      fields: sortedRecord(fieldBindings),
      jacobians: sortedRecord(jacobianBindings),
      maps: sortedRecord(typedMapBindings),
    },
    exact_overlays: [
      {
        overlay_id: "map.binary-f2m7-degree3",
        kind: "map",
        target: f2Map,
        claim_overrides: {
          curve_map_correctness: "map.f2m7-geometry.supported",
        },
        evidence_additions: [
          "research/hyperelliptic_cover_infrastructure_20261006/evidence.json#icv1-f2m7-t13-616700dd",
          "research/hyperelliptic_cover_infrastructure_20261006/README.md",
        ],
        boundary:
          "Exact overlay for ICV1 icv1-f2m7-t13-616700dd and HC1 2530bd70db89; it adds detailed replay evidence without widening the profile's typed-domain boundary.",
      },
      {
        overlay_id: "subgroup.binary-f2m7-order29",
        kind: "subgroup",
        target: f2Triple,
        claim_overrides: {
          numeric_exact_source_order: "subgroup.exact-order29.supported",
          image_order_equals_catalog_order:
            "subgroup.exact-image-order29.supported",
        },
        evidence_additions: [
          "research/hyperelliptic_cover_infrastructure_20261006/evidence.json#subgroup_transfer",
          "src/binary_ecc/cover_transfer.rs#subgroup_status_general_pushforward_and_projector",
        ],
        boundary:
          "Exact order-29 evidence upgrades only this triple's numeric source- and image-order claims; arbitrary Jacobian recovery remains unknown.",
      },
      {
        overlay_id: "map.prime-fp827-degree2",
        kind: "map",
        target: fp827Map,
        claim_overrides: {
          curve_map_correctness: "map.fp827-geometry.supported",
        },
        evidence_additions: [
          "research/hyperelliptic_cover_infrastructure_20261006/evidence.json#icv1-fp10-t5-192cb216",
          "research/hyperelliptic_cover_infrastructure_20261006/README.md",
        ],
        boundary:
          "Exact overlay for ICV1 icv1-fp10-t5-192cb216 and its F_827 two-infinity source. Its direct-prime map lies inside the deterministic-u64 balanced-transfer profile; catalog subgroup preservation and advantage remain separate unknowns.",
      },
      {
        overlay_id: "subgroup.prime-fp827-order823",
        kind: "subgroup",
        target: fp827Triple,
        claim_overrides: {},
        evidence_additions: [
          "docs/curves/cover-links.yaml#EC1P10Cfphcf15d87ab724",
          "research/hyperelliptic_cover_infrastructure_20261006/evidence.json#icv1-fp10-t5-192cb216",
        ],
        boundary:
          "The exact order-823 catalog identity is retained, but no transfer-preservation claim follows from cover geometry alone.",
      },
    ],
    coverage: {
      catalog_maps: 15791,
      unique_cover_models: 15789,
      geometry_verified_maps: 15791,
      ec1_representations: 979,
      assessed_maps: 15791,
      unassessed_maps: 0,
      assessed_subgroups: 979,
      unassessed_subgroups: 0,
      map_membership_entries: mapCount,
      subgroup_membership_entries: subgroupCount,
      map_profiles: mapBase.length,
      subgroup_profiles: subgroupBase.length,
      scope_note:
        "Every map UID in the pinned catalog snapshot and every exact [EC1, curve UID, map UID] triple in that snapshot has one base profile. Assessment means each claim receives an explicit supported, refuted, unknown, or not-applicable result; it does not mean every transfer capability is supported or that later live-catalog additions are covered.",
    },
    global_cost_accounting: [
      ["cover_construction", null, null, "Executable constructors exist, but no calibrated operation count or timing is claimed."],
      ["failed_construction_searches", null, "attempts", "The fixed families do not establish general search accounting."],
      ["duplicate_candidates", null, "candidates", "No candidate-deduplication cost ledger was produced."],
      ["geometry_verification", null, null, "Verification is replayable but uncalibrated."],
      ["jacobian_arithmetic", null, null, "Correctness receipts are not performance measurements."],
      ["pullback_and_pushforward", null, null, "Binary formulas and the proved direct-prime subset are implemented, but measured conversion cost is absent."],
      ["subgroup_recovery", null, null, "Typed-domain correctness is not a calibrated recovery benchmark."],
      ["reusable_preprocessing", null, null, "No reusable-preprocessing or amortization ledger exists."],
      ["peak_memory", null, "bytes", "Peak memory was not measured."],
      ["total_runtime", null, "milliseconds", "No end-to-end transfer or solver run exists."],
      ["matched_generic_baseline", null, null, "No matched Pollard-rho or same-target baseline was run."],
      ["end_to_end_speedup", null, "ratio", "Cover existence and bounded transfer do not establish a computational advantage."],
    ].map(([phase, value, unit, note]) => ({
      phase,
      status: "unknown",
      value,
      unit,
      source_refs: [],
      note,
    })).concat([
      {
        phase: "jacobian_relations_linear_algebra_target_decomposition",
        status: "not_applicable",
        value: null,
        unit: null,
        source_refs: [],
        note:
          "No solver was integrated with or run on the assessed covers. The separate bounded odd-prime one-infinity relation/linear-algebra/recovery library is outside this cost record and does not satisfy the full-solver acceptance gate.",
      },
    ]),
    controls: [
      {
        control: "identity",
        assessment: freshness(
          "supported",
          "all 15,791 map UIDs and 979 exact EC1/curve/map triples",
          "The generator resolves exact content-addressed joins and rejects duplicates or missing rows.",
          [
            "scripts/build_cover_transfer_assessments.mjs",
            "docs/curves/cover-links.yaml",
          ],
        ),
        command: "node scripts/build_cover_transfer_assessments.mjs --check",
      },
      {
        control: "geometry",
        assessment: freshness(
          "supported",
          "all 15,791 fixed-family cover rows",
          "Native certificates cover defining identities, smoothness, genus, degree, separability, and infinity behavior.",
          ["src/bin/curve_cover_check/checker.rs", "docs/curves/covers.json"],
        ),
        command: "cargo test --bin curve_cover_check",
      },
      {
        control: "arithmetic_internal",
        assessment: freshness(
          "supported",
          "the implemented binary one-infinity fixtures, odd-prime one-infinity fixtures, and direct-prime balanced even-sextic fixtures admitted by the deterministic proof gate",
          "Retained tests cover canonicality, closure, inverses, scalar multiplication, exceptional divisors, shared support, both infinity points, and the strict psi_13 pilot.",
          [
            "src/binary_ecc/hyperelliptic.rs",
            "src/prime_hyperelliptic/balanced.rs",
            "src/prime_hyperelliptic/cover_transfer.rs",
            "src/prime_hyperelliptic/primality.rs",
            "research/hyperelliptic_cover_infrastructure_20261006/evidence.json",
          ],
        ),
        command:
          "cargo test --lib hyperelliptic && cargo test --lib prime_hyperelliptic::balanced && cargo test --lib prime_hyperelliptic::cover_transfer && cargo test --lib prime_hyperelliptic::primality",
      },
      {
        control: "arithmetic_independent_oracle",
        assessment: freshness(
          "unknown",
          "independent CAS or separately implemented divisor-class comparison across the catalog",
          "The separately implemented F2 pilot is exact on 20 classes, but the full fixed-GF(8) 486-class source-law oracle and catalog-representative independent checks remain open.",
          ["tests/binary_cover_transfer_f2_source_oracle.rs"],
          "independent_map_oracle",
        ),
        command: null,
      },
      {
        control: "binary_f2_source_law_pilot",
        assessment: freshness(
          "supported",
          "one F2 specialization with exactly 20 source classes; not the fixed-GF(8) 486-class fixture and not catalog-wide",
          "A separately implemented byte-polynomial field, place enumeration, principal-divisor law, target group, and induced maps check all 400 additions, 8,000 associativity triples, exceptional supports, target fibers, and both composition identities before production differential comparison.",
          ["tests/binary_cover_transfer_f2_source_oracle.rs"],
        ),
        command: "cargo test --test binary_cover_transfer_f2_source_oracle",
      },
      {
        control: "binary_catalog_subgroups",
        assessment: freshness(
          "supported",
          "native generator-level checks for all 142 binary representations after independent exact EC1/curve/map identity joins",
          "The semantic verifier reconstructs the exact graph joins. The native batch certificate reads those representation rows and checks generator membership, catalog-order annihilation, pullback validity, image annihilation, composition on the tested generator, and degree-inverse recovery of that generator; it does not itself validate every content UID and does not certify subgroup-wide injectivity.",
          [
            "docs/curves/cover-links.yaml",
            "research/cover_transfer_assessment_20261013/verify_assessment.mjs",
            "src/bin/hyperelliptic_cover.rs#every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
          ],
        ),
        command:
          "cargo test --bin hyperelliptic-cover every_binary_ec1_generator_has_checked_typed_transfer_hypotheses",
      },
      {
        control: "odd_degree2_direct_transfer_runtime",
        assessment: freshness(
          "supported",
          "14,014 direct short-Weierstrass prime-field maps in the dated catalog: 14,012 proved_u64 rows and exactly two proved_psi13 73-bit rows",
          "The generator independently reproduces the shared proof partition. The checked balanced and cover-transfer backends supply source arithmetic, pullback, arbitrary-class pushforward, and both composition certificates for this runtime domain.",
          [
            "scripts/build_cover_transfer_assessments.mjs",
            "src/prime_hyperelliptic/primality.rs",
            "src/prime_hyperelliptic/balanced.rs",
            "src/prime_hyperelliptic/cover_transfer.rs",
            "src/bin/hyperelliptic_cover.rs",
          ],
        ),
        command:
          "cargo test --bin hyperelliptic-cover strict_psi13_wide_prime_reaches_arithmetic_and_transfer_but_fails_closed_above_bound",
      },
      {
        control: "odd_degree2_primality_fail_closed",
        assessment: freshness(
          "supported",
          "258 direct prime-field maps in the dated catalog whose moduli are outside the strict psi_13 proof range",
          "The rows retain explicit geometry under the catalog input assumption, while balanced arithmetic and induced maps return unsupported_without_primality_certificate. This is a runtime support boundary, not a nonexistence result.",
          [
            "scripts/build_cover_transfer_assessments.mjs",
            "src/prime_hyperelliptic/primality.rs",
            "src/bin/hyperelliptic_cover.rs",
          ],
        ),
        command:
          "cargo test --bin hyperelliptic-cover strict_psi13_wide_prime_reaches_arithmetic_and_transfer_but_fails_closed_above_bound",
      },
      {
        control: "odd_degree2_normalized_fail_closed",
        assessment: freshness(
          "supported",
          "all 30 normalized prime-field maps in the dated catalog",
          "The degree-one normalization remains geometry evidence only. Transfer requests return unsupported_normalized_target_transfer_backend, preventing short-Weierstrass coordinates from being mislabeled as original Montgomery or Edwards coordinates.",
          [
            "src/bin/hyperelliptic_cover.rs",
            "src/bin/curve_transfer_sweep.rs",
            "src/bin/curve_cover_check/models.rs",
          ],
        ),
        command:
          "cargo test --bin hyperelliptic-cover normalized_montgomery_cover_reaches_verified_construction",
      },
      {
        control: "odd_degree2_extension_fail_closed",
        assessment: freshness(
          "supported",
          "all 1,324 odd-characteristic extension-field maps in the dated catalog",
          "Geometry remains checked over the exact declared extension field, while the balanced and induced-map backends explicitly remain prime-field-only.",
          [
            "src/prime_hyperelliptic/balanced.rs",
            "src/prime_hyperelliptic/cover_transfer.rs",
            "src/bin/hyperelliptic_cover.rs",
          ],
        ),
        command: null,
      },
      {
        control: "published_artifact",
        assessment: freshness(
          "refuted",
          "claim that the published v0.1.0-main.1371 artifact provides executable evidence for direct construction on all 15,791 models in the pinned catalog snapshot",
          "Direct artifact replay covered only its bundled 592-row registry. The historical static comparison classified 746 of the earlier 2,100 forms as inside the pinned source allowlist (160 binary and 586 direct prime-field) and 1,354 as outside it. That comparison has not been rerun against the expanded catalog and is not a 15,791-command artifact receipt. Current source accepts the new forms, but this artifact does not contain it.",
          [
            "research/cover_transfer_assessment_20261013/release_replay.txt",
            "src/bin/hyperelliptic_cover.rs#every_current_catalog_model_reaches_the_standalone_constructor",
          ],
          "catalog_wide_packaged_binary",
        ),
        command: null,
      },
      {
        control: "cross_repository_core_parity",
        assessment: freshness(
          "supported",
          "the seven historical bindings listed by the cryptanalysis hyperelliptic source-parity manifest",
          "The offline parity replay verified five byte-exact core files, one binary-module rustdoc adapter, and one selected-domain polynomial binding at its pinned snapshot. Its cover_transfer.rs digest predates the fixed-GF(8) arbitrary-class norm. It excludes that current change, the standalone CLI, Cargo metadata, catalogs, this assessment, workflows, packages, and live-HEAD binding.",
          ["research/cover_transfer_assessment_20261013/release_replay.txt"],
        ),
        command:
          "cargo run --locked --manifest-path suite/Cargo.toml --bin hyperelliptic-source-parity -- --crypto-root /workspace/crypto-transfer-assessment",
      },
      {
        control: "current_fixed_f8_cross_repository_parity",
        assessment: freshness(
          "unknown",
          "current cryptanalysis mirror or integration of the exact fixed-GF(8) arbitrary-class norm",
          "The retained parity receipt binds the earlier cover_transfer.rs digest 67b94112f70becf100ccc2cc7e0b3bc057e5663a4019b63fe966de9e62fd5069, not the current crypto source digest 61bd3ce55913a98ec07914e287393890f23b672d9867138756bb12eb29ab57f0. No current-tip cryptanalysis mirror receipt is attached.",
          [
            "src/binary_ecc/cover_transfer.rs",
            "research/cover_transfer_assessment_20261013/release_replay.txt",
          ],
          "current_fixed_f8_cryptanalysis_mirror",
        ),
        command: null,
      },
      {
        control: "coordinate_controls",
        assessment: freshness(
          "unknown",
          "commutation of induced maps with alternate elliptic coordinates and divisor representations",
          "The catalog records the 30 degree-one target normalizations, but no induced-divisor coordinate-commutation control has been executed.",
          [],
          "coordinate_controls",
        ),
        command: null,
      },
      {
        control: "paired_performance",
        assessment: freshness(
          "not_applicable",
          "this correctness and evidence-coverage assessment",
          "No performance or speedup experiment was conducted.",
          [],
        ),
        command: null,
      },
    ],
    exploration_boundary: [
      "No search for production targets, private keys, or discrete logarithms was performed.",
      "All 15,791 map rows and all 979 linked EC1 representations in the pinned catalog snapshot are classified, but unknown remains unknown and refuted implementation support is not a mathematical nonexistence claim.",
      "The 165 catalog binary maps have arbitrary-class norms and image/Prym projectors in the current source, including nonsplit support. The F2 20-class independent source-law pilot is partial; the fixed-GF(8) 486-class source law, catalog-wide independent replay, and an end-to-end solver remain open.",
      "Of 15,626 odd-characteristic maps in the dated catalog, 14,012 direct rows are admitted by deterministic u64 primality, exactly two 73-bit direct rows by the strict psi_13 theorem gate, 258 direct rows fail closed without a primality certificate, 30 normalized rows fail closed without a target-coordinate transfer backend, and 1,324 extension-field rows have geometry but no balanced transfer backend.",
      "The strict psi_13 support boundary is p < 3317044064679887385961981 after the configured strong Miller--Rabin tests; passing those bases at or above the exclusive bound is not proof.",
      "Generator checks and [r]G=O do not by themselves prove that every catalog integer r is the exact source order.",
      "Formula-screen outputs in jacobian-transfers.json were not promoted to executable or measured claims.",
      "A full cover-integrated Jacobian index-calculus solver, relation collection, linear algebra, and target decomposition remain a separate deliverable. The bounded odd-prime one-infinity solver library is outside these catalog-cover paths.",
    ],
    open_obligations: obligations,
    report: {
      markdown: "research/cover_transfer_assessment_20261013/README.md",
      pdf:
        "research/cover_transfer_assessment_20261013/cover_transfer_assessment_20261013.pdf",
      graph_source:
        "research/cover_transfer_assessment_20261013/typed_correspondence.dot",
      graph_svg:
        "research/cover_transfer_assessment_20261013/typed_correspondence.svg",
      graph_png:
        "research/cover_transfer_assessment_20261013/typed_correspondence.png",
      context_graph_source:
        "research/cover_transfer_assessment_20261013/typed_transfer_context.dot",
      context_graph_svg:
        "research/cover_transfer_assessment_20261013/typed_transfer_context.svg",
      context_graph_png:
        "research/cover_transfer_assessment_20261013/typed_transfer_context.png",
      release_receipt:
        "research/cover_transfer_assessment_20261013/release_replay.txt",
    },
    migration: {
      from_schema: "cover-transfer-assessments/v1",
      summary:
        "Replaces two duplicated exact assessment records with reusable claim profiles, exact catalog-wide memberships, and retained exact-evidence overlays.",
      compatibility_notes: [
        "Consumers must apply exactly one base profile to each membership target, then apply zero or more matching overlays.",
        "A supported geometry profile does not imply a supported Jacobian transfer profile.",
        "Unknown is an evidence state, not a failed search or nonexistence result.",
        "Map membership hashes use domain cover-transfer-assessments/v2/map_base and subgroup membership hashes use cover-transfer-assessments/v2/subgroup_base; each hashes that domain plus '/' and the profile ID, a NUL byte, and compact JSON of the sorted members array.",
      ],
    },
  };
}

async function main() {
  const mode = process.argv[2];
  if (!['--write', '--check'].includes(mode) || process.argv.length !== 3) {
    console.error(
      "usage: node scripts/build_cover_transfer_assessments.mjs (--write|--check)",
    );
    process.exitCode = 2;
    return;
  }
  const rendered = `${JSON.stringify(await buildLedger(), null, 2)}\n`;
  const output = resolve(ROOT, OUTPUT_PATH);
  if (mode === "--write") {
    await writeFile(output, rendered);
    console.log(`wrote ${OUTPUT_PATH} (${Buffer.byteLength(rendered)} bytes)`);
    return;
  }
  const current = await readFile(output, "utf8");
  if (current !== rendered) {
    console.error(
      `${OUTPUT_PATH} is stale; run node scripts/build_cover_transfer_assessments.mjs --write`,
    );
    process.exitCode = 1;
    return;
  }
  console.log(`${OUTPUT_PATH} is byte-exact and current`);
}

await main();
