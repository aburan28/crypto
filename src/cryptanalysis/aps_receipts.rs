//! EXP-AMO-RH receipt infrastructure (mechanism A, frozen protocol
//! `experiments/EXP-AMO-RH-PROTOCOL.md`):
//!
//! - **A1** explicit derived stream maps: every v2 record materializes the
//!   target scalar and the per-attempt base points of every drawn base, so a
//!   replay tool re-derives the whole input from the record's stream and the
//!   fixture alone.
//! - **A2** materialized paired-workload hashes: canonical SHA-256 digests of
//!   the pair tables, invariant under payload insertion order.
//! - **A4** signed output inventories: ed25519 seal over the SHA-256 of every
//!   file in a run directory (`ring` 0.17, already locked via rustls-ring;
//!   no new version enters `Cargo.lock`). The signature is a **seal, not
//!   custody**: the producer holds the key, so content independence comes
//!   from A1–A3 and the replay tool (A5), not from the signature alone.
//! - **A3** lives in `aps_rr_native::NativeCounters` (`fallback_events`,
//!   `cz_attempt_cap`, `ledger_complete`) so the uncharged-fallback path is
//!   failure-complete where the work happens.
//!
//! No PCC claim, leaderboard row or speed claim is produced here.

use std::{collections::BTreeMap, fs, path::Path};

use ring::signature::{self, KeyPair};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::aps_pair_root_join::{
    child_stream_seed, draw_base, target_scalar, BasePoint, Ledger, PairTable, RootKey,
};
use super::prime_fast::FastCurve;

// ─────────────────────────────────────────────────────────────────────────
// A1: explicit derived stream maps
// ─────────────────────────────────────────────────────────────────────────

/// One attempt's materialized derivation stream: the frozen stream seed and
/// the exact base points drawn under it, in draw order (canonical residues).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct AttemptStream {
    pub attempt: u32,
    pub seed: u64,
    pub base_points: Vec<BasePoint>,
}

/// The full derived input stream of a (fixture, replicate): the target
/// scalar and every attempt's base. The replay tool re-derives this from the
/// fixture alone and compares (acceptance R1).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct DerivedStreamMap {
    pub fixture_id: String,
    pub replicate: u8,
    pub r: u64,
    pub target_scalar: u64,
    pub base_size: u64,
    pub attempts: Vec<AttemptStream>,
}

impl DerivedStreamMap {
    /// Materialize the stream for `fixture_id`/`replicate` over `attempts`
    /// draws of `base_size` points. Charges the ledger exactly as the solver
    /// arms do (base draws and rejections are counted).
    pub fn materialize(
        curve: &FastCurve,
        g: super::prime_fast::Pt,
        q: super::prime_fast::Pt,
        fixture_id: &str,
        replicate: u8,
        attempts: u32,
        base_size: u64,
        led: &mut Ledger,
    ) -> Result<Self, String> {
        let r = curve.n;
        let mut attempts_out = Vec::with_capacity(attempts as usize);
        for attempt in 0..attempts {
            let seed = child_stream_seed(fixture_id, replicate, "base-selection", attempt);
            let pts = draw_base(
                curve,
                g,
                q,
                base_size as usize,
                fixture_id,
                replicate,
                attempt,
                led,
            )?;
            attempts_out.push(AttemptStream {
                attempt,
                seed,
                base_points: pts,
            });
        }
        Ok(Self {
            fixture_id: fixture_id.to_string(),
            replicate,
            r,
            target_scalar: target_scalar(fixture_id, replicate, r),
            base_size,
            attempts: attempts_out,
        })
    }

    /// Re-derive every stream element from the fixture alone (A1/R1): the
    /// target scalar, each seed, and each base must reproduce exactly.
    /// Returns the list of mismatch descriptions (empty iff exact).
    pub fn verify_rederivation(
        &self,
        curve: &FastCurve,
        g: super::prime_fast::Pt,
        q: super::prime_fast::Pt,
        led: &mut Ledger,
    ) -> Result<Vec<String>, String> {
        let mut errors = Vec::new();
        if self.target_scalar != target_scalar(&self.fixture_id, self.replicate, self.r) {
            errors.push("target scalar mismatch".into());
        }
        for a in &self.attempts {
            if a.seed
                != child_stream_seed(
                    &self.fixture_id,
                    self.replicate,
                    "base-selection",
                    a.attempt,
                )
            {
                errors.push(format!("seed mismatch at attempt {}", a.attempt));
                continue;
            }
            let re = draw_base(
                curve,
                g,
                q,
                a.base_points.len(),
                &self.fixture_id,
                self.replicate,
                a.attempt,
                led,
            )?;
            if re != a.base_points {
                errors.push(format!("base mismatch at attempt {}", a.attempt));
            }
        }
        Ok(errors)
    }
}

// ─────────────────────────────────────────────────────────────────────────
// A2: materialized paired-workload hashes
// ─────────────────────────────────────────────────────────────────────────

/// Canonical digest of a pair table (A2/R4): SHA-256 over the table's keys
/// in sorted `RootKey` order; per key, the canonical key bytes followed by
/// the payload list sorted by `(usize, usize)`. Insertion order never
/// enters the digest; any key or payload change does.
pub fn pair_table_digest(table: &PairTable) -> [u8; 32] {
    let mut h = Sha256::new();
    let mut keys: Vec<&RootKey> = table.keys().collect();
    keys.sort_unstable();
    for k in keys {
        h.update([k.field]);
        h.update(k.v0.to_le_bytes());
        h.update(k.v1.to_le_bytes());
        let mut payload: Vec<(usize, usize)> = table[k].clone();
        payload.sort_unstable();
        h.update((payload.len() as u64).to_le_bytes());
        for (a, b) in payload {
            h.update((a as u64).to_le_bytes());
            h.update((b as u64).to_le_bytes());
        }
    }
    h.finalize().into()
}

// ─────────────────────────────────────────────────────────────────────────
// A4: signed output inventories
// ─────────────────────────────────────────────────────────────────────────

/// One file covered by an inventory.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct InventoryEntry {
    pub path: String,
    pub sha256: String,
    pub bytes: u64,
}

/// The signed inventory of a run directory. `inventory_sha256` is SHA-256
/// over the canonical entries serialization (entries sorted by path,
/// `serde_json` encoding); `signature_hex` is the ed25519 signature of that
/// digest under `public_key_hex`. See module docs: seal, not custody.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Inventory {
    pub entries: Vec<InventoryEntry>,
    pub inventory_sha256: String,
    pub public_key_hex: String,
    pub signature_hex: String,
    pub created_utc: String,
}

/// The inventory file name written beside the records.
pub const INVENTORY_FILE: &str = "INVENTORY.json";
/// The ephemeral signing key file name (seal key; see module docs).
pub const INVENTORY_KEY_FILE: &str = "inventory.key";

/// SHA-256 of every regular file under `dir` except the inventory itself
/// and its key file, as sorted entries. Hidden files (`.git` etc.) are
/// skipped; run directories are flat.
pub fn inventory_entries(dir: &Path) -> Result<Vec<InventoryEntry>, String> {
    let mut entries = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        let rd = fs::read_dir(&d).map_err(|e| format!("read {}: {e}", d.display()))?;
        for entry in rd {
            let p = entry.map_err(|e| e.to_string())?.path();
            let name = p
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .to_string();
            if name.starts_with('.') {
                continue;
            }
            if p.is_dir() {
                stack.push(p);
                continue;
            }
            if name == INVENTORY_FILE || name == INVENTORY_KEY_FILE {
                continue;
            }
            let bytes = fs::read(&p).map_err(|e| format!("read {}: {e}", p.display()))?;
            let digest = Sha256::digest(&bytes);
            let rel = p
                .strip_prefix(dir)
                .map_err(|e| e.to_string())?
                .to_string_lossy()
                .replace('\\', "/");
            entries.push(InventoryEntry {
                path: rel,
                sha256: digest.iter().map(|b| format!("{b:02x}")).collect(),
                bytes: bytes.len() as u64,
            });
        }
    }
    entries.sort_by(|a, b| a.path.cmp(&b.path));
    Ok(entries)
}

/// Canonical bytes signed and digested by the inventory (A4): `serde_json`
/// of the sorted entries. Deterministic because `entries` is sorted by path
/// and the struct's field order is fixed.
pub fn inventory_canonical_bytes(entries: &[InventoryEntry]) -> Result<Vec<u8>, String> {
    serde_json::to_vec(entries).map_err(|e| e.to_string())
}

/// Sign a freshly generated ed25519 key over `dir`. Writes nothing; the
/// caller persists `INVENTORY.json` and the key file.
pub fn sign_inventory(
    dir: &Path,
    signing_key: &signature::Ed25519KeyPair,
    created_utc: &str,
) -> Result<Inventory, String> {
    let entries = inventory_entries(dir)?;
    let canonical = inventory_canonical_bytes(&entries)?;
    let inventory_sha256 = Sha256::digest(&canonical);
    let sig = signing_key.sign(&inventory_sha256);
    Ok(Inventory {
        entries,
        inventory_sha256: inventory_sha256
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect(),
        public_key_hex: signing_key
            .public_key()
            .as_ref()
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect(),
        signature_hex: sig.as_ref().iter().map(|b| format!("{b:02x}")).collect(),
        created_utc: created_utc.to_string(),
    })
}

/// Verify a run directory against its `INVENTORY.json` (A4/R6): every entry
/// must exist with the recorded bytes, no unrecorded regular file may be
/// present, the canonical digest must match, and the ed25519 signature must
/// verify under the recorded public key. Returns the failure reasons.
pub fn verify_inventory(dir: &Path) -> Result<Vec<String>, String> {
    let inv_path = dir.join(INVENTORY_FILE);
    let raw = fs::read_to_string(&inv_path).map_err(|e| format!("read {INVENTORY_FILE}: {e}"))?;
    let inv: Inventory = serde_json::from_str(&raw).map_err(|e| format!("parse inventory: {e}"))?;

    let mut errors = Vec::new();

    // 1. signature under the recorded public key.
    let pub_key =
        signature::UnparsedPublicKey::new(&signature::ED25519, hex_decode(&inv.public_key_hex));
    let sig = hex_decode(&inv.signature_hex);
    let canonical = inventory_canonical_bytes(&inv.entries)?;
    let digest = Sha256::digest(&canonical);
    let digest_hex: String = digest.iter().map(|b| format!("{b:02x}")).collect();
    if digest_hex != inv.inventory_sha256 {
        errors.push("inventory_sha256 does not match the entries serialization".into());
    }
    // ring 0.17: `verify(message, signature)`.
    if pub_key.verify(&digest, &sig).is_err() {
        errors.push("ed25519 signature does not verify under the recorded public key".into());
    }

    // 2. directory contents match the entries exactly.
    let actual = inventory_entries(dir)?;
    let mut expected: BTreeMap<&str, &InventoryEntry> =
        inv.entries.iter().map(|e| (e.path.as_str(), e)).collect();
    for e in &actual {
        match expected.remove(e.path.as_str()) {
            None => errors.push(format!("unexpected file not in inventory: {}", e.path)),
            Some(rec) => {
                if rec.sha256 != e.sha256 || rec.bytes != e.bytes {
                    errors.push(format!("file modified: {}", e.path));
                }
            }
        }
    }
    for (path, _) in expected {
        errors.push(format!("missing file recorded in inventory: {path}"));
    }

    Ok(errors)
}

/// hex decode with strict lowercase-even-length validation.
pub fn hex_decode(s: &str) -> Vec<u8> {
    assert!(s.len().is_multiple_of(2), "hex length");
    (0..s.len() / 2)
        .map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).expect("hex digit"))
        .collect()
}

// ─────────────────────────────────────────────────────────────────────────
// A5 support: v2 record schema (exp-amo-rh/case/v1)
// ─────────────────────────────────────────────────────────────────────────

/// One attempt's pair-table workload (A2): digests of both tables plus the
/// counts the replay tool recomputes.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct PairWorkloadAttempt {
    pub attempt: u32,
    pub digest_t1: String,
    pub digest_t2: String,
    pub table_inserts: u64,
    pub common_keys: u64,
}

/// The fixture block of a v2 record, including the generator spec so the
/// replay tool regenerates the curve from the spec alone (a3 fixtures).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RhFixture {
    pub id: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: (u64, u64),
    pub q_placeholder: (u64, u64),
    pub generator_spec: GeneratorSpec,
}

/// How a fixture was generated. `a3` is the deterministic
/// `prime_fast::find_a3_curve(bits, residue_mod_4)`; `frozen` is a literal
/// fixture from the dossier (no generator — replay uses the recorded fields).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind")]
pub enum GeneratorSpec {
    #[serde(rename = "a3")]
    A3 { bits: u32, residue_mod_4: u32 },
    #[serde(rename = "frozen")]
    Frozen,
}

/// One v2 case record: (fixture, replicate, arm). `schema` is
/// `exp-amo-rh/case/v1`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RhCaseRecord {
    pub schema: String,
    pub source_commit: String,
    pub fixture: RhFixture,
    pub arm: String,
    pub replicate: u8,
    pub base_size: u64,
    pub attempts_used: u32,
    pub found_informative: bool,
    pub censored: bool,
    /// A1: the materialized derived input stream.
    pub derived_streams: DerivedStreamMap,
    /// A2: per-attempt pair-table digests; `None` for arms without tables.
    pub pair_workload: Option<Vec<PairWorkloadAttempt>>,
    /// A3: failure-complete fallback stream (hybrid/native arms only).
    pub fallback_events: Vec<super::aps_rr_native::FallbackEvent>,
    /// A3: `rootfind_fallback == 0` and `fallback_events.is_empty()`.
    pub ledger_complete: bool,
    /// The full per-attempt ledgers (complete charging).
    pub per_attempt_ledgers: Vec<Ledger>,
    pub costs: RhCosts,
    pub verdicts: RhVerdicts,
}

/// Cold-cost accounting (frozen: field + group ops until the first verified
/// informative relation), with censoring.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RhCosts {
    pub cold_field: u128,
    pub cold_group: u128,
    pub cold_total: u128,
    pub wall_ms: f64,
    pub budget_ms: u64,
    pub censored: bool,
}

/// Gate verdicts of a case. The frozen schema (EXP-AMO-RH-PROTOCOL.md,
/// "Record schemas") fixes the field names `verdicts { parity, acceptance }`;
/// the per-record semantics below are the declared clarification of the
/// frozen record (recorded in the run record and the PR, not a rewrite).
///
/// `parity` is the per-record correctness verdict: whether this arm's
/// accepted tuple set equals the frozen parity reference for that arm at
/// that size — toy fixtures: the transversal `affine_oracle` (H-parity for
/// the hybrid, which is transversal like the oracle); A3 hybrid: the join
/// arm's accepted set on the same drawn base; A3 join: the hybrid's
/// verified set on the same drawn base; A3 native at 31 bits:
/// `affine_oracle_all`. `None` where no reference is computable within the
/// frozen budget (A3 40/48-bit join/native records, any censored native
/// record): a null parity makes no claim and never counts as a pass.
///
/// `acceptance` is the fixture-level hybrid acceptance B verdict (median
/// hybrid cold cost < min(median native, median join), censored native
/// counted as "high"), identical across all records of one fixture; `None`
/// on the toy parity fixtures, which demonstrate receipts only and are
/// excluded from acceptance ("receipt demonstration only, not the hybrid
/// acceptance", frozen fixtures section).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RhVerdicts {
    /// Per-record parity against the frozen reference set; `None` where no
    /// reference is computable within the frozen budget.
    pub parity: Option<bool>,
    /// Fixture-level hybrid acceptance B verdict; `None` on toy records.
    pub acceptance: Option<bool>,
}

/// Write a v2 record atomically (write to `.tmp`, sync, rename) and return
/// the path. The inventory (A4) is signed after all records are written.
pub fn write_record_atomic(
    dir: &Path,
    name: &str,
    record: &RhCaseRecord,
) -> Result<std::path::PathBuf, String> {
    let final_path = dir.join(name);
    let tmp = dir.join(format!("{name}.tmp"));
    let bytes = serde_json::to_vec_pretty(record).map_err(|e| e.to_string())?;
    fs::write(&tmp, bytes).map_err(|e| e.to_string())?;
    let f = fs::File::open(&tmp).map_err(|e| e.to_string())?;
    f.sync_all().map_err(|e| e.to_string())?;
    fs::rename(&tmp, &final_path).map_err(|e| e.to_string())?;
    Ok(final_path)
}

/// Sign and persist the inventory of `dir` with a fresh ephemeral ed25519
/// key; the key is written to `inventory.key` (seal key, not custody — see
/// module docs). Returns the inventory.
pub fn write_signed_inventory(dir: &Path, created_utc: &str) -> Result<Inventory, String> {
    let kp = signature::Ed25519KeyPair::generate_pkcs8(&ring::rand::SystemRandom::new())
        .map_err(|e| format!("keygen: {e}"))?;
    let keypair =
        signature::Ed25519KeyPair::from_pkcs8(kp.as_ref()).map_err(|e| format!("keypair: {e}"))?;
    let inv = sign_inventory(dir, &keypair, created_utc)?;
    fs::write(dir.join(INVENTORY_KEY_FILE), kp.as_ref()).map_err(|e| e.to_string())?;
    fs::write(
        dir.join(INVENTORY_FILE),
        serde_json::to_vec_pretty(&inv).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    Ok(inv)
}

// ─────────────────────────────────────────────────────────────────────────
// Tests (R1, R4, R6 + schema round-trip)
// ─────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::super::aps_pair_root_join::{
        join_base, toy_fixtures, validate_fixture, Fixture, GroupCtx,
    };
    use super::super::prime_fast::Pt;
    use super::*;

    fn fx(id: &str) -> Fixture {
        toy_fixtures()
            .into_iter()
            .find(|f| f.id == id)
            .expect("toy fixture")
    }

    /// Ladder-convention target: `q = [d]G` from the frozen stream, charged
    /// to a throwaway ledger (the fixture carries the `(0,0)` placeholder).
    fn target_q(curve: &FastCurve, g: Pt, fixture: &Fixture, replicate: u8) -> Pt {
        let d = target_scalar(fixture.id, replicate, fixture.r);
        let mut qled = Ledger::default();
        let mut ctx = GroupCtx {
            f: &curve.f,
            a: curve.a,
            led: &mut qled,
        };
        ctx.mul(g, d).expect("target construction")
    }

    /// Balanced part index split of `s` base points (ladder convention).
    fn balanced_parts(s: usize) -> Vec<Vec<usize>> {
        let part = s / 4;
        (0..4)
            .map(|i| (i * part..(i + 1) * part).collect())
            .collect()
    }

    /// R4: the pair-table digest is invariant under payload insertion order
    /// and sensitive to any key or payload change.
    #[test]
    fn pair_table_digest_canonical_and_sensitive() {
        let mut t1: PairTable = Default::default();
        let k1 = RootKey {
            field: 0,
            v0: 5,
            v1: 0,
        };
        let k2 = RootKey {
            field: 0,
            v0: 7,
            v1: 3,
        };
        t1.insert(k1, vec![(1, 2), (0, 3)]);
        t1.insert(k2, vec![(4, 5)]);

        // same content, different insertion order
        let mut t2: PairTable = Default::default();
        t2.insert(k2, vec![(4, 5)]);
        t2.insert(k1, vec![(0, 3), (1, 2)]);
        assert_eq!(
            pair_table_digest(&t1),
            pair_table_digest(&t2),
            "insertion order must not enter the digest"
        );

        // payload change changes the digest
        let mut t3 = t1.clone();
        t3.get_mut(&k1).unwrap().push((9, 9));
        assert_ne!(
            pair_table_digest(&t1),
            pair_table_digest(&t3),
            "payload change must change the digest"
        );

        // key change changes the digest
        let mut t4: PairTable = Default::default();
        t4.insert(
            RootKey {
                field: 0,
                v0: 5,
                v1: 1,
            },
            vec![(1, 2), (0, 3)],
        );
        t4.insert(k2, vec![(4, 5)]);
        assert_ne!(
            pair_table_digest(&t1),
            pair_table_digest(&t4),
            "key change must change the digest"
        );

        // digest is deterministic across calls
        assert_eq!(pair_table_digest(&t1), pair_table_digest(&t1));
    }

    /// R1: a materialized stream map re-derives exactly, and a flipped base
    /// point is rejected.
    #[test]
    fn stream_map_rederivation_exact_and_sensitive() {
        let fixture = fx("T101");
        let mut led = Ledger::default();
        let curve = validate_fixture(&fixture, false, &mut led).expect("valid fixture");
        let g = curve.point(fixture.g.0, fixture.g.1);
        let q = target_q(&curve, g, &fixture, 0);

        let map = DerivedStreamMap::materialize(&curve, g, q, fixture.id, 0, 2, 16, &mut led)
            .expect("materialize");
        let mut led2 = Ledger::default();
        let errors = map
            .verify_rederivation(&curve, g, q, &mut led2)
            .expect("rederive");
        assert!(errors.is_empty(), "re-derivation must be exact: {errors:?}");
        assert_eq!(map.target_scalar, target_scalar(fixture.id, 0, fixture.r));
        assert_eq!(map.attempts.len(), 2);
        assert!(map.attempts.iter().all(|a| a.base_points.len() == 16));

        // flip one base point: R1 must reject
        let mut tampered = map.clone();
        tampered.attempts[1].base_points[3].x ^= 1;
        let mut led3 = Ledger::default();
        let errors = tampered
            .verify_rederivation(&curve, g, q, &mut led3)
            .expect("rederive");
        assert_eq!(
            errors.len(),
            1,
            "flipped base must be rejected exactly once: {errors:?}"
        );
    }

    /// R6: a signed inventory verifies; any modification, deletion or
    /// unrecorded file is rejected.
    #[test]
    fn inventory_signs_verifies_and_rejects_tamper() {
        let dir = std::env::temp_dir().join(format!("aps-rh-inv-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        fs::write(
            dir.join("record_a.json"),
            b"{\"schema\":\"exp-amo-rh/case/v1\"}",
        )
        .unwrap();
        fs::write(
            dir.join("record_b.json"),
            b"{\"schema\":\"exp-amo-rh/case/v1\"}",
        )
        .unwrap();

        let inv = write_signed_inventory(&dir, "2026-12-16T00:00:00Z").unwrap();
        assert_eq!(inv.entries.len(), 2);
        let errors = verify_inventory(&dir).unwrap();
        assert!(
            errors.is_empty(),
            "untampered inventory must verify: {errors:?}"
        );

        // modification rejected
        fs::write(dir.join("record_a.json"), b"{\"schema\":\"tampered\"}").unwrap();
        let errors = verify_inventory(&dir).unwrap();
        assert!(
            errors.iter().any(|e| e.contains("record_a.json")),
            "modification must be rejected: {errors:?}"
        );
        fs::write(
            dir.join("record_a.json"),
            b"{\"schema\":\"exp-amo-rh/case/v1\"}",
        )
        .unwrap();

        // deletion rejected
        fs::remove_file(dir.join("record_b.json")).unwrap();
        let errors = verify_inventory(&dir).unwrap();
        assert!(
            errors.iter().any(|e| e.contains("record_b.json")),
            "deletion must be rejected: {errors:?}"
        );

        // unrecorded file rejected
        fs::write(dir.join("record_b.json"), b"x").unwrap();
        fs::write(dir.join("extra.json"), b"{}").unwrap();
        let errors = verify_inventory(&dir).unwrap();
        assert!(
            errors.iter().any(|e| e.contains("extra.json")),
            "unrecorded file must be rejected: {errors:?}"
        );

        // signature flip rejected
        let inv_path = dir.join(INVENTORY_FILE);
        let raw = fs::read_to_string(&inv_path).unwrap();
        let mut tampered_inv: Inventory = serde_json::from_str(&raw).unwrap();
        let sig = hex_decode(&tampered_inv.signature_hex);
        let mut sig_bad = sig.clone();
        sig_bad[0] ^= 1;
        tampered_inv.signature_hex = sig_bad.iter().map(|b| format!("{b:02x}")).collect();
        fs::write(&inv_path, serde_json::to_vec_pretty(&tampered_inv).unwrap()).unwrap();
        let errors = verify_inventory(&dir).unwrap();
        assert!(
            errors.iter().any(|e| e.contains("signature")),
            "signature flip must be rejected: {errors:?}"
        );

        fs::remove_dir_all(&dir).unwrap();
    }

    /// v2 record schema round-trips, including the A3 serde defaults on an
    /// old-shaped NativeCounters (backward compatibility).
    #[test]
    fn v2_record_schema_roundtrip() {
        let rec = RhCaseRecord {
            schema: "exp-amo-rh/case/v1".into(),
            source_commit: "deadbeef".into(),
            fixture: RhFixture {
                id: "A3-31".into(),
                p: 1,
                a: 2,
                b: 3,
                r: 4,
                g: (5, 6),
                q_placeholder: (0, 0),
                generator_spec: GeneratorSpec::A3 {
                    bits: 31,
                    residue_mod_4: 3,
                },
            },
            arm: "hybrid".into(),
            replicate: 0,
            base_size: 144,
            attempts_used: 1,
            found_informative: true,
            censored: false,
            derived_streams: DerivedStreamMap {
                fixture_id: "A3-31".into(),
                replicate: 0,
                r: 4,
                target_scalar: 3,
                base_size: 144,
                attempts: vec![],
            },
            pair_workload: None,
            fallback_events: vec![],
            ledger_complete: true,
            per_attempt_ledgers: vec![Ledger::default()],
            costs: RhCosts {
                cold_field: 0,
                cold_group: 0,
                cold_total: 0,
                wall_ms: 0.0,
                budget_ms: 300000,
                censored: false,
            },
            verdicts: RhVerdicts {
                parity: Some(true),
                acceptance: Some(true),
            },
        };
        let json = serde_json::to_vec_pretty(&rec).unwrap();
        let back: RhCaseRecord = serde_json::from_slice(&json).unwrap();
        assert_eq!(
            json,
            serde_json::to_vec_pretty(&back).unwrap(),
            "round-trip must be byte-identical"
        );

        // A3 backward compatibility: a NativeCounters JSON without the new
        // fields still parses (serde defaults).
        let old = r#"{"subsets_enumerated":1,"gcd_nonconstant":0,"prs_steps":0,
            "divmod_inversions":0,"rootfind_calls":0,"rootfind_sqrts":0,
            "rootfind_fallback":0,"alpha_candidates":0,"back_substitutions":0,
            "decode_errors":0,"class_counts":{}}"#;
        let ctr: super::super::aps_rr_native::NativeCounters = serde_json::from_str(old).unwrap();
        assert_eq!(ctr.cz_attempt_cap, 64);
        assert!(ctr.fallback_events.is_empty());
        assert!(ctr.ledger_complete());
        // the #8511 diagnostics default as well (v1 records predate them)
        assert_eq!(ctr.gcd_degree_gt2, 0);
        assert!(ctr.gcd_degree_histogram.is_empty());
    }

    /// A1 on a real fixture: materialize → verify exact (join_base smoke so
    /// the re-derivation runs against the same curve the solver uses).
    #[test]
    fn stream_map_materialize_join_base_smoke() {
        let fixture = fx("T101");
        let mut led = Ledger::default();
        let curve = validate_fixture(&fixture, false, &mut led).expect("valid fixture");
        let g = curve.point(fixture.g.0, fixture.g.1);
        let q = target_q(&curve, g, &fixture, 0);
        let map = DerivedStreamMap::materialize(&curve, g, q, fixture.id, 0, 1, 16, &mut led)
            .expect("materialize");
        let parts = balanced_parts(16);
        let (t1, t2, outcomes, _summary) = join_base(
            &curve,
            g,
            q,
            &map.attempts[0].base_points,
            &parts,
            fixture.r,
            &mut led,
            true,
        )
        .expect("join_base");
        assert!(!t1.is_empty() || !t2.is_empty());
        assert!(outcomes.iter().any(|o| o.informative));
    }
}
