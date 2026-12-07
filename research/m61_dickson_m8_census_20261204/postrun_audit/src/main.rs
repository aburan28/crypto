//! Supplementary audit of frozen E40 p8191/B32 m8 census metadata.
//! This does not replace or modify the original scientific qualifier.

use flate2::{read::GzDecoder, Compression, GzBuilder};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{Cursor, Read, Write};
use std::path::Path;

const P: u64 = 8191;
const B: u64 = 32;
const N: u64 = 8024;
const R: u64 = 59;
const H: u64 = N / R;
// Frozen producer's Four has four two-byte labels and Option<Point> with
// two u64 coordinates; its recorded x86_64 Rust layout is 32 bytes.
// This checks the receipt's integer identity, not measured allocator use.
const RECORDED_FOUR_BYTES: u64 = 32;
const MAX_ARCHIVE_FILE_BYTES: u64 = 16 * 1024 * 1024;
const MAX_ARCHIVE_TOTAL_BYTES: u64 = 32 * 1024 * 1024;
const SPLIT_AT: u64 = 65_536;
const CHUNK_LIMIT: u64 = 61_440;
const FROZEN_QUALIFIER_SHA256: &str =
    "cbf43acffc54ffd47218fb28a7a35020a7ef9c0701fba3a7784d4dfd2eb8982a";
const FROZEN_QUALIFIER_LENGTH: u64 = 721_632;
const FROZEN_RECEIPT_SHA256: &str =
    "8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1";
const REQUIRED_GZIP: [&str; 4] = [
    "analysis.json",
    "census.json",
    "census.stdout",
    "panel_summary.json",
];
const PINNED_RAW_HASHES: [(&str, &str); 19] = [
    (
        "analysis.json",
        "81b9242ddacbf9d7e750d9b0f163780603d1de6420983cf7c1909abb026131f4",
    ),
    (
        "census.call.json",
        "b7bdefc2e4b193050326dcfbf7c74216532632033ae36ed679ff38e84d264993",
    ),
    ("census.json", FROZEN_RECEIPT_SHA256),
    (
        "census.stderr",
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    ),
    (
        "census.stdout",
        "eaf1e57c886e0a79c4d14cb006de616cfa49e18d0fbb2822fe585e423f96eba9",
    ),
    (
        "checks/producer_self_check.call.json",
        "78dcf65d034f3426e394de93a442c9486795f69a1f5ef6a5780a11bee9acfbb9",
    ),
    (
        "checks/producer_self_check.stderr",
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    ),
    (
        "checks/producer_self_check.stdout",
        "0d5c9868c732c70724353179b32ff361b7f7cf4a86d53b927bc6f494b647b50f",
    ),
    (
        "checks/verifier_self_check.call.json",
        "768bfb516cf926a2d0eab5867aa3c157d8a6160b7a23cbd162e1433f3d073bbd",
    ),
    (
        "checks/verifier_self_check.stderr",
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    ),
    (
        "checks/verifier_self_check.stdout",
        "4e3611fd76222a165de1e1520811895a45257d8e037974ac437bce4a81b1a06d",
    ),
    (
        "checks/verify.call.json",
        "565247f9cba36485bd6667a189d1d384177e245c09b6cad557372c4155bf2184",
    ),
    (
        "checks/verify.stderr",
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    ),
    (
        "checks/verify.stdout",
        "d14f2d15256c107aa9b78cb161065d7842b98f398f5ac566c5bef7780aadd9a9",
    ),
    (
        "custody/build_manifest.json",
        "ba84df65a0b49a18f2f36eeebae66255a7b3e8b93c743b3e74096db49a2eaa46",
    ),
    (
        "custody/post_call_manifest.json",
        "0ea38df08b35c17051b7913bdcaa9a1c5f3411db32793295cf77449fbeb0d9ec",
    ),
    (
        "custody/pre_call_manifest.json",
        "9e36b61fab499f00f6e2a4477dd043a8b54b5609eaa425aac7ca4fb7134a1f81",
    ),
    (
        "panel_summary.json",
        "836d909d38f230a45c30d6d5e2d1791c1a0993ec15ac52ededd890f58558b407",
    ),
    (
        "postrun_audit.json",
        "66130e80dd09e87d9402d5531d9eb9708d1bba45ed1fb2ef835f87768232ab8b",
    ),
];

fn check(ok: bool, message: &str) -> Result<(), String> {
    if ok {
        Ok(())
    } else {
        Err(message.into())
    }
}
fn number(v: &Value, key: &str) -> Result<u64, String> {
    v[key]
        .as_u64()
        .ok_or_else(|| format!("{key}: nonnegative integer required"))
}
fn equal_number(v: &Value, key: &str, expected: u64) -> Result<(), String> {
    check(number(v, key)? == expected, &format!("{key} mismatch"))
}
fn mul(a: u64, b: u64, p: u64) -> u64 {
    (a * b) % p
}
fn sub(a: u64, b: u64, p: u64) -> u64 {
    (a + p - b) % p
}
fn pow(mut a: u64, mut n: u64, p: u64) -> u64 {
    let mut out = 1;
    while n > 0 {
        if n & 1 == 1 {
            out = mul(out, a, p);
        }
        a = mul(a, a, p);
        n >>= 1;
    }
    out
}
fn curve(x: u64) -> u64 {
    (mul(mul(x, x, P), x, P) + P - mul(3, x, P) + 40) % P
}
fn canonical_sqrt(a: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if pow(a, (P - 1) / 2, P) != 1 {
        return None;
    }
    let y = pow(a, (P + 1) / 4, P);
    (mul(y, y, P) == a).then_some(y.min(P - y))
}
fn dickson_32(mut x: u64) -> u64 {
    for _ in 0..5 {
        x = sub(mul(x, x, P), 2, P);
    }
    x
}
fn roots_and_base() -> (Vec<u64>, Vec<(u64, u64)>) {
    let mut roots = Vec::new();
    let mut base = Vec::new();
    for x in 0..P {
        if dickson_32(x) == 0 {
            roots.push(x);
            if let Some(y) = canonical_sqrt(curve(x)) {
                base.push((x, y));
            }
        }
    }
    (roots, base)
}
fn parse_base(v: &Value) -> Result<Vec<(u64, u64)>, String> {
    let data = v["base"].as_array().ok_or("base array missing")?;
    data.iter()
        .map(|p| {
            let x = number(p, "x")?;
            let y = number(p, "y")?;
            Ok((x, y))
        })
        .collect()
}
fn four_entries(base: &[(u64, u64)]) -> u64 {
    let mut total = 0;
    for i in 0..base.len() {
        for j in i + 1..base.len() {
            for k in j + 1..base.len() {
                for m in k + 1..base.len() {
                    total += [i, j, k, m]
                        .iter()
                        .map(|&index| if base[index].1 == 0 { 1 } else { 2 })
                        .product::<u64>();
                }
            }
        }
    }
    total
}
fn parse_labels(row: &Value, base: &[(u64, u64)]) -> Result<Vec<(usize, i8)>, String> {
    let entries = row["labels"].as_array().ok_or("row labels missing")?;
    check(entries.len() == 8, "row label count differs from eight")?;
    let mut labels = Vec::new();
    for item in entries {
        let pair = item.as_array().ok_or("label pair missing")?;
        check(pair.len() == 2, "label pair length")?;
        let index = pair[0].as_u64().ok_or("label index missing")? as usize;
        let sign = pair[1].as_i64().ok_or("label sign missing")?;
        check(
            index < base.len() && (sign == 1 || sign == -1),
            "label out of range",
        )?;
        check(
            base[index].1 != 0 || sign == 1,
            "duplicate zero-ordinate sign",
        )?;
        labels.push((index, sign as i8));
    }
    check(
        labels.windows(2).all(|pair| pair[0].0 < pair[1].0),
        "row columns not strictly sorted",
    )?;
    Ok(labels)
}
fn rank(rows: &[Vec<(usize, i8)>], width: usize) -> usize {
    let mut matrix = rows
        .iter()
        .map(|labels| {
            let mut row = vec![0; width];
            for &(i, sign) in labels {
                row[i] = if sign == 1 { 1 } else { R - 1 };
            }
            row
        })
        .collect::<Vec<Vec<u64>>>();
    let mut lead = 0;
    for col in 0..width {
        let Some(pivot) = (lead..matrix.len()).find(|&i| matrix[i][col] != 0) else {
            continue;
        };
        matrix.swap(lead, pivot);
        let inverse = pow(matrix[lead][col], R - 2, R);
        for v in matrix[lead].iter_mut().skip(col) {
            *v = mul(*v, inverse, R);
        }
        for i in lead + 1..matrix.len() {
            let factor = matrix[i][col];
            if factor != 0 {
                for j in col..width {
                    matrix[i][j] = sub(matrix[i][j], mul(factor, matrix[lead][j], R), R);
                }
            }
        }
        lead += 1;
        if lead == matrix.len() {
            break;
        }
    }
    lead
}
#[derive(Debug)]
struct RowStats {
    count: u64,
    rank: u64,
    covered: u64,
    u_distinct: u64,
    u_max_bin: u64,
}
fn audit_rows(v: &Value, base: &[(u64, u64)]) -> Result<RowStats, String> {
    let raw = v["rows"].as_array().ok_or("rows array missing")?;
    let mut rows = Vec::new();
    let mut unique = BTreeSet::new();
    let mut covered = BTreeSet::new();
    let mut histogram = BTreeMap::<String, u64>::new();
    for row in raw {
        let labels = parse_labels(row, base)?;
        check(unique.insert(labels.clone()), "duplicate row")?;
        for &(i, _) in &labels {
            covered.insert(i);
        }
        let a = row["section"]["a"].as_array().ok_or("section a missing")?;
        let b = row["section"]["b"].as_array().ok_or("section b missing")?;
        check(a.len() == 5 && b.len() == 4, "section shape mismatch")?;
        for coeff in a.iter().chain(b) {
            check(
                coeff.as_u64().is_some_and(|x| x < P),
                "section coefficient not in field",
            )?;
        }
        check(b[3] == 1, "section not normalized")?;
        let u = b[2].as_u64().ok_or("section u absent")?;
        *histogram.entry(u.to_string()).or_default() += 1;
        rows.push(labels);
    }
    let count = raw.len() as u64;
    let actual_rank = rank(&rows, base.len()) as u64;
    let actual_covered = covered.len() as u64;
    let distinct = histogram.len() as u64;
    let max_bin = histogram.values().copied().max().unwrap_or(0);
    check(
        histogram.values().sum::<u64>() == count,
        "histogram count mismatch",
    )?;
    check(v["u_histogram"] == json!(histogram), "u_histogram mismatch")?;
    equal_number(v, "u_distinct", distinct)?;
    equal_number(v, "u_max_bin", max_bin)?;
    equal_number(v, "unique_rows", count)?;
    equal_number(v, "rank", actual_rank)?;
    equal_number(v, "covered_columns", actual_covered)?;
    equal_number(v, "partition_multiplicity", 70)?;
    equal_number(v, "disjoint_matches", 70 * count)?;
    check(
        number(v, "raw_matches")?
            == number(v, "overlap_rejections")? + number(v, "disjoint_matches")?,
        "raw match partition mismatch",
    )?;
    Ok(RowStats {
        count,
        rank: actual_rank,
        covered: actual_covered,
        u_distinct: distinct,
        u_max_bin: max_bin,
    })
}
fn audit(v: &Value) -> Result<(RowStats, u64), String> {
    check(
        v["schema"] == "m61-dickson-m8-census/v1" && v["status"] == "complete",
        "complete census receipt required",
    )?;
    for (key, expected) in [
        ("p", P),
        ("b", B),
        ("curve_order", N),
        ("subgroup_prime", R),
        ("cofactor", H),
    ] {
        equal_number(v, key, expected)?;
    }
    let (roots, base) = roots_and_base();
    check(roots.len() == B as usize, "direct D32 root count mismatch")?;
    check(v["roots"] == json!(roots), "direct D32 roots mismatch")?;
    check(parse_base(v)? == base, "rational base lift mismatch")?;
    let entries = four_entries(&base);
    equal_number(v, "four_table_entries", entries)?;
    equal_number(v, "complement_lookups", entries)?;
    equal_number(v, "four_table_payload_bytes", entries * RECORDED_FOUR_BYTES)?;
    let stats = audit_rows(v, &base)?;
    Ok((stats, entries))
}
fn sha256(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
fn source_sha256() -> Result<String, String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut hasher = Sha256::new();
    for (i, path) in ["src/main.rs", "Cargo.toml", "Cargo.lock"]
        .iter()
        .enumerate()
    {
        if i > 0 {
            hasher.update([0]);
        }
        hasher.update(fs::read(root.join(path)).map_err(|e| format!("source {path}: {e}"))?);
    }
    Ok(format!("{:x}", hasher.finalize()))
}
fn audit_file(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let value: Value = serde_json::from_slice(&bytes).map_err(|e| format!("receipt JSON: {e}"))?;
    let (s, entries) = audit(&value)?;
    Ok(
        json!({"schema":"m61-dickson-m8-postrun-audit/v1","passed":true,
        "scope":"supplemental_metadata",
        "source_sha256":source_sha256()?,"receipt_sha256":sha256(&bytes),
        "p":P,"b":B,"roots":B,"base_columns":value["base"].as_array().unwrap().len(),
        "four_table_entries":entries,"recorded_four_bytes":RECORDED_FOUR_BYTES,
        "four_table_payload_bytes":entries*RECORDED_FOUR_BYTES,
        "unique_rows":s.count,"rank":s.rank,"covered_columns":s.covered,
        "partition_multiplicity":70,"u_distinct":s.u_distinct,"u_max_bin":s.u_max_bin}),
    )
}
fn string<'a>(value: &'a Value, key: &str) -> Result<&'a str, String> {
    value[key]
        .as_str()
        .ok_or_else(|| format!("{key}: string required"))
}
fn safe_relative(value: &str) -> Result<(), String> {
    check(
        !value.is_empty()
            && !value.contains('\\')
            && value
                .split('/')
                .all(|part| !part.is_empty() && part != "." && part != ".."),
        "unsafe or noncanonical archive relative path",
    )
}
fn read_inside(root: &Path, relative: &str, maximum: u64) -> Result<Vec<u8>, String> {
    safe_relative(relative)?;
    let path = fs::canonicalize(root.join(relative)).map_err(|e| format!("{relative}: {e}"))?;
    check(path.starts_with(root), "archive path escapes root")?;
    let metadata = fs::metadata(&path).map_err(|e| format!("{relative}: {e}"))?;
    check(
        metadata.is_file() && metadata.len() <= maximum,
        "archive component type/size invalid",
    )?;
    fs::read(path).map_err(|e| format!("{relative}: {e}"))
}
fn archive_inventory(root: &Path) -> Result<BTreeSet<String>, String> {
    fn visit(root: &Path, directory: &Path, names: &mut BTreeSet<String>) -> Result<(), String> {
        for entry in fs::read_dir(directory).map_err(|e| e.to_string())? {
            let entry = entry.map_err(|e| e.to_string())?;
            let path = entry.path();
            let metadata = fs::symlink_metadata(&path).map_err(|e| e.to_string())?;
            if metadata.file_type().is_dir() {
                visit(root, &path, names)?;
            } else if metadata.file_type().is_file() {
                let relative = path
                    .strip_prefix(root)
                    .map_err(|e| e.to_string())?
                    .to_str()
                    .ok_or("archive filename not UTF-8")?
                    .to_string();
                safe_relative(&relative)?;
                check(names.insert(relative), "duplicate archive component")?;
            } else {
                return Err("archive contains symlink or unsupported file type".into());
            }
        }
        Ok(())
    }
    let mut names = BTreeSet::new();
    visit(root, root, &mut names)?;
    Ok(names)
}
fn decode_entry(
    root: &Path,
    record: &Value,
    used_storage: &mut BTreeSet<String>,
) -> Result<(String, Vec<u8>, u64, bool), String> {
    let logical = string(record, "path")?;
    safe_relative(logical)?;
    let declared_length = number(record, "original_length")?;
    check(
        declared_length <= MAX_ARCHIVE_FILE_BYTES,
        "original file exceeds audit cap",
    )?;
    let expected_hash = string(record, "original_sha256")?;
    let kind = string(record, "kind")?;
    let (raw, stored_length, compressed) = match kind {
        "copy" => {
            let stored = string(record, "stored_path")?;
            check(
                stored == format!("raw/{logical}"),
                "copy storage path mismatch",
            )?;
            check(
                used_storage.insert(stored.into()),
                "duplicate archive storage path",
            )?;
            let bytes = read_inside(root, stored, SPLIT_AT - 1)?;
            check(
                (bytes.len() as u64) < SPLIT_AT,
                "copy component exceeds size cap",
            )?;
            equal_number(record, "stored_length", bytes.len() as u64)?;
            check(
                string(record, "stored_sha256")? == sha256(&bytes),
                "copy storage SHA256 mismatch",
            )?;
            let length = bytes.len() as u64;
            (bytes, length, false)
        }
        "gzip" => {
            let chunks = record["chunks"]
                .as_array()
                .ok_or("gzip chunks array missing")?;
            check(!chunks.is_empty(), "gzip record has no chunks")?;
            let expected_length = number(record, "gzip_length")?;
            let split = expected_length >= SPLIT_AT;
            let expected_chunks = if split {
                expected_length.div_ceil(CHUNK_LIMIT)
            } else {
                1
            };
            check(
                chunks.len() as u64 == expected_chunks,
                "gzip chunk count mismatch",
            )?;
            let mut joined = Vec::new();
            let mut seen_chunks = BTreeSet::new();
            for (index, chunk) in chunks.iter().enumerate() {
                let path = string(chunk, "path")?;
                let expected_path = if split {
                    format!("packed/{logical}.gz.part{index:04}")
                } else {
                    format!("packed/{logical}.gz")
                };
                check(path == expected_path, "gzip chunk name mismatch")?;
                check(seen_chunks.insert(path), "duplicate gzip chunk")?;
                check(
                    used_storage.insert(path.into()),
                    "duplicate archive storage path",
                )?;
                let maximum = if split { CHUNK_LIMIT } else { SPLIT_AT - 1 };
                let bytes = read_inside(root, path, maximum)?;
                check(
                    !bytes.is_empty() && bytes.len() as u64 <= maximum,
                    "gzip chunk size invalid",
                )?;
                if split && index + 1 < chunks.len() {
                    check(
                        bytes.len() as u64 == CHUNK_LIMIT,
                        "nonfinal gzip chunk short",
                    )?;
                }
                equal_number(chunk, "length", bytes.len() as u64)?;
                check(
                    string(chunk, "sha256")? == sha256(&bytes),
                    "gzip chunk SHA256 mismatch",
                )?;
                joined.extend_from_slice(&bytes);
                check(
                    joined.len() as u64 <= MAX_ARCHIVE_FILE_BYTES,
                    "gzip stream exceeds audit cap",
                )?;
            }
            equal_number(record, "gzip_length", joined.len() as u64)?;
            check(
                string(record, "gzip_sha256")? == sha256(&joined),
                "gzip stream SHA256 mismatch",
            )?;
            check(
                joined.len() >= 10
                    && joined[0..4] == [0x1f, 0x8b, 8, 0]
                    && joined[4..8] == [0, 0, 0, 0]
                    && joined[9] == 255,
                "gzip header not deterministic",
            )?;
            let mut decoder = GzDecoder::new(Cursor::new(joined.as_slice()));
            let mut raw = Vec::new();
            (&mut decoder)
                .take(declared_length + 1)
                .read_to_end(&mut raw)
                .map_err(|e| format!("gzip decode {logical}: {e}"))?;
            check(
                decoder.get_ref().position() == joined.len() as u64,
                "gzip stream has trailing bytes",
            )?;
            let mut encoder = GzBuilder::new()
                .mtime(0)
                .operating_system(255)
                .write(Vec::new(), Compression::best());
            encoder
                .write_all(&raw)
                .map_err(|e| format!("gzip reencode: {e}"))?;
            check(
                encoder.finish().map_err(|e| format!("gzip finish: {e}"))? == joined,
                "gzip stream not canonical",
            )?;
            (raw, joined.len() as u64, true)
        }
        _ => return Err(format!("unknown archive record kind: {kind}")),
    };
    check(
        raw.len() as u64 == declared_length,
        "recovered raw length mismatch",
    )?;
    check(
        sha256(&raw) == expected_hash,
        "recovered raw SHA256 mismatch",
    )?;
    Ok((logical.into(), raw, stored_length, compressed))
}
fn audit_archive(archive: &Path) -> Result<Value, String> {
    let root = fs::canonicalize(archive).map_err(|e| format!("archive: {e}"))?;
    check(root.is_dir(), "archive is not a directory")?;
    let manifest_bytes = read_inside(&root, "manifest.json", SPLIT_AT - 1)?;
    check(
        manifest_bytes.len() < SPLIT_AT as usize,
        "manifest exceeds component size cap",
    )?;
    let manifest: Value = serde_json::from_slice(&manifest_bytes)
        .map_err(|e| format!("archive manifest JSON: {e}"))?;
    check(
        manifest["schema"] == "m61-dickson-m8-evidence-pack/v1",
        "archive schema mismatch",
    )?;
    check(
        manifest["format"] == "gzip-mtime0-os255-level9",
        "archive format mismatch",
    )?;
    equal_number(&manifest, "chunk_limit_bytes", CHUNK_LIMIT)?;
    let packer_hash = string(&manifest, "packer_source_sha256")?;
    check(
        packer_hash.len() == 64 && packer_hash.bytes().all(|b| b.is_ascii_hexdigit()),
        "packer source SHA256 malformed",
    )?;
    let omitted = &manifest["omitted_binary"];
    check(
        string(omitted, "path")? == "qualifier/verifier",
        "omitted binary path mismatch",
    )?;
    equal_number(omitted, "original_length", FROZEN_QUALIFIER_LENGTH)?;
    check(
        string(omitted, "mode")? == "0555",
        "omitted binary mode mismatch",
    )?;
    check(
        string(omitted, "original_sha256")? == FROZEN_QUALIFIER_SHA256,
        "omitted binary SHA256 pin mismatch",
    )?;
    let records = manifest["files"]
        .as_array()
        .ok_or("archive files array missing")?;
    check(
        !records.is_empty() && records.len() <= 64,
        "archive file count invalid",
    )?;
    let mut recovered = BTreeMap::<String, Vec<u8>>::new();
    let mut used_storage = BTreeSet::new();
    let mut prior = String::new();
    let mut raw_bytes = 0u64;
    let mut stored_bytes = 0u64;
    let mut gzip_files = 0u64;
    for record in records {
        let logical = string(record, "path")?;
        check(
            prior.as_str() < logical,
            "archive file records not strictly sorted",
        )?;
        prior = logical.into();
        let (logical, bytes, stored, compressed) = decode_entry(&root, record, &mut used_storage)?;
        raw_bytes = raw_bytes
            .checked_add(bytes.len() as u64)
            .ok_or("raw byte count overflow")?;
        stored_bytes = stored_bytes
            .checked_add(stored)
            .ok_or("stored byte count overflow")?;
        check(
            raw_bytes <= MAX_ARCHIVE_TOTAL_BYTES && stored_bytes <= MAX_ARCHIVE_TOTAL_BYTES,
            "archive total byte cap exceeded",
        )?;
        if compressed {
            gzip_files += 1;
        }
        check(
            recovered.insert(logical, bytes).is_none(),
            "duplicate archive file",
        )?;
    }
    used_storage.insert("manifest.json".into());
    check(
        archive_inventory(&root)? == used_storage,
        "archive inventory mismatch",
    )?;
    for (logical, pinned_hash) in PINNED_RAW_HASHES {
        let raw = recovered
            .get(logical)
            .ok_or_else(|| format!("required packed file missing: {logical}"))?;
        check(
            sha256(raw) == pinned_hash,
            &format!("frozen {logical} SHA256 pin mismatch"),
        )?;
    }
    check(
        recovered.len() == PINNED_RAW_HASHES.len(),
        "unexpected packed logical file",
    )?;
    for logical in REQUIRED_GZIP {
        let record = records
            .iter()
            .find(|r| r["path"] == logical)
            .ok_or("required gzip record missing")?;
        check(
            record["kind"] == "gzip",
            &format!("required {logical} is not gzip packed"),
        )?;
    }
    let census_bytes = recovered
        .get("census.json")
        .ok_or("recovered census missing")?;
    let census: Value =
        serde_json::from_slice(census_bytes).map_err(|e| format!("recovered census JSON: {e}"))?;
    let (stats, entries) = audit(&census)?;
    let summary: Value = serde_json::from_slice(recovered.get("panel_summary.json").unwrap())
        .map_err(|e| format!("recovered summary JSON: {e}"))?;
    let analysis: Value = serde_json::from_slice(recovered.get("analysis.json").unwrap())
        .map_err(|e| format!("recovered analysis JSON: {e}"))?;
    check(
        summary["status"] == "verified_complete"
            && summary["producer_receipt_sha256"] == FROZEN_RECEIPT_SHA256,
        "recovered panel summary not tied to frozen receipt",
    )?;
    check(
        analysis["status"] == "verified_complete" && analysis["custody_valid"] == true,
        "recovered analysis not verified complete",
    )?;
    Ok(
        json!({"schema":"m61-dickson-m8-archive-audit/v1","passed":true,
        "scope":"lossless_archive_and_supplemental_metadata",
        "source_sha256":source_sha256()?,"manifest_sha256":sha256(&manifest_bytes),
        "receipt_sha256":sha256(census_bytes),"file_count":records.len(),
        "gzip_files":gzip_files,"copy_files":records.len() as u64-gzip_files,
        "raw_bytes":raw_bytes,"stored_bytes":stored_bytes,
        "omitted_qualifier_sha256":FROZEN_QUALIFIER_SHA256,
        "p":P,"b":B,"four_table_entries":entries,"unique_rows":stats.count,
        "rank":stats.rank,"covered_columns":stats.covered,
        "u_distinct":stats.u_distinct,"u_max_bin":stats.u_max_bin}),
    )
}
fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let result = match args.as_slice() {
        [command, path] if command == "audit" => audit_file(Path::new(path)),
        [command, path] if command == "audit-archive" => audit_archive(Path::new(path)),
        _ => Err(
            "usage: m61-dickson-m8-postrun-audit audit CENSUS_JSON | audit-archive ARCHIVE_DIR"
                .into(),
        ),
    };
    match result {
        Ok(value) => println!("{value}"),
        Err(error) => {
            eprintln!("POSTRUN_AUDIT_REJECT {error}");
            std::process::exit(1);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{Compression, GzBuilder};
    use std::io::Write;

    fn fixture() -> (Value, Vec<(u64, u64)>) {
        let base = vec![(0, 1); 8];
        let labels = (0..8).map(|i| json!([i, 1])).collect::<Vec<_>>();
        (
            json!({"rows":[{"labels":labels,"section":{"a":[0,0,0,0,0],
            "b":[0,0,5,1]}}],"u_histogram":{"5":1},"u_distinct":1,
            "u_max_bin":1,"unique_rows":1,"rank":1,"covered_columns":8,
            "partition_multiplicity":70,"disjoint_matches":70,
            "raw_matches":70,"overlap_rejections":0}),
            base,
        )
    }
    #[test]
    fn derived_claim_mutations_are_refused() {
        let (good, base) = fixture();
        assert!(audit_rows(&good, &base).is_ok());
        for key in [
            "u_distinct",
            "u_max_bin",
            "rank",
            "covered_columns",
            "partition_multiplicity",
            "disjoint_matches",
        ] {
            let mut bad = good.clone();
            bad[key] = json!(bad[key].as_u64().unwrap() + 1);
            assert!(
                audit_rows(&bad, &base).is_err(),
                "accepted mutation of {key}"
            );
        }
        let mut bad = good.clone();
        bad["u_histogram"]["5"] = json!(2);
        assert!(audit_rows(&bad, &base).is_err());
    }
    #[test]
    fn direct_dickson_root_count() {
        let (roots, base) = roots_and_base();
        assert_eq!(roots.len(), 32);
        assert_eq!(base.len(), 18);
        assert_eq!(four_entries(&base), 48_960);
    }

    #[test]
    fn gzip_chunk_corruption_is_rejected() {
        let temp = std::env::temp_dir().join(format!(
            "m8-postrun-archive-test-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(temp.join("packed")).unwrap();
        let root = fs::canonicalize(&temp).unwrap();
        let original = b"a small exact archive test";
        let mut writer = GzBuilder::new()
            .mtime(0)
            .operating_system(255)
            .write(Vec::new(), Compression::best());
        writer.write_all(original).unwrap();
        let compressed = writer.finish().unwrap();
        fs::write(root.join("packed/test.txt.gz"), &compressed).unwrap();
        let record = json!({"path":"test.txt","kind":"gzip",
            "original_length":original.len(),"original_sha256":sha256(original),
            "gzip_length":compressed.len(),"gzip_sha256":sha256(&compressed),
            "chunks":[{"path":"packed/test.txt.gz","length":compressed.len(),
                "sha256":sha256(&compressed)}]});
        let (_, decoded, _, _) = decode_entry(&root, &record, &mut BTreeSet::new()).unwrap();
        assert_eq!(decoded, original);
        let mut damaged = compressed.clone();
        damaged[10] ^= 1;
        fs::write(root.join("packed/test.txt.gz"), damaged).unwrap();
        assert!(decode_entry(&root, &record, &mut BTreeSet::new()).is_err());
        fs::remove_dir_all(root).unwrap();
    }
}
