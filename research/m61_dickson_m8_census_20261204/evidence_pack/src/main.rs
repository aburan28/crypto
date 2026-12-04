//! Lossless post-run archive. The producer, verifier and frozen panel source
//! are not called or changed. The omitted copied verifier binary is pinned.

use flate2::{read::GzDecoder, Compression, GzBuilder};
use serde::{Deserialize, Serialize};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
use std::fs::{self, OpenOptions};
use std::io::{Read, Write};
use std::os::unix::fs::PermissionsExt;
use std::path::{Component, Path, PathBuf};

const SCHEMA: &str = "m61-dickson-m8-evidence-pack/v1";
const FORMAT: &str = "gzip-mtime0-os255-level9";
const SPLIT_AT: usize = 65_536;
const CHUNK_LIMIT: usize = 61_440;
const MAX_RAW_FILE: u64 = 32 * 1024 * 1024;
const MAX_FILES: usize = 64;
const LARGE: [&str; 4] = [
    "analysis.json",
    "census.json",
    "census.stdout",
    "panel_summary.json",
];
const SOURCE_MAIN: &[u8] = include_bytes!("main.rs");
const SOURCE_TOML: &[u8] = include_bytes!("../Cargo.toml");
const SOURCE_LOCK: &[u8] = include_bytes!("../Cargo.lock");

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest {
    schema: String,
    format: String,
    chunk_limit_bytes: u64,
    packer_source_sha256: String,
    files: Vec<FileRecord>,
    omitted_binary: OmittedBinary,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "lowercase", deny_unknown_fields)]
enum FileRecord {
    Copy {
        path: String,
        original_length: u64,
        original_sha256: String,
        stored_path: String,
        stored_length: u64,
        stored_sha256: String,
    },
    Gzip {
        path: String,
        original_length: u64,
        original_sha256: String,
        gzip_length: u64,
        gzip_sha256: String,
        chunks: Vec<Chunk>,
    },
}

impl FileRecord {
    fn path(&self) -> &str {
        match self {
            Self::Copy { path, .. } | Self::Gzip { path, .. } => path,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Chunk {
    path: String,
    length: u64,
    sha256: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct OmittedBinary {
    path: String,
    original_length: u64,
    original_sha256: String,
    mode: String,
}

fn fail<T>(message: impl Into<String>) -> Result<T, String> {
    Err(message.into())
}

fn check(ok: bool, message: impl Into<String>) -> Result<(), String> {
    if ok {
        Ok(())
    } else {
        fail(message)
    }
}

fn hex_hash(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn source_hash() -> Result<String, String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut hash = Sha256::new();
    for (i, (name, embedded)) in [
        ("src/main.rs", SOURCE_MAIN),
        ("Cargo.toml", SOURCE_TOML),
        ("Cargo.lock", SOURCE_LOCK),
    ]
    .iter()
    .enumerate()
    {
        let current = fs::read(root.join(name)).map_err(|e| format!("{name}: {e}"))?;
        check(
            current == *embedded,
            format!("packer source changed after build: {name}"),
        )?;
        if i != 0 {
            hash.update([0]);
        }
        hash.update(embedded);
    }
    Ok(format!("{:x}", hash.finalize()))
}

fn read_bytes(path: &Path, maximum: u64) -> Result<Vec<u8>, String> {
    let metadata = fs::symlink_metadata(path).map_err(|e| format!("{}: {e}", path.display()))?;
    check(
        metadata.file_type().is_file(),
        format!("{} is not a regular file", path.display()),
    )?;
    let size = metadata.len();
    check(
        size <= maximum,
        format!("{} exceeds byte cap", path.display()),
    )?;
    fs::read(path).map_err(|e| format!("{}: {e}", path.display()))
}

fn write_new(path: &Path, bytes: &[u8]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|e| format!("{}: {e}", parent.display()))?;
    }
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| format!("refuse replacement {}: {e}", path.display()))?;
    file.write_all(bytes)
        .map_err(|e| format!("{}: {e}", path.display()))?;
    file.sync_all()
        .map_err(|e| format!("{}: {e}", path.display()))
}

fn new_empty_dir(path: &Path) -> Result<PathBuf, String> {
    if path.exists() {
        check(
            !fs::symlink_metadata(path)
                .map_err(|e| e.to_string())?
                .file_type()
                .is_symlink(),
            format!("{} must not be a symlink", path.display()),
        )?;
        check(
            path.is_dir()
                && fs::read_dir(path)
                    .map_err(|e| e.to_string())?
                    .next()
                    .is_none(),
            format!("{} must be a new or empty directory", path.display()),
        )?;
    }
    fs::create_dir_all(path).map_err(|e| format!("{}: {e}", path.display()))?;
    fs::canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))
}

fn separate_destination(source: &Path, destination: &Path) -> Result<(), String> {
    let source = fs::canonicalize(source).map_err(|e| format!("source: {e}"))?;
    let parent = destination
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let parent = fs::canonicalize(parent).map_err(|e| format!("destination parent: {e}"))?;
    let final_component = destination
        .file_name()
        .ok_or("destination has no final component")?;
    let candidate = parent.join(final_component);
    check(
        !candidate.starts_with(&source) && !source.starts_with(&candidate),
        "source and destination directories must not contain each other",
    )
}

fn relative_string(root: &Path, path: &Path) -> Result<String, String> {
    let relative = path.strip_prefix(root).map_err(|e| e.to_string())?;
    let mut parts = Vec::new();
    for component in relative.components() {
        match component {
            Component::Normal(part) => parts.push(part.to_str().ok_or("nonutf8 path")?.to_owned()),
            _ => return fail("non-normal relative path"),
        }
    }
    check(!parts.is_empty(), "empty relative path")?;
    Ok(parts.join("/"))
}

fn safe_relative(path: &str) -> Result<(), String> {
    check(
        !path.is_empty()
            && !path.contains('\\')
            && !path.starts_with('/')
            && Path::new(path)
                .components()
                .all(|c| matches!(c, Component::Normal(_))),
        format!("unsafe relative path {path}"),
    )
}

fn inventory(root: &Path) -> Result<Vec<String>, String> {
    fn visit(root: &Path, directory: &Path, names: &mut Vec<String>) -> Result<(), String> {
        for entry in fs::read_dir(directory).map_err(|e| format!("{}: {e}", directory.display()))? {
            let entry = entry.map_err(|e| e.to_string())?;
            let path = entry.path();
            let metadata = fs::symlink_metadata(&path).map_err(|e| e.to_string())?;
            if metadata.file_type().is_dir() {
                visit(root, &path, names)?;
            } else if metadata.file_type().is_file() {
                names.push(relative_string(root, &path)?);
            } else {
                return fail(format!("unsupported file type {}", path.display()));
            }
        }
        Ok(())
    }
    let mut names = Vec::new();
    visit(root, root, &mut names)?;
    names.sort();
    check(names.len() <= MAX_FILES, "too many archive files")?;
    Ok(names)
}

fn deterministic_gzip(raw: &[u8]) -> Result<Vec<u8>, String> {
    let mut encoder = GzBuilder::new()
        .mtime(0)
        .operating_system(255)
        .write(Vec::new(), Compression::best());
    encoder.write_all(raw).map_err(|e| e.to_string())?;
    encoder.finish().map_err(|e| e.to_string())
}

fn chunk_name(original: &str, split: bool, index: usize) -> String {
    if split {
        format!("packed/{original}.gz.part{index:04}")
    } else {
        format!("packed/{original}.gz")
    }
}

fn pack(raw_arg: &Path, archive_arg: &Path) -> Result<Manifest, String> {
    let raw = fs::canonicalize(raw_arg).map_err(|e| format!("raw directory: {e}"))?;
    check(raw.is_dir(), "raw input is not a directory")?;
    let names = inventory(&raw)?;
    check(
        names.iter().any(|n| n == "qualifier/verifier"),
        "qualifier binary missing",
    )?;
    for required in LARGE {
        check(
            names.iter().any(|n| n == required),
            format!("required receipt missing: {required}"),
        )?;
    }
    separate_destination(&raw, archive_arg)?;
    let archive = new_empty_dir(archive_arg)?;
    check(
        !archive.starts_with(&raw) && !raw.starts_with(&archive),
        "archive and raw directory must not contain each other",
    )?;
    let binary_bytes = read_bytes(&raw.join("qualifier/verifier"), MAX_RAW_FILE)?;
    let omitted_binary = OmittedBinary {
        path: "qualifier/verifier".into(),
        original_length: binary_bytes.len() as u64,
        original_sha256: hex_hash(&binary_bytes),
        mode: "0555".into(),
    };
    let mut files = Vec::new();
    for name in names {
        if name == "qualifier/verifier" {
            continue;
        }
        let bytes = read_bytes(&raw.join(&name), MAX_RAW_FILE)?;
        let original_length = bytes.len() as u64;
        let original_sha256 = hex_hash(&bytes);
        if LARGE.contains(&name.as_str()) {
            let gzip = deterministic_gzip(&bytes)?;
            let split = gzip.len() >= SPLIT_AT;
            let slices: Vec<&[u8]> = if split {
                gzip.chunks(CHUNK_LIMIT).collect()
            } else {
                vec![gzip.as_slice()]
            };
            let mut chunks = Vec::new();
            for (i, slice) in slices.iter().enumerate() {
                let path = chunk_name(&name, split, i);
                write_new(&archive.join(&path), slice)?;
                chunks.push(Chunk {
                    path,
                    length: slice.len() as u64,
                    sha256: hex_hash(slice),
                });
            }
            files.push(FileRecord::Gzip {
                path: name,
                original_length,
                original_sha256,
                gzip_length: gzip.len() as u64,
                gzip_sha256: hex_hash(&gzip),
                chunks,
            });
        } else {
            check(
                bytes.len() < SPLIT_AT,
                format!("unexpected oversized raw file: {name}"),
            )?;
            let stored_path = format!("raw/{name}");
            write_new(&archive.join(&stored_path), &bytes)?;
            files.push(FileRecord::Copy {
                path: name,
                original_length,
                original_sha256,
                stored_path,
                stored_length: bytes.len() as u64,
                stored_sha256: hex_hash(&bytes),
            });
        }
    }
    let manifest = Manifest {
        schema: SCHEMA.into(),
        format: FORMAT.into(),
        chunk_limit_bytes: CHUNK_LIMIT as u64,
        packer_source_sha256: source_hash()?,
        files,
        omitted_binary,
    };
    let mut serialized = serde_json::to_vec_pretty(&manifest).map_err(|e| e.to_string())?;
    serialized.push(b'\n');
    check(
        serialized.len() < SPLIT_AT,
        "manifest exceeds component size cap",
    )?;
    write_new(&archive.join("manifest.json"), &serialized)?;
    let _ = verify_archive(&archive, Some(&raw))?;
    Ok(manifest)
}

fn read_manifest(archive: &Path) -> Result<(Manifest, String), String> {
    let bytes = read_bytes(&archive.join("manifest.json"), SPLIT_AT as u64 - 1)?;
    let manifest: Manifest = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    Ok((manifest, hex_hash(&bytes)))
}

struct Recovered {
    manifest: Manifest,
    manifest_sha256: String,
    files: Vec<(String, Vec<u8>)>,
    raw_bytes: u64,
    packed_bytes: u64,
}

fn verify_archive(archive_arg: &Path, raw_arg: Option<&Path>) -> Result<Recovered, String> {
    let archive = fs::canonicalize(archive_arg).map_err(|e| format!("archive: {e}"))?;
    let raw = raw_arg
        .map(fs::canonicalize)
        .transpose()
        .map_err(|e| format!("raw: {e}"))?;
    let (manifest, manifest_sha256) = read_manifest(&archive)?;
    check(
        manifest.schema == SCHEMA
            && manifest.format == FORMAT
            && manifest.chunk_limit_bytes == CHUNK_LIMIT as u64
            && manifest.files.len() <= MAX_FILES,
        "manifest schema/format/chunk cap mismatch",
    )?;
    check(
        manifest.packer_source_sha256.len() == 64
            && manifest
                .packer_source_sha256
                .bytes()
                .all(|b| b.is_ascii_hexdigit()),
        "packer source hash malformed",
    )?;
    check(
        manifest.omitted_binary.path == "qualifier/verifier"
            && manifest.omitted_binary.mode == "0555"
            && manifest.omitted_binary.original_length <= MAX_RAW_FILE
            && manifest.omitted_binary.original_sha256.len() == 64
            && manifest
                .omitted_binary
                .original_sha256
                .bytes()
                .all(|b| b.is_ascii_hexdigit()),
        "omitted qualifier metadata malformed",
    )?;
    let mut expected_archive = BTreeSet::new();
    expected_archive.insert("manifest.json".to_owned());
    let mut prior = String::new();
    let mut recovered = Vec::new();
    let mut raw_bytes = 0u64;
    let mut packed_bytes = 0u64;
    let mut compressed_seen = BTreeSet::new();
    for record in &manifest.files {
        let name = record.path();
        safe_relative(name)?;
        check(
            name > prior.as_str(),
            "manifest files must be strictly sorted",
        )?;
        prior = name.to_owned();
        let (bytes, original_length, original_sha256) = match record {
            FileRecord::Copy {
                original_length,
                original_sha256,
                stored_path,
                stored_length,
                stored_sha256,
                ..
            } => {
                check(
                    !LARGE.contains(&name),
                    format!("oversized receipt not compressed: {name}"),
                )?;
                let expected = format!("raw/{name}");
                check(
                    stored_path == &expected
                        && *stored_length == *original_length
                        && stored_sha256 == original_sha256
                        && *stored_length < SPLIT_AT as u64,
                    format!("copy record inconsistent: {name}"),
                )?;
                expected_archive.insert(stored_path.clone());
                let bytes = read_bytes(&archive.join(stored_path), SPLIT_AT as u64 - 1)?;
                check(
                    bytes.len() as u64 == *stored_length && hex_hash(&bytes) == *stored_sha256,
                    format!("copy hash/length mismatch: {name}"),
                )?;
                packed_bytes += bytes.len() as u64;
                (bytes, *original_length, original_sha256)
            }
            FileRecord::Gzip {
                original_length,
                original_sha256,
                gzip_length,
                gzip_sha256,
                chunks,
                ..
            } => {
                check(
                    LARGE.contains(&name),
                    format!("unexpected compressed receipt: {name}"),
                )?;
                compressed_seen.insert(name.to_owned());
                check(
                    !chunks.is_empty() && *gzip_length > 0,
                    format!("empty gzip record: {name}"),
                )?;
                let split = *gzip_length >= SPLIT_AT as u64;
                let expected_chunks = if split {
                    (*gzip_length as usize).div_ceil(CHUNK_LIMIT)
                } else {
                    1
                };
                check(
                    chunks.len() == expected_chunks,
                    format!("wrong chunk count: {name}"),
                )?;
                let mut gzip = Vec::new();
                for (i, chunk) in chunks.iter().enumerate() {
                    let expected = chunk_name(name, split, i);
                    let maximum = if split { CHUNK_LIMIT } else { SPLIT_AT - 1 };
                    check(
                        chunk.path == expected
                            && chunk.length > 0
                            && chunk.length <= maximum as u64,
                        format!("chunk name/size invalid: {name} #{i}"),
                    )?;
                    expected_archive.insert(chunk.path.clone());
                    let bytes = read_bytes(&archive.join(&chunk.path), maximum as u64)?;
                    check(
                        bytes.len() as u64 == chunk.length && hex_hash(&bytes) == chunk.sha256,
                        format!("chunk digest/length mismatch: {name} #{i}"),
                    )?;
                    gzip.extend_from_slice(&bytes);
                }
                check(
                    gzip.len() as u64 == *gzip_length && hex_hash(&gzip) == *gzip_sha256,
                    format!("gzip digest/length mismatch: {name}"),
                )?;
                check(
                    gzip.len() >= 10
                        && gzip[0..4] == [0x1f, 0x8b, 8, 0]
                        && gzip[4..8] == [0, 0, 0, 0]
                        && gzip[9] == 255,
                    format!("non-deterministic gzip header: {name}"),
                )?;
                check(
                    *original_length <= MAX_RAW_FILE,
                    "declared raw length exceeds cap",
                )?;
                let mut decoder = GzDecoder::new(gzip.as_slice());
                let mut bytes = Vec::new();
                decoder
                    .by_ref()
                    .take(original_length + 1)
                    .read_to_end(&mut bytes)
                    .map_err(|e| format!("gzip decompression {name}: {e}"))?;
                check(
                    bytes.len() as u64 == *original_length,
                    format!("decompressed length mismatch: {name}"),
                )?;
                check(
                    deterministic_gzip(&bytes)? == gzip,
                    format!("gzip stream is not canonical: {name}"),
                )?;
                packed_bytes += gzip.len() as u64;
                (bytes, *original_length, original_sha256)
            }
        };
        check(
            original_length <= MAX_RAW_FILE
                && bytes.len() as u64 == original_length
                && hex_hash(&bytes) == *original_sha256,
            format!("original digest/length mismatch: {name}"),
        )?;
        if let Some(raw) = raw.as_ref() {
            let original = read_bytes(&raw.join(name), MAX_RAW_FILE)?;
            check(
                original == bytes,
                format!("raw comparison mismatch: {name}"),
            )?;
        }
        raw_bytes += original_length;
        recovered.push((name.to_owned(), bytes));
    }
    check(
        compressed_seen == LARGE.into_iter().map(str::to_owned).collect(),
        "four required compressed receipts not all present",
    )?;
    let actual_archive: BTreeSet<_> = inventory(&archive)?.into_iter().collect();
    check(
        actual_archive == expected_archive,
        "archive has missing or extra component files",
    )?;
    if let Some(raw) = raw.as_ref() {
        let binary = read_bytes(&raw.join("qualifier/verifier"), MAX_RAW_FILE)?;
        check(
            binary.len() as u64 == manifest.omitted_binary.original_length
                && hex_hash(&binary) == manifest.omitted_binary.original_sha256,
            "original omitted verifier does not match pin",
        )?;
        let actual_raw: BTreeSet<_> = inventory(raw)?.into_iter().collect();
        let mut expected_raw: BTreeSet<_> =
            recovered.iter().map(|(name, _)| name.clone()).collect();
        expected_raw.insert("qualifier/verifier".into());
        check(
            actual_raw == expected_raw,
            "raw directory file inventory differs",
        )?;
    }
    Ok(Recovered {
        manifest,
        manifest_sha256,
        files: recovered,
        raw_bytes,
        packed_bytes,
    })
}

fn unpack(
    archive: &Path,
    output_arg: &Path,
    qualifier: Option<&Path>,
) -> Result<Recovered, String> {
    let recovered = verify_archive(archive, None)?;
    let qualifier_bytes = qualifier
        .map(|path| read_bytes(path, MAX_RAW_FILE))
        .transpose()?;
    if let Some(bytes) = qualifier_bytes.as_ref() {
        check(
            bytes.len() as u64 == recovered.manifest.omitted_binary.original_length
                && hex_hash(bytes) == recovered.manifest.omitted_binary.original_sha256,
            "supplied qualifier binary does not match archive pin",
        )?;
    }
    separate_destination(archive, output_arg)?;
    let output = new_empty_dir(output_arg)?;
    check(
        !output.starts_with(fs::canonicalize(archive).map_err(|e| e.to_string())?),
        "unpack output resolves inside archive",
    )?;
    for (name, bytes) in &recovered.files {
        write_new(&output.join(name), bytes)?;
    }
    if let Some(bytes) = qualifier_bytes {
        let path = output.join("qualifier/verifier");
        write_new(&path, &bytes)?;
        fs::set_permissions(&path, fs::Permissions::from_mode(0o555))
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let _ = verify_archive(archive, Some(&output))?;
    }
    let _ = verify_archive(archive, None)?;
    Ok(recovered)
}

fn report(action: &str, result: &Recovered, archive: &Path, output: Option<&Path>) {
    println!(
        "{}",
        json!({"schema":"m61-dickson-m8-evidence-pack-action/v1",
        "action":action,"archive":archive.display().to_string(),
        "output":output.map(|p|p.display().to_string()),
        "manifest_sha256":result.manifest_sha256,
        "packer_source_sha256":result.manifest.packer_source_sha256,
        "files":result.files.len(),"raw_text_bytes":result.raw_bytes,
        "packed_component_bytes":result.packed_bytes,
        "omitted_qualifier_sha256":result.manifest.omitted_binary.original_sha256,
        "qualifier_restored":output.is_some_and(|p|p.join("qualifier/verifier").is_file())})
    );
}

fn run(args: &[String]) -> Result<(), String> {
    match args {
        [action,raw,archive] if action == "pack" => {
            let _ = source_hash()?;
            let _ = pack(Path::new(raw),Path::new(archive))?;
            let result=verify_archive(Path::new(archive),Some(Path::new(raw)))?;
            report("pack",&result,Path::new(archive),None);
            Ok(())
        },
        [action,archive] if action == "verify" => {
            let result=verify_archive(Path::new(archive),None)?;
            report("verify",&result,Path::new(archive),None);
            Ok(())
        },
        [action,archive,raw] if action == "verify" => {
            let result=verify_archive(Path::new(archive),Some(Path::new(raw)))?;
            report("verify",&result,Path::new(archive),None);
            Ok(())
        },
        [action,archive,output] if action == "unpack" => {
            let result=unpack(Path::new(archive),Path::new(output),None)?;
            report("unpack",&result,Path::new(archive),Some(Path::new(output)));
            Ok(())
        },
        [action,archive,output,qualifier] if action == "unpack" => {
            let result=unpack(Path::new(archive),Path::new(output),Some(Path::new(qualifier)))?;
            report("unpack",&result,Path::new(archive),Some(Path::new(output)));
            Ok(())
        },
        _ => fail("usage: m61-dickson-m8-evidence-pack pack RAW_DIR ARCHIVE_DIR | verify ARCHIVE_DIR [RAW_DIR] | unpack ARCHIVE_DIR OUTPUT_DIR [QUALIFIER_BINARY]"),
    }
}

fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if let Err(error) = run(&args) {
        eprintln!("M8_EVIDENCE_PACK_ERROR {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp(label: &str) -> PathBuf {
        let number = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path =
            std::env::temp_dir().join(format!("m8-pack-{label}-{}-{number}", std::process::id()));
        fs::create_dir(&path).unwrap();
        path
    }

    fn randomish(len: usize) -> Vec<u8> {
        let mut state = 0x1234_5678_9abc_def0u64;
        (0..len)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                (state >> 24) as u8
            })
            .collect()
    }

    #[test]
    fn lossless_split_roundtrip_and_mutation_rejection() {
        let root = temp("roundtrip");
        let raw = root.join("raw_input");
        fs::create_dir_all(raw.join("qualifier")).unwrap();
        for (i, name) in LARGE.iter().enumerate() {
            write_new(&raw.join(name), &randomish(100_000 + i * 3)).unwrap();
        }
        write_new(&raw.join("checks/control.stdout"), b"control passed\n").unwrap();
        write_new(&raw.join("qualifier/verifier"), b"binary fixture").unwrap();
        let archive = root.join("archive");
        pack(&raw, &archive).unwrap();
        let verified = verify_archive(&archive, Some(&raw)).unwrap();
        assert_eq!(verified.files.len(), 5);
        assert!(unpack(&archive, &archive.join("restored_inside_archive"), None).is_err());
        assert!(!archive.join("restored_inside_archive").exists());
        verify_archive(&archive, Some(&raw)).unwrap();
        assert!(verified.manifest.files.iter().any(|record| match record {
            FileRecord::Gzip { chunks, .. } => chunks.len() > 1,
            _ => false,
        }));
        let restored = root.join("restored");
        unpack(&archive, &restored, Some(&raw.join("qualifier/verifier"))).unwrap();
        assert_eq!(
            fs::metadata(restored.join("qualifier/verifier"))
                .unwrap()
                .permissions()
                .mode()
                & 0o777,
            0o555
        );
        verify_archive(&archive, Some(&restored)).unwrap();
        let chunk = verified
            .manifest
            .files
            .iter()
            .find_map(|record| match record {
                FileRecord::Gzip { chunks, .. } => Some(chunks[0].path.clone()),
                _ => None,
            })
            .unwrap();
        let path = archive.join(chunk);
        let mut bytes = fs::read(&path).unwrap();
        bytes[12] ^= 1;
        fs::write(path, bytes).unwrap();
        assert!(verify_archive(&archive, None).is_err());
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn deterministic_gzip_header_and_bytes() {
        let source = b"exact repeatable gzip";
        let a = deterministic_gzip(source).unwrap();
        let b = deterministic_gzip(source).unwrap();
        assert_eq!(a, b);
        assert_eq!(&a[4..8], &[0, 0, 0, 0]);
        assert_eq!(a[9], 255);
    }
}
