//! Verify every regular file in an exported source snapshot against a Git tree.
use std::{
    collections::BTreeMap,
    env,
    fs::{self, File},
    io::Write,
    path::Path,
    process::{Command, Stdio},
};
fn walk(root: &Path, dir: &Path, files: &mut Vec<String>) {
    for entry in fs::read_dir(dir).unwrap() {
        let entry = entry.unwrap();
        let path = entry.path();
        let ty = entry.file_type().unwrap();
        if ty.is_dir() {
            walk(root, &path, files);
        } else {
            assert!(
                ty.is_file(),
                "snapshot contains a non-regular file: {}",
                path.display()
            );
            let rel = path.strip_prefix(root).unwrap().to_str().unwrap();
            assert!(!rel.contains(['\n', '\r', '\\']), "unsupported filename");
            files.push(rel.to_owned());
        }
    }
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4, "usage: verify_snapshot SNAPSHOT COMMIT SCRATCH");
    let root = Path::new(&a[1]);
    assert!(root.is_absolute());
    let scratch = Path::new(&a[3]);
    fs::create_dir(scratch).expect("new scratch directory");
    let result = Command::new("git")
        .args(["ls-tree", "-r", "-z", &a[2]])
        .output()
        .unwrap();
    assert!(result.status.success());
    let mut expected = BTreeMap::new();
    for record in result.stdout.split(|b| *b == 0).filter(|s| !s.is_empty()) {
        let t = std::str::from_utf8(record).unwrap();
        let (header, path) = t.split_once('\t').unwrap();
        let h: Vec<_> = header.split(' ').collect();
        assert_eq!(h.len(), 3);
        if h[1] == "blob" {
            assert!(expected.insert(path.to_owned(), h[2].to_owned()).is_none());
        }
    }
    let mut files = Vec::new();
    walk(root, root, &mut files);
    files.sort();
    assert!(!files.is_empty());
    let input_path = scratch.join("paths.txt");
    let output_path = scratch.join("git-hashes.txt");
    let mut input = File::create(&input_path).unwrap();
    for p in &files {
        writeln!(input, "{p}").unwrap();
    }
    drop(input);
    let status = Command::new("git")
        .current_dir(root)
        .args(["hash-object", "--stdin-paths"])
        .stdin(Stdio::from(File::open(&input_path).unwrap()))
        .stdout(Stdio::from(File::create(&output_path).unwrap()))
        .status()
        .unwrap();
    assert!(status.success());
    let hashes = fs::read_to_string(&output_path).unwrap();
    let hashes: Vec<_> = hashes.lines().collect();
    assert_eq!(hashes.len(), files.len());
    for (path, hash) in files.iter().zip(hashes) {
        assert_eq!(
            expected.get(path).map(String::as_str),
            Some(hash),
            "snapshot differs: {path}"
        );
    }
    println!(
        "commit={} regular_files={} all_match=true",
        a[2],
        files.len()
    );
}
