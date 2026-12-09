use std::{
    collections::BTreeSet,
    env, fs,
    path::{Component, Path, PathBuf},
    process::Command,
};
fn visit(dir: &Path, root: &Path, commit: &str, out: &mut BTreeSet<String>) {
    for e in fs::read_dir(dir).unwrap() {
        let path = e.unwrap().path();
        if path.is_dir() {
            visit(&path, root, commit, out);
            continue;
        }
        if path.extension().and_then(|x| x.to_str()) != Some("rs") {
            continue;
        }
        let Ok(text) = fs::read_to_string(&path) else {
            continue;
        };
        for line in text.lines() {
            if !(line.contains("#[path")
                || line.contains("include_str!")
                || line.contains("include_bytes!")
                || line.contains("include!("))
            {
                continue;
            }
            let Some(start) = line.find('"') else {
                continue;
            };
            let Some(end) = line[start + 1..].find('"') else {
                continue;
            };
            let fragment = &line[start + 1..start + 1 + end];
            if !fragment.starts_with("../") {
                continue;
            }
            let joined = path.parent().unwrap().join(fragment);
            let mut normalized = PathBuf::new();
            for c in joined.components() {
                match c {
                    Component::ParentDir => {
                        normalized.pop();
                    }
                    Component::CurDir => {}
                    _ => normalized.push(c.as_os_str()),
                }
            }
            if normalized.exists() {
                continue;
            }
            let Ok(rel) = normalized.strip_prefix(root) else {
                continue;
            };
            let Some(rel) = rel.to_str() else { continue };
            let spec = format!("{commit}:{rel}");
            if Command::new("git")
                .args(["cat-file", "-e", &spec])
                .status()
                .unwrap()
                .success()
            {
                out.insert(rel.into());
            }
        }
    }
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let root = Path::new(&a[1]);
    let mut out = BTreeSet::new();
    visit(&root.join("src"), root, &a[2], &mut out);
    for p in out {
        println!("{p}");
    }
}
