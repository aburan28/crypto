//! Native administrative restoration/encoding; no curve arithmetic or solver.
use regex::Regex;
use sha2::{Digest, Sha256};
use std::{
    error::Error,
    fs,
    io::Write,
    path::{Component, Path, PathBuf},
};
pub type Result<T> = std::result::Result<T, Box<dyn Error>>;
pub const REVISION: &str = "f13aa43879aa642f9f23e895d0d009bbb45655c4";
pub const ELL120: &str = "1329227995784915872903164452570400763";
pub const Q: &str = "2489023279";
pub fn need(b: bool, s: &str) -> Result<()> {
    if b {
        Ok(())
    } else {
        Err(s.into())
    }
}
pub fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
pub fn create(path: &Path, bytes: &[u8]) -> Result<()> {
    if let Some(p) = path.parent() {
        fs::create_dir_all(p)?;
    }
    let mut f = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(path)?;
    f.write_all(bytes)?;
    Ok(())
}
pub fn resolve(source: &str, dependency: &str) -> Result<String> {
    let mut p = PathBuf::new();
    let parent = Path::new(source).parent().ok_or("source parent")?;
    for c in parent.join(dependency).components() {
        match c {
            Component::Normal(s) => p.push(s),
            Component::CurDir => {}
            Component::ParentDir => need(p.pop(), "dependency escapes root")?,
            _ => return Err("absolute dependency".into()),
        }
    }
    Ok(p.to_str().ok_or("UTF8 path")?.to_owned())
}
pub fn dependencies(text: &str) -> Result<Vec<String>> {
    let mut values = Vec::new();
    for p in [
        r#"include(?:_str|_bytes)?!\s*\(\s*"([^"]+)""#,
        r#"#\[path\s*=\s*"([^"]+)"\]"#,
    ] {
        for capture in Regex::new(p)?.captures_iter(text) {
            values.push(capture[1].to_owned());
        }
    }
    Ok(values)
}
pub fn exact120(ell: &str, q: &str) -> Result<()> {
    need(
        ell == ELL120 && q == Q,
        "exact120 prime-degree and q32 binding",
    )
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn closure_paths_are_normalized_and_cannot_escape() {
        assert_eq!(resolve("src/a.rs", "../data/x.txt").unwrap(), "data/x.txt");
        assert!(resolve("src/a.rs", "../../secret").is_err());
        assert!(resolve("src/a.rs", "/secret").is_err());
    }
    #[test]
    fn literal_closure_matches_legacy_patterns() {
        assert_eq!(
            dependencies("include!(\"a.rs\"); include_str!(\"b.txt\"); #[path = \"c.rs\"] mod c;")
                .unwrap(),
            vec!["a.rs", "b.txt", "c.rs"]
        );
    }
    #[test]
    fn old_or_different_degree_is_not_silently_accepted() {
        assert!(exact120(ELL120, Q).is_ok());
        assert!(exact120("1208925819614629174706175", Q).is_err());
        assert!(exact120(ELL120, "41").is_err());
    }
}
