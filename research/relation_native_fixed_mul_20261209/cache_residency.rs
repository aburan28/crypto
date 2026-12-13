//! Read-only Linux page-residency metadata; never touch or advise file pages.
use std::{
    ffi::c_void,
    fs,
    io::Write,
    os::unix::io::AsRawFd,
    path::{Path, PathBuf},
};
unsafe extern "C" {
    fn getpagesize() -> i32;
    fn mmap(
        address: *mut c_void,
        length: usize,
        protection: i32,
        flags: i32,
        fd: i32,
        offset: i64,
    ) -> *mut c_void;
    fn mincore(address: *mut c_void, length: usize, vector: *mut u8) -> i32;
    fn munmap(address: *mut c_void, length: usize) -> i32;
}
fn resident(path: &Path) -> std::io::Result<(u64, u64)> {
    let file = fs::File::open(path)?;
    let size = file.metadata()?.len();
    if size == 0 {
        return Ok((0, 0));
    }
    let page = unsafe { getpagesize() } as u64;
    if page == 0 {
        return Err(std::io::Error::other("page size"));
    }
    let mut offset = 0u64;
    let mut count = 0u64;
    while offset < size {
        let len = (size - offset).min(64 * 1024 * 1024) as usize;
        let address = unsafe {
            mmap(
                std::ptr::null_mut(),
                len,
                0,
                2,
                file.as_raw_fd(),
                offset as i64,
            )
        };
        if address == usize::MAX as *mut c_void {
            return Err(std::io::Error::last_os_error());
        }
        let mut vector = vec![0u8; (len as u64).div_ceil(page) as usize];
        let code = unsafe { mincore(address, len, vector.as_mut_ptr()) };
        let error = std::io::Error::last_os_error();
        let unmap = unsafe { munmap(address, len) };
        if code != 0 {
            return Err(error);
        }
        if unmap != 0 {
            return Err(std::io::Error::last_os_error());
        }
        count += vector.iter().filter(|v| **v & 1 != 0).count() as u64;
        offset += len as u64;
    }
    Ok((count, page))
}
fn quote(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c < ' ' => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}
fn collect(root: &Path, files: &mut Vec<PathBuf>) -> std::io::Result<()> {
    for entry in fs::read_dir(root)? {
        let entry = entry?;
        let kind = entry.file_type()?;
        if kind.is_dir() {
            collect(&entry.path(), files)?;
        } else if kind.is_file() {
            files.push(entry.path());
        }
    }
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().collect();
    if args.len() != 3 {
        return Err("usage: cache-residency WORKSPACE NEW_RESULT".into());
    }
    let workspace = Path::new(&args[1]).canonicalize()?;
    if workspace != Path::new("/workspace") {
        return Err("fixed workspace".into());
    }
    let result = Path::new(&args[2]);
    if result.exists() {
        return Err("result exists".into());
    }
    let mut roots = vec![];
    let mut files = vec![];
    for entry in fs::read_dir(&workspace)? {
        let entry = entry?;
        if entry.file_type()?.is_dir()
            && entry.file_name().to_string_lossy().starts_with("relation-")
        {
            roots.push(entry.path());
        }
    }
    let packs = workspace.join("crypto/.git/objects/pack");
    if packs.is_dir() {
        roots.push(packs);
    }
    for root in &roots {
        collect(root, &mut files)?;
    }
    files.sort();
    files.dedup();
    let mut rows = vec![];
    for path in files {
        let size = fs::metadata(&path)?.len();
        match resident(&path) {
            Ok((pages, page_size)) => rows.push((
                pages * page_size,
                format!(
                    "{{\"path\":{},\"bytes\":{},\"resident_pages\":{},\"page_size\":{}}}",
                    quote(&path.to_string_lossy()),
                    size,
                    pages,
                    page_size
                ),
            )),
            Err(e) => rows.push((
                0,
                format!(
                    "{{\"path\":{},\"bytes\":{},\"error\":{}}}",
                    quote(&path.to_string_lossy()),
                    size,
                    quote(&e.to_string())
                ),
            )),
        }
    }
    rows.sort_by(|a, b| b.0.cmp(&a.0));
    let mut out = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(result)?;
    writeln!(out,"{{\"schema\":\"read-only-mincore-artifact-inventory/v1\",\"files\":{},\"page_content_reads_or_writes\":false,\"advice_or_Root_compiler\":false,\"records\":[{}]}}",rows.len(),rows.iter().map(|r|r.1.as_str()).collect::<Vec<_>>().join(","))?;
    out.sync_all()?;
    for (_, row) in rows.iter().take(12) {
        println!("{row}");
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn actual_written_and_empty_regular_files() {
        let dir =
            std::env::temp_dir().join(format!("native-residency-test-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let empty = dir.join("empty");
        fs::write(&empty, []).unwrap();
        assert_eq!(resident(&empty).unwrap(), (0, 0));
        let filled = dir.join("filled");
        fs::write(&filled, vec![7u8; 32768]).unwrap();
        let (pages, page) = resident(&filled).unwrap();
        assert!(pages > 0);
        assert!(pages * page >= 32768);
        assert!(resident(&dir.join("absent")).is_err());
        fs::remove_dir_all(dir).unwrap();
    }
}
