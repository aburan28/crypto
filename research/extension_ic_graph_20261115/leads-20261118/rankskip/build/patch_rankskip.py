"""rankskip: a structural pre-check before a sparse rank check, active only with RANKSKIP=1.
A homogeneous matrix with an empty column has rank at most columns - 2, so it cannot carry the
certified rank columns - 1 that the check looks for. With RANKSKIP=1 such a check runs no Lanczos
attempt: it is recorded as a checkpoint with method "structural-precheck" and a refusal, and the
schedule (next_rows, the checkpoint count that seeds later checks) advances exactly as after a
failed check. The occupancy scan is charged one word per stored entry and one per column.
Usage: python3 -I patch_rankskip.py <mini23 dir>"""
import sys

path = sys.argv[1] + "/src/run50/jv_sparse_collection_rank.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


sub("""pub struct Tracker {""", """fn rankskip() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("RANKSKIP").is_ok_and(|v| v == "1"))
}
pub struct Tracker {""")
sub("""        let result =
            sparse_kernel::randomized_lanczos(&matrix, seed, self.options.max_preconditioners)?;""", """        let empty_column = rankskip() && {
            let mut seen = vec![false; matrix.columns];
            let mut nnz = 0u64;
            for r in &matrix.rows {
                for &(c, _) in r {
                    seen[c] = true;
                    nnz += 1;
                }
            }
            work::words(nnz + matrix.columns as u64);
            seen.iter().any(|&x| !x)
        };
        let result = if empty_column {
            sparse_kernel::ResultRow {
                method: "structural-precheck".into(),
                kernel: None,
                rank_certificate: None,
                counts: sparse_kernel::Counts::default(),
                legacy_products: 0,
                attempts: vec![],
                refusal: Some("empty column: rank below columns - 1".into()),
            }
        } else {
            sparse_kernel::randomized_lanczos(&matrix, seed, self.options.max_preconditioners)?
        };""")
open(path, "w").write(s)
print("rankskip patch applied")
