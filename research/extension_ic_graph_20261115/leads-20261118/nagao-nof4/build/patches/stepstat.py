# dev instrumentation for f4_fp.rs (uncharged): per replay step sizes and op splits, stderr, F4_STEPSTAT=N replays
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a[:60],s.count(a)); s=s.replace(a,b)
rep("""fn arithmetic_mode() -> u8 {""","""thread_local! {
    /// dev: (replays printed, cascade ops of the current step, nonzero reduced rows)
    pub static STEPSTAT: std::cell::Cell<(usize, u64, usize)> = const { std::cell::Cell::new((0, 0, 0)) };
}
fn stepstat_n() -> usize {
    static N: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *N.get_or_init(|| std::env::var("F4_STEPSTAT").ok().and_then(|v| v.parse().ok()).unwrap_or(0))
}
fn arithmetic_mode() -> u8 {""")
rep("""        let tp2 = Instant::now();
""","""        let tp2 = Instant::now();
        let ops_s0 = field_ops_now();
""")
rep("""            reduced.and_then(|mut rows| {
                useful = rows.iter().map(|r| r.iter().any(|&v| v != 0)).collect();
                rows.retain(|r| r.iter().any(|&v| v != 0));
                if recording {
                    rec_rows = rows
                        .iter()
                        .map(|r| r.iter().map(|&v| v as u64).collect())
                        .collect();
                }
                let piv = match &block_classes {
                    Some(cls) => {""","""            let casc = field_ops_now() - ops_s0;
            reduced.and_then(|mut rows| {
                useful = rows.iter().map(|r| r.iter().any(|&v| v != 0)).collect();
                rows.retain(|r| r.iter().any(|&v| v != 0));
                STEPSTAT.with(|c| { let mut v = c.get(); v.1 = casc; v.2 = rows.len(); c.set(v); });
                if recording {
                    rec_rows = rows
                        .iter()
                        .map(|r| r.iter().map(|&v| v as u64).collect())
                        .collect();
                }
                let piv = match &block_classes {
                    Some(cls) => {""")
rep("""        let learned_now = !new_polys.is_empty();
        let learned_new = new_polys.len();""","""        let learned_now = !new_polys.is_empty();
        let learned_new = new_polys.len();
        if matches!(trace, TraceMode::Replay(_)) && STEPSTAT.with(|c| c.get().0) < stepstat_n() {
            let (_, casc, nz) = STEPSTAT.with(|c| c.get());
            let tot = field_ops_now() - ops_s0;
            let entries: usize = sparse.iter().map(|r| r.len()).sum();
            let red_entries: usize = sparse[n_pair_rows..].iter().map(|r| r.len()).sum();
            eprintln!("STEPSTAT step={} deg={} pair_rows={} reducers={} cols={} free={} entries={} red_entries={} nz_reduced={} rank={} new={} casc_ops={} rref_ops={} basis={}",
                replay_step, d, n_pair_rows, sparse.len() - n_pair_rows, n_cols, free_cols.len(), entries, red_entries, nz, pivots.len(), learned_new, casc, tot - casc, basis.len());
            if let TraceMode::Replay(t) = &trace { if replay_step == t.steps.len() { STEPSTAT.with(|c| { let mut v = c.get(); v.0 += 1; c.set(v); }); } }
        }""")
open(fn,"w").write(s); print("ok")
