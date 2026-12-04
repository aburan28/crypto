# DEV follow-up: in a replay (F4_PRUNE>0), the deferred RREF's back-substitution is skipped
# for pivot rows whose pivot column is a pair row's leading monomial (an lcm column):
# F4 discards those rows (only rows with a new leading monomial become basis elements),
# and `back` reads only the forward rows, so every kept row is unchanged. Charged: one
# word per free column for the mask.
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a[:70],s.count(a)); s=s.replace(a,b)
rep("""    /// dev counters: (pruned replays, rank fallbacks, certification replays)""","""    /// free columns whose pivot rows are kept (back-substituted) by the next `rref32_deferred`
    pub static BACK_KEEP: std::cell::RefCell<Option<Vec<bool>>> = const { std::cell::RefCell::new(None) };
    /// dev counters: (pruned replays, rank fallbacks, certification replays)""")
rep("""    let n_cols = known.first().map_or(0, |(_, r)| r.len());
    let back = |i: usize| -> Vec<u32> {
        let (_, row) = &known[i];""","""    let n_cols = known.first().map_or(0, |(_, r)| r.len());
    let keep = BACK_KEEP.with(|k| k.borrow_mut().take());
    let back = |i: usize| -> Vec<u32> {
        let (pc, row) = &known[i];
        if let Some(k) = &keep {
            if !k[*pc] {
                return row.clone();
            }
        }""")
rep("""                    None => rref32_deferred(&mut rows, fp32, fp, deadline),""","""                    None => {
                        if matches!(trace, TraceMode::Replay(_)) && prune_cert() > 0 {
                            super::jv_bitops::words(free_cols.len() as u64);
                            BACK_KEEP.with(|k| *k.borrow_mut() = Some(free_cols.iter().map(|&c| !input_lm[c]).collect()));
                        }
                        rref32_deferred(&mut rows, fp32, fp, deadline)
                    }""")
open(fn,"w").write(s); print("ok")
