# DEV follow-up to prune.py: the pruned rows' leading monomials stay `done` in symbolic
# preprocessing (no reducer is chosen for them), so the live rows' matrix and reduction
# are exactly those of the unpruned replay. Charged: one word per (popped monomial, extra) compare.
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a[:70],s.count(a)); s=s.replace(a,b)
rep("""    /// dev counters: (pruned replays, rank fallbacks, certification replays)""","""    /// packed leading monomials of the pruned rows of the current step (kept `done`)
    pub static PRUNE_DONE: std::cell::RefCell<Vec<u128>> = const { std::cell::RefCell::new(Vec::new()) };
    /// the same, unpacked, for the `Vec<u32>` path
    pub static PRUNE_DONE_V: std::cell::RefCell<Vec<Vec<u32>>> = const { std::cell::RefCell::new(Vec::new()) };
    /// dev counters: (pruned replays, rank fallbacks, certification replays)""")
rep("""        let alive_idx: Vec<usize> = (0..self.lms.len()).filter(|&i| alive[i]).collect();
        let mut extra: Vec<(usize, u128)> = Vec::new();
        while let Some(id) = t.queue.pop() {
            if t.done[id as usize] {
                continue;
            }
            t.done[id as usize] = true;
            let mono = t.monos[id as usize];""","""        let alive_idx: Vec<usize> = (0..self.lms.len()).filter(|&i| alive[i]).collect();
        let mut extra: Vec<(usize, u128)> = Vec::new();
        let keep_done: Vec<u128> = PRUNE_DONE.with(|x| x.borrow().clone());
        while let Some(id) = t.queue.pop() {
            if t.done[id as usize] {
                continue;
            }
            t.done[id as usize] = true;
            let mono = t.monos[id as usize];
            if !keep_done.is_empty() {
                super::jv_bitops::words(keep_done.len() as u64);
                if keep_done.contains(&mono) {
                    continue;
                }
            }""")
rep("""            while let Some(mono) = queue.pop() {
                if done.contains(&mono) {
                    continue;
                }
                done.insert(mono.clone());""","""            let keep_done_v: Vec<Vec<u32>> = PRUNE_DONE_V.with(|x| x.borrow().clone());
            while let Some(mono) = queue.pop() {
                if done.contains(&mono) {
                    continue;
                }
                done.insert(mono.clone());
                if !keep_done_v.is_empty() {
                    super::jv_bitops::words(keep_done_v.len() as u64);
                    if keep_done_v.contains(&mono) {
                        continue;
                    }
                }""")
# set the thread-locals right after the replay row selection, and force the sequential symbolic path
rep("""        let n_pair_rows = rows_poly.len();
        let (cols, sparse, tp1)""","""        let n_pair_rows = rows_poly.len();
        {
            let lmsv: Vec<Vec<u32>> = pruned_rows
                .iter()
                .filter(|(idx, _)| *idx < basis.len())
                .map(|(idx, m)| basis[*idx][0].0.iter().zip(m).map(|(x, y)| x + y).collect())
                .collect();
            PRUNE_DONE.with(|x| *x.borrow_mut() = lmsv.iter().map(|v| pack(v)).collect());
            PRUNE_DONE_V.with(|x| *x.borrow_mut() = lmsv);
        }
        let (cols, sparse, tp1)""")
rep("""                if symbolic_parallel() && rayon::current_num_threads() > 1 && rows_poly.len() >= 64""","""                if symbolic_parallel() && rayon::current_num_threads() > 1 && rows_poly.len() >= 64 && pruned_rows.is_empty()""")
open(fn,"w").write(s); print("ok")
