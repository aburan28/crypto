# dev profiling patch for f4_fp.rs: tally of the final interreduction (uncharged bookkeeping)
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a,s.count(a)); s=s.replace(a,b)
rep("""fn arithmetic_mode() -> u8 {""","""thread_local! {
    /// dev profiling: the last run's final-interreduction tally and (alive basis size, reduced size)
    pub static F4PROF: std::cell::RefCell<(Option<super::jv_bitops::JvTally>, usize, usize)> = std::cell::RefCell::new((None, 0, 0));
}
fn arithmetic_mode() -> u8 {""")
rep("""    let ti = Instant::now();
    reduced = interreduce_linear(&reduced, n_vars, p, ord)
        .unwrap_or_else(|| interreduce(&reduced, p, ord));""","""    let ti = Instant::now();
    let ib = super::jv_bitops::snapshot();
    let alive_n = reduced.len();
    reduced = interreduce_linear(&reduced, n_vars, p, ord)
        .unwrap_or_else(|| interreduce(&reduced, p, ord));
    F4PROF.with(|x| *x.borrow_mut() = (Some(super::jv_bitops::snapshot().since(&ib)), alive_n, reduced.len()));""")
open(fn,"w").write(s); print("ok")
