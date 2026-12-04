# dev profiling patch for jv_cover.rs nagao_decompose_using (uncharged bookkeeping only)
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a,s.count(a)); s=s.replace(a,b)
rep("pub fn nagao_decompose_using(",
"""thread_local! {
    /// dev profiling: (pre-solver tally, post tally, per-solution outcome tags)
    pub static NPROF: std::cell::RefCell<(Option<super::jv_bitops::JvTally>, Option<super::jv_bitops::JvTally>, Vec<&'static str>)> = std::cell::RefCell::new((None, None, Vec::new()));
}
pub fn nagao_decompose_using(""")
rep("""    let t_all = Instant::now();
    let m0 = f.muls();
    let mut v = r.v.clone();""","""    let t_all = Instant::now();
    let pb0 = super::jv_bitops::snapshot();
    let m0 = f.muls();
    let mut v = r.v.clone();""")
rep("""    f.count_public(6 * 10 * 8);
    cost.weil_muls = f.muls() - m0;
    let (sols, st) = match solver {""","""    f.count_public(6 * 10 * 8);
    cost.weil_muls = f.muls() - m0;
    NPROF.with(|n| { let mut n = n.borrow_mut(); n.0 = Some(super::jv_bitops::snapshot().since(&pb0)); n.2.clear(); });
    let (sols, st) = match solver {""")
rep("""    cost.fp_solutions = sols.len();
    let m1 = f.muls();""","""    cost.fp_solutions = sols.len();
    let pb1 = super::jv_bitops::snapshot();
    let m1 = f.muls();""")
rep("""            if c.0[1] != 0 {
                continue 'sol;
            }""","""            if c.0[1] != 0 {
                NPROF.with(|n| n.borrow_mut().2.push("coef_not_fp"));
                continue 'sol;
            }""")
rep("""        if roots.len() != 6 {
            continue;
        }""","""        if roots.len() != 6 {
            NPROF.with(|n| n.borrow_mut().2.push(match roots.len() { 0 => "uni_roots0", 1 => "uni_roots1", 2 => "uni_roots2", 3 => "uni_roots3", 4 => "uni_roots4", _ => "uni_roots5" }));
            continue;
        }""")
rep("""            let Some(&i) = by_x.get(&x) else {
                continue 'sol;
            };""","""            let Some(&i) = by_x.get(&x) else {
                NPROF.with(|n| n.borrow_mut().2.push("root_not_in_fb"));
                continue 'sol;
            };""")
rep("""            if y == E2::ZERO || f.sq(&y) != peval(f, &ctx.cov.hx, &xe) {
                continue 'sol;
            }""","""            if y == E2::ZERO || f.sq(&y) != peval(f, &ctx.cov.hx, &xe) {
                NPROF.with(|n| n.borrow_mut().2.push("y_check"));
                continue 'sol;
            }""")
rep("""            } else {
                continue 'sol;
            };
            options.push((i, vec![eps]));""","""            } else {
                NPROF.with(|n| n.borrow_mut().2.push("sign_mismatch"));
                continue 'sol;
            };
            options.push((i, vec![eps]));""")
rep("""        cost.split += 1;
        for combo""","""        cost.split += 1;
        NPROF.with(|n| n.borrow_mut().2.push("split"));
        for combo""")
rep("""    cost.post_muls = f.muls() - m1 + ring.muls.get();""","""    NPROF.with(|n| n.borrow_mut().1 = Some(super::jv_bitops::snapshot().since(&pb1)));
    cost.post_muls = f.muls() - m1 + ring.muls.get();""")
open(fn,"w").write(s); print("ok")
