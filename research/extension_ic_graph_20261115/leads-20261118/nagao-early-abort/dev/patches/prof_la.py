# dev profiling patch for zero_dim_la_counted.rs fast_inner (uncharged bookkeeping only)
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a,s.count(a)); s=s.replace(a,b)
rep("""/// This thread's cumulative linear-stage operation counts.""","""thread_local! {
    /// dev profiling: stage marks (name, cumulative LinOps), bm accumulator, (delta, fpoly_deg, roots, tries)
    pub static LPROF: std::cell::RefCell<(Vec<(&'static str, LinOps)>, LinOps, [u64; 4])> = std::cell::RefCell::new((Vec::new(), LinOps::default(), [0; 4]));
}
fn lmark(name: &'static str) {
    let s = lin_ops_snapshot();
    LPROF.with(|l| l.borrow_mut().0.push((name, s)));
}
/// This thread's cumulative linear-stage operation counts.""")
rep("""    let fp = Fp::new(p);
    c_rng(1);
    let mut lrng = StdRng::seed_from_u64(rng.gen());""","""    let fp = Fp::new(p);
    LPROF.with(|l| { let mut l = l.borrow_mut(); l.0.clear(); l.1 = LinOps::default(); l.2 = [0; 4]; });
    lmark("start");
    c_rng(1);
    let mut lrng = StdRng::seed_from_u64(rng.gen());""")
rep("""    let mut seqs: Vec<Vec<u64>> = Vec::new();
    let mut fpoly: Vec<u64> = Vec::new();
    for _try in 0..4 {""","""    lmark("nf");
    LPROF.with(|l| l.borrow_mut().2[0] = delta as u64);
    let mut seqs: Vec<Vec<u64>> = Vec::new();
    let mut fpoly: Vec<u64> = Vec::new();
    for _try in 0..4 {""")
rep("""        fpoly = berlekamp_massey(&fp, &seqs[xn], &mut st.bm_muls);
        st.bm_ms""","""        let bmb = lin_ops_snapshot();
        fpoly = berlekamp_massey(&fp, &seqs[xn], &mut st.bm_muls);
        let bmd = lin_ops_snapshot().since(&bmb);
        LPROF.with(|l| { let mut l = l.borrow_mut(); l.1.add_assign(&bmd); l.2[3] += 1; });
        st.bm_ms""")
rep("""    if fpoly.len() != delta + 1 {
        st.gave_up = Some("minimal polynomial short of delta");
        return None;
    }
    let t = Instant::now();
    let roots = roots_in_fp(&fp, &fpoly, &mut lrng, &mut st.roots_muls);""","""    lmark("krylov_bm");
    LPROF.with(|l| l.borrow_mut().2[1] = fpoly.len().saturating_sub(1) as u64);
    if fpoly.len() != delta + 1 {
        st.gave_up = Some("minimal polynomial short of delta");
        return None;
    }
    let t = Instant::now();
    let roots = roots_in_fp(&fp, &fpoly, &mut lrng, &mut st.roots_muls);
    lmark("roots");
    LPROF.with(|l| l.borrow_mut().2[2] = roots.len() as u64);""")
rep("""    st.readout_ms = t.elapsed().as_secs_f64() * 1e3;
    c_word(super::jv_bitops::sort_cost(sols.len()) + sols.len().saturating_sub(1) as u64);""","""    st.readout_ms = t.elapsed().as_secs_f64() * 1e3;
    c_word(super::jv_bitops::sort_cost(sols.len()) + sols.len().saturating_sub(1) as u64);
    lmark("readout");""")
open(fn,"w").write(s); print("ok")
