# dev profiling patch for l1c1_cost.rs (per-residual JSONL when NAGAO_PROF is set; no charged work)
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a,s.count(a)); s=s.replace(a,b)
rep("""fn certified(r: &F4Report) -> bool {""","""thread_local! {
    /// dev profiling: (replay tally, finish tally, status, fallback f4 tally)
    static SPROF: RefCell<(Option<work::JvTally>, Option<work::JvTally>, &'static str, Option<work::JvTally>)> = const { RefCell::new((None, None, "", None)) };
}
fn certified(r: &F4Report) -> bool {""")
rep("""    if r.timed_out {
        st.timed_out = true;
        return (Vec::new(), st);
    }
    if r.inconsistent {
        st.inconsistent = true;
        return (Vec::new(), st);
    }
    if r.pairs_above_bound > 0 {
        st.incomplete = true;
        return (Vec::new(), st);
    }
    let sols = cover::linear_stage_from_basis(&r.basis, input, VARS, p, rng, LinMode::Fast, &mut st, t_lin);
    (sols, st)""","""    if r.timed_out {
        st.timed_out = true;
        SPROF.with(|s| s.borrow_mut().2 = "timed_out");
        return (Vec::new(), st);
    }
    if r.inconsistent {
        st.inconsistent = true;
        SPROF.with(|s| s.borrow_mut().2 = "inconsistent");
        return (Vec::new(), st);
    }
    if r.pairs_above_bound > 0 {
        st.incomplete = true;
        SPROF.with(|s| s.borrow_mut().2 = "incomplete");
        return (Vec::new(), st);
    }
    let lb = work::snapshot();
    let sols = cover::linear_stage_from_basis(&r.basis, input, VARS, p, rng, LinMode::Fast, &mut st, t_lin);
    SPROF.with(|s| { let mut s = s.borrow_mut(); s.1 = Some(work::snapshot().since(&lb)); s.2 = if st.lin_fallback > 0 { "lin_fallback" } else { "linear" }; });
    (sols, st)""")
rep("""        Some(trace) => {
            let r = f4_fp::f4_replay(input, VARS, p, opts, &trace);""","""        Some(trace) => {
            SPROF.with(|s| *s.borrow_mut() = (None, None, "", None));
            let rb = work::snapshot();
            let r = f4_fp::f4_replay(input, VARS, p, opts, &trace);
            SPROF.with(|s| s.borrow_mut().0 = Some(work::snapshot().since(&rb)));""")
rep("""                let rejected = r.field_ops;
                let full = f4_fp::f4(input, VARS, p, opts);""","""                let rejected = r.field_ops;
                let fb = work::snapshot();
                let full = f4_fp::f4(input, VARS, p, opts);
                SPROF.with(|s| s.borrow_mut().3 = Some(work::snapshot().since(&fb)));""")
# arm loop
rep("""        let (decs, _cost) = comp.run("nagao", || cover::nagao_decompose_using(&su.ctx, &su.base, &su.by_x, &residual, &opts, &mut rng, Some(solver)))?;""",
"""        let nb0 = work::snapshot();
        let (decs, _cost) = comp.run("nagao", || cover::nagao_decompose_using(&su.ctx, &su.base, &su.by_x, &residual, &opts, &mut rng, Some(solver)))?;
        if let Some(path) = std::env::var_os("NAGAO_PROF") {
            let pr = |t: &work::JvTally| -> String { price_all(t, &widths).map(|x| x.to_string()).unwrap_or_default() };
            let ntot = work::snapshot().since(&nb0);
            let (pre, post, tags) = cover::NPROF.with(|n| n.borrow().clone());
            let (rep_t, fin_t, status, fb_t) = SPROF.with(|s| s.borrow().clone());
            let (marks, bm, info) = crypto_lib::cryptanalysis::zero_dim_la::LPROF.with(|l| l.borrow().clone());
            let price_lin = |d: &crypto_lib::cryptanalysis::zero_dim_la::LinOps| -> String {
                let mut t = crypto_lib::prime_hyperelliptic::ops::OpTally::default();
                t.counts[crypto_lib::prime_hyperelliptic::ops::Kind::FieldMul as usize] = d.field_mul();
                t.counts[crypto_lib::prime_hyperelliptic::ops::Kind::FieldAdd as usize] = d.field_add();
                t.counts[crypto_lib::prime_hyperelliptic::ops::Kind::WordOp as usize] = d.word_op();
                t.counts[crypto_lib::prime_hyperelliptic::ops::Kind::HashProbe as usize] = d.probe;
                t.bitops(&widths).map(|x| x.to_string()).unwrap_or_default()
            };
            let mut stages = serde_json::Map::new();
            for k in 1..marks.len() {
                stages.insert(marks[k].0.to_string(), Value::String(price_lin(&marks[k].1.since(&marks[k - 1].1))));
            }
            stages.insert("bm_only".into(), Value::String(price_lin(&bm)));
            let sols_now = LAST_SOLS.with(|s| s.borrow().len());
            let rec = json!({"i": i, "nagao": pr(&ntot), "pre": pre.as_ref().map(|t| pr(t)), "replay": rep_t.as_ref().map(|t| pr(t)),
                "fallback_f4": fb_t.as_ref().map(|t| pr(t)), "lin": fin_t.as_ref().map(|t| pr(t)), "post": post.as_ref().map(|t| pr(t)),
                "status": status, "lin_stages": stages, "delta": info[0], "fpoly_deg": info[1], "minpoly_roots": info[2], "bm_tries": info[3],
                "sols": sols_now, "decs": decs.len(), "tags": tags});
            let mut fh = OpenOptions::new().create(true).append(true).open(path).map_err(|e| e.to_string())?;
            writeln!(fh, "{}", rec).map_err(|e| e.to_string())?;
            // stale-mark guard: clear the linear-stage marks so a residual without a linear stage reports none
            crypto_lib::cryptanalysis::zero_dim_la::LPROF.with(|l| { let mut l = l.borrow_mut(); l.0.clear(); l.2 = [0; 4]; });
            cover::NPROF.with(|n| *n.borrow_mut() = (None, None, Vec::new()));
        }""")
open(fn,"w").write(s); print("ok")
