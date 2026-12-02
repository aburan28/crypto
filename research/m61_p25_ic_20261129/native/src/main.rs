//! p25: m = 4 index-calculus instrument for PROTOCOL.md
//! (research/m61_p25_ic_20261129). No external dependencies.

mod base;
mod curve;
mod field;
mod group;
mod json;
mod linalg;
mod oracle;
mod rng;

use base::{Base, BaseSpec};
use curve::{ga_get, Curve, Point};
use group::{generator, Gen, Group};
use json::{kv, s, u, J};
use oracle::{canonical, Decomp, QStats, Scratch, Table};
use rng::Xs64;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

/// XOR applied to --seed to derive the descent stream in `solve`.
const DESCENT_XOR: u64 = 0xD1B5_4A32_D192_ED03;
/// XOR applied to --seed to derive the --one-per-target pick stream.
const PICK_XOR: u64 = 0x5EED_C0DE_5EED_C0DE;
/// Second modulus for --structural rank checks (2^61 - 1, prime).
const LARGE_PRIME: u64 = (1u64 << 61) - 1;
const HIT_LIST_LIMIT: u64 = 200;

const VALUE_FLAGS: &[&str] = &["k", "base", "n", "b", "seed", "base-seed", "targets", "threads", "out", "count", "extra", "max-seconds", "max-relations"];
const BOOL_FLAGS: &[&str] = &["no-project", "deterministic", "one-per-target", "structural"];

struct Args {
    vals: BTreeMap<String, String>,
    flags: BTreeSet<String>,
}

impl Args {
    fn parse(a: &[String]) -> Result<Args, String> {
        let mut vals = BTreeMap::new();
        let mut flags = BTreeSet::new();
        let mut i = 0;
        while i < a.len() {
            let name = a[i].strip_prefix("--").ok_or_else(|| format!("unexpected argument '{}'", a[i]))?;
            if BOOL_FLAGS.contains(&name) {
                flags.insert(name.to_string());
                i += 1;
            } else if VALUE_FLAGS.contains(&name) {
                let v = a.get(i + 1).ok_or_else(|| format!("--{} needs a value", name))?;
                vals.insert(name.to_string(), v.clone());
                i += 2;
            } else {
                return Err(format!("unknown flag --{}", name));
            }
        }
        Ok(Args { vals, flags })
    }
    fn opt_u64(&self, k: &str) -> Result<Option<u64>, String> {
        match self.vals.get(k) {
            None => Ok(None),
            Some(v) => v.parse::<u64>().map(Some).map_err(|_| format!("--{}: not an unsigned integer: {}", k, v)),
        }
    }
    fn req_u64(&self, k: &str) -> Result<u64, String> {
        self.opt_u64(k)?.ok_or_else(|| format!("--{} is required", k))
    }
    fn opt_f64(&self, k: &str) -> Result<Option<f64>, String> {
        match self.vals.get(k) {
            None => Ok(None),
            Some(v) => v.parse::<f64>().map(Some).map_err(|_| format!("--{}: not a number: {}", k, v)),
        }
    }
    fn flag(&self, k: &str) -> bool {
        self.flags.contains(k)
    }
    fn group(&self) -> Result<Group, String> {
        Group::new(self.req_u64("k")? as u32)
    }
    fn base_spec(&self) -> Result<BaseSpec, String> {
        let kind = self.vals.get("base").map(|s| s.as_str()).unwrap_or("root");
        let bseed = match self.opt_u64("base-seed")? {
            Some(v) => Some(v),
            None => self.opt_u64("seed")?,
        };
        match kind {
            "root" => Ok(BaseSpec::Root { n: self.req_u64("n")? }),
            "random" => Ok(BaseSpec::Random { b: self.req_u64("b")? as usize, seed: bseed.ok_or("--seed or --base-seed required")? }),
            "ap" => Ok(BaseSpec::Ap { b: self.req_u64("b")? as usize, seed: bseed.ok_or("--seed or --base-seed required")? }),
            other => Err(format!("unknown base '{}'", other)),
        }
    }
    fn project(&self, grp: &Group) -> bool {
        grp.h > 1 && !self.flag("no-project")
    }
}

fn emit(args: &Args, j: &J) -> Result<(), String> {
    let text = j.render();
    print!("{}", text);
    if let Some(path) = args.vals.get("out") {
        std::fs::write(path, &text).map_err(|e| format!("write {}: {}", path, e))?;
    }
    Ok(())
}

fn aff(p: Point) -> (u64, u64) {
    match p {
        Point::Aff(x, y) => (x, y),
        Point::Inf => panic!("point at infinity where an affine point was required"),
    }
}

fn decomp_json(d: &Decomp) -> J {
    J::A(d.iter().map(|&(i, s)| J::A(vec![u(i), J::I(s as i128)])).collect())
}

fn verify_decomp(c: &Curve, pts: &[Point], d: &Decomp, r: Point) -> bool {
    let distinct = d[0].0 < d[1].0 && d[1].0 < d[2].0 && d[2].0 < d[3].0;
    let terms: Vec<(Point, i8)> = d.iter().map(|&(i, s)| (pts[i as usize], s)).collect();
    distinct && c.signed_sum(&terms) == r
}

fn common_fields(grp: &Group, gen: &Gen, base: &Base) -> Vec<(String, J)> {
    let mut v = vec![kv("k", u(grp.k)), kv("p", u(grp.f.p))];
    v.extend(base.json_fields());
    v.extend([
        kv("N", u(grp.n)),
        kv("r", u(grp.r)),
        kv("h", u(grp.h)),
        kv("projected", J::B(gen.projected)),
        kv("N_eff", u(gen.n_eff)),
        kv("generator", J::A(vec![u(aff(gen.g).0), u(aff(gen.g).1)])),
        kv("generator_seed", u(group::GEN_SEED)),
        kv("generator_tries", u(gen.tries)),
        kv("generator_has_exact_order_N_or_r", J::B(gen.cyclic_exact_n)),
    ]);
    v
}

fn table_fields(tab: &Table, build_secs: f64, det: bool) -> Vec<(String, J)> {
    let b = tab.b as u64;
    vec![
        kv("table_entries", u(tab.e.len() as u64)),
        kv("table_distinct_x", u(tab.distinct_x as u64)),
        kv("table_pairs_infinity_skipped", u(tab.inf_skipped)),
        kv("table_doubling_cases", u(tab.dbl_cases)),
        kv("table_build_ga", u(b * (b - 1))),
        kv("table_build_seconds", if det { J::Null } else { J::F(build_secs) }),
    ]
}

fn binom(n: u64, k: u64) -> u128 {
    if k > n {
        return 0;
    }
    let mut r: u128 = 1;
    for i in 0..k {
        r = r * (n - i) as u128 / (i + 1) as u128;
    }
    r
}

fn lambda_model(b: u64, n_eff: u64) -> f64 {
    16.0 * binom(b, 4) as f64 / n_eff as f64
}

// ---------------------------------------------------------------- info

fn cmd_info(a: &Args) -> Result<(), String> {
    let grp = a.group()?;
    emit(a, &grp.info_json())
}

// ---------------------------------------------------------------- yield

struct TRes {
    t: usize,
    decomps: Vec<Decomp>,
    count: u64,
    gen_ga: u64,
    verify_ga: u64,
    verify_fail: u64,
    exact: u64,
    exact_ga: u64,
    st: QStats,
}

fn cmd_yield(a: &Args) -> Result<(), String> {
    let grp = a.group()?;
    let project = a.project(&grp);
    let det = a.flag("deterministic");
    let spec = a.base_spec()?;
    let seed = a.req_u64("seed")?;
    let tmax = a.req_u64("targets")? as usize;
    let threads = a.opt_u64("threads")?.unwrap_or(1).max(1) as usize;
    let max_secs = a.opt_f64("max-seconds")?;
    let gen = generator(&grp, project)?;
    let base = Base::build(&grp, &spec, project)?;
    let c = grp.c;
    let f = grp.f;
    let t0 = Instant::now();
    let tab = Table::build(&c, &base.work);
    let build_secs = t0.elapsed().as_secs_f64();
    let b = base.b() as u64;
    eprintln!("[p25 yield] k={} B={} table={} entries built in {:.2}s; targets={} threads={}", grp.k, b, tab.e.len(), build_secs, tmax, threads);

    let mut tr = Xs64::new(seed)?;
    let a_t: Vec<u64> = (0..tmax).map(|_| tr.range1(gen.n_eff)).collect();
    let work_pts: Vec<Point> = base.work.iter().map(|&(x, y)| Point::Aff(x, y)).collect();

    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let hits_so_far = AtomicU64::new(0);
    let last_report = Mutex::new(Instant::now());
    let tq = Instant::now();
    let mut all: Vec<TRes> = Vec::with_capacity(tmax);
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                scope.spawn(|| {
                    let mut sc = Scratch::default();
                    let mut local = Vec::new();
                    loop {
                        if let Some(ms) = max_secs {
                            if tq.elapsed().as_secs_f64() >= ms {
                                break;
                            }
                        }
                        let t = next.fetch_add(1, Ordering::SeqCst);
                        if t >= tmax {
                            break;
                        }
                        let g0 = ga_get();
                        let r = c.mul(gen.g, a_t[t]);
                        let gen_ga = ga_get() - g0;
                        let (rx, ry) = aff(r);
                        let mut out = BTreeSet::new();
                        let st = tab.query(f, rx, ry, &mut sc, &mut out);
                        let g1 = ga_get();
                        let mut verify_fail = 0;
                        for d in &out {
                            if !verify_decomp(&c, &work_pts, d, r) {
                                verify_fail += 1;
                            }
                        }
                        let verify_ga = ga_get() - g1;
                        let g2 = ga_get();
                        let mut exact = 0u64;
                        if !out.is_empty() {
                            if gen.projected {
                                let r0 = c.mul(gen.src, a_t[t]);
                                for d in &out {
                                    if verify_decomp(&c, &base.pts, d, r0) {
                                        exact += 1;
                                    }
                                }
                            } else {
                                exact = out.len() as u64;
                            }
                        }
                        let exact_ga = ga_get() - g2;
                        let count = out.len() as u64;
                        let hs = hits_so_far.fetch_add(count, Ordering::SeqCst) + count;
                        local.push(TRes { t, decomps: out.into_iter().collect(), count, gen_ga, verify_ga, verify_fail, exact, exact_ga, st });
                        let dn = done.fetch_add(1, Ordering::SeqCst) + 1;
                        let mut lr = last_report.lock().unwrap();
                        if dn % 1000 == 0 || lr.elapsed().as_secs_f64() >= 60.0 {
                            *lr = Instant::now();
                            eprintln!("[p25 yield] targets done {} hits so far {} elapsed {:.1}s", dn, hs, tq.elapsed().as_secs_f64());
                        }
                    }
                    local
                })
            })
            .collect();
        for h in handles {
            all.extend(h.join().expect("worker panicked"));
        }
    });
    let query_secs = tq.elapsed().as_secs_f64();
    if let Ok(st) = std::fs::read_to_string("/proc/self/status") {
        if let Some(l) = st.lines().find(|l| l.starts_with("VmHWM")) {
            eprintln!("[p25 yield] peak memory {}", l.trim_start_matches("VmHWM:").trim());
        }
    }
    all.sort_by_key(|r| r.t);
    let tdone = all.len();
    for (i, r) in all.iter().enumerate() {
        assert_eq!(r.t, i, "completed targets are not a prefix");
    }
    let total_hits: u64 = all.iter().map(|r| r.count).sum();
    let mut hist: BTreeMap<u64, u64> = BTreeMap::new();
    let mut st = QStats::default();
    let (mut gen_ga, mut verify_ga, mut verify_fail, mut exact, mut exact_ga) = (0u64, 0u64, 0u64, 0u64, 0u64);
    for r in &all {
        *hist.entry(r.count).or_default() += 1;
        st += r.st;
        gen_ga += r.gen_ga;
        verify_ga += r.verify_ga;
        verify_fail += r.verify_fail;
        exact += r.exact;
        exact_ga += r.exact_ga;
    }
    let tf = tdone as f64;
    let mean = if tdone > 0 { total_hits as f64 / tf } else { 0.0 };
    let var = if tdone > 1 { all.iter().map(|r| (r.count as f64 - mean).powi(2)).sum::<f64>() / (tf - 1.0) } else { 0.0 };
    let lam = lambda_model(b, gen.n_eff);
    let per_target = tab.per_target_ga();
    let mut v = common_fields(&grp, &gen, &base);
    v.push(kv("seed", u(seed)));
    v.push(kv("T_requested", u(tmax as u64)));
    v.push(kv("T", u(tdone as u64)));
    v.extend(table_fields(&tab, build_secs, det));
    v.extend([
        kv("per_target_ga", u(per_target)),
        kv("total_ga", u(b * (b - 1) + per_target * tdone as u64)),
        kv("total_ga_definition", s("table_build_ga + T * per_target_ga (target generation, verification and exact-check GA reported separately)")),
        kv("target_generation_ga", u(gen_ga)),
        kv("verify_ga", u(verify_ga)),
        kv("verify_failures", u(verify_fail)),
        kv("exact_check_ga", u(exact_ga)),
        kv("total_probes", u(st.probes)),
        kv("skipped_R_eq_pm_A", u(st.skips)),
        kv("table_matches", u(st.matches)),
        kv("overlap_rejected", u(st.overlap_rejected)),
        kv("hits", u(total_hits)),
        kv("targets_with_hits", u(all.iter().filter(|r| r.count > 0).count() as u64)),
        kv("exact_full_group_hits", u(exact)),
        kv("histogram", J::A(hist.iter().map(|(&k, &n)| J::A(vec![u(k), u(n)])).collect())),
        kv("histogram_format", s("[count, number_of_targets]")),
        kv("lambda_model", J::F(lam)),
        kv("lambda_model_definition", s("16*C(B,4)/N_eff")),
        kv("lambda_full_group", J::F(16.0 * binom(b, 4) as f64 / grp.n as f64)),
        kv("mean", J::F(mean)),
        kv("variance", J::F(var)),
        kv("variance_definition", s("sample variance, denominator T-1")),
        kv("wall_seconds", if det { J::Null } else { J::F(query_secs) }),
        kv("seconds_per_target_per_thread", if det || tdone == 0 { J::Null } else { J::F(query_secs * threads as f64 / tf) }),
        kv("threads", u(threads as u64)),
        kv("max_seconds", match max_secs { Some(m) => J::F(m), None => J::Null }),
    ]);
    if total_hits <= HIT_LIST_LIMIT {
        let mut hl = Vec::new();
        for r in &all {
            for d in &r.decomps {
                let ex = if gen.projected {
                    let r0 = c.mul(gen.src, a_t[r.t]);
                    verify_decomp(&c, &base.pts, d, r0)
                } else {
                    true
                };
                hl.push(J::O(vec![kv("t", u(r.t as u64)), kv("a_t", u(a_t[r.t])), kv("terms", decomp_json(d)), kv("exact_full_group", J::B(ex))]));
            }
        }
        v.push(kv("hit_list", J::A(hl)));
    }
    emit(a, &J::O(v))
}

// ---------------------------------------------------------------- planted

fn cmd_planted(a: &Args) -> Result<(), String> {
    let grp = a.group()?;
    let project = a.project(&grp);
    let det = a.flag("deterministic");
    let spec = a.base_spec()?;
    let seed = a.req_u64("seed")?;
    let count = a.req_u64("count")? as usize;
    let gen = generator(&grp, project)?;
    let base = Base::build(&grp, &spec, project)?;
    let c = grp.c;
    let t0 = Instant::now();
    let tab = Table::build(&c, &base.work);
    let build_secs = t0.elapsed().as_secs_f64();
    let pts: Vec<Point> = base.work.iter().map(|&(x, y)| Point::Aff(x, y)).collect();
    let b = pts.len() as u64;
    let mut rng = Xs64::new(seed)?;
    let mut sc = Scratch::default();
    let mut list = Vec::new();
    let (mut found, mut with_any, mut vfail, mut redraws) = (0u64, 0u64, 0u64, 0u64);
    let mut st = QStats::default();
    while list.len() < count {
        let mut idx = BTreeSet::new();
        while idx.len() < 4 {
            idx.insert(rng.below(b) as u32);
        }
        let terms: Vec<(u32, i8)> = idx.iter().map(|&i| (i, if rng.next() >> 63 == 1 { -1 } else { 1 })).collect();
        let d: Decomp = canonical([terms[0], terms[1], terms[2], terms[3]]);
        let r = c.signed_sum(&d.iter().map(|&(i, s)| (pts[i as usize], s)).collect::<Vec<_>>());
        let Point::Aff(rx, ry) = r else {
            redraws += 1;
            continue;
        };
        let mut out = BTreeSet::new();
        st += tab.query(grp.f, rx, ry, &mut sc, &mut out);
        for o in &out {
            if !verify_decomp(&c, &pts, o, r) {
                vfail += 1;
            }
        }
        let ok = out.contains(&d);
        found += ok as u64;
        with_any += (!out.is_empty()) as u64;
        list.push(J::O(vec![kv("planted", decomp_json(&d)), kv("found", J::B(ok)), kv("decompositions", u(out.len() as u64))]));
    }
    let mut v = common_fields(&grp, &gen, &base);
    v.push(kv("seed", u(seed)));
    v.push(kv("count", u(count as u64)));
    v.extend(table_fields(&tab, build_secs, det));
    v.extend([
        kv("per_target_ga", u(tab.per_target_ga())),
        kv("total_probes", u(st.probes)),
        kv("redraws_sum_was_infinity", u(redraws)),
        kv("planted_found", u(found)),
        kv("targets_with_any_decomposition", u(with_any)),
        kv("verify_failures", u(vfail)),
        kv("all_found", J::B(found == count as u64)),
        kv("targets", J::A(list)),
    ]);
    emit(a, &J::O(v))
}

// ---------------------------------------------------------------- solve

fn cmd_solve(a: &Args) -> Result<(), String> {
    let grp = a.group()?;
    let project = a.project(&grp);
    let det = a.flag("deterministic");
    let spec = a.base_spec()?;
    let seed = a.req_u64("seed")?;
    let extra = a.opt_u64("extra")?.unwrap_or(16) as usize;
    let gen = generator(&grp, project)?;
    let base = Base::build(&grp, &spec, project)?;
    let c = grp.c;
    let r = grp.r;
    // verification multiplier: logs are known mod r; with an unprojected
    // group of composite order N_eff = h r, compare [hv * log]G with [hv]P.
    let hv = gen.n_eff / r;
    let t0 = Instant::now();
    let tab = Table::build(&c, &base.work);
    let build_secs = t0.elapsed().as_secs_f64();
    let pts: Vec<Point> = base.work.iter().map(|&(x, y)| Point::Aff(x, y)).collect();
    let b = pts.len();
    let need = b + extra;
    let mut tr = Xs64::new(seed)?;
    let mut sc = Scratch::default();
    let mut rows: Vec<(Vec<(usize, i8)>, u64)> = Vec::new();
    let (mut targets, mut targets_first, mut collected, mut gen_ga, mut verify_ga, mut vfail) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    let mut st = QStats::default();
    let tq = Instant::now();
    let explicit_cap = a.opt_u64("max-relations")?.map(|x| x as usize);
    let max_rows = explicit_cap.unwrap_or(8 * b + extra);
    // Per-target cap on decompositions taken in the default mode: applied only when
    // --max-relations is given explicitly, so default outputs stay unchanged.
    let per_target_cap = explicit_cap.unwrap_or(usize::MAX);
    let mut truncated = 0u64;
    let one_per_target = a.flag("one-per-target");
    let per_target = tab.per_target_ga();
    let (mut v, el) = if one_per_target {
        // One uniformly chosen decomposition per target with at least one.
        let pseed = seed ^ PICK_XOR;
        let mut pick = Xs64::new(pseed)?;
        let mut ech = linalg::Echelon::new(b, r);
        let mut seen = vec![false; b];
        let mut nrows = 0usize;
        let mut no_dec = 0u64;
        let mut first: Option<(usize, u64, usize, u64)> = None;
        let mut until_full: Option<(usize, u64)> = None;
        let structural = a.flag("structural");
        // nonzero pattern of each relation (the 4 distinct indices), kept only with --structural
        let mut patterns: Vec<Vec<usize>> = Vec::new();
        let mut signed_rows: Vec<Vec<(usize, i8)>> = Vec::new();
        loop {
            if nrows >= need && (ech.rank() == b || nrows >= max_rows) {
                break;
            }
            let at = tr.range1(gen.n_eff);
            let g0 = ga_get();
            let rp = c.mul(gen.g, at);
            gen_ga += ga_get() - g0;
            let (rx, ry) = aff(rp);
            let mut out = BTreeSet::new();
            st += tab.query(grp.f, rx, ry, &mut sc, &mut out);
            targets += 1;
            if targets > 10_000_000 {
                return Err("relation collection did not finish".into());
            }
            collected += out.len() as u64;
            if out.is_empty() {
                no_dec += 1;
                continue;
            }
            let idx = pick.below(out.len() as u64) as usize;
            let d = *out.iter().nth(idx).unwrap();
            let g1 = ga_get();
            let ok = verify_decomp(&c, &pts, &d, rp);
            verify_ga += ga_get() - g1;
            if !ok {
                vfail += 1;
                continue;
            }
            let terms: Vec<(usize, i8)> = d.iter().map(|&(i, s)| (i as usize, s)).collect();
            for &(i, _) in &terms {
                seen[i] = true;
            }
            ech.push(&terms, at % r);
            if structural {
                patterns.push(terms.iter().map(|e| e.0).collect());
                signed_rows.push(terms.clone());
            }
            nrows += 1;
            if nrows == need {
                let empty = seen.iter().filter(|&&x| !x).count() as u64;
                first = Some((ech.rank(), empty, ech.inconsistent, targets));
            }
            if ech.rank() == b && until_full.is_none() {
                until_full = Some((nrows, targets));
            }
        }
        let la_secs = tq.elapsed().as_secs_f64();
        let (rank_first, empty_first, inc_first, targets_first) = first.expect("need relations collected");
        let el = ech.result();
        let empty_all = seen.iter().filter(|&&x| !x).count() as u64;
        let mut v = common_fields(&grp, &gen, &base);
        v.push(kv("seed", u(seed)));
        v.push(kv("extra", u(extra as u64)));
        v.extend(table_fields(&tab, build_secs, det));
        v.extend([
            kv("per_target_ga", u(per_target)),
            kv("lambda_model", J::F(lambda_model(b as u64, gen.n_eff))),
            kv("mode", s("one_per_target")),
            kv("pick_seed", u(pseed)),
            kv("relations_needed", u(need as u64)),
            kv("targets_for_first_B_plus_extra", u(targets_first)),
            kv("rank_first_B_plus_extra", u(rank_first as u64)),
            kv("empty_columns_first_B_plus_extra", u(empty_first)),
            kv("dependencies_first_B_plus_extra", J::I((b as i128 - empty_first as i128) - rank_first as i128)),
            kv("inconsistent_rows_first_B_plus_extra", u(inc_first as u64)),
            kv("full_rank_first_B_plus_extra", J::B(rank_first == b)),
            kv("relations_until_full_rank", until_full.map(|x| u(x.0 as u64)).unwrap_or(J::Null)),
            kv("targets_until_full_rank", until_full.map(|x| u(x.1)).unwrap_or(J::Null)),
        ]);
        if structural {
            // rank over F_q for q = 2^61 - 1 (rows are +-1 integer vectors)
            let rank_q = |rs: &[Vec<(usize, i8)>]| -> usize {
                let mut e = linalg::Echelon::new(b, LARGE_PRIME);
                for row in rs {
                    e.push(row, 0);
                }
                e.rank()
            };
            v.push(kv("large_prime", u(LARGE_PRIME)));
            v.push(kv("rank_mod_large_prime_first_B_plus_extra", u(rank_q(&signed_rows[..need]) as u64)));
            v.push(kv("rank_mod_large_prime_at_full_rank", until_full.map(|(nr, _)| u(rank_q(&signed_rows[..nr]) as u64)).unwrap_or(J::Null)));
            let sr_first = linalg::structural_rank(&patterns[..need], b);
            v.push(kv("structural_rank_first_B_plus_extra", u(sr_first as u64)));
            v.push(kv("structural_deficit_first_B_plus_extra", J::I((b as i128 - empty_first as i128) - sr_first as i128)));
            match until_full {
                Some((nr, _)) => {
                    let pats = &patterns[..nr];
                    let mut seen_f = vec![false; b];
                    for pt in pats {
                        for &i in pt {
                            seen_f[i] = true;
                        }
                    }
                    let empty_f = seen_f.iter().filter(|&&x| !x).count() as i128;
                    let sr = linalg::structural_rank(pats, b);
                    v.push(kv("structural_rank_at_full_rank", u(sr as u64)));
                    v.push(kv("structural_deficit_at_full_rank", J::I((b as i128 - empty_f) - sr as i128)));
                }
                None => {
                    v.push(kv("structural_rank_at_full_rank", J::Null));
                    v.push(kv("structural_deficit_at_full_rank", J::Null));
                }
            }
        }
        v.extend([
            kv("relation_targets_used", u(targets)),
            kv("targets_without_decomposition", u(no_dec)),
            kv("relations_used_for_solve", u(nrows as u64)),
            kv("max_relations", u(max_rows as u64)),
            kv("decompositions_collected", u(collected)),
            kv("relation_oracle_ga", u(per_target * targets)),
            kv("relation_target_generation_ga", u(gen_ga)),
            kv("relation_verify_ga", u(verify_ga)),
            kv("relation_verify_failures", u(vfail)),
            kv("relation_probes", u(st.probes)),
            kv("rank_mod_r", u(el.rank as u64)),
            kv("empty_columns", u(empty_all)),
            kv("inconsistent_rows", u(el.inconsistent as u64)),
            kv("full_rank", J::B(el.rank == b)),
            kv("collect_and_la_seconds", if det { J::Null } else { J::F(la_secs) }),
        ]);
        if a.flag("no-project") {
            // Unprojected K = 19 / 31 groups are not cyclic: rank measurements only.
            for name in [
                "logs_verified",
                "log_verify_ga",
                "log_verify_multiplier",
                "descent_seed",
                "k_planted",
                "descent_trials",
                "descent_oracle_ga",
                "descent_scalar_and_check_ga",
                "descent_probes",
                "descent_decomposition",
                "k_prime",
                "k_prime_times_G_equals_Q",
                "descent_check_multiplier",
                "success",
            ] {
                v.push(kv(name, J::Null));
            }
            v.push(kv("solve_skipped", s("--no-project with --one-per-target: rank measurements only")));
            return emit(a, &J::O(v));
        }
        (v, el)
    } else {
        // Collect whole targets: every verified decomposition of a used target is kept.
        let mut collect = |goal: usize, rows: &mut Vec<(Vec<(usize, i8)>, u64)>| -> Result<(), String> {
            while rows.len() < goal {
                let at = tr.range1(gen.n_eff);
                let g0 = ga_get();
                let rp = c.mul(gen.g, at);
                gen_ga += ga_get() - g0;
                let (rx, ry) = aff(rp);
                let mut out = BTreeSet::new();
                st += tab.query(grp.f, rx, ry, &mut sc, &mut out);
                targets += 1;
                if rows.len() < need {
                    targets_first += 1;
                }
                collected += out.len() as u64;
                let g1 = ga_get();
                for (taken, d) in out.iter().enumerate() {
                    if taken >= per_target_cap {
                        truncated += (out.len() - taken) as u64;
                        break;
                    }
                    if !verify_decomp(&c, &pts, d, rp) {
                        vfail += 1;
                        continue;
                    }
                    rows.push((d.iter().map(|&(i, s)| (i as usize, s)).collect(), at % r));
                }
                verify_ga += ga_get() - g1;
                if targets > 10_000_000 {
                    return Err("relation collection did not finish".into());
                }
            }
            Ok(())
        };
        collect(need, &mut rows)?;
        let empty_cols = |rs: &[(Vec<(usize, i8)>, u64)]| -> u64 {
            let mut seen = vec![false; b];
            for (terms, _) in rs {
                for &(i, _) in terms {
                    seen[i] = true;
                }
            }
            seen.iter().filter(|&&x| !x).count() as u64
        };
        // P2 as written: the first B + extra relations (target order, canonical order within a target).
        let el_first = linalg::solve_mod(&rows[..need], b, r);
        let empty_first = empty_cols(&rows[..need]);
        // Completion: all relations of the targets used; if rank < B, keep collecting
        // (goal x 5/4 each step) up to max_rows relations.
        let mut el = linalg::solve_mod(&rows, b, r);
        let rank_all_initial = el.rank;
        let rows_initial = rows.len();
        while el.rank < b && rows.len() < max_rows {
            let goal = (rows.len() * 5 / 4).max(rows.len() + 1).min(max_rows);
            collect(goal, &mut rows)?;
            el = linalg::solve_mod(&rows, b, r);
        }
        let la_secs = tq.elapsed().as_secs_f64();
        let mut v = common_fields(&grp, &gen, &base);
        v.push(kv("seed", u(seed)));
        v.push(kv("extra", u(extra as u64)));
        v.extend(table_fields(&tab, build_secs, det));
        v.extend([
            kv("per_target_ga", u(per_target)),
            kv("lambda_model", J::F(lambda_model(b as u64, gen.n_eff))),
            kv("relations_needed", u(need as u64)),
            kv("targets_for_first_B_plus_extra", u(targets_first)),
            kv("rank_first_B_plus_extra", u(el_first.rank as u64)),
            kv("empty_columns_first_B_plus_extra", u(empty_first)),
            kv("inconsistent_rows_first_B_plus_extra", u(el_first.inconsistent as u64)),
            kv("full_rank_first_B_plus_extra", J::B(el_first.rank == b)),
            kv("relations_of_targets_for_first_B_plus_extra", u(rows_initial as u64)),
            kv("rank_all_relations_of_those_targets", u(rank_all_initial as u64)),
            kv("relation_targets_used", u(targets)),
            kv("relations_used_for_solve", u(rows.len() as u64)),
            kv("max_relations", u(max_rows as u64)),
            kv("decompositions_collected", u(collected)),
            kv("relation_oracle_ga", u(per_target * targets)),
            kv("relation_target_generation_ga", u(gen_ga)),
            kv("relation_verify_ga", u(verify_ga)),
            kv("relation_verify_failures", u(vfail)),
            kv("relation_probes", u(st.probes)),
            kv("rank_mod_r", u(el.rank as u64)),
            kv("empty_columns", u(empty_cols(&rows))),
            kv("inconsistent_rows", u(el.inconsistent as u64)),
            kv("full_rank", J::B(el.rank == b)),
            kv("collect_and_la_seconds", if det { J::Null } else { J::F(la_secs) }),
        ]);
        if explicit_cap.is_some() {
            v.push(kv("truncated_decompositions", u(truncated)));
        }
        (v, el)
    };
    let Some(logs) = el.sol else {
        v.push(kv("success", J::B(false)));
        v.push(kv("failure", s("rank < B after max_relations")));
        return emit(a, &J::O(v));
    };
    let g0 = ga_get();
    let gv = c.mul(gen.g, hv);
    let mut logs_ok = 0u64;
    for (i, &l) in logs.iter().enumerate() {
        if c.mul(gv, l) == c.mul(pts[i], hv) {
            logs_ok += 1;
        }
    }
    let log_ga = ga_get() - g0;
    v.push(kv("logs_verified", u(logs_ok)));
    v.push(kv("log_verify_ga", u(log_ga)));
    v.push(kv("log_verify_multiplier", u(hv)));
    // descent
    let dseed = seed ^ DESCENT_XOR;
    let mut dr = Xs64::new(dseed)?;
    let k = dr.range1(r);
    let g1 = ga_get();
    let q = c.mul(gen.g, k);
    let qv = c.mul(q, hv);
    let mut trials = 0u64;
    let mut kp = None;
    let mut used_decomp = None;
    let mut dst = QStats::default();
    while trials < 1_000_000 {
        trials += 1;
        let cc = dr.range1(r);
        let dd = dr.range1(r);
        // R = [c]Q + [d]G = [c k + d]G in the working group
        let rp = c.add(c.mul(q, cc), c.mul(gen.g, dd));
        let Point::Aff(rx, ry) = rp else { continue };
        let mut out = BTreeSet::new();
        dst += tab.query(grp.f, rx, ry, &mut sc, &mut out);
        if let Some(d) = out.iter().next() {
            let mut acc: u64 = 0;
            for &(i, sg) in d.iter() {
                let l = logs[i as usize];
                acc = if sg > 0 { (acc + l) % r } else { (acc + r - l) % r };
            }
            let num = (acc + r - dd % r) % r;
            let ci = group::powmod(cc % r, r - 2, r);
            kp = Some(group::mulmod(num, ci, r));
            used_decomp = Some(*d);
            break;
        }
    }
    let descent_ga = ga_get() - g1;
    let kprime = kp.unwrap_or(0);
    let q_ok = kp.is_some() && c.mul(gv, kprime) == qv;
    let success = kp == Some(k) && q_ok && logs_ok == b as u64;
    v.extend([
        kv("descent_seed", u(dseed)),
        // "k" is also the curve parameter K; --one-per-target uses a distinct key
        kv(if one_per_target { "k_planted" } else { "k" }, u(k)),
        kv("descent_trials", u(trials)),
        kv("descent_oracle_ga", u(per_target * trials)),
        kv("descent_scalar_and_check_ga", u(descent_ga)),
        kv("descent_probes", u(dst.probes)),
        kv("descent_decomposition", used_decomp.map(|d| decomp_json(&d)).unwrap_or(J::Null)),
        kv("k_prime", if kp.is_some() { u(kprime) } else { J::Null }),
        kv("k_prime_times_G_equals_Q", J::B(q_ok)),
        kv("descent_check_multiplier", u(hv)),
        kv("success", J::B(success)),
    ]);
    emit(a, &J::O(v))
}

// ---------------------------------------------------------------- gate

fn gate_row(b: f64, bi: Option<u64>, r: f64, rho: f64) -> J {
    let c4 = match bi {
        Some(x) => binom(x, 4) as f64,
        None => b * (b - 1.0) * (b - 2.0) * (b - 3.0) / 24.0,
    };
    let c3 = match bi {
        Some(x) => binom(x, 3) as f64,
        None => b * (b - 1.0) * (b - 2.0) / 6.0,
    };
    let lam = 16.0 * c4 / r;
    let trials = b / lam;
    let ga22 = 2.0 * b * (b - 1.0);
    let t13 = 8.0 * c3;
    let p13 = 2.0 * b;
    let la = b * b;
    let budget = (rho - la) / trials;
    let mut v = vec![kv("B", J::F(b))];
    if let Some(x) = bi {
        v[0] = kv("B", u(x));
        v.push(kv("C_B_4_exact", J::U(binom(x, 4))));
        v.push(kv("C_B_3_exact", J::U(binom(x, 3))));
    }
    v.extend([
        kv("C_B_4", J::F(c4)),
        kv("lambda", J::F(lam)),
        kv("trials_for_B_relations", J::F(trials)),
        kv("ga_2plus2_per_trial", J::F(ga22)),
        kv("table_2plus2_ga", J::F(b * (b - 1.0))),
        kv("table_1plus3_entries", J::F(t13)),
        kv("probes_1plus3_per_trial", J::F(p13)),
        kv("la_estimate_ga", J::F(la)),
        kv("la_exceeds_rho", J::B(budget <= 0.0)),
        kv("budget_per_trial", if budget > 0.0 { J::F(budget) } else { J::Null }),
        kv("ratio_2plus2_over_budget", if budget > 0.0 { J::F(ga22 / budget) } else { J::Null }),
        kv("ratio_1plus3_probes_over_budget", if budget > 0.0 { J::F(p13 / budget) } else { J::Null }),
        kv("total_2plus2_over_rho", J::F((b * (b - 1.0) + trials * ga22 + la) / rho)),
        kv("total_1plus3_over_rho", J::F((t13 + trials * p13 + la) / rho)),
    ]);
    J::O(v)
}

fn cmd_gate(a: &Args) -> Result<(), String> {
    let r = group::R61 as f64;
    let rho = (std::f64::consts::PI * r / 4.0).sqrt();
    let bs = [2447u64, 2925, 3843, 5000, 6405, 7000, 8000, 10000, 12000, 15000, 20000];
    let rows: Vec<J> = bs.iter().map(|&b| gate_row(b as f64, Some(b), r, rho)).collect();
    let p = ((1u64 << 61) - 1) as f64;
    let asym: Vec<J> = [0.2f64, 0.225, 0.25, 0.3]
        .iter()
        .map(|&e| {
            let b = p.powf(e);
            match gate_row(b, None, r, rho) {
                J::O(mut v) => {
                    v.insert(0, kv("a", J::F(e)));
                    J::O(v)
                }
                o => o,
            }
        })
        .collect();
    let v = vec![
        kv("curve", s("E40: y^2 = x^3 - 3x + 40 over p = 2^61 - 1")),
        kv("N", u(group::N61)),
        kv("r", u(group::R61)),
        kv("h", u(7u64)),
        kv("rho", J::F(rho)),
        kv("rho_definition", s("sqrt(pi*r/4): matched negation-map Pollard rho expected GA in the order-r subgroup")),
        kv("lambda_definition", s("16*C(B,4)/r")),
        kv("trials_definition", s("B/lambda targets to collect B relations")),
        kv("ga_2plus2_definition", s("2B(B-1) counted subtractions per trial (generic 2+2 oracle)")),
        kv("one_plus_three_definition", s("table of all signed triples, 8*C(B,3) entries (one-time GA), then 2B subtractions and probes per trial")),
        kv("la_assumption", s("sparse linear algebra charged B^2 GA (assumption: B^2 group-addition equivalents, weight-4 rows, Wiedemann/Lanczos-class)")),
        kv("budget_definition", s("(rho - B^2)/trials: GA per trial left by the rho reference after linear algebra")),
        kv("rows", J::A(rows)),
        kv("asymptotic_B_equals_p_to_a", J::A(asym)),
    ];
    emit(a, &J::O(v))
}

fn usage() -> &'static str {
    "usage:\n  p25 info --k K\n  p25 yield --k K --base root --n N | --base random|ap --b B  --targets T --seed S [--base-seed S2] [--no-project] [--threads TH] [--max-seconds SEC] [--deterministic] [--out FILE]\n  p25 planted --k K --base ... --count C --seed S [--no-project] [--out FILE]\n  p25 solve --k K --base root --n N --seed S [--extra 16] [--max-relations M] [--one-per-target [--structural]] [--no-project] [--out FILE]\n  p25 gate [--out FILE]\n"
}

fn main() {
    let argv: Vec<String> = std::env::args().collect();
    if argv.len() < 2 {
        eprint!("{}", usage());
        std::process::exit(2);
    }
    let res = Args::parse(&argv[2..]).and_then(|a| match argv[1].as_str() {
        "info" => cmd_info(&a),
        "yield" => cmd_yield(&a),
        "planted" => cmd_planted(&a),
        "solve" => cmd_solve(&a),
        "gate" => cmd_gate(&a),
        _ => Err(format!("unknown command '{}'\n{}", argv[1], usage())),
    });
    if let Err(e) = res {
        eprintln!("p25: error: {}", e);
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Relations from the oracle verify by direct summation, have full rank once
    /// enough are collected, and the solved logs satisfy [log_i]G = P_i.
    #[test]
    fn k17_relations_rank_and_logs() {
        let grp = Group::new(17).unwrap();
        let gen = generator(&grp, true).unwrap();
        let base = Base::build(&grp, &BaseSpec::Root { n: 102 }, true).unwrap();
        let c = grp.c;
        let tab = Table::build(&c, &base.work);
        let pts: Vec<Point> = base.work.iter().map(|&(x, y)| Point::Aff(x, y)).collect();
        let mut tr = Xs64::new(9).unwrap();
        let mut sc = Scratch::default();
        let mut rows = Vec::new();
        while rows.len() < 3 * pts.len() {
            let at = tr.range1(gen.n_eff);
            let rp = c.mul(gen.g, at);
            let (rx, ry) = aff(rp);
            let mut out = BTreeSet::new();
            tab.query(grp.f, rx, ry, &mut sc, &mut out);
            for d in out.iter().take(40) {
                assert!(verify_decomp(&c, &pts, d, rp));
                rows.push((d.iter().map(|&(i, s)| (i as usize, s)).collect::<Vec<_>>(), at));
            }
        }
        let el = linalg::solve_mod(&rows, pts.len(), grp.r);
        assert_eq!(el.rank, pts.len());
        assert_eq!(el.inconsistent, 0);
        for (i, &l) in el.sol.unwrap().iter().enumerate() {
            assert_eq!(c.mul(gen.g, l), pts[i]);
        }
    }

    #[test]
    fn gate_lambda_matches_protocol() {
        let lam = 16.0 * binom(2447, 4) as f64 / group::R61 as f64;
        assert!((lam - 7.24e-5).abs() < 0.01e-5);
        assert_eq!(2447u64 * 2446, 5_985_362);
    }
}
