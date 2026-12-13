// Owner review 2026-12-12T09:19:45Z (PR #7923) — acceptance fixes:
//   * per-arm success masks + strict witness checks (arity, base membership,
//     rule chain, exact sum) on ALL FOUR arms, including the split arm whose
//     witness was previously never verified;
//   * explicit planned-cell identities in the falsification checks (the three
//     multiplier-4 rungs and the one DP cell), no d>0.9 filter, no vacuous
//     `.all()` on an empty DP-cell list;
//   * skipped DP comparisons recorded as unknown (null), never below_dp=true;
//   * right-lazy is no longer counted as a "no construction" arm (its
//     left_constr is charged);
//   * per-arm complete accounting: group_law_calls + point_comparisons (see
//     lib.rs), per-target cost vectors, per-target input/witness hashes;
//   * independent replicate panel (seed 0x20261213) and an A/A control
//     (deterministic-field byte comparison); hash randomization frozen by
//     using only deterministic containers (BTreeSet/BTreeMap/Vec) on the
//     measured path;
//   * allocations/peak memory via a counting global allocator, snapshotted
//     per phase;
//   * the original receipt runs/raw-result.json is preserved untouched; this
//     program writes runs/raw-result-rev1.json.
//
// T-611 Item A (2026-12-12): lazy_both_query's r_seen linear scan replaced
// by a BTreeMap lookup (same first-inserted-witness semantics; probes
// charged as table_lookups). This program writes runs/raw-result-rev2.json;
// rev1 and v1 receipts are preserved untouched.
use prime_pdp_cold_scaling_bigger::*;
use std::alloc::{GlobalAlloc, Layout, System};
use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::sync::atomic::{AtomicIsize, Ordering};
use std::time::Instant;

// ---------------- counting allocator ----------------
struct CountingAlloc;
static CUR_BYTES: AtomicIsize = AtomicIsize::new(0);
static PEAK_BYTES: AtomicIsize = AtomicIsize::new(0);

unsafe impl GlobalAlloc for CountingAlloc {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            let sz = l.size() as isize;
            let cur = CUR_BYTES.fetch_add(sz, Ordering::Relaxed) + sz;
            CUR_BYTES.store(cur, Ordering::Relaxed);
            PEAK_BYTES.fetch_max(cur, Ordering::Relaxed);
        }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(l) };
        if !p.is_null() {
            let sz = l.size() as isize;
            let cur = CUR_BYTES.fetch_add(sz, Ordering::Relaxed) + sz;
            CUR_BYTES.store(cur, Ordering::Relaxed);
            PEAK_BYTES.fetch_max(cur, Ordering::Relaxed);
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        unsafe { System.dealloc(p, l) };
        CUR_BYTES.fetch_sub(l.size() as isize, Ordering::Relaxed);
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, new_size: usize) -> *mut u8 {
        let p2 = unsafe { System.realloc(p, l, new_size) };
        if !p2.is_null() {
            let delta = new_size as isize - l.size() as isize;
            if delta != 0 {
                let cur = CUR_BYTES.fetch_add(delta, Ordering::Relaxed) + delta;
                CUR_BYTES.store(cur, Ordering::Relaxed);
                PEAK_BYTES.fetch_max(cur, Ordering::Relaxed);
            }
        }
        p2
    }
}
#[global_allocator]
static ALLOC: CountingAlloc = CountingAlloc;

fn alloc_snapshot() -> (isize, isize) {
    (CUR_BYTES.load(Ordering::Relaxed), PEAK_BYTES.load(Ordering::Relaxed))
}

// ---------------- hashing (FNV-1a 64, no deps; identity, not cryptographic) ----
fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}
fn pt_hash(p: &Pt) -> u64 {
    fnv1a(&[p.x.to_le_bytes(), p.y.to_le_bytes()].concat())
}
fn wit_hash(w: &[Pt]) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for p in w {
        for b in p.x.to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
        for b in p.y.to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
    }
    h
}

// ---------------- targets ----------------
fn lcg_targets(c: &Curve, n: usize, seed: u64) -> Vec<Pt> {
    let mut x = seed;
    let mut out = Vec::new();
    while out.len() < n {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let xx = x % c.p;
        let pts = c.points_with_x(xx);
        if !pts.is_empty() {
            out.push(pts[0]);
        }
    }
    out
}

fn med(v: &[u64]) -> u64 {
    let mut s = v.to_vec();
    s.sort();
    if s.is_empty() {
        0
    } else {
        s[s.len() / 2]
    }
}

fn next_prime(start: u64) -> u64 {
    let mut x = if start % 2 == 0 { start + 1 } else { start };
    loop {
        if is_prime(x) {
            return x;
        }
        x += 2;
    }
}

// ---------------- per-arm query record ----------------
#[derive(Default, Clone, Copy)]
struct ArmQuery {
    found: bool,
    verified: bool,
    adds: u64,
    glc: u64,
    pc: u64,
    lookups: u64,
    wit_hash: u64,
}

struct CellResult {
    p: u64,
    mult: u64,
    label: String,
    det: String,
    runtime: String,
    ok: bool,
    dp_measured_ok: bool,
}

fn arm_json_name(k: usize) -> &'static str {
    ["full", "right_lazy", "on_demand", "both_lazy"][k]
}

/// One measurement pass of a cell.
fn measure_pass(
    c: &Curve,
    n: U,
    mult: u64,
    with_dp: bool,
    target_seed: u64,
    n_targets: usize,
) -> CellResult {
    let label = String::new();
    let t_cell = Instant::now();
    let root = ((n as f64).powf(0.25)) as u64;
    let b0 = (root * mult).min(c.p);
    let (a0, _p0) = alloc_snapshot();
    let e = Engine::with_b(c.clone(), b0);
    let m = 4usize;
    let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
    let in_box: BTreeSet<Pt> = box_points.iter().copied().collect();

    // DP comparison only where feasible; skipped => unknown (null), never true.
    let mut dp_json = String::from("null");
    let mut dp_measured_ok = false;
    if with_dp {
        let dp = build_decomposition_table_dp(&e, m);
        let st = dp.map.len() as u64;
        let co = dp.stats.group_adds;
        let split0 = build_split_table(&e, m);
        let bst = split0.left_states() + split0.right_states();
        let bst_u64 = bst as u64;
        dp_measured_ok = bst_u64 < st;
        dp_json = format!(
            "{{\"states\":{},\"construction_adds\":{},\"split_states\":{},\"below_dp\":{}}}",
            st, co, bst_u64, bst_u64 < st
        );
    }

    let split = build_split_table(&e, m);
    let split_states = split.left_states() + split.right_states();
    let split_constr = split.stats.group_adds;
    let split_constr_glc = split.stats.group_law_calls;
    let (left, lst) = build_left_half(&e, m);
    let left_constr = lst.group_adds;
    let left_constr_glc = lst.group_law_calls;
    let (a2, _p2) = alloc_snapshot();

    let targets = lcg_targets(c, n_targets, target_seed);
    let mut recs: Vec<(u64, [ArmQuery; 4])> = Vec::with_capacity(targets.len());
    let mut all_verified = true;
    let mut parity_ok = true;
    for &r in &targets {
        let th = pt_hash(&r);
        let mut q = [ArmQuery::default(); 4];
        // arm 0: full split (witness STRICT-checked as of the review fix;
        // previously its results were never verified at all)
        let (a, st) = split.query(r);
        q[0].found = a.is_some();
        q[0].adds = st.group_adds;
        q[0].glc = st.group_law_calls;
        q[0].pc = st.point_comparisons;
        q[0].lookups = st.table_lookups;
        if let Some(w) = &a {
            q[0].verified = verify_witness(c, &in_box, w, r, m);
            q[0].wit_hash = wit_hash(w);
        }
        // arm 1: right-lazy (construction charged: left_constr)
        let (bq, st2) = lazy_right_query(&left, c, &box_points, m, r);
        q[1].found = bq.is_some();
        q[1].adds = st2.group_adds;
        q[1].glc = st2.group_law_calls;
        q[1].pc = st2.point_comparisons;
        q[1].lookups = st2.table_lookups;
        if let Some(w) = &bq {
            q[1].verified = verify_witness(c, &in_box, w, r, m);
            q[1].wit_hash = wit_hash(w);
        }
        // arm 2: on-demand
        let (oq, st3) = ondemand_211_query(c, &box_points, &in_box, r);
        q[2].found = oq.is_some();
        q[2].adds = st3.group_adds;
        q[2].glc = st3.group_law_calls;
        q[2].pc = st3.point_comparisons;
        q[2].lookups = st3.table_lookups;
        if let Some(w) = &oq {
            q[2].verified = verify_witness(c, &in_box, w, r, m);
            q[2].wit_hash = wit_hash(w);
        }
        // arm 3: both-lazy
        let (blq, st4) = lazy_both_query(c, &box_points, m, r);
        q[3].found = blq.is_some();
        q[3].adds = st4.group_adds;
        q[3].glc = st4.group_law_calls;
        q[3].pc = st4.point_comparisons;
        q[3].lookups = st4.table_lookups;
        if let Some(w) = &blq {
            q[3].verified = verify_witness(c, &in_box, w, r, m);
            q[3].wit_hash = wit_hash(w);
        }
        for aq in q.iter() {
            if aq.found && !aq.verified {
                all_verified = false;
            }
        }
        // cross-arm found-set parity: every mechanism decides the same
        // decision problem, so all four masks must agree per target.
        if !(q[0].found == q[1].found && q[1].found == q[2].found && q[2].found == q[3].found) {
            parity_ok = false;
        }
        recs.push((th, q));
    }
    let (a3, p3) = alloc_snapshot();
    let wall_s = t_cell.elapsed().as_secs_f64();

    // per-arm aggregates
    let n_t = recs.len();
    let densities: Vec<f64> = (0..4)
        .map(|k| recs.iter().filter(|(_, q)| q[k].found).count() as f64 / n_t.max(1) as f64)
        .collect();
    let query_adds: Vec<Vec<u64>> =
        (0..4).map(|k| recs.iter().map(|(_, q)| q[k].adds).collect()).collect();
    let query_glc: Vec<Vec<u64>> =
        (0..4).map(|k| recs.iter().map(|(_, q)| q[k].glc).collect()).collect();
    let query_pc: Vec<Vec<u64>> =
        (0..4).map(|k| recs.iter().map(|(_, q)| q[k].pc).collect()).collect();
    let med_adds: Vec<u64> = query_adds.iter().map(|v| med(v)).collect();
    let med_glc: Vec<u64> = query_glc.iter().map(|v| med(v)).collect();
    let med_pc: Vec<u64> = query_pc.iter().map(|v| med(v)).collect();
    // arm totals: construction (group_adds == group_law_calls on the converted
    // construction sites) + query median
    let constr: Vec<u64> = vec![split_constr, left_constr, 0, 0];
    let constr_glc: Vec<u64> = vec![split_constr_glc, left_constr_glc, 0, 0];
    let total_adds: Vec<u64> = (0..4).map(|k| constr[k] + med_adds[k]).collect();
    let total_glc: Vec<u64> = (0..4).map(|k| constr_glc[k] + med_glc[k]).collect();
    let total_pc: Vec<u64> = (0..4).map(|k| med_pc[k]).collect();
    let winner_idx = total_adds.iter().enumerate().min_by_key(|&(_, v)| *v).map(|(i, _)| i).unwrap();
    let winner_glc_idx = total_glc.iter().enumerate().min_by_key(|&(_, v)| *v).map(|(i, _)| i).unwrap();
    let winner_pc_idx = total_pc.iter().enumerate().min_by_key(|&(_, v)| *v).map(|(i, _)| i).unwrap();

    // deterministic JSON fragment (A/A-comparable)
    let mut det = String::new();
    let _ = write!(
        det,
        "{{\"p\":{},\"prime_order\":{},\"b_multiplier\":{},\"b\":{},\"target_seed\":{},\"targets\":{},\
         \"dp_comparison\":{},\"dp\":{},\"split_states\":{},\"split_construction_adds\":{},\
         \"split_construction_glc\":{},\"left_construction_adds\":{},\"left_construction_glc\":{},\
         \"densities\":[{:.3},{:.3},{:.3},{:.3}],\
         \"median_query_adds\":[{}, {}, {}, {}],\
         \"median_query_glc\":[{}, {}, {}, {}],\
         \"median_query_pc\":[{}, {}, {}, {}],\
         \"total_arm_adds\":[{}, {}, {}, {}],\
         \"total_arm_glc\":[{}, {}, {}, {}],\
         \"total_arm_pc\":[{}, {}, {}, {}],\
         \"winner\":\"{}\",\"winner_by_glc\":\"{}\",\"winner_by_pc\":\"{}\",\
         \"all_witnesses_verified\":{},\"parity_ok\":{},\"per_target\":[",
        c.p, n, mult, b0, target_seed, n_t, with_dp, dp_json, split_states, split_constr,
        split_constr_glc, left_constr, left_constr_glc,
        densities[0], densities[1], densities[2], densities[3],
        med_adds[0], med_adds[1], med_adds[2], med_adds[3],
        med_glc[0], med_glc[1], med_glc[2], med_glc[3],
        med_pc[0], med_pc[1], med_pc[2], med_pc[3],
        total_adds[0], total_adds[1], total_adds[2], total_adds[3],
        total_glc[0], total_glc[1], total_glc[2], total_glc[3],
        total_pc[0], total_pc[1], total_pc[2], total_pc[3],
        arm_json_name(winner_idx), arm_json_name(winner_glc_idx), arm_json_name(winner_pc_idx),
        all_verified, parity_ok,
    );
    for (i, (th, q)) in recs.iter().enumerate() {
        if i > 0 {
            det.push(',');
        }
        let _ = write!(det, "{{\"input_hash\":\"{:016x}\",\"arms\":[", th);
        for (k, aq) in q.iter().enumerate() {
            if k > 0 {
                det.push(',');
            }
            let _ = write!(
                det,
                "{{\"found\":{},\"verified\":{},\"adds\":{},\"glc\":{},\"pc\":{},\"wit_hash\":\"{:016x}\"}}",
                aq.found, aq.verified, aq.adds, aq.glc, aq.pc, aq.wit_hash
            );
        }
        det.push_str("]}");
    }
    det.push(']');
    // hit masks per arm (derived from per-target records)
    let _ = write!(det, ",\"hit_masks\":[");
    for k in 0..4 {
        if k > 0 {
            det.push(',');
        }
        let masks: Vec<String> = recs.iter().map(|(_, q)| q[k].found as u8).map(|v| v.to_string()).collect();
        let _ = write!(det, "{{\"{}\":[{}]}}", arm_json_name(k), masks.join(","));
    }
    det.push(']');
    det.push('}');

    let runtime = format!(
        "{{\"wall_s\":{:.3},\"alloc_construction_bytes\":{},\"alloc_query_bytes\":{},\
         \"alloc_bytes_at_cell_end\":{},\"alloc_peak_bytes\":{}}}",
        wall_s,
        (a2 - a0),
        (a3 - a2),
        a3,
        p3
    );

    CellResult {
        p: c.p,
        mult,
        label: label.clone(),
        det,
        runtime,
        ok: all_verified && parity_ok,
        dp_measured_ok,
    }
}

fn main() {
    let t0 = Instant::now();
    let ladder: Vec<u64> = (0..3).map(|k| next_prime(1u64 << (24 + 2 * k))).collect();
    let primary_seed = 0x2026_1212u64;
    let replicate_seed = 0x2026_1213u64;

    // curve cache: discovery is O(p) and deterministic; replicate/A-A passes
    // reuse it (same p => same curve, same box, same witnesses).
    let mut cache: BTreeMap<u64, (Curve, U, Pt)> = BTreeMap::new();

    let mut primary: Vec<CellResult> = Vec::new();
    let mut replicate: Vec<CellResult> = Vec::new();
    let mut aa: Vec<CellResult> = Vec::new();
    let mut gaps: Vec<String> = Vec::new();

    for &p in &ladder {
        match prime_order_curve(p) {
            Some((c, n, _g)) => {
                cache.insert(p, (c.clone(), n, _g));
            }
            None => gaps.push(format!("p={p}: no prime-order curve (gap)")),
        }
    }

    let run = |p: u64,
                   mult: u64,
                   with_dp: bool,
                   seed: u64,
                   label: &str,
                   out: &mut Vec<CellResult>| {
        match cache.get(&p) {
            None => {
                // gap already recorded at discovery
            }
            Some(&(c, n, _g)) => {
                let mut cr = measure_pass(&c, n, mult, with_dp, seed, 50);
                cr.label = label.to_string();
                out.push(cr);
            }
        }
    };

    // ---- primary panel (planned cells, explicit identities) ----
    for &p in &ladder {
        run(p, 4, false, primary_seed, "primary", &mut primary);
    }
    let dp_primary = {
        let mut v = Vec::new();
        run(ladder[0], 2, true, primary_seed, "primary-dp", &mut v);
        v.into_iter().next()
    };

    // ---- replicate panel (independent target seed) ----
    for &p in &ladder {
        run(p, 4, false, replicate_seed, "replicate", &mut replicate);
    }
    let _dp_replicate = {
        let mut v = Vec::new();
        run(ladder[0], 2, true, replicate_seed, "replicate-dp", &mut v);
    };

    // ---- A/A control: re-run the primary mult-4 cells; deterministic
    //      fragments must be byte-identical ----
    for &p in &ladder {
        run(p, 4, false, primary_seed, "aa", &mut aa);
    }

    // ---- falsification checks on planned-cell identities ----
    let no_constr_arms = ["on_demand", "both_lazy"];
    let mut planned_complete = true;
    let mut cell_checks = String::new();
    for &p in &ladder {
        let res = primary.iter().find(|r| r.p == p && r.mult == 4);
        match res {
            None => {
                planned_complete = false;
                let _ = write!(cell_checks, "p={p} mult=4: GAP; ");
            }
            Some(cr) => {
                let winner = cr
                    .det
                    .split("\"winner\":\"")
                    .nth(1)
                    .and_then(|s| s.split('"').next())
                    .unwrap_or("?")
                    .to_string();
                let w_ok = no_constr_arms.contains(&winner.as_str());
                if !w_ok {
                    planned_complete = false;
                }
                let _ = write!(cell_checks, "p={p}: winner={winner} no_constr={w_ok} ok={}; ", cr.ok);
            }
        }
    }
    // the planned DP cell must be measured and confirm below-DP (never vacuous)
    let dp_cell_ok = dp_primary.as_ref().map(|cr| cr.dp_measured_ok).unwrap_or(false);
    if dp_primary.is_none() || !dp_cell_ok {
        planned_complete = false;
    }

    // every cell must pass its own hard checks (witnesses + parity)
    let mut all_cells_ok = dp_cell_ok;
    for cr in primary.iter().chain(replicate.iter()).chain(aa.iter()) {
        if !cr.ok {
            all_cells_ok = false;
        }
    }

    // A/A: deterministic fragments byte-identical, panel shapes equal
    let mut aa_identical = aa.len() == primary.len();
    if aa_identical {
        for (r1, r2) in primary.iter().zip(aa.iter()) {
            if r1.det != r2.det || r1.p != r2.p || r1.mult != r2.mult {
                aa_identical = false;
                break;
            }
        }
    }

    // replicate: winner agreement when the replicate density is also >0.9
    let mut replicate_notes = String::new();
    let mut replicate_agree = true;
    for (r1, r2) in primary.iter().zip(replicate.iter()) {
        let d2: f64 = r2
            .det
            .split("\"densities\":[")
            .nth(1)
            .and_then(|s| s.split(',').next())
            .and_then(|s| s.parse().ok())
            .unwrap_or(0.0);
        let w1 = r1.det.split("\"winner\":\"").nth(1).and_then(|s| s.split('"').next()).unwrap_or("?");
        let w2 = r2.det.split("\"winner\":\"").nth(1).and_then(|s| s.split('"').next()).unwrap_or("?");
        let agree = if d2 > 0.9 { w1 == w2 } else { true };
        if d2 > 0.9 && w1 != w2 {
            replicate_agree = false;
        }
        let _ = write!(
            replicate_notes,
            "p={}: primary w={w1} | replicate d={d2:.2} w={w2} | high-d-agree={agree}; ",
            r1.p
        );
    }

    let hard_ok = planned_complete && all_cells_ok && aa_identical && replicate_agree && gaps.is_empty();

    // ---- report + receipt ----
    let mut report = String::new();
    let _ = writeln!(report, "PDP cold-mechanism scaling beyond 2^22 — REVIEW-FIXED RECEIPT (rev1)");
    let _ = writeln!(
        report,
        "planned cells (explicit): density-1 mult-4 at p in {ladder:?}; DP cell at p={} mult=2",
        ladder[0]
    );
    let _ = writeln!(
        report,
        "planned cells complete: {planned_complete} | DP cell measured+below-DP: {dp_cell_ok} | A/A identical: {aa_identical} | replicate high-d agreement: {replicate_agree}"
    );
    let _ = writeln!(report, "cell checks: {cell_checks}");
    let _ = writeln!(report, "replicate panel: {replicate_notes}");
    if !gaps.is_empty() {
        let _ = writeln!(report, "gaps: {}", gaps.join(" | "));
    }
    let _ = writeln!(
        report,
        "HARD CHECKS: {}  (all witnesses strictly verified, cross-arm parity, planned cells, A/A, high-density replicate agreement, no gaps)",
        if hard_ok { "PASS" } else { "FAIL" }
    );
    let _ = writeln!(report, "wall total: {:.1}s", t0.elapsed().as_secs_f64());

    let passes: Vec<String> = primary
        .iter()
        .chain(dp_primary.iter())
        .chain(replicate.iter())
        .chain(aa.iter())
        .map(|cr| {
            format!(
                "{{\"p\":{},\"mult\":{},\"label\":\"{}\",\"ok\":{},\"dp_measured_ok\":{},\"cell\":{},\"runtime\":{}}}",
                cr.p, cr.mult, cr.label, cr.ok, cr.dp_measured_ok, cr.det, cr.runtime
            )
        })
        .collect();

    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-cold-scaling-bigger/v2\",\n  \"revision\": \"rev2 (T-611 Item A: BTreeMap r_seen in lazy_both_query; unit-robust winner report)\",\n  \"preserves\": \"runs/raw-result.json (v1) and runs/raw-result-rev1.json (T-551), both untouched\",\n  \"tier\": \"mid\",\n  \"hard_ok\": {},\n  \"planned_complete\": {},\n  \"dp_cell_measured\": {},\n  \"aa_identical\": {},\n  \"replicate_high_d_agreement\": {},\n  \"gaps\": [{}],\n  \"falsification\": {{\"planned_density1\": {:?}, \"planned_dp\": [{}, 2], \"no_construction_arms\": [\"on_demand\", \"both_lazy\"], \"right_lazy_excluded_reason\": \"left_constr charged\"}},\n  \"accounting\": {{\"units\": \"group additions for the winner (declared lane unit); group_law_calls and point_comparisons per arm recorded per owner review; arm totals = construction counter + query median; verifier group-law calls are acceptance work, uncharged\"}},\n  \"passes\": [{}]\n}}",
        hard_ok,
        planned_complete,
        dp_cell_ok,
        aa_identical,
        replicate_agree,
        gaps.iter().map(|g| format!("\"{}\"", g)).collect::<Vec<_>>().join(","),
        ladder,
        ladder[0],
        passes.join(",")
    );
    std::fs::create_dir_all("runs").unwrap();
    std::fs::write("runs/raw-result-rev2.json", json).unwrap();

    println!("{}", report);
    for p in &passes {
        println!("{}", &p[..p.len().min(240)]);
    }
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });
    println!("wrote runs/raw-result-rev2.json");
    let (cur, peak) = alloc_snapshot();
    println!("allocator: current {} bytes, peak {} bytes", cur, peak);
    if !hard_ok {
        std::process::exit(1);
    }
}

#[cfg(test)]
mod receipt_tests {
    use super::*;

    /// The receipt JSON must be structurally valid: emit both the DP and the
    /// non-DP cell fragments at toy scale and check bracket/key balance.
    #[test]
    fn measure_pass_receipt_is_valid_json_shape() {
        let c = Curve::new(1019, 5, 11);
        let n = c.order_by_enumeration();
        for with_dp in [false, true] {
            let cr = measure_pass(&c, n, 2, with_dp, 12345, 3);
            let det = &cr.det;
            // structural checks without a JSON parser dependency
            let opens = det.matches('{').count() + det.matches('[').count();
            let closes = det.matches('}').count() + det.matches(']').count();
            assert_eq!(opens, closes, "unbalanced brackets in cell det (with_dp={})", with_dp);
            assert!(det.starts_with("{\"p\":1019,"), "det must start with the cell object");
            assert!(det.ends_with("}}") || det.ends_with("}]}"), "det must end closed");
            assert!(det.contains("\"per_target\":["), "per_target missing");
            assert!(det.contains("\"hit_masks\":["), "hit_masks missing");
            assert!(det.contains("\"dp\":null") == !with_dp,
                    "dp field must be null iff not measured (with_dp={})", with_dp);
            if with_dp {
                assert!(det.contains("\"below_dp\":"), "dp cell must carry below_dp");
            }
            println!("det(with_dp={}) first 200: {}", with_dp, &det[..200.min(det.len())]);
        }
    }
}
