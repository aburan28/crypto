#!/usr/bin/env python3
"""W8=1: A's AddChain scalar Wiedemann tracker into the LA phase (cube-root
goal 3, cut C2; lineage-map/PROTOCOL.md H2 + AMENDMENT_2_C2_W8.md).

Ports A's WiedemannTracker (src/cryptanalysis/jv_sparse_markowitz.rs, copied
byte-for-byte from the repository) into the assembled chainB tree:

  P1  the file + its one-line registration in cryptanalysis/mod.rs;
  P2  the driver wiring (run50/jv_extension_deferred_pair_dlp.rs):
      - w8() flag + the W8-STRUCTURE gate statistics helper;
      - the tracker instantiated after the collection Tracker with A's
        frozen parameters (surplus 4, failed_stride 8,
        max_checkpoints.max(32), seed ^ 0x5749_4544_454D_414E,
        columns = base.len(); AMENDMENT_2 A4);
      - the check site: W8 attempts first at the Tracker's own due
        checkpoints (AMENDMENT_2 A5 — identical row sets, paired algorithm
        comparison), the lanczos checkpoint runs only when W8 has not
        certified, W8's failed attempts are charged overhead;
      - the checkpoint-push site and counts.rank take the max of the two
        rank lower bounds (AMENDMENT_2 A6);
      - the consumption site: kernel precedence wd -> rank, plus the
        producer-independent orthogonality recount M*h == 0 mod l over every
        row that reached the LA phase (AMENDMENT_2 A1, W8-CERT);
      - the collection json carries a "w8" block when the flag is on
        (AMENDMENT_2 A3);
  P3  the bin: l1c1_cost.rs copied into the tree with a one-line summary
      extension ("w8": coll["w8"]) and the [[bin]] path repointed to the
      copy. The frozen l1c1-cost lane source is NOT modified.

The flag-off path is behaviourally inert: no w8 instantiation, no w8 key in
the collection json, rank lower bounds unchanged (max with 0).

Usage: python3 -I patch_w8.py <mini23 dir> <repo root>
"""
import re
import shutil
import sys

root, repo = sys.argv[1], sys.argv[2]
driver = root + "/src/run50/jv_extension_deferred_pair_dlp.rs"
modrs = root + "/src/cryptanalysis/mod.rs"


def sub(path, old, new):
    s = open(path).read()
    assert s.count(old) == 1, f"{path}: anchor not unique/found: {old[:70]!r}"
    open(path, "w").write(s.replace(old, new))


# ── P1: the tracker file + registration ───────────────────────────────────
shutil.copyfile(
    repo + "/src/cryptanalysis/jv_sparse_markowitz.rs",
    root + "/src/cryptanalysis/jv_sparse_markowitz.rs",
)
sub(modrs, "pub mod jv_bitops;\n", "pub mod jv_bitops;\npub mod jv_sparse_markowitz;\n")

# ── P2: the driver ────────────────────────────────────────────────────────

# W1: the flag + the structure-gate statistics, before the entry point.
sub(driver,
    """/// Cold full-base collection, checked homogeneous kernel, verified Nagao
/// descents and protected affine target solve. Spec.d is never read.
pub fn run_extension_deferred_pair_dlp_on(""",
    """// ── C2 (cube-root goal 3, cut W8; AMENDMENT_2_C2_W8.md) ──────────────────
// A's AddChain scalar Wiedemann tracker (jv_sparse_markowitz.rs, ported
// byte-for-byte from the repository) alongside the collection Tracker, fed
// at the Tracker's own due checkpoints (AMENDMENT_2 A5: paired algorithm
// comparison on identical row sets; the lanczos checkpoint runs only when
// W8 has not certified, so its suppression is the saving and W8's failed
// attempts are charged overhead).

fn w8_enabled() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("W8").is_ok_and(|v| v == "1"))
}

/// W8-STRUCTURE gate statistics (AMENDMENT_2 A1) over the rows reaching the
/// LA phase: the ±1/±2 share (entries with canonical value ≤ 2), the ≤8
/// share (the bound of A's `accum_small_coef_mod_l` AddChain fast path; the
/// frozen proceed criterion is this share at ≥ 0.99) and the maximum
/// canonical absolute coefficient.
fn w8_structure_stats(rows: &[Vec<(usize, u64)>], l: u64) -> serde_json::Value {
    let mut entries = 0u64;
    let mut pm12 = 0u64;
    let mut small8 = 0u64;
    let mut max_canonical = 0u64;
    let mut weight = 0u64;
    for row in rows {
        weight += row.len() as u64;
        for &(_, v) in row {
            entries += 1;
            let c = v.min(l - v);
            if c <= 2 {
                pm12 += 1;
            }
            if c <= 8 {
                small8 += 1;
            }
            if c > max_canonical {
                max_canonical = c;
            }
        }
    }
    if entries == 0 || rows.is_empty() {
        return json!({"entries": entries, "rows": rows.len(), "pm12_share": 0.0,
            "small8_share": 0.0, "max_canonical": 0, "mean_row_weight": 0.0});
    }
    json!({
        "entries": entries,
        "rows": rows.len(),
        "pm12_share": pm12 as f64 / entries as f64,
        "small8_share": small8 as f64 / entries as f64,
        "max_canonical": max_canonical,
        "mean_row_weight": weight as f64 / rows.len() as f64,
    })
}

/// Cold full-base collection, checked homogeneous kernel, verified Nagao
/// descents and protected affine target solve. Spec.d is never read.
pub fn run_extension_deferred_pair_dlp_on(""")

# W2: the instantiation, after the collection Tracker.
sub(driver,
    """    let mut rank = Tracker::new(
        spec.l,
        base.len(),
        seed ^ 0x5A46_4B45_524E_454C,
        options.sparse_rank,
    )?;
""",
    """    let mut rank = Tracker::new(
        spec.l,
        base.len(),
        seed ^ 0x5A46_4B45_524E_454C,
        options.sparse_rank,
    )?;
    // C2 (AMENDMENT_2 A4): parameters frozen from A's wiring
    // (jv_extension_anchored_dlp.rs): surplus 4, failed_stride 8,
    // max_checkpoints.max(32), seed constant; columns = base.len().
    let mut w8 = if w8_enabled() {
        Some(crate::cryptanalysis::jv_sparse_markowitz::WiedemannTracker::new(
            spec.l,
            base.len(),
            seed ^ 0x5749_4544_454D_414E,
            4,
            8,
            options.sparse_rank.max_checkpoints.max(32),
        )?)
    } else {
        None
    };
    let mut w8_struct: Option<serde_json::Value> = None;
""")

# W3: the check site — W8 first, lanczos only when W8 has not certified.
# The explicit rows type annotation is required: the vec is now consumed both
# by value (the Tracker) and by reference (the W8 slice), and inference does
# not pin the collect() target (E0277 without the annotation).
sub(driver,
    """        if rank.due(projections.len()) {
            let _la = work::enter(Phase::LinearAlgebra);
            let rows = projections.iter().map(|p| p.terms.clone()).collect();
            if end as u128 == count {
                rank.check_at_budget_end(end, rows)?;
            } else {
                rank.check(end, rows)?;
            }
        }
""",
    """        if rank.due(projections.len()) {
            let _la = work::enter(Phase::LinearAlgebra);
            let rows: Vec<Vec<(usize, u64)>> = projections.iter().map(|p| p.terms.clone()).collect();
            // C2 (AMENDMENT_2 A1/A5): W8 attempts first at the Tracker's own
            // checkpoint, charged inside the same LinearAlgebra scope; the
            // W8-STRUCTURE gate is measured on the rows reaching the LA
            // phase, at first contact (the frozen proceed criterion is the
            // ≤8 share at ≥ 0.99).
            let mut w8_certified = false;
            if let Some(wd) = w8.as_mut() {
                if w8_struct.is_none() {
                    let st = w8_structure_stats(&rows, spec.l);
                    let share = st["small8_share"].as_f64().unwrap_or(0.0);
                    if share < 0.99 {
                        return Err(format!(
                            "W8-STRUCTURE gate: small8 share {share:.6} < 0.99"
                        ));
                    }
                    w8_struct = Some(st);
                }
                wd.check(end, &rows)?;
                w8_certified = wd.kernel.is_some();
            }
            if !w8_certified {
                if end as u128 == count {
                    rank.check_at_budget_end(end, rows)?;
                } else {
                    rank.check(end, rows)?;
                }
            }
        }
""")

# W4: the checkpoint-push site + the certification break (the stop string
# stays identical between arms; AMENDMENT_2 A3).
sub(driver,
    """        checkpoints.push(Checkpoint {
            b_count: end,
            lines: counts.lines,
            cohort_sha256: format!("{:x}", hash.clone().finalize()),
            sources: sources.len(),
            projections: projections.len(),
            rank: rank.rank_lower_bound(),
        });
        if rank.kernel.is_some() {
            stop = "sparse homogeneous rank certified at complete batch".into();
            break;
        }
""",
    """        checkpoints.push(Checkpoint {
            b_count: end,
            lines: counts.lines,
            cohort_sha256: format!("{:x}", hash.clone().finalize()),
            sources: sources.len(),
            projections: projections.len(),
            // AMENDMENT_2 A6: the certified rank lower bound known here is
            // the max of the Tracker's and W8's (the flag-off path takes
            // max(x, 0) = x, unchanged).
            rank: rank.rank_lower_bound().max(w8.as_ref().map_or(0, |wd| wd.rank())),
        });
        if rank.kernel.is_some() || w8.as_ref().is_some_and(|wd| wd.kernel.is_some()) {
            stop = "sparse homogeneous rank certified at complete batch".into();
            break;
        }
""")

# W5: counts.rank.
sub(driver,
    """    counts.vertices = graph.stats().vertices;
    counts.rank = rank.rank_lower_bound();
""",
    """    counts.vertices = graph.stats().vertices;
    // AMENDMENT_2 A6.
    counts.rank = rank.rank_lower_bound().max(w8.as_ref().map_or(0, |wd| wd.rank()));
""")

# W6: the consumption site — kernel precedence wd -> rank + the independent
# orthogonality recount.
sub(driver,
    """    let ready = rank.kernel.is_some();
    let mut basis = if ready {
        let _la = work::enter(Phase::LinearAlgebra);
        let q = Quotient::from_rank_certified_kernel(
            spec.l,
            rank.kernel.clone().ok_or("missing certified kernel")?,
            rank_target,
        )?;
        charge_extra(&ExtraCounts::default(), &q.counts, spec.l);
        Some(q)
    } else {
        None
    };
""",
    """    // C2 (AMENDMENT_2 A2): kernel precedence wd -> rank. W8's kernel is the
    // canonical representative (h[columns-1] = 1) of the same certified
    // codimension-one kernel the lanczos path emits; quotient.json is the
    // same vector by uniqueness when both arms certify.
    let w8_kernel = w8.as_ref().and_then(|wd| wd.kernel.clone());
    let consumed_kernel = w8_kernel.clone().or_else(|| rank.kernel.clone());
    let ready = consumed_kernel.is_some();
    let mut basis = if ready {
        let _la = work::enter(Phase::LinearAlgebra);
        let q = Quotient::from_rank_certified_kernel(
            spec.l,
            consumed_kernel.clone().ok_or("missing certified kernel")?,
            rank_target,
        )?;
        charge_extra(&ExtraCounts::default(), &q.counts, spec.l);
        Some(q)
    } else {
        None
    };
    // W8-CERT (AMENDMENT_2 A1): producer-independent recount of the exact
    // orthogonality certificate M*h == 0 mod l over every row that reached
    // the LA phase, for the kernel consumed (W8's when certified, the
    // lanczos kernel otherwise). The recount sits outside the phases tally
    // (taken above): a gate check, not algorithm cost.
    let w8_orth = match &consumed_kernel {
        Some(h) => {
            let mut ok = true;
            for p in &projections {
                let mut dot = 0u128;
                for &(c, v) in &p.terms {
                    dot = (dot + (v as u128 * h[c] as u128) % (spec.l as u128)) % (spec.l as u128);
                }
                if dot != 0 {
                    ok = false;
                    break;
                }
            }
            ok
        }
        None => true,
    };
""")

# W7: the collection json's w8 block (flag-on only; AMENDMENT_2 A3).
sub(driver,
    """        "rank_checks":rank.checkpoints,"rank_options":options.sparse_rank,"rank_semantics":"certified lower bound; zero before success; no incremental RREF products",
""",
    """        "rank_checks":rank.checkpoints,"rank_options":options.sparse_rank,"rank_semantics":"certified lower bound; zero before success; no incremental RREF products",
        "w8":w8.as_ref().map(|wd| json!({"enabled":true,"certified":wd.kernel.is_some(),"rank_lb":wd.rank(),"columns":base.len(),"structure":w8_struct,"orthogonality_recount_ok":w8_orth})),
""")

# ── P3: the bin copy + one-line summary extension + [[bin]] repoint ──────
bin_src = repo + "/research/extension_ic_graph_20261115/leads-20261118/l1c1-cost/l1c1_cost.rs"
bin_dst = root + "/l1c1_cost_w8.rs"
shutil.copyfile(bin_src, bin_dst)
s = open(bin_dst).read()
# The bin's #[path] is relative to the file's directory (the frozen
# l1c1-cost/ layout); the copy lives in the tree, so the one relative module
# reference is rewritten to the absolute repo path — the build_chain.sh
# path-substitution principle (the frozen source is not modified).
old_path = '#[path = "../l1-steps-2-3/ffield.rs"]'
new_path = '#[path = "%s"]' % (repo + "/research/extension_ic_graph_20261115/leads-20261118/l1-steps-2-3/ffield.rs")
assert s.count(old_path) == 1, "bin #[path] anchor not unique/found"
s = s.replace(old_path, new_path)
old = '        "counts":coll["counts"],"graph_stats":coll["graph_stats"],"stop":coll["stop"],"rank_checks":coll["rank_checks"],\n'
assert s.count(old) == 1, "bin summary anchor not unique/found"
s = s.replace(old, old + '        "w8":coll["w8"],\n')
open(bin_dst, "w").write(s)

ct_path = root + "/Cargo.toml"
ct = open(ct_path).read()
m = re.search(r'^path = ".*l1c1_cost\.rs"$', ct, re.M)
assert m, "Cargo.toml [[bin]] path not found"
ct = ct[: m.start()] + 'path = "l1c1_cost_w8.rs"' + ct[m.end():]
open(ct_path, "w").write(ct)

print("w8 patch applied")