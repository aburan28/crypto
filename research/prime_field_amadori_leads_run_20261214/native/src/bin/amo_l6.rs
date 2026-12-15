//! EXP-AMO-L6 — explicit-index Boolean tensor network for an explicit
//! known-labeled APS factor base. Frozen protocol:
//! `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L6-PROTOCOL.md`.
//!
//! The graph is built with the pinned `crates/hashed-ecdl-tensor` encoder
//! (the gadget library and count definitions of the hashed-base encoding):
//! every selected coordinate bit is a full binary multiplexer tree over the
//! explicit constant point table (one typed 2:1 mux vertex per node, padded
//! leaves included), a sign is a mux between `y` and `-y`, and the group sum
//! uses the crate's `point_add`. Nothing is discounted.
//!
//! Usage: `amo_l6 <out_dir>`
#![forbid(unsafe_code)]

use std::path::Path;

use amo_native::curve::{C, P};
use amo_native::fixtures::{self, Fixture};
use amo_native::json::{arr, obj};
use amo_native::{provenance, sha256_hex};
use hashed_ecdl_tensor::admission::audit_numeric_recursion;
use hashed_ecdl_tensor::curve::{Curve, Point};
use hashed_ecdl_tensor::encoding::{Encoder, Multiplier, PointWords};
use hashed_ecdl_tensor::network::{Network, Word};
use hashed_ecdl_tensor::reduction::{decomposition_network, FactorBase, HashSeed};
use hashed_ecdl_tensor::treewidth::{eliminate, Heuristic, PrimalGraph};
use hashed_ecdl_tensor::{BigUint, Limits, Meter};
use num_traits::{One, Zero};
use serde_json::{json, Value};

const EXP: &str = "EXP-AMO-L6";
const PROTOCOL: &str =
    "research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L6-PROTOCOL.md";
const TREEWIDTH_VERTEX_CAP: usize = 80_000;
const DIRECT_DECIMAL_EDGE_CAP: usize = 200_000;

/// `s = ceil(p^{1/m})` by exact integer binary search.
fn base_size(p: u64, m: u32) -> u128 {
    let (mut lo, mut hi) = (1u128, 1u128 << 32);
    while lo < hi {
        let mid = (lo + hi) / 2;
        if mid.pow(m) >= p as u128 {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

/// Deterministic explicit labeled table for part `j` (no randomness):
/// `R_i = [7i + 3j + 1] G + [5i + j + 2] Q`; a duplicate abscissa advances `i`.
fn table(c: &C, g: P, q: P, j: usize, s: usize) -> Vec<(u64, u64, u64, u64)> {
    let mut out: Vec<(u64, u64, u64, u64)> = Vec::new();
    let mut i = 0u64;
    while out.len() < s {
        let (u, v) = (7 * i + 3 * j as u64 + 1, 5 * i + j as u64 + 2);
        i += 1;
        if let Some(pt) = c.fc.combine(g, q, u, v) {
            let (x, y) = c.xy(pt);
            if !out.iter().any(|e| e.0 == x) {
                out.push((x, y, u, v));
            }
        }
    }
    out
}

fn native_curve(f: &Fixture, meter: &mut Meter) -> Curve {
    Curve::new(
        BigUint::from(f.p),
        BigUint::from(f.a),
        BigUint::from(f.b),
        BigUint::from(f.r),
        Point::Affine { x: BigUint::from(f.gx), y: BigUint::from(f.gy) },
        meter,
    ).expect("curve certificate")
}

/// One 2:1 multiplexer vertex `s ? b : a` (truth table `0xE2` on `(a, s, b)`).
fn mux(enc: &mut Encoder, a: &Word, s: &Word, b: &Word, meter: &Meter) -> hashed_ecdl_tensor::Result<Word> {
    enc.boolean_function(&[a.clone(), s.clone(), b.clone()], 0xE2, meter)
}

/// Full mux tree over the padded table for a `width`-bit coordinate.
fn mux_tree(
    enc: &mut Encoder,
    leaves: &[Vec<Word>],
    idx: &[Word],
    width: usize,
    meter: &Meter,
    muxes: &mut usize,
) -> hashed_ecdl_tensor::Result<Vec<Word>> {
    let padded = leaves.len();
    let mut out = Vec::with_capacity(width);
    for b in 0..width {
        let mut level: Vec<Word> = (0..padded).map(|i| leaves[i][b].clone()).collect();
        let mut lvl = 0;
        while level.len() > 1 {
            let mut next = Vec::with_capacity(level.len() / 2);
            for pair in level.chunks(2) {
                next.push(mux(enc, &pair[0], &idx[lvl], &pair[1], meter)?);
                *muxes += 1;
            }
            level = next;
            lvl += 1;
        }
        out.push(level.remove(0));
    }
    Ok(out)
}

/// Bit value of the table entry `leaf` of slot `j` for coordinate `coord`
/// (0 = x, 1 = y). Leaves `0..padded` are the table points, `padded..2*padded`
/// (signed slots only) their negations.
fn leaf_bit(tab: &[(u64, u64, u64, u64)], s: usize, padded: usize, p: u64, leaf: usize, coord: usize, b: usize) -> bool {
    let i = leaf % padded;
    let neg = leaf >= padded;
    let (x, y, _, _) = tab[i.min(s - 1)];
    let v = if coord == 0 { x } else if neg { (p - y) % p } else { y };
    (v >> b) & 1 == 1
}

struct Explicit {
    network: Network,
    stats: Value,
}

/// The explicit-index network: `m` slots, each an index into its own table.
/// Every coordinate bit is a full mux tree over the (padded, and for signed
/// slots negated) constant table; the tree outputs are tied by equality
/// constraints to the slot's coordinate word, which then feeds the crate's
/// `point_add`. Free bits per slot, in allocation order: index bits, sign bit
/// (slots 1..), then the `2w` coordinate bits, all determined by the index.
fn explicit_network(curve: &Curve, tables: &[Vec<(u64, u64, u64, u64)>], meter: &mut Meter) -> hashed_ecdl_tensor::Result<Explicit> {
    let mut enc = Encoder::new();
    enc.set_multiplier(Multiplier::Auto);
    let width = curve.modulus().bits() as usize;
    let p = curve.modulus().to_string().parse::<u64>().expect("p fits u64");
    let s = tables[0].len();
    let mut padded = 1usize;
    while padded < s {
        padded *= 2;
    }
    let k = padded.trailing_zeros() as usize;
    let (mut muxes, mut table_constants, mut sign_bits, mut index_bits) = (0usize, 0usize, 0usize, 0usize);
    let mut layout = Vec::new();
    let mut sum: Option<PointWords> = None;
    for (j, tab) in tables.iter().enumerate() {
        let signed = j > 0;
        let leaves = if signed { 2 * padded } else { padded };
        table_constants += leaves;
        let idx: Vec<Word> = (0..k).map(|_| enc.input_word(1, meter)).collect::<hashed_ecdl_tensor::Result<_>>()?;
        index_bits += k;
        let sgn = if signed {
            sign_bits += 1;
            Some(enc.input_word(1, meter)?)
        } else {
            None
        };
        let x_free = enc.input_word(width, meter)?;
        let y_free = enc.input_word(width, meter)?;
        for coord in 0..2 {
            for b in 0..width {
                let mut level: Vec<Word> = (0..leaves)
                    .map(|l: usize| {
                        let c = Encoder::constant(1, &BigUint::from(u8::from(leaf_bit(tab, s, padded, p, l, coord, b))))?;
                        Ok(c.bit(0).expect("constant bit"))
                    })
                    .collect::<hashed_ecdl_tensor::Result<Vec<Word>>>()?;
                let mut lvl = 0;
                while level.len() > 1 {
                    let mut next = Vec::with_capacity(level.len() / 2);
                    for pair in level.chunks(2) {
                        let sel = if lvl < k { &idx[lvl] } else { sgn.as_ref().expect("sign bit") };
                        next.push(mux(&mut enc, &pair[0], sel, &pair[1], meter)?);
                        muxes += 1;
                    }
                    level = next;
                    lvl += 1;
                }
                let target = if coord == 0 { &x_free } else { &y_free };
                enc.assert_equal(&target.bit(b).expect("bit"), &level[0], meter)?;
            }
        }
        let point = PointWords { infinity: Encoder::constant(1, &BigUint::zero())?, x: x_free, y: y_free };
        enc.mark_point_interface(&point, meter)?;
        layout.push(json!({"slot": j, "index_bits": k, "sign_bit": signed, "mux_leaves": leaves}));
        sum = Some(match sum {
            None => point,
            Some(sum) => enc.point_add(curve, &sum, &point, meter)?,
        });
    }
    let sum = sum.ok_or_else(|| hashed_ecdl_tensor::Error::Invalid("arity".into()))?;
    enc.assert_point_equal(&sum, &Encoder::constant_point(curve, &Point::Infinity)?, meter)?;
    let network = enc.finish(meter)?;
    Ok(Explicit {
        network,
        stats: json!({
            "slots": tables.len(), "base_size_s": s, "padded_size": padded, "index_width": k,
            "table_constants_including_negated_and_padding": table_constants, "index_bits": index_bits, "sign_bits": sign_bits,
            "mux_vertices": muxes, "mux_edges_before_lowering": 3 * muxes,
            "free_bits_total": index_bits + sign_bits + 2 * width * tables.len(),
            "free_bits_that_are_choices": index_bits + sign_bits,
            "slot_layout": layout,
            "label_output_bits": "not emitted (optional in the protocol); labels are read from the selected table entry by the harness",
        }),
    })
}

fn graph_stats(name: &str, network: &Network, meter: &mut Meter, treewidth: bool) -> Value {
    let edges = network.edge_count();
    let degree = network.maximum_degree();
    // The degree histogram is not exposed by `Network`; the degree facts reported are the
    // maximum degree and the treewidth primal-graph counts below.
    let tw = if treewidth && network.vertex_count() <= TREEWIDTH_VERTEX_CAP {
        let graph = PrimalGraph::from_network(network);
        let el = eliminate(&graph, Heuristic::MinFill);
        json!({"computed": true, "heuristic": "min-fill", "width_upper_bound": el.width, "log2_cost": el.log2_cost,
            "primal_variables": graph.variable_count(), "primal_edges": graph.edge_count(), "clique_lower_bound": graph.clique_lower_bound()})
    } else {
        json!({"computed": false, "reason": "vertex cap"})
    };
    let size = BigUint::from(2 * edges as u64);
    let adm = audit_numeric_recursion(&size, &BigUint::from(degree as u64), 0).ok();
    let direct = if edges <= DIRECT_DECIMAL_EDGE_CAP {
        let cost = BigUint::one() << edges;
        json!({"form": "2^edges", "decimal": big(&cost), "decimal_digits": big(&cost).len()})
    } else {
        json!({"form": "2^edges", "decimal": "not rendered", "decimal_digits_approx": (edges as f64 * std::f64::consts::LOG10_2).ceil() as u64})
    };
    let _ = meter;
    json!({
        "encoding": name, "vertices": network.vertex_count(), "edges": edges, "max_degree": degree,
        "input_bit_count": network.input_bit_count(), "interface_edges": network.interface().len(),
        "treewidth": tw,
        "d1_admission": adm.map(|a| json!({
            "size_after_subdivision": big(&a.size), "lambda": a.lambda, "leaf_size": big(&a.leaf_size), "delta": big(&a.delta),
            "u": a.u, "a": a.a, "degree_hypothesis": a.degree_hypothesis, "above_leaf": a.above_leaf,
            "scale_guard": a.scale_guard, "variance_guard": a.variance_guard, "packing_guard": a.packing_guard,
            "length_guard": a.length_guard, "source_numeric_active": a.source_numeric_active, "live_host_representable": a.live_host_representable})),
        "direct_summation": direct,
    })
}

/// Matched hashed-base encoding: the crate's pinned `decomposition_network`.
fn hashed_network(f: &Fixture, curve: &Curve, m: usize, s_explicit: u128, meter: &mut Meter) -> Result<Value, String> {
    let mut prime = 2 * f.p + 1;
    while !amo_native::is_prime(prime) {
        prime += 2;
    }
    // tau chosen so the expected hashed base size p*tau/s_hash matches the explicit size
    let tau = (s_explicit * prime as u128 / f.p as u128).max(1);
    let mut bases = Vec::new();
    for _ in 0..m {
        bases.push(FactorBase::new(curve, BigUint::from(prime), BigUint::from(tau as u64), HashSeed { alpha: BigUint::one(), beta: BigUint::zero() }, meter).map_err(|e| e.to_string())?);
    }
    let target = Point::Affine { x: BigUint::from(f.gx), y: BigUint::from(f.gy) };
    let network = decomposition_network(curve, &bases, &target, meter).map_err(|e| e.to_string())?;
    let mut v = graph_stats("hashed_base", &network, meter, true);
    v["hash_parameters"] = json!({"hash_prime": prime, "alpha": 1, "beta": 0, "tau": tau.to_string(), "slots": m});
    Ok(v)
}

fn big(v: &BigUint) -> String {
    v.to_string()
}

/// Correctness truth table: every index tuple and sign pattern on the toy fixture.
fn truth_table(c: &C, g: P, q: P, curve: &Curve, m: usize, s: usize, meter: &mut Meter, out: &Path, fid: &str) -> Result<Value, String> {
    let tables: Vec<Vec<(u64, u64, u64, u64)>> = (0..m).map(|j| table(c, g, q, j, s)).collect();
    let ex = explicit_network(curve, &tables, meter).map_err(|e| e.to_string())?;
    let network = &ex.network;
    let k = ex.stats["index_width"].as_u64().unwrap() as usize;
    let width = curve.modulus().bits() as usize;
    let (mut total, mut agree, mut accepted, mut no_witness) = (0u64, 0u64, 0u64, 0u64);
    let mut bits_log = Vec::new();
    let mut accepted_tuples = Vec::new();
    let idx_iter = |dims: usize| {
        let n = s.pow(dims as u32);
        (0..n).map(move |v| (0..dims).map(|d| (v / s.pow(d as u32)) % s).collect::<Vec<_>>())
    };
    for tuple in idx_iter(m) {
        for smask in 0..1usize << (m - 1) {
            let mut bits: Vec<bool> = Vec::new();
            let signs: Vec<i8> = (0..m)
                .map(|j| if j == 0 || smask & (1 << (j - 1)) == 0 { 1 } else { -1 })
                .collect();
            for (j, &i) in tuple.iter().enumerate() {
                for l in 0..k {
                    bits.push((i >> l) & 1 == 1);
                }
                if j > 0 {
                    bits.push(signs[j] == -1);
                }
                let (x, y, _, _) = tables[j][i];
                let yv = if signs[j] == 1 { y } else { (c.p - y) % c.p };
                for l in 0..width {
                    bits.push((x >> l) & 1 == 1);
                }
                for l in 0..width {
                    bits.push((yv >> l) & 1 == 1);
                }
            }
            let indicator = match network.witness_from_input_bits(&bits, meter) {
                Ok(Some(assignment)) => matches!(network.evaluate(&assignment, meter), Ok(true)),
                _ => false,
            };
            // exhaustive affine arithmetic and the known labels
            let mut acc: Option<P> = None;
            let (mut a, mut b) = (0u64, 0u64);
            for (j, &i) in tuple.iter().enumerate() {
                let (x, y, u, v) = tables[j][i];
                let sgn = signs[j];
                let pt = c.pt(x, y);
                acc = c.fc.add(acc, Some(if sgn == 1 { pt } else { c.neg(pt) }));
                a = (a + if sgn == 1 { u } else { c.r - u }) % c.r;
                b = (b + if sgn == 1 { v } else { c.r - v }) % c.r;
            }
            let expected = acc.is_none();
            total += 1;
            bits_log.push(indicator);
            if indicator == expected {
                agree += 1;
            }
            if expected {
                accepted += 1;
                accepted_tuples.push(json!({"indices": tuple, "sign_mask": smask, "A": a, "B": b, "circuit_indicator": indicator}));
            }
        }
    }
    let log: Vec<u8> = bits_log.iter().map(|&b| u8::from(b)).collect();
    let rec = json!({
        "fixture_id": fid, "m": m, "s_per_part": s, "explicit_network": ex.stats,
        "inputs": total, "agreements": agree, "mismatches": total - agree, "accepted_by_affine_arithmetic": accepted,
        "no_witness_inputs": no_witness,
        "truth_table_sha256_of_indicator_bytes": sha256_hex(&log),
        "accepted_tuples": accepted_tuples,
        "parity_exact": agree == total,
    });
    amo_native::json::write(&out.join(format!("L6/truth-{fid}-m{m}.json")), &rec).map_err(|e| e.to_string())?;
    Ok(rec)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out = Path::new(args.get(1).expect("usage: amo_l6 <out_dir>"));
    let mut meter = Meter::new(Limits { steps: u64::MAX / 4, vector: 50_000_000, bits: 1_000_000 });
    // ── correctness truth-table panel ──
    let mut truth = Vec::new();
    for fid in ["T101", "T211"] {
        let f = fixtures::get(fid);
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (qx, qy) = f.q.unwrap();
        let q = c.pt(qx, qy);
        let curve = native_curve(&f, &mut meter);
        for (m, s) in [(3usize, 4usize), (4, 3)] {
            match truth_table(&c, g, q, &curve, m, s, &mut meter, out, fid) {
                Ok(v) => truth.push(v),
                Err(e) => truth.push(json!({"fixture_id": fid, "m": m, "status": "error", "error": e})),
            }
        }
    }
    // ── size / admission panel ──
    let mut panel = Vec::new();
    for fid in ["T16", "P24a", "P32a"] {
        let f = fixtures::get(fid);
        let fix = if fid == "P32a" { json!({"fixture": fid, "note": "order/point-count scan skipped at 32 bits; p, r primality and Hasse interval checked"}) } else { fixtures::check(&f) };
        assert!(amo_native::is_prime(f.p) && amo_native::is_prime(f.r));
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let q = c.fc.mul(Some(g), 3).map(|p| c.xy(p)).map(|(x, y)| c.pt(x, y)).expect("[3]G");
        let curve = native_curve(&f, &mut meter);
        for m in [3u32, 4] {
            let s = base_size(f.p, m) as usize;
            let tables: Vec<Vec<(u64, u64, u64, u64)>> = (0..m as usize).map(|j| table(&c, g, q, j, s)).collect();
            let t0 = std::time::Instant::now();
            let ex = match explicit_network(&curve, &tables, &mut meter) {
                Ok(e) => e,
                Err(e) => {
                    panel.push(json!({"fixture_id": fid, "m": m, "status": "error", "error": e.to_string()}));
                    continue;
                }
            };
            let build_secs = t0.elapsed().as_secs_f64();
            let mut ex_stats = graph_stats("explicit_index_mux", &ex.network, &mut meter, true);
            ex_stats["explicit"] = ex.stats.clone();
            ex_stats["build_wall_secs_note_only"] = json!(build_secs);
            let hashed = match hashed_network(&f, &curve, m as usize, s as u128, &mut meter) {
                Ok(v) => v,
                Err(e) => json!({"status": "error", "error": e}),
            };
            let (ee, he) = (ex_stats["edges"].as_u64(), hashed["edges"].as_u64());
            panel.push(json!({
                "fixture_id": fid, "fixture_checks": fix, "m": m, "base_size_s": s, "index_width": ex.stats["index_width"],
                "explicit": ex_stats, "hashed": hashed,
                "comparison": {
                    "explicit_edges": ee, "hashed_edges": he,
                    "explicit_over_hashed_edges": he.map(|h| ee.unwrap_or(0) as f64 / h as f64),
                    "explicit_exceeds_hashed": ee.zip(he).map(|(e, h)| e > h),
                    "selector_lower_bound_m_s_log2_s": m as u128 * s as u128 * ex.stats["index_width"].as_u64().unwrap() as u128,
                },
            }));
            amo_native::json::write(&out.join(format!("L6/panel-{fid}-m{m}.json")), panel.last().unwrap()).unwrap();
        }
    }
    let mut doc = provenance(EXP, PROTOCOL);
    doc.as_object_mut().unwrap().insert("truth_table_panel".into(), arr(truth));
    doc.as_object_mut().unwrap().insert("size_admission_panel".into(), arr(panel));
    doc.as_object_mut().unwrap().insert("gadget_source_pin".into(), json!({
        "crate": "crates/hashed-ecdl-tensor", "commit_of_run": std::env::var("AMO_SOURCE_COMMIT").unwrap_or_default(),
        "bochum_pin": "1ee44e56", "openai_pin": "7ef5c0cc", "audit": "research/hashed_ecdl_tensor_audit_20261107/README.md"}));
    amo_native::json::write(&out.join("L6/summary.json"), &doc).unwrap();
    println!("wrote {}", out.join("L6/summary.json").display());
    let _ = obj();
}
