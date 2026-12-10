//! Price the arm-2 (`jv_bitops` emit sidecars) and arm-3 (cell ledger)
//! costs of the three-way oracle comparison in `bitop/v1`, from the
//! committed sidecars and cell JSON, using the repository's own pricing
//! implementation (`src/cryptanalysis/bitops.rs`).
//!
//! ```bash
//! cargo run --release --bin three_way_oracle_price -- \
//!     --study research/three_way_oracle_protocol_20261210
//! ```
//!
//! Writes `artifacts/cross_arm_pricing.json` with per-phase bitop/v1
//! totals, GAE equivalents and the charged cost per verified relation
//! for every cell that ran.  Field primitives are priced at the field
//! width of the harness's own accounting (the cover route's `jv_bitops`
//! counters are F_p counts — the ledger's C_cov unit); modr primitives
//! at the subgroup-order width.  rng_words is counted, not priced
//! (declared unpriced counter).

use crypto_lib::cryptanalysis::bitops::{Field, Prim, Widths, UNIT};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::path::{Path, PathBuf};

fn sha256_hex(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}

fn gates(w: &Widths, prim: Prim) -> u128 {
    w.gates(prim).unwrap_or_else(|e| panic!("{e}"))
}

/// Sum one emit sidecar's phase counters and price them.
fn price_emit(emit: &Value, p: u64, l: u64) -> (Value, u128) {
    let field_bits = 64 - p.leading_zeros();
    let r_bits = 64 - l.leading_zeros();
    let w = Widths {
        field: Field::Prime { bits: field_bits },
        r_bits,
    };
    let mut phases = serde_json::Map::new();
    let mut total: u128 = 0;
    let mut unpriced = json!({});
    if let Some(map) = emit["phases"].as_object() {
        for (name, o) in map {
            let mut bits: u128 = 0;
            let mut counts = serde_json::Map::new();
            for (k, v) in o.as_object().unwrap() {
                let n = v.as_u64().unwrap_or(0);
                if n == 0 {
                    continue;
                }
                let price = match k.as_str() {
                    "field_add" => Some((Prim::FieldAdd, gates(&w, Prim::FieldAdd))),
                    "field_mul" => Some((Prim::FieldMul, gates(&w, Prim::FieldMul))),
                    "field_sqr" => Some((Prim::FieldSqr, gates(&w, Prim::FieldSqr))),
                    "field_inv" => Some((Prim::FieldInv, gates(&w, Prim::FieldInv))),
                    "field_sqrt" => Some((Prim::FieldSqrt, gates(&w, Prim::FieldSqrt))),
                    "hash_probe" => Some((Prim::HashProbe, gates(&w, Prim::HashProbe))),
                    "word_op" => Some((Prim::WordOp, gates(&w, Prim::WordOp))),
                    "modr_add" => Some((Prim::ModrAdd, gates(&w, Prim::ModrAdd))),
                    "modr_mul" => Some((Prim::ModrMul, gates(&w, Prim::ModrMul))),
                    "modr_inv" => Some((Prim::ModrInv, gates(&w, Prim::ModrInv))),
                    _ => None,
                };
                match price {
                    Some((_, g)) => {
                        bits += g * n as u128;
                        counts.insert(k.clone(), json!(n));
                    }
                    None => {
                        unpriced[k.clone()] = json!(n);
                    }
                }
            }
            phases.insert(name.clone(), json!({ "bitops": bits, "counts": counts }));
            total += bits;
        }
    }
    (json!({ "phases": phases, "unpriced_counters": unpriced }), total)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut study = PathBuf::from("research/three_way_oracle_protocol_20261210");
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--study" {
            i += 1;
            study = PathBuf::from(&args[i]);
        } else {
            panic!("unknown argument {}", args[i]);
        }
        i += 1;
    }
    let runs = study.join("arm2_runs");
    let art = study.join("artifacts");

    let mut rows: Vec<Value> = Vec::new();

    // ── arm 2 cells ──
    for emit_path in glob_emit(&runs) {
        let stem = emit_path
            .file_stem()
            .unwrap()
            .to_string_lossy()
            .trim_start_matches("emit_")
            .to_string();
        let sieve_path = runs.join(format!("sieve_{stem}.json"));
        let sieve: Value =
            serde_json::from_str(&std::fs::read_to_string(&sieve_path).expect("sieve json"))
                .expect("parse sieve");
        let row0 = if sieve.is_array() {
            sieve[0].clone()
        } else {
            sieve.clone()
        };
        let p = row0["p"].as_u64().unwrap();
        let l = row0["l"].as_u64().unwrap();
        let relations = row0["relations"].as_u64().unwrap();
        let verified = row0["rels_verified"].as_u64().unwrap();
        let emit: Value =
            serde_json::from_str(&std::fs::read_to_string(&emit_path).expect("emit json"))
                .expect("parse emit");
        let (priced, total) = price_emit(&emit, p, l);
        let gae = gates(
            &Widths {
                field: Field::Prime {
                    bits: 64 - p.leading_zeros(),
                },
                r_bits: 64 - l.leading_zeros(),
            },
            Prim::GroupAdd,
        );
        let per_rel = if verified > 0 {
            (total as f64) / (verified as f64)
        } else {
            f64::NAN
        };
        let text = serde_json::to_string(&emit).unwrap();
        rows.push(json!({
            "arm": "arm2_cover_sieve",
            "cell": stem,
            "p": p,
            "group_order_l": l.to_string(),
            "group": "E(F_{p^6}) via genus-3 cover over F_{p^2}",
            "relations": relations,
            "verified": verified,
            "total_bitops": total,
            "total_gae_equivalent": (total as f64) / (gae as f64),
            "bitops_per_verified_relation": per_rel,
            "priced": priced,
            "total_muls_report": emit["total_muls"],
            "emit_sha256": sha256_hex(text.as_bytes()),
            "sieve_sha256": sha256_hex(
                std::fs::read(&sieve_path).unwrap().as_slice(),
            ),
        }));
    }

    // ── arm 3 cells (ledgers already in bitop/v1) ──
    for phase in ["dev", "holdout"] {
        let sp = art.join(format!("{phase}_summary.json"));
        if !sp.exists() {
            continue;
        }
        let summary: Value =
            serde_json::from_str(&std::fs::read_to_string(&sp).expect("summary")).unwrap();
        for c in summary["cells"].as_array().unwrap() {
            let arm = c["arm"].as_str().unwrap();
            if !arm.starts_with("arm3") {
                continue;
            }
            let cell_path = art.join(c["file"].as_str().unwrap());
            let cell: Value =
                serde_json::from_str(&std::fs::read_to_string(&cell_path).unwrap()).unwrap();
            let L = &cell["ledger"];
            let p = cell["p"].as_u64().unwrap();
            let r = cell["report"]["n"].as_str().unwrap().parse::<u64>().unwrap();
            let gae = gates(
                &Widths {
                    field: Field::Prime {
                        bits: 64 - p.leading_zeros(),
                    },
                    r_bits: 64 - r.leading_zeros(),
                },
                Prim::GroupAdd,
            );
            let total = L["phases_bitops"]["total"].as_u64().unwrap() as u128;
            rows.push(json!({
                "arm": arm,
                "cell": format!("{phase}_p{p}"),
                "p": p,
                "group_order_l": r.to_string(),
                "group": "E(F_p)",
                "relations": cell["report"]["stats"]["hits"].as_u64().unwrap(),
                "verified": L["verified_relations"].as_u64().unwrap(),
                "total_bitops": total,
                "total_gae_equivalent": (total as f64) / (gae as f64),
                "bitops_per_verified_relation": L["bitops_per_verified_relation"],
                "phases": L["phases_bitops"],
                "failed": cell["report"]["failed"],
                "cell_sha256": sha256_hex(
                    std::fs::read(&cell_path).unwrap().as_slice(),
                ),
            }));
        }
    }

    let out = json!({
        "schema": "three_way_oracle_pricing/v1",
        "unit": UNIT,
        "study": "crypto-three-way-oracle-protocol-20261210",
        "pricing": "bitops.rs Widths::gates; field primitives at the harness's F_p accounting width, modr primitives at the subgroup-order width; rng_words counted, not priced (declared)",
        "rows": rows,
    });
    let text = serde_json::to_string_pretty(&out).unwrap();
    let op = art.join("cross_arm_pricing.json");
    std::fs::write(&op, text.clone() + "\n").expect("write pricing");
    println!("cross_arm_pricing.json sha256 {}", sha256_hex(text.as_bytes()));
    for r in &rows {
        println!(
            "{} {:?} p={} verified={} total_bitops={} per_rel={}",
            r["arm"],
            r["cell"],
            r["p"],
            r["verified"],
            r["total_bitops"],
            r["bitops_per_verified_relation"],
        );
    }
}

fn glob_emit(dir: &Path) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .expect("read arm2_runs")
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .filter(|p| {
            p.file_name()
                .map(|n| n.to_string_lossy().starts_with("emit_") && n.to_string_lossy().ends_with(".json"))
                .unwrap_or(false)
        })
        .collect();
    v.sort();
    v
}
