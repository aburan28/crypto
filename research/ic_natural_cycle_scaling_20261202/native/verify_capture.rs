//! Independent source-order regeneration of the fixed-terminal probe ledger.

use prime31_algebraic_ic::{Arithmetic, Point, PRIME31};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;

#[path = "../../prime31_four_summand_20261122/native/b677_fixture.rs"]
mod b677_fixture;
use b677_fixture::Hybrid677;

#[derive(Clone, Copy)]
struct Pair {
    sum: Point,
    i: u16,
    j: u16,
    si: i8,
    sj: i8,
}

fn next_word(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

fn hash_pair(hash: &mut Sha256, pair: Pair) {
    hash.update(pair.i.to_be_bytes());
    hash.update(pair.j.to_be_bytes());
    hash.update(pair.si.to_be_bytes());
    hash.update(pair.sj.to_be_bytes());
}

fn hash_no_match(hash: &mut Sha256, label: usize, left: Pair) {
    hash.update([0]);
    hash.update((label as u32).to_be_bytes());
    hash_pair(hash, left);
}

fn hash_match(
    hash: &mut Sha256,
    tag: u8,
    label: usize,
    left: Pair,
    right: Pair,
    terms: Option<&[(u16, i8)]>,
) {
    hash.update([tag]);
    hash.update((label as u32).to_be_bytes());
    hash_pair(hash, left);
    hash_pair(hash, right);
    match terms {
        Some(terms) => {
            hash.update([terms.len() as u8]);
            for &(index, sign) in terms {
                hash.update(index.to_be_bytes());
                hash.update(sign.to_be_bytes());
            }
        }
        None => hash.update([0]),
    }
}

fn terms(value: &Value) -> Result<Vec<(u16, i8)>, String> {
    value
        .as_array()
        .ok_or_else(|| "terms are not an array".to_string())?
        .iter()
        .map(|term| {
            let pair = term
                .as_array()
                .filter(|pair| pair.len() == 2)
                .ok_or("term is not a pair")?;
            let index = pair[0].as_u64().ok_or("term index is not u64")?;
            let sign = pair[1].as_i64().ok_or("term sign is not i64")?;
            if index > u16::MAX as u64 || ![-1, 1].contains(&sign) {
                return Err("term is out of range".into());
            }
            Ok((index as u16, sign as i8))
        })
        .collect()
}

fn verify(path: &str) -> Result<Value, String> {
    let capture: Value =
        serde_json::from_slice(&fs::read(path).map_err(|error| error.to_string())?)
            .map_err(|error| error.to_string())?;
    if capture["capture_fixed_terminal"] != true
        || capture["configured_query_count"] != capture["executed_query_count"]
    {
        return Err("capture is not fixed-terminal complete".into());
    }
    let fixture = Hybrid677::build()?;
    let points = fixture.points();
    let mut arithmetic = Arithmetic::default();
    let signed: Vec<[Point; 2]> = points
        .iter()
        .map(|&point| [Some(point), arithmetic.neg(PRIME31, Some(point))])
        .collect();
    let mut pairs = Vec::with_capacity(4 * points.len() * (points.len() - 1) / 2);
    let mut index: BTreeMap<Point, Vec<usize>> = BTreeMap::new();
    for i in 0..points.len() {
        for j in i + 1..points.len() {
            for si in 0..2 {
                for sj in 0..2 {
                    let sum = arithmetic.add(PRIME31, signed[i][si], signed[j][sj]);
                    let at = pairs.len();
                    pairs.push(Pair {
                        sum,
                        i: i as u16,
                        j: j as u16,
                        si: if si == 0 { 1 } else { -1 },
                        sj: if sj == 0 { 1 } else { -1 },
                    });
                    index.entry(sum).or_default().push(at);
                }
            }
        }
    }
    if capture["pair_entries"].as_u64() != Some(pairs.len() as u64) {
        return Err("pair table size mismatch".into());
    }
    let seed_text = capture["seed"].as_str().ok_or("missing seed")?;
    let mut seed = u64::from_str_radix(seed_text.trim_start_matches("0x"), 16)
        .map_err(|error| error.to_string())?;
    let queries = capture["queries"]
        .as_array()
        .ok_or("queries are not an array")?;
    let raw_rows = capture["relation_rows"]
        .as_array()
        .ok_or("relation_rows are not an array")?;
    let mut retained_by_query: Vec<Vec<Vec<(u16, i8)>>> = vec![Vec::new(); queries.len()];
    for row in raw_rows {
        let label = row["label"].as_u64().ok_or("row label is not u64")? as usize;
        let bucket = retained_by_query
            .get_mut(label)
            .ok_or("row label exceeds query terminal")?;
        bucket.push(terms(&row["terms"])?);
    }
    let target: Point = Some((976_979_610, 1_228_979_761));
    let mut verified_relations = 0usize;
    for (label, query) in queries.iter().enumerate() {
        if query["label"].as_u64() != Some(label as u64) {
            return Err(format!("query {label} has wrong label"));
        }
        let a = next_word(&mut seed) % PRIME31.n;
        let b = next_word(&mut seed) % PRIME31.n;
        if query["a"].as_u64() != Some(a) || query["b"].as_u64() != Some(b) {
            return Err(format!("query {label} differs from seed schedule"));
        }
        let ag = arithmetic.scalar(PRIME31, a, Some(PRIME31.g));
        let bq = arithmetic.scalar(PRIME31, b, target);
        let point = arithmetic.add(PRIME31, ag, bq);
        if query["query"] != json!(point) {
            return Err(format!("query {label} point replay failed"));
        }

        let mut hash = Sha256::new();
        hash.update(b"ic-natural-cycle-probe/v1\0");
        let mut unique = BTreeSet::new();
        let mut no_complement = 0u64;
        let mut overlap = 0u64;
        let mut duplicate = 0u64;
        let mut accepted = 0u64;
        for &left in &pairs {
            let complement = arithmetic.add(PRIME31, point, arithmetic.neg(PRIME31, left.sum));
            let Some(matches) = index.get(&complement) else {
                no_complement += 1;
                hash_no_match(&mut hash, label, left);
                continue;
            };
            for &right_id in matches {
                let right = pairs[right_id];
                if left.i == right.i || left.i == right.j || left.j == right.i || left.j == right.j
                {
                    overlap += 1;
                    hash_match(&mut hash, 1, label, left, right, None);
                    continue;
                }
                let mut relation = vec![
                    (left.i, left.si),
                    (left.j, left.sj),
                    (right.i, right.si),
                    (right.j, right.sj),
                ];
                relation.sort_unstable_by_key(|term| term.0);
                let inserted = unique.insert(relation.clone());
                if inserted {
                    accepted += 1;
                } else {
                    duplicate += 1;
                }
                hash_match(
                    &mut hash,
                    if inserted { 3 } else { 2 },
                    label,
                    left,
                    right,
                    Some(&relation),
                );
            }
        }
        let ledger = &query["probe_ledger"];
        let expected = [
            ("left_probes", pairs.len() as u64),
            ("no_complement_match", no_complement),
            ("overlapping_support", overlap),
            ("duplicate_relation", duplicate),
            ("accepted_relation", accepted),
        ];
        for (field, value) in expected {
            if ledger[field].as_u64() != Some(value) {
                return Err(format!("query {label} ledger field {field} mismatch"));
            }
        }
        if ledger["sha256"].as_str() != Some(&format!("{:x}", hash.finalize())) {
            return Err(format!("query {label} decision digest mismatch"));
        }
        let regenerated: Vec<_> = unique.into_iter().collect();
        if regenerated != retained_by_query[label] {
            return Err(format!("query {label} retained relation stream mismatch"));
        }
        for relation in &regenerated {
            let mut sum = None;
            for &(index, sign) in relation {
                sum = arithmetic.add(
                    PRIME31,
                    sum,
                    signed[index as usize][usize::from(sign == -1)],
                );
            }
            if sum != point {
                return Err(format!(
                    "query {label} accepted relation fails group replay"
                ));
            }
        }
        verified_relations += regenerated.len();
    }
    Ok(json!({
        "schema": "ic-natural-cycle-capture-verification/v1",
        "status": "pass",
        "queries": queries.len(),
        "relations": verified_relations,
        "probe_ledgers_recomputed": queries.len(),
        "group_relations_replayed": verified_relations,
    }))
}

fn main() {
    let arguments: Vec<_> = env::args().collect();
    if arguments.len() != 2 {
        eprintln!("usage: natural-cycle-verify-capture <capture.json>");
        std::process::exit(2);
    }
    match verify(&arguments[1]) {
        Ok(receipt) => println!("{}", serde_json::to_string_pretty(&receipt).unwrap()),
        Err(error) => {
            eprintln!("capture verification refused: {error}");
            std::process::exit(1);
        }
    }
}
