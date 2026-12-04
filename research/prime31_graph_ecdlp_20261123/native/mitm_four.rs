//! Generic signed four-sum source for a same-curve graph consumer control.
//! Pair enumeration is charged and cannot support an algebraic speed claim.

use prime31_algebraic_ic::{Arithmetic, Point, PRIME31};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

#[path = "../../prime31_four_summand_20261122/native/b677_fixture.rs"]
mod b677_fixture;
use b677_fixture::Hybrid677;

const Q: Point = Some((976_979_610, 1_228_979_761));
const FB: usize = 509;
const LP: usize = 168;
const TARGET: usize = FB + LP;
const RHS: usize = TARGET + 1;
const WIDTH: usize = RHS + 1;
const ANALYSIS_TARGET_COLUMN: u64 = u32::MAX as u64;
const K_VALUES: [usize; 4] = [42, 84, 126, 168];

#[derive(Clone, Copy)]
struct Pair {
    sum: Point,
    i: u16,
    j: u16,
    si: i8,
    sj: i8,
}

struct DecisionLedger {
    digest: Sha256,
    probes: u64,
    no_complement_match: u64,
    overlapping_support: u64,
    duplicate_relation: u64,
    accepted_relation: u64,
}

impl DecisionLedger {
    fn new() -> Self {
        let mut digest = Sha256::new();
        digest.update(b"ic-natural-cycle-probe/v1\0");
        Self {
            digest,
            probes: 0,
            no_complement_match: 0,
            overlapping_support: 0,
            duplicate_relation: 0,
            accepted_relation: 0,
        }
    }

    fn pair(&mut self, pair: Pair) {
        self.digest.update(pair.i.to_be_bytes());
        self.digest.update(pair.j.to_be_bytes());
        self.digest.update(pair.si.to_be_bytes());
        self.digest.update(pair.sj.to_be_bytes());
    }

    fn no_match(&mut self, label: usize, left: Pair) {
        self.probes += 1;
        self.no_complement_match += 1;
        self.digest.update([0]);
        self.digest.update((label as u32).to_be_bytes());
        self.pair(left);
    }

    fn matched(
        &mut self,
        label: usize,
        left: Pair,
        right: Pair,
        class: u8,
        terms: Option<&[(u16, i8)]>,
    ) {
        debug_assert!((1..=3).contains(&class));
        self.digest.update([class]);
        self.digest.update((label as u32).to_be_bytes());
        self.pair(left);
        self.pair(right);
        match class {
            1 => self.overlapping_support += 1,
            2 => self.duplicate_relation += 1,
            3 => self.accepted_relation += 1,
            _ => unreachable!(),
        }
        if let Some(terms) = terms {
            self.digest.update([terms.len() as u8]);
            for &(index, sign) in terms {
                self.digest.update(index.to_be_bytes());
                self.digest.update(sign.to_be_bytes());
            }
        } else {
            self.digest.update([0]);
        }
    }

    fn finish(self) -> serde_json::Value {
        json!({
            "schema": "ic-natural-cycle-probe-ledger/v1",
            "encoding": "tag || query_u32_be || left_pair || right_pair_or_empty || canonical_terms_or_empty",
            "sha256": format!("{:x}", self.digest.finalize()),
            "left_probes": self.probes,
            "no_complement_match": self.no_complement_match,
            "overlapping_support": self.overlapping_support,
            "duplicate_relation": self.duplicate_relation,
            "accepted_relation": self.accepted_relation,
        })
    }
}

fn mod_mul(x: u64, y: u64) -> u64 {
    ((x as u128 * y as u128) % PRIME31.n as u128) as u64
}

fn mod_sub(x: u64, y: u64) -> u64 {
    (x + PRIME31.n - y) % PRIME31.n
}

fn mod_inverse(mut x: u64) -> u64 {
    assert_ne!(x, 0);
    let mut result = 1;
    let mut exponent = PRIME31.n - 2;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mod_mul(result, x);
        }
        x = mod_mul(x, x);
        exponent >>= 1;
    }
    result
}

struct GraphRank {
    lp_pivots: Vec<Option<Vec<u64>>>,
    fb_pivots: Vec<Option<Vec<u64>>>,
    lp_rank: usize,
    fb_rank: usize,
    projected_rows: usize,
}

impl GraphRank {
    fn new() -> Self {
        Self {
            lp_pivots: vec![None; LP],
            fb_pivots: vec![None; FB + 1],
            lp_rank: 0,
            fb_rank: 0,
            projected_rows: 0,
        }
    }

    fn eliminate(row: &mut [u64], pivot: &[u64], coefficient: u64) {
        for col in 0..WIDTH {
            if pivot[col] != 0 {
                row[col] = mod_sub(row[col], mod_mul(coefficient, pivot[col]));
            }
        }
    }

    fn normalize(row: &mut [u64], coefficient: u64) {
        let inverse = mod_inverse(coefficient);
        for value in row {
            if *value != 0 {
                *value = mod_mul(*value, inverse);
            }
        }
    }

    fn add(&mut self, mut row: Vec<u64>) {
        assert_eq!(row.len(), WIDTH);
        for at in 0..LP {
            let col = FB + at;
            let coefficient = row[col];
            if coefficient == 0 {
                continue;
            }
            if let Some(pivot) = &self.lp_pivots[at] {
                Self::eliminate(&mut row, pivot, coefficient);
            } else {
                Self::normalize(&mut row, coefficient);
                self.lp_pivots[at] = Some(row);
                self.lp_rank += 1;
                return;
            }
        }
        self.projected_rows += 1;
        for col in 0..=TARGET {
            if (FB..TARGET).contains(&col) {
                assert_eq!(row[col], 0);
                continue;
            }
            let coefficient = row[col];
            if coefficient == 0 {
                continue;
            }
            let at = if col == TARGET { FB } else { col };
            if let Some(pivot) = &self.fb_pivots[at] {
                Self::eliminate(&mut row, pivot, coefficient);
            } else {
                Self::normalize(&mut row, coefficient);
                self.fb_pivots[at] = Some(row);
                self.fb_rank += 1;
                return;
            }
        }
        assert_eq!(row[RHS], 0, "replayed relations cannot contradict");
    }

    fn target_scalar(&self) -> Option<u64> {
        self.fb_pivots[FB].as_ref().map(|row| row[RHS])
    }
}

fn next_word(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn dickson1024(mut x: u64) -> u64 {
    for _ in 0..10 {
        x = ((x as u128 * x as u128) % PRIME31.p as u128) as u64;
        x = (x + PRIME31.p - 2) % PRIME31.p;
    }
    x
}

fn main() {
    let cold = Instant::now();
    let fixture = Hybrid677::build().expect("frozen public B677 support");
    let fixture_ms = cold.elapsed().as_millis();
    let points = fixture.points();
    let base: Vec<_> = points
        .iter()
        .map(|(x, _)| dickson1024(*x) == fixture.terminal())
        .collect();
    assert_eq!(base.iter().filter(|&&flag| flag).count(), 509);
    assert_eq!(points.len(), 677);
    let original_lp_indices: Vec<_> = base
        .iter()
        .enumerate()
        .filter_map(|(index, &is_base)| (!is_base).then_some(index))
        .collect();
    assert_eq!(original_lp_indices.len(), LP);
    let mut ar = Arithmetic::default();
    assert!(ar.on_curve(PRIME31, Q));
    let signed: Vec<[Point; 2]> = points
        .iter()
        .map(|&point| [Some(point), ar.neg(PRIME31, Some(point))])
        .collect();
    let table_start = Instant::now();
    let mut pairs = Vec::with_capacity(4 * points.len() * (points.len() - 1) / 2);
    let mut index: HashMap<Point, Vec<usize>> = HashMap::with_capacity(pairs.capacity());
    for i in 0..points.len() {
        for j in i + 1..points.len() {
            for si in 0..2 {
                for sj in 0..2 {
                    let sum = ar.add(PRIME31, signed[i][si], signed[j][sj]);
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
    let table_ms = table_start.elapsed().as_millis();
    let mut columns = vec![usize::MAX; points.len()];
    let mut fb_next = 0;
    let mut lp_next = FB;
    for (i, &is_base) in base.iter().enumerate() {
        if is_base {
            columns[i] = fb_next;
            fb_next += 1;
        } else {
            columns[i] = lp_next;
            lp_next += 1;
        }
    }
    assert_eq!((fb_next, lp_next), (FB, TARGET));
    let args: Vec<_> = std::env::args().collect();
    let max_queries = args
        .get(1)
        .and_then(|value| value.parse::<usize>().ok())
        .unwrap_or(40);
    assert!((1..=128).contains(&max_queries));
    let (capture_mode, initial_seed) = match args.get(2..).unwrap_or_default() {
        [] => (false, 0x7033_315f_6d34_0101u64),
        [flag, seed] if flag == "--capture" => (
            true,
            u64::from_str_radix(seed.strip_prefix("0x").unwrap_or(seed), 16)
                .expect("hex capture seed"),
        ),
        _ => panic!("expected [max_queries] [--capture <hex seed>]"),
    };
    let mut seed = initial_seed;
    let mut rank = GraphRank::new();
    let mut query_records = Vec::new();
    let mut all_rows = Vec::new();
    let mut nested_panel_rows: Vec<Vec<serde_json::Value>> =
        K_VALUES.iter().map(|_| Vec::new()).collect();
    let mut total_probe_additions = 0u64;
    let mut all_classes = [0usize; 5];
    let mut recovered = None;
    let mut recovery_query = None;
    for label in 0..max_queries {
        let a = next_word(&mut seed) % PRIME31.n;
        let b = next_word(&mut seed) % PRIME31.n;
        let ag = ar.scalar(PRIME31, a, Some(PRIME31.g));
        let bq = ar.scalar(PRIME31, b, Q);
        let r = ar.add(PRIME31, ag, bq);
        assert!(r.is_some());
        let query_start = Instant::now();
        let mut unique = HashSet::<Vec<(u16, i8)>>::new();
        let mut decision_ledger = capture_mode.then(DecisionLedger::new);
        for left in &pairs {
            let neg_left = ar.neg(PRIME31, left.sum);
            let complement = ar.add(PRIME31, r, neg_left);
            total_probe_additions += 1;
            let Some(matches) = index.get(&complement) else {
                if let Some(ledger) = &mut decision_ledger {
                    ledger.no_match(label, *left);
                }
                continue;
            };
            if let Some(ledger) = &mut decision_ledger {
                ledger.probes += 1;
            }
            for &right_id in matches {
                let right = pairs[right_id];
                if left.i == right.i || left.i == right.j || left.j == right.i || left.j == right.j
                {
                    if let Some(ledger) = &mut decision_ledger {
                        ledger.matched(label, *left, right, 1, None);
                    }
                    continue;
                }
                let mut terms = vec![
                    (left.i, left.si),
                    (left.j, left.sj),
                    (right.i, right.si),
                    (right.j, right.sj),
                ];
                terms.sort_unstable_by_key(|term| term.0);
                let inserted = unique.insert(terms.clone());
                if let Some(ledger) = &mut decision_ledger {
                    ledger.matched(
                        label,
                        *left,
                        right,
                        if inserted { 3 } else { 2 },
                        Some(&terms),
                    );
                }
            }
        }
        let source_ms = query_start.elapsed().as_millis();
        let mut relations: Vec<_> = unique.into_iter().collect();
        relations.sort();
        let graph_start = Instant::now();
        let mut classes = [0usize; 5];
        for terms in &relations {
            let source_id = all_rows.len();
            let mut sum = None;
            let mut base_terms = 0;
            let mut row = vec![0u64; WIDTH];
            for &(i, sign) in terms {
                let i = i as usize;
                base_terms += usize::from(base[i]);
                let point = if sign == 1 {
                    signed[i][0]
                } else {
                    signed[i][1]
                };
                sum = ar.add(PRIME31, sum, point);
                row[columns[i]] = if sign == 1 { 1 } else { PRIME31.n - 1 };
            }
            assert_eq!(sum, r, "every emitted equation must replay");
            classes[base_terms] += 1;
            all_rows.push(json!({"label": label, "terms": terms}));
            for (panel, &k) in nested_panel_rows.iter_mut().zip(&K_VALUES) {
                let selected_lp = &original_lp_indices[..k];
                let mut large = Vec::new();
                let mut small = Vec::new();
                for &(index, sign) in terms {
                    let coefficient = if sign == 1 { 1 } else { PRIME31.n - 1 };
                    let encoded = json!([index, coefficient]);
                    if selected_lp.binary_search(&(index as usize)).is_ok() {
                        large.push(encoded);
                    } else {
                        small.push(encoded);
                    }
                }
                if large.len() <= 2 {
                    small.push(json!([ANALYSIS_TARGET_COLUMN, mod_sub(0, b)]));
                    panel.push(json!({
                        "id": source_id,
                        "query_label": label,
                        "large": large,
                        "small": small,
                        "rhs": a,
                    }));
                }
            }
            if base_terms >= 2 {
                row[TARGET] = mod_sub(0, b);
                row[RHS] = a;
                rank.add(row);
            }
        }
        let graph_ms = graph_start.elapsed().as_millis();
        for k in 0..5 {
            all_classes[k] += classes[k];
        }
        query_records.push(json!({
            "label": label,
            "a": a,
            "b": b,
            "query": r,
            "classes_by_base_terms": classes,
            "source_ms": source_ms,
            "graph_and_replay_ms": graph_ms,
            "lp_rank": rank.lp_rank,
            "projected_rows": rank.projected_rows,
            "factor_base_target_rank": rank.fb_rank,
            "probe_ledger": decision_ledger.map(DecisionLedger::finish),
        }));
        eprintln!(
            "query {label}: relations={} lp_rank={} projected={} fb_rank={} source_ms={source_ms}",
            relations.len(),
            rank.lp_rank,
            rank.projected_rows,
            rank.fb_rank
        );
        if let Some(d) = rank.target_scalar() {
            assert_eq!(ar.scalar(PRIME31, d, Some(PRIME31.g)), Q);
            if recovered.is_none() {
                recovered = Some(d);
                recovery_query = Some(label);
            }
            if !capture_mode {
                break;
            }
        }
    }
    let nested_k_panels: Vec<_> = K_VALUES
        .iter()
        .copied()
        .zip(nested_panel_rows)
        .map(|(k, rows)| {
            json!({
                "k": k,
                "lp_indices": &original_lp_indices[..k],
                "admitted_rows": rows,
            })
        })
        .collect();
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "scope": "single-target generic four-sum graph-control; pair enumeration fully charged",
            "curve": PRIME31,
            "public_target": Q,
            "seed": format!("0x{initial_seed:016x}"),
            "capture_fixed_terminal": capture_mode,
            "configured_query_count": max_queries,
            "executed_query_count": query_records.len(),
            "fixture_certificate": fixture.certificate(),
            "base_size": FB,
            "lp_pool_size": LP,
            "pair_entries": pairs.len(),
            "distinct_pair_sums": index.len(),
            "probe_additions": total_probe_additions,
            "classes_by_base_terms": all_classes,
            "queries": query_records,
            "relation_rows": all_rows,
            "nested_k_panels": nested_k_panels,
            "lp_rank": rank.lp_rank,
            "projected_rows": rank.projected_rows,
            "factor_base_target_rank": rank.fb_rank,
            "recovered_scalar": recovered,
            "recovered_scalar_replay": recovered.is_some(),
            "first_recovery_query": recovery_query,
            "fixture_ms": fixture_ms,
            "fixture_work": fixture.counts(),
            "table_ms": table_ms,
            "cold_wall_ms": cold.elapsed().as_millis(),
            "charged_group_work": ar.counts,
            "total_group_additions": fixture.counts().group_additions + ar.counts.group_additions,
        }))
        .unwrap()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pair(i: u16, j: u16, si: i8, sj: i8) -> Pair {
        Pair {
            sum: None,
            i,
            j,
            si,
            sj,
        }
    }

    #[test]
    fn splitmix_schedule_is_frozen() {
        let mut seed = 0x7033_315f_6d34_0101;
        assert_eq!(next_word(&mut seed), 0xdb92_48fe_240d_2111);
        assert_eq!(next_word(&mut seed), 0xef9a_3978_4900_b1e3);
        assert_eq!(next_word(&mut seed), 0x5ed5_9792_e2d6_32d2);
        assert_eq!(next_word(&mut seed), 0x71c0_65c9_16e0_632b);
    }

    #[test]
    fn decision_ledger_binds_order_classes_and_terms() {
        let left = pair(1, 4, 1, -1);
        let right = pair(2, 7, -1, 1);
        let terms = [(1, 1), (2, -1), (4, -1), (7, 1)];
        let mut first = DecisionLedger::new();
        first.no_match(3, left);
        first.probes += 1;
        first.matched(3, left, right, 1, None);
        first.matched(3, left, right, 2, Some(&terms));
        first.matched(3, left, right, 3, Some(&terms));
        let first = first.finish();
        assert_eq!(first["left_probes"], 2);
        assert_eq!(first["no_complement_match"], 1);
        assert_eq!(first["overlapping_support"], 1);
        assert_eq!(first["duplicate_relation"], 1);
        assert_eq!(first["accepted_relation"], 1);

        let mut reordered = DecisionLedger::new();
        reordered.no_match(3, left);
        reordered.probes += 1;
        reordered.matched(3, left, right, 1, None);
        reordered.matched(3, left, right, 3, Some(&terms));
        reordered.matched(3, left, right, 2, Some(&terms));
        let reordered = reordered.finish();
        assert_ne!(first["sha256"], reordered["sha256"]);
    }
}
