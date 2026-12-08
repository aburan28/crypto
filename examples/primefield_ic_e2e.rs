//! Complete, coordinate-input four-summand index calculus over small prime fields.
//!
//! The projection emits x-only witnesses. Every signed lift is checked against
//! R = aG + bQ before its row enters large-prime-first elimination. The known
//! scalar is never an input to this executable. A separate Python program
//! independently replays the JSONL transcript.
//!
//! Usage: primefield_ic_e2e <fixture.json> <first|multi:K|all> <transcript.jsonl>

use crypto_lib::cryptanalysis::pkm_smooth_tower::{Curve, Pt};
use crypto_lib::cryptanalysis::semaev_projection::{FourSumWitness, PairProjection, QueryStats};
use serde::Deserialize;
use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

#[derive(Deserialize)]
struct Fixture {
    schema: String,
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    generator: [u64; 2],
    target: [u64; 2],
    points_csv: String,
    query_seed_hex: String,
    max_queries: u64,
    wall_cap_ms: u64,
}

#[derive(Clone, Copy)]
enum Arm {
    First,
    Multi(usize),
    All,
}

impl Arm {
    fn parse(s: &str) -> Self {
        if s == "first" {
            return Self::First;
        }
        if s == "all" {
            return Self::All;
        }
        if let Some(k) = s.strip_prefix("multi:") {
            let k: usize = k.parse().expect("multi:K requires integer K");
            assert!(k > 0, "multi:K requires K > 0");
            return Self::Multi(k);
        }
        panic!("arm must be first, multi:K, or all")
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3;
    while d <= n / d {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

fn mod_mul(x: u64, y: u64, n: u64) -> u64 {
    ((x as u128 * y as u128) % n as u128) as u64
}

fn mod_sub(x: u64, y: u64, n: u64) -> u64 {
    if x >= y {
        x - y
    } else {
        n - (y - x)
    }
}

fn mod_inverse(mut x: u64, n: u64) -> u64 {
    let (mut result, mut power) = (1, n - 2);
    while power != 0 {
        if power & 1 != 0 {
            result = mod_mul(result, x, n);
        }
        x = mod_mul(x, x, n);
        power >>= 1;
    }
    result
}

struct GraphRank {
    fb: Vec<Option<Vec<u64>>>,
    lp: Vec<Option<Vec<u64>>>,
    fb_rank: usize,
    lp_rank: usize,
    fb_len: usize,
    lp_len: usize,
    n: u64,
}

impl GraphRank {
    fn new(fb_len: usize, lp_len: usize, n: u64) -> Self {
        Self {
            fb: vec![None; fb_len + 1],
            lp: vec![None; lp_len],
            fb_rank: 0,
            lp_rank: 0,
            fb_len,
            lp_len,
            n,
        }
    }

    fn width(&self) -> usize {
        self.fb_len + self.lp_len + 2
    }

    fn target_col(&self) -> usize {
        self.fb_len + self.lp_len
    }

    fn elim(&self, row: &mut [u64], pivot: &[u64], coefficient: u64) {
        for (entry, &p) in row.iter_mut().zip(pivot) {
            *entry = mod_sub(*entry, mod_mul(coefficient, p, self.n), self.n);
        }
    }

    fn norm(&self, row: &mut [u64], coefficient: u64) {
        let inverse = mod_inverse(coefficient, self.n);
        for entry in row {
            *entry = mod_mul(*entry, inverse, self.n);
        }
    }

    fn add(&mut self, mut row: Vec<u64>) -> bool {
        assert_eq!(row.len(), self.width());
        for at in 0..self.lp_len {
            let col = self.fb_len + at;
            let coefficient = row[col];
            if coefficient == 0 {
                continue;
            }
            if let Some(pivot) = &self.lp[at] {
                self.elim(&mut row, pivot, coefficient);
            } else {
                self.norm(&mut row, coefficient);
                self.lp[at] = Some(row);
                self.lp_rank += 1;
                return true;
            }
        }
        for at in 0..=self.fb_len {
            let col = if at == self.fb_len {
                self.target_col()
            } else {
                at
            };
            let coefficient = row[col];
            if coefficient == 0 {
                continue;
            }
            if let Some(pivot) = &self.fb[at] {
                self.elim(&mut row, pivot, coefficient);
            } else {
                self.norm(&mut row, coefficient);
                self.fb[at] = Some(row);
                self.fb_rank += 1;
                return true;
            }
        }
        assert_eq!(row[self.width() - 1], 0, "replayed rows contradict");
        false
    }

    fn target_log(&self) -> Option<u64> {
        self.fb[self.fb_len]
            .as_ref()
            .map(|row| row[self.width() - 1])
    }
}

fn next_word(seed: &mut u64) -> u64 {
    *seed = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *seed;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn point_is_valid(curve: &Curve, point: (u64, u64), order: u64) -> bool {
    point.0 < curve.p
        && point.1 < curve.p
        && mod_mul(point.1, point.1, curve.p) == curve.rhs(point.0)
        && curve.mul(order, Some(point)).is_none()
}

fn read_points(path: &Path, curve: &Curve, order: u64) -> (Vec<(u64, u64)>, Vec<bool>, String) {
    let bytes = std::fs::read(path).expect("read points CSV");
    let digest = format!("{:x}", Sha256::digest(&bytes));
    let body = std::str::from_utf8(&bytes).expect("CSV UTF-8");
    let mut points = Vec::new();
    let mut is_fb = Vec::new();
    let mut xs = HashSet::new();
    for line in body.lines().filter(|line| !line.trim().is_empty()) {
        let fields: Vec<&str> = line.split(',').collect();
        assert_eq!(fields.len(), 3, "CSV row requires x,y,fb|lp");
        let point = (
            fields[0].parse::<u64>().expect("point x"),
            fields[1].parse::<u64>().expect("point y"),
        );
        assert!(
            point_is_valid(curve, point, order),
            "invalid subgroup point"
        );
        assert!(xs.insert(point.0), "duplicate point abscissa");
        let fb = match fields[2] {
            "fb" => true,
            "lp" => false,
            _ => panic!("point role must be fb or lp"),
        };
        points.push(point);
        is_fb.push(fb);
    }
    assert!(is_fb.iter().any(|&fb| fb), "empty factor base");
    (points, is_fb, digest)
}

fn signed_lifts(
    curve: &Curve,
    points: &[(u64, u64)],
    index: &HashMap<u64, usize>,
    witness: FourSumWitness,
    target: Pt,
) -> Vec<Vec<(usize, i64)>> {
    let idx: [usize; 4] = witness
        .x
        .map(|x| *index.get(&x).expect("witness x in support"));
    let mut lifts = HashSet::new();
    for mask in 0..16u32 {
        let mut sum: Pt = None;
        let mut coefficients: HashMap<usize, i64> = HashMap::new();
        for (k, &i) in idx.iter().enumerate() {
            let sign = if mask >> k & 1 == 1 { -1 } else { 1 };
            let point = Some(points[i]);
            sum = curve.add(sum, if sign > 0 { point } else { curve.neg(point) });
            *coefficients.entry(i).or_default() += sign;
        }
        if sum == target {
            let mut terms: Vec<(usize, i64)> = coefficients
                .into_iter()
                .filter(|&(_, coefficient)| coefficient != 0)
                .collect();
            terms.sort_unstable();
            lifts.insert(terms);
        }
    }
    let mut lifts: Vec<_> = lifts.into_iter().collect();
    lifts.sort_unstable();
    lifts
}

fn replay(curve: &Curve, points: &[(u64, u64)], terms: &[(usize, i64)]) -> Pt {
    let mut sum: Pt = None;
    for &(i, coefficient) in terms {
        let point = Some(points[i]);
        for _ in 0..coefficient.unsigned_abs() {
            sum = curve.add(
                sum,
                if coefficient > 0 {
                    point
                } else {
                    curve.neg(point)
                },
            );
        }
    }
    sum
}

fn main() {
    let mut args = std::env::args().skip(1);
    let fixture_path = args.next().expect("fixture.json path");
    let arm_name = args.next().expect("first|multi:K|all arm");
    let transcript_path = args.next().expect("transcript.jsonl path");
    assert!(args.next().is_none(), "unexpected argument");
    let arm = Arm::parse(&arm_name);
    let cold = Instant::now();
    let fixture_bytes = std::fs::read(&fixture_path).expect("read fixture");
    let fixture_sha256 = format!("{:x}", Sha256::digest(&fixture_bytes));
    let fixture: Fixture = serde_json::from_slice(&fixture_bytes).expect("fixture JSON");
    assert_eq!(fixture.schema, "primefield-ic-e2e/v1");
    assert!(fixture.p <= u32::MAX as u64, "u32-sized prime fields only");
    assert!(is_prime(fixture.p) && is_prime(fixture.order));
    assert!(fixture.a < fixture.p && fixture.b < fixture.p);
    let discriminant = (4 * mod_mul(
        mod_mul(fixture.a, fixture.a, fixture.p),
        fixture.a,
        fixture.p,
    ) + 27 * mod_mul(fixture.b, fixture.b, fixture.p))
        % fixture.p;
    assert_ne!(discriminant, 0, "singular curve");
    let curve = Curve {
        p: fixture.p,
        a: fixture.a,
        b: fixture.b,
    };
    let g = (fixture.generator[0], fixture.generator[1]);
    let q = (fixture.target[0], fixture.target[1]);
    assert!(
        point_is_valid(&curve, g, fixture.order),
        "invalid generator"
    );
    assert!(point_is_valid(&curve, q, fixture.order), "invalid target");
    let csv_path = Path::new(&fixture_path)
        .parent()
        .unwrap_or_else(|| Path::new("."))
        .join(&fixture.points_csv);
    let (points, is_fb, points_sha256) = read_points(&csv_path, &curve, fixture.order);
    let fb_len = is_fb.iter().filter(|&&fb| fb).count();
    let lp_len = points.len() - fb_len;
    let index: HashMap<u64, usize> = points
        .iter()
        .enumerate()
        .map(|(i, point)| (point.0, i))
        .collect();
    let mut column = vec![0usize; points.len()];
    let (mut fb_col, mut lp_col) = (0, fb_len);
    for (i, &fb) in is_fb.iter().enumerate() {
        if fb {
            column[i] = fb_col;
            fb_col += 1;
        } else {
            column[i] = lp_col;
            lp_col += 1;
        }
    }
    let xs: Vec<_> = points.iter().map(|point| point.0).collect();
    let projection = PairProjection::build(curve, &xs).expect("build projection");
    let build_ms = cold.elapsed().as_secs_f64() * 1e3;
    let output = File::create(&transcript_path).expect("create transcript");
    let mut transcript = BufWriter::new(output);
    let mut rank = GraphRank::new(fb_len, lp_len, fixture.order);
    let mut seed = u64::from_str_radix(fixture.query_seed_hex.trim_start_matches("0x"), 16)
        .expect("query_seed_hex");
    let mut seen: HashSet<(u64, u64, Vec<(usize, i64)>)> = HashSet::new();
    let mut stream = std::collections::hash_map::DefaultHasher::new();
    let (mut queries, mut emitted, mut replayed, mut unliftable, mut duplicates) =
        (0u64, 0u64, 0u64, 0u64, 0u64);
    let (mut lp_only, mut useful, mut admitted, mut scanned, mut compatible) =
        (0u64, 0u64, 0u64, 0u64, 0u64);
    let mut recovered = None;
    while queries < fixture.max_queries
        && cold.elapsed().as_secs_f64() * 1e3 < fixture.wall_cap_ms as f64
    {
        let a = next_word(&mut seed) % fixture.order;
        let b = next_word(&mut seed) % fixture.order;
        let r = curve.add(curve.mul(a, Some(g)), curve.mul(b, Some(q)));
        queries += 1;
        let Some(r) = r else { continue };
        let mut process_witness = |witness: FourSumWitness| -> bool {
            emitted += 1;
            let lifts = signed_lifts(&curve, &points, &index, witness, Some(r));
            if lifts.is_empty() {
                unliftable += 1;
            }
            for terms in lifts {
                assert_eq!(replay(&curve, &points, &terms), Some(r));
                replayed += 1;
                if !seen.insert((a, b, terms.clone())) {
                    duplicates += 1;
                    continue;
                }
                if terms.iter().filter(|&&(i, _)| is_fb[i]).count() < 2 {
                    lp_only += 1;
                    continue;
                }
                let mut row = vec![0u64; rank.width()];
                for &(i, coefficient) in &terms {
                    row[column[i]] = if coefficient >= 0 {
                        coefficient as u64 % fixture.order
                    } else {
                        mod_sub(0, coefficient.unsigned_abs() % fixture.order, fixture.order)
                    };
                }
                row[rank.target_col()] = mod_sub(0, b, fixture.order);
                row[rank.width() - 1] = a;
                let raised_rank = rank.add(row);
                if raised_rank {
                    useful += 1;
                }
                admitted += 1;
                (a, b, &terms).hash(&mut stream);
                writeln!(
                    transcript,
                    "{}",
                    json!({"query_index":queries,"a":a,"b":b,"r":[r.0,r.1],"terms":terms,"raised_rank":raised_rank})
                )
                .expect("write transcript");
                if let Some(d) = rank.target_log() {
                    assert_eq!(curve.mul(d, Some(g)), Some(q), "wrong recovered scalar");
                    recovered = Some(d);
                    return false;
                }
            }
            true
        };
        let stats: QueryStats = match arm {
            Arm::First => {
                let (witness, stats) = projection.decompose_four(r.0);
                if let Some(witness) = witness {
                    process_witness(witness);
                }
                stats
            }
            Arm::Multi(limit) => {
                let mut width = 0;
                projection
                    .decompose_four_visit(r.0, |witness| {
                        width += 1;
                        process_witness(witness) && width < limit
                    })
                    .expect("multi-witness projection")
            }
            Arm::All => projection
                .decompose_four_visit(r.0, &mut process_witness)
                .expect("all-witness projection"),
        };
        // ends the visitor closure's borrows before the counters are read again
        #[allow(clippy::drop_non_drop)]
        drop(process_witness);
        scanned += stats.quadratics;
        compatible += stats.compatible_keys;
        if recovered.is_some() {
            break;
        }
    }
    transcript.flush().expect("flush transcript");
    let transcript_sha256 = format!(
        "{:x}",
        Sha256::digest(std::fs::read(&transcript_path).expect("read transcript"))
    );
    let cold_ms = cold.elapsed().as_secs_f64() * 1e3;
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema":"primefield-ic-e2e/result-v1",
            "fixture_sha256":fixture_sha256,
            "points_sha256":points_sha256,
            "arm":arm_name,
            "p":fixture.p,
            "order":fixture.order,
            "factor_base":fb_len,
            "large_primes":lp_len,
            "projection_roots":projection.finite_support(),
            "build_ms":build_ms,
            "queries":queries,
            "witnesses_emitted":emitted,
            "signed_lifts_replayed":replayed,
            "unliftable_witnesses":unliftable,
            "duplicate_relations":duplicates,
            "lp_only_relations_skipped":lp_only,
            "distinct_relations":seen.len(),
            "admitted_relations":admitted,
            "root_entries_scanned":scanned,
            "compatible_roots_visited":compatible,
            "useful_rows":useful,
            "lp_rank":rank.lp_rank,
            "fb_rank":rank.fb_rank,
            "recovered_scalar":recovered,
            "relation_stream_digest":format!("{:016x}",stream.finish()),
            "cold_ms":cold_ms,
            "transcript":transcript_path,
            "transcript_sha256":transcript_sha256,
        }))
        .unwrap()
    );
}
