//! Independent native replay for coordinate-input prime-field IC transcripts.
//!
//! This example deliberately does not import crypto_lib curve or rank code.
//! Usage: primefield_ic_verify <fixture.json> <transcript.jsonl> <result.json>

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::Path;

type Point = Option<(u64, u64)>;

fn field_mul(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}

fn field_pow(mut x: u64, mut exponent: u64, p: u64) -> u64 {
    let mut result = 1;
    while exponent > 0 {
        if exponent & 1 != 0 {
            result = field_mul(result, x, p);
        }
        x = field_mul(x, x, p);
        exponent >>= 1;
    }
    result
}

fn field_sub(x: u64, y: u64, p: u64) -> u64 {
    if x >= y {
        x - y
    } else {
        p - (y - x)
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut divisor = 3;
    while divisor <= n / divisor {
        if n.is_multiple_of(divisor) {
            return false;
        }
        divisor += 2;
    }
    true
}

#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
}

impl Curve {
    fn on_curve(self, point: (u64, u64)) -> bool {
        let (x, y) = point;
        x < self.p
            && y < self.p
            && field_mul(y, y, self.p)
                == (field_mul(field_mul(x, x, self.p), x, self.p)
                    + field_mul(self.a, x, self.p)
                    + self.b)
                    % self.p
    }

    fn neg(self, point: Point) -> Point {
        point.map(|(x, y)| (x, field_sub(0, y, self.p)))
    }

    fn add(self, left: Point, right: Point) -> Point {
        let (Some((x1, y1)), Some((x2, y2))) = (left, right) else {
            return left.or(right);
        };
        if x1 == x2 && (y1 + y2) % self.p == 0 {
            return None;
        }
        let slope = if x1 == x2 {
            field_mul(
                (3 * field_mul(x1, x1, self.p) + self.a) % self.p,
                field_pow((2 * y1) % self.p, self.p - 2, self.p),
                self.p,
            )
        } else {
            field_mul(
                field_sub(y2, y1, self.p),
                field_pow(field_sub(x2, x1, self.p), self.p - 2, self.p),
                self.p,
            )
        };
        let x3 = field_sub(
            field_sub(field_mul(slope, slope, self.p), x1, self.p),
            x2,
            self.p,
        );
        let y3 = field_sub(
            field_mul(slope, field_sub(x1, x3, self.p), self.p),
            y1,
            self.p,
        );
        Some((x3, y3))
    }

    fn mul(self, mut scalar: u64, point: Point) -> Point {
        let mut power = point;
        let mut result = None;
        while scalar > 0 {
            if scalar & 1 != 0 {
                result = self.add(result, power);
            }
            power = self.add(power, power);
            scalar >>= 1;
        }
        result
    }
}

fn number(value: &Value, key: &str) -> u64 {
    value[key]
        .as_u64()
        .unwrap_or_else(|| panic!("missing {key}"))
}

fn point(value: &Value) -> (u64, u64) {
    let pair = value.as_array().expect("point pair");
    assert_eq!(pair.len(), 2);
    (pair[0].as_u64().expect("x"), pair[1].as_u64().expect("y"))
}

fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn next_word(seed: &mut u64) -> u64 {
    *seed = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *seed;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

struct Rank {
    pivots: BTreeMap<usize, BTreeMap<usize, u64>>,
    fb: usize,
    lp: usize,
    n: u64,
    fb_rank: usize,
    lp_rank: usize,
}

impl Rank {
    fn target(&self) -> usize {
        self.fb + self.lp
    }

    fn rhs(&self) -> usize {
        self.target() + 1
    }

    fn add(&mut self, mut row: BTreeMap<usize, u64>) -> bool {
        let order = (self.fb..self.target())
            .chain(0..self.fb)
            .chain(std::iter::once(self.target()));
        for column in order {
            let coefficient = row.get(&column).copied().unwrap_or(0);
            if coefficient == 0 {
                continue;
            }
            if let Some(pivot) = self.pivots.get(&column) {
                for (&at, &value) in pivot {
                    let updated = field_sub(
                        row.get(&at).copied().unwrap_or(0),
                        field_mul(coefficient, value, self.n),
                        self.n,
                    );
                    if updated == 0 {
                        row.remove(&at);
                    } else {
                        row.insert(at, updated);
                    }
                }
            } else {
                let inverse = field_pow(coefficient, self.n - 2, self.n);
                for value in row.values_mut() {
                    *value = field_mul(*value, inverse, self.n);
                }
                self.pivots.insert(column, row);
                if column >= self.fb && column < self.target() {
                    self.lp_rank += 1;
                } else {
                    self.fb_rank += 1;
                }
                return true;
            }
        }
        assert_eq!(row.get(&self.rhs()).copied().unwrap_or(0), 0);
        false
    }

    fn target_log(&self) -> Option<u64> {
        self.pivots
            .get(&self.target())
            .map(|row| row.get(&self.rhs()).copied().unwrap_or(0))
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    assert_eq!(
        args.len(),
        3,
        "usage: primefield_ic_verify fixture transcript result"
    );
    let fixture_path = Path::new(&args[0]);
    let fixture_bytes = fs::read(fixture_path).expect("fixture bytes");
    let transcript_bytes = fs::read(&args[1]).expect("transcript bytes");
    let fixture: Value = serde_json::from_slice(&fixture_bytes).expect("fixture JSON");
    let result: Value =
        serde_json::from_slice(&fs::read(&args[2]).expect("result bytes")).expect("result JSON");
    assert_eq!(fixture["schema"], "primefield-ic-e2e/v1");
    assert_eq!(result["schema"], "primefield-ic-e2e/result-v1");
    assert_eq!(result["fixture_sha256"], digest(&fixture_bytes));
    assert_eq!(result["transcript_sha256"], digest(&transcript_bytes));
    let p = number(&fixture, "p");
    let n = number(&fixture, "order");
    assert!(p <= u32::MAX as u64 && is_prime(p) && is_prime(n));
    let curve = Curve {
        p,
        a: number(&fixture, "a"),
        b: number(&fixture, "b"),
    };
    assert!(curve.a < p && curve.b < p);
    assert_ne!(
        (4 * field_mul(field_mul(curve.a, curve.a, p), curve.a, p)
            + 27 * field_mul(curve.b, curve.b, p))
            % p,
        0,
    );
    let generator = point(&fixture["generator"]);
    let target = point(&fixture["target"]);
    assert!(curve.on_curve(generator) && curve.on_curve(target));
    assert_eq!(curve.mul(n, Some(generator)), None);
    assert_eq!(curve.mul(n, Some(target)), None);
    let csv_path = fixture_path
        .parent()
        .expect("fixture parent")
        .join(fixture["points_csv"].as_str().expect("points_csv"));
    let csv_bytes = fs::read(&csv_path).expect("points CSV");
    assert_eq!(result["points_sha256"], digest(&csv_bytes));
    let mut points = Vec::new();
    let mut roles = Vec::new();
    let mut abscissae = HashSet::new();
    for line in std::str::from_utf8(&csv_bytes)
        .expect("CSV UTF-8")
        .lines()
        .filter(|line| !line.is_empty())
    {
        let fields: Vec<_> = line.split(',').collect();
        assert_eq!(fields.len(), 3);
        let pnt = (
            fields[0].parse::<u64>().expect("x"),
            fields[1].parse::<u64>().expect("y"),
        );
        assert!(curve.on_curve(pnt));
        assert_eq!(curve.mul(n, Some(pnt)), None);
        assert!(abscissae.insert(pnt.0));
        let fb = match fields[2] {
            "fb" => true,
            "lp" => false,
            _ => panic!("unknown point role"),
        };
        points.push(pnt);
        roles.push(fb);
    }
    let fb = roles.iter().filter(|&&role| role).count();
    let lp = roles.len() - fb;
    assert_eq!(number(&result, "factor_base"), fb as u64);
    assert_eq!(number(&result, "large_primes"), lp as u64);
    let mut columns = Vec::with_capacity(points.len());
    let (mut fb_col, mut lp_col) = (0, fb);
    for &is_fb in &roles {
        if is_fb {
            columns.push(fb_col);
            fb_col += 1;
        } else {
            columns.push(lp_col);
            lp_col += 1;
        }
    }
    let mut rank = Rank {
        pivots: BTreeMap::new(),
        fb,
        lp,
        n,
        fb_rank: 0,
        lp_rank: 0,
    };
    let mut seed = u64::from_str_radix(
        fixture["query_seed_hex"]
            .as_str()
            .expect("query seed")
            .trim_start_matches("0x"),
        16,
    )
    .expect("hex seed");
    let mut query_index = 0;
    let mut query = None;
    let mut seen = HashSet::new();
    let (mut rows, mut useful) = (0u64, 0u64);
    let mut first_target = None;
    for line in std::str::from_utf8(&transcript_bytes)
        .expect("transcript UTF-8")
        .lines()
    {
        let record: Value = serde_json::from_str(line).expect("row JSON");
        let requested = number(&record, "query_index");
        assert!(requested >= query_index && requested <= number(&result, "queries"));
        while query_index < requested {
            let a = next_word(&mut seed) % n;
            let b = next_word(&mut seed) % n;
            query = Some((
                a,
                b,
                curve.add(curve.mul(a, Some(generator)), curve.mul(b, Some(target))),
            ));
            query_index += 1;
        }
        let (a, b, r) = query.expect("row before first query");
        assert_eq!(a, number(&record, "a"));
        assert_eq!(b, number(&record, "b"));
        assert_eq!(r, Some(point(&record["r"])));
        let terms: Vec<(usize, i64)> = record["terms"]
            .as_array()
            .expect("terms")
            .iter()
            .map(|term| {
                let pair = term.as_array().expect("term pair");
                assert_eq!(pair.len(), 2);
                (
                    pair[0].as_u64().expect("point index") as usize,
                    pair[1].as_i64().expect("signed coefficient"),
                )
            })
            .collect();
        assert!(!terms.is_empty());
        assert!(terms.windows(2).all(|pair| pair[0].0 < pair[1].0));
        assert!(terms
            .iter()
            .all(|&(index, coefficient)| index < points.len() && coefficient != 0));
        assert!(terms.iter().filter(|&&(index, _)| roles[index]).count() >= 2);
        assert!(seen.insert((a, b, terms.clone())), "duplicate admitted row");
        let mut signed_sum = None;
        let mut row = BTreeMap::new();
        for &(index, coefficient) in &terms {
            let signed_point = if coefficient > 0 {
                Some(points[index])
            } else {
                curve.neg(Some(points[index]))
            };
            for _ in 0..coefficient.unsigned_abs() {
                signed_sum = curve.add(signed_sum, signed_point);
            }
            row.insert(columns[index], coefficient.rem_euclid(n as i64) as u64);
        }
        assert_eq!(signed_sum, r);
        row.insert(rank.target(), field_sub(0, b, n));
        row.insert(rank.rhs(), a);
        let raised = rank.add(row);
        assert_eq!(
            record["raised_rank"].as_bool().expect("raised_rank"),
            raised
        );
        useful += u64::from(raised);
        rows += 1;
        if first_target.is_none() && rank.target_log().is_some() {
            first_target = Some((rows, requested));
        }
    }
    assert_eq!(rows, number(&result, "admitted_relations"));
    assert_eq!(useful, number(&result, "useful_rows"));
    assert_eq!(rank.lp_rank as u64, number(&result, "lp_rank"));
    assert_eq!(rank.fb_rank as u64, number(&result, "fb_rank"));
    let recovered = rank.target_log();
    assert_eq!(recovered, result["recovered_scalar"].as_u64());
    if let Some(scalar) = recovered {
        assert_eq!(curve.mul(scalar, Some(generator)), Some(target));
    }
    println!(
        "{}",
        json!({"status":"pass","rows":rows,"useful_rows":useful,
            "lp_rank":rank.lp_rank,"fb_rank":rank.fb_rank,
            "recovered_scalar":recovered,
            "first_target_pivot_row":first_target.map(|(row,_)| row),
            "first_target_pivot_query":first_target.map(|(_,query)| query)})
    );
}
