// Integer verification of the binomial tail table and the fixed cost ledger.
// No probability comparison or interval endpoint uses floating point.
use std::fs::read_to_string;
const GRID: u64 = 1_000_000_000;
const N: u128 = 166186360755052560;
const D: u128 = 2305843010027268528;
const V: u128 = 162661510119210228;
const QUADS: u128 = 2353329126;
const TRIPLES: u128 = 153527724;

// Base 2^64, little endian. GRID^128 is below 2^3827. Even allowing
// the tail denominator or one intermediate factor, 4096 bits suffice.
#[derive(Clone)]
struct Wide([u64; 64]);
impl Wide {
    fn power(x: u64) -> Self {
        let mut z = Self([0; 64]);
        z.0[0] = 1;
        for _ in 0..128 {
            z.scale(x)
        }
        z
    }
    fn scale(&mut self, x: u64) {
        let mut carry = 0u128;
        for v in &mut self.0 {
            let t = (*v as u128) * (x as u128) + carry;
            *v = t as u64;
            carry = t >> 64;
        }
        assert_eq!(carry, 0);
    }
    fn divide(&mut self, x: u64) {
        let mut rem = 0u128;
        for v in self.0.iter_mut().rev() {
            let t = (rem << 64) + (*v as u128);
            *v = (t / x as u128) as u64;
            rem = t % x as u128;
        }
        assert_eq!(rem, 0);
    }
    fn add(&mut self, x: &Self) {
        let mut carry = 0u128;
        for (v, w) in self.0.iter_mut().zip(x.0.iter()) {
            let t = (*v as u128) + (*w as u128) + carry;
            *v = t as u64;
            carry = t >> 64;
        }
        assert_eq!(carry, 0);
    }
}
fn small_tail(k: u64, a: u64, den: u64) -> bool {
    assert!(k > 0 && k <= 128 && a <= GRID);
    if a == 0 {
        return true;
    }
    let mut term = Wide::power(a);
    let mut sum = term.clone();
    for i in (k + 1..=128).rev() {
        term.scale(i * (GRID - a));
        term.divide((129 - i) * a);
        sum.add(&term);
    }
    sum.scale(den);
    sum.0
        .iter()
        .rev()
        .cmp(Wide::power(GRID).0.iter().rev())
        .is_le()
}
fn certify(k: u64, l: u64, den: u64) {
    assert!(l < GRID);
    if k == 0 {
        assert_eq!(l, 0);
        return;
    }
    assert!(small_tail(k, l, den));
    assert!(!small_tail(k, l + 1, den));
}
fn numbers(line: &str) -> Vec<u64> {
    line.split(',').map(|s| s.parse().unwrap()).collect()
}
fn limits() -> Vec<[u64; 3]> {
    let data = read_to_string("limits.csv").unwrap();
    let mut lines = data.lines();
    assert_eq!(lines.next(), Some("k,lower,upper,strong"));
    let mut table = vec![];
    for k in 0..=128 {
        let v = numbers(lines.next().unwrap());
        let [j, l, u, z]: [u64; 4] = v.try_into().unwrap();
        assert_eq!(k, j);
        assert!(z <= l && l <= u);
        certify(k, l, 200);
        certify(128 - k, GRID - u, 200);
        certify(k, z, 1 << 32);
        table.push([l, u, z]);
    }
    assert!(lines.next().is_none());
    table
}
fn emit(label: &str, x: u128) {
    println!("{label},{x}")
}
fn field(data: &str, name: &str) -> u128 {
    data.lines()
        .find_map(|s| {
            let (k, v) = s.split_once(',')?;
            (name == k).then(|| v.parse().unwrap())
        })
        .unwrap()
}
fn bracket(earlier: u64, ties: u64) -> (usize, usize) {
    assert!(ties > 0);
    (
        usize::from(earlier == 0 && ties == 1),
        usize::from(earlier == 0),
    )
}
#[derive(Default)]
struct Panel {
    low: usize,
    high: usize,
    steps: u128,
    pairs: u128,
    ties: u128,
    ambiguous: u128,
}
fn inspect(text: &str, tiny: bool) -> Panel {
    let mut out = Panel::default();
    let rows = if tiny { 3432 } else { 128 };
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("id,rank,i,j,k,before,pairs,ties"));
    let mut seeds = include_str!("seeds.csv").lines().skip(1);
    for id in 0..rows {
        let v = numbers(lines.next().unwrap());
        let [index, rank, i, j, k, before, pairs, ties]: [u64; 8] = v.try_into().unwrap();
        assert_eq!(index, id);
        if tiny {
            assert_eq!(rank, id)
        } else {
            let r = seeds.next().unwrap().rsplit_once(',').unwrap().1;
            assert_eq!(rank, r.parse::<u64>().unwrap());
        }
        assert!(i <= j && j <= k && k < if tiny { 8 } else { 972 });
        assert!(before < if tiny { 120 } else { TRIPLES as u64 });
        let (l, u) = bracket(pairs, ties);
        out.low += l;
        out.high += u;
        out.steps += before as u128 + 1;
        out.pairs += pairs as u128;
        out.ties += ties as u128;
        out.ambiguous += u128::from(ties > 1);
    }
    assert!(lines.next().is_none());
    out
}
fn report(name: &str, lower: u64, upper: u64) {
    let grid = GRID as u128;
    let min = (N * lower as u128)
        .div_ceil(grid)
        .saturating_sub(972)
        .max(390292604);
    let max = (N * upper as u128 / grid).min(V);
    assert!(
        min <= max,
        "interval excludes independent deterministic bounds"
    );
    let row = |k: &str, v| emit(&format!("{name}_{k}"), v);
    row("canonical_lower_e9", lower as u128);
    row("canonical_upper_e9", upper as u128);
    row("support_lower", min);
    row("support_upper", max);
    row("rate_lower_e12", min * 1_000_000_000_000 / D);
    row("rate_upper_e12", (max * 1_000_000_000_000).div_ceil(D));
    row("mean_draws_lower_e6", 487 * D * 1_000_000 / max);
    row("mean_draws_upper_e6", (487 * D * 1_000_000).div_ceil(min));
    row("mean_misses_lower_e6", 487 * (D - max) * 1_000_000 / max);
    row(
        "mean_misses_upper_e6",
        (487 * (D - min) * 1_000_000).div_ceil(min),
    );
    row(
        "mean_below_10000_certified",
        u128::from(487 * D < 10_000 * min),
    );
    row(
        "unique_net_fraction_lower_e9",
        (2 * min).saturating_sub(V) * grid / min,
    );
    // 2*C(487,2) / min bounds repeats up to sign. Unit is 10^-15.
    row(
        "repeat_sign_class_upper_e15",
        (487u128 * 486 * 1_000_000_000_000_000).div_ceil(min),
    );
    // Logical entries and oracle replies only. One completed block of 487 hits.
    row("triple_floor", 487 * D * TRIPLES / max);
    row("triple_ceiling", (487 * D * TRIPLES).div_ceil(min));
    row("one_quad_list_floor", QUADS + 487 * D * TRIPLES / max);
    row(
        "one_quad_list_ceiling",
        QUADS + (487 * D * TRIPLES).div_ceil(min),
    );
    row(
        "slow_growth_answers_ceiling",
        (487 * (16 * D + 33 * V - min)).div_ceil(16 * min),
    );
    row(
        "slow_growth_bits_ceiling",
        (487 * (16 * 40 * D + 63 * (33 * V - min))).div_ceil(16 * min),
    );
    // With p >= min/D the probability of fewer than 487 hits in m
    // independent draws is <= exp(-(mu-486)^2/(2mu)), mu=m*min/D.
    // Rounded down to an integer mean. Use exp(3)>20 by summing to degree 8.
    let mu = (487u128..).find(|&u| (u - 486).pow(2) >= 6 * u).unwrap();
    row("tail_95_draw_limit", (mu * D).div_ceil(min));
    // Expected whole-group draws including independent retries at probability 1/r.
    row(
        "whole_group_retry_ceiling",
        (487 * (D + 1)).div_ceil(min) + 1,
    );
}
fn main() {
    assert_eq!(bracket(0, 2), (0, 1));
    assert_eq!(bracket(1, 2), (0, 0));
    assert_eq!(bracket(1, 1), (0, 0));
    assert_eq!(bracket(0, 1), (1, 1));
    let prior = include_str!("../p61_dickson_coefficients_20261215/ledger.csv");
    for (key, v) in [
        ("all_multisets", N),
        ("legal_vectors_sum", V),
        ("nonidentity_points", D),
        ("shifted_triples_per_case", TRIPLES),
        ("folded_quadruples", QUADS),
    ] {
        assert_eq!(field(prior, key), v);
    }
    let floor = include_str!("../p61_dickson_multiplicity_20261215/bounds.csv");
    assert_eq!(field(floor, "legal_support_down"), 390292604);
    let table = limits();
    let t = inspect(&read_to_string("tiny.csv").unwrap(), true);
    #[cfg(small)]
    {
        assert!(t.low > 0 && t.low == t.high && t.low < 3432);
        println!("tiny_words,lower,upper,steps,earlier_pairs,planted_pairs");
        println!(
            "3432,{},{},{},{},{}",
            t.low, t.high, t.steps, t.pairs, t.ties
        );
        assert_eq!(table.len(), 129);
    }
    #[cfg(not(small))]
    {
        let a = inspect(&read_to_string("panel.csv").unwrap(), false);
        println!("quantity,value");
        emit("words", N);
        emit("vectors", V);
        emit("domain", D);
        emit("tiny_lower", t.low as u128);
        emit("tiny_upper", t.high as u128);
        emit("success_lower", a.low as u128);
        emit("success_upper", a.high as u128);
        emit("earlier_pairs", a.pairs);
        emit("planted_pairs", a.ties);
        emit("rows_multiple_at_plant", a.ambiguous);
        emit("triples_checked", a.steps);
        emit("keys_per_program", a.steps + 2 * QUADS);
        emit("two_programs", 2 * (a.steps + 2 * QUADS));
        emit("directory_and_payload_bytes", 4 * ((1 << 29) + 1 + QUADS));
        report("central", table[a.low][0], table[a.high][1]);
        report("strong", table[a.low][2], GRID);
    }
}
