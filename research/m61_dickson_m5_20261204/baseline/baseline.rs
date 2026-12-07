//! Exact, deterministic signed 2+3 comparator for the frozen E40 m=5 panel.
//!
//! Compile: rustc --edition=2021 -O -D warnings baseline.rs -o /tmp/m5-baseline
//! Run:     /tmp/m5-baseline <p> <B> <target-x> <target-y>
//! The table is rebuilt in this cold process. Its phase counts are explicit so
//! a multi-query ledger can charge setup once for each (p,B), not per query.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::time::Instant;

#[derive(Clone, Copy, Debug, Default)]
struct Cost {
    adds: u64,
    muls: u64,
    invs: u64,
    pow_calls: u64,
    pow_steps: u64,
    group_calls: u64,
}

impl Cost {
    fn minus(self, earlier: Self) -> Self {
        Self {
            adds: self.adds - earlier.adds,
            muls: self.muls - earlier.muls,
            invs: self.invs - earlier.invs,
            pow_calls: self.pow_calls - earlier.pow_calls,
            pow_steps: self.pow_steps - earlier.pow_steps,
            group_calls: self.group_calls - earlier.group_calls,
        }
    }
    fn json(self) -> String {
        format!(
            "{{\"adds\":{},\"muls\":{},\"invs\":{},\"pow_calls\":{},\"pow_steps\":{},\"group_calls\":{}}}",
            self.adds, self.muls, self.invs, self.pow_calls, self.pow_steps, self.group_calls
        )
    }
}

struct Field {
    p: u64,
    cost: Cost,
}

impl Field {
    fn new(p: u64) -> Self {
        Self {
            p,
            cost: Cost::default(),
        }
    }
    fn add(&mut self, a: u64, b: u64) -> u64 {
        self.cost.adds += 1;
        ((a as u128 + b as u128) % self.p as u128) as u64
    }
    fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.cost.adds += 1;
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }
    fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.cost.muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(&mut self, mut a: u64, mut e: u64) -> u64 {
        self.cost.pow_calls += 1;
        let mut out = 1;
        while e != 0 {
            self.cost.pow_steps += 1;
            if e & 1 != 0 {
                out = self.mul(out, a);
            }
            e >>= 1;
            if e != 0 {
                a = self.mul(a, a);
            }
        }
        out
    }
    fn inv(&mut self, a: u64) -> Result<u64, String> {
        if a == 0 {
            return Err("zero inverse".into());
        }
        self.cost.invs += 1;
        Ok(self.pow(a, self.p - 2))
    }
    fn curve_rhs(&mut self, x: u64) -> u64 {
        let x2 = self.mul(x, x);
        let x3 = self.mul(x2, x);
        let three_x = self.mul(3, x);
        let z = self.sub(x3, three_x);
        self.add(z, 40)
    }
    fn dickson(&mut self, x: u64, b: usize) -> u64 {
        let mut z = x;
        for _ in 0..b.trailing_zeros() {
            let sq = self.mul(z, z);
            z = self.sub(sq, 2);
        }
        z
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct Complex {
    re: u64,
    im: u64,
}

fn cmul(f: &mut Field, a: Complex, b: Complex) -> Complex {
    let ac = f.mul(a.re, b.re);
    let bd = f.mul(a.im, b.im);
    let ad = f.mul(a.re, b.im);
    let bc = f.mul(a.im, b.re);
    Complex {
        re: f.sub(ac, bd),
        im: f.add(ad, bc),
    }
}

fn cpow(f: &mut Field, mut a: Complex, mut e: u64) -> Complex {
    let mut out = Complex { re: 1, im: 0 };
    while e != 0 {
        if e & 1 != 0 {
            out = cmul(f, out, a);
        }
        e >>= 1;
        if e != 0 {
            a = cmul(f, a, a);
        }
    }
    out
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct Point {
    x: u64,
    y: u64,
}

fn neg(p: Point, modulus: u64) -> Point {
    Point {
        x: p.x,
        y: if p.y == 0 { 0 } else { modulus - p.y },
    }
}

fn group_add(f: &mut Field, a: Option<Point>, b: Option<Point>) -> Result<Option<Point>, String> {
    f.cost.group_calls += 1;
    let (Some(p), Some(q)) = (a, b) else {
        return Ok(a.or(b));
    };
    if p.x == q.x && f.add(p.y, q.y) == 0 {
        return Ok(None);
    }
    let slope = if p == q {
        let x2 = f.mul(p.x, p.x);
        let three_x2 = f.mul(3, x2);
        let num = f.sub(three_x2, 3);
        let den = f.mul(2, p.y);
        let inv = f.inv(den)?;
        f.mul(num, inv)
    } else {
        let num = f.sub(q.y, p.y);
        let den = f.sub(q.x, p.x);
        let inv = f.inv(den)?;
        f.mul(num, inv)
    };
    let slope2 = f.mul(slope, slope);
    let x3_partial = f.sub(slope2, p.x);
    let x3 = f.sub(x3_partial, q.x);
    let dx = f.sub(p.x, x3);
    let slope_dx = f.mul(slope, dx);
    let y3 = f.sub(slope_dx, p.y);
    Ok(Some(Point { x: x3, y: y3 }))
}

fn torus_roots(f: &mut Field, b: usize) -> Result<Vec<u64>, String> {
    if !b.is_power_of_two() || b < 2 || (f.p + 1) % (4 * b as u64) != 0 {
        return Err("invalid Dickson base size for this torus".into());
    }
    let a = match f.p {
        8191 => 4,
        131071 => 5,
        _ => return Err("only frozen toy primes are admitted".into()),
    };
    let a2 = f.mul(a, a);
    let denom = f.add(a2, 1);
    let den_inv = f.inv(denom)?;
    let re_num = f.sub(a2, 1);
    let im_num = f.mul(2, a);
    let g = Complex {
        re: f.mul(re_num, den_inv),
        im: f.mul(im_num, den_inv),
    };
    let expected = match f.p {
        8191 => Complex { re: 2410, im: 6746 },
        _ => Complex {
            re: 80660,
            im: 120989,
        },
    };
    let modulus = f.p;
    if g != expected
        || cpow(f, g, modulus + 1) != (Complex { re: 1, im: 0 })
        || cpow(f, g, (modulus + 1) / 2)
            != (Complex {
                re: modulus - 1,
                im: 0,
            })
    {
        return Err("frozen norm-one torus generator mismatch".into());
    }
    let z = cpow(f, g, (modulus + 1) / (4 * b as u64));
    if cpow(f, z, 4 * b as u64) != (Complex { re: 1, im: 0 })
        || cpow(f, z, 2 * b as u64)
            != (Complex {
                re: modulus - 1,
                im: 0,
            })
    {
        return Err("torus element does not have order 4B".into());
    }
    let step = cmul(f, z, z);
    let mut cur = z;
    let mut roots = Vec::with_capacity(b);
    for _ in 0..b {
        let x = f.mul(2, cur.re);
        if f.dickson(x, b) != 0 {
            return Err("constructed nonroot".into());
        }
        roots.push(x);
        cur = cmul(f, cur, step);
    }
    roots.sort_unstable();
    roots.dedup();
    if roots.len() != b {
        return Err("duplicate Dickson root".into());
    }
    Ok(roots)
}

fn base_columns(f: &mut Field, b: usize) -> Result<(Vec<u64>, Vec<Point>), String> {
    let roots = torus_roots(f, b)?;
    let mut points = Vec::new();
    for &x in &roots {
        let rhs = f.curve_rhs(x);
        let y = f.pow(rhs, (f.p + 1) / 4);
        if f.mul(y, y) == rhs {
            points.push(Point {
                x,
                y: y.min(if y == 0 { 0 } else { f.p - y }),
            });
        }
    }
    Ok((roots, points))
}

#[derive(Clone, Copy)]
struct Triple {
    ids: [usize; 3],
    signs: [bool; 3],
}

fn signed(p: Point, negative: bool, modulus: u64) -> Point {
    if negative {
        neg(p, modulus)
    } else {
        p
    }
}

fn sign_count(p: Point) -> usize {
    if p.y == 0 {
        1
    } else {
        2
    }
}

fn build_triples(
    f: &mut Field,
    base: &[Point],
) -> Result<(BTreeMap<Option<Point>, Vec<Triple>>, usize), String> {
    let mut table: BTreeMap<Option<Point>, Vec<Triple>> = BTreeMap::new();
    let mut count = 0;
    for i in 0..base.len() {
        for j in i + 1..base.len() {
            for k in j + 1..base.len() {
                for si in 0..sign_count(base[i]) {
                    for sj in 0..sign_count(base[j]) {
                        for sk in 0..sign_count(base[k]) {
                            let s = [si != 0, sj != 0, sk != 0];
                            let a = signed(base[i], s[0], f.p);
                            let b = signed(base[j], s[1], f.p);
                            let c = signed(base[k], s[2], f.p);
                            let ab = group_add(f, Some(a), Some(b))?;
                            let abc = group_add(f, ab, Some(c))?;
                            table.entry(abc).or_default().push(Triple {
                                ids: [i, j, k],
                                signs: s,
                            });
                            count += 1;
                        }
                    }
                }
            }
        }
    }
    Ok((table, count))
}

#[derive(Default)]
struct Search {
    pair_probes: usize,
    raw_hits: usize,
    overlap_rejections: usize,
    replayed_hits: usize,
    unique: BTreeSet<[Point; 5]>,
    first: Option<[Point; 5]>,
    first_probe: Option<usize>,
    first_cost: Option<Cost>,
    first_elapsed_ns: Option<u128>,
}

fn query(
    f: &mut Field,
    base: &[Point],
    table: &BTreeMap<Option<Point>, Vec<Triple>>,
    target: Point,
) -> Result<Search, String> {
    let start = f.cost;
    let clock = Instant::now();
    let mut out = Search::default();
    for i in 0..base.len() {
        for j in i + 1..base.len() {
            for si in 0..sign_count(base[i]) {
                for sj in 0..sign_count(base[j]) {
                    out.pair_probes += 1;
                    let a = signed(base[i], si != 0, f.p);
                    let b = signed(base[j], sj != 0, f.p);
                    let pair = group_add(f, Some(a), Some(b))?;
                    let minus_pair = pair.map(|pt| neg(pt, f.p));
                    let complement = group_add(f, Some(target), minus_pair)?;
                    if let Some(triples) = table.get(&complement) {
                        for t in triples {
                            out.raw_hits += 1;
                            if t.ids.contains(&i) || t.ids.contains(&j) {
                                out.overlap_rejections += 1;
                                continue;
                            }
                            let mut leaves = [
                                a,
                                b,
                                signed(base[t.ids[0]], t.signs[0], f.p),
                                signed(base[t.ids[1]], t.signs[1], f.p),
                                signed(base[t.ids[2]], t.signs[2], f.p),
                            ];
                            leaves.sort_unstable_by_key(|pt| pt.x);
                            if leaves.windows(2).any(|w| w[0].x == w[1].x) {
                                return Err("overlapping column survived filter".into());
                            }
                            let mut sum = None;
                            for pt in leaves {
                                sum = group_add(f, sum, Some(pt))?;
                            }
                            if sum != Some(target) {
                                return Err("witness point-sum replay failed".into());
                            }
                            out.replayed_hits += 1;
                            out.unique.insert(leaves);
                            if out.first.is_none() {
                                out.first = Some(leaves);
                                out.first_probe = Some(out.pair_probes);
                                out.first_cost = Some(f.cost.minus(start));
                                out.first_elapsed_ns = Some(clock.elapsed().as_nanos());
                            }
                        }
                    }
                }
            }
        }
    }
    if out.first_cost.is_none() {
        out.first_cost = Some(f.cost.minus(start));
        out.first_elapsed_ns = Some(clock.elapsed().as_nanos());
    }
    Ok(out)
}

fn point_json(point: Point) -> String {
    format!("[{},{}]", point.x, point.y)
}

fn witness_json(w: Option<[Point; 5]>) -> String {
    match w {
        None => "null".into(),
        Some(leaves) => format!(
            "[{}]",
            leaves
                .iter()
                .copied()
                .map(point_json)
                .collect::<Vec<_>>()
                .join(",")
        ),
    }
}

fn run(p: u64, b: usize, target: Point) -> Result<(), String> {
    if !matches!(p, 8191 | 131071) || b < 8 || b > 32 || !b.is_power_of_two() {
        return Err("outside frozen toy family".into());
    }
    if target.x >= p || target.y >= p {
        return Err("noncanonical target".into());
    }
    let mut f = Field::new(p);
    let rhs = f.curve_rhs(target.x);
    if f.mul(target.y, target.y) != rhs {
        return Err("target not on E40".into());
    }
    let validated = f.cost;
    let root_clock = Instant::now();
    let (roots, base) = base_columns(&mut f, b)?;
    let root_wall_ns = root_clock.elapsed().as_nanos();
    let root_cost = f.cost.minus(validated);
    if roots.binary_search(&target.x).is_ok() {
        return Err("target is in factor base; direct lookup branch required".into());
    }
    let before_table = f.cost;
    let table_clock = Instant::now();
    let (table, triple_entries) = build_triples(&mut f, &base)?;
    let table_wall_ns = table_clock.elapsed().as_nanos();
    let table_cost = f.cost.minus(before_table);
    let before_query = f.cost;
    let query_clock = Instant::now();
    let search = query(&mut f, &base, &table, target)?;
    let query_full_wall_ns = query_clock.elapsed().as_nanos();
    let full_cost = f.cost.minus(before_query);
    let first_cost = search.first_cost.unwrap_or_default();
    let first_probe = search.first_probe.unwrap_or(search.pair_probes);
    let predicted_triples = 8 * base.len() * (base.len() - 1) * (base.len() - 2) / 6;
    let predicted_pairs = 4 * base.len() * (base.len() - 1) / 2;
    if base.iter().all(|pt| pt.y != 0)
        && (triple_entries != predicted_triples || search.pair_probes != predicted_pairs)
    {
        return Err("signed table/probe census mismatch".into());
    }
    let verdict = if search.unique.is_empty() {
        "miss"
    } else {
        "solutions"
    };
    println!(
        "{{\"schema\":\"m5-2plus3/v1\",\"p\":{},\"B\":{},\"target\":{},\"L\":{},\"dickson_roots\":{},\"triple_entries\":{},\"triple_keys\":{},\"pair_probes_full\":{},\"pair_probes_first\":{},\"raw_hits\":{},\"overlap_rejections\":{},\"replayed_hits\":{},\"unique_witnesses\":{},\"verdict\":\"{}\",\"first_witness\":{},\"target_validation_ops\":{},\"root_setup_ops\":{},\"triple_setup_ops\":{},\"query_first_ops\":{},\"query_full_ops\":{},\"root_wall_ns\":{},\"triple_table_wall_ns\":{},\"query_first_wall_ns\":{},\"query_full_wall_ns\":{}}}",
        p, b, point_json(target), base.len(), roots.len(), triple_entries, table.len(),
        search.pair_probes, first_probe, search.raw_hits, search.overlap_rejections,
        search.replayed_hits, search.unique.len(), verdict, witness_json(search.first),
        validated.json(), root_cost.json(), table_cost.json(),
        first_cost.json(), full_cost.json(), root_wall_ns, table_wall_ns,
        search.first_elapsed_ns.unwrap_or(query_full_wall_ns), query_full_wall_ns
    );
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 5 {
        eprintln!("usage: m5-baseline <p> <B> <target-x> <target-y>");
        std::process::exit(2);
    }
    let parsed = args[1..]
        .iter()
        .map(|s| s.parse::<u64>())
        .collect::<Result<Vec<_>, _>>();
    let Ok(v) = parsed else {
        eprintln!("invalid numeric argument");
        std::process::exit(2);
    };
    let Ok(b) = usize::try_from(v[1]) else {
        eprintln!("B out of range");
        std::process::exit(2);
    };
    if let Err(e) = run(v[0], b, Point { x: v[2], y: v[3] }) {
        eprintln!("baseline refused: {e}");
        std::process::exit(1);
    }
}
