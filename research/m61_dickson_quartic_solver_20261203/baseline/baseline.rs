//! Exact generic 2+2 comparator for the frozen public Dickson-quartic toys.
//! Standalone: `rustc -O -D warnings baseline.rs -o baseline`.
//! It enumerates every signed distinct-column pair and every matching
//! disjoint pair. Positive queries do not stop at the first witness.

use std::cell::Cell;
use std::collections::{BTreeSet, HashMap};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

#[derive(Clone, Copy)]
struct Fixture {
    id: &'static str,
    p: u64,
    b: u64,
    x: u64,
    y: u64,
    columns: usize,
    order: u64,
}

const MANIFEST: [Fixture; 13] = [
    Fixture {
        id: "p367_b4_pos",
        p: 367,
        b: 4,
        x: 26,
        y: 350,
        columns: 4,
        order: 399,
    },
    Fixture {
        id: "p367_b4_miss",
        p: 367,
        b: 4,
        x: 4,
        y: 183,
        columns: 4,
        order: 399,
    },
    Fixture {
        id: "p8191_b4_miss",
        p: 8191,
        b: 4,
        x: 0,
        y: 2791,
        columns: 2,
        order: 8024,
    },
    Fixture {
        id: "p8191_b8_pos",
        p: 8191,
        b: 8,
        x: 6414,
        y: 4782,
        columns: 5,
        order: 8024,
    },
    Fixture {
        id: "p8191_b8_miss",
        p: 8191,
        b: 8,
        x: 0,
        y: 2791,
        columns: 5,
        order: 8024,
    },
    Fixture {
        id: "p8191_b8_legacy",
        p: 8191,
        b: 8,
        x: 5653,
        y: 7768,
        columns: 5,
        order: 8024,
    },
    Fixture {
        id: "p8191_b16_pos",
        p: 8191,
        b: 16,
        x: 8109,
        y: 7732,
        columns: 9,
        order: 8024,
    },
    Fixture {
        id: "p8191_b16_miss",
        p: 8191,
        b: 16,
        x: 1,
        y: 1857,
        columns: 9,
        order: 8024,
    },
    Fixture {
        id: "p131071_b4_miss",
        p: 131071,
        b: 4,
        x: 0,
        y: 49533,
        columns: 3,
        order: 131017,
    },
    Fixture {
        id: "p131071_b8_pos",
        p: 131071,
        b: 8,
        x: 108224,
        y: 47405,
        columns: 4,
        order: 131017,
    },
    Fixture {
        id: "p131071_b8_miss",
        p: 131071,
        b: 8,
        x: 0,
        y: 49533,
        columns: 4,
        order: 131017,
    },
    Fixture {
        id: "p131071_b16_pos",
        p: 131071,
        b: 16,
        x: 127649,
        y: 31352,
        columns: 8,
        order: 131017,
    },
    Fixture {
        id: "p131071_b16_miss",
        p: 131071,
        b: 16,
        x: 0,
        y: 49533,
        columns: 8,
        order: 131017,
    },
];

#[derive(Clone, Copy, Default)]
struct FieldOps {
    adds: u128,
    muls: u128,
    inversions: u128,
}

impl FieldOps {
    fn minus(self, other: Self) -> Self {
        Self {
            adds: self.adds - other.adds,
            muls: self.muls - other.muls,
            inversions: self.inversions - other.inversions,
        }
    }
    fn json(self) -> String {
        format!(
            "\"field_adds\":{},\"field_muls\":{},\"field_inversions\":{}",
            self.adds, self.muls, self.inversions
        )
    }
}

#[derive(Clone, Copy, Default)]
struct GroupOps {
    calls: u128,
    affine: u128,
    doubles: u128,
    infinity: u128,
    negations: u128,
}

impl GroupOps {
    fn minus(self, other: Self) -> Self {
        Self {
            calls: self.calls - other.calls,
            affine: self.affine - other.affine,
            doubles: self.doubles - other.doubles,
            infinity: self.infinity - other.infinity,
            negations: self.negations - other.negations,
        }
    }
    fn json(self) -> String {
        format!("\"point_add_calls\":{},\"affine_additions\":{},\"doublings\":{},\"infinity_results\":{},\"point_negations\":{}",
            self.calls, self.affine, self.doubles, self.infinity, self.negations)
    }
}

struct Field {
    p: u64,
    ops: Cell<FieldOps>,
    group: Cell<GroupOps>,
}

impl Field {
    fn new(p: u64) -> Self {
        Self {
            p,
            ops: Cell::new(FieldOps::default()),
            group: Cell::new(GroupOps::default()),
        }
    }
    fn add(&self, a: u64, b: u64) -> u64 {
        let mut c = self.ops.get();
        c.adds += 1;
        self.ops.set(c);
        ((a as u128 + b as u128) % self.p as u128) as u64
    }
    fn sub(&self, a: u64, b: u64) -> u64 {
        let mut c = self.ops.get();
        c.adds += 1;
        self.ops.set(c);
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }
    fn mul(&self, a: u64, b: u64) -> u64 {
        let mut c = self.ops.get();
        c.muls += 1;
        self.ops.set(c);
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut out = 1;
        while e != 0 {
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
    fn inv(&self, a: u64) -> Result<u64, String> {
        if a == 0 {
            return Err("division by zero".into());
        }
        let mut c = self.ops.get();
        c.inversions += 1;
        self.ops.set(c);
        Ok(self.pow(a, self.p - 2))
    }
    fn rhs(&self, x: u64) -> u64 {
        let x2 = self.mul(x, x);
        let x3 = self.mul(x2, x);
        let ax = self.mul(self.p - 3, x);
        let sum = self.add(x3, ax);
        self.add(sum, 40 % self.p)
    }
    fn on_curve(&self, point: Point) -> bool {
        self.mul(point.y, point.y) == self.rhs(point.x)
    }
    fn add_points(&self, a: Option<Point>, b: Option<Point>) -> Result<Option<Point>, String> {
        let mut counts = self.group.get();
        counts.calls += 1;
        self.group.set(counts);
        let (Some(a), Some(b)) = (a, b) else {
            return Ok(a.or(b));
        };
        if a.x == b.x && self.add(a.y, b.y) == 0 {
            let mut counts = self.group.get();
            counts.infinity += 1;
            self.group.set(counts);
            return Ok(None);
        }
        let slope = if a.x == b.x {
            let x2 = self.mul(a.x, a.x);
            let triple = self.mul(3, x2);
            let numerator = self.sub(triple, 3);
            let denom = self.mul(2, a.y);
            let inv = self.inv(denom)?;
            let mut counts = self.group.get();
            counts.doubles += 1;
            self.group.set(counts);
            self.mul(numerator, inv)
        } else {
            let numerator = self.sub(b.y, a.y);
            let denominator = self.sub(b.x, a.x);
            let inv = self.inv(denominator)?;
            self.mul(numerator, inv)
        };
        let mut counts = self.group.get();
        counts.affine += 1;
        self.group.set(counts);
        let slope2 = self.mul(slope, slope);
        let x = self.sub(self.sub(slope2, a.x), b.x);
        let delta = self.sub(a.x, x);
        let y = self.sub(self.mul(slope, delta), a.y);
        Ok(Some(Point { x, y }))
    }
    fn neg(&self, p: Point) -> Point {
        let mut counts = self.group.get();
        counts.negations += 1;
        self.group.set(counts);
        Point {
            x: p.x,
            y: self.sub(0, p.y),
        }
    }
    fn dickson(&self, mut x: u64, mut b: u64) -> u64 {
        while b > 1 {
            x = self.sub(self.mul(x, x), 2);
            b >>= 1;
        }
        x
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy)]
struct Fp2(u64, u64);

fn fp2_mul(a: Fp2, b: Fp2, f: &Field) -> Fp2 {
    let ac = f.mul(a.0, b.0);
    let bd = f.mul(a.1, b.1);
    let ad = f.mul(a.0, b.1);
    let bc = f.mul(a.1, b.0);
    Fp2(f.sub(ac, bd), f.add(ad, bc))
}

fn fp2_pow(mut a: Fp2, mut e: u64, f: &Field) -> Fp2 {
    let mut out = Fp2(1, 0);
    while e != 0 {
        if e & 1 != 0 {
            out = fp2_mul(out, a, f);
        }
        e >>= 1;
        if e != 0 {
            a = fp2_mul(a, a, f);
        }
    }
    out
}

fn roots(f: &Field, b: u64) -> Result<(Vec<u64>, u64), String> {
    if f.p % 4 != 3 || (f.p + 1) % (4 * b) != 0 {
        return Err("unsupported torus root setup".into());
    }
    let mut candidate_count = 0;
    let mut primitive = None;
    for u in 2..1000 {
        candidate_count += 1;
        let u = u % f.p;
        let u2 = f.mul(u, u);
        let denominator = f.add(u2, 1);
        if denominator == 0 {
            continue;
        }
        let inv = f.inv(denominator)?;
        let z = Fp2(f.mul(f.sub(u2, 1), inv), f.mul(f.mul(2, u), inv));
        let w = fp2_pow(z, (f.p + 1) / (4 * b), f);
        let test = fp2_pow(w, 2 * b, f);
        if test.0 == f.p - 1 && test.1 == 0 {
            primitive = Some(w);
            break;
        }
    }
    let w = primitive.ok_or("no primitive 4B torus element in searched range")?;
    let w2 = fp2_mul(w, w, f);
    let mut z = w;
    let mut out = Vec::with_capacity(b as usize);
    for _ in 0..b {
        let x = f.add(z.0, z.0);
        if f.dickson(x, b) != 0 {
            return Err("torus trace fails Dickson equation".into());
        }
        out.push(x);
        z = fp2_mul(z, w2, f);
    }
    out.sort_unstable();
    out.dedup();
    if out.len() != b as usize {
        return Err("Dickson roots not distinct".into());
    }
    Ok((out, candidate_count))
}

fn columns(f: &Field, roots: &[u64]) -> Result<Vec<Point>, String> {
    let mut out = Vec::new();
    for &x in roots {
        let z = f.rhs(x);
        if z == 0 || f.pow(z, (f.p - 1) / 2) != 1 {
            continue;
        }
        let y = f.pow(z, (f.p + 1) / 4);
        let y = y.min(f.p - y);
        let point = Point { x, y };
        if y == 0 || !f.on_curve(point) {
            return Err("invalid rational base column".into());
        }
        out.push(point);
    }
    Ok(out)
}

#[derive(Clone, Copy)]
struct Pair {
    i: usize,
    j: usize,
    first: Point,
    second: Point,
    sum: Option<Point>,
}

fn pair_table(
    f: &Field,
    base: &[Point],
) -> Result<(Vec<Pair>, HashMap<Option<Point>, Vec<usize>>), String> {
    let mut pairs = Vec::new();
    let mut buckets: HashMap<Option<Point>, Vec<usize>> = HashMap::new();
    for i in 0..base.len() {
        for j in i + 1..base.len() {
            for sign_i in 0..2 {
                for sign_j in 0..2 {
                    let first = if sign_i == 0 { base[i] } else { f.neg(base[i]) };
                    let second = if sign_j == 0 { base[j] } else { f.neg(base[j]) };
                    let sum = f.add_points(Some(first), Some(second))?;
                    let index = pairs.len();
                    pairs.push(Pair {
                        i,
                        j,
                        first,
                        second,
                        sum,
                    });
                    buckets.entry(sum).or_default().push(index);
                }
            }
        }
    }
    Ok((pairs, buckets))
}

#[derive(Default)]
struct Query {
    probes: u64,
    bucket_hits: u64,
    matching_entries: u64,
    disjoint_entries: u64,
    witnesses: BTreeSet<[Point; 4]>,
}

fn query(
    f: &Field,
    target: Point,
    pairs: &[Pair],
    buckets: &HashMap<Option<Point>, Vec<usize>>,
) -> Result<Query, String> {
    let mut out = Query::default();
    for pair in pairs {
        let complement = f.add_points(Some(target), pair.sum.map(|s| f.neg(s)))?;
        out.probes += 1;
        if let Some(matches) = buckets.get(&complement) {
            out.bucket_hits += 1;
            out.matching_entries += matches.len() as u64;
            for &index in matches {
                let other = pairs[index];
                if pair.i == other.i || pair.i == other.j || pair.j == other.i || pair.j == other.j
                {
                    continue;
                }
                out.disjoint_entries += 1;
                let mut leaves = [pair.first, pair.second, other.first, other.second];
                leaves.sort_unstable_by_key(|p| p.x);
                out.witnesses.insert(leaves);
            }
        }
    }
    Ok(out)
}

fn replay(
    f: &Field,
    b: u64,
    target: Point,
    roots: &[u64],
    witnesses: &BTreeSet<[Point; 4]>,
) -> Result<(), String> {
    for leaves in witnesses {
        for i in 0..4 {
            let point = leaves[i];
            if (i > 0 && leaves[i - 1].x >= point.x)
                || roots.binary_search(&point.x).is_err()
                || !f.on_curve(point)
                || point.y == 0
                || f.dickson(point.x, b) != 0
            {
                return Err("2+2 leaf failed distinct root/base replay".into());
            }
        }
        let pair = f.add_points(Some(leaves[0]), Some(leaves[1]))?;
        let triple = f.add_points(pair, Some(leaves[2]))?;
        let sum = f.add_points(triple, Some(leaves[3]))?;
        if sum != Some(target) {
            return Err("2+2 witness sum differs from target".into());
        }
    }
    Ok(())
}

fn curve_order(f: &Field) -> u64 {
    let mut order = 1;
    for x in 0..f.p {
        let z = f.rhs(x);
        order += if z == 0 {
            1
        } else if f.pow(z, (f.p - 1) / 2) == 1 {
            2
        } else {
            0
        };
    }
    order
}

#[repr(C)]
struct Timespec {
    sec: i64,
    nsec: i64,
}

unsafe extern "C" {
    fn clock_gettime(clock_id: i32, time: *mut Timespec) -> i32;
}

fn cpu_ns() -> Option<u64> {
    let mut t = Timespec { sec: 0, nsec: 0 };
    if unsafe { clock_gettime(2, &mut t) } != 0 {
        return None;
    }
    Some(
        (t.sec as u64)
            .saturating_mul(1_000_000_000)
            .saturating_add(t.nsec as u64),
    )
}

fn peak_rss_kib() -> Option<u64> {
    let status = fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|line| line.starts_with("VmHWM:"))?;
    line.split_whitespace().nth(1)?.parse().ok()
}

#[derive(Clone, Copy)]
struct Snapshot {
    wall: Instant,
    cpu: Option<u64>,
    field: FieldOps,
    group: GroupOps,
}

impl Snapshot {
    fn take(f: &Field) -> Self {
        Self {
            wall: Instant::now(),
            cpu: cpu_ns(),
            field: f.ops.get(),
            group: f.group.get(),
        }
    }
    fn span(self, f: &Field) -> Span {
        Span {
            wall_ns: self.wall.elapsed().as_nanos() as u64,
            cpu_ns: self
                .cpu
                .and_then(|start| cpu_ns().map(|end| end.saturating_sub(start))),
            field: f.ops.get().minus(self.field),
            group: f.group.get().minus(self.group),
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Span {
    wall_ns: u64,
    cpu_ns: Option<u64>,
    field: FieldOps,
    group: GroupOps,
}

impl Span {
    fn json(self) -> String {
        format!(
            "{{\"wall_ns\":{},\"cpu_ns\":{}, {},{}}}",
            self.wall_ns,
            self.cpu_ns.map_or("null".to_string(), |x| x.to_string()),
            self.field.json(),
            self.group.json()
        )
    }
}

fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 3 || args[0] != "--fixture" {
        return Err("usage: baseline --fixture FROZEN_ID OUT_PREFIX".into());
    }
    let spec = MANIFEST
        .iter()
        .find(|entry| entry.id == args[1])
        .ok_or("unknown frozen fixture ID")?;
    let out_prefix = Path::new(&args[2]);
    let f = Field::new(spec.p);
    let target = Point {
        x: spec.x,
        y: spec.y,
    };
    let total_start = Snapshot::take(&f);
    if !f.on_curve(target) {
        return Err("frozen target not on E40".into());
    }
    let setup_start = Snapshot::take(&f);
    let (root_set, torus_candidates) = roots(&f, spec.b)?;
    if root_set.binary_search(&target.x).is_ok() {
        return Err("target x lies in root base".into());
    }
    let base = columns(&f, &root_set)?;
    if base.len() != spec.columns {
        return Err("rational columns differ from frozen manifest".into());
    }
    let setup = setup_start.span(&f);
    let geometric = base.len() < 4;
    let table_start = Snapshot::take(&f);
    let (pairs, buckets) = if geometric {
        (Vec::new(), HashMap::new())
    } else {
        pair_table(&f, &base)?
    };
    let table = table_start.span(&f);
    let query_start = Snapshot::take(&f);
    let result = if geometric {
        Query::default()
    } else {
        query(&f, target, &pairs, &buckets)?
    };
    let query_span = query_start.span(&f);
    let replay_start = Snapshot::take(&f);
    replay(&f, spec.b, target, &root_set, &result.witnesses)?;
    let replay_span = replay_start.span(&f);
    // This is an identity check after the algorithm's cost intervals.
    let validation_start = Snapshot::take(&f);
    let actual_order = curve_order(&f);
    if actual_order != spec.order {
        return Err("curve order differs from frozen manifest".into());
    }
    let validation = validation_start.span(&f);
    let total = total_start.span(&f);
    let table_entries_expected = 4 * base.len() * base.len().saturating_sub(1) / 2;
    if pairs.len() != if geometric { 0 } else { table_entries_expected }
        || result.probes != pairs.len() as u64
    {
        return Err("pair table/probe accounting mismatch".into());
    }
    let mut tsv = format!(
        "case\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        spec.id,
        spec.p,
        spec.b,
        target.x,
        target.y,
        if geometric {
            "geometric_refusal"
        } else if result.witnesses.is_empty() {
            "miss"
        } else {
            "witnesses"
        },
        result.witnesses.len()
    );
    for leaves in &result.witnesses {
        tsv.push_str(&format!("witness\t{}", spec.id));
        for point in leaves {
            tsv.push_str(&format!("\t{}\t{}", point.x, point.y));
        }
        tsv.push('\n');
    }
    let receipt = format!(concat!(
        "{{\"schema\":\"m61-dickson-quartic-2plus2/v1\",\"fixture_id\":\"{}\",",
        "\"p\":{},\"b\":{},\"target\":{{\"x\":{},\"y\":{}}},",
        "\"geometric_refusal\":{},\"root_count\":{},\"rational_columns\":{},",
        "\"torus_candidates_tested\":{},\"curve_order\":{},",
        "\"table_entries\":{},\"unique_pair_sums\":{},\"duplicate_pair_entries\":{},",
        "\"hash_probes\":{},\"matching_buckets\":{},\"matching_pair_entries\":{},",
        "\"disjoint_pair_matches\":{},\"distinct_witnesses\":{},",
        "\"setup\":{},\"table\":{},\"query\":{},\"replay\":{},\"validation\":{},\"measured_compute\":{},",
        "\"peak_rss_kib\":{},",
        "\"cost_note\":\"Root and table setup are reusable once per (p,B); this per-case process recomputes them and reports each phase separately. Every target probes all signed pairs and replays every distinct witness. Validation curve-order scan is separately labeled. Field inversion calls include their actual exponentiation multiplications. Measured compute excludes final serialization and file output; external process receipts capture full process time.\"}}"
    ), spec.id, spec.p, spec.b, target.x, target.y, geometric, root_set.len(), base.len(),
        torus_candidates, actual_order, pairs.len(), buckets.len(), pairs.len().saturating_sub(buckets.len()),
        result.probes, result.bucket_hits, result.matching_entries, result.disjoint_entries,
        result.witnesses.len(), setup.json(), table.json(), query_span.json(), replay_span.json(),
        validation.json(), total.json(), peak_rss_kib().map_or("null".to_string(), |x| x.to_string()));
    if let Some(parent) = out_prefix.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    fs::write(out_prefix.with_extension("tsv"), tsv).map_err(|e| e.to_string())?;
    fs::write(out_prefix.with_extension("json"), format!("{receipt}\n"))
        .map_err(|e| e.to_string())?;
    println!("{receipt}");
    Ok(())
}

fn main() {
    if let Err(error) = run(&env::args().skip(1).collect::<Vec<_>>()) {
        eprintln!("{error}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn full_pair_matching_agrees_with_direct_tiny_toy() {
        let f = Field::new(31);
        let (root_set, _) = roots(&f, 4).unwrap();
        let direct_roots: Vec<_> = (0..31).filter(|&x| f.dickson(x, 4) == 0).collect();
        assert_eq!(root_set, direct_roots);
        let mut base = Vec::new();
        for x in 0..f.p {
            let z = f.rhs(x);
            if z != 0 && f.pow(z, (f.p - 1) / 2) == 1 {
                let y = f.pow(z, (f.p + 1) / 4);
                base.push(Point {
                    x,
                    y: y.min(f.p - y),
                });
            }
            if base.len() == 5 {
                break;
            }
        }
        assert_eq!(base.len(), 5);
        let (pairs, buckets) = pair_table(&f, &base).unwrap();
        assert_eq!(pairs.len(), 40);
        let mut direct: HashMap<Point, BTreeSet<[Point; 4]>> = HashMap::new();
        for omitted in 0..5 {
            let indices: Vec<_> = (0..5).filter(|&i| i != omitted).collect();
            for signs in 0..16 {
                let mut leaves = [Point { x: 0, y: 0 }; 4];
                for j in 0..4 {
                    let point = base[indices[j]];
                    leaves[j] = if signs & (1 << j) == 0 {
                        point
                    } else {
                        f.neg(point)
                    };
                }
                let s = f.add_points(Some(leaves[0]), Some(leaves[1])).unwrap();
                let s = f.add_points(s, Some(leaves[2])).unwrap();
                let s = f.add_points(s, Some(leaves[3])).unwrap();
                if let Some(target) = s {
                    direct.entry(target).or_default().insert(leaves);
                }
            }
        }
        assert!(!direct.is_empty());
        for (target, expected) in &direct {
            let got = query(&f, *target, &pairs, &buckets).unwrap();
            assert_eq!(got.probes, 40);
            assert_eq!(&got.witnesses, expected);
        }
        let (small_pairs, small_buckets) = pair_table(&f, &base[..4]).unwrap();
        let mut small_truth = BTreeSet::new();
        for signs in 0..16 {
            let mut leaves = [Point { x: 0, y: 0 }; 4];
            for j in 0..4 {
                leaves[j] = if signs & (1 << j) == 0 {
                    base[j]
                } else {
                    f.neg(base[j])
                };
            }
            let s = f.add_points(Some(leaves[0]), Some(leaves[1])).unwrap();
            let s = f.add_points(s, Some(leaves[2])).unwrap();
            let s = f.add_points(s, Some(leaves[3])).unwrap();
            small_truth.insert(s);
        }
        let miss = (0..31)
            .flat_map(|x| (0..31).map(move |y| Point { x, y }))
            .find(|&p| f.on_curve(p) && !small_truth.contains(&Some(p)))
            .unwrap();
        let absent = query(&f, miss, &small_pairs, &small_buckets).unwrap();
        assert_eq!(absent.probes, 24);
        assert!(absent.witnesses.is_empty());
    }
}
