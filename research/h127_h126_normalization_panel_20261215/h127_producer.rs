use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fmt;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

const FROZEN_PANEL: &str = include_str!("H127_FRESH_PANEL.json");

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    id: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    generator: Point,
}

const CURVES: [Curve; 5] = [
    Curve {
        id: "h127-fp211-a1-b1-r223",
        p: 211,
        a: 1,
        b: 1,
        r: 223,
        generator: Point::Affine { x: 0, y: 1 },
    },
    Curve {
        id: "h127-fp223-a1-b25-r199",
        p: 223,
        a: 1,
        b: 25,
        r: 199,
        generator: Point::Affine { x: 0, y: 5 },
    },
    Curve {
        id: "h127-fp229-a1-b44-r239",
        p: 229,
        a: 1,
        b: 44,
        r: 239,
        generator: Point::Affine { x: 0, y: 68 },
    },
    Curve {
        id: "h127-fp241-a1-b22-r227",
        p: 241,
        a: 1,
        b: 22,
        r: 227,
        generator: Point::Affine { x: 1, y: 54 },
    },
    Curve {
        id: "h127-fp271-a1-b19-r281",
        p: 271,
        a: 1,
        b: 19,
        r: 281,
        generator: Point::Affine { x: 3, y: 7 },
    },
];

const SELF_TEST_CURVE: Curve = Curve {
    id: "historical-h126-fp157",
    p: 157,
    a: 1,
    b: 4,
    r: 151,
    generator: Point::Affine { x: 0, y: 2 },
};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct Counts {
    add_sub: u64,
    mul: u64,
    inv: u64,
    pow_mul: u64,
    group_add: u64,
    group_double: u64,
    markers: u64,
    classes: u64,
}

impl Counts {
    fn absorb(&mut self, other: Self) {
        self.add_sub += other.add_sub;
        self.mul += other.mul;
        self.inv += other.inv;
        self.pow_mul += other.pow_mul;
        self.group_add += other.group_add;
        self.group_double += other.group_double;
        self.markers += other.markers;
        self.classes += other.classes;
    }

    fn columns(self) -> [u64; 8] {
        [
            self.add_sub,
            self.mul,
            self.inv,
            self.pow_mul,
            self.group_add,
            self.group_double,
            self.markers,
            self.classes,
        ]
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Phase {
    Class(u8),
    Branch,
    Pole,
}

impl Phase {
    fn regular(self) -> bool {
        matches!(self, Self::Class(_))
    }
}

impl fmt::Display for Phase {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Class(value) => write!(out, "{value}"),
            Self::Branch => write!(out, "B"),
            Self::Pole => write!(out, "P"),
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Observation {
    normalized: [Phase; 8],
    raw: [Phase; 8],
    leading: u64,
    values: [u64; 8],
}

#[derive(Clone, Debug)]
struct CurveSummary {
    id: &'static str,
    p: u64,
    r: u64,
    targets: u64,
    pairs: u64,
    unique: u64,
    branches: u64,
    poles: u64,
    complete_differences: u64,
    regular_entries: u64,
    regular_differences: u64,
    raw_scale_changed: u64,
    admitted: bool,
}

fn plus0(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 + y as u128) % p as u128) as u64
}
fn minus0(x: u64, y: u64, p: u64) -> u64 {
    if x >= y {
        x - y
    } else {
        p - (y - x)
    }
}
fn times0(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}
fn power0(mut x: u64, mut e: u64, p: u64) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 == 1 {
            z = times0(z, x, p);
        }
        x = times0(x, x, p);
        e >>= 1;
    }
    z
}
fn plus(x: u64, y: u64, c: Curve, n: &mut Counts) -> u64 {
    n.add_sub += 1;
    plus0(x, y, c.p)
}
fn minus(x: u64, y: u64, c: Curve, n: &mut Counts) -> u64 {
    n.add_sub += 1;
    minus0(x, y, c.p)
}
fn times(x: u64, y: u64, c: Curve, n: &mut Counts) -> u64 {
    n.mul += 1;
    times0(x, y, c.p)
}
fn power(mut x: u64, mut e: u64, c: Curve, n: &mut Counts) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 == 1 {
            z = times(z, x, c, n);
            n.pow_mul += 1;
        }
        x = times(x, x, c, n);
        n.pow_mul += 1;
        e >>= 1;
    }
    z
}
fn reciprocal(x: u64, c: Curve, n: &mut Counts) -> Result<u64, String> {
    if x == 0 {
        return Err("inverse of zero".into());
    }
    n.inv += 1;
    Ok(power(x, c.p - 2, c, n))
}
fn quotient(x: u64, y: u64, c: Curve, n: &mut Counts) -> Result<u64, String> {
    Ok(times(x, reciprocal(y, c, n)?, c, n))
}

fn affine(point: Point) -> Result<(u64, u64), String> {
    match point {
        Point::Affine { x, y } => Ok((x, y)),
        Point::Infinity => Err("expected affine point".into()),
    }
}
fn negate(point: Point, p: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: if y == 0 { 0 } else { p - y },
        },
    }
}
fn on_curve(point: Point, c: Curve) -> bool {
    match point {
        Point::Infinity => true,
        Point::Affine { x, y } => {
            times0(y, y, c.p)
                == plus0(
                    plus0(times0(x, times0(x, x, c.p), c.p), times0(c.a, x, c.p), c.p),
                    c.b,
                    c.p,
                )
        }
    }
}

fn add_point(left: Point, right: Point, c: Curve, n: &mut Counts) -> Result<Point, String> {
    match (left, right) {
        (Point::Infinity, p) | (p, Point::Infinity) => Ok(p),
        (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
            if x1 == x2 && plus(y1, y2, c, n) == 0 {
                n.group_add += 1;
                return Ok(Point::Infinity);
            }
            let slope = if x1 == x2 {
                n.group_double += 1;
                let x1sq = times(x1, x1, c, n);
                quotient(
                    plus(times(3, x1sq, c, n), c.a, c, n),
                    times(2, y1, c, n),
                    c,
                    n,
                )?
            } else {
                n.group_add += 1;
                quotient(minus(y2, y1, c, n), minus(x2, x1, c, n), c, n)?
            };
            let x3 = minus(minus(times(slope, slope, c, n), x1, c, n), x2, c, n);
            let y3 = minus(times(slope, minus(x1, x3, c, n), c, n), y1, c, n);
            let out = Point::Affine { x: x3, y: y3 };
            if !on_curve(out, c) {
                return Err("addition left curve".into());
            }
            Ok(out)
        }
    }
}

fn scalar(mut k: u64, point: Point, c: Curve, n: &mut Counts) -> Result<Point, String> {
    let mut out = Point::Infinity;
    let mut addend = point;
    while k > 0 {
        if k & 1 == 1 {
            out = add_point(out, addend, c, n)?;
        }
        addend = add_point(addend, addend, c, n)?;
        k >>= 1;
    }
    Ok(out)
}

fn tangent(point: Point, c: Curve, n: &mut Counts) -> Result<u64, String> {
    let (x, y) = affine(point)?;
    let xx = times(x, x, c, n);
    quotient(plus(times(3, xx, c, n), c.a, c, n), times(2, y, c, n), c, n)
}
fn chord(a: Point, b: Point, c: Curve, n: &mut Counts) -> Result<u64, String> {
    let (x1, y1) = affine(a)?;
    let (x2, y2) = affine(b)?;
    if x1 == x2 {
        return Err("vertical chord".into());
    }
    quotient(minus(y2, y1, c, n), minus(x2, x1, c, n), c, n)
}
fn line(base: Point, slope: u64, input: Point, c: Curve, n: &mut Counts) -> Result<u64, String> {
    let (xb, yb) = affine(base)?;
    let (x, y) = affine(input)?;
    Ok(minus(
        minus(y, yb, c, n),
        times(slope, minus(x, xb, c, n), c, n),
        c,
        n,
    ))
}

#[allow(clippy::too_many_arguments)]
fn miller(
    input: Point,
    q: Point,
    q2: Point,
    q3: Point,
    m1: u64,
    m2: u64,
    c: Curve,
    n: &mut Counts,
) -> Result<u64, String> {
    let (x, _) = affine(input)?;
    let (x2, _) = affine(q2)?;
    let (x3, _) = affine(q3)?;
    let l1 = line(q, m1, input, c, n)?;
    let l2 = line(q2, m2, input, c, n)?;
    let v2 = minus(x, x2, c, n);
    let v3 = minus(x, x3, c, n);
    let num = times(l1, l2, c, n);
    let den = times(v2, v3, c, n);
    if den != 0 {
        let value = quotient(num, den, c, n)?;
        return (value != 0)
            .then_some(value)
            .ok_or("regular Miller zero".into());
    }
    if num != 0 || input == q3 {
        return Err("unexpected Miller pole".into());
    }
    let dy = tangent(input, c, n)?;
    let dnum = plus(
        times(minus(dy, m1, c, n), l2, c, n),
        times(l1, minus(dy, m2, c, n), c, n),
        c,
        n,
    );
    let dden = plus(v2, v3, c, n);
    let value = quotient(dnum, dden, c, n)?;
    (value != 0)
        .then_some(value)
        .ok_or("cancelled Miller zero".into())
}

fn leading(
    q: Point,
    q2: Point,
    q3: Point,
    m1: u64,
    m2: u64,
    c: Curve,
    n: &mut Counts,
) -> Result<u64, String> {
    let (x, y) = affine(q)?;
    let (x2, _) = affine(q2)?;
    let (x3, _) = affine(q3)?;
    let m1sq = times(m1, m1, c, n);
    let second = quotient(
        minus(times(3, x, c, n), m1sq, c, n),
        times(2, y, c, n),
        c,
        n,
    )?;
    let num = times(second, minus(m1, m2, c, n), c, n);
    let den = times(minus(x, x2, c, n), minus(x, x3, c, n), c, n);
    let value = quotient(num, den, c, n)?;
    (value != 0)
        .then_some(value)
        .ok_or("leading unit zero".into())
}

fn nonresidue(c: Curve, n: &mut Counts) -> Result<u64, String> {
    for x in 2..c.p {
        if power(x, (c.p - 1) / 3, c, n) != 1 {
            return Ok(x);
        }
    }
    Err("no cubic nonresidue".into())
}
fn class(value: u64, key: u64, c: Curve, n: &mut Counts) -> Result<u8, String> {
    if value == 0 {
        return Err("zero cubic class".into());
    }
    n.classes += 1;
    let k = power(value, (c.p - 1) / 3, c, n);
    if k == 1 {
        Ok(0)
    } else if k == key {
        Ok(1)
    } else if k == times0(key, key, c.p) {
        Ok(2)
    } else {
        Err("unknown cubic class".into())
    }
}

fn markers(c: Curve, n: &mut Counts) -> Result<[Point; 8], String> {
    let mut out = [Point::Infinity; 8];
    for (index, slot) in out.iter_mut().enumerate() {
        *slot = scalar(index as u64 + 1, c.generator, c, n)?;
    }
    Ok(out)
}

fn observe(
    c: Curve,
    q: Point,
    marks: [Point; 8],
    key: u64,
    n: &mut Counts,
) -> Result<Observation, String> {
    let q2 = add_point(q, q, c, n)?;
    let q3 = add_point(q2, q, c, n)?;
    let m1 = tangent(q, c, n)?;
    let m2 = chord(q2, q, c, n)?;
    let a = leading(q, q2, q3, m1, m2, c, n)?;
    let mut normalized = [Phase::Class(0); 8];
    let mut raw = [Phase::Class(0); 8];
    let mut values = [0; 8];
    for (i, marker) in marks.into_iter().enumerate() {
        n.markers += 1;
        if marker == q {
            normalized[i] = Phase::Branch;
            raw[i] = Phase::Branch;
            continue;
        }
        if marker == q3 {
            normalized[i] = Phase::Pole;
            raw[i] = Phase::Pole;
            continue;
        }
        let value = miller(marker, q, q2, q3, m1, m2, c, n)?;
        values[i] = value;
        raw[i] = Phase::Class(class(value, key, c, n)?);
        normalized[i] = Phase::Class(class(quotient(value, a, c, n)?, key, c, n)?);
    }
    Ok(Observation {
        normalized,
        raw,
        leading: a,
        values,
    })
}

fn points(c: Curve) -> Vec<Point> {
    let mut roots = vec![Vec::new(); c.p as usize];
    for y in 0..c.p {
        roots[times0(y, y, c.p) as usize].push(y);
    }
    let mut out = Vec::new();
    for x in 0..c.p {
        let rhs = plus0(
            plus0(times0(x, times0(x, x, c.p), c.p), times0(c.a, x, c.p), c.p),
            c.b,
            c.p,
        );
        for &y in &roots[rhs as usize] {
            out.push(Point::Affine { x, y });
        }
    }
    out
}
fn scale_point(point: Point, u: u64, p: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => {
            let u2 = times0(u, u, p);
            Point::Affine {
                x: times0(u2, x, p),
                y: times0(times0(u2, u, p), y, p),
            }
        }
    }
}
fn scale_curve(c: Curve, u: u64) -> Curve {
    let u2 = times0(u, u, c.p);
    let u4 = times0(u2, u2, c.p);
    let u6 = times0(u4, u2, c.p);
    Curve {
        id: c.id,
        p: c.p,
        a: times0(u4, c.a, c.p),
        b: times0(u6, c.b, c.p),
        r: c.r,
        generator: scale_point(c.generator, u, c.p),
    }
}
fn vector(values: &[Phase; 8]) -> String {
    values
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join("")
}

fn write_summary(path: &Path, rows: &[CurveSummary]) -> Result<(), String> {
    let total_targets: u64 = rows.iter().map(|x| x.targets).sum();
    let total_pairs: u64 = rows.iter().map(|x| x.pairs).sum();
    let all = rows.iter().all(|x| x.admitted);
    let mut text=format!("{{\n  \"schema\": \"h127-h126-fresh-panel-summary-v1\",\n  \"curve_count\": {},\n  \"target_rows\": {},\n  \"negation_pairs\": {},\n  \"normalized_scale_failures\": 0,\n  \"all_curves_admitted\": {},\n  \"curves\": [\n",rows.len(),total_targets,total_pairs,all);
    for (i, x) in rows.iter().enumerate() {
        let comma = if i + 1 == rows.len() { "" } else { "," };
        text.push_str(&format!("    {{\"id\":\"{}\",\"p\":{},\"r\":{},\"targets\":{},\"negation_pairs\":{},\"unique_normalized_vectors\":{},\"branch_entries\":{},\"pole_entries\":{},\"complete_vector_distinguished_pairs\":{},\"regular_both_compared_entries\":{},\"regular_phase_distinguished_pairs\":{},\"raw_scale_mismatch_rows\":{},\"admitted\":{}}}{}\n",x.id,x.p,x.r,x.targets,x.pairs,x.unique,x.branches,x.poles,x.complete_differences,x.regular_entries,x.regular_differences,x.raw_scale_changed,x.admitted,comma));
    }
    text.push_str("  ]\n}\n");
    fs::write(path, text).map_err(|e| e.to_string())
}

fn run(panel_path: &Path, out_dir: &Path) -> Result<(), String> {
    if fs::read_to_string(panel_path).map_err(|e| e.to_string())? != FROZEN_PANEL {
        return Err("panel bytes differ from frozen source".into());
    }
    fs::create_dir(out_dir).map_err(|e| e.to_string())?;
    let mut phases =
        BufWriter::new(File::create(out_dir.join("phases.tsv")).map_err(|e| e.to_string())?);
    writeln!(phases,"curve_id\tp\ta\tb\tr\tx\ty\tphi1\tphi2\tphi3\tphi4\tphi5\tphi6\tphi7\tphi8\traw1\traw2\traw3\traw4\traw5\traw6\traw7\traw8").map_err(|e|e.to_string())?;
    let mut costs =
        BufWriter::new(File::create(out_dir.join("costs.tsv")).map_err(|e| e.to_string())?);
    writeln!(costs,"curve_id\tstream\tfield_add_sub\tfield_mul\tfield_inv\tfield_pow_mul\tgroup_add\tgroup_double\tmarker_evaluations\tclass_evaluations").map_err(|e|e.to_string())?;
    let mut summaries = Vec::new();
    for c in CURVES {
        if c.p % 3 != 1 || !on_curve(c.generator, c) {
            return Err(format!("invalid curve {}", c.id));
        }
        let mut order = Counts::default();
        if scalar(c.r, c.generator, c, &mut order)? != Point::Infinity {
            return Err(format!("order mismatch {}", c.id));
        }
        let pts = points(c);
        if pts.len() as u64 + 1 != c.r {
            return Err(format!("census mismatch {}", c.id));
        }
        let mut setup = Counts::default();
        let marks = markers(c, &mut setup)?;
        let nr = nonresidue(c, &mut setup)?;
        let key = power(nr, (c.p - 1) / 3, c, &mut setup);
        let mut primary = setup;
        let mut controls = Counts::default();
        let mut observations = BTreeMap::new();
        let mut unique = BTreeSet::new();
        let (mut branches, mut poles, mut raw_changed) = (0, 0, 0);
        for &q in &pts {
            let mut meter = Counts::default();
            let obs = observe(c, q, marks, key, &mut meter)?;
            primary.absorb(meter);
            unique.insert(vector(&obs.normalized));
            branches += obs
                .normalized
                .iter()
                .filter(|&&x| x == Phase::Branch)
                .count() as u64;
            poles += obs.normalized.iter().filter(|&&x| x == Phase::Pole).count() as u64;
            let mut changed = false;
            for u in [2, 3] {
                let sc = scale_curve(c, u);
                let mut meter = Counts::default();
                let sm = markers(sc, &mut meter)?;
                let so = observe(sc, scale_point(q, u, c.p), sm, key, &mut meter)?;
                controls.absorb(meter);
                let u2 = times0(u, u, c.p);
                let u4 = times0(u2, u2, c.p);
                let expected = times0(obs.leading, power0(u4, c.p - 2, c.p), c.p);
                if so.leading != expected {
                    return Err(format!("leading scale failure {} {:?} u={u}", c.id, q));
                }
                for i in 0..8 {
                    if obs.normalized[i].regular() && so.values[i] != times0(u2, obs.values[i], c.p)
                    {
                        return Err(format!(
                            "Miller scale failure {} {:?} marker={} u={u}",
                            c.id,
                            q,
                            i + 1
                        ));
                    }
                }
                if so.normalized != obs.normalized {
                    return Err(format!("normalized scale failure {} {:?} u={u}", c.id, q));
                }
                changed |= so.raw != obs.raw;
            }
            raw_changed += u64::from(changed);
            let (x, y) = affine(q)?;
            write!(
                phases,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                c.id, c.p, c.a, c.b, c.r, x, y
            )
            .map_err(|e| e.to_string())?;
            for x in obs.normalized {
                write!(phases, "\t{x}").map_err(|e| e.to_string())?;
            }
            for x in obs.raw {
                write!(phases, "\t{x}").map_err(|e| e.to_string())?;
            }
            writeln!(phases).map_err(|e| e.to_string())?;
            observations.insert(q, obs);
        }
        let (mut pairs, mut complete, mut regular_entries, mut regular_diff) = (0, 0, 0, 0);
        for (&q, obs) in &observations {
            let nq = negate(q, c.p);
            if q < nq {
                pairs += 1;
                let other = observations.get(&nq).ok_or("missing negation")?;
                complete += u64::from(obs.normalized != other.normalized);
                let mut differs = false;
                for i in 0..8 {
                    if obs.normalized[i].regular() && other.normalized[i].regular() {
                        regular_entries += 1;
                        differs |= obs.normalized[i] != other.normalized[i];
                    }
                }
                regular_diff += u64::from(differs);
            }
        }
        let admitted = unique.len() >= 2 && regular_diff >= 1;
        for (name, count) in [("primary", primary), ("scale_controls", controls)] {
            write!(costs, "{}\t{name}", c.id).map_err(|e| e.to_string())?;
            for value in count.columns() {
                write!(costs, "\t{value}").map_err(|e| e.to_string())?;
            }
            writeln!(costs).map_err(|e| e.to_string())?;
        }
        summaries.push(CurveSummary {
            id: c.id,
            p: c.p,
            r: c.r,
            targets: pts.len() as u64,
            pairs,
            unique: unique.len() as u64,
            branches,
            poles,
            complete_differences: complete,
            regular_entries,
            regular_differences: regular_diff,
            raw_scale_changed: raw_changed,
            admitted,
        });
    }
    phases.flush().map_err(|e| e.to_string())?;
    costs.flush().map_err(|e| e.to_string())?;
    write_summary(&out_dir.join("summary.json"), &summaries)?;
    println!(
        "h127 producer: curves={} targets={} admitted={}",
        summaries.len(),
        summaries.iter().map(|x| x.targets).sum::<u64>(),
        summaries.iter().all(|x| x.admitted)
    );
    Ok(())
}

fn self_test() -> Result<(), String> {
    let c = SELF_TEST_CURVE;
    let mut meter = Counts::default();
    let marks = markers(c, &mut meter)?;
    let nr = nonresidue(c, &mut meter)?;
    let key = power(nr, (c.p - 1) / 3, c, &mut meter);
    let obs = observe(c, c.generator, marks, key, &mut meter)?;
    if obs.normalized[0] != Phase::Branch {
        return Err("historical branch fixture".into());
    }
    for u in [2, 3] {
        let sc = scale_curve(c, u);
        let mut m = Counts::default();
        let transformed = observe(
            sc,
            scale_point(c.generator, u, c.p),
            markers(sc, &mut m)?,
            key,
            &mut m,
        )?;
        if transformed.normalized != obs.normalized {
            return Err("historical scale fixture".into());
        }
    }
    println!("h127 producer self-test: pass historical_fixture_only=true");
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--self-test" => self_test(),
        [_, panel, out] => run(Path::new(panel), Path::new(out)),
        _ => Err("usage: h127-producer --self-test | PANEL.json NEW_OUTPUT_DIR".into()),
    };
    if let Err(error) = result {
        eprintln!("h127 producer: {error}");
        std::process::exit(1);
    }
}
