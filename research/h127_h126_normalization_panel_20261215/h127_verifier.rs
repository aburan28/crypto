use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;

const PANEL_BYTES: &str = include_str!("H127_FRESH_PANEL.json");

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Element {
    Zero,
    Finite { x: u64, y: u64 },
}

#[derive(Clone, Copy)]
struct Model {
    name: &'static str,
    modulus: u64,
    aa: u64,
    bb: u64,
    order: u64,
    base: Element,
}

const MODELS: [Model; 5] = [
    Model {
        name: "h127-fp211-a1-b1-r223",
        modulus: 211,
        aa: 1,
        bb: 1,
        order: 223,
        base: Element::Finite { x: 0, y: 1 },
    },
    Model {
        name: "h127-fp223-a1-b25-r199",
        modulus: 223,
        aa: 1,
        bb: 25,
        order: 199,
        base: Element::Finite { x: 0, y: 5 },
    },
    Model {
        name: "h127-fp229-a1-b44-r239",
        modulus: 229,
        aa: 1,
        bb: 44,
        order: 239,
        base: Element::Finite { x: 0, y: 68 },
    },
    Model {
        name: "h127-fp241-a1-b22-r227",
        modulus: 241,
        aa: 1,
        bb: 22,
        order: 227,
        base: Element::Finite { x: 1, y: 54 },
    },
    Model {
        name: "h127-fp271-a1-b19-r281",
        modulus: 271,
        aa: 1,
        bb: 19,
        order: 281,
        base: Element::Finite { x: 3, y: 7 },
    },
];

const TEST_MODEL: Model = Model {
    name: "historical-h126-fp157",
    modulus: 157,
    aa: 1,
    bb: 4,
    order: 151,
    base: Element::Finite { x: 0, y: 2 },
};

#[derive(Clone, Copy, Default, Eq, PartialEq)]
struct Meter {
    add: u64,
    mul: u64,
    inv: u64,
    pow: u64,
    ga: u64,
    gd: u64,
    marker: u64,
    class: u64,
}
impl Meter {
    fn merge(&mut self, x: Self) {
        self.add += x.add;
        self.mul += x.mul;
        self.inv += x.inv;
        self.pow += x.pow;
        self.ga += x.ga;
        self.gd += x.gd;
        self.marker += x.marker;
        self.class += x.class;
    }
    fn values(self) -> [u64; 8] {
        [
            self.add,
            self.mul,
            self.inv,
            self.pow,
            self.ga,
            self.gd,
            self.marker,
            self.class,
        ]
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Mark {
    Cube(u8),
    Branch,
    Pole,
}
impl Mark {
    fn regular(self) -> bool {
        matches!(self, Self::Cube(_))
    }
    fn text(self) -> String {
        match self {
            Self::Cube(x) => x.to_string(),
            Self::Branch => "B".into(),
            Self::Pole => "P".into(),
        }
    }
}

#[derive(Clone, Eq, PartialEq)]
struct Fingerprint {
    phase: [Mark; 8],
    raw: [Mark; 8],
    leading: u64,
    values: [u64; 8],
}

#[derive(Clone)]
struct RowStats {
    name: &'static str,
    p: u64,
    r: u64,
    targets: u64,
    pairs: u64,
    unique: u64,
    branches: u64,
    poles: u64,
    complete: u64,
    regular_entries: u64,
    regular_pairs: u64,
    raw_changed: u64,
    admitted: bool,
}

fn sum0(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}
fn diff0(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}
fn prod0(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn exp0(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut z = 1;
    while e != 0 {
        if e & 1 == 1 {
            z = prod0(z, a, p);
        }
        a = prod0(a, a, p);
        e >>= 1;
    }
    z
}
fn sum(a: u64, b: u64, m: Model, n: &mut Meter) -> u64 {
    n.add += 1;
    sum0(a, b, m.modulus)
}
fn diff(a: u64, b: u64, m: Model, n: &mut Meter) -> u64 {
    n.add += 1;
    diff0(a, b, m.modulus)
}
fn prod(a: u64, b: u64, m: Model, n: &mut Meter) -> u64 {
    n.mul += 1;
    prod0(a, b, m.modulus)
}
fn exp(mut a: u64, mut e: u64, m: Model, n: &mut Meter) -> u64 {
    let mut z = 1;
    while e != 0 {
        if e & 1 == 1 {
            z = prod(z, a, m, n);
            n.pow += 1;
        }
        a = prod(a, a, m, n);
        n.pow += 1;
        e >>= 1;
    }
    z
}
fn inverse(a: u64, m: Model, n: &mut Meter) -> Result<u64, String> {
    if a == 0 {
        return Err("verifier inverse zero".into());
    }
    n.inv += 1;
    Ok(exp(a, m.modulus - 2, m, n))
}
fn ratio(a: u64, b: u64, m: Model, n: &mut Meter) -> Result<u64, String> {
    Ok(prod(a, inverse(b, m, n)?, m, n))
}
fn coords(a: Element) -> Result<(u64, u64), String> {
    match a {
        Element::Finite { x, y } => Ok((x, y)),
        Element::Zero => Err("verifier expected finite".into()),
    }
}
fn opposite(a: Element, p: u64) -> Element {
    match a {
        Element::Zero => Element::Zero,
        Element::Finite { x, y } => Element::Finite {
            x,
            y: if y == 0 { 0 } else { p - y },
        },
    }
}
fn belongs(a: Element, m: Model) -> bool {
    match a {
        Element::Zero => true,
        Element::Finite { x, y } => {
            prod0(y, y, m.modulus)
                == sum0(
                    sum0(
                        prod0(x, prod0(x, x, m.modulus), m.modulus),
                        prod0(m.aa, x, m.modulus),
                        m.modulus,
                    ),
                    m.bb,
                    m.modulus,
                )
        }
    }
}

fn compose(left: Element, right: Element, m: Model, n: &mut Meter) -> Result<Element, String> {
    match (left, right) {
        (Element::Zero, x) | (x, Element::Zero) => Ok(x),
        (Element::Finite { x: x1, y: y1 }, Element::Finite { x: x2, y: y2 }) => {
            if x1 == x2 && sum(y1, y2, m, n) == 0 {
                n.ga += 1;
                return Ok(Element::Zero);
            }
            let slope = if x1 == x2 {
                n.gd += 1;
                let sq = prod(x1, x1, m, n);
                let triple = prod(3, sq, m, n);
                let numerator = sum(triple, m.aa, m, n);
                let denominator = prod(2, y1, m, n);
                ratio(numerator, denominator, m, n)?
            } else {
                n.ga += 1;
                let numerator = diff(y2, y1, m, n);
                let denominator = diff(x2, x1, m, n);
                ratio(numerator, denominator, m, n)?
            };
            let ss = prod(slope, slope, m, n);
            let first = diff(ss, x1, m, n);
            let x3 = diff(first, x2, m, n);
            let dx = diff(x1, x3, m, n);
            let sd = prod(slope, dx, m, n);
            let y3 = diff(sd, y1, m, n);
            let out = Element::Finite { x: x3, y: y3 };
            if !belongs(out, m) {
                return Err("verifier compose left model".into());
            }
            Ok(out)
        }
    }
}
fn multiple(mut k: u64, point: Element, m: Model, n: &mut Meter) -> Result<Element, String> {
    let mut out = Element::Zero;
    let mut step = point;
    while k != 0 {
        if k & 1 == 1 {
            out = compose(out, step, m, n)?;
        }
        step = compose(step, step, m, n)?;
        k >>= 1;
    }
    Ok(out)
}
fn tangent(point: Element, m: Model, n: &mut Meter) -> Result<u64, String> {
    let (x, y) = coords(point)?;
    let xx = prod(x, x, m, n);
    let three = prod(3, xx, m, n);
    let numerator = sum(three, m.aa, m, n);
    let denominator = prod(2, y, m, n);
    ratio(numerator, denominator, m, n)
}
fn chord(a: Element, b: Element, m: Model, n: &mut Meter) -> Result<u64, String> {
    let (x1, y1) = coords(a)?;
    let (x2, y2) = coords(b)?;
    if x1 == x2 {
        return Err("verifier vertical chord".into());
    }
    let numerator = diff(y2, y1, m, n);
    let denominator = diff(x2, x1, m, n);
    ratio(numerator, denominator, m, n)
}
fn line(base: Element, slope: u64, input: Element, m: Model, n: &mut Meter) -> Result<u64, String> {
    let (xb, yb) = coords(base)?;
    let (x, y) = coords(input)?;
    let dx = diff(x, xb, m, n);
    let term = prod(slope, dx, m, n);
    Ok(diff(diff(y, yb, m, n), term, m, n))
}

#[allow(clippy::too_many_arguments)]
fn evaluate(
    input: Element,
    q: Element,
    q2: Element,
    q3: Element,
    m1: u64,
    m2: u64,
    m: Model,
    n: &mut Meter,
) -> Result<u64, String> {
    let (x, _) = coords(input)?;
    let (x2, _) = coords(q2)?;
    let (x3, _) = coords(q3)?;
    let l1 = line(q, m1, input, m, n)?;
    let l2 = line(q2, m2, input, m, n)?;
    let v2 = diff(x, x2, m, n);
    let v3 = diff(x, x3, m, n);
    let numerator = prod(l1, l2, m, n);
    let denominator = prod(v2, v3, m, n);
    if denominator != 0 {
        let value = ratio(numerator, denominator, m, n)?;
        return (value != 0)
            .then_some(value)
            .ok_or("verifier regular zero".into());
    }
    if numerator != 0 || input == q3 {
        return Err("verifier unexpected pole".into());
    }
    let dy = tangent(input, m, n)?;
    let d1 = diff(dy, m1, m, n);
    let d2 = diff(dy, m2, m, n);
    let dl1 = prod(d1, l2, m, n);
    let dl2 = prod(l1, d2, m, n);
    let dnum = sum(dl1, dl2, m, n);
    let dden = sum(v2, v3, m, n);
    let value = ratio(dnum, dden, m, n)?;
    (value != 0)
        .then_some(value)
        .ok_or("verifier cancelled zero".into())
}
fn local_unit(
    q: Element,
    q2: Element,
    q3: Element,
    m1: u64,
    m2: u64,
    m: Model,
    n: &mut Meter,
) -> Result<u64, String> {
    let (x, y) = coords(q)?;
    let (x2, _) = coords(q2)?;
    let (x3, _) = coords(q3)?;
    let square = prod(m1, m1, m, n);
    let triple = prod(3, x, m, n);
    let numerator = diff(triple, square, m, n);
    let denominator = prod(2, y, m, n);
    let second = ratio(numerator, denominator, m, n)?;
    let slope_diff = diff(m1, m2, m, n);
    let top = prod(second, slope_diff, m, n);
    let v2 = diff(x, x2, m, n);
    let v3 = diff(x, x3, m, n);
    let bottom = prod(v2, v3, m, n);
    let value = ratio(top, bottom, m, n)?;
    (value != 0)
        .then_some(value)
        .ok_or("verifier local unit zero".into())
}
fn least_non_cube(m: Model, n: &mut Meter) -> Result<u64, String> {
    for x in 2..m.modulus {
        if exp(x, (m.modulus - 1) / 3, m, n) != 1 {
            return Ok(x);
        }
    }
    Err("verifier nonresidue missing".into())
}
fn cube_class(value: u64, key: u64, m: Model, n: &mut Meter) -> Result<u8, String> {
    if value == 0 {
        return Err("verifier zero class".into());
    }
    n.class += 1;
    let got = exp(value, (m.modulus - 1) / 3, m, n);
    if got == 1 {
        Ok(0)
    } else if got == key {
        Ok(1)
    } else if got == prod0(key, key, m.modulus) {
        Ok(2)
    } else {
        Err("verifier class key".into())
    }
}
fn public_markers(m: Model, n: &mut Meter) -> Result<[Element; 8], String> {
    let mut out = [Element::Zero; 8];
    for (i, slot) in out.iter_mut().enumerate() {
        *slot = multiple(i as u64 + 1, m.base, m, n)?;
    }
    Ok(out)
}
fn fingerprint(
    m: Model,
    q: Element,
    marks: [Element; 8],
    key: u64,
    n: &mut Meter,
) -> Result<Fingerprint, String> {
    let q2 = compose(q, q, m, n)?;
    let q3 = compose(q2, q, m, n)?;
    let m1 = tangent(q, m, n)?;
    let m2 = chord(q2, q, m, n)?;
    let leading = local_unit(q, q2, q3, m1, m2, m, n)?;
    let mut phase = [Mark::Cube(0); 8];
    let mut raw = [Mark::Cube(0); 8];
    let mut values = [0; 8];
    for (i, marker) in marks.into_iter().enumerate() {
        n.marker += 1;
        if marker == q {
            phase[i] = Mark::Branch;
            raw[i] = Mark::Branch;
            continue;
        }
        if marker == q3 {
            phase[i] = Mark::Pole;
            raw[i] = Mark::Pole;
            continue;
        }
        let value = evaluate(marker, q, q2, q3, m1, m2, m, n)?;
        values[i] = value;
        raw[i] = Mark::Cube(cube_class(value, key, m, n)?);
        let normalized = ratio(value, leading, m, n)?;
        phase[i] = Mark::Cube(cube_class(normalized, key, m, n)?);
    }
    Ok(Fingerprint {
        phase,
        raw,
        leading,
        values,
    })
}
fn all_points(m: Model) -> Vec<Element> {
    let mut roots = vec![Vec::new(); m.modulus as usize];
    for y in 0..m.modulus {
        roots[prod0(y, y, m.modulus) as usize].push(y);
    }
    let mut out = Vec::new();
    for x in 0..m.modulus {
        let cube = prod0(x, prod0(x, x, m.modulus), m.modulus);
        let linear = prod0(m.aa, x, m.modulus);
        let rhs = sum0(sum0(cube, linear, m.modulus), m.bb, m.modulus);
        for &y in &roots[rhs as usize] {
            out.push(Element::Finite { x, y });
        }
    }
    out
}
fn transform_element(point: Element, u: u64, p: u64) -> Element {
    match point {
        Element::Zero => Element::Zero,
        Element::Finite { x, y } => {
            let u2 = prod0(u, u, p);
            let u3 = prod0(u2, u, p);
            Element::Finite {
                x: prod0(u2, x, p),
                y: prod0(u3, y, p),
            }
        }
    }
}
fn transform_model(m: Model, u: u64) -> Model {
    let u2 = prod0(u, u, m.modulus);
    let u4 = prod0(u2, u2, m.modulus);
    let u6 = prod0(u4, u2, m.modulus);
    Model {
        name: m.name,
        modulus: m.modulus,
        aa: prod0(u4, m.aa, m.modulus),
        bb: prod0(u6, m.bb, m.modulus),
        order: m.order,
        base: transform_element(m.base, u, m.modulus),
    }
}
fn marks_text(values: &[Mark; 8]) -> String {
    values.iter().map(|x| x.text()).collect::<Vec<_>>().join("")
}

fn parse_phase(value: &str) -> Result<Mark, String> {
    match value {
        "B" => Ok(Mark::Branch),
        "P" => Ok(Mark::Pole),
        "0" => Ok(Mark::Cube(0)),
        "1" => Ok(Mark::Cube(1)),
        "2" => Ok(Mark::Cube(2)),
        _ => Err(format!("invalid phase {value}")),
    }
}
fn expected_summary(rows: &[RowStats]) -> String {
    let total: u64 = rows.iter().map(|x| x.targets).sum();
    let pairs: u64 = rows.iter().map(|x| x.pairs).sum();
    let all = rows.iter().all(|x| x.admitted);
    let mut out=format!("{{\n  \"schema\": \"h127-h126-fresh-panel-summary-v1\",\n  \"curve_count\": {},\n  \"target_rows\": {},\n  \"negation_pairs\": {},\n  \"normalized_scale_failures\": 0,\n  \"all_curves_admitted\": {},\n  \"curves\": [\n",rows.len(),total,pairs,all);
    for (i, x) in rows.iter().enumerate() {
        let comma = if i + 1 == rows.len() { "" } else { "," };
        out.push_str(&format!("    {{\"id\":\"{}\",\"p\":{},\"r\":{},\"targets\":{},\"negation_pairs\":{},\"unique_normalized_vectors\":{},\"branch_entries\":{},\"pole_entries\":{},\"complete_vector_distinguished_pairs\":{},\"regular_both_compared_entries\":{},\"regular_phase_distinguished_pairs\":{},\"raw_scale_mismatch_rows\":{},\"admitted\":{}}}{}\n",x.name,x.p,x.r,x.targets,x.pairs,x.unique,x.branches,x.poles,x.complete,x.regular_entries,x.regular_pairs,x.raw_changed,x.admitted,comma));
    }
    out.push_str("  ]\n}\n");
    out
}

fn verify(panel: &Path, output: &Path) -> Result<(), String> {
    if fs::read_to_string(panel).map_err(|e| e.to_string())? != PANEL_BYTES {
        return Err("verifier panel bytes mismatch".into());
    }
    let phase_text = fs::read_to_string(output.join("phases.tsv")).map_err(|e| e.to_string())?;
    let mut lines = phase_text.lines();
    let header = lines.next().ok_or("phase header missing")?;
    if header!="curve_id\tp\ta\tb\tr\tx\ty\tphi1\tphi2\tphi3\tphi4\tphi5\tphi6\tphi7\tphi8\traw1\traw2\traw3\traw4\traw5\traw6\traw7\traw8"{return Err("phase header mismatch".into());}
    let mut phase_rows =
        BTreeMap::<(&str, u64, u64), (u64, u64, u64, u64, [Mark; 8], [Mark; 8])>::new();
    for line in lines {
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 23 {
            return Err("phase column count".into());
        }
        let key = (
            f[0],
            f[5].parse().map_err(|_| "phase x")?,
            f[6].parse().map_err(|_| "phase y")?,
        );
        let mut normalized = [Mark::Cube(0); 8];
        let mut raw = [Mark::Cube(0); 8];
        for i in 0..8 {
            normalized[i] = parse_phase(f[7 + i])?;
            raw[i] = parse_phase(f[15 + i])?;
        }
        let parameters = (
            f[1].parse().map_err(|_| "phase p")?,
            f[2].parse().map_err(|_| "phase a")?,
            f[3].parse().map_err(|_| "phase b")?,
            f[4].parse().map_err(|_| "phase r")?,
        );
        if phase_rows
            .insert(
                key,
                (
                    parameters.0,
                    parameters.1,
                    parameters.2,
                    parameters.3,
                    normalized,
                    raw,
                ),
            )
            .is_some()
        {
            return Err("duplicate phase row".into());
        }
    }
    let mut cost_expected=String::from("curve_id\tstream\tfield_add_sub\tfield_mul\tfield_inv\tfield_pow_mul\tgroup_add\tgroup_double\tmarker_evaluations\tclass_evaluations\n");
    let mut summaries = Vec::new();
    let mut checked = 0_u64;
    for m in MODELS {
        if !belongs(m.base, m) {
            return Err(format!("bad model {}", m.name));
        }
        let mut order_meter = Meter::default();
        if multiple(m.order, m.base, m, &mut order_meter)? != Element::Zero {
            return Err(format!("order mismatch {}", m.name));
        }
        let points = all_points(m);
        if points.len() as u64 + 1 != m.order {
            return Err(format!("census mismatch {}", m.name));
        }
        let mut setup = Meter::default();
        let marks = public_markers(m, &mut setup)?;
        let nr = least_non_cube(m, &mut setup)?;
        let key = exp(nr, (m.modulus - 1) / 3, m, &mut setup);
        let mut primary = setup;
        let mut controls = Meter::default();
        let mut observed = BTreeMap::new();
        let mut unique = BTreeSet::new();
        let (mut branches, mut poles, mut raw_changed) = (0, 0, 0);
        for &q in &points {
            let mut meter = Meter::default();
            let fp = fingerprint(m, q, marks, key, &mut meter)?;
            primary.merge(meter);
            let (x, y) = coords(q)?;
            let recorded = phase_rows
                .remove(&(m.name, x, y))
                .ok_or_else(|| format!("missing row {} {x} {y}", m.name))?;
            if (recorded.0, recorded.1, recorded.2, recorded.3) != (m.modulus, m.aa, m.bb, m.order)
            {
                return Err(format!("curve parameters mismatch {} {x} {y}", m.name));
            }
            if recorded.4 != fp.phase || recorded.5 != fp.raw {
                return Err(format!("phase mismatch {} {x} {y}", m.name));
            }
            unique.insert(marks_text(&fp.phase));
            branches += fp.phase.iter().filter(|&&z| z == Mark::Branch).count() as u64;
            poles += fp.phase.iter().filter(|&&z| z == Mark::Pole).count() as u64;
            let mut changed = false;
            for u in [2, 3] {
                let tm = transform_model(m, u);
                let mut control = Meter::default();
                let tmarks = public_markers(tm, &mut control)?;
                let tfp = fingerprint(
                    tm,
                    transform_element(q, u, m.modulus),
                    tmarks,
                    key,
                    &mut control,
                )?;
                controls.merge(control);
                let u2 = prod0(u, u, m.modulus);
                let u4 = prod0(u2, u2, m.modulus);
                if tfp.leading != prod0(fp.leading, exp0(u4, m.modulus - 2, m.modulus), m.modulus) {
                    return Err("verifier leading law".into());
                }
                for i in 0..8 {
                    if fp.phase[i].regular() && tfp.values[i] != prod0(u2, fp.values[i], m.modulus)
                    {
                        return Err("verifier Miller law".into());
                    }
                }
                if tfp.phase != fp.phase {
                    return Err("verifier normalized scale law".into());
                }
                changed |= tfp.raw != fp.raw;
            }
            raw_changed += u64::from(changed);
            observed.insert(q, fp);
            checked += 1;
        }
        let (mut pairs, mut complete, mut regular_entries, mut regular_pairs) = (0, 0, 0, 0);
        for (&q, fp) in &observed {
            let other_key = opposite(q, m.modulus);
            if q < other_key {
                pairs += 1;
                let other = observed.get(&other_key).ok_or("verifier negation row")?;
                complete += u64::from(fp.phase != other.phase);
                let mut differs = false;
                for i in 0..8 {
                    if fp.phase[i].regular() && other.phase[i].regular() {
                        regular_entries += 1;
                        differs |= fp.phase[i] != other.phase[i];
                    }
                }
                regular_pairs += u64::from(differs);
            }
        }
        let admitted = unique.len() >= 2 && regular_pairs >= 1;
        for (name, meter) in [("primary", primary), ("scale_controls", controls)] {
            cost_expected.push_str(&format!("{}\t{name}", m.name));
            for value in meter.values() {
                cost_expected.push_str(&format!("\t{value}"));
            }
            cost_expected.push('\n');
        }
        summaries.push(RowStats {
            name: m.name,
            p: m.modulus,
            r: m.order,
            targets: points.len() as u64,
            pairs,
            unique: unique.len() as u64,
            branches,
            poles,
            complete,
            regular_entries,
            regular_pairs,
            raw_changed,
            admitted,
        });
    }
    if !phase_rows.is_empty() {
        return Err("unconsumed phase rows".into());
    }
    if fs::read_to_string(output.join("costs.tsv")).map_err(|e| e.to_string())? != cost_expected {
        return Err("cost ledger mismatch".into());
    }
    if fs::read_to_string(output.join("summary.json")).map_err(|e| e.to_string())?
        != expected_summary(&summaries)
    {
        return Err("summary mismatch".into());
    }
    println!(
        "h127 verifier: curves={} rows={} pass",
        summaries.len(),
        checked
    );
    Ok(())
}

fn self_test() -> Result<(), String> {
    let m = TEST_MODEL;
    let mut meter = Meter::default();
    let marks = public_markers(m, &mut meter)?;
    let nr = least_non_cube(m, &mut meter)?;
    let key = exp(nr, (m.modulus - 1) / 3, m, &mut meter);
    let fp = fingerprint(m, m.base, marks, key, &mut meter)?;
    if fp.phase[0] != Mark::Branch {
        return Err("verifier historical branch".into());
    }
    println!("h127 verifier self-test: pass historical_fixture_only=true");
    Ok(())
}
fn main() {
    let args: Vec<String> = env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--self-test" => self_test(),
        [_, panel, out] => verify(Path::new(panel), Path::new(out)),
        _ => Err("usage: h127-verifier --self-test | PANEL.json OUTPUT_DIR".into()),
    };
    if let Err(error) = result {
        eprintln!("h127 verifier: {error}");
        std::process::exit(1);
    }
}
