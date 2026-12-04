//! Independent exact E40 m8 toy census replay.
//! Roots are found by direct field scanning; group sums use Jacobian formulas.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::Path;

#[derive(Clone, Copy)]
struct F {
    p: u64,
}

impl F {
    fn add(self, a: u64, b: u64) -> u64 {
        (a + b) % self.p
    }
    fn sub(self, a: u64, b: u64) -> u64 {
        (a + self.p - b) % self.p
    }
    fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(self, mut a: u64, mut n: u64) -> u64 {
        let mut out = 1;
        while n > 0 {
            if n & 1 != 0 {
                out = self.mul(out, a);
            }
            a = self.mul(a, a);
            n >>= 1;
        }
        out
    }
    fn inv(self, a: u64) -> Result<u64, String> {
        if a == 0 {
            Err("zero inverse".into())
        } else {
            Ok(self.pow(a, self.p - 2))
        }
    }
    fn curve(self, x: u64) -> u64 {
        self.add(
            self.sub(self.mul(self.mul(x, x), x), self.mul(3, x)),
            40 % self.p,
        )
    }
    fn sqrt(self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if self.pow(a, (self.p - 1) / 2) != 1 {
            return None;
        }
        let y = self.pow(a, (self.p + 1) / 4);
        (self.mul(y, y) == a).then_some(y.min(self.p - y))
    }
    fn dickson(self, mut x: u64, mut degree: u64) -> u64 {
        while degree > 1 {
            x = self.sub(self.mul(x, x), 2);
            degree >>= 1;
        }
        x
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
enum Point {
    O,
    A { x: u64, y: u64 },
}

impl Point {
    fn neg(self, f: F) -> Self {
        match self {
            Self::O => Self::O,
            Self::A { x, y } => Self::A {
                x,
                y: if y == 0 { 0 } else { f.p - y },
            },
        }
    }
    fn on_curve(self, f: F) -> bool {
        match self {
            Self::O => true,
            Self::A { x, y } => x < f.p && y < f.p && f.mul(y, y) == f.curve(x),
        }
    }
    fn json(self) -> Value {
        match self {
            Self::O => Value::Null,
            Self::A { x, y } => json!({"x":x,"y":y}),
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct J {
    x: u64,
    y: u64,
    z: u64,
}

impl J {
    fn o() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }
    fn from(a: Point) -> Self {
        match a {
            Point::O => Self::o(),
            Point::A { x, y } => Self { x, y, z: 1 },
        }
    }
    fn to(self, f: F) -> Result<Point, String> {
        if self.z == 0 {
            return Ok(Point::O);
        }
        let zi = f.inv(self.z)?;
        let zi2 = f.mul(zi, zi);
        let zi3 = f.mul(zi2, zi);
        Ok(Point::A {
            x: f.mul(self.x, zi2),
            y: f.mul(self.y, zi3),
        })
    }
    fn dbl(self, f: F) -> Self {
        if self.z == 0 || self.y == 0 {
            return Self::o();
        }
        let xx = f.mul(self.x, self.x);
        let yy = f.mul(self.y, self.y);
        let yyyy = f.mul(yy, yy);
        let zz = f.mul(self.z, self.z);
        let s = f.mul(
            2,
            f.sub(f.sub(f.mul(f.add(self.x, yy), f.add(self.x, yy)), xx), yyyy),
        );
        let m = f.sub(f.mul(3, xx), f.mul(3, f.mul(zz, zz)));
        let x = f.sub(f.mul(m, m), f.mul(2, s));
        let y = f.sub(f.mul(m, f.sub(s, x)), f.mul(8, yyyy));
        let z = f.sub(
            f.sub(f.mul(f.add(self.y, self.z), f.add(self.y, self.z)), yy),
            zz,
        );
        Self { x, y, z }
    }
    fn add(self, other: Self, f: F) -> Self {
        if self.z == 0 {
            return other;
        }
        if other.z == 0 {
            return self;
        }
        let z1z1 = f.mul(self.z, self.z);
        let z2z2 = f.mul(other.z, other.z);
        let u1 = f.mul(self.x, z2z2);
        let u2 = f.mul(other.x, z1z1);
        let s1 = f.mul(self.y, f.mul(other.z, z2z2));
        let s2 = f.mul(other.y, f.mul(self.z, z1z1));
        if u1 == u2 {
            return if s1 == s2 { self.dbl(f) } else { Self::o() };
        }
        let h = f.sub(u2, u1);
        let i = f.mul(f.mul(2, h), f.mul(2, h));
        let j = f.mul(h, i);
        let r = f.mul(2, f.sub(s2, s1));
        let v = f.mul(u1, i);
        let x = f.sub(f.sub(f.mul(r, r), j), f.mul(2, v));
        let y = f.sub(f.mul(r, f.sub(v, x)), f.mul(2, f.mul(s1, j)));
        let z = f.mul(
            f.sub(
                f.sub(f.mul(f.add(self.z, other.z), f.add(self.z, other.z)), z1z1),
                z2z2,
            ),
            h,
        );
        Self { x, y, z }
    }
    fn add_affine(self, q: Point, f: F) -> Self {
        self.add(Self::from(q), f)
    }
}

fn sum(points: impl IntoIterator<Item = Point>, f: F) -> Result<Point, String> {
    let mut acc = J::o();
    for point in points {
        acc = acc.add_affine(point, f);
    }
    acc.to(f)
}

fn scalar(point: Point, mut n: u64, f: F) -> Result<Point, String> {
    let mut acc = J::o();
    let mut base = J::from(point);
    while n > 0 {
        if n & 1 != 0 {
            acc = acc.add(base, f);
        }
        base = base.dbl(f);
        n >>= 1;
    }
    acc.to(f)
}

fn roots_and_base(f: F, b: u64) -> Result<Vec<Point>, String> {
    if f.p % 4 != 3 || !b.is_power_of_two() || !(f.p + 1).is_multiple_of(4 * b) {
        return Err("ineligible prime/Dickson order".into());
    }
    let mut roots = 0;
    let mut base = Vec::new();
    for x in 0..f.p {
        if f.dickson(x, b) == 0 {
            roots += 1;
            if let Some(y) = f.sqrt(f.curve(x)) {
                base.push(Point::A { x, y });
            }
        }
    }
    if roots != b {
        return Err(format!(
            "direct Dickson root count {roots} differs from {b}"
        ));
    }
    Ok(base)
}

fn curve_order(f: F) -> u64 {
    let mut n = 1;
    for x in 0..f.p {
        let a = f.curve(x);
        n += if a == 0 {
            1
        } else if f.pow(a, (f.p - 1) / 2) == 1 {
            2
        } else {
            0
        };
    }
    n
}

fn largest_prime_divisor(mut n: u64) -> u64 {
    let mut largest = 1;
    let mut d = 2;
    while d * d <= n {
        while n.is_multiple_of(d) {
            largest = d;
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        largest = n;
    }
    largest
}

fn generator(f: F, n: u64, r: u64, base: &[Point]) -> Result<Point, String> {
    let h = n / r;
    for x in 0..f.p {
        if let Some(y) = f.sqrt(f.curve(x)) {
            let g = scalar(Point::A { x, y }, h, f)?;
            if g != Point::O
                && scalar(g, r, f)? == Point::O
                && !base.iter().any(|point| match (g, *point) {
                    (Point::A { x: gx, .. }, Point::A { x: px, .. }) => gx == px,
                    _ => false,
                })
            {
                return Ok(g);
            }
        }
    }
    Err("no eligible known-log generator".into())
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
struct Label {
    i: u8,
    sign: i8,
}

fn signed(base: &[Point], label: Label, f: F) -> Result<Point, String> {
    let point = *base
        .get(label.i as usize)
        .ok_or("column index outside base")?;
    if label.sign != 1 && label.sign != -1 {
        return Err("invalid sign".into());
    }
    if let Point::A { y: 0, .. } = point {
        if label.sign != 1 {
            return Err("duplicate sign of zero-ordinate point".into());
        }
    }
    Ok(if label.sign == 1 { point } else { point.neg(f) })
}

#[derive(Clone)]
struct Four {
    labels: [Label; 4],
    point: Point,
}

fn four_table(base: &[Point], f: F) -> Result<Vec<Four>, String> {
    let l = base.len();
    let mut table = Vec::new();
    for i in 0..l {
        for j in i + 1..l {
            for k in j + 1..l {
                for m in k + 1..l {
                    let columns = [i, j, k, m];
                    for mask in 0..16u8 {
                        let mut labels = [Label { i: 0, sign: 1 }; 4];
                        let mut allowed = true;
                        for t in 0..4 {
                            let sign = if mask & (1 << t) != 0 { -1 } else { 1 };
                            if matches!(base[columns[t]], Point::A { y: 0, .. }) && sign == -1 {
                                allowed = false;
                                break;
                            }
                            labels[t] = Label {
                                i: columns[t] as u8,
                                sign,
                            };
                        }
                        if !allowed {
                            continue;
                        }
                        let point = sum(labels.iter().map(|&a| signed(base, a, f).unwrap()), f)?;
                        table.push(Four { labels, point });
                    }
                }
            }
        }
    }
    Ok(table)
}

struct Census {
    four_table_entries: u64,
    complement_lookups: u64,
    raw_matches: u64,
    overlap_rejections: u64,
    disjoint_matches: u64,
    rows: BTreeSet<Vec<Label>>,
}

fn census(base: &[Point], target: Point, f: F) -> Result<Census, String> {
    let table = four_table(base, f)?;
    let mut by_point: HashMap<Point, Vec<usize>> = HashMap::new();
    for (index, item) in table.iter().enumerate() {
        by_point.entry(item.point).or_default().push(index);
    }
    let mut out = Census {
        four_table_entries: table.len() as u64,
        complement_lookups: 0,
        raw_matches: 0,
        overlap_rejections: 0,
        disjoint_matches: 0,
        rows: BTreeSet::new(),
    };
    for a in &table {
        out.complement_lookups += 1;
        let need = sum([target, a.point.neg(f)], f)?;
        if let Some(indices) = by_point.get(&need) {
            for &index in indices {
                out.raw_matches += 1;
                let b = &table[index];
                if a.labels.iter().any(|x| b.labels.iter().any(|y| x.i == y.i)) {
                    out.overlap_rejections += 1;
                    continue;
                }
                out.disjoint_matches += 1;
                let mut labels = a
                    .labels
                    .iter()
                    .chain(&b.labels)
                    .copied()
                    .collect::<Vec<_>>();
                labels.sort_by_key(|x| x.i);
                out.rows.insert(labels);
            }
        }
    }
    if out.raw_matches != out.overlap_rejections + out.disjoint_matches
        || out.disjoint_matches != out.rows.len() as u64 * 70
    {
        return Err("4+4 partition invariant failed".into());
    }
    Ok(out)
}

fn expected_eight(base: &[Point]) -> u128 {
    fn walk(base: &[Point], start: usize, left: usize) -> u128 {
        if left == 0 {
            return 1;
        }
        let mut total = 0;
        for i in start..=base.len() - left {
            let signs = if matches!(base[i], Point::A { y: 0, .. }) {
                1
            } else {
                2
            };
            total += signs * walk(base, i + 1, left - 1);
        }
        total
    }
    if base.len() < 8 {
        0
    } else {
        walk(base, 0, 8)
    }
}

fn parse_labels(row: &Value, l: usize) -> Result<Vec<Label>, String> {
    let data = row["labels"].as_array().ok_or("row.labels must be array")?;
    if data.len() != 8 {
        return Err("row must have 8 labels".into());
    }
    let mut labels = Vec::new();
    for item in data {
        let pair = item.as_array().ok_or("label pair required")?;
        if pair.len() != 2 {
            return Err("label has wrong length".into());
        }
        let i = pair[0].as_u64().ok_or("column index integer required")?;
        let sign = pair[1].as_i64().ok_or("sign integer required")?;
        if i >= l as u64 || i > u8::MAX as u64 || ![-1, 1].contains(&sign) {
            return Err("invalid label".into());
        }
        labels.push(Label {
            i: i as u8,
            sign: sign as i8,
        });
    }
    if labels.windows(2).any(|w| w[0].i >= w[1].i) {
        return Err("labels not sorted by distinct column".into());
    }
    Ok(labels)
}

fn rank(rows: &BTreeSet<Vec<Label>>, l: usize, f: F) -> Result<usize, String> {
    let mut matrix = rows
        .iter()
        .map(|row| {
            let mut vector = vec![0; l];
            for &label in row {
                vector[label.i as usize] = if label.sign == 1 { 1 } else { f.p - 1 };
            }
            vector
        })
        .collect::<Vec<_>>();
    let mut lead = 0;
    for col in 0..l {
        let Some(pivot) = (lead..matrix.len()).find(|&i| matrix[i][col] != 0) else {
            continue;
        };
        matrix.swap(lead, pivot);
        let inv = f.inv(matrix[lead][col])?;
        for item in matrix[lead].iter_mut().take(l).skip(col) {
            *item = f.mul(*item, inv);
        }
        for i in lead + 1..matrix.len() {
            let factor = matrix[i][col];
            if factor != 0 {
                for j in col..l {
                    matrix[i][j] = f.sub(matrix[i][j], f.mul(factor, matrix[lead][j]));
                }
            }
        }
        lead += 1;
        if lead == matrix.len() {
            break;
        }
    }
    Ok(lead)
}

fn check_rank_claim(
    rows: &BTreeSet<Vec<Label>>,
    l: usize,
    r: u64,
    claim: u64,
) -> Result<usize, String> {
    let actual = rank(rows, l, F { p: r })?;
    if claim != actual as u64 {
        return Err("rank claim mismatch".into());
    }
    Ok(actual)
}

fn section(
    base: &[Point],
    row: &[Label],
    target: Point,
    b_degree: u64,
    f: F,
) -> Result<([u64; 5], [u64; 4]), String> {
    let mut points = row
        .iter()
        .map(|&x| signed(base, x, f))
        .collect::<Result<Vec<_>, _>>()?;
    points.push(target.neg(f));
    let mut eq = Vec::<[u64; 9]>::new();
    for point in points {
        let Point::A { x, y } = point else {
            return Err("infinity in section".into());
        };
        let x2 = f.mul(x, x);
        let x3 = f.mul(x2, x);
        let x4 = f.mul(x3, x);
        let line = [
            1,
            x,
            x2,
            x3,
            x4,
            y,
            f.mul(x, y),
            f.mul(x2, y),
            f.sub(0, f.mul(x3, y)),
        ];
        // Keep the explicit curve equation as an independent point check.
        if f.mul(y, y) != f.curve(x) {
            return Err("section point off curve".into());
        }
        eq.push(line);
    }
    let mut pivot_rows = [0usize; 8];
    let mut lead = 0;
    for col in 0..8 {
        let Some(pivot) = (lead..9).find(|&i| eq[i][col] != 0) else {
            return Err("L9 section not uniquely normalized".into());
        };
        eq.swap(lead, pivot);
        let inv = f.inv(eq[lead][col])?;
        for item in eq[lead].iter_mut().skip(col) {
            *item = f.mul(*item, inv);
        }
        for i in 0..9 {
            if i == lead {
                continue;
            }
            let factor = eq[i][col];
            if factor != 0 {
                for j in col..9 {
                    eq[i][j] = f.sub(eq[i][j], f.mul(factor, eq[lead][j]));
                }
            }
        }
        pivot_rows[col] = lead;
        lead += 1;
    }
    if eq[8][8] != 0 || eq[8][..8].iter().any(|&x| x != 0) {
        return Err("L9 section inconsistent".into());
    }
    let coeff = std::array::from_fn::<_, 8, _>(|col| eq[pivot_rows[col]][8]);
    let a = [coeff[0], coeff[1], coeff[2], coeff[3], coeff[4]];
    let b = [coeff[5], coeff[6], coeff[7], 1];
    verify_section(base, row, target, &a, &b, b_degree, f)?;
    Ok((a, b))
}

fn poly_mul(a: &[u64], b: &[u64], f: F) -> Vec<u64> {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(x, y));
        }
    }
    out
}
fn poly_eval(a: &[u64], x: u64, f: F) -> u64 {
    a.iter().rev().fold(0, |v, &c| f.add(f.mul(v, x), c))
}
fn qmul(a: [u64; 8], b: [u64; 8], q: &[u64; 9], f: F) -> [u64; 8] {
    let mut p = [0; 15];
    for i in 0..8 {
        for j in 0..8 {
            p[i + j] = f.add(p[i + j], f.mul(a[i], b[j]));
        }
    }
    for k in (8..=14).rev() {
        let c = p[k];
        for j in 0..8 {
            p[k - 8 + j] = f.sub(p[k - 8 + j], f.mul(c, q[j]));
        }
        p[k] = 0;
    }
    std::array::from_fn(|i| p[i])
}
fn verify_section(
    base: &[Point],
    row: &[Label],
    target: Point,
    a: &[u64; 5],
    b: &[u64; 4],
    b_degree: u64,
    f: F,
) -> Result<(), String> {
    if b[3] != 1 {
        return Err("section leading xy coefficient wrong".into());
    }
    for point in row
        .iter()
        .map(|&x| signed(base, x, f))
        .chain(std::iter::once(Ok(target.neg(f))))
    {
        let Point::A { x, y } = point? else {
            return Err("infinity section point".into());
        };
        if !(Point::A { x, y }).on_curve(f) {
            return Err("section point off curve".into());
        }
        if f.add(poly_eval(a, x, f), f.mul(y, poly_eval(b, x, f))) != 0 {
            return Err("section point not a zero".into());
        }
    }
    let bsq = poly_mul(b, b, f);
    let mut norm = poly_mul(&[40 % f.p, f.p - 3, 0, 1], &bsq, f);
    let asq = poly_mul(a, a, f);
    for i in 0..asq.len() {
        norm[i] = f.sub(norm[i], asq[i]);
    }
    if norm.len() != 10 || norm[9] != 1 {
        return Err("norm not monic degree nine".into());
    }
    let Point::A { x: r, .. } = target else {
        return Err("infinity target".into());
    };
    let mut q = [0; 9];
    q[8] = norm[9];
    for i in (1..=8).rev() {
        q[i - 1] = f.add(norm[i], f.mul(r, q[i]));
    }
    if norm[0] != f.sub(0, f.mul(r, q[0])) || q[8] != 1 {
        return Err("norm target factor failed".into());
    }
    for label in row {
        let Point::A { x, .. } = base[label.i as usize] else {
            return Err("base infinity".into());
        };
        if poly_eval(&q, x, f) != 0 {
            return Err("leaf x not octic root".into());
        }
    }
    let mut d = [0; 8];
    d[1] = 1;
    for _ in 0..b_degree.trailing_zeros() {
        d = qmul(d, d, &q, f);
        d[0] = f.sub(d[0], 2);
    }
    if d.iter().any(|&x| x != 0) {
        return Err("octic fails Dickson quotient test".into());
    }
    Ok(())
}

fn source_sha256() -> Result<String, String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut h = Sha256::new();
    for (i, path) in ["src/main.rs", "Cargo.toml", "Cargo.lock"]
        .iter()
        .enumerate()
    {
        if i > 0 {
            h.update([0]);
        }
        h.update(fs::read(root.join(path)).map_err(|e| format!("source {path}: {e}"))?);
    }
    Ok(format!("{:x}", h.finalize()))
}

fn point_from_json(value: &Value) -> Result<Point, String> {
    if value.is_null() {
        return Ok(Point::O);
    }
    let x = value["x"].as_u64().ok_or("point x required")?;
    let y = value["y"].as_u64().ok_or("point y required")?;
    Ok(Point::A { x, y })
}

fn natural(v: &Value, name: &str) -> Result<u64, String> {
    v.as_u64()
        .ok_or_else(|| format!("{name}: nonnegative integer required"))
}

fn compare_field(v: &Value, name: &str, want: u64) -> Result<(), String> {
    if natural(&v[name], name)? == want {
        Ok(())
    } else {
        Err(format!("{name} mismatch"))
    }
}

fn subgroup_logs(
    base: &[Point],
    g: Point,
    h: u64,
    r: u64,
    f: F,
) -> Result<Option<Vec<u64>>, String> {
    let mut lookup = HashMap::new();
    let mut current = Point::O;
    for k in 0..r {
        lookup.insert(current, k);
        current = sum([current, g], f)?;
    }
    if current != Point::O || lookup.len() != r as usize {
        return Err("G has wrong prime order".into());
    }
    let mut logs = Vec::new();
    for &point in base {
        let projected = scalar(point, h, f)?;
        let Some(&k) = lookup.get(&projected) else {
            return Ok(None);
        };
        logs.push(k);
    }
    Ok(Some(logs))
}

fn verify(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let receipt: Value = serde_json::from_slice(&bytes).map_err(|e| format!("JSON: {e}"))?;
    if receipt["schema"] != "m61-dickson-m8-census/v1" || receipt["status"] != "complete" {
        return Err("complete m8 census schema/status required".into());
    }
    let f = F { p: 131071 };
    let b = 32;
    compare_field(&receipt, "p", f.p)?;
    compare_field(&receipt, "b", b)?;
    let base = roots_and_base(f, b)?;
    if base.len() < 8 {
        return Err("fewer than eight rational base columns".into());
    }
    let base_json = receipt["base"].as_array().ok_or("base array missing")?;
    if base_json.len() != base.len() || base_json.iter().zip(&base).any(|(x, p)| x != &p.json()) {
        return Err("independent base roots/lifts mismatch".into());
    }
    let n = curve_order(f);
    let r = largest_prime_divisor(n);
    let h = n / r;
    compare_field(&receipt, "curve_order", n)?;
    compare_field(&receipt, "subgroup_prime", r)?;
    compare_field(&receipt, "cofactor", h)?;
    let g = generator(f, n, r, &base)?;
    let target = point_from_json(&receipt["residual"])?;
    if receipt["generator"] != g.json() || target != g || !g.on_curve(f) || g == Point::O {
        return Err("known-log residual/generator mismatch".into());
    }
    let complete = census(&base, target, f)?;
    compare_field(&receipt, "four_table_entries", complete.four_table_entries)?;
    compare_field(&receipt, "complement_lookups", complete.complement_lookups)?;
    compare_field(&receipt, "raw_matches", complete.raw_matches)?;
    compare_field(&receipt, "overlap_rejections", complete.overlap_rejections)?;
    compare_field(&receipt, "disjoint_matches", complete.disjoint_matches)?;
    compare_field(&receipt, "unique_rows", complete.rows.len() as u64)?;
    if receipt["signed_eight_tuples"] != expected_eight(&base).to_string() {
        return Err("signed eight-tuple universe count mismatch".into());
    }
    let listed = receipt["rows"].as_array().ok_or("rows array missing")?;
    if listed.len() != complete.rows.len() {
        return Err("row list length mismatch".into());
    }
    let mut observed = BTreeSet::new();
    let mut histogram: BTreeMap<String, u64> = BTreeMap::new();
    let mut covered = BTreeSet::new();
    for row in listed {
        let labels = parse_labels(row, base.len())?;
        for &label in &labels {
            signed(&base, label, f)?;
            covered.insert(label.i);
        }
        if !observed.insert(labels.clone()) {
            return Err("duplicate saved row".into());
        }
        if sum(labels.iter().map(|&x| signed(&base, x, f).unwrap()), f)? != target {
            return Err("saved row fails independent Jacobian point replay".into());
        }
        let (a, bb) = section(&base, &labels, target, b, f)?;
        if row["section"]["a"] != json!(a) || row["section"]["b"] != json!(bb) {
            return Err("normalized section coefficients mismatch".into());
        }
        *histogram.entry(bb[2].to_string()).or_default() += 1;
    }
    if observed != complete.rows {
        return Err("full signed eight-row set mismatch".into());
    }
    let calculated_rank = check_rank_claim(
        &complete.rows,
        base.len(),
        r,
        natural(&receipt["rank"], "rank")?,
    )?;
    compare_field(&receipt, "covered_columns", covered.len() as u64)?;
    if receipt["u_histogram"] != json!(histogram) {
        return Err("section u histogram mismatch".into());
    }
    let logs = subgroup_logs(&base, g, h, r, f)?;
    let log_checks = if let Some(logs) = logs.as_ref() {
        for row in &complete.rows {
            let mut total = 0;
            for label in row {
                total = (total
                    + r
                    + if label.sign == 1 {
                        logs[label.i as usize]
                    } else {
                        r - logs[label.i as usize]
                    })
                    % r;
            }
            if total != h % r {
                return Err("projected row log equation failed".into());
            }
        }
        complete.rows.len()
    } else {
        0
    };
    if receipt["subgroup_logs_complete"] != logs.is_some()
        || receipt["subgroup_log_checks"] != log_checks
    {
        return Err("subgroup log coverage/check count mismatch".into());
    }
    let source = source_sha256()?;
    Ok(json!({
        "schema":"m61-dickson-m8-verifier-replay/v1", "passed":true,
        "source_sha256":source,"p":f.p,"b":b,"curve_order":n,
        "subgroup_prime":r,"base_columns":base.len(),"unique_rows":complete.rows.len(),
        "rank":calculated_rank,"covered_columns":covered.len(),
        "subgroup_logs_complete":logs.is_some(),"subgroup_log_checks":log_checks,
        "partition_multiplicity":70,
    }))
}

fn self_check() -> Result<Value, String> {
    let f = F { p: 8191 };
    let base = roots_and_base(f, 16)?;
    if base.len() < 8 {
        return Err("self-check base too small".into());
    }
    let labels = (0..8).map(|i| Label { i, sign: 1 }).collect::<Vec<_>>();
    let target = sum(labels.iter().map(|&x| signed(&base, x, f).unwrap()), f)?;
    if target == Point::O {
        return Err("self-check target is identity".into());
    }
    let (a, b) = section(&base, &labels, target, 16, f)?;
    let mut rejects = 0;
    let mut mutated = labels.clone();
    if let Some(i) = mutated
        .iter()
        .position(|&x| matches!(base[x.i as usize],Point::A{y,..} if y!=0))
    {
        mutated[i].sign = -1;
        if sum(mutated.iter().map(|&x| signed(&base, x, f).unwrap()), f)? != target {
            rejects += 1;
        }
    }
    let mut mutated_a = a;
    mutated_a[0] = f.add(a[0], 1);
    if verify_section(&base, &labels, target, &mutated_a, &b, 16, f).is_err() {
        rejects += 1;
    }
    let wrong_target = match target {
        Point::A { x, y } => Point::A { x, y: f.add(y, 1) },
        Point::O => unreachable!(),
    };
    if verify_section(&base, &labels, wrong_target, &a, &b, 16, f).is_err() {
        rejects += 1;
    }
    let rows = BTreeSet::from([labels.clone()]);
    let expected_rank = rank(&rows, base.len(), F { p: 17 })?;
    if check_rank_claim(&rows, base.len(), 17, expected_rank as u64 + 1).is_err() {
        rejects += 1;
    }
    if rejects != 4 {
        return Err(format!("self-check mutation refusals {rejects}/4"));
    }
    Ok(
        json!({"schema":"m61-dickson-m8-verifier-self-check/v1","passed":true,
        "source_sha256":source_sha256()?,"toy_p":8191,"toy_b":16,
        "base_columns":base.len(),"planted_labels":8,"mutations_rejected":rejects}),
    )
}

fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let result = match args.as_slice() {
        [command] if command == "self-check" => self_check(),
        [command, path] if command == "verify" => verify(Path::new(path)),
        _ => Err("usage: m61-dickson-m8-verifier self-check | verify CENSUS_JSON".into()),
    };
    match result {
        Ok(value) => println!("{}", value),
        Err(error) => {
            eprintln!("VERIFIER_REJECT {error}");
            std::process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jacobian_group_law_and_roots() {
        let f = F { p: 8191 };
        let base = roots_and_base(f, 16).unwrap();
        assert_eq!(base.len(), 9);
        let p = base[0];
        let q = base[1];
        assert_eq!(sum([p, Point::O], f).unwrap(), p);
        assert_eq!(sum([p, p.neg(f)], f).unwrap(), Point::O);
        assert_eq!(sum([p, q], f).unwrap(), sum([q, p], f).unwrap());
        let pq = sum([p, q], f).unwrap();
        assert_eq!(sum([pq, p.neg(f)], f).unwrap(), q);
        assert!(pq.on_curve(f));
    }

    #[test]
    fn toy_qualifier_refuses_mutations() {
        assert_eq!(self_check().unwrap()["mutations_rejected"], 4);
    }
}
