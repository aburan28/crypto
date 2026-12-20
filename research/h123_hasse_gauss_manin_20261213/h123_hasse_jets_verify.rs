#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;

use sha256_impl::sha256;

const PANEL_SHA256: &str = "51dbd0f92a2535f124339cf46cbea69f3cad7bab92d44d9ffdc84bdcbb4bcffc";
const SEEDS_SHA256: &str = "9c2669533f190a8306cc3d20ca043053980e8e26c4c7cf2b55ecd64bf2773be8";
const MASTER_HEX: &str = "b09259db69d192125ad40e74197feda95043f9d4c1434a15ddd0523af51f053f";
const REPLICATES: u32 = 4096;

#[derive(Clone, Copy)]
struct Spec {
    p: i64,
    a: i64,
    b: i64,
    r: i64,
    gx: i64,
    gy: i64,
}

const PANEL: [Spec; 6] = [
    Spec {
        p: 71,
        a: 1,
        b: 1,
        r: 59,
        gx: 0,
        gy: 1,
    },
    Spec {
        p: 79,
        a: 1,
        b: 6,
        r: 97,
        gx: 1,
        gy: 18,
    },
    Spec {
        p: 83,
        a: 1,
        b: 7,
        r: 79,
        gx: 0,
        gy: 16,
    },
    Spec {
        p: 103,
        a: 1,
        b: 24,
        r: 109,
        gx: 1,
        gy: 51,
    },
    Spec {
        p: 107,
        a: 1,
        b: 82,
        r: 89,
        gx: 2,
        gy: 29,
    },
    Spec {
        p: 127,
        a: 1,
        b: 42,
        r: 139,
        gx: 0,
        gy: 13,
    },
];

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct Ops {
    fp_add: u64,
    fp_mul: u64,
    fp_inv: u64,
    exponent_bits: u64,
    poly_add: u64,
    poly_mul: u64,
    point_add: u64,
    point_double: u64,
    legendre: u64,
    seed_derivation: u64,
    label_comparison: u64,
}

impl Ops {
    fn delta(self, old: Self) -> Self {
        Self {
            fp_add: self.fp_add - old.fp_add,
            fp_mul: self.fp_mul - old.fp_mul,
            fp_inv: self.fp_inv - old.fp_inv,
            exponent_bits: self.exponent_bits - old.exponent_bits,
            poly_add: self.poly_add - old.poly_add,
            poly_mul: self.poly_mul - old.poly_mul,
            point_add: self.point_add - old.point_add,
            point_double: self.point_double - old.point_double,
            legendre: self.legendre - old.legendre,
            seed_derivation: self.seed_derivation - old.seed_derivation,
            label_comparison: self.label_comparison - old.label_comparison,
        }
    }
    fn absorb(&mut self, x: Self) {
        self.fp_add += x.fp_add;
        self.fp_mul += x.fp_mul;
        self.fp_inv += x.fp_inv;
        self.exponent_bits += x.exponent_bits;
        self.poly_add += x.poly_add;
        self.poly_mul += x.poly_mul;
        self.point_add += x.point_add;
        self.point_double += x.point_double;
        self.legendre += x.legendre;
        self.seed_derivation += x.seed_derivation;
        self.label_comparison += x.label_comparison;
    }
    fn tsv(self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.fp_add,
            self.fp_mul,
            self.fp_inv,
            self.exponent_bits,
            self.poly_add,
            self.poly_mul,
            self.point_add,
            self.point_double,
            self.legendre,
            self.seed_derivation,
            self.label_comparison
        )
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Point {
    O,
    A(i64, i64),
}

fn modulo(x: i128, p: i64) -> i64 {
    x.rem_euclid(p as i128) as i64
}
fn plus(x: i64, y: i64, p: i64, o: &mut Ops) -> i64 {
    o.fp_add += 1;
    modulo(x as i128 + y as i128, p)
}
fn minus(x: i64, y: i64, p: i64, o: &mut Ops) -> i64 {
    o.fp_add += 1;
    modulo(x as i128 - y as i128, p)
}
fn product(x: i64, y: i64, p: i64, o: &mut Ops) -> i64 {
    o.fp_mul += 1;
    modulo(x as i128 * y as i128, p)
}
fn power(mut x: i64, mut n: i64, p: i64, o: &mut Ops) -> i64 {
    let mut z = 1;
    while n != 0 {
        o.exponent_bits += 1;
        if n & 1 == 1 {
            z = product(z, x, p, o)
        }
        n >>= 1;
        if n != 0 {
            x = product(x, x, p, o)
        }
    }
    z
}
fn inverse(x: i64, p: i64, o: &mut Ops) -> Result<i64, String> {
    if x == 0 {
        return Err("zero inverse".into());
    }
    o.fp_inv += 1;
    Ok(power(x, p - 2, p, o))
}

fn point_plus(s: Spec, l: Point, r: Point, o: &mut Ops) -> Result<Point, String> {
    match (l, r) {
        (Point::O, q) | (q, Point::O) => Ok(q),
        (Point::A(x1, y1), Point::A(x2, y2)) => {
            if x1 == x2 && plus(y1, y2, s.p, o) == 0 {
                o.point_add += 1;
                return Ok(Point::O);
            }
            let twice = l == r;
            let m = if twice {
                let x1s = product(x1, x1, s.p, o);
                let n = plus(product(3, x1s, s.p, o), s.a, s.p, o);
                let d = product(2, y1, s.p, o);
                let di = inverse(d, s.p, o)?;
                product(n, di, s.p, o)
            } else {
                let n = minus(y2, y1, s.p, o);
                let d = minus(x2, x1, s.p, o);
                let di = inverse(d, s.p, o)?;
                product(n, di, s.p, o)
            };
            let m2 = product(m, m, s.p, o);
            let x3 = minus(minus(m2, x1, s.p, o), x2, s.p, o);
            let dx = minus(x1, x3, s.p, o);
            let mdx = product(m, dx, s.p, o);
            let y3 = minus(mdx, y1, s.p, o);
            if twice {
                o.point_double += 1
            } else {
                o.point_add += 1
            }
            Ok(Point::A(x3, y3))
        }
    }
}
fn times(s: Spec, mut n: i64, mut q: Point, o: &mut Ops) -> Result<Point, String> {
    let mut z = Point::O;
    while n != 0 {
        if n & 1 == 1 {
            z = point_plus(s, z, q, o)?
        }
        n >>= 1;
        if n != 0 {
            q = point_plus(s, q, q, o)?
        }
    }
    Ok(z)
}

fn poly_add(cell: &mut i64, value: i64, coefficient: i64, p: i64, o: &mut Ops) {
    let term = if coefficient == 1 {
        value
    } else {
        o.poly_mul += 1;
        modulo(value as i128 * coefficient as i128, p)
    };
    o.poly_add += 1;
    *cell = modulo(*cell as i128 + term as i128, p)
}

fn jets_reverse(p: i64, a: i64, b: i64, da: i64, db: i64, o: &mut Ops) -> Vec<i64> {
    let n = ((p - 1) / 2) as usize;
    let target = (p - 1) as usize;
    let mut f = vec![1_i64; n + 1];
    for i in 1..=n {
        f[i] = product(f[i - 1], i as i64, p, o)
    }
    let mut fi = vec![1_i64; n + 1];
    fi[n] = inverse(f[n], p, o).unwrap();
    for i in (1..=n).rev() {
        fi[i - 1] = product(fi[i], i as i64, p, o)
    }
    let mut ap = vec![1_i64; n + 1];
    let mut bp = ap.clone();
    let mut dap = ap.clone();
    let mut dbp = ap.clone();
    for i in 1..=n {
        ap[i] = product(ap[i - 1], a, p, o);
        bp[i] = product(bp[i - 1], b, p, o);
        dap[i] = product(dap[i - 1], da, p, o);
        dbp[i] = product(dbp[i - 1], db, p, o)
    }
    let mut out = vec![0_i64; n + 1];
    for linear in (0..=n).rev() {
        for constant in (0..=n - linear).rev() {
            let cubes = n - linear - constant;
            if 3 * cubes + linear != target {
                continue;
            }
            let roles = product(
                f[n],
                product(fi[cubes], product(fi[linear], fi[constant], p, o), p, o),
                p,
                o,
            );
            for cu in (0..=constant).rev() {
                for lu in (0..=linear).rev() {
                    let cl = product(f[linear], product(fi[lu], fi[linear - lu], p, o), p, o);
                    let cc = product(f[constant], product(fi[cu], fi[constant - cu], p, o), p, o);
                    let mut term = roles;
                    for factor in [cl, cc, ap[linear - lu], dap[lu], bp[constant - cu], dbp[cu]] {
                        o.poly_mul += 1;
                        term = modulo(term as i128 * factor as i128, p)
                    }
                    o.poly_add += 1;
                    out[lu + cu] = modulo(out[lu + cu] as i128 + term as i128, p)
                }
            }
        }
    }
    out
}

fn hasse_reverse(p: i64, a: i64, b: i64, o: &mut Ops) -> i64 {
    let n = ((p - 1) / 2) as usize;
    let mut cur = vec![0_i64; 3 * n + 1];
    cur[0] = 1;
    for step in 0..n {
        let mut next = vec![0_i64; 3 * n + 1];
        for degree in (0..=3 * step).rev() {
            let v = cur[degree];
            if v == 0 {
                continue;
            }
            poly_add(&mut next[degree + 3], v, 1, p, o);
            poly_add(&mut next[degree + 1], v, a, p, o);
            poly_add(&mut next[degree], v, b, p, o)
        }
        cur = next
    }
    cur[p as usize - 1]
}
fn eval(c: &[i64], u: i64, p: i64, o: &mut Ops) -> i64 {
    let mut z = 0;
    for x in c.iter().rev() {
        z = product(z, u, p, o);
        z = plus(z, *x, p, o)
    }
    z
}
fn checked(p: i64, a: i64, b: i64, da: i64, db: i64, o: &mut Ops) -> Result<[i64; 4], String> {
    let c = jets_reverse(p, a, b, da, db, o);
    for u in 0..p {
        let au = plus(a, product(u, da, p, o), p, o);
        let bu = plus(b, product(u, db, p, o), p, o);
        if hasse_reverse(p, au, bu, o) != eval(&c, u, p, o) {
            return Err(format!("direct identity p={p} u={u}"));
        }
    }
    Ok([c[0], c[1], c[2], c[3]])
}
fn chi(x: i64, p: i64, o: &mut Ops) -> Option<u8> {
    o.legendre += 1;
    if x == 0 {
        None
    } else if power(x, (p - 1) / 2, p, o) == 1 {
        Some(0)
    } else {
        Some(1)
    }
}

fn unhex(s: &str) -> [u8; 32] {
    assert_eq!(s.len(), 64);
    std::array::from_fn(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap())
}
fn hx(s: &[u8]) -> String {
    s.iter().map(|x| format!("{x:02x}")).collect()
}
fn seed(domain: &str, curve: u32, middle: u32, logical: u32, o: &mut Ops) -> [u8; 32] {
    let mut v = domain.as_bytes().to_vec();
    v.push(0);
    v.extend_from_slice(&unhex(MASTER_HEX));
    v.extend_from_slice(&curve.to_be_bytes());
    v.extend_from_slice(&middle.to_be_bytes());
    v.extend_from_slice(&logical.to_be_bytes());
    o.seed_derivation += 1;
    sha256(&v)
}
fn file_hash(path: &Path) -> Result<String, String> {
    fs::read(path)
        .map(|x| hx(&sha256(&x)))
        .map_err(|e| e.to_string())
}
fn bit(x: Option<u8>) -> String {
    x.map_or_else(|| "-1".into(), |z| z.to_string())
}

#[derive(Clone)]
struct Row {
    curve: usize,
    d: i64,
    qx: i64,
    qy: i64,
    h: [i64; 4],
    xh: [i64; 4],
    sh: [i64; 4],
    primary: Option<u8>,
    third: Option<u8>,
    even: Option<u8>,
    xdirection: Option<u8>,
    scaled: Option<u8>,
}
fn row_text(r: &Row) -> String {
    format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        r.curve,
        r.d,
        r.qx,
        r.qy,
        r.h[0],
        r.h[1],
        r.h[2],
        r.h[3],
        bit(r.primary),
        bit(r.third),
        bit(r.even),
        r.xh[0],
        r.xh[1],
        r.xh[2],
        r.xh[3],
        bit(r.xdirection),
        r.sh[0],
        r.sh[1],
        r.sh[2],
        r.sh[3],
        bit(r.scaled)
    )
}

#[derive(Clone, Copy)]
enum Sym {
    Odd,
    Even,
}
struct Arm {
    name: &'static str,
    bits: Vec<Option<u8>>,
    sym: Sym,
}
#[derive(Clone, Copy)]
struct ArmResult {
    coverage: u64,
    matches: u64,
    polarity: u8,
    exceedances: u64,
}
fn score(a: &Arm, labels: &[u8], o: &mut Ops) -> (u64, u64, u8) {
    let (mut c, mut m) = (0, 0);
    for (x, y) in a.bits.iter().zip(labels) {
        if let Some(v) = x {
            c += 1;
            o.label_comparison += 1;
            if v == y {
                m += 1
            }
        }
    }
    if m >= c - m {
        (c, m, 0)
    } else {
        (c, c - m, 1)
    }
}
fn null_score(
    a: &Arm,
    labels: &[u8],
    pairs: &[(usize, usize, usize, usize)],
    rep: u32,
    seeds: &[[[u8; 32]; REPLICATES as usize]; 6],
    o: &mut Ops,
) -> u64 {
    let (mut c, mut m) = (0, 0);
    for &(curve, local, l, r) in pairs {
        if a.bits[l].is_none() || a.bits[r].is_none() {
            continue;
        }
        let x = (seeds[curve][rep as usize][local / 8] >> (local % 8)) & 1;
        let y = match a.sym {
            Sym::Odd => 1 - x,
            Sym::Even => x,
        };
        o.label_comparison += 2;
        m += u64::from(x == labels[l]) + u64::from(y == labels[r]);
        c += 2
    }
    m.max(c - m)
}

fn verify(panel: &Path, seeds_path: &Path, dir: &Path) -> Result<String, String> {
    if file_hash(panel)? != PANEL_SHA256 {
        return Err("panel SHA-256 mismatch".into());
    }
    if file_hash(seeds_path)? != SEEDS_SHA256 {
        return Err("seed manifest SHA-256 mismatch".into());
    }
    let mut setup = Ops::default();
    let mut expansion = Ops::default();
    let mut primary_chi = Ops::default();
    let mut secondary_chi = Ops::default();
    let mut controls = Ops::default();
    let mut rows = Vec::new();
    let mut labels = Vec::new();
    let mut cold_primary = Vec::new();
    let mut cold_controls = Vec::new();
    for (curve, s) in PANEL.iter().copied().enumerate() {
        let g = Point::A(s.gx, s.gy);
        let x2 = product(s.gx, s.gx, s.p, &mut setup);
        let x3 = product(x2, s.gx, s.p, &mut setup);
        let ax = product(s.a, s.gx, s.p, &mut setup);
        let rhs = plus(plus(x3, ax, s.p, &mut setup), s.b, s.p, &mut setup);
        if rhs != product(s.gy, s.gy, s.p, &mut setup) || times(s, s.r, g, &mut setup)? != Point::O
        {
            return Err(format!("generator {curve}"));
        }
        let mut q = g;
        let mut walk_ops = Ops::default();
        for d in 1..s.r {
            let mut priced = Ops::default();
            if times(s, d, g, &mut priced)? != q {
                return Err(format!("target replay {curve}/{d}"));
            }
            setup.absorb(priced);
            let Point::A(x, y) = q else {
                return Err("target infinity".into());
            };
            labels.push((d & 1) as u8);
            let eb = expansion;
            let cb = primary_chi;
            let xy = product(x, y, s.p, &mut expansion);
            let h = checked(
                s.p,
                s.a,
                s.b,
                y,
                minus(0, xy, s.p, &mut expansion),
                &mut expansion,
            )?;
            let primary = chi(h[1], s.p, &mut primary_chi);
            let third = chi(h[3], s.p, &mut secondary_chi);
            let even = chi(h[2], s.p, &mut secondary_chi);
            if d == 1 {
                let mut z = expansion.delta(eb);
                z.absorb(primary_chi.delta(cb));
                cold_primary.push(z)
            }
            let before = controls;
            let xx = product(x, x, s.p, &mut controls);
            let xh = checked(
                s.p,
                s.a,
                s.b,
                x,
                minus(0, xx, s.p, &mut controls),
                &mut controls,
            )?;
            let xdirection = chi(xh[1], s.p, &mut controls);
            let sa = product(16 % s.p, s.a, s.p, &mut controls);
            let sb = product(64 % s.p, s.b, s.p, &mut controls);
            let sx = product(4 % s.p, x, s.p, &mut controls);
            let sy = product(8 % s.p, y, s.p, &mut controls);
            let sxy = product(sx, sy, s.p, &mut controls);
            let sh = checked(
                s.p,
                sa,
                sb,
                sy,
                minus(0, sxy, s.p, &mut controls),
                &mut controls,
            )?;
            let il = inverse(2, s.p, &mut controls)?;
            let mut factor = 1;
            for degree in 0..=3 {
                if sh[degree] != product(h[degree], factor, s.p, &mut controls) {
                    return Err(format!("scale {curve}/{d}/{degree}"));
                }
                factor = product(factor, il, s.p, &mut controls)
            }
            let scaled = chi(sh[1], s.p, &mut controls);
            if d == 1 {
                cold_controls.push(controls.delta(before))
            }
            rows.push(Row {
                curve,
                d,
                qx: x,
                qy: y,
                h,
                xh,
                sh,
                primary,
                third,
                even,
                xdirection,
                scaled,
            });
            if d + 1 < s.r {
                q = point_plus(s, q, g, &mut walk_ops)?
            }
        }
    }
    let mut offsets = [0_usize; 6];
    let mut cur = 0;
    for (curve, s) in PANEL.iter().enumerate() {
        offsets[curve] = cur;
        cur += (s.r - 1) as usize
    }
    let mut pairs = Vec::new();
    for (curve, s) in PANEL.iter().enumerate() {
        for d in 1..=(s.r - 1) / 2 {
            let l = offsets[curve] + d as usize - 1;
            let r = offsets[curve] + (s.r - d) as usize - 1;
            pairs.push((curve, d as usize - 1, l, r));
            if rows[l].primary.map(|x| 1 - x) != rows[r].primary
                || rows[l].third.map(|x| 1 - x) != rows[r].third
                || rows[l].even != rows[r].even
                || rows[l].xdirection != rows[r].xdirection
            {
                return Err(format!("negation {curve}/{d}"));
            }
        }
    }
    let mut stats = Ops::default();
    let mut rotated = vec![None; rows.len()];
    let mut streams = String::from("kind\tcurve\treplicate\tlogical\tseed_hex\n");
    let mut null_seeds = [[[0_u8; 32]; REPLICATES as usize]; 6];
    for (curve, s) in PANEL.iter().enumerate() {
        let n = ((s.r - 1) / 2) as usize;
        let sd = seed("H123/pair-rotation/v1", curve as u32, 0, 0, &mut stats);
        let rotation = 1 + (u64::from_be_bytes(sd[..8].try_into().unwrap()) as usize % (n - 1));
        streams.push_str(&format!("rotation\t{curve}\t0\t0\t{}\n", hx(&sd)));
        for local in 0..n {
            let source = (local + n - rotation) % n;
            let source_row = offsets[curve] + source;
            let l = offsets[curve] + local;
            let r = offsets[curve] + (s.r - 1 - local as i64) as usize - 1;
            rotated[l] = rows[source_row].primary;
            rotated[r] = rows[source_row].primary.map(|x| 1 - x)
        }
    }
    for curve in 0..6 {
        for rep in 0..REPLICATES {
            let sd = seed("H123/null-pair-flips/v1", curve as u32, rep, 0, &mut stats);
            null_seeds[curve][rep as usize] = sd;
            streams.push_str(&format!("null\t{curve}\t{rep}\t0\t{}\n", hx(&sd)))
        }
    }
    let arms = vec![
        Arm {
            name: "primary_h1",
            bits: rows.iter().map(|r| r.primary).collect(),
            sym: Sym::Odd,
        },
        Arm {
            name: "secondary_h3",
            bits: rows.iter().map(|r| r.third).collect(),
            sym: Sym::Odd,
        },
        Arm {
            name: "even_h2",
            bits: rows.iter().map(|r| r.even).collect(),
            sym: Sym::Even,
        },
        Arm {
            name: "x_direction_h1",
            bits: rows.iter().map(|r| r.xdirection).collect(),
            sym: Sym::Even,
        },
        Arm {
            name: "scaled_h1",
            bits: rows.iter().map(|r| r.scaled).collect(),
            sym: Sym::Odd,
        },
        Arm {
            name: "pair_rotation",
            bits: rotated,
            sym: Sym::Odd,
        },
        Arm {
            name: "rational_zero",
            bits: vec![Some(0); rows.len()],
            sym: Sym::Even,
        },
        Arm {
            name: "planted",
            bits: labels.iter().copied().map(Some).collect(),
            sym: Sym::Odd,
        },
    ];
    let mut results = BTreeMap::new();
    let mut calibration =
        String::from("arm\tcoverage\tmatches\tpolarity\tnull_exceedances\tp_num\tp_den\n");
    for a in &arms {
        let (coverage, matches, polarity) = score(a, &labels, &mut stats);
        let mut exceedances = 0;
        for rep in 0..REPLICATES {
            if null_score(a, &labels, &pairs, rep, &null_seeds, &mut stats) >= matches {
                exceedances += 1
            }
        }
        calibration.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t4097\n",
            a.name,
            coverage,
            matches,
            polarity,
            exceedances,
            exceedances + 1
        ));
        results.insert(
            a.name,
            ArmResult {
                coverage,
                matches,
                polarity,
                exceedances,
            },
        );
    }
    let mut ledger=String::from("curve\td\tqx\tqy\th0\th1\th2\th3\tprimary_bit\th3_bit\th2_bit\txh0\txh1\txh2\txh3\tx_bit\tsh0\tsh1\tsh2\tsh3\tscaled_bit\n");
    for r in &rows {
        ledger.push_str(&row_text(r))
    }
    let mut costs=String::from("phase\tcurve\tfp_add\tfp_mul\tfp_inv\texponent_bits\tpoly_add\tpoly_mul\tpoint_add\tpoint_double\tlegendre\tseed_derivation\tlabel_comparison\n");
    for (name, value) in [
        ("setup", setup),
        ("primary_expansion", expansion),
        ("primary_character", primary_chi),
        ("secondary_characters", secondary_chi),
        ("controls", controls),
        ("statistics", stats),
    ] {
        costs.push_str(&format!("{name}\tall\t{}\n", value.tsv()))
    }
    for curve in 0..6 {
        costs.push_str(&format!(
            "cold_primary\t{curve}\t{}\n",
            cold_primary[curve].tsv()
        ));
        costs.push_str(&format!(
            "cold_controls\t{curve}\t{}\n",
            cold_controls[curve].tsv()
        ))
    }
    for (name, expected) in [
        ("ledger.tsv", &ledger),
        ("calibration.tsv", &calibration),
        ("seed-streams.tsv", &streams),
        ("costs.tsv", &costs),
    ] {
        let actual = fs::read_to_string(dir.join(name)).map_err(|e| e.to_string())?;
        if actual != *expected {
            return Err(format!("{name} semantic mismatch"));
        }
    }
    let primary = results["primary_h1"];
    let verdict = if primary.coverage == rows.len() as u64 && primary.matches == rows.len() as u64 {
        "EXACT_PRIMARY"
    } else {
        "CALIBRATED_NONEXACT"
    };
    let arm_json=arms.iter().map(|a|{let z=results[a.name];format!("{{\"arm\":\"{}\",\"coverage\":{},\"matches\":{},\"polarity\":{},\"null_exceedances\":{},\"empirical_p_num\":{},\"empirical_p_den\":4097}}",a.name,z.coverage,z.matches,z.polarity,z.exceedances,z.exceedances+1)}).collect::<Vec<_>>().join(",");
    let result=format!("{{\"schema\":\"isogeny-labs/h123-hasse-jets-result/v1\",\"protocol_id\":\"H123-TARGET-TETHERED-HASSE-JETS-001\",\"verdict\":\"{verdict}\",\"curves\":6,\"targets\":566,\"pairs\":283,\"panel_sha256\":\"{PANEL_SHA256}\",\"seeds_sha256\":\"{SEEDS_SHA256}\",\"ledger_sha256\":\"{}\",\"calibration_sha256\":\"{}\",\"seed_streams_sha256\":\"{}\",\"costs_sha256\":\"{}\",\"arms\":[{arm_json}]}}\n",hx(&sha256(ledger.as_bytes())),hx(&sha256(calibration.as_bytes())),hx(&sha256(streams.as_bytes())),hx(&sha256(costs.as_bytes())));
    if fs::read_to_string(dir.join("result.json")).map_err(|e| e.to_string())? != result {
        return Err("result.json semantic mismatch".into());
    }
    Ok(format!(
        "H123 verifier PASS rows={} ledger_sha256={}",
        rows.len(),
        hx(&sha256(ledger.as_bytes()))
    ))
}

fn selftest() -> Result<(), String> {
    let mut o = Ops::default();
    let h = checked(7, 1, 1, 1, 0, &mut o)?;
    let hn = checked(7, 1, 1, 6, 0, &mut o)?;
    if hn[1] != modulo(-h[1] as i128, 7) || hn[2] != h[2] || hn[3] != modulo(-h[3] as i128, 7) {
        return Err("parity".into());
    }
    if hx(&sha256(b"abc")) != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("sha".into());
    }
    println!("H123 verifier self-test: PASS");
    Ok(())
}
fn main() {
    let a: Vec<String> = env::args().collect();
    let r = if a.len() == 2 && a[1] == "--self-test" {
        selftest()
    } else if a.len() == 4 {
        verify(Path::new(&a[1]), Path::new(&a[2]), Path::new(&a[3])).map(|x| println!("{x}"))
    } else {
        eprintln!("usage: h123_verify PANEL SEEDS DIR | --self-test");
        std::process::exit(2)
    };
    if let Err(e) = r {
        eprintln!("H123 verifier refusal: {e}");
        std::process::exit(1)
    }
}
