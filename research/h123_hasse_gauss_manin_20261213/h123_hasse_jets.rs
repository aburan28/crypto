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
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    gx: u64,
    gy: u64,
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
    fn delta(self, before: Self) -> Self {
        Self {
            fp_add: self.fp_add - before.fp_add,
            fp_mul: self.fp_mul - before.fp_mul,
            fp_inv: self.fp_inv - before.fp_inv,
            exponent_bits: self.exponent_bits - before.exponent_bits,
            poly_add: self.poly_add - before.poly_add,
            poly_mul: self.poly_mul - before.poly_mul,
            point_add: self.point_add - before.point_add,
            point_double: self.point_double - before.point_double,
            legendre: self.legendre - before.legendre,
            seed_derivation: self.seed_derivation - before.seed_derivation,
            label_comparison: self.label_comparison - before.label_comparison,
        }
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
    A(u64, u64),
}

fn addm(x: u64, y: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.fp_add += 1;
    ((x as u128 + y as u128) % p as u128) as u64
}

fn subm(x: u64, y: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.fp_add += 1;
    ((x as u128 + p as u128 - y as u128) % p as u128) as u64
}

fn mulm(x: u64, y: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.fp_mul += 1;
    ((x as u128 * y as u128) % p as u128) as u64
}

fn powm(mut x: u64, mut n: u64, p: u64, ops: &mut Ops) -> u64 {
    let mut z = 1;
    while n != 0 {
        ops.exponent_bits += 1;
        if n & 1 == 1 {
            z = mulm(z, x, p, ops);
        }
        n >>= 1;
        if n != 0 {
            x = mulm(x, x, p, ops);
        }
    }
    z
}

fn invm(x: u64, p: u64, ops: &mut Ops) -> Result<u64, String> {
    if x == 0 {
        return Err("zero inverse".into());
    }
    ops.fp_inv += 1;
    Ok(powm(x, p - 2, p, ops))
}

fn rhs(spec: Spec, x: u64, ops: &mut Ops) -> u64 {
    let x2 = mulm(x, x, spec.p, ops);
    let x3 = mulm(x2, x, spec.p, ops);
    let ax = mulm(spec.a, x, spec.p, ops);
    let s = addm(x3, ax, spec.p, ops);
    addm(s, spec.b, spec.p, ops)
}

fn point_add(spec: Spec, left: Point, right: Point, ops: &mut Ops) -> Result<Point, String> {
    match (left, right) {
        (Point::O, q) | (q, Point::O) => Ok(q),
        (Point::A(x1, y1), Point::A(x2, y2)) => {
            let ysum = addm(y1, y2, spec.p, ops);
            if x1 == x2 && ysum == 0 {
                ops.point_add += 1;
                return Ok(Point::O);
            }
            let doubling = left == right;
            let slope = if doubling {
                let x2v = mulm(x1, x1, spec.p, ops);
                let three_x2 = mulm(3, x2v, spec.p, ops);
                let numerator = addm(three_x2, spec.a, spec.p, ops);
                let denominator = mulm(2, y1, spec.p, ops);
                let inv = invm(denominator, spec.p, ops)?;
                mulm(numerator, inv, spec.p, ops)
            } else {
                let numerator = subm(y2, y1, spec.p, ops);
                let denominator = subm(x2, x1, spec.p, ops);
                let inv = invm(denominator, spec.p, ops)?;
                mulm(numerator, inv, spec.p, ops)
            };
            let slope2 = mulm(slope, slope, spec.p, ops);
            let x3 = subm(subm(slope2, x1, spec.p, ops), x2, spec.p, ops);
            let y3 = subm(
                mulm(slope, subm(x1, x3, spec.p, ops), spec.p, ops),
                y1,
                spec.p,
                ops,
            );
            if doubling {
                ops.point_double += 1;
            } else {
                ops.point_add += 1;
            }
            Ok(Point::A(x3, y3))
        }
    }
}

fn scalar_mul(spec: Spec, mut n: u64, mut q: Point, ops: &mut Ops) -> Result<Point, String> {
    let mut z = Point::O;
    while n != 0 {
        if n & 1 == 1 {
            z = point_add(spec, z, q, ops)?;
        }
        n >>= 1;
        if n != 0 {
            q = point_add(spec, q, q, ops)?;
        }
    }
    Ok(z)
}

fn add_poly_term(cell: &mut u64, value: u64, coefficient: u64, p: u64, ops: &mut Ops) {
    let term = if coefficient == 1 {
        value
    } else {
        ops.poly_mul += 1;
        ((value as u128 * coefficient as u128) % p as u128) as u64
    };
    ops.poly_add += 1;
    *cell = ((*cell as u128 + term as u128) % p as u128) as u64;
}

fn hasse_jets(p: u64, a: u64, b: u64, da: u64, db: u64, ops: &mut Ops) -> Vec<u64> {
    let n = (p - 1) as usize / 2;
    let target = p as usize - 1;
    let mut factorial = vec![1_u64; n + 1];
    for index in 1..=n {
        factorial[index] = mulm(factorial[index - 1], index as u64, p, ops);
    }
    let mut inverse_factorial = vec![1_u64; n + 1];
    inverse_factorial[n] = invm(factorial[n], p, ops).expect("n! nonzero below p");
    for index in (1..=n).rev() {
        inverse_factorial[index - 1] = mulm(inverse_factorial[index], index as u64, p, ops);
    }
    let mut a_power = vec![1_u64; n + 1];
    let mut b_power = vec![1_u64; n + 1];
    let mut da_power = vec![1_u64; n + 1];
    let mut db_power = vec![1_u64; n + 1];
    for index in 1..=n {
        a_power[index] = mulm(a_power[index - 1], a, p, ops);
        b_power[index] = mulm(b_power[index - 1], b, p, ops);
        da_power[index] = mulm(da_power[index - 1], da, p, ops);
        db_power[index] = mulm(db_power[index - 1], db, p, ops);
    }
    let mut coefficients = vec![0_u64; n + 1];
    for cubes in 0..=n {
        let remaining = n - cubes;
        let need_linear = target as isize - 3 * cubes as isize;
        if need_linear < 0 || need_linear as usize > remaining {
            continue;
        }
        let linear = need_linear as usize;
        let constant = remaining - linear;
        let choose_roles = mulm(
            factorial[n],
            mulm(
                inverse_factorial[cubes],
                mulm(
                    inverse_factorial[linear],
                    inverse_factorial[constant],
                    p,
                    ops,
                ),
                p,
                ops,
            ),
            p,
            ops,
        );
        for linear_u in 0..=linear {
            let choose_linear = mulm(
                factorial[linear],
                mulm(
                    inverse_factorial[linear_u],
                    inverse_factorial[linear - linear_u],
                    p,
                    ops,
                ),
                p,
                ops,
            );
            for constant_u in 0..=constant {
                let u_degree = linear_u + constant_u;
                let choose_constant = mulm(
                    factorial[constant],
                    mulm(
                        inverse_factorial[constant_u],
                        inverse_factorial[constant - constant_u],
                        p,
                        ops,
                    ),
                    p,
                    ops,
                );
                let mut term = choose_roles;
                for factor in [
                    choose_linear,
                    choose_constant,
                    a_power[linear - linear_u],
                    da_power[linear_u],
                    b_power[constant - constant_u],
                    db_power[constant_u],
                ] {
                    ops.poly_mul += 1;
                    term = ((term as u128 * factor as u128) % p as u128) as u64;
                }
                ops.poly_add += 1;
                coefficients[u_degree] =
                    ((coefficients[u_degree] as u128 + term as u128) % p as u128) as u64;
            }
        }
    }
    coefficients
}

fn hasse_direct(p: u64, a: u64, b: u64, ops: &mut Ops) -> u64 {
    let n = (p - 1) as usize / 2;
    let width = 3 * n + 1;
    let mut current = vec![0_u64; width];
    current[0] = 1;
    for step in 0..n {
        let mut next = vec![0_u64; width];
        for degree in 0..=3 * step {
            let value = current[degree];
            if value == 0 {
                continue;
            }
            add_poly_term(&mut next[degree + 3], value, 1, p, ops);
            add_poly_term(&mut next[degree + 1], value, a, p, ops);
            add_poly_term(&mut next[degree], value, b, p, ops);
        }
        current = next;
    }
    current[p as usize - 1]
}

fn eval_coefficients(coefficients: &[u64], u: u64, p: u64, ops: &mut Ops) -> u64 {
    let mut value = 0;
    for coefficient in coefficients.iter().rev() {
        value = mulm(value, u, p, ops);
        value = addm(value, *coefficient, p, ops);
    }
    value
}

fn checked_jets(
    p: u64,
    a: u64,
    b: u64,
    da: u64,
    db: u64,
    ops: &mut Ops,
) -> Result<[u64; 4], String> {
    let coefficients = hasse_jets(p, a, b, da, db, ops);
    for u in 0..p {
        let au = addm(a, mulm(u, da, p, ops), p, ops);
        let bu = addm(b, mulm(u, db, p, ops), p, ops);
        let direct = hasse_direct(p, au, bu, ops);
        let expanded = eval_coefficients(&coefficients, u, p, ops);
        if direct != expanded {
            return Err(format!("direct coefficient identity p={p} u={u}"));
        }
    }
    Ok([
        coefficients.first().copied().unwrap_or(0),
        coefficients.get(1).copied().unwrap_or(0),
        coefficients.get(2).copied().unwrap_or(0),
        coefficients.get(3).copied().unwrap_or(0),
    ])
}

fn character(value: u64, p: u64, ops: &mut Ops) -> Option<u8> {
    ops.legendre += 1;
    if value == 0 {
        None
    } else if powm(value, (p - 1) / 2, p, ops) == 1 {
        Some(0)
    } else {
        Some(1)
    }
}

fn coordinate_candidate(
    p: u64,
    a: u64,
    b: u64,
    x: u64,
    y: u64,
    expansion_ops: &mut Ops,
    primary_character_ops: &mut Ops,
    secondary_character_ops: &mut Ops,
) -> Result<([u64; 4], Option<u8>, Option<u8>, Option<u8>), String> {
    let xy = mulm(x, y, p, expansion_ops);
    let minus_xy = subm(0, xy, p, expansion_ops);
    let h = checked_jets(p, a, b, y, minus_xy, expansion_ops)?;
    let primary = character(h[1], p, primary_character_ops);
    let third = character(h[3], p, secondary_character_ops);
    let even = character(h[2], p, secondary_character_ops);
    Ok((h, primary, third, even))
}

fn unhex(text: &str) -> [u8; 32] {
    assert_eq!(text.len(), 64);
    std::array::from_fn(|index| u8::from_str_radix(&text[2 * index..2 * index + 2], 16).unwrap())
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

fn child_seed(domain: &str, curve: u32, middle: u32, logical: u32, ops: &mut Ops) -> [u8; 32] {
    let mut bytes = domain.as_bytes().to_vec();
    bytes.push(0);
    bytes.extend_from_slice(&unhex(MASTER_HEX));
    bytes.extend_from_slice(&curve.to_be_bytes());
    bytes.extend_from_slice(&middle.to_be_bytes());
    bytes.extend_from_slice(&logical.to_be_bytes());
    ops.seed_derivation += 1;
    sha256(&bytes)
}

#[derive(Clone)]
struct Row {
    curve: usize,
    d: u64,
    qx: u64,
    qy: u64,
    h: [u64; 4],
    xh: [u64; 4],
    sh: [u64; 4],
    primary: Option<u8>,
    third: Option<u8>,
    even: Option<u8>,
    xdirection: Option<u8>,
    scaled: Option<u8>,
}

fn bit_text(bit: Option<u8>) -> String {
    bit.map_or_else(|| "-1".into(), |value| value.to_string())
}

fn row_line(row: &Row) -> String {
    format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        row.curve,
        row.d,
        row.qx,
        row.qy,
        row.h[0],
        row.h[1],
        row.h[2],
        row.h[3],
        bit_text(row.primary),
        bit_text(row.third),
        bit_text(row.even),
        row.xh[0],
        row.xh[1],
        row.xh[2],
        row.xh[3],
        bit_text(row.xdirection),
        row.sh[0],
        row.sh[1],
        row.sh[2],
        row.sh[3],
        bit_text(row.scaled)
    )
}

#[derive(Clone, Copy)]
enum Symmetry {
    Odd,
    Even,
}

#[derive(Clone)]
struct Arm {
    name: &'static str,
    bits: Vec<Option<u8>>,
    symmetry: Symmetry,
}

#[derive(Clone, Copy)]
struct ArmResult {
    coverage: u64,
    matches: u64,
    polarity: u8,
    exceedances: u64,
}

fn score(arm: &Arm, labels: &[u8], ops: &mut Ops) -> (u64, u64, u8) {
    let mut coverage = 0;
    let mut matches0 = 0;
    for (bit, label) in arm.bits.iter().zip(labels) {
        if let Some(value) = bit {
            coverage += 1;
            ops.label_comparison += 1;
            if value == label {
                matches0 += 1;
            }
        }
    }
    let matches1 = coverage - matches0;
    if matches0 >= matches1 {
        (coverage, matches0, 0)
    } else {
        (coverage, matches1, 1)
    }
}

fn null_score(
    arm: &Arm,
    labels: &[u8],
    pair_indices: &[(usize, usize, usize, usize)],
    replicate: u32,
    null_seeds: &[[[u8; 32]; REPLICATES as usize]; 6],
    ops: &mut Ops,
) -> u64 {
    let mut matches0 = 0;
    let mut coverage = 0;
    for &(curve, local_pair, left, right) in pair_indices {
        if arm.bits[left].is_none() || arm.bits[right].is_none() {
            continue;
        }
        let seed = &null_seeds[curve][replicate as usize];
        let within = local_pair;
        let random = (seed[within / 8] >> (within % 8)) & 1;
        let other = match arm.symmetry {
            Symmetry::Odd => 1 - random,
            Symmetry::Even => random,
        };
        ops.label_comparison += 2;
        matches0 += u64::from(random == labels[left]);
        matches0 += u64::from(other == labels[right]);
        coverage += 2;
    }
    matches0.max(coverage - matches0)
}

fn file_hash(path: &Path) -> Result<String, String> {
    fs::read(path)
        .map(|bytes| hex(&sha256(&bytes)))
        .map_err(|error| error.to_string())
}

fn generate(panel: &Path, seeds: &Path, output: &Path) -> Result<(), String> {
    if file_hash(panel)? != PANEL_SHA256 {
        return Err("panel SHA-256 mismatch".into());
    }
    if file_hash(seeds)? != SEEDS_SHA256 {
        return Err("seed manifest SHA-256 mismatch".into());
    }
    fs::create_dir_all(output).map_err(|error| error.to_string())?;

    let mut setup_ops = Ops::default();
    let mut primary_expansion_ops = Ops::default();
    let mut primary_character_ops = Ops::default();
    let mut secondary_character_ops = Ops::default();
    let mut control_ops = Ops::default();
    let mut rows = Vec::new();
    let mut labels = Vec::new();
    let mut cold_primary = Vec::new();
    let mut cold_controls = Vec::new();

    for (curve, spec) in PANEL.iter().copied().enumerate() {
        let generator = Point::A(spec.gx, spec.gy);
        if rhs(spec, spec.gx, &mut setup_ops) != mulm(spec.gy, spec.gy, spec.p, &mut setup_ops) {
            return Err(format!("generator off curve {curve}"));
        }
        if scalar_mul(spec, spec.r, generator, &mut setup_ops)? != Point::O {
            return Err(format!("generator order {curve}"));
        }
        for d in 1..spec.r {
            let point = scalar_mul(spec, d, generator, &mut setup_ops)?;
            let Point::A(x, y) = point else {
                return Err(format!("target infinity {curve}/{d}"));
            };
            labels.push((d & 1) as u8);

            let before_expansion = primary_expansion_ops;
            let before_character = primary_character_ops;
            let (h, primary, third, even) = coordinate_candidate(
                spec.p,
                spec.a,
                spec.b,
                x,
                y,
                &mut primary_expansion_ops,
                &mut primary_character_ops,
                &mut secondary_character_ops,
            )?;
            if d == 1 {
                let mut cold = primary_expansion_ops.delta(before_expansion);
                let character = primary_character_ops.delta(before_character);
                cold.fp_add += character.fp_add;
                cold.fp_mul += character.fp_mul;
                cold.fp_inv += character.fp_inv;
                cold.exponent_bits += character.exponent_bits;
                cold.legendre += character.legendre;
                cold_primary.push(cold);
            }

            let before_control = control_ops;
            let x2 = mulm(x, x, spec.p, &mut control_ops);
            let minus_x2 = subm(0, x2, spec.p, &mut control_ops);
            let xh = checked_jets(spec.p, spec.a, spec.b, x, minus_x2, &mut control_ops)?;
            let xdirection = character(xh[1], spec.p, &mut control_ops);

            let lambda2 = 4 % spec.p;
            let lambda3 = 8 % spec.p;
            let lambda4 = 16 % spec.p;
            let lambda6 = 64 % spec.p;
            let sa = mulm(lambda4, spec.a, spec.p, &mut control_ops);
            let sb = mulm(lambda6, spec.b, spec.p, &mut control_ops);
            let sx = mulm(lambda2, x, spec.p, &mut control_ops);
            let sy = mulm(lambda3, y, spec.p, &mut control_ops);
            let sxy = mulm(sx, sy, spec.p, &mut control_ops);
            let sh = checked_jets(
                spec.p,
                sa,
                sb,
                sy,
                subm(0, sxy, spec.p, &mut control_ops),
                &mut control_ops,
            )?;
            let inverse_lambda = invm(2, spec.p, &mut control_ops)?;
            let mut factor = 1;
            for degree in 0..=3 {
                if sh[degree] != mulm(h[degree], factor, spec.p, &mut control_ops) {
                    return Err(format!("coordinate scaling {curve}/{d}/{degree}"));
                }
                factor = mulm(factor, inverse_lambda, spec.p, &mut control_ops);
            }
            let scaled = character(sh[1], spec.p, &mut control_ops);
            if d == 1 {
                cold_controls.push(control_ops.delta(before_control));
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
        }
    }

    let mut offsets = [0_usize; 6];
    let mut cursor = 0;
    for (curve, spec) in PANEL.iter().enumerate() {
        offsets[curve] = cursor;
        cursor += (spec.r - 1) as usize;
    }
    let mut pair_indices = Vec::new();
    for (curve, spec) in PANEL.iter().enumerate() {
        for d in 1..=(spec.r - 1) / 2 {
            let left = offsets[curve] + d as usize - 1;
            let right = offsets[curve] + (spec.r - d) as usize - 1;
            pair_indices.push((curve, d as usize - 1, left, right));
            if rows[left].primary.map(|bit| 1 - bit) != rows[right].primary {
                return Err(format!("primary negation {curve}/{d}"));
            }
            if rows[left].third.map(|bit| 1 - bit) != rows[right].third {
                return Err(format!("third negation {curve}/{d}"));
            }
            if rows[left].even != rows[right].even
                || rows[left].xdirection != rows[right].xdirection
            {
                return Err(format!("even negation {curve}/{d}"));
            }
        }
    }

    let mut statistics_ops = Ops::default();
    let mut rotated = vec![None; rows.len()];
    let mut streams = String::from("kind\tcurve\treplicate\tlogical\tseed_hex\n");
    let mut null_seeds = [[[0_u8; 32]; REPLICATES as usize]; 6];
    for (curve, spec) in PANEL.iter().enumerate() {
        let pairs = ((spec.r - 1) / 2) as usize;
        let seed = child_seed(
            "H123/pair-rotation/v1",
            curve as u32,
            0,
            0,
            &mut statistics_ops,
        );
        let rotation =
            1 + (u64::from_be_bytes(seed[..8].try_into().unwrap()) as usize % (pairs - 1));
        streams.push_str(&format!("rotation\t{curve}\t0\t0\t{}\n", hex(&seed)));
        for local in 0..pairs {
            let source = (local + pairs - rotation) % pairs;
            let source_row = offsets[curve] + source;
            let left = offsets[curve] + local;
            let right = offsets[curve] + (spec.r - 1 - local as u64) as usize - 1;
            rotated[left] = rows[source_row].primary;
            rotated[right] = rows[source_row].primary.map(|bit| 1 - bit);
        }
    }
    for curve in 0..PANEL.len() {
        for replicate in 0..REPLICATES {
            let seed = child_seed(
                "H123/null-pair-flips/v1",
                curve as u32,
                replicate,
                0,
                &mut statistics_ops,
            );
            null_seeds[curve][replicate as usize] = seed;
            streams.push_str(&format!("null\t{curve}\t{replicate}\t0\t{}\n", hex(&seed)));
        }
    }

    let arms = vec![
        Arm {
            name: "primary_h1",
            bits: rows.iter().map(|row| row.primary).collect(),
            symmetry: Symmetry::Odd,
        },
        Arm {
            name: "secondary_h3",
            bits: rows.iter().map(|row| row.third).collect(),
            symmetry: Symmetry::Odd,
        },
        Arm {
            name: "even_h2",
            bits: rows.iter().map(|row| row.even).collect(),
            symmetry: Symmetry::Even,
        },
        Arm {
            name: "x_direction_h1",
            bits: rows.iter().map(|row| row.xdirection).collect(),
            symmetry: Symmetry::Even,
        },
        Arm {
            name: "scaled_h1",
            bits: rows.iter().map(|row| row.scaled).collect(),
            symmetry: Symmetry::Odd,
        },
        Arm {
            name: "pair_rotation",
            bits: rotated,
            symmetry: Symmetry::Odd,
        },
        Arm {
            name: "rational_zero",
            bits: vec![Some(0); rows.len()],
            symmetry: Symmetry::Even,
        },
        Arm {
            name: "planted",
            bits: labels.iter().copied().map(Some).collect(),
            symmetry: Symmetry::Odd,
        },
    ];

    let mut arm_results = BTreeMap::new();
    let mut calibration =
        String::from("arm\tcoverage\tmatches\tpolarity\tnull_exceedances\tp_num\tp_den\n");
    for arm in &arms {
        let (coverage, matches, polarity) = score(arm, &labels, &mut statistics_ops);
        let mut exceedances = 0;
        for replicate in 0..REPLICATES {
            if null_score(
                arm,
                &labels,
                &pair_indices,
                replicate,
                &null_seeds,
                &mut statistics_ops,
            ) >= matches
            {
                exceedances += 1;
            }
        }
        calibration.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t4097\n",
            arm.name,
            coverage,
            matches,
            polarity,
            exceedances,
            exceedances + 1
        ));
        arm_results.insert(
            arm.name,
            ArmResult {
                coverage,
                matches,
                polarity,
                exceedances,
            },
        );
    }

    let mut ledger = String::from(
        "curve\td\tqx\tqy\th0\th1\th2\th3\tprimary_bit\th3_bit\th2_bit\txh0\txh1\txh2\txh3\tx_bit\tsh0\tsh1\tsh2\tsh3\tscaled_bit\n",
    );
    for row in &rows {
        ledger.push_str(&row_line(row));
    }

    let mut costs = String::from(
        "phase\tcurve\tfp_add\tfp_mul\tfp_inv\texponent_bits\tpoly_add\tpoly_mul\tpoint_add\tpoint_double\tlegendre\tseed_derivation\tlabel_comparison\n",
    );
    costs.push_str(&format!("setup\tall\t{}\n", setup_ops.tsv()));
    costs.push_str(&format!(
        "primary_expansion\tall\t{}\n",
        primary_expansion_ops.tsv()
    ));
    costs.push_str(&format!(
        "primary_character\tall\t{}\n",
        primary_character_ops.tsv()
    ));
    costs.push_str(&format!(
        "secondary_characters\tall\t{}\n",
        secondary_character_ops.tsv()
    ));
    costs.push_str(&format!("controls\tall\t{}\n", control_ops.tsv()));
    costs.push_str(&format!("statistics\tall\t{}\n", statistics_ops.tsv()));
    for curve in 0..PANEL.len() {
        costs.push_str(&format!(
            "cold_primary\t{curve}\t{}\n",
            cold_primary[curve].tsv()
        ));
        costs.push_str(&format!(
            "cold_controls\t{curve}\t{}\n",
            cold_controls[curve].tsv()
        ));
    }

    let primary = arm_results["primary_h1"];
    let verdict = if primary.coverage == rows.len() as u64 && primary.matches == rows.len() as u64 {
        "EXACT_PRIMARY"
    } else {
        "CALIBRATED_NONEXACT"
    };
    let arm_json = arms
        .iter()
        .map(|arm| {
            let result = arm_results[arm.name];
            format!(
                "{{\"arm\":\"{}\",\"coverage\":{},\"matches\":{},\"polarity\":{},\"null_exceedances\":{},\"empirical_p_num\":{},\"empirical_p_den\":4097}}",
                arm.name,
                result.coverage,
                result.matches,
                result.polarity,
                result.exceedances,
                result.exceedances + 1
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let result = format!(
        "{{\"schema\":\"isogeny-labs/h123-hasse-jets-result/v1\",\"protocol_id\":\"H123-TARGET-TETHERED-HASSE-JETS-001\",\"verdict\":\"{verdict}\",\"curves\":6,\"targets\":566,\"pairs\":283,\"panel_sha256\":\"{PANEL_SHA256}\",\"seeds_sha256\":\"{SEEDS_SHA256}\",\"ledger_sha256\":\"{}\",\"calibration_sha256\":\"{}\",\"seed_streams_sha256\":\"{}\",\"costs_sha256\":\"{}\",\"arms\":[{arm_json}]}}\n",
        hex(&sha256(ledger.as_bytes())),
        hex(&sha256(calibration.as_bytes())),
        hex(&sha256(streams.as_bytes())),
        hex(&sha256(costs.as_bytes()))
    );

    fs::write(output.join("ledger.tsv"), ledger).map_err(|error| error.to_string())?;
    fs::write(output.join("calibration.tsv"), calibration).map_err(|error| error.to_string())?;
    fs::write(output.join("seed-streams.tsv"), streams).map_err(|error| error.to_string())?;
    fs::write(output.join("costs.tsv"), costs).map_err(|error| error.to_string())?;
    fs::write(output.join("result.json"), result).map_err(|error| error.to_string())?;
    Ok(())
}

fn self_test() -> Result<(), String> {
    let mut ops = Ops::default();
    let p = 7;
    let a = 1;
    let b = 1;
    let x = 0;
    let y = 1;
    let xy = mulm(x, y, p, &mut ops);
    let h = checked_jets(p, a, b, y, subm(0, xy, p, &mut ops), &mut ops)?;
    let hn = checked_jets(p, a, b, subm(0, y, p, &mut ops), xy, &mut ops)?;
    if hn[1] != subm(0, h[1], p, &mut ops) || hn[2] != h[2] || hn[3] != subm(0, h[3], p, &mut ops) {
        return Err("jet parity self-test".into());
    }
    if hex(&sha256(b"abc")) != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("SHA-256 self-test".into());
    }
    println!("H123 producer self-test: PASS");
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let outcome = if args.len() == 2 && args[1] == "--self-test" {
        self_test()
    } else if args.len() == 4 {
        generate(
            Path::new(&args[1]),
            Path::new(&args[2]),
            Path::new(&args[3]),
        )
    } else {
        eprintln!("usage: h123_hasse_jets PANEL SEEDS OUT | --self-test");
        std::process::exit(2);
    };
    if let Err(error) = outcome {
        eprintln!("H123 producer failure: {error}");
        std::process::exit(1);
    }
}
