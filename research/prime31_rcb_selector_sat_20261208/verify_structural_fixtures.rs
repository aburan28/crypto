//! Dependency-free verifier for the frozen small-field structural relations.
//!
//! Compile with `rustc`. This derives every canonical base, weighted slot,
//! planted-00 public target and canonical relation digest without candidate
//! source or solver feedback.

use std::fmt::Write as _;

const WEIGHTS: [u64; 8] = [1, 3, 5, 7, 11, 13, 17, 19];
const INDICES: [usize; 8] = [0, 0, 2, 2, 0, 0, 2, 2];
const SIGNS: [bool; 8] = [false, true, true, false, false, true, true, false];

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy)]
struct Fixture {
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    base: [Point; 4],
    target: Point,
    relation_bytes: usize,
    relation_sha256: &'static str,
}

const FIXTURES: [Fixture; 5] = [
    Fixture {
        bits: 5,
        p: 31,
        a: 1,
        b: 3,
        order: 41,
        base: [
            Point { x: 1, y: 6 },
            Point { x: 3, y: 8 },
            Point { x: 4, y: 3 },
            Point { x: 5, y: 3 },
        ],
        target: Point { x: 5, y: 28 },
        relation_bytes: 860,
        relation_sha256: "4962251c2fe7069518c9c2f490ebe926eb5a2d4df6d2553521291691b877877a",
    },
    Fixture {
        bits: 7,
        p: 127,
        a: 1,
        b: 7,
        order: 109,
        base: [
            Point { x: 1, y: 3 },
            Point { x: 2, y: 12 },
            Point { x: 3, y: 52 },
            Point { x: 7, y: 22 },
        ],
        target: Point { x: 21, y: 79 },
        relation_bytes: 890,
        relation_sha256: "b972e3ed16a8816f7dc60eb762ad6f13edab28bbacd5e343f2cdc883b66c7624",
    },
    Fixture {
        bits: 13,
        p: 8_191,
        a: 1,
        b: 5,
        order: 8_053,
        base: [
            Point { x: 0, y: 789 },
            Point { x: 7, y: 1_544 },
            Point { x: 8, y: 1_609 },
            Point { x: 11, y: 529 },
        ],
        target: Point { x: 4_765, y: 170 },
        relation_bytes: 996,
        relation_sha256: "5836c08c0746affc17c94633771eab7b9336d26938f12a8bdb4ad41637c6f09e",
    },
    Fixture {
        bits: 17,
        p: 131_071,
        a: 1,
        b: 25,
        order: 131_101,
        base: [
            Point { x: 0, y: 5 },
            Point { x: 2, y: 44_072 },
            Point { x: 3, y: 61_061 },
            Point { x: 5, y: 64_935 },
        ],
        target: Point {
            x: 127_151,
            y: 125_392,
        },
        relation_bytes: 1_083,
        relation_sha256: "93a61a2341d1172c5adaa00f0adf5c43b2b0543feac6f5d6d15d3f608dae4a04",
    },
    Fixture {
        bits: 19,
        p: 524_287,
        a: 1,
        b: 9,
        order: 524_369,
        base: [
            Point { x: 0, y: 3 },
            Point { x: 4, y: 128_570 },
            Point { x: 8, y: 23 },
            Point { x: 10, y: 249_925 },
        ],
        target: Point {
            x: 81_704,
            y: 442_562,
        },
        relation_bytes: 1_117,
        relation_sha256: "6e1a7939e741d6cc08b554d3f75c7aecaf271d55feaec2c663fb0e2a1905ce3b",
    },
];

fn main() {
    if let Err(error) = run() {
        eprintln!("structural-fixture verification failed: {error}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    if hex(&sha256(b"abc")) != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("standalone SHA-256 self-test failed".into());
    }
    let mut summaries = Vec::new();
    for fixture in FIXTURES {
        if fixture.p + 1 != 1u64 << fixture.bits {
            return Err(format!("F_{} width mismatch", fixture.p));
        }
        let base = canonical_base(fixture)?;
        if base != fixture.base {
            return Err(format!("F_{} canonical base mismatch", fixture.p));
        }
        let slots = weighted_slots(fixture, base)?;
        let target = planted_target(fixture, &slots)?;
        if target != fixture.target || !on_curve(fixture, target) {
            return Err(format!("F_{} planted target mismatch", fixture.p));
        }
        for point in base.into_iter().chain(slots.into_iter().flatten()) {
            if !on_curve(fixture, point) || scalar_mul(fixture, fixture.order, point).is_some() {
                return Err(format!("F_{} point/order certificate mismatch", fixture.p));
            }
        }
        let relation = relation_json(fixture, &slots, target);
        let digest = hex(&sha256(relation.as_bytes()));
        if relation.len() != fixture.relation_bytes || digest != fixture.relation_sha256 {
            return Err(format!(
                "F_{} canonical relation digest mismatch: bytes {} expected {}; sha {} expected {}",
                fixture.p,
                relation.len(),
                fixture.relation_bytes,
                digest,
                fixture.relation_sha256
            ));
        }
        summaries.push(format!(
            "{{\"field_bits\":{},\"p\":{},\"target\":[{},{}],\"relation_bytes\":{},\"relation_sha256\":\"{}\"}}",
            fixture.bits,
            fixture.p,
            target.x,
            target.y,
            relation.len(),
            digest
        ));
    }
    println!(
        "{{\"schema\":\"prime31.rcb-selector-structural-fixture-audit/v1\",\"fixtures\":[{}],\"candidate_solver_invocations\":0}}",
        summaries.join(",")
    );
    Ok(())
}

fn canonical_base(fixture: Fixture) -> Result<[Point; 4], String> {
    let mut points = Vec::new();
    for x in 0..fixture.p {
        let rhs = add_mod(
            fixture.p,
            add_mod(
                fixture.p,
                mul_mod(fixture.p, mul_mod(fixture.p, x, x), x),
                mul_mod(fixture.p, fixture.a, x),
            ),
            fixture.b,
        );
        if let Some(y) = sqrt(fixture.p, rhs) {
            if y != 0 {
                points.push(Point {
                    x,
                    y: y.min(fixture.p - y),
                });
                if points.len() == 4 {
                    break;
                }
            }
        }
    }
    points
        .try_into()
        .map_err(|_| format!("F_{} has fewer than four canonical points", fixture.p))
}

fn weighted_slots(fixture: Fixture, base: [Point; 4]) -> Result<[[Point; 4]; 8], String> {
    let mut slots = [[Point { x: 0, y: 0 }; 4]; 8];
    for (slot, weight) in WEIGHTS.into_iter().enumerate() {
        for (index, point) in base.into_iter().enumerate() {
            slots[slot][index] = scalar_mul(fixture, weight, point)
                .ok_or_else(|| format!("F_{} weighted slot reached identity", fixture.p))?;
        }
    }
    Ok(slots)
}

fn planted_target(fixture: Fixture, slots: &[[Point; 4]; 8]) -> Result<Point, String> {
    let mut sum = None;
    for slot in 0..8 {
        let mut point = slots[slot][INDICES[slot]];
        if SIGNS[slot] {
            point.y = neg_mod(fixture.p, point.y);
        }
        sum = point_add(fixture, sum, Some(point));
    }
    sum.ok_or_else(|| format!("F_{} planted-00 target is identity", fixture.p))
}

fn relation_json(fixture: Fixture, slots: &[[Point; 4]; 8], target: Point) -> String {
    let mut output = format!(
        "{{\"schema\":\"prime31.selector-relation/v1\",\"case_id\":\"rcb-structural-f{}-b4-planted-00\",\"curve\":{{\"p\":{},\"a\":{},\"b\":{},\"order\":{}}},\"target\":{{\"x\":{},\"y\":{}}},\"slots\":[",
        fixture.bits, fixture.p, fixture.a, fixture.b, fixture.order, target.x, target.y
    );
    for (slot, points) in slots.iter().enumerate() {
        if slot != 0 {
            output.push(',');
        }
        write!(output, "{{\"label\":\"w{}\",\"points\":[", WEIGHTS[slot]).unwrap();
        for (index, point) in points.iter().enumerate() {
            if index != 0 {
                output.push(',');
            }
            write!(output, "{{\"x\":{},\"y\":{}}}", point.x, point.y).unwrap();
        }
        output.push_str("]}");
    }
    output.push_str("]}");
    output
}

fn on_curve(fixture: Fixture, point: Point) -> bool {
    let y2 = mul_mod(fixture.p, point.y, point.y);
    let x3 = mul_mod(fixture.p, mul_mod(fixture.p, point.x, point.x), point.x);
    y2 == add_mod(
        fixture.p,
        add_mod(fixture.p, x3, mul_mod(fixture.p, fixture.a, point.x)),
        fixture.b,
    )
}

fn point_add(fixture: Fixture, left: Option<Point>, right: Option<Point>) -> Option<Point> {
    let (left, right) = match (left, right) {
        (None, point) | (point, None) => return point,
        (Some(left), Some(right)) => (left, right),
    };
    if left.x == right.x && left.y == neg_mod(fixture.p, right.y) {
        return None;
    }
    let slope = if left == right {
        if left.y == 0 {
            return None;
        }
        let numerator = add_mod(
            fixture.p,
            mul_mod(fixture.p, 3, mul_mod(fixture.p, left.x, left.x)),
            fixture.a,
        );
        mul_mod(
            fixture.p,
            numerator,
            inverse(fixture.p, mul_mod(fixture.p, 2, left.y)),
        )
    } else {
        mul_mod(
            fixture.p,
            sub_mod(fixture.p, right.y, left.y),
            inverse(fixture.p, sub_mod(fixture.p, right.x, left.x)),
        )
    };
    let x = sub_mod(
        fixture.p,
        sub_mod(fixture.p, mul_mod(fixture.p, slope, slope), left.x),
        right.x,
    );
    let y = sub_mod(
        fixture.p,
        mul_mod(fixture.p, slope, sub_mod(fixture.p, left.x, x)),
        left.y,
    );
    Some(Point { x, y })
}

fn scalar_mul(fixture: Fixture, mut scalar: u64, point: Point) -> Option<Point> {
    let mut result = None;
    let mut addend = Some(point);
    while scalar != 0 {
        if scalar & 1 != 0 {
            result = point_add(fixture, result, addend);
        }
        addend = point_add(fixture, addend, addend);
        scalar >>= 1;
    }
    result
}

fn add_mod(p: u64, left: u64, right: u64) -> u64 {
    ((u128::from(left) + u128::from(right)) % u128::from(p)) as u64
}

fn neg_mod(p: u64, value: u64) -> u64 {
    if value == 0 {
        0
    } else {
        p - value
    }
}

fn sub_mod(p: u64, left: u64, right: u64) -> u64 {
    add_mod(p, left, neg_mod(p, right))
}

fn mul_mod(p: u64, left: u64, right: u64) -> u64 {
    (u128::from(left) * u128::from(right) % u128::from(p)) as u64
}

fn inverse(p: u64, value: u64) -> u64 {
    mod_pow(p, value, p - 2)
}

fn sqrt(p: u64, value: u64) -> Option<u64> {
    if value == 0 {
        return Some(0);
    }
    let root = mod_pow(p, value, (p + 1) / 4);
    (mul_mod(p, root, root) == value).then_some(root)
}

fn mod_pow(p: u64, mut base: u64, mut exponent: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul_mod(p, result, base);
        }
        base = mul_mod(p, base, base);
        exponent >>= 1;
    }
    result
}

const SHA256_INITIAL: [u32; 8] = [
    0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
];

const SHA256_ROUNDS: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

fn sha256(message: &[u8]) -> [u8; 32] {
    let mut padded = message.to_vec();
    let bit_len = (message.len() as u64).wrapping_mul(8);
    padded.push(0x80);
    while padded.len() % 64 != 56 {
        padded.push(0);
    }
    padded.extend_from_slice(&bit_len.to_be_bytes());
    let mut state = SHA256_INITIAL;
    for block in padded.chunks_exact(64) {
        let mut words = [0u32; 64];
        for index in 0..16 {
            words[index] = u32::from_be_bytes(block[4 * index..4 * index + 4].try_into().unwrap());
        }
        for index in 16..64 {
            let s0 = words[index - 15].rotate_right(7)
                ^ words[index - 15].rotate_right(18)
                ^ (words[index - 15] >> 3);
            let s1 = words[index - 2].rotate_right(17)
                ^ words[index - 2].rotate_right(19)
                ^ (words[index - 2] >> 10);
            words[index] = words[index - 16]
                .wrapping_add(s0)
                .wrapping_add(words[index - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = state;
        for index in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let choose = (e & f) ^ (!e & g);
            let t1 = h
                .wrapping_add(s1)
                .wrapping_add(choose)
                .wrapping_add(SHA256_ROUNDS[index])
                .wrapping_add(words[index]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let majority = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(majority);
            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        for (value, addition) in state.iter_mut().zip([a, b, c, d, e, f, g, h]) {
            *value = value.wrapping_add(addition);
        }
    }
    let mut output = [0u8; 32];
    for (index, word) in state.into_iter().enumerate() {
        output[4 * index..4 * index + 4].copy_from_slice(&word.to_be_bytes());
    }
    output
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}
