//! Matrices of exponents in Z/4, written in the ordered basis X,Y,Z,R,S.
pub type Vector = [u8; 5];
pub type Matrix = [Vector; 5];
pub const BASIS: Vector = [1, 4, 16, 64, 128];
pub const DEGREES: [usize; 4] = [1, 2, 4, 8];
pub const WITNESS: Matrix = [
    [0, 0, 1, 0, 0],
    [0, 1, 0, 0, 0],
    [1, 0, 0, 0, 0],
    [0, 0, 0, 2, 0],
    [0, 0, 0, 0, 2],
];

pub fn unpack(x: u8) -> Vector {
    [x & 3, x >> 2 & 3, x >> 4 & 3, x >> 6 & 1, x >> 7]
}
pub fn pack([a, b, c, d, e]: Vector) -> u8 {
    (a % 4) + 4 * (b % 4) + 16 * (c % 4) + 64 * (d % 2) + 128 * (e % 2)
}
pub fn trace(x: u8) -> u8 {
    let [a, b, c, d, e] = unpack(x);
    pack([a + 2 * d, b + a, c + b, d, e + c])
}
pub fn dual(x: u8) -> u8 {
    let [p, q, r, s, t] = unpack(x);
    let z = (8 - r - 2 * t) % 4;
    let y = (8 - q - z) % 4;
    let x = (8 - p - y) % 4;
    pack([x, y, z, s + x, t])
}
pub fn phi(x: u8) -> u8 {
    let [a, b, c, d, e] = unpack(x);
    pack([4 + c + 2 * e - b, b, a + 2 * b + 2 * d, b + e, d])
}
pub fn identify(x: u8) -> u8 {
    let [a, b, c, d, e] = unpack(x);
    pack([c, b, a, d, e])
}
pub fn power(mut x: u8, f: fn(u8) -> u8, d: usize) -> u8 {
    for _ in 0..d {
        x = f(x);
    }
    x
}
pub fn twist(d: usize) -> u8 {
    if d % 2 == 1 {
        3
    } else {
        1
    }
}

pub fn dot(x: Vector, y: Vector) -> u8 {
    // All entries are at most 3. No intermediate sum exceeds 45.
    x.into_iter().zip(y).map(|(a, b)| a * b).sum::<u8>() % 4
}
pub fn value(m: &Matrix, x: u8, y: u8) -> u8 {
    dot(unpack(x), m.map(|r| dot(r, unpack(y))))
}
pub fn fixed(m: &Matrix, columns: &Matrix, sign: u8) -> bool {
    for (j, &v) in columns.iter().enumerate() {
        let mv = m.map(|r| dot(r, v));
        for (i, &u) in columns.iter().enumerate() {
            if dot(u, mv) != sign * m[i][j] % 4 {
                return false;
            }
        }
    }
    true
}

// Read the upper triangle in row order. Every entry has one or two
// independent bits. This visits each matrix once for the selected sign.
pub fn decode(mut word: u32, skew: bool) -> Matrix {
    let mut m = [[0; 5]; 5];
    for i in 0..5 {
        for j in i..5 {
            let width = if j >= 3 || (i == j && skew) { 1 } else { 2 };
            let entry = ((word & ((1 << width) - 1)) << (2 - width)) as u8;
            word >>= width;
            m[i][j] = entry;
            m[j][i] = if skew { (4 - entry) % 4 } else { entry };
        }
    }
    assert_eq!(word, 0);
    m
}
pub fn zero_diagonal(m: &Matrix) -> bool {
    (0..5).all(|i| m[i][i] == 0)
}

// Entry equations in the report, independent of matrix multiplication.
pub fn rational(m: &Matrix, skew: bool) -> bool {
    let [[a, b, c, _, h], [_, d, e, i, j], [_, _, f, k, l], [_, _, _, _, n], [_, _, _, _, o]] = *m;
    let twice = 2 * ((a + b) % 2);
    d == if skew { 0 } else { twice }
        && c == (2 * b + d + h) % 4
        && e == h
        && i == twice
        && k == 2 * (b % 2)
        && [f, j, l, n, o] == [0; 5]
}
pub fn quadratic(m: &Matrix, skew: bool) -> bool {
    let [[_, b, c, _, h], [_, d, e, _, _], [_, _, f, k, l], [_, _, _, _, n], [_, _, _, _, o]] = *m;
    f == 0
        && l == 0
        && o == 0
        && k == 2 * (b % 2)
        && n == 2 * (d % 2)
        && e == (2 * d + 2 * c + h) % 4
        && (skew || c % 2 == 0)
}
pub fn quartic(m: &Matrix) -> bool {
    m[1][2].is_multiple_of(2) && m[2][2].is_multiple_of(2)
}

pub fn perfect(m: &Matrix) -> bool {
    let [[a, b, c, _, _], [_, d, e, _, _], [_, _, f, _, _], [_, _, _, r, s], [_, _, _, _, t]] = *m;
    let det_a = (a * d * f + a * e + d * c + f * b) % 2;
    let det_v = (r / 2 * (t / 2) + s / 2) % 2;
    det_a * det_v == 1
}
pub fn radical_point(m: &Matrix) -> Option<u8> {
    // Look directly for a nonzero right radical element of order two.
    for w in 1..32 {
        let v = [2 * (w & 1), w & 2, (w >> 1) & 2, (w >> 3) & 1, (w >> 4) & 1];
        if m.iter().all(|r| dot(*r, v) == 0) {
            return Some(pack(v));
        }
    }
    None
}

// Degree-one prediction from #7956. These are all equivariant maps,
// before filtering by their symmetry conditions.
pub fn previous(packed: u8, alpha: u8, beta: u8) -> Matrix {
    let [p, q, r, s, t] = unpack(packed);
    [
        [
            p,
            (16 + q - r - 2 * p - 2 * t) % 4,
            r,
            2 * alpha,
            (2 * r + 2 * t) % 4,
        ],
        [
            q,
            (8 + r + 2 * t - 2 * q) % 4,
            2 * t,
            (2 * p + 2 * q) % 4,
            0,
        ],
        [r, (12 - 2 * r - 2 * t) % 4, 0, (2 * q + 2 * r) % 4, 0],
        [
            2 * s,
            (2 * p + 2 * q + 2 * r) % 4,
            2 * q % 4,
            2 * beta,
            2 * r % 4,
        ],
        [2 * t, 0, 0, 2 * r % 4, 0],
    ]
}
