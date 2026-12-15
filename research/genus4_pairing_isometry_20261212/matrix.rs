//! Exponents and coordinate maps on M = C4^3 + C2^2. Maps act on columns.
pub type Mat = [[u8; 5]; 5];
pub const ID: Mat = [
    [1, 0, 0, 0, 0],
    [0, 1, 0, 0, 0],
    [0, 0, 1, 0, 0],
    [0, 0, 0, 1, 0],
    [0, 0, 0, 0, 1],
];
pub const DIAG: Mat = [
    [1, 0, 0, 0, 0],
    [0, 1, 0, 0, 0],
    [0, 0, 1, 0, 0],
    [0, 0, 0, 2, 0],
    [0, 0, 0, 0, 2],
];
pub const SWAP: Mat = [
    [0, 0, 1, 0, 0],
    [0, 1, 0, 0, 0],
    [1, 0, 0, 0, 0],
    [0, 0, 0, 2, 0],
    [0, 0, 0, 0, 2],
];
pub const F4: Mat = [
    [1, 0, 0, 0, 0],
    [0, 1, 0, 0, 0],
    [2, 0, 1, 0, 0],
    [0, 0, 0, 1, 0],
    [0, 0, 0, 0, 1],
];
pub const SPACE: usize = 1 << 21;

fn tabulate(f: impl Fn(usize, usize) -> u8) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| f(i, j)))
}
fn mul(a: &Mat, b: &Mat) -> Mat {
    tabulate(|i, j| (0..5).map(|k| a[i][k] * b[k][j]).sum::<u8>() % 4)
}
pub fn compose(a: &Mat, b: &Mat) -> Mat {
    let mut c = mul(a, b);
    for row in &mut c[3..] {
        for x in row {
            *x %= 2;
        }
    }
    c
}
pub fn pull(p: &Mat, t: &Mat) -> Mat {
    let tr = tabulate(|i, j| t[j][i]);
    mul(&tr, &mul(p, t))
}
pub fn commutes(t: &Mat) -> bool {
    compose(t, &F4) == compose(&F4, t)
}

// The original #7960 packing, upper triangle in row order, low bits first.
pub fn decode(mut code: usize) -> Mat {
    let mut m = [[0; 5]; 5];
    for i in 0..5 {
        for j in i..5 {
            let width = if j < 3 { 2 } else { 1 };
            let v = ((code & ((1 << width) - 1)) << (2 - width)) as u8;
            m[i][j] = v;
            m[j][i] = v;
            code >>= width;
        }
    }
    assert_eq!(code, 0);
    m
}
pub fn encode(m: &Mat) -> usize {
    let mut code = 0;
    for (i, row) in m.iter().enumerate().rev() {
        for (j, &v) in row.iter().enumerate().skip(i).rev() {
            let width = if j < 3 { 2 } else { 1 };
            code = (code << width) | usize::from(v >> (2 - width));
        }
    }
    code
}
pub fn symmetric(m: &Mat) -> bool {
    (0..5).all(|i| {
        (i..5).all(|j| m[i][j] == m[j][i] && m[i][j] < 4 && (j < 3 || m[i][j].is_multiple_of(2)))
    })
}
fn det3(m: &Mat) -> u8 {
    let [[a, b, c, _, _], [d, e, f, _, _], [g, h, i, _, _], ..] = *m;
    (a * e * i + b * f * g + c * d * h + c * e * g + b * d * i + a * f * h) % 2
}
fn det2(m: &Mat, scale: u8) -> u8 {
    let [a, b, c, d] = [m[3][3], m[3][4], m[4][3], m[4][4]].map(|n| n / scale);
    (a * d + b * c) % 2
}
pub fn perfect(p: &Mat) -> bool {
    det3(p) == 1 && det2(p, 2) == 1
}
pub fn automorphism(t: &Mat) -> bool {
    t.iter().enumerate().all(|(i, row)| {
        row.iter().enumerate().all(|(j, &a)| {
            if i < 3 {
                a < 4 && (j < 3 || a.is_multiple_of(2))
            } else {
                a < 2
            }
        })
    }) && det3(t) == 1
        && det2(t, 1) == 1
}
pub fn format_matrix(m: &Mat) -> String {
    m.iter()
        .map(|row| row.iter().map(|x| char::from(b'0' + x)).collect::<String>())
        .collect::<Vec<_>>()
        .join("/")
}

// Invert a published witness by trying all 256 possible images of each
// generator. This uses only the mixed coordinate product, no field inverse.
pub fn inverse(t: &Mat) -> Mat {
    assert!(automorphism(t));
    let mut out = [[0; 5]; 5];
    for n in 0..256 {
        let v = [n % 4, n / 4 % 4, n / 16 % 4, n / 64 % 2, n / 128].map(|x| x as u8);
        let col = tabulate(|i, j| if j == 0 { v[i] } else { 0 });
        let image = compose(t, &col).map(|r| r[0]);
        if let Some(j) = ID.iter().position(|&e| e == image) {
            for i in 0..5 {
                out[i][j] = v[i];
            }
        }
    }
    assert_eq!(compose(t, &out), ID);
    assert_eq!(compose(&out, t), ID);
    out
}
