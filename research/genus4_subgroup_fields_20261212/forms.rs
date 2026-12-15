//! Exhaustive restriction test, independent of the classification by flags.
use crate::groups::*;
pub type Mat = [[u8; 5]; 5];

pub fn decode(mut code: u32) -> Mat {
    let mut m = [[0u8; 5]; 5];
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
pub fn value(m: &Mat, x: u8, y: u8) -> u8 {
    let v = unpack(y);
    let mut total = 0u16;
    for (a, row) in unpack(x).into_iter().zip(m) {
        for (&b, c) in row.iter().zip(v) {
            total += u16::from(a * b * c);
        }
    }
    (total % 4) as u8
}
pub fn perfect(m: &Mat) -> bool {
    let [[a, b, c, _, _], [_, d, e, _, _], [_, _, f, _, _], [_, _, _, r, s], [_, _, _, _, t]] = *m;
    (a * d * f + a * e + d * c + f * b) % 2 == 1 && (r / 2 * (t / 2) + s / 2) % 2 == 1
}
pub fn quartic(m: &Mat) -> bool {
    m[1][2].is_multiple_of(2) && m[2][2].is_multiple_of(2)
}
pub struct List {
    codes: Vec<u32>,
    over_four: Vec<bool>,
}
pub fn valid() -> List {
    let mut codes = Vec::new();
    let mut over_four = Vec::new();
    for i in 0..1 << 21 {
        let m = decode(i);
        if perfect(&m) {
            codes.push(i);
            over_four.push(quartic(&m));
        }
    }
    let n = over_four.iter().filter(|&&a| a).count();
    assert_eq!((n, codes.len()), (65536, 458752));
    let fixture = include_str!("fixtures/forms.txt");
    for (degree, all, good) in [(4, 524288, n), (8, 2097152, codes.len())] {
        assert!(fixture
            .lines()
            .any(|s| s.starts_with(&format!("symmetric {degree} {all} {good} "))));
    }
    println!("forms: {n} quartic, {} over degree eight", codes.len());
    List { codes, over_four }
}

// Pack the upper triangle of the restriction into two bits per entry.
// Equality of these words tests every generator pair without a hash.
pub fn restriction(m: &Mat, gens: &[u8], negative: bool) -> u32 {
    let mut mask = 0;
    for (i, &x) in gens.iter().enumerate() {
        for &y in &gens[i..] {
            let a = value(m, x, y);
            mask = (mask << 2) | u32::from(if negative { (4 - a) % 4 } else { a });
        }
    }
    mask
}
#[derive(Default, Debug)]
pub struct Counts {
    pub n4: u32,
    pub n8: u32,
    pub first4: Option<u32>,
    pub first8: Option<u32>,
}
impl Counts {
    pub fn simultaneous(&self, setwise: usize) -> [u32; 2] {
        let both = if setwise <= 4 { self.n4 } else { 0 };
        [both, self.n8 - both]
    }
}
pub fn count(forms: &List, gens: &[u8]) -> Counts {
    assert!(gens.len() <= 4);
    // decode is additive across disjoint bit positions, even when a
    // two-bit entry straddles the split. Negate each residue separately.
    let lo: [u32; 1024] = std::array::from_fn(|a| restriction(&decode(a as u32), gens, false));
    let hi: [u32; 2048] =
        std::array::from_fn(|b| restriction(&decode((b as u32) << 10), gens, true));
    let mut out = Counts::default();
    for (i, &code) in forms.codes.iter().enumerate() {
        let x = code as usize;
        if lo[x & 1023] != hi[x >> 10] {
            continue;
        }
        out.n8 += 1;
        if forms.over_four[i] {
            out.n4 += 1;
            out.first4.get_or_insert(code);
        } else {
            out.first8.get_or_insert(code);
        }
    }
    out
}
// Recompute the full perpendicular for each displayed witness.
pub fn check_witness(l: &Sub, code: u32, over_four: bool) {
    let m = decode(code);
    assert!(perfect(&m));
    assert_eq!(quartic(&m), over_four);
    let perp = (0..=255u8).filter(|&x| l.iter().all(|&y| value(&m, x, y) == 0));
    assert!(perp.eq(l.iter().copied()));
}
pub fn code_string(c: Option<u32>) -> String {
    c.map_or_else(|| "-".to_string(), |m| format!("{m:06x}"))
}
