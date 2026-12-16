//! Pairings C on L x Q and their extension criteria. All values are
//! exponents modulo four. A matrix word holds two bits per entry.
use crate::points::*;
pub fn width(n: usize) -> u32 {
    if n == 4 {
        16
    } else {
        10
    }
}
pub fn decode(n: usize, mut code: u32) -> u32 {
    let mut m = 0;
    for i in 0..n * n {
        let wide = n == 3 && i == 0;
        let a = if wide { code & 3 } else { (code & 1) * 2 };
        code >>= if wide { 2 } else { 1 };
        m |= a << (2 * i);
    }
    assert_eq!(code, 0);
    m
}
pub fn entry(m: u32, n: usize, i: usize, j: usize) -> u8 {
    ((m >> (2 * (n * i + j))) & 3) as u8
}
pub fn value(m: u32, n: usize, x: u8, y: u8) -> u8 {
    let mut t = 0u16;
    for i in 0..n {
        for j in 0..n {
            t += u16::from(coeff(x, n, i) * entry(m, n, i, j) * coeff(y, n, j));
        }
    }
    (t % 4) as u8
}
pub fn perfect(m: u32, n: usize) -> bool {
    (1..16u8).all(|x| axes(n).iter().any(|&y| value(m, n, x, y) != 0))
}
pub fn equivariant(m: u32, n: usize, f: &Action) -> bool {
    axes(n).iter().enumerate().all(|(i, &x)| {
        axes(n).iter().enumerate().all(|(j, &y)| {
            value(m, n, f.l[x as usize], f.q[y as usize]) == entry(m, n, i, j) * f.twist % 4
        })
    })
}
// The first failing ordered pair of classes in Q[2]. The doubled
// representatives belong to L and only their classes modulo 2L matter.
pub fn obstruction(m: u32, c: &Chart) -> Option<(u8, u8)> {
    let n = c.l.len();
    let delta = c.reps.map(|p| c.li[twice(p) as usize]);
    for x in 1..16u8 {
        let u = delta[x as usize];
        if u == 255 {
            continue;
        }
        for y in x + 1..16u8 {
            let v = delta[y as usize];
            if v == 255 {
                continue;
            }
            if value(m, n, u, y) != value(m, n, v, x) {
                return Some((x, y));
            }
        }
    }
    None
}
// F^4 acts by x -> x + 2aZ. On a stable L an equivariant
// perfect cross pairing must have 2Z in L and a even on L.
// Test the full row B(2Z,-) = 2a on the five ambient generators.
pub fn quartic(m: u32, c: &Chart) -> bool {
    let u = c.li[twice(16) as usize];
    u != 255
        && BASIS
            .iter()
            .all(|&x| value(m, c.l.len(), u, c.qi[x as usize]) == 2 * (x & 1))
}
pub fn candidates(n: usize) -> Vec<(u32, u32)> {
    let v: Vec<_> = (0..1 << width(n))
        .filter_map(|code| {
            let m = decode(n, code);
            perfect(m, n).then_some((code, m))
        })
        .collect();
    assert_eq!(v.len(), if n == 3 { 192 } else { 20160 });
    v
}
pub fn matrix(m: u32, n: usize) -> String {
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| char::from(b'0' + entry(m, n, i, j)))
                .collect::<String>()
        })
        .collect::<Vec<_>>()
        .join("/")
}
