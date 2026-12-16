//! M = C4^3 x C2^2. Words have the packing of #7952, low bits first.
pub const BASIS: [u8; 5] = [1, 4, 16, 64, 128];
pub fn digits(x: u8) -> [u8; 5] {
    [x & 3, x >> 2 & 3, x >> 4 & 3, x >> 6 & 1, x >> 7]
}
pub fn pack([a, b, c, d, e]: [u8; 5]) -> u8 {
    (a % 4) + 4 * (b % 4) + 16 * (c % 4) + 64 * (d % 2) + 128 * (e % 2)
}
pub fn add(x: u8, y: u8) -> u8 {
    // One carry per order-four coordinate. No carries between digits.
    x ^ y ^ ((x & y & 0x15) << 1)
}
pub fn neg(x: u8) -> u8 {
    add(x, add(x, x))
}
pub fn order(x: u8) -> u8 {
    if x == 0 {
        1
    } else if add(x, x) == 0 {
        2
    } else {
        4
    }
}

pub fn source(x: u8) -> u8 {
    let [a, b, c, d, e] = digits(x);
    pack([a + 2 * d, a + b, b + c, d, e + c])
}
pub fn target(x: u8) -> u8 {
    let [p, q, r, s, t] = digits(x);
    let z = (8 - r - 2 * t) % 4;
    let y = (8 - q - z) % 4;
    let x = (8 - p - y) % 4;
    pack([x, y, z, s + x, t])
}
pub fn delta(v: u8) -> u8 {
    add(target(v), neg(v))
}
pub fn pairing(x: u8, y: u8) -> u8 {
    let [a, b, c, d, e] = digits(x);
    let [p, q, r, s, t] = digits(y);
    (a * p + b * q + c * r + 2 * (d * s + e * t)) % 4
}

// Explicit identification and its inverse. All components reduce on packing.
pub fn phi(x: u8) -> u8 {
    let [a, b, c, d, e] = digits(x);
    pack([4 + c + 2 * e - b, b, a + 2 * b + 2 * d, b + e, d])
}
pub fn inverse(y: u8) -> u8 {
    let [p, q, r, s, t] = digits(y);
    let e = (s + q) % 2;
    pack([r + 2 * q + 2 * t, q, p + q + 2 * e, t, e])
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Map(pub [u8; 5]);
impl Map {
    // The source relations force columns 1,2,4 from column 0.
    pub fn candidate(v: u8, w: u8) -> Self {
        let y = delta(v);
        let z = delta(y);
        Self([v, y, z, w, delta(z)])
    }
    pub fn apply(self, x: u8) -> u8 {
        let mut result = 0;
        for (a, y) in digits(x).into_iter().zip(self.0) {
            for _ in 0..a {
                result = add(result, y)
            }
        }
        result
    }
    pub fn valid(self) -> bool {
        order(self.0[3]) <= 2
            && order(self.0[4]) <= 2
            && BASIS
                .into_iter()
                .all(|x| self.apply(source(x)) == target(self.apply(x)))
    }
    pub fn matrix(self) -> [[u8; 5]; 5] {
        BASIS.map(|x| self.0.map(|v| pairing(x, v)))
    }
}
// A separate parameterization that does not test commutation to choose w.
pub fn parameter(v: u8, alpha: u8, beta: u8) -> Map {
    let [p, q, r, _, _] = digits(v);
    let w = pack([2 * alpha, 2 * (p + q), 2 * (q + r), beta, r]);
    Map::candidate(v, w)
}
