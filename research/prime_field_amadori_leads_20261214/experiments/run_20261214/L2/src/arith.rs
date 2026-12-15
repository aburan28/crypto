// Field, curve, scalar multiplication, SHA-256, SplitMix64 and stream derivation.
// Dependency-free. Operation counters are process-global atomics; the driver is
// single-threaded so counts are deterministic.

use std::sync::atomic::{AtomicU64, Ordering};

pub const C_FADD: usize = 0;
pub const C_FMUL: usize = 1;
pub const C_FINV: usize = 2;
pub const C_GADD: usize = 3;
pub const C_GDBL: usize = 4;
pub const C_HASH: usize = 5;
pub const C_DRAW: usize = 6;
pub const C_REJ: usize = 7;
pub const NCTR: usize = 8;
pub const CTR_NAMES: [&str; NCTR] = [
    "field_add", "field_mul_or_sq", "field_inv", "group_add", "group_double",
    "hash_probes_sha256", "prng_u64_draws", "prng_u64_rejected",
];

const Z: AtomicU64 = AtomicU64::new(0);
static CNT: [AtomicU64; NCTR] = [Z; NCTR];

pub fn bump(i: usize) {
    CNT[i].fetch_add(1, Ordering::Relaxed);
}

pub fn snapshot() -> [u64; NCTR] {
    let mut out = [0u64; NCTR];
    for i in 0..NCTR {
        out[i] = CNT[i].load(Ordering::Relaxed);
    }
    out
}

pub fn delta(before: &[u64; NCTR], after: &[u64; NCTR]) -> [u64; NCTR] {
    let mut out = [0u64; NCTR];
    for i in 0..NCTR {
        out[i] = after[i] - before[i];
    }
    out
}

// ---------- field F_p (p < 2^32) ----------

pub fn fadd(a: u64, b: u64, p: u64) -> u64 {
    bump(C_FADD);
    (a + b) % p
}

pub fn fsub(a: u64, b: u64, p: u64) -> u64 {
    bump(C_FADD);
    (a + p - b) % p
}

pub fn fmul(a: u64, b: u64, p: u64) -> u64 {
    bump(C_FMUL);
    (a * b) % p
}

fn pow_raw(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = r * a % p;
        }
        a = a * a % p;
        e >>= 1;
    }
    r
}

pub fn finv(a: u64, p: u64) -> u64 {
    bump(C_FINV);
    assert!(a % p != 0, "inverse of zero");
    pow_raw(a, p - 2, p)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

// Legendre symbol as {-1,0,1}, used only for fixture point counting.
pub fn legendre(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    if pow_raw(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

// ---------- curve y^2 = x^3 + a x + b over F_p ----------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt {
    O,
    A(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = fmul(x, x, p);
        let x3 = fmul(x2, x, p);
        let ax = fmul(self.a, x, p);
        fadd(fadd(x3, ax, p), self.b, p)
    }

    pub fn on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::O => true,
            Pt::A(x, y) => x < self.p && y < self.p && fmul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Pt) -> Pt {
        match pt {
            Pt::O => Pt::O,
            Pt::A(x, y) => Pt::A(x, (self.p - y) % self.p),
        }
    }

    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        bump(C_GADD);
        let p = self.p;
        match (p1, p2) {
            (Pt::O, q) => q,
            (q, Pt::O) => q,
            (Pt::A(x1, y1), Pt::A(x2, y2)) => {
                if x1 == x2 {
                    if (y1 + y2) % p == 0 {
                        return Pt::O;
                    }
                    return self.double(p1);
                }
                let lam = fmul(fsub(y2, y1, p), finv(fsub(x2, x1, p), p), p);
                let x3 = fsub(fsub(fmul(lam, lam, p), x1, p), x2, p);
                let y3 = fsub(fmul(lam, fsub(x1, x3, p), p), y1, p);
                Pt::A(x3, y3)
            }
        }
    }

    pub fn double(&self, pt: Pt) -> Pt {
        bump(C_GDBL);
        let p = self.p;
        match pt {
            Pt::O => Pt::O,
            Pt::A(x, y) => {
                if y == 0 {
                    return Pt::O;
                }
                let num = fadd(fmul(3, fmul(x, x, p), p), self.a, p);
                let lam = fmul(num, finv(fmul(2, y, p), p), p);
                let x3 = fsub(fmul(lam, lam, p), fmul(2, x, p), p);
                let y3 = fsub(fmul(lam, fsub(x, x3, p), p), y, p);
                Pt::A(x3, y3)
            }
        }
    }

    // Left-to-right double-and-add; k is reduced by the caller.
    pub fn mul(&self, k: u64, pt: Pt) -> Pt {
        let mut acc = Pt::O;
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            acc = self.double(acc);
            if (k >> i) & 1 == 1 {
                acc = self.add(acc, pt);
            }
        }
        acc
    }

    pub fn order_by_count(&self) -> u64 {
        let mut n = 1u64; // point at infinity
        for x in 0..self.p {
            let l = legendre(self.rhs_raw(x), self.p);
            n = (n as i64 + 1 + l) as u64;
        }
        n
    }

    // Uncounted cubic evaluation for fixture-only counting.
    fn rhs_raw(&self, x: u64) -> u64 {
        let p = self.p as u128;
        let x = x as u128;
        let v = (x * x % p * x % p + (self.a as u128) * x % p + self.b as u128) % p;
        v as u64
    }
}

// Enumerate all affine points of the curve (fixture/control search only).
pub fn all_points(c: &Curve) -> Vec<Pt> {
    let mut out = vec![];
    for x in 0..c.p {
        for y in 0..c.p {
            if (y * y) % c.p == c.rhs_raw(x) {
                out.push(Pt::A(x, y));
            }
        }
    }
    out
}

// ---------- SHA-256 (FIPS 180-4) ----------

const K256: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

pub fn sha256(data: &[u8]) -> [u8; 32] {
    bump(C_HASH);
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
    ];
    let mut msg = data.to_vec();
    let bitlen = (data.len() as u64).wrapping_mul(8);
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bitlen.to_be_bytes());
    for chunk in msg.chunks(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([chunk[4 * i], chunk[4 * i + 1], chunk[4 * i + 2], chunk[4 * i + 3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch = (v[4] & v[5]) ^ (!v[4] & v[6]);
            let t1 = v[7].wrapping_add(s1).wrapping_add(ch).wrapping_add(K256[i]).wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(maj);
            v[7] = v[6];
            v[6] = v[5];
            v[5] = v[4];
            v[4] = v[3].wrapping_add(t1);
            v[3] = v[2];
            v[2] = v[1];
            v[1] = v[0];
            v[0] = t1.wrapping_add(t2);
        }
        for i in 0..8 {
            h[i] = h[i].wrapping_add(v[i]);
        }
    }
    let mut out = [0u8; 32];
    for i in 0..8 {
        out[4 * i..4 * i + 4].copy_from_slice(&h[i].to_be_bytes());
    }
    out
}

pub fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{:02x}", b)).collect()
}

// ---------- SplitMix64 exactly as SEED_MANIFEST.json prng section ----------

pub struct SplitMix64 {
    state: u64,
    pub rejected: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        SplitMix64 { state: seed, rejected: 0 }
    }

    pub fn next_u64(&mut self) -> u64 {
        bump(C_DRAW);
        let mut z = self.state;
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    // Explicit rejection sampling per manifest: reject x >= 2^64 - (2^64 mod n).
    pub fn uniform_below(&mut self, n: u64) -> u64 {
        if n == 1 {
            return 0;
        }
        let rem = ((1u128 << 64) % (n as u128)) as u128;
        let threshold = (1u128 << 64) - rem;
        loop {
            let x = self.next_u64();
            if (x as u128) >= threshold {
                bump(C_REJ);
                self.rejected += 1;
                continue;
            }
            return ((x as u128) % (n as u128)) as u64;
        }
    }
}

// Child stream per SEED_MANIFEST child_stream_derivation.
pub fn child_seed(domain: &str, master: &[u8; 32], fixture: &str, replicate: u8, phase: &str, index: u32) -> (u64, String) {
    let mut input: Vec<u8> = Vec::new();
    input.extend_from_slice(domain.as_bytes());
    input.push(0);
    input.extend_from_slice(master);
    input.push(0);
    input.extend_from_slice(fixture.as_bytes());
    input.push(0);
    input.push(replicate);
    input.push(0);
    input.extend_from_slice(phase.as_bytes());
    input.push(0);
    input.extend_from_slice(&index.to_be_bytes());
    let digest = sha256(&input);
    let mut first8 = [0u8; 8];
    first8.copy_from_slice(&digest[0..8]);
    (u64::from_be_bytes(first8), hex(&digest))
}

pub fn parse_hex32(s: &str) -> [u8; 32] {
    let mut out = [0u8; 32];
    for i in 0..32 {
        out[i] = u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap();
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sha256_vectors() {
        assert_eq!(hex(&sha256(b"abc")), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
        assert_eq!(hex(&sha256(b"")), "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
        let long = vec![b'a'; 1000];
        assert_eq!(hex(&sha256(&long)).len(), 64);
    }

    #[test]
    fn splitmix_manifest_order() {
        // Manifest mixes the pre-increment state: first output is mix(0) = 0,
        // second output is mix(golden), which equals the reference first output.
        let mut r = SplitMix64::new(0);
        assert_eq!(r.next_u64(), 0);
        assert_eq!(r.next_u64(), 0xE220_A839_7B1D_CDAF);
    }

    #[test]
    fn group_law_small() {
        let c = Curve { p: 101, a: 59, b: 6 };
        let g = Pt::A(78, 4);
        assert!(c.on_curve(g));
        assert_eq!(c.mul(107, g), Pt::O);
        assert_eq!(c.mul(37, g), Pt::A(28, 28));
        assert_eq!(c.add(g, c.neg(g)), Pt::O);
        assert_eq!(c.order_by_count(), 107);
    }
}
