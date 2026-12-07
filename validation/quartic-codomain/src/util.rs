//! Dependency-free utilities: SHA-256, SplitMix64, a small JSON reader.

// ---------------------------------------------------------------- SHA-256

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
        let mut a = h;
        for i in 0..64 {
            let s1 = a[4].rotate_right(6) ^ a[4].rotate_right(11) ^ a[4].rotate_right(25);
            let ch = (a[4] & a[5]) ^ (!a[4] & a[6]);
            let t1 = a[7].wrapping_add(s1).wrapping_add(ch).wrapping_add(K256[i]).wrapping_add(w[i]);
            let s0 = a[0].rotate_right(2) ^ a[0].rotate_right(13) ^ a[0].rotate_right(22);
            let maj = (a[0] & a[1]) ^ (a[0] & a[2]) ^ (a[1] & a[2]);
            let t2 = s0.wrapping_add(maj);
            a[7] = a[6];
            a[6] = a[5];
            a[5] = a[4];
            a[4] = a[3].wrapping_add(t1);
            a[3] = a[2];
            a[2] = a[1];
            a[1] = a[0];
            a[0] = t1.wrapping_add(t2);
        }
        for i in 0..8 {
            h[i] = h[i].wrapping_add(a[i]);
        }
    }
    let mut out = [0u8; 32];
    for i in 0..8 {
        out[4 * i..4 * i + 4].copy_from_slice(&h[i].to_be_bytes());
    }
    out
}

pub fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

pub fn sha256_hex(data: &[u8]) -> String {
    hex(&sha256(data))
}

pub fn file_sha256(path: &str) -> String {
    let d = std::fs::read(path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"));
    sha256_hex(&d)
}

// ---------------------------------------------------------------- SplitMix64

#[derive(Clone)]
pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    /// Uniform in 0..n by rejection (no modulo bias).
    pub fn below(&mut self, n: u64) -> u64 {
        assert!(n > 0);
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let x = self.next();
            if x < zone {
                return x % n;
            }
        }
    }
}

/// Derive an independent logical stream from a base seed and labelled integers.
pub fn stream(seed: u64, parts: &[u64]) -> Rng {
    let mut s = seed;
    for &x in parts {
        s = Rng(s.wrapping_add(x.wrapping_mul(0xD6E8FEB86659FD93))).next();
    }
    Rng(s)
}

// ---------------------------------------------------------------- JSON

#[derive(Debug, Clone)]
pub enum J {
    Null,
    Bool(bool),
    Num(String),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn arr(&self) -> &Vec<J> {
        match self {
            J::Arr(a) => a,
            _ => panic!("json: expected array, got {:?}", self.kind()),
        }
    }
    pub fn i64(&self) -> i64 {
        match self {
            J::Num(s) => s.parse().unwrap_or_else(|_| panic!("json: not an integer: {s}")),
            _ => panic!("json: expected number, got {:?}", self.kind()),
        }
    }
    pub fn u64(&self) -> u64 {
        self.i64() as u64
    }
    pub fn str(&self) -> &str {
        match self {
            J::Str(s) => s,
            _ => panic!("json: expected string, got {:?}", self.kind()),
        }
    }
    pub fn is_null(&self) -> bool {
        matches!(self, J::Null)
    }
    /// Strict key access: panics when the key is absent (lesson L-99ee952350b2).
    pub fn at(&self, key: &str) -> &J {
        match self {
            J::Obj(v) => v
                .iter()
                .find(|(k, _)| k == key)
                .map(|(_, v)| v)
                .unwrap_or_else(|| panic!("json: missing key {key:?}")),
            _ => panic!("json: expected object for key {key:?}"),
        }
    }
    pub fn has(&self, key: &str) -> bool {
        match self {
            J::Obj(v) => v.iter().any(|(k, _)| k == key),
            _ => false,
        }
    }
    fn kind(&self) -> &'static str {
        match self {
            J::Null => "null",
            J::Bool(_) => "bool",
            J::Num(_) => "number",
            J::Str(_) => "string",
            J::Arr(_) => "array",
            J::Obj(_) => "object",
        }
    }
}

pub fn parse_json(s: &str) -> J {
    let b = s.as_bytes();
    let mut i = 0usize;
    let v = pv(b, &mut i);
    skip(b, &mut i);
    assert!(i == b.len(), "json: trailing data at byte {i}");
    v
}

fn skip(b: &[u8], i: &mut usize) {
    while *i < b.len() && (b[*i] as char).is_ascii_whitespace() {
        *i += 1;
    }
}

fn pv(b: &[u8], i: &mut usize) -> J {
    skip(b, i);
    assert!(*i < b.len(), "json: unexpected end");
    match b[*i] {
        b'{' => {
            *i += 1;
            let mut v = Vec::new();
            skip(b, i);
            if b[*i] == b'}' {
                *i += 1;
                return J::Obj(v);
            }
            loop {
                skip(b, i);
                let k = match pv(b, i) {
                    J::Str(s) => s,
                    _ => panic!("json: object key must be a string"),
                };
                skip(b, i);
                assert!(b[*i] == b':', "json: expected ':' at byte {}", *i);
                *i += 1;
                let val = pv(b, i);
                v.push((k, val));
                skip(b, i);
                match b[*i] {
                    b',' => *i += 1,
                    b'}' => {
                        *i += 1;
                        return J::Obj(v);
                    }
                    c => panic!("json: unexpected {:?} at byte {}", c as char, *i),
                }
            }
        }
        b'[' => {
            *i += 1;
            let mut v = Vec::new();
            skip(b, i);
            if b[*i] == b']' {
                *i += 1;
                return J::Arr(v);
            }
            loop {
                v.push(pv(b, i));
                skip(b, i);
                match b[*i] {
                    b',' => *i += 1,
                    b']' => {
                        *i += 1;
                        return J::Arr(v);
                    }
                    c => panic!("json: unexpected {:?} at byte {}", c as char, *i),
                }
            }
        }
        b'"' => {
            *i += 1;
            let mut s = String::new();
            while b[*i] != b'"' {
                if b[*i] == b'\\' {
                    *i += 1;
                    match b[*i] {
                        b'n' => s.push('\n'),
                        b't' => s.push('\t'),
                        b'"' => s.push('"'),
                        b'\\' => s.push('\\'),
                        b'/' => s.push('/'),
                        c => panic!("json: unsupported escape \\{}", c as char),
                    }
                } else {
                    s.push(b[*i] as char);
                }
                *i += 1;
            }
            *i += 1;
            J::Str(s)
        }
        b't' => {
            assert!(&b[*i..*i + 4] == b"true");
            *i += 4;
            J::Bool(true)
        }
        b'f' => {
            assert!(&b[*i..*i + 5] == b"false");
            *i += 5;
            J::Bool(false)
        }
        b'n' => {
            assert!(&b[*i..*i + 4] == b"null");
            *i += 4;
            J::Null
        }
        _ => {
            let st = *i;
            while *i < b.len() && matches!(b[*i], b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9') {
                *i += 1;
            }
            assert!(*i > st, "json: unexpected byte {:?} at {}", b[st] as char, st);
            J::Num(String::from_utf8(b[st..*i].to_vec()).unwrap())
        }
    }
}

pub fn read_lines_json(path: &str) -> Vec<J> {
    let s = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"));
    s.lines().filter(|l| !l.trim().is_empty()).map(parse_json).collect()
}

pub fn legendre(a: i64, p: u64) -> i32 {
    let a = a.rem_euclid(p as i64) as u64;
    if a == 0 {
        return 0;
    }
    let mut r = 1u64;
    let mut b = a % p;
    let mut e = (p - 1) / 2;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % p;
        }
        b = b * b % p;
        e >>= 1;
    }
    if r == 1 {
        1
    } else {
        assert!(r == p - 1, "legendre: p={p} not prime?");
        -1
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}
