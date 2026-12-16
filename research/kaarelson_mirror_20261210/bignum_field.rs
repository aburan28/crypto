// Iteration 38: bignum field arithmetic mod 2^M + 1 — the foundation for the
// mirror-size gate-level Sim port (T3 obligation 1, H1 gap at mirror sizes).
//
// The mirror sizes (choose_par at L = 64..16384) need the DFT field
// F_mod, mod = 2^M + 1, with M in {72, 80, 96, 288, 1056} (up to 17 u64
// limbs) — the small-size port (iteration 36) used u64 (mod = 4097). This
// module implements the field layer natively:
//
//   - little-endian u64 limb arrays, N = ceil(M/64) limbs per element;
//   - add: limb-wise carry sum, one conditional subtraction of mod;
//   - mul: schoolbook 2N-limb product, then the Fermat-style fold
//     2^M == -1 (mod 2^M+1): P = lo + hi*2^M  =>  P == hi - lo (mod mod);
//     hi - lo in (-2^M, 2^M), so result = hi-lo (if hi>=lo) else
//     (2^M+1) - (lo-hi), both < mod;
//   - neg/sub via mod - x; pow via square-and-multiply;
//   - digit decomposition digits(v, d, n) for the witness/constant values
//     (up to 2^{d*n}, ~514 limbs at L=16384), from hex input;
//   - the om table om[e] = 2^{wexp*e} mod M (e in 0..T) and dft_const.
//
// The fold is valid for any M (2^M == -1 mod 2^M+1 needs no primality); the
// reference's mod is composite at the mirror sizes (e.g. 2^72+1) and the
// arithmetic is identical.
//
// Cross-check: crosscheck_bignum.py generates test vectors at the mirror-size
// parameters (random field elements for add/mul/sub/neg/pow, the actual
// gadget constants for dft_const, the om table) and compares the native
// results.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 bignum_field.rs -o bignum_field && ./bignum_field

/// Compare two little-endian limb arrays (a vs b); ordering by length then limbs.
fn cmp_limbs(a: &[u64], b: &[u64]) -> std::cmp::Ordering {
    let na = a.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
    let nb = b.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
    for i in (0..na.max(nb)).rev() {
        let x = if i < na { a[i] } else { 0 };
        let y = if i < nb { b[i] } else { 0 };
        match x.cmp(&y) { std::cmp::Ordering::Equal => continue, o => return o }
    }
    std::cmp::Ordering::Equal
}

/// b - a (assumes b >= a); returns the difference, little-endian, trimmed.
fn sub_limbs(b: &[u64], a: &[u64]) -> Vec<u64> {
    let mut out = vec![0u64; b.len()];
    let mut borrow = 0u64;
    for i in 0..b.len() {
        let x = b[i] as i128;
        let y = if i < a.len() { a[i] as i128 } else { 0 };
        let mut d = x - y - borrow as i128;
        if d < 0 { d += 1i128 << 64; borrow = 1; } else { borrow = 0; }
        out[i] = d as u64;
    }
    // trim trailing zeros
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

/// a + b (little-endian, no length limit); returns the sum.
fn add_limbs(a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n + 1];
    let mut carry = 0u64;
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { 0 } as u128;
        let y = if i < b.len() { b[i] } else { 0 } as u128;
        let s = x + y + carry as u128;
        out[i] = s as u64;
        carry = (s >> 64) as u64;
    }
    out[n] = carry;
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

/// Schoolbook product (little-endian), 2N limbs.
fn mul_limbs(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut carry = 0u128;
        for (j, &y) in b.iter().enumerate() {
            let cur = out[i + j] as u128 + (x as u128) * (y as u128) + carry;
            out[i + j] = cur as u64;
            carry = cur >> 64;
        }
        let mut k = i + b.len();
        while carry != 0 {
            let cur = out[k] as u128 + carry;
            out[k] = cur as u64;
            carry = cur >> 64;
            k += 1;
        }
    }
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

/// Shift right by k bits (k < 64 handled via limb + bit split by caller).
fn shr_limbs(a: &[u64], k: u64) -> Vec<u64> {
    let q = (k / 64) as usize;
    let r = (k % 64) as u32;
    let n = a.len();
    let mut out = vec![0u64; n.saturating_sub(q)];
    if r == 0 {
        for i in 0..out.len() { out[i] = a[i + q]; }
    } else {
        let inv = 64 - r;
        for i in 0..out.len() {
            let lo = a[i + q];
            let hi = if i + q + 1 < n { a[i + q + 1] } else { 0 };
            out[i] = (lo >> r) | (hi << inv);
        }
    }
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

/// a & (2^k - 1), k bits (little-endian).
fn mask_low(a: &[u64], k: u64) -> Vec<u64> {
    let q = (k / 64) as usize;
    let r = (k % 64) as u32;
    let mut out = a.iter().take(q).cloned().collect::<Vec<_>>();
    if r > 0 {
        let m = if r == 64 { u64::MAX } else { (1u64 << r) - 1 };
        if q < a.len() { out.push(a[q] & m); }
    }
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

/// The field mod 2^M + 1, M bits.
#[derive(Clone)]
pub struct Field {
    pub m_bits: u64,
    pub n_limbs: usize,
    pub mod_: Vec<u64>,   // 2^M + 1
    pub two_pow_m: Vec<u64>, // 2^M
}

impl Field {
    pub fn new(m_bits: u64) -> Field {
        let n = ((m_bits + 63) / 64) as usize;
        // 2^M
        let mut two_pow_m = vec![0u64; n + 1];
        let q = (m_bits / 64) as usize;
        let r = (m_bits % 64) as u32;
        if r == 0 { two_pow_m[q] = 1; } else { two_pow_m[q] = 1u64 << r; }
        while two_pow_m.len() > 1 && *two_pow_m.last().unwrap() == 0 { two_pow_m.pop(); }
        let mod_ = add_limbs(&two_pow_m, &[1]);
        Field { m_bits, n_limbs: n, mod_, two_pow_m }
    }

    /// Reduce a (>= 0 limbs) mod (2^M+1) by one conditional subtraction when
    /// the caller guarantees x < 2*mod.
    fn cond_sub_mod(&self, x: &[u64]) -> Vec<u64> {
        if cmp_limbs(x, &self.mod_) != std::cmp::Ordering::Less {
            sub_limbs(x, &self.mod_)
        } else {
            x.to_vec()
        }
    }

    pub fn add(&self, x: &[u64], y: &[u64]) -> Vec<u64> {
        let s = add_limbs(x, y);
        // s < 2*mod < 2^{M+1}+2; one conditional subtraction suffices, but s
        // can be up to 2*mod so loop at most twice (defensive).
        let mut r = s;
        for _ in 0..2 {
            if cmp_limbs(&r, &self.mod_) == std::cmp::Ordering::Less { break; }
            r = sub_limbs(&r, &self.mod_);
        }
        r
    }

    pub fn neg(&self, x: &[u64]) -> Vec<u64> {
        if x.iter().all(|&v| v == 0) { return vec![0]; }
        sub_limbs(&self.mod_, x)
    }

    pub fn sub(&self, x: &[u64], y: &[u64]) -> Vec<u64> {
        self.add(x, &self.neg(y))
    }

    pub fn mul(&self, x: &[u64], y: &[u64]) -> Vec<u64> {
        let p = mul_limbs(x, y); // < 2^{2M}
        let lo = mask_low(&p, self.m_bits);
        let hi = shr_limbs(&p, self.m_bits); // < 2^M
        // 2^M == -1 (mod 2^M+1), so P = lo + hi*2^M == lo - hi (mod mod);
        // lo, hi < 2^M, so lo - hi in (-2^M, 2^M).
        match cmp_limbs(&lo, &hi) {
            std::cmp::Ordering::Less => {
                // lo < hi: (2^M + 1) - (hi - lo)
                let d = sub_limbs(&hi, &lo); // hi - lo > 0, < 2^M
                sub_limbs(&self.mod_, &d)    // mod - d in (1, 2^M+1)
            }
            _ => {
                let d = sub_limbs(&lo, &hi); // lo - hi >= 0, < 2^M < mod
                d
            }
        }
    }

    pub fn pow(&self, x: &[u64], e: u64) -> Vec<u64> {
        let mut r = vec![1];
        let mut b = x.to_vec();
        let mut ee = e;
        while ee > 0 {
            if ee & 1 == 1 { r = self.mul(&r, &b); }
            b = self.mul(&b, &b);
            ee >>= 1;
        }
        r
    }

    /// Is x in [0, mod)?
    pub fn in_range(&self, x: &[u64]) -> bool {
        cmp_limbs(x, &self.mod_) == std::cmp::Ordering::Less
    }
}

/// Parse a little-endian limb array from a hex string (most significant first).
pub fn from_hex(hex: &str) -> Vec<u64> {
    let hex = hex.trim();
    if hex.is_empty() { return vec![0]; }
    // pad to multiple of 16
    let pad = (16 - hex.len() % 16) % 16;
    let padded = "0".repeat(pad) + hex;
    let bytes = padded.as_bytes();
    let mut limbs: Vec<u64> = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let mut v = 0u64;
        for j in 0..16 {
            let c = bytes[i + j];
            let d = if c.is_ascii_digit() { (c - b'0') as u64 }
                    else { (c.to_ascii_lowercase() as u64) - b'a' as u64 + 10 };
            v = (v << 4) | d;
        }
        limbs.push(v);
        i += 16;
    }
    // reverse to little-endian, trim
    limbs.reverse();
    while limbs.len() > 1 && *limbs.last().unwrap() == 0 { limbs.pop(); }
    limbs
}

/// Render a little-endian limb array as a hex string (most significant first,
/// no leading zeros).
pub fn to_hex(x: &[u64]) -> String {
    let mut s = String::new();
    for &l in x.iter().rev() {
        s.push_str(&format!("{:016x}", l));
    }
    // trim leading zeros
    let trimmed = s.trim_start_matches('0');
    if trimmed.is_empty() { "0".to_string() } else { trimmed.to_string() }
}

/// digits(v, d, n): the n low d-bit chunks of v (little-endian chunk order),
/// v given as little-endian limbs. d can exceed 64.
pub fn digits(v: &[u64], d: u64, n: u64) -> Vec<Vec<u64>> {
    let mut out = Vec::with_capacity(n as usize);
    let mut cur = v.to_vec();
    for _ in 0..n {
        out.push(mask_low(&cur, d));
        cur = shr_limbs(&cur, d);
    }
    out
}

fn main() {
    // Read test vectors from the file given in argv[1] (generated by
    // crosscheck_bignum.py). Each line is one test:
    //   ADD <M> <x_hex> <y_hex> <expected_hex>
    //   MUL <M> <x_hex> <y_hex> <expected_hex>
    //   SUB <M> <x_hex> <y_hex> <expected_hex>
    //   NEG <M> <x_hex> <expected_hex>
    //   POW <M> <x_hex> <e> <expected_hex>
    //   DIGITS <d> <n> <v_hex> <exp0_hex> <exp1_hex> ...
    //   OM  <M> <wexp> <T> <e> <expected_hex>
    //   DFT <M> <d> <T> <c_hex> <exp0_hex> ... <expT-1_hex>
    let path = std::env::args().nth(1).expect("usage: bignum_field <testvectors>");
    let content = std::fs::read_to_string(&path).expect("read test vectors");
    let mut total = 0u64;
    let mut mismatches = 0u64;
    let mut by_op: std::collections::BTreeMap<String, (u64, u64)> = std::collections::BTreeMap::new();
    for line in content.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') { continue; }
        let toks: Vec<&str> = line.split_whitespace().collect();
        let op = toks[0];
        total += 1;
        let ok = match op {
            "ADD" | "MUL" | "SUB" => {
                let m: u64 = toks[1].parse().unwrap();
                let f = Field::new(m);
                let x = from_hex(toks[2]);
                let y = from_hex(toks[3]);
                let exp = from_hex(toks[4]);
                let got = match op {
                    "ADD" => f.add(&x, &y),
                    "MUL" => f.mul(&x, &y),
                    _ => f.sub(&x, &y),
                };
                to_hex(&got) == to_hex(&exp)
            }
            "NEG" => {
                let m: u64 = toks[1].parse().unwrap();
                let f = Field::new(m);
                let x = from_hex(toks[2]);
                let exp = from_hex(toks[3]);
                to_hex(&f.neg(&x)) == to_hex(&exp)
            }
            "POW" => {
                let m: u64 = toks[1].parse().unwrap();
                let f = Field::new(m);
                let x = from_hex(toks[2]);
                let e: u64 = toks[3].parse().unwrap();
                let exp = from_hex(toks[4]);
                to_hex(&f.pow(&x, e)) == to_hex(&exp)
            }
            "DIGITS" => {
                let d: u64 = toks[1].parse().unwrap();
                let n: u64 = toks[2].parse().unwrap();
                let v = from_hex(toks[3]);
                let mut ok = true;
                let got = digits(&v, d, n);
                for (i, exp_hex) in toks[4..].iter().enumerate() {
                    if i >= got.len() { ok = false; break; }
                    if to_hex(&got[i]) != *exp_hex { ok = false; break; }
                }
                ok
            }
            "OM" => {
                let m: u64 = toks[1].parse().unwrap();
                let wexp: u64 = toks[2].parse().unwrap();
                let _t: u64 = toks[3].parse().unwrap();
                let e: u64 = toks[4].parse().unwrap();
                let exp = from_hex(toks[5]);
                let f = Field::new(m);
                let two = vec![2u64];
                to_hex(&f.pow(&two, wexp * e)) == to_hex(&exp)
            }
            "DFT" => {
                let m: u64 = toks[1].parse().unwrap();
                let d: u64 = toks[2].parse().unwrap();
                let t: u64 = toks[3].parse().unwrap();
                let c = from_hex(toks[4]);
                let f = Field::new(m);
                let wexp = wexp_of(&f, d, t);
                // om table: om[e] = 2^{wexp*e} mod M, e in 0..T
                let two = vec![2u64];
                let om: Vec<Vec<u64>> = (0..t).map(|e| f.pow(&two, wexp * e)).collect();
                // dft_const(c) = sum_i dg[i]*om(i*k) mod M (c >= 0 here; the
                // generator passes |c|; negative constants fold via the sign)
                let dg = digits(&c, d, t);
                let mut ok = true;
                for k in 0..t {
                    let mut sum = vec![0u64];
                    for i in 0..t {
                        let o = &om[((i * k) % t) as usize];
                        let term = f.mul(&dg[i as usize], o);
                        sum = f.add(&sum, &term);
                    }
                    let exp = from_hex(toks[5 + k as usize]);
                    if to_hex(&sum) != to_hex(&exp) { ok = false; break; }
                }
                ok
            }
            _ => { eprintln!("unknown op {}", op); false }
        };
        if !ok {
            mismatches += 1;
            eprintln!("MISMATCH: {}", if line.len() > 80 { &line[..80] } else { line });
        }
        by_op.entry(op.to_string()).or_insert((0, 0)).0 += 1;
        if ok { by_op.get_mut(op).unwrap().1 += 1; }
    }
    println!("bignum_field cross-check: {} tests, {} mismatches", total, mismatches);
    for (op, (tot, ok)) in &by_op {
        println!("  {}: {}/{}", op, ok, tot);
    }
    if mismatches > 0 { std::process::exit(1); }
}

fn wexp_of(f: &Field, d: u64, _t: u64) -> u64 {
    // wexp = M // D; the DFT op token carries D implicitly via (d, t): the
    // generator passes wexp directly in a separate field - here we recompute
    // from M and D where D = t/2 (T = 2D). For the DFT test the generator
    // supplies (M, d, T); wexp = M / (T/2).
    f.m_bits / (_t / 2)
}
