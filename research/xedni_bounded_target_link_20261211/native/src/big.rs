//! Minimal sign-magnitude bignum for exact rational arithmetic.
//!
//! Toy-tier exact integers: little-endian `u32` magnitude limbs, schoolbook
//! add/sub/mul, shift-subtract division, Euclidean gcd, decimal rendering.
//! Sizes here stay under ~2^700, so the simple algorithms are ample.

use std::fmt;

#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Big {
    pub neg: bool,
    pub mag: Vec<u32>, // little-endian; no trailing zero limb unless zero
}

impl Big {
    pub fn zero() -> Self {
        Self { neg: false, mag: vec![0] }
    }
    pub fn from_u64(v: u64) -> Self {
        let mag = vec![v as u32, (v >> 32) as u32];
        Self::normalize(false, mag)
    }
    pub fn from_i64(v: i64) -> Self {
        let mag = vec![(v.unsigned_abs() & 0xffff_ffff) as u32,
                       (v.unsigned_abs() >> 32) as u32];
        Self::normalize(v < 0, mag)
    }
    pub fn is_zero(&self) -> bool {
        self.mag.iter().all(|&l| l == 0)
    }
    fn normalize(neg: bool, mut mag: Vec<u32>) -> Self {
        while mag.len() > 1 && *mag.last().unwrap() == 0 {
            mag.pop();
        }
        if mag.iter().all(|&l| l == 0) {
            return Self { neg: false, mag: vec![0] };
        }
        Self { neg, mag }
    }
    /// Magnitude comparison (unsigned).
    fn mag_cmp(a: &[u32], b: &[u32]) -> std::cmp::Ordering {
        use std::cmp::Ordering;
        let a = trim(a);
        let b = trim(b);
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for i in (0..a.len()).rev() {
            match a[i].cmp(&b[i]) {
                std::cmp::Ordering::Equal => continue,
                o => return o,
            }
        }
        Ordering::Equal
    }
    fn mag_add(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len()) + 1;
        let mut out = vec![0u32; n];
        let mut carry = 0u64;
        for i in 0..n {
            let x = *a.get(i).unwrap_or(&0) as u64;
            let y = *b.get(i).unwrap_or(&0) as u64;
            let s = x + y + carry;
            out[i] = s as u32;
            carry = s >> 32;
        }
        out
    }
    /// |a| - |b|, requires |a| >= |b|.
    fn mag_sub(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = a.to_vec();
        let mut borrow = 0i64;
        for i in 0..out.len() {
            let y = *b.get(i).unwrap_or(&0) as i64;
            let mut d = out[i] as i64 - y - borrow;
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out[i] = d as u32;
        }
        out
    }
    fn mag_mul(a: &[u32], b: &[u32]) -> Vec<u32> {
        if a.is_empty() || b.is_empty() {
            return vec![0];
        }
        let mut out = vec![0u64; a.len() + b.len()];
        for (i, &x) in a.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &y) in b.iter().enumerate() {
                let cur = out[i + j] + x as u64 * y as u64 + carry;
                out[i + j] = cur as u32 as u64;
                carry = cur >> 32;
                // propagate carries within this row
                let mut k = i + j + 1;
                while carry > 0 && k < out.len() {
                    let t = out[k] + carry;
                    out[k] = t as u32 as u64;
                    carry = t >> 32;
                    k += 1;
                }
            }
        }
        let mut res: Vec<u32> = out.iter().map(|&v| v as u32).collect();
        while res.len() > 1 && *res.last().unwrap() == 0 {
            res.pop();
        }
        res
    }
    /// Shift-subtract long division: returns (quotient, remainder) magnitudes.
    /// Processes bits of `a` from the top; at step j the quotient bit j is set
    /// when the running remainder reaches `b`. The remainder stays below 2b,
    /// so it fits in lb+2 limbs.
    fn mag_divmod(a: &[u32], b: &[u32]) -> (Vec<u32>, Vec<u32>) {
        let a = trim(a);
        let b = trim(b);
        assert!(!b.iter().all(|&l| l == 0), "division by zero");
        if Self::mag_cmp(&a, &b) == std::cmp::Ordering::Less {
            return (vec![0], a.to_vec());
        }
        let bit_len = |v: &[u32]| -> usize {
            let mut n = v.len() * 32;
            while n > 0 && (v[(n - 1) / 32] >> ((n - 1) % 32)) == 0 {
                n -= 1;
            }
            n
        };
        let la = bit_len(&a);
        let lb = bit_len(&b);
        let mut rem = vec![0u32; lb + 2];
        let mut quot = vec![0u32; (la / 32) + 1];
        for j in (0..la).rev() {
            shift_left_1(&mut rem);
            let byte_pos = j / 32;
            let bit_pos = j % 32;
            if byte_pos < a.len() && (a[byte_pos] >> bit_pos) & 1 == 1 {
                rem[0] |= 1;
            }
            if Self::mag_cmp(&rem, &b) != std::cmp::Ordering::Less {
                rem = Self::mag_sub(&rem, &b);
                let qb = j / 32;
                quot[qb] |= 1u32 << (j % 32);
            }
        }
        (trim(&quot), trim(&rem))
    }
    pub fn add(&self, o: &Self) -> Self {
        if self.neg == o.neg {
            Self::normalize(self.neg, Self::mag_add(&self.mag, &o.mag))
        } else {
            match Self::mag_cmp(&self.mag, &o.mag) {
                std::cmp::Ordering::Equal => Self::zero(),
                std::cmp::Ordering::Greater => {
                    Self::normalize(self.neg, Self::mag_sub(&self.mag, &o.mag))
                }
                std::cmp::Ordering::Less => {
                    Self::normalize(o.neg, Self::mag_sub(&o.mag, &self.mag))
                }
            }
        }
    }
    pub fn sub(&self, o: &Self) -> Self {
        self.add(&o.neg())
    }
    pub fn mul(&self, o: &Self) -> Self {
        Self::normalize(self.neg != o.neg, Self::mag_mul(&self.mag, &o.mag))
    }
    pub fn neg(&self) -> Self {
        if self.is_zero() {
            self.clone()
        } else {
            Self { neg: !self.neg, mag: self.mag.clone() }
        }
    }
    pub fn divmod(&self, o: &Self) -> (Self, Self) {
        let (q, r) = Self::mag_divmod(&self.mag, &o.mag);
        (
            Self::normalize(self.neg != o.neg, q),
            Self::normalize(self.neg && r.iter().any(|&l| l != 0), r),
        )
    }
    /// Floor division (toward negative infinity).
    pub fn div_floor(&self, o: &Self) -> Self {
        let (q, r) = self.divmod(o);
        if r.is_zero() || r.neg == o.neg {
            q
        } else {
            q.sub(&Self::from_i64(1))
        }
    }
    /// Binary (Stein) gcd on absolute values: shifts, comparisons and
    /// subtractions only. Much faster than Euclid-with-long-division at the
    /// sizes used here.
    pub fn gcd(&self, o: &Self) -> Self {
        let mut u = self.abs();
        let mut v = o.abs();
        if u.is_zero() {
            return v;
        }
        if v.is_zero() {
            return u;
        }
        // Common power of two.
        let mut g = 0usize;
        loop {
            let tu = trailing_zeros(&u.mag);
            let tv = trailing_zeros(&v.mag);
            let m = tu.min(tv);
            if m == 0 {
                break;
            }
            for _ in 0..m {
                shift_right_1(&mut u.mag);
                shift_right_1(&mut v.mag);
            }
            g += m;
        }
        // u odd.
        while trailing_zeros(&u.mag) > 0 {
            shift_right_1(&mut u.mag);
        }
        loop {
            while !v.is_zero() && trailing_zeros(&v.mag) > 0 {
                shift_right_1(&mut v.mag);
            }
            if v.is_zero() {
                break;
            }
            if u.cmp(&v) == std::cmp::Ordering::Greater {
                std::mem::swap(&mut u, &mut v);
            }
            if u == v {
                break;
            }
            // u <= v here, so v - u is well defined.
            v = Big::normalize(false, Big::mag_sub(&v.mag, &u.mag));
        }
        let mut res = u;
        for _ in 0..g {
            shift_left_1(&mut res.mag);
        }
        res
    }
    pub fn abs(&self) -> Self {
        Self { neg: false, mag: self.mag.clone() }
    }
    pub fn to_i128(&self) -> Option<i128> {
        if self.mag.len() > 4 {
            return None;
        }
        if self.mag.len() == 4 && self.mag[3] > (i32::MAX as u32) {
            return None;
        }
        let mut v: i128 = 0;
        for (i, &l) in self.mag.iter().enumerate() {
            v |= (l as i128) << (32 * i);
        }
        if self.neg {
            Some(-v)
        } else {
            Some(v)
        }
    }
    /// Bit at position `pos` (little-endian).
    pub fn bit(&self, pos: usize) -> u32 {
        let (limb, off) = (pos / 32, pos % 32);
        if limb < self.mag.len() {
            (self.mag[limb] >> off) & 1
        } else {
            0
        }
    }
    pub fn bit_len(&self) -> usize {
        let mut n = self.mag.len() * 32;
        while n > 0 && (self.mag[(n - 1) / 32] >> ((n - 1) % 32)) == 0 {
            n -= 1;
        }
        n
    }
}

fn trim(v: &[u32]) -> Vec<u32> {
    let mut v = v.to_vec();
    while v.len() > 1 && *v.last().unwrap() == 0 {
        v.pop();
    }
    v
}

fn shift_left_1(v: &mut Vec<u32>) {
    let mut carry = 0u32;
    for limb in v.iter_mut() {
        let new_carry = (*limb) >> 31;
        *limb = (*limb << 1) | carry;
        carry = new_carry;
    }
    if carry > 0 {
        v.push(carry);
    }
}

fn shift_right_1(v: &mut [u32]) {
    let mut carry = 0u32;
    for limb in v.iter_mut().rev() {
        let new_carry = *limb & 1;
        *limb = (*limb >> 1) | (carry << 31);
        carry = new_carry;
    }
}

fn trailing_zeros(v: &[u32]) -> usize {
    for (i, &l) in v.iter().enumerate() {
        if l != 0 {
            return i * 32 + l.trailing_zeros() as usize;
        }
    }
    0
}

impl Ord for Big {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        use std::cmp::Ordering;
        match (self.neg, o.neg) {
            (false, false) => Self::mag_cmp(&self.mag, &o.mag),
            (true, true) => Self::mag_cmp(&o.mag, &self.mag),
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
        }
    }
}
impl PartialOrd for Big {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}

impl fmt::Display for Big {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            return write!(f, "0");
        }
        // Repeated division by 10^9.
        let ten9 = Big::from_i64(1_000_000_000);
        let mut groups: Vec<u32> = Vec::new();
        let mut cur = self.abs();
        while !cur.is_zero() {
            let (q, r) = cur.divmod(&ten9);
            groups.push(r.to_i128().unwrap() as u32);
            cur = q;
        }
        if self.neg {
            write!(f, "-")?;
        }
        write!(f, "{}", groups.pop().unwrap())?;
        while let Some(g) = groups.pop() {
            write!(f, "{:09}", g)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basic_arithmetic() {
        let a = Big::from_i64(1234567890123456789);
        let b = Big::from_i64(-987654321098765432);
        assert_eq!(a.add(&b), Big::from_i64(1234567890123456789 - 987654321098765432));
        let prod = a.mul(&b);
        assert!(prod.neg, "product of opposite signs must be negative");
        // 2^62 squared = 2^124.
        let mut x = Big::from_i64(1);
        for _ in 0..62 {
            x = x.add(&x);
        }
        let x2 = x.mul(&x);
        assert_eq!(x2.bit_len(), 125); // 2^124 has 125 bits
        // Division roundtrip.
        let (q, r) = x2.divmod(&x);
        assert_eq!(q, x);
        assert!(r.is_zero());
        // Small division identities (catch the bring-down off-by-one).
        for (n, d, expect_q, expect_r) in [
            (6i64, 1i64, 6i64, 0i64),
            (7, 1, 7, 0),
            (100, 7, 14, 2),
            (1000, 3, 333, 1),
            (i64::MAX, 2, i64::MAX / 2, 1),
        ] {
            let (q, r) = Big::from_i64(n).divmod(&Big::from_i64(d));
            assert_eq!(q, Big::from_i64(expect_q), "div q {} / {}", n, d);
            assert_eq!(r, Big::from_i64(expect_r), "div r {} / {}", n, d);
        }
        // gcd.
        let g = Big::from_i64(1071).gcd(&Big::from_i64(462));
        assert_eq!(g, Big::from_i64(21));
        // Display.
        assert_eq!(Big::from_i64(-42).to_string(), "-42");
        let mut acc = Big::zero();
        let ten = Big::from_i64(10);
        for _ in 0..30 {
            acc = acc.mul(&ten).add(&Big::from_i64(1)); // 30 ones
        }
        let s = acc.to_string();
        assert_eq!(s.len(), 30);
        assert!(s.chars().all(|c| c == '1'));
    }

    #[test]
    fn large_product_and_gcd() {
        // (10^40 + 1) * (10^40 - 1) = 10^80 - 1.
        let mut ten40 = Big::from_i64(10);
        for _ in 0..39 {
            ten40 = ten40.mul(&Big::from_i64(10));
        }
        let a = ten40.add(&Big::from_i64(1));
        let b = ten40.sub(&Big::from_i64(1));
        let prod = a.mul(&b);
        let expect = ten40.mul(&ten40).sub(&Big::from_i64(1));
        assert_eq!(prod, expect);
        // gcd(10^40+1, 10^40-1) = 1 (consecutive odd numbers differ by 2; both odd).
        let g = a.gcd(&b);
        assert_eq!(g, Big::from_i64(1));
    }
}

#[cfg(test)]
mod gcd_tests {
    use super::*;

    #[test]
    fn gcd_matches_euclid() {
        let mut state: u64 = 0x12345678;
        // Larger sizes: up to 2^62 values and their products (up to 2^124).
        let mut next_big = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let m = (state >> 11) % 1000;
            if m < 400 {
                let r = ((state >> 33) as u64) % (1u64 << 40);
                Big::from_i64(r as i64 + 1)
            } else {
                let ra = ((state >> 33) as u64) % (1u64 << 31);
                let rb = ((state >> 21) as u64) % (1u64 << 31);
                let a = Big::from_i64(ra as i64 + 1);
                let b = Big::from_i64(rb as i64 + 1);
                a.mul(&b)
            }
        };
        for _ in 0..2000 {
            let a = next_big();
            let b = next_big();
            let g1 = a.gcd(&b);
            let mut x = a.abs();
            let mut y = b.abs();
            while !y.is_zero() {
                let (_, r) = x.divmod(&y);
                x = y;
                y = r;
            }
            assert_eq!(g1, x, "BIG gcd mismatch for {} {}", a, b);
            let (_, r) = a.divmod(&g1);
            assert!(r.is_zero(), "BIG gcd does not divide a: {} {}", g1, a);
            let (_, r) = b.divmod(&g1);
            assert!(r.is_zero(), "BIG gcd does not divide b: {} {}", g1, b);
        }
        for _ in 0..3000 {
            let av = { state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((state >> 33) as u64) % 1_000_000_000 + 1 };
            let bv = { state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((state >> 33) as u64) % 1_000_000_000 + 1 };
            let a = Big::from_i64(av as i64);
            let b = Big::from_i64(bv as i64);
            let g1 = a.gcd(&b);
            let mut x = a.abs();
            let mut y = b.abs();
            while !y.is_zero() {
                let (_, r) = x.divmod(&y);
                x = y;
                y = r;
            }
            let g2 = x;
            assert_eq!(g1, g2, "gcd mismatch for {} {}", a, b);
            let (_, r) = a.divmod(&g1);
            assert!(r.is_zero(), "gcd does not divide a: {} {}", g1, a);
            let (_, r) = b.divmod(&g1);
            assert!(r.is_zero(), "gcd does not divide b: {} {}", g1, b);
        }
    }
}

#[cfg(test)]
mod gcd_tests2 {
    use super::*;

    fn limbs_from_u128(mut v: u128) -> Vec<u32> {
        let mut limbs = vec![];
        while v > 0 {
            limbs.push((v & 0xffff_ffff) as u32);
            v >>= 32;
        }
        limbs
    }

    #[test]
    fn gcd_top_limb_overflow_regression() {
        // Regression: 276922881 << 8 needs two limbs; the old shift_left_1
        // dropped the carry out of the top limb and returned 2172780800.
        let n = Big::normalize(false, limbs_from_u128(6131004580192054106981376));
        let d = Big::normalize(false, limbs_from_u128(4468320384845251567014144));
        let g = n.gcd(&d);
        assert_eq!(g, Big::from_i64(70892257536));
        // Direct overflow case: odd * 2^8 crossing the 32-bit boundary.
        let odd = Big::from_i64(276922881);
        let two8 = Big::from_i64(256);
        let prod = odd.mul(&two8);
        assert_eq!(prod.to_string(), "70892257536");
    }

    #[test]
    fn exact_failing_values() {
        // Unreduced x3 from the failing cell (computed independently in Python).
        let _placeholder = 0;
        // N = 6131004580192054106981376, D = 4468320384845251567014144
        let n_limbs: Vec<u32> = {
            let mut v = 6131004580192054106981376u128;
            let mut limbs = vec![];
            while v > 0 { limbs.push((v & 0xffff_ffff) as u32); v >>= 32; }
            limbs
        };
        let d_limbs: Vec<u32> = {
            let mut v = 4468320384845251567014144u128;
            let mut limbs = vec![];
            while v > 0 { limbs.push((v & 0xffff_ffff) as u32); v >>= 32; }
            limbs
        };
        let n = Big::normalize(false, n_limbs);
        let d = Big::normalize(false, d_limbs);
        let g = n.gcd(&d);
        eprintln!("gcd(N, D) = {} (expect 70892257536)", g);
        assert_eq!(g, Big::from_i64(70892257536));
        let (qn, rn) = n.divmod(&g);
        let (qd, rd) = d.divmod(&g);
        eprintln!("N/g = {} (expect 86483415725316), r = {}", qn, rn.is_zero());
        eprintln!("D/g = {} (expect 63029737522129), r = {}", qd, rd.is_zero());
        assert!(rn.is_zero());
        assert!(rd.is_zero());
        // direct check of quotients via display
        assert_eq!(qn.to_string(), "86483415725316");
        assert_eq!(qd.to_string(), "63029737522129");
    }
}

#[cfg(test)]
mod gcd_trace {
    use super::*;

    fn limbs_from_u128(mut v: u128) -> Vec<u32> {
        let mut limbs = vec![];
        while v > 0 {
            limbs.push((v & 0xffff_ffff) as u32);
            v >>= 32;
        }
        limbs
    }

    #[test]
    fn trace_failing_pair() {
        let n = Big::normalize(false, limbs_from_u128(6131004580192054106981376));
        let d = Big::normalize(false, limbs_from_u128(4468320384845251567014144));
        let mut u = n.abs();
        let mut v = d.abs();
        // common-2 strip
        let mut g = 0usize;
        loop {
            let tu = trailing_zeros(&u.mag);
            let tv = trailing_zeros(&v.mag);
            let m = tu.min(tv);
            if m == 0 { break; }
            for _ in 0..m {
                shift_right_1(&mut u.mag);
                shift_right_1(&mut v.mag);
            }
            g += m;
        }
        eprintln!("common-2 strip: g = {}", g);
        while trailing_zeros(&u.mag) > 0 {
            shift_right_1(&mut u.mag);
        }
        let mut steps = 0;
        loop {
            steps += 1;
            if steps > 100 { eprintln!("TOO MANY STEPS"); break; }
            while !v.is_zero() && trailing_zeros(&v.mag) > 0 {
                shift_right_1(&mut v.mag);
            }
            if v.is_zero() { eprintln!("step {}: v zero, break", steps); break; }
            if u.cmp(&v) == std::cmp::Ordering::Greater {
                std::mem::swap(&mut u, &mut v);
                eprintln!("step {}: swapped", steps);
            }
            if u == v { eprintln!("step {}: u == v = {}, break", steps, u); break; }
            eprintln!(
                "step {}: u = {} ({:?}), v = {} ({:?})",
                steps,
                u.to_string(),
                u.mag,
                v.to_string(),
                v.mag
            );
            v = Big::normalize(false, Big::mag_sub(&v.mag, &u.mag));
            eprintln!("   -> v - u = {}", v);
        }
        let mut res = u;
        for _ in 0..g {
            shift_left_1(&mut res.mag);
        }
        eprintln!("result = {}", res);
    }
}
