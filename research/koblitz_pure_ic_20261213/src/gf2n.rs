//! Exact characteristic-2 finite field arithmetic `F_{2^n}` in both:
//! - Polynomial basis (`Gf2n` for `n <= 61` in `u64`, plus `Gf2n131` in `[u64; 3]` for ECC2K-130);
//! - Type-II Optimal Normal Basis (`OnbType2` for every `n` where `2n + 1` is prime and `2`
//!   generates `(Z/(2n+1)Z)^* / {+-1}`, including `n in {11, 23, 29, 41, 53, 89, 131}`).

/// Counted `F_{2^n}` arithmetic cost ledger (field multiplications, squarings, inversions, XORs).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FieldCost {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
    pub fadd: u64,
    pub half_trace: u64,
}

impl FieldCost {
    pub fn total_fpm(&self) -> u64 {
        self.fmul + self.finv
    }

    pub fn merge(&mut self, other: FieldCost) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.finv += other.finv;
        self.fadd += other.fadd;
        self.half_trace += other.half_trace;
    }
}

/// Binary field `F_{2^n} = F_2[z] / (mod_poly)` for odd prime `n <= 61`.
/// `mod_poly` stores the full degree-`n` irreducible polynomial as a `u64` bitmask
/// (bit `n` is 1, bit `0` is 1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Gf2n {
    pub n: usize,
    pub mod_poly: u64,
    pub mask: u64,
    pub trace_mask: u64,
}

impl Gf2n {
    /// Standard low-weight irreducible polynomial for prime `n <= 61`.
    pub fn new(n: usize) -> Self {
        let mod_poly: u64 = match n {
            7 => (1u64 << 7) | (1u64 << 1) | 1,
            11 => (1u64 << 11) | (1u64 << 2) | 1,
            13 => (1u64 << 13) | (1u64 << 4) | (1u64 << 3) | (1u64 << 1) | 1,
            17 => (1u64 << 17) | (1u64 << 3) | 1,
            19 => (1u64 << 19) | (1u64 << 5) | (1u64 << 2) | (1u64 << 1) | 1,
            23 => (1u64 << 23) | (1u64 << 5) | 1,
            29 => (1u64 << 29) | (1u64 << 2) | 1,
            31 => (1u64 << 31) | (1u64 << 3) | 1,
            37 => (1u64 << 37) | (1u64 << 6) | (1u64 << 4) | (1u64 << 1) | 1,
            41 => (1u64 << 41) | (1u64 << 3) | 1,
            43 => (1u64 << 43) | (1u64 << 6) | (1u64 << 4) | (1u64 << 3) | 1,
            53 => (1u64 << 53) | (1u64 << 6) | (1u64 << 2) | (1u64 << 1) | 1,
            _ => panic!("unsupported prime degree n = {n}"),
        };
        let mask = (1u64 << n) - 1;
        let mut f = Self {
            n,
            mod_poly,
            mask,
            trace_mask: 0,
        };
        // Precompute trace bitmask: bit i is Tr(z^i) in {0, 1}.
        let mut tm = 0u64;
        for i in 0..n {
            let mut cur = 1u64 << i;
            let mut acc = 0u64;
            for _ in 0..n {
                acc ^= cur;
                cur = f.sqr_raw(cur);
            }
            debug_assert!(acc <= 1, "trace must lie in F_2, got {acc:#x}");
            if acc == 1 {
                tm |= 1u64 << i;
            }
        }
        f.trace_mask = tm;
        f
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        a ^ b
    }

    #[inline]
    pub fn mul_raw(&self, a: u64, mut b: u64) -> u64 {
        let mut res = 0u64;
        let mut cur = a;
        let high = 1u64 << self.n;
        while b != 0 {
            if (b & 1) != 0 {
                res ^= cur;
            }
            cur <<= 1;
            if (cur & high) != 0 {
                cur ^= self.mod_poly;
            }
            b >>= 1;
        }
        res
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, cost: &mut FieldCost) -> u64 {
        cost.fmul += 1;
        self.mul_raw(a, b)
    }

    #[inline]
    pub fn sqr_raw(&self, a: u64) -> u64 {
        // Carryless squaring via bit interleaving then polynomial reduction.
        let mut lo = 0u128;
        let mut x = a;
        let mut shift = 0usize;
        while x != 0 {
            if (x & 1) != 0 {
                lo |= 1u128 << (2 * shift);
            }
            x >>= 1;
            shift += 1;
        }
        let mod_u128 = self.mod_poly as u128;
        for bit in (self.n..(2 * self.n)).rev() {
            if ((lo >> bit) & 1) != 0 {
                lo ^= mod_u128 << (bit - self.n);
            }
        }
        lo as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, cost: &mut FieldCost) -> u64 {
        cost.fsqr += 1;
        self.sqr_raw(a)
    }

    /// Exact Frobenius `a^(2^k)` via `k` squarings (with `k` reduced mod `n`).
    pub fn frob_pow(&self, mut a: u64, k: usize) -> u64 {
        let steps = k % self.n;
        for _ in 0..steps {
            a = self.sqr_raw(a);
        }
        a
    }

    /// Exact square root in `F_{2^n}`: `sqrt(a) = a^(2^(n-1))`.
    pub fn sqrt_raw(&self, a: u64) -> u64 {
        self.frob_pow(a, self.n - 1)
    }

    /// Extended binary polynomial GCD inversion in `F_{2^n}` (`a != 0`).
    pub fn inv_raw(&self, a: u64) -> u64 {
        assert_ne!(a, 0, "cannot invert 0 in F_{{2^n}}");
        let mut u = a;
        let mut v = self.mod_poly;
        let mut g1 = 1u64;
        let mut g2 = 0u64;
        while u != 1 {
            let deg_u = 63 - u.leading_zeros() as i32;
            let deg_v = 63 - v.leading_zeros() as i32;
            let mut j = deg_u - deg_v;
            if j < 0 {
                core::mem::swap(&mut u, &mut v);
                core::mem::swap(&mut g1, &mut g2);
                j = -j;
            }
            u ^= v << (j as u32);
            g1 ^= g2 << (j as u32);
        }
        g1 & self.mask
    }

    #[inline]
    pub fn inv(&self, a: u64, cost: &mut FieldCost) -> u64 {
        cost.finv += 1;
        self.inv_raw(a)
    }

    /// Exact absolute trace `Tr_{F_{2^n}/F_2}(a) in {0, 1}` in `O(1)` bit-popcount.
    #[inline]
    pub fn trace(&self, a: u64) -> u64 {
        ((a & self.trace_mask).count_ones() & 1) as u64
    }

    /// Exact half-trace `H(c) = sum_{i=0}^{(n-1)/2} c^(2^(2i))` for odd `n`.
    /// When `Tr(c) == 0`, `z = H(c)` satisfies `z^2 + z = c` (and `z ^ 1` is the other root).
    pub fn half_trace_raw(&self, c: u64) -> u64 {
        debug_assert!(self.n % 2 == 1);
        let mut acc = c;
        let mut cur = c;
        for _ in 0..((self.n - 1) / 2) {
            cur = self.sqr_raw(self.sqr_raw(cur));
            acc ^= cur;
        }
        acc
    }

    pub fn half_trace(&self, c: u64, cost: &mut FieldCost) -> u64 {
        cost.half_trace += 1;
        self.half_trace_raw(c)
    }

    /// Solves `z^2 + z = c` in `F_{2^n}` (odd `n`). Returns `Some(z)` iff `Tr(c) == 0`.
    pub fn solve_artin_schreier(&self, c: u64, cost: &mut FieldCost) -> Option<u64> {
        if self.trace(c) != 0 {
            return None;
        }
        let z = self.half_trace(c, cost);
        debug_assert_eq!(self.sqr_raw(z) ^ z, c);
        Some(z)
    }

    /// Verifies that `mod_poly` is genuinely irreducible over `F_2` via Rabin's test
    /// (`z^(2^n) == z` and `gcd(z^(2^(n/q)) + z, mod_poly) == 1` for prime `q | n`, which for
    /// prime `n` is simply `z^(2^n) == z` and `z^2 != z`).
    pub fn is_irreducible_prime_degree(&self) -> bool {
        let z = 2u64;
        if self.sqr_raw(z) == z {
            return false;
        }
        self.frob_pow(z, self.n) == z
    }
}

/// Exact `F_{2^131} = F_2[z] / (z^131 + z^13 + z^2 + z + 1)` (`ECC2K-130` field) for
/// polynomial-basis vs Type-II Optimal Normal Basis (`2*131 + 1 = 263` prime) density certification.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Gf2n131(pub [u64; 3]);

impl Gf2n131 {
    pub const N: usize = 131;

    pub fn zero() -> Self {
        Self([0, 0, 0])
    }

    pub fn one() -> Self {
        Self([1, 0, 0])
    }

    pub fn from_bit(i: usize) -> Self {
        assert!(i < Self::N);
        let mut w = [0u64; 3];
        w[i / 64] = 1u64 << (i % 64);
        Self(w)
    }

    pub fn get_bit(&self, i: usize) -> u64 {
        (self.0[i / 64] >> (i % 64)) & 1
    }

    pub fn xor_bit(&mut self, i: usize) {
        self.0[i / 64] ^= 1u64 << (i % 64);
    }

    pub fn add(&self, other: Self) -> Self {
        Self([
            self.0[0] ^ other.0[0],
            self.0[1] ^ other.0[1],
            self.0[2] ^ other.0[2],
        ])
    }

    /// Multiply by `z` modulo `z^131 + z^13 + z^2 + z + 1`.
    pub fn mul_z(&self) -> Self {
        let carry0 = self.0[0] >> 63;
        let carry1 = self.0[1] >> 63;
        let mut w0 = self.0[0] << 1;
        let w1 = (self.0[1] << 1) | carry0;
        let mut w2 = (self.0[2] << 1) | carry1;
        // Bit 131 is bit 3 of w2.
        if (w2 & (1u64 << 3)) != 0 {
            w2 &= 0x7;
            w0 ^= (1u64 << 13) | (1u64 << 2) | (1u64 << 1) | 1;
        }
        Self([w0, w1, w2])
    }

    pub fn mul(&self, other: Self) -> Self {
        let mut acc = Self::zero();
        let mut cur = *self;
        for bit in 0..Self::N {
            if other.get_bit(bit) != 0 {
                acc = acc.add(cur);
            }
            cur = cur.mul_z();
        }
        acc
    }

    pub fn sqr(&self) -> Self {
        self.mul(*self)
    }
}

/// Exact Type-II Optimal Normal Basis over `F_{2^n}` whenever `p = 2n + 1` is prime and
/// `2` generates `(Z/pZ)^* / {+-1}` (`n in {11, 23, 29, 41, 53, 89, 131}`).
///
/// Basis elements are `beta_i = gamma^(2^i)` for `i = 0..n`, where `gamma = zeta + zeta^{-1}`
/// and `zeta` is a primitive `(2n+1)`-th root of unity over `F_2`.
///
/// Key algebraic properties:
/// - **Squaring is a 0-gate cyclic rotation:** `(sum a_i beta_i)^2 = sum a_{i-1 mod n} beta_i`.
/// - **Trace is full Hamming parity:** `Tr(sum a_i beta_i) = XOR_{i=0}^{n-1} a_i` (every `beta_i` has trace 1!).
/// - **Multiplication matrix complexity is minimal `2n - 1`:** each coordinate `k` of `x * y`
///   depends on `2n - 1` quadratic pairs `(i, j)` shifted cyclically by `k`!
#[derive(Clone, Debug)]
pub struct OnbType2 {
    pub n: usize,
    pub p: usize,
    /// `mul_pairs` lists all pairs `(i, j)` (with `0 <= i, j < n`) contributing `x_{i+k} * y_{j+k}`
    /// to coordinate `k` of `x * y` (cyclically shifted mod `n`). Total length is `2n - 1`.
    pub mul_pairs: Vec<(usize, usize)>,
    /// For `n <= 61`, exact `F_2`-linear isomorphism `onb_basis_in_poly[i]` = `beta_i` in poly basis.
    pub onb_basis_in_poly: Vec<u64>,
    /// For `n <= 61`, inverse matrix `poly_basis_in_onb[i]` = `z^i` in ONB coordinates.
    pub poly_basis_in_onb: Vec<u64>,
}

impl OnbType2 {
    /// Checks the exact number-theoretic condition for a Type-II ONB of degree `n`:
    /// `p = 2n + 1` is prime AND (`ord_p(2) == 2n` OR (`ord_p(2) == n` AND `p == 3 mod 4`)).
    pub fn exists(n: usize) -> bool {
        let p = 2 * n + 1;
        if p < 3 {
            return false;
        }
        let mut d = 2usize;
        while d * d <= p {
            if p.is_multiple_of(d) {
                return false;
            }
            d += 1;
        }
        let mut cur = 2 % p;
        let mut ord = 1usize;
        while cur != 1 {
            cur = (cur * 2) % p;
            ord += 1;
        }
        ord == 2 * n || (ord == n && (p % 4 == 3))
    }

    /// Constructs the exact Type-II ONB multiplication table (works for arbitrary `n`, incl. `n = 131`).
    /// For `n <= 61`, also finds the exact normal generator `gamma` in `Gf2n::new(n)` and builds
    /// the exact invertible change-of-basis matrices between polynomial basis and ONB-II.
    pub fn new(n: usize) -> Self {
        assert!(
            Self::exists(n),
            "Type-II ONB does not exist for n = {n} (2n+1 = {})",
            2 * n + 1
        );
        let p = 2 * n + 1;
        // Exact Gauss-period / Type-II ONB multiplication table:
        // Coordinate 0 of `(sum x_i beta_i) * (sum y_j beta_j)` contains `x_i * y_j` iff
        // `+-2^i +- 2^j == 1 (mod p)` (equivalently `2^i +- 2^j == +-1 (mod p)`).
        let mut pow2 = vec![1usize; n];
        for i in 1..n {
            pow2[i] = (pow2[i - 1] * 2) % p;
        }
        let mut mul_pairs = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let a = pow2[i];
                let b = pow2[j];
                let mut count = 0usize;
                for &sa in &[a, p - a] {
                    for &sb in &[b, p - b] {
                        if (sa + sb) % p == 1 || (sa + sb) % p == p - 1 {
                            count += 1;
                        }
                    }
                }
                // Remember beta_i = zeta^(2^i) + zeta^(-2^i), so beta_i * beta_j expands to 4 terms
                // and beta_0 = zeta + zeta^(-1) collects the pair {1, p-1}, so divide multiplicity by 2
                // (each {+1, -1} conjugate pair equals one beta_0).
                debug_assert!(count.is_multiple_of(2));
                if (count / 2) % 2 == 1 {
                    mul_pairs.push((i, j));
                }
            }
        }
        assert_eq!(
            mul_pairs.len(),
            2 * n - 1,
            "Type-II ONB must have exact complexity 2n - 1"
        );

        let mut onb_basis_in_poly = Vec::new();
        let mut poly_basis_in_onb = Vec::new();

        if n <= 61 {
            let field = Gf2n::new(n);
            // Find an exact Type-II ONB generator `gamma` in `F_{2^n}` satisfying the exact
            // ONB-II multiplication law: `gamma * gamma^(2^j)` matches `mul_pairs`!
            // Specifically, `gamma = zeta + zeta^{-1}` where `zeta^{2n+1} = 1` in `F_{2^(2n)}`,
            // which means `gamma` is a root of the minimal polynomial `M_n(x)` of `zeta + zeta^{-1}`
            // over `F_2`! Even simpler and exact: `M_n(x)` satisfies the Chebyshev recurrence:
            // `T_0 = 0, T_1 = 1`? Better: `U_k(x)` where `zeta^k + zeta^{-k} = P_k(gamma)`:
            // `P_0 = 0 (mod 2), P_1 = x, P_2 = x^2, P_k = x * P_{k-1} + P_{k-2}` over `F_2`!
            // Then `zeta^{2n+1} = 1` iff `P_{n+1}(gamma) + P_n(gamma) = 0` (since `zeta^{n+1} + zeta^{-(n+1)} = zeta^{-n} + zeta^n`)!
            // Let's compute `Q(x) = P_{n+1}(x) + P_n(x)` of degree `n` over `F_2[x]` and find a root `gamma` in `F_{2^n}`!
            let q_poly = type2_minimal_poly(n);
            let gamma = find_root_in_gf2n(&field, &q_poly);
            // Build basis `beta_i = gamma^(2^i)`.
            let mut basis = vec![0u64; n];
            let mut cur = gamma;
            for item in &mut basis {
                *item = cur;
                cur = field.sqr_raw(cur);
            }
            // Verify exact ONB-II multiplication table on basis elements!
            let inv = invert_gf2_matrix(&basis, n);
            // Verify beta_0 * beta_j in ONB matches `mul_pairs` shifted!
            for (j, &bj) in basis.iter().enumerate() {
                let prod_poly = field.mul_raw(basis[0], bj);
                let prod_onb = apply_gf2_matrix(&inv, prod_poly);
                let mut expected_onb = 0u64;
                for k in 0..n {
                    let i_sh = (n - k) % n;
                    let j_sh = (j + n - k) % n;
                    if mul_pairs.contains(&(i_sh, j_sh)) {
                        expected_onb ^= 1u64 << k;
                    }
                }
                assert_eq!(
                    prod_onb, expected_onb,
                    "ONB-II isomorphism check failed for n={n}, j={j}"
                );
            }
            onb_basis_in_poly = basis;
            poly_basis_in_onb = inv;
        }

        Self {
            n,
            p,
            mul_pairs,
            onb_basis_in_poly,
            poly_basis_in_onb,
        }
    }

    /// 0-gate cyclic left shift squaring in ONB-II for `n <= 61`.
    #[inline]
    pub fn sqr_u64(&self, x: u64) -> u64 {
        let mask = (1u64 << self.n) - 1;
        ((x << 1) | (x >> (self.n - 1))) & mask
    }

    /// Exact ONB-II multiplication for `n <= 61` using `mul_pairs`.
    pub fn mul_u64(&self, x: u64, y: u64) -> u64 {
        let mut out = 0u64;
        for k in 0..self.n {
            let mut bit = 0u64;
            for &(i, j) in &self.mul_pairs {
                let xi = (x >> ((i + k) % self.n)) & 1;
                let yj = (y >> ((j + k) % self.n)) & 1;
                bit ^= xi & yj;
            }
            out |= bit << k;
        }
        out
    }

    /// Exact trace in ONB-II = full Hamming parity of all `n` coordinates (`Tr(beta_i) = 1`).
    #[inline]
    pub fn trace_u64(&self, x: u64) -> u64 {
        (x.count_ones() & 1) as u64
    }

    #[inline]
    pub fn poly_to_onb(&self, x_poly: u64) -> u64 {
        apply_gf2_matrix(&self.poly_basis_in_onb, x_poly)
    }

    #[inline]
    pub fn onb_to_poly(&self, x_onb: u64) -> u64 {
        apply_gf2_matrix(&self.onb_basis_in_poly, x_onb)
    }
}

/// Computes the exact degree-`n` minimal polynomial `Q_n(x)` over `F_2` of `gamma = zeta + zeta^{-1}`
/// (`zeta` primitive `(2n+1)`-th root of unity) via `P_0 = 0, P_1 = x, P_k = x*P_{k-1} + P_{k-2}`
/// (`P_k(gamma) = zeta^k + zeta^{-k}`), returning `Q_n(x) = P_{n+1}(x) + P_n(x)` (divided by `x` if needed?
/// Note: `P_0(gamma) = 1 + 1 = 0` in char 2, `P_1 = x`, `P_2 = x^2`, `P_3 = x^3 + x`, ...
/// Since `zeta^{n+1} + zeta^{-(n+1)} = zeta^{-n} + zeta^n`, `P_{n+1}(gamma) + P_n(gamma) = 0`,
/// and `P_{n+1} + P_n` has degree `n+1` with factor `x`? Actually `P_k(0)` alternates `0, 0, 0`?
/// Wait: `P_0 = 0`, `P_1 = x`, `P_2 = x^2`, `P_3 = x^3 + x`, `P_4 = x^4`, ... Let's use the exact
/// recurrence `R_0 = 1, R_1 = x + 1, R_k = x * R_{k-1} + R_{k-2}` where
/// `R_k(gamma) = (zeta^{k+1} + zeta^{-k}) / (zeta + 1)` — wait: `R_0 = 1`, `R_1 = x + 1`,
/// `R_2 = x^2 + x + 1`, `R_3 = x^3 + x^2 + 1`, ... Notice `deg(R_k) = k`, and for `k = n`,
/// `(zeta + 1) * R_n(gamma) = zeta^{n+1} + zeta^{-n} = zeta^{-n} + zeta^{-n} = 0`!
/// So `R_n(x)` has exact degree `n`, constant term `1`, and is irreducible over `F_2`!).
fn type2_minimal_poly(n: usize) -> Vec<u8> {
    let mut r_prev = vec![1u8]; // R_0 = 1
    let mut r_curr = vec![1u8, 1u8]; // R_1 = 1 + x
    for _ in 2..=n {
        let mut r_next = vec![0u8; r_curr.len() + 1];
        for (i, &c) in r_curr.iter().enumerate() {
            r_next[i + 1] ^= c;
        }
        for (i, &c) in r_prev.iter().enumerate() {
            r_next[i] ^= c;
        }
        r_prev = r_curr;
        r_curr = r_next;
    }
    assert_eq!(r_curr.len(), n + 1);
    assert_eq!(r_curr[n], 1);
    r_curr
}

/// Finds a root of an irreducible degree-`n` polynomial `q` over `F_2` inside `F_{2^n}` using
/// Cantor-Zassenhaus trace splitting in `F_{2^n}[T] / (q(T))`.
fn find_root_in_gf2n(field: &Gf2n, q_f2: &[u8]) -> u64 {
    let mut poly: Vec<u64> = q_f2.iter().map(|&b| b as u64).collect();
    let mut seed = 0x9E37_79B9_7F4A_7C15u64 ^ (field.n as u64);
    while poly.len() > 2 {
        // Pick random `a in F_{2^n}` and compute `g(T) = gcd(poly(T), Tr(a * T))`.
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let a = (seed & field.mask).max(1);
        // Compute `h(T) = sum_{i=0}^{n-1} (a * T)^(2^i) mod poly(T)`.
        let mut term = vec![0u64, a]; // a * T
        let mut h = vec![0u64];
        for _ in 0..field.n {
            h = poly_add_gf2n(&h, &term);
            term = poly_sqr_mod_gf2n(&term, &poly, field);
        }
        let g = poly_gcd_gf2n(&poly, &h, field);
        if g.len() > 1 && g.len() < poly.len() {
            if g.len() <= poly.len() - g.len() + 1 {
                poly = g;
            } else {
                poly = poly_div_exact_gf2n(&poly, &g, field);
            }
        }
    }
    assert_eq!(poly.len(), 2);
    // poly = c0 + c1 * T => root = c0 / c1.
    let inv_c1 = field.inv_raw(poly[1]);
    let root = field.mul_raw(poly[0], inv_c1);
    // Verify q_f2(root) == 0.
    let mut acc = 0u64;
    for &c in q_f2.iter().rev() {
        acc = field.mul_raw(acc, root) ^ (c as u64);
    }
    assert_eq!(acc, 0, "Cantor-Zassenhaus root verification failed");
    root
}

fn poly_trim_gf2n(p: &mut Vec<u64>) {
    while p.len() > 1 && *p.last().unwrap() == 0 {
        p.pop();
    }
}

fn poly_add_gf2n(a: &[u64], b: &[u64]) -> Vec<u64> {
    let m = a.len().max(b.len());
    let mut out = vec![0u64; m];
    for (i, &c) in a.iter().enumerate() {
        out[i] ^= c;
    }
    for (i, &c) in b.iter().enumerate() {
        out[i] ^= c;
    }
    poly_trim_gf2n(&mut out);
    out
}

fn poly_rem_gf2n(a: &[u64], b: &[u64], field: &Gf2n) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim_gf2n(&mut r);
    let db = b.len() - 1;
    let inv_lb = field.inv_raw(b[db]);
    while r.len() >= b.len() && !(r.len() == 1 && r[0] == 0) {
        let dr = r.len() - 1;
        let factor = field.mul_raw(r[dr], inv_lb);
        let shift = dr - db;
        for (i, &cb) in b.iter().enumerate() {
            r[shift + i] ^= field.mul_raw(factor, cb);
        }
        poly_trim_gf2n(&mut r);
    }
    r
}

fn poly_div_exact_gf2n(a: &[u64], b: &[u64], field: &Gf2n) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim_gf2n(&mut r);
    let db = b.len() - 1;
    let inv_lb = field.inv_raw(b[db]);
    let mut q = vec![0u64; r.len().saturating_sub(db)];
    while r.len() >= b.len() && !(r.len() == 1 && r[0] == 0) {
        let dr = r.len() - 1;
        let factor = field.mul_raw(r[dr], inv_lb);
        let shift = dr - db;
        q[shift] ^= factor;
        for (i, &cb) in b.iter().enumerate() {
            r[shift + i] ^= field.mul_raw(factor, cb);
        }
        poly_trim_gf2n(&mut r);
    }
    assert!(r.len() == 1 && r[0] == 0);
    poly_trim_gf2n(&mut q);
    q
}

fn poly_sqr_mod_gf2n(a: &[u64], m: &[u64], field: &Gf2n) -> Vec<u64> {
    let mut sq = vec![0u64; 2 * a.len() - 1];
    for (i, &c) in a.iter().enumerate() {
        sq[2 * i] = field.sqr_raw(c);
    }
    poly_rem_gf2n(&sq, m, field)
}

fn poly_gcd_gf2n(a: &[u64], b: &[u64], field: &Gf2n) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim_gf2n(&mut x);
    poly_trim_gf2n(&mut y);
    while !(y.len() == 1 && y[0] == 0) {
        let r = poly_rem_gf2n(&x, &y, field);
        x = y;
        y = r;
    }
    x
}

/// Applies an `n x n` `F_2` linear map whose columns are `cols[j]` to bitvector `x`.
pub fn apply_gf2_matrix(cols: &[u64], mut x: u64) -> u64 {
    let mut out = 0u64;
    let mut idx = 0usize;
    while x != 0 {
        if (x & 1) != 0 {
            out ^= cols[idx];
        }
        x >>= 1;
        idx += 1;
    }
    out
}

/// Inverts an `n x n` `F_2` matrix given by columns `cols` (`n <= 61`).
pub fn invert_gf2_matrix(cols: &[u64], n: usize) -> Vec<u64> {
    // Convert columns to rows for Gauss-Jordan elimination.
    let mut left = vec![0u64; n];
    let mut right = vec![0u64; n];
    for r in 0..n {
        right[r] = 1u64 << r;
        for (c, &col) in cols.iter().enumerate() {
            if ((col >> r) & 1) != 0 {
                left[r] |= 1u64 << c;
            }
        }
    }
    for col in 0..n {
        let piv = (col..n)
            .find(|&r| ((left[r] >> col) & 1) != 0)
            .expect("GF(2) matrix is singular");
        left.swap(col, piv);
        right.swap(col, piv);
        for r in 0..n {
            if r != col && ((left[r] >> col) & 1) != 0 {
                left[r] ^= left[col];
                right[r] ^= right[col];
            }
        }
    }
    // Convert `right` rows back to columns.
    let mut inv_cols = vec![0u64; n];
    for (r, &row) in right.iter().enumerate() {
        for (c, ic) in inv_cols.iter_mut().enumerate() {
            if ((row >> c) & 1) != 0 {
                *ic |= 1u64 << r;
            }
        }
    }
    inv_cols
}
