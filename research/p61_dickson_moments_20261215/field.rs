// F_491[z]/(z^7 - 2) and the finite monic interpolation check.
// Small fixed examples only. All coefficients are least nonnegative residues.
const P: u64 = 491;
const SIZE: u64 = 6_879_714_958_723_010_531;
#[derive(Debug, Copy, Clone, Eq, PartialEq, Ord, PartialOrd)]
struct F([u64; 7]);
const ZERO: F = F([0; 7]);
const ONE: F = F([1, 0, 0, 0, 0, 0, 0]);
const Z: F = F([0, 1, 0, 0, 0, 0, 0]);
fn scalar(a: u64) -> F {
    F([a % P, 0, 0, 0, 0, 0, 0])
}
impl std::ops::Add for F {
    type Output = Self;
    fn add(self, x: Self) -> Self {
        F(std::array::from_fn(|i| (self.0[i] + x.0[i]) % P))
    }
}
impl std::ops::Sub for F {
    type Output = Self;
    fn sub(self, x: Self) -> Self {
        F(std::array::from_fn(|i| (P + self.0[i] - x.0[i]) % P))
    }
}
impl std::ops::Mul for F {
    type Output = Self;
    fn mul(self, x: Self) -> Self {
        let mut a = [0; 13];
        for i in 0..7 {
            for j in 0..7 {
                a[i + j] += self.0[i] * x.0[j];
            }
        }
        for i in 7..13 {
            a[i - 7] += 2 * a[i];
        }
        F(std::array::from_fn(|i| a[i] % P))
    }
}
impl F {
    fn pow(mut self, mut n: u64) -> F {
        let mut v = ONE;
        while n != 0 {
            if n % 2 != 0 {
                v = v * self;
            }
            self = self * self;
            n /= 2;
        }
        v
    }
    fn inv(self) -> F {
        let t = self.pow(SIZE - 2);
        assert_eq!(self * t, ONE);
        t
    }
}
fn inv(a: u64) -> u64 {
    let (mut x, mut n, mut v) = (a, P - 2, 1u64);
    while n > 0 {
        if n % 2 == 1 {
            v = v * x % P;
        }
        x = x * x % P;
        n /= 2;
    }
    assert_eq!(a * v % P, 1);
    v
}
type Poly = Vec<u64>;
fn trim(a: &mut Poly) {
    while a.last() == Some(&0) {
        a.pop();
    }
}
fn div(mut a: Poly, b: &[u64]) -> (Poly, Poly) {
    let mut q = vec![0; a.len()];
    let u = inv(*b.last().unwrap());
    while a.len() >= b.len() {
        let d = a.len() - b.len();
        let c = u * a[a.len() - 1] % P;
        q[d] = c;
        for (i, &y) in b.iter().enumerate() {
            a[d + i] = (a[d + i] + P - c * y % P) % P;
        }
        trim(&mut a);
    }
    trim(&mut q);
    (q, a)
}
fn reduce(a: Poly, b: Poly) -> (Poly, Poly) {
    let (mut u, mut v) = (a.clone(), b.clone());
    while !v.is_empty() {
        let w = div(u, &v).1;
        u = v;
        v = w;
    }
    let t = inv(*u.last().unwrap());
    for x in &mut u {
        *x = *x * t % P;
    }
    let first = div(a, &u);
    let second = div(b, &u);
    assert!(first.1.is_empty() && second.1.is_empty());
    (first.0, second.0)
}
fn decompose(mut a: Poly, axes: &[u64]) -> Option<Vec<u64>> {
    let mut out = vec![];
    for &x in axes {
        while a.len() > 1 {
            let (q, r) = div(a.clone(), &[P - x, 1]);
            if !r.is_empty() {
                break;
            }
            out.push(x);
            a = q;
        }
    }
    if a == [1] {
        Some(out)
    } else {
        None
    }
}
type Net = (Vec<u64>, Vec<u64>);
// Enumerate only the eight possible numerator degrees. A singular
// consistent system uses zero for free variables.
fn interpolate(lambda: F, h: usize, axes: &[u64]) -> Option<Net> {
    let powers: [F; 8] = std::array::from_fn(|i| Z.pow(i as u64));
    let mut m = [[0u64; 8]; 7];
    for j in 0..8 {
        let col = if j < h {
            powers[j]
        } else if j < 7 {
            ZERO - lambda * powers[j - h]
        } else {
            lambda * powers[7 - h] - powers[h]
        };
        for (i, r) in m.iter_mut().enumerate() {
            r[j] = col.0[i];
        }
    }
    let mut cols = Vec::new();
    for j in 0..7 {
        let d = cols.len();
        let Some(k) = (d..7).find(|&i| m[i][j] != 0) else {
            continue;
        };
        m.swap(k, d);
        let c = inv(m[d][j]);
        for y in &mut m[d] {
            *y = *y * c % P;
        }
        let pivot = m[d];
        for (i, r) in m.iter_mut().enumerate() {
            if i == d {
                continue;
            }
            let c = r[j];
            for s in j..8 {
                r[s] = (r[s] + P - c * pivot[s] % P) % P;
            }
        }
        cols.push(j);
    }
    if m[cols.len()..].iter().any(|r| r[7] != 0) {
        return None;
    }
    let mut sol = [0; 7];
    for (row, col) in cols.into_iter().enumerate() {
        sol[col] = m[row][7];
    }
    let (mut a, mut b) = (sol[..h].to_vec(), sol[h..].to_vec());
    a.push(1);
    b.push(1);
    let (a, b) = reduce(a, b);
    let v = (decompose(a, axes)?, decompose(b, axes)?);
    assert_eq!(code(&v), lambda);
    Some(v)
}
fn code(v: &Net) -> F {
    let f = |a: &[u64]| a.iter().fold(ONE, |t, &x| t * (Z - scalar(x)));
    f(&v.0) * f(&v.1).inv()
}
