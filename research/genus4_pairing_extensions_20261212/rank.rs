//! Second count without enumerating cross pairings. Linear equations
//! over F2 describe the field and lifting conditions. Subspace Möbius
//! inversion imposes a zero kernel on the relevant binary square block.
use crate::points::*;

#[derive(Clone, Default)]
struct System {
    pivots: [u32; 17],
    inconsistent: bool,
}
impl System {
    // Column zero is the constant. Column 1+i*n+j is the high bit of C_ij.
    fn equal(&mut self, (a, x): (u8, u32), (b, y): (u8, u32)) {
        let difference = (4 + a - b) % 4;
        self.inconsistent |= difference % 2 == 1;
        let mut v = x ^ y ^ u32::from(difference >> 1);
        while v > 1 {
            let k = v.ilog2() as usize;
            if self.pivots[k] == 0 {
                self.pivots[k] = v;
                return;
            }
            v ^= self.pivots[k];
        }
        self.inconsistent |= v == 1;
    }
    fn size(&self, n: usize) -> i64 {
        if self.inconsistent {
            return 0;
        }
        let rank = self.pivots.iter().filter(|&&x| x != 0).count();
        1 << (n * n - rank)
    }
}
fn expr(n: usize, x: u8, y: u8) -> (u8, u32) {
    // In mixed type C_00 must be odd. All remaining entries are even.
    let constant = if n == 3 { (x & 3) * (y & 3) % 4 } else { 0 };
    let mut mask = 0;
    for i in 0..n {
        for j in 0..n {
            if (coeff(x, n, i) * coeff(y, n, j)) % 2 == 1 {
                mask |= 1 << (1 + i * n + j);
            }
        }
    }
    (constant, mask)
}
pub struct Lattice {
    spaces: Vec<(u16, i64)>,
    n: usize,
}
impl Lattice {
    pub fn new(n: usize) -> Self {
        let size = if n == 4 { 16 } else { 4 };
        let mut spaces = Vec::new();
        for s in (1u32..1 << size).step_by(2) {
            if !s.count_ones().is_power_of_two() {
                continue;
            }
            let inside = |i: u32| s >> i & 1 == 1;
            if (0..size).any(|x| inside(x) && (0..size).any(|y| inside(y) && !inside(x ^ y))) {
                continue;
            }
            let dim = s.count_ones().ilog2() as usize;
            spaces.push((s as u16, [1, -1, 2, -8, 64][dim]));
        }
        assert_eq!(spaces.len(), if n == 4 { 67 } else { 5 });
        Self { spaces, n }
    }
    fn perfect_count(&self, sys: &System) -> u32 {
        let n = self.n;
        let offset = if n == 4 { 0 } else { 2 };
        let mut sum = 0;
        for &(s, weight) in &self.spaces {
            let mut a = sys.clone();
            for x in 1u8..16 {
                if s >> x & 1 == 0 {
                    continue;
                }
                for j in offset..4 {
                    a.equal(expr(n, x << offset, 1 << j), (0, 0));
                }
            }
            sum += weight * a.size(n);
        }
        u32::try_from(sum).unwrap()
    }
    pub fn counts(&self, c: &Chart, f: &Action) -> [u32; 3] {
        let mut a = System::default();
        let n = self.n;
        for &x in axes(n) {
            for &y in axes(n) {
                let (b, t) = expr(n, x, y);
                a.equal(
                    expr(n, f.l[x as usize], f.q[y as usize]),
                    (f.twist * b % 4, t),
                );
            }
        }
        let all = self.perfect_count(&a);
        // Use just a basis of Q[2], including twice the long generator.
        let short: &[u8] = if n == 4 { &[1, 2, 4, 8] } else { &[2, 4, 8] };
        let double = |x: u8| c.li[twice(c.reps[x as usize]) as usize];
        for &x in short {
            for &y in short {
                a.equal(expr(n, double(x), y), expr(n, double(y), x));
            }
        }
        let geometric = self.perfect_count(&a);
        let u = c.li[32];
        if u == 255 {
            return [all, geometric, 0];
        }
        for (&x, &r) in axes(n).iter().zip(&c.q) {
            a.equal(expr(n, u, x), (2 * (r & 1), 0));
        }
        for &l in &c.l {
            a.equal((2 * (l & 1), 0), (0, 0));
        }
        [all, geometric, self.perfect_count(&a)]
    }
}
