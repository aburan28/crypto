//! Binary forms use the high bit of each two-bit exponent lane.
//! A vector in Q/2Q is a dense bit mask (unlike a mixed nibble in Q).
use crate::{
    cross,
    points::{axes, Action},
};
pub fn lift(n: usize, v: u8) -> u8 {
    if n == 4 {
        v
    } else {
        (v & 1) | ((v & 6) << 1)
    }
}
pub fn reduce(n: usize, v: u8) -> u8 {
    if n == 4 {
        v
    } else {
        (v & 1) | ((v >> 1) & 6)
    }
}
pub fn entry(n: usize, i: usize, j: usize) -> u32 {
    (2u32 << (2 * (i * n + j))) | (2u32 << (2 * (j * n + i)))
}
pub fn all_forms(n: usize) -> Vec<u32> {
    let mut out = vec![0];
    for i in 0..n {
        for j in i..n {
            let e = entry(n, i, j);
            for k in 0..out.len() {
                out.push(out[k] ^ e);
            }
        }
    }
    out.sort_unstable();
    out
}
pub fn value(d: u32, n: usize, x: u8, y: u8) -> bool {
    cross::value(d, n, lift(n, x), lift(n, y)) == 2
}
pub struct Space {
    pub n: usize,
    pub p: Vec<u8>,
    pub fixed: Vec<u8>,
}
#[derive(Clone, Copy, Debug)]
pub struct Tests {
    pub twisted: Option<u8>,
    pub pair: Option<(u8, u8)>,
}
impl Tests {
    pub fn hit(self) -> bool {
        self.twisted.is_none() && self.pair.is_none()
    }
}
impl Space {
    pub fn new(n: usize, a: &Action) -> Self {
        let p: Vec<_> = (0..1 << n)
            .map(|x| reduce(n, a.q[lift(n, x) as usize]))
            .collect();
        for x in 0..16u8 {
            let v = reduce(n, x);
            assert_eq!(reduce(n, a.q[x as usize]), p[v as usize]);
            assert_eq!(p[p[v as usize] as usize], v);
            for y in 0..1 << n {
                assert_eq!(p[(v ^ y) as usize], p[v as usize] ^ p[y as usize]);
            }
        }
        let fixed = (0..1 << n).filter(|&x| p[x as usize] == x).collect();
        Self { n, p, fixed }
    }
    // Entire decision procedure. No adapted basis, roots, or earlier
    // answers are inputs. Return an explicit failure certificate.
    pub fn test(&self, d: u32) -> Tests {
        let n = self.n;
        let twisted = (0..1 << n).find(|&x| value(d, n, x, self.p[x as usize]));
        let pair = self.fixed.iter().find_map(|&x| {
            self.fixed
                .iter()
                .find(|&&y| value(d, n, x, y))
                .map(|&y| (x, y))
        });
        Tests { twisted, pair }
    }
}
fn extend(span: &mut Vec<u8>, x: u8) {
    assert!(!span.contains(&x));
    for i in 0..span.len() {
        span.push(span[i] ^ x);
    }
}
pub struct Basis {
    pub vectors: Vec<u8>,
    pub swaps: usize,
    // Unordered pairs (i,j) in the adapted basis. The attached word
    // is the corresponding elementary symmetric form in original coordinates.
    paired: Vec<(usize, usize, u32, u32)>,
    single: Vec<u32>,
}
impl Basis {
    pub fn new(space: &Space) -> Self {
        let n = space.n;
        let mut vectors = Vec::new();
        let mut span = vec![0];
        for x in 0..1 << n {
            let px = space.p[x as usize];
            if !span.contains(&(x ^ px)) {
                extend(&mut span, x ^ px);
                vectors.extend([x, px]);
            }
        }
        let swaps = vectors.len() / 2;
        let mut span = vec![0];
        for &x in &vectors {
            extend(&mut span, x);
        }
        for &x in &space.fixed {
            if !span.contains(&x) {
                extend(&mut span, x);
                vectors.push(x);
            }
        }
        assert_eq!(span.len(), 1 << n);
        let dual: Vec<_> = (0..n)
            .map(|i| span.iter().position(|&x| x == 1 << i).unwrap())
            .collect();
        let mate = |i: usize| if i < 2 * swaps { i ^ 1 } else { i };
        let cell = |i: usize, j: usize| {
            let mut word = 0;
            for a in 0..n {
                for b in a..n {
                    let mut bit = (dual[a] >> i) & (dual[b] >> j) & 1;
                    if i != j {
                        bit ^= (dual[a] >> j) & (dual[b] >> i) & 1;
                    }
                    if bit != 0 {
                        word |= entry(n, a, b);
                    }
                }
            }
            word
        };
        let mut single = Vec::new();
        let mut paired = Vec::new();
        for i in 0..n {
            assert_eq!(space.p[vectors[i] as usize], vectors[mate(i)]);
            for j in i..n {
                let (u, v) = (mate(i).min(mate(j)), mate(i).max(mate(j)));
                if (i, j) == (u, v) {
                    single.push(cell(i, j));
                }
                if (i, j) < (u, v) {
                    paired.push((i, j, cell(i, j), cell(u, v)));
                }
            }
        }
        let f = n - 2 * swaps;
        assert_eq!(single.len(), swaps + f * (f + 1) / 2);
        assert_eq!(paired.len(), swaps * (n - swaps));
        Self {
            vectors,
            swaps,
            paired,
            single,
        }
    }
    // In each two-cell orbit fill only its first cell. Verify the
    // resulting norm in the original basis, also rejecting bad inputs.
    pub fn preimage(&self, d: u32) -> Option<u32> {
        let mut s = 0;
        let mut produced = 0;
        let v = &self.vectors;
        for &(i, j, a, b) in &self.paired {
            if value(d, v.len(), v[i], v[j]) {
                s ^= a;
                produced ^= a ^ b;
            }
        }
        (produced == d).then_some(s)
    }
    pub fn hits(&self) -> usize {
        1 << self.paired.len()
    }
    pub fn multiplicity(&self) -> usize {
        1 << self.single.len()
    }
    // Reporting only. The fixed cells parametrize distinct root
    // orbits. Paired sums act within an orbit. Gaussian reduction
    // recovers the least packed word used in #7996.
    pub fn representatives(&self, root: u32) -> Vec<u32> {
        let mut piv = [0; 32];
        for &(_, _, a, b) in &self.paired {
            let mut x = a ^ b;
            while x != 0 {
                let i = x.ilog2() as usize;
                if piv[i] == 0 {
                    piv[i] = x;
                    break;
                }
                x ^= piv[i];
            }
            assert_ne!(x, 0);
        }
        let mut out = vec![root];
        for &e in &self.single {
            for i in 0..out.len() {
                out.push(out[i] ^ e);
            }
        }
        for x in &mut out {
            for &p in piv.iter().rev() {
                *x = (*x).min(*x ^ p);
            }
        }
        out.sort_unstable();
        assert!(out.windows(2).all(|t| t[0] < t[1]));
        out
    }
}
// This operation uses the original group Q, since K may have an odd
// mixed long entry. P is its own inverse at degree two.
pub fn alpha(k: u32, n: usize, p: &Action) -> u32 {
    assert_eq!(p.twist, 1);
    let mut a = 0;
    for (i, &x) in axes(n).iter().enumerate() {
        for (j, &y) in axes(n).iter().enumerate() {
            let v = cross::value(k, n, p.q[x as usize], p.q[y as usize]);
            a |= u32::from(v) << (2 * (n * i + j));
        }
    }
    a
}
