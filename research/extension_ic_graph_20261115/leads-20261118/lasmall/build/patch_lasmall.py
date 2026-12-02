"""lasmall: the randomized Lanczos rank check without folding the random column weights into the matrix.

Active only with LASMALL=1. Two changes, both exact over F_l (every field value computed is the same):
1. The normal operator C A^T D A C is applied as C (A^T (D (A (C v))))): the column weights C scale the
   vector (n products per side) and the matrix entries, which are small integers (on t0000, +-1 for 99% of
   the nonzeros), act by |k| modular additions or subtractions. An entry with |k| > SMALL is still applied
   by one product and one addition. Before, every nonzero was premultiplied by its column weight and cost
   one product and one addition per side.
2. The Lanczos beta numerator (B w_i).(B w_{i-1}) equals w_i.(B w_i), the diagonal already computed (B
   symmetric, w_i B-orthogonal to w_{i-1} and w_{i-2}), so its dot product (n products, n additions) is
   not recomputed.
Usage: python3 -I patch_lasmall.py <mini23 dir>
"""
import sys

path = sys.argv[1] + "/src/run50/jv_sparse_kernel.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


sub(
    "pub fn randomized_lanczos(",
    '''/// lasmall: entries with `|k| <= SMALL` act by `|k|` modular additions.
const SMALL: u64 = 3;
#[derive(Clone, Copy)]
enum Coef {
    /// `+k` (`true`) or `−k` (`false`) for a small `k`.
    Small(bool, u64),
    Big(Fixed),
}
/// lasmall: the same operator as [`Normal`] with the column weights kept apart.
struct SmallNormal {
    rows: Vec<Vec<(usize, Coef)>>,
    weights: Vec<Fixed>,
    columns_w: Vec<Fixed>,
    columns: usize,
    nonzeros: usize,
    small_adds: usize,
    big: usize,
}
impl SmallNormal {
    #[inline]
    fn acc(acc: u64, coef: Coef, v: u64, l: u64) -> u64 {
        match coef {
            Coef::Small(plus, k) => {
                let mut a = acc;
                for _ in 0..k {
                    a = if plus { add_raw(a, v, l) } else { sub_raw(a, v, l) };
                }
                a
            }
            Coef::Big(f) => add_raw(acc, f.raw(v, l), l),
        }
    }
    fn transpose(&self, v: &[u64], c: &mut Arithmetic) -> Vec<u64> {
        let mut out = vec![0; self.columns];
        for (row, &v) in self.rows.iter().zip(v) {
            for &(j, a) in row {
                out[j] = Self::acc(out[j], a, v, c.l);
            }
        }
        for (o, f) in out.iter_mut().zip(&self.columns_w) {
            *o = f.raw(*o, c.l);
        }
        c.batch(
            self.big + self.columns,
            self.small_adds + self.big,
            self.columns + 4 * self.nonzeros + 4 * self.columns,
        );
        out
    }
    fn apply(&self, v: &[u64], c: &mut Arithmetic) -> Vec<u64> {
        let u: Vec<u64> = v.iter().zip(&self.columns_w).map(|(&x, f)| f.raw(x, c.l)).collect();
        let mut tmp = vec![0; self.rows.len()];
        for (i, row) in self.rows.iter().enumerate() {
            for &(j, a) in row {
                tmp[i] = Self::acc(tmp[i], a, u[j], c.l);
            }
            tmp[i] = self.weights[i].raw(tmp[i], c.l);
        }
        c.batch(
            self.columns + self.big + self.rows.len(),
            self.small_adds + self.big,
            4 * self.columns + 5 * self.rows.len() + 4 * self.nonzeros,
        );
        self.transpose(&tmp, c)
    }
}
enum Op {
    N(Normal),
    S(SmallNormal),
}
impl Op {
    fn transpose(&self, v: &[u64], c: &mut Arithmetic) -> Vec<u64> {
        match self {
            Op::N(o) => o.transpose(v, c),
            Op::S(o) => o.transpose(v, c),
        }
    }
    fn apply(&self, v: &[u64], c: &mut Arithmetic) -> Vec<u64> {
        match self {
            Op::N(o) => o.apply(v, c),
            Op::S(o) => o.apply(v, c),
        }
    }
}

pub fn randomized_lanczos(''',
)

sub(
    '''        let mut rows = Vec::new();
        let mut weighted_rhs = Vec::new();
        for (i, row) in matrix.rows.iter().enumerate() {
            let mut r = Vec::new();
            let mut rhs = 0;
            for &(j, a) in row {
                c.words(2);
                if j == n {
                    rhs = c.sub(0, a);
                } else {
                    let a = c.mul(a, cw[j]);
                    r.push((j, Fixed::new(a, &mut c)));
                }
            }
            weighted_rhs.push(weights[i].mul(rhs, &mut c));
            rows.push(r);
        }
        let nonzeros = rows.iter().map(Vec::len).sum();
        let op = Normal {
            rows,
            weights,
            columns: n,
            nonzeros,
        };''',
    '''        let lasmall = std::env::var("LASMALL").as_deref() == Ok("1");
        let mut rows = Vec::new();
        let mut srows = Vec::new();
        let mut weighted_rhs = Vec::new();
        let (mut small_adds, mut big) = (0usize, 0usize);
        for (i, row) in matrix.rows.iter().enumerate() {
            let mut r = Vec::new();
            let mut sr = Vec::new();
            let mut rhs = 0;
            for &(j, a) in row {
                c.words(2);
                if j == n {
                    rhs = c.sub(0, a);
                } else if lasmall {
                    // the entry's class (small k or neither): two compares
                    c.words(2);
                    if a <= SMALL {
                        sr.push((j, Coef::Small(true, a)));
                        small_adds += a as usize;
                    } else if matrix.modulus - a <= SMALL {
                        sr.push((j, Coef::Small(false, matrix.modulus - a)));
                        small_adds += (matrix.modulus - a) as usize;
                    } else {
                        sr.push((j, Coef::Big(Fixed::new(a, &mut c))));
                        big += 1;
                    }
                } else {
                    let a = c.mul(a, cw[j]);
                    r.push((j, Fixed::new(a, &mut c)));
                }
            }
            weighted_rhs.push(weights[i].mul(rhs, &mut c));
            rows.push(r);
            srows.push(sr);
        }
        let op = if lasmall {
            let nonzeros = srows.iter().map(Vec::len).sum();
            let columns_w = cw.iter().map(|&w| Fixed::new(w, &mut c)).collect();
            Op::S(SmallNormal {
                rows: srows,
                weights,
                columns_w,
                columns: n,
                nonzeros,
                small_adds,
                big,
            })
        } else {
            let nonzeros = rows.iter().map(Vec::len).sum();
            Op::N(Normal {
                rows,
                weights,
                columns: n,
                nonzeros,
            })
        };''',
)

sub(
    '''            let beta = if i == 0 {
                0
            } else {
                let beta0 = c.dot(&image, &prev_image);
                c.mul(beta0, prev_inverse)
            };''',
    '''            let beta = if i == 0 {
                0
            } else if lasmall {
                // (B w_i)·(B w_{i−1}) = w_i·B w_i = d (B-orthogonality of the Lanczos basis)
                c.mul(d, prev_inverse)
            } else {
                let beta0 = c.dot(&image, &prev_image);
                c.mul(beta0, prev_inverse)
            };''',
)
open(path, "w").write(s)
print("lasmall patch applied")
