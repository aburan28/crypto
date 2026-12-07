//! Exact E40 toy control for the pair-coordinate displacement identities.
//! Exploratory only: the idea and toy sizes were selected before this module.

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy)]
struct Field {
    p: u64,
}

impl Field {
    fn add(self, a: u64, b: u64) -> u64 {
        ((a as u128 + b as u128) % self.p as u128) as u64
    }

    fn sub(self, a: u64, b: u64) -> u64 {
        ((a as u128 + self.p as u128 - b as u128) % self.p as u128) as u64
    }

    fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn pow(self, mut a: u64, mut n: u64) -> u64 {
        let mut out = 1;
        while n > 0 {
            if n & 1 != 0 {
                out = self.mul(out, a);
            }
            a = self.mul(a, a);
            n >>= 1;
        }
        out
    }

    fn inv(self, a: u64) -> u64 {
        assert_ne!(a, 0);
        self.pow(a, self.p - 2)
    }

    fn rhs(self, x: u64) -> u64 {
        self.add(self.sub(self.mul(self.mul(x, x), x), self.mul(3, x)), 40)
    }

    fn lift(self, x: u64) -> Option<Point> {
        let rhs = self.rhs(x);
        if rhs == 0 || self.pow(rhs, (self.p - 1) / 2) != 1 {
            return None;
        }
        assert_eq!(self.p % 4, 3);
        let y = self.pow(rhs, (self.p + 1) / 4);
        assert_eq!(self.mul(y, y), rhs);
        Some(Point::Affine(x, y.min(self.sub(0, y))))
    }

    fn point_add(self, a: Point, b: Point) -> Point {
        match (a, b) {
            (Point::Infinity, other) | (other, Point::Infinity) => other,
            (Point::Affine(x, y), Point::Affine(u, v)) => {
                if x == u && self.add(y, v) == 0 {
                    return Point::Infinity;
                }
                let slope = if x == u {
                    self.mul(
                        self.sub(self.mul(3, self.mul(x, x)), 3),
                        self.inv(self.mul(2, y)),
                    )
                } else {
                    self.mul(self.sub(v, y), self.inv(self.sub(u, x)))
                };
                let z = self.sub(self.sub(self.mul(slope, slope), x), u);
                let w = self.sub(self.mul(slope, self.sub(x, z)), y);
                assert_eq!(self.mul(w, w), self.rhs(z));
                Point::Affine(z, w)
            }
        }
    }
}

fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut factors = Vec::new();
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            factors.push(d);
            while n % d == 0 {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        factors.push(n);
    }
    factors
}

fn primitive_root(f: Field) -> u64 {
    let factors = prime_factors(f.p - 1);
    (2..f.p)
        .find(|&g| factors.iter().all(|&q| f.pow(g, (f.p - 1) / q) != 1))
        .expect("prime field has a generator")
}

fn rank(f: Field, matrix: &[Vec<u64>]) -> usize {
    let mut m = matrix.to_vec();
    let rows = m.len();
    let cols = m[0].len();
    let mut r = 0;
    for c in 0..cols {
        let Some(pivot) = (r..rows).find(|&i| m[i][c] != 0) else {
            continue;
        };
        m.swap(r, pivot);
        let pivot_inv = f.inv(m[r][c]);
        for j in c..cols {
            m[r][j] = f.mul(m[r][j], pivot_inv);
        }
        for i in (r + 1)..rows {
            let scalar = m[i][c];
            if scalar != 0 {
                for j in c..cols {
                    m[i][j] = f.sub(m[i][j], f.mul(scalar, m[r][j]));
                }
            }
        }
        r += 1;
        if r == rows {
            break;
        }
    }
    r
}

#[derive(Debug, Eq, PartialEq)]
struct ResultRow {
    k: u32,
    root_order: u64,
    base_size: usize,
    pair_adds: usize,
    x_rank: usize,
    x_displacement_rank: usize,
    y_rank: usize,
    y_displacement_rank: usize,
    identity_failures: usize,
}

fn run(k: u32, root_order: u64) -> ResultRow {
    let f = Field {
        p: (1_u64 << k) - 1,
    };
    assert_eq!((f.p - 1) % root_order, 0);
    let g = primitive_root(f);
    let zeta = f.pow(g, (f.p - 1) / root_order);
    assert_eq!(f.pow(zeta, root_order), 1);
    assert!(prime_factors(root_order)
        .iter()
        .all(|&q| f.pow(zeta, root_order / q) != 1));

    let mut base = Vec::new();
    let mut x = 1;
    for _ in 0..root_order {
        if let Some(point) = f.lift(x) {
            base.push(point);
        }
        x = f.mul(x, zeta);
    }
    assert_eq!(x, 1);
    let b = base.len();
    let mut x_matrix = vec![vec![0; b]; b];
    let mut x_displacement = x_matrix.clone();
    let mut y_matrix = x_matrix.clone();
    let mut y_displacement = x_matrix.clone();
    let mut failures = 0;

    for i in 0..b {
        let Point::Affine(u, y) = base[i] else {
            unreachable!()
        };
        for j in 0..b {
            let Point::Affine(v, w) = base[j] else {
                unreachable!()
            };
            let Point::Affine(sum_x, sum_y) = f.point_add(base[i], base[j]) else {
                panic!("unexpected infinity in plus matrix")
            };
            x_matrix[i][j] = sum_x;
            y_matrix[i][j] = sum_y;
            let delta = f.sub(v, u);
            x_displacement[i][j] = f.mul(f.mul(delta, delta), sum_x);
            y_displacement[i][j] = f.mul(f.mul(f.mul(delta, delta), delta), sum_y);

            // Four outer products: (u²−3)v + u(v²−3) + 80 − 2yw.
            let predicted_x = f.sub(
                f.add(
                    f.add(
                        f.mul(f.sub(f.mul(u, u), 3), v),
                        f.mul(u, f.sub(f.mul(v, v), 3)),
                    ),
                    80,
                ),
                f.mul(2, f.mul(y, w)),
            );
            if x_displacement[i][j] != predicted_x {
                failures += 1;
            }

            // With A(t)=t³−9t+160 and C(t)=3(t²−1):
            // (v−u)³ y(P_i+P_j)=y A(v)−w A(u)+u y C(v)−v w C(u).
            let cubic_a = |t| f.add(f.sub(f.mul(f.mul(t, t), t), f.mul(9, t)), 160);
            let quad_c = |t| f.mul(3, f.sub(f.mul(t, t), 1));
            let predicted_y = f.sub(
                f.add(
                    f.sub(f.mul(y, cubic_a(v)), f.mul(w, cubic_a(u))),
                    f.mul(f.mul(u, y), quad_c(v)),
                ),
                f.mul(f.mul(v, w), quad_c(u)),
            );
            if y_displacement[i][j] != predicted_y {
                failures += 1;
            }
        }
    }

    ResultRow {
        k,
        root_order,
        base_size: b,
        pair_adds: b * b,
        x_rank: rank(f, &x_matrix),
        x_displacement_rank: rank(f, &x_displacement),
        y_rank: rank(f, &y_matrix),
        y_displacement_rank: rank(f, &y_displacement),
        identity_failures: failures,
    }
}

fn main() {
    println!("k\tn\tB\tpair_adds\tx_rank\tx_disp_rank\ty_rank\ty_disp_rank\tidentity_failures");
    for (k, n) in [(17, 102), (19, 171), (31, 231)] {
        let r = run(k, n);
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.k,
            r.root_order,
            r.base_size,
            r.pair_adds,
            r.x_rank,
            r.x_displacement_rank,
            r.y_rank,
            r.y_displacement_rank,
            r.identity_failures
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expected_toy_ranks() {
        for (k, n, b) in [(17, 102, 54), (19, 171, 79), (31, 231, 98)] {
            let r = run(k, n);
            assert_eq!(r.base_size, b);
            assert_eq!(r.pair_adds, b * b);
            assert_eq!(r.x_rank, b);
            assert_eq!(r.y_rank, b);
            assert_eq!(r.x_displacement_rank, 4);
            assert_eq!(r.y_displacement_rank, 4);
            assert_eq!(r.identity_failures, 0);
        }
    }
}
