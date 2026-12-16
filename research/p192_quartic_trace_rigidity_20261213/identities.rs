//! Exact polynomial and Pic^0 identity tests. Coefficients in ascending order.
type Poly = Vec<i64>;
type Div = [i64; 4]; // coefficient at O is minus the sum
struct Field(i64);

impl Field {
    fn norm(&self, mut a: Poly) -> Poly {
        for x in &mut a {
            *x = x.rem_euclid(self.0);
        }
        while a.last() == Some(&0) {
            a.pop();
        }
        a
    }
    fn inv(&self, a: i64) -> i64 {
        (1..self.0)
            .find(|b| (a * b).rem_euclid(self.0) == 1)
            .unwrap()
    }
    fn add(&self, a: &[i64], b: &[i64], c: i64) -> Poly {
        let mut v = a.to_vec();
        v.resize(a.len().max(b.len()), 0);
        for (t, u) in v.iter_mut().zip(b) {
            *t += c * u;
        }
        self.norm(v)
    }
    fn pow(&self, a: &[i64], n: usize) -> Poly {
        let mut v = vec![1];
        for _ in 0..n {
            let mut t = vec![0; v.len() + a.len()];
            for (i, x) in a.iter().enumerate() {
                for (j, y) in v.iter().enumerate() {
                    t[i + j] += x * y;
                }
            }
            v = self.norm(t);
        }
        v
    }
    fn rem(&self, mut a: Poly, b: &[i64]) -> Poly {
        let u = self.inv(*b.last().unwrap());
        while a.len() >= b.len() {
            let d = a.len() - b.len();
            let c = a.last().unwrap() * u;
            for (x, y) in a[d..].iter_mut().zip(b) {
                *x -= c * y;
            }
            a = self.norm(a);
        }
        a
    }
    fn gcd(&self, mut a: Poly, mut b: Poly) -> Poly {
        while !b.is_empty() {
            (a, b) = (b.clone(), self.rem(a, &b));
        }
        a
    }
    fn rank(&self, mut m: Vec<Poly>, width: usize) -> usize {
        let mut r = 0;
        for i in 0..width {
            if let Some(j) = (r..m.len()).find(|&j| m[j][i] != 0) {
                m.swap(r, j);
                let u = self.inv(m[r][i]);
                for j in r + 1..m.len() {
                    let c = m[j][i] * u;
                    for k in i..width {
                        m[j][k] = (m[j][k] - c * m[r][k]).rem_euclid(self.0);
                    }
                }
                r += 1;
            }
        }
        r
    }

    // Subtract div((x-a)^q) at each branch to reduce finite coefficients
    // to 0,1,2. Compute the complete L(mO) and impose the remaining jets.
    fn pic_zero(&self, roots: Div, d: Div) -> bool {
        let r = d.map(|v| v.rem_euclid(3));
        let m: i64 = r.iter().sum();
        let mon: Vec<_> = (0..=2)
            .flat_map(|j| (0..=m / 3).map(move |i| (i, j)))
            .filter(|(i, j)| 3 * i + 4 * j <= m)
            .collect();
        let mut mat = vec![];
        for (a, n) in roots.into_iter().zip(r) {
            for t in 0..n {
                mat.push(
                    mon.iter()
                        .map(|&(i, j)| {
                            if j == t {
                                a.pow(i as u32).rem_euclid(self.0)
                            } else {
                                0
                            }
                        })
                        .collect(),
                );
            }
        }
        self.rank(mat, mon.len()) < mon.len()
    }

    // Direct addition on v² = u³+1, including both signs and infinity.
    fn sum(&self, a: Option<(i64, i64)>, b: Option<(i64, i64)>) -> Option<(i64, i64)> {
        let (Some((x, y)), Some((u, v))) = (a, b) else {
            return a.or(b);
        };
        if x == u && (y + v).rem_euclid(self.0) == 0 {
            return None;
        }
        let t = if x == u {
            3 * x * x * self.inv(2 * y)
        } else {
            (v - y) * self.inv(u - x)
        };
        let z = (t * t - x - u).rem_euclid(self.0);
        Some((z, (t * (x - z) - y).rem_euclid(self.0)))
    }
    fn push(&self, roots: Div, d: Div) -> (i64, Option<(i64, i64)>) {
        let mut sum = None;
        let mut signed = 0;
        for (a, n) in roots.into_iter().zip(d) {
            let v = (a * a).rem_euclid(self.0);
            signed += n * if v == 1 {
                1
            } else {
                assert_eq!(v, self.0 - 1);
                -1
            };
            for _ in 0..n.abs() {
                sum = self.sum(sum, Some((0, n.signum() * v)));
            }
        }
        (signed, sum)
    }

    // Common residual represented as (h(x), y-f(x)). Construct it by
    // eliminating y from B, then independently substitute into C, A, B.
    fn pair(&self, k: usize, a: i64, c: i64) -> (Poly, Poly, Div, Div) {
        let branch = self.norm(vec![-a, 1]);
        let quartic = self.norm(vec![-1, 0, 0, 0, 1]);
        let g = self.norm(vec![a * a * a, a * a, a, 1]);
        let i = self.roots().iter().position(|&b| a == b).unwrap();
        let mut top = [0; 4];
        let mut bottom = [0; 4];
        let (h, f) = if k == 0 {
            top[i] = 3;
            (self.add(&quartic, &[1], -c * c * c), vec![c])
        } else {
            let l = 3 - k;
            let h = self.add(&self.pow(&branch, k), &self.pow(&g, l), c * c * c);
            let f = if k == 1 {
                self.add(&[], &g, -c)
            } else {
                self.add(&[], &branch, -self.inv(c))
            };
            assert_eq!(h.len(), 3 * l + 1);
            let aa = self.add(&branch, &self.pow(&f, l), c);
            let bb = self.add(&self.pow(&f, k), &g, c);
            assert!(self.rem(aa, &h).is_empty());
            assert!(self.rem(bb, &h).is_empty());
            // A different elimination, from A in the y chart.
            let x = self.add(&[a], &self.pow(&[0, 1], l), -c);
            let r = self.add(&self.pow(&x, 4), &[1, 0, 0, 1], -1);
            assert_eq!(
                (r.len(), r.iter().position(|&v| v != 0)),
                (4 * l + 1, Some(l))
            );
            bottom[i] = l as i64;
            for (j, b) in self.roots().into_iter().enumerate() {
                let gb = g.iter().rev().fold(0, |v, t| (v * b + t) % self.0);
                if j == i {
                    assert_ne!(gb, 0);
                } else {
                    assert_eq!(gb, 0);
                    top[j] = k as i64;
                }
            }
            (h, f)
        };
        assert!(self
            .rem(self.add(&self.pow(&f, 3), &quartic, -1), &h)
            .is_empty());
        assert_eq!(self.gcd(h.clone(), quartic).len(), 1);
        // Pole weights of the affine terms give the two infinity orders.
        let (degree, t, b) = if k == 0 {
            (8, 1, 4)
        } else {
            (12, 3, 4 * k as i64)
        };
        for (div, o) in [(top, t), (bottom, b)] {
            assert_eq!(div.iter().sum::<i64>() + o + h.len() as i64 - 1, degree);
        }
        let mut damaged = h.clone();
        damaged[0] = (damaged[0] + 1) % self.0;
        assert!(
            !self
                .rem(self.add(&self.pow(&f, 3), &[-1, 0, 0, 0, 1], -1), &damaged)
                .is_empty()
                || (k > 0
                    && !self
                        .rem(self.add(&branch, &self.pow(&f, 3 - k), c), &damaged)
                        .is_empty())
        );
        (h, f, top, bottom)
    }
    fn roots(&self) -> Div {
        let i = (2..self.0).find(|i| (i * i + 1) % self.0 == 0).unwrap();
        [1, self.0 - 1, i, self.0 - i]
    }
}

fn sub(a: Div, b: Div) -> Div {
    std::array::from_fn(|i| a[i] - b[i])
}

#[test]
fn all_branch_classes() {
    for p in [13, 37, 61] {
        let f = Field(p);
        let roots = f.roots();
        let mut zeros = 0;
        for n in 0..81_i64 {
            let d = std::array::from_fn(|i| n / 3_i64.pow(i as u32) % 3);
            let principal = f.pic_zero(roots, d);
            assert_eq!(principal, d.iter().all(|v| *v == d[0]));
            if principal {
                zeros += 1;
                assert_eq!(f.push(roots, d).1, None);
            }
        }
        assert!(!f.pic_zero(roots, [1, -1, 0, 0]));
        assert_eq!(f.push(roots, [1, -1, 0, 0]), (0, None));
        println!("p={p} roots={roots:?} principal={zeros}/81");
    }
}

// An extra boundary case. Both members are smooth plane cubics.
#[test]
fn smooth_pair() {
    for p in [13, 37, 61] {
        let f = Field(p);
        let roots = f.roots();
        // A = u(x)+(x+1)y². Check disjoint, squarefree binary factors.
        let u = f.norm(vec![-1, 1, -1, 1]);
        assert_eq!(f.gcd(u.clone(), vec![1, 1]).len(), 1);
        assert_eq!(f.gcd(u.clone(), f.norm(vec![1, -2, 3])).len(), 1);
        // For 2B in U=X+Z,V=X-Z, the only possible singularities
        // lie on V=0. There the binary cubic has no repeated root.
        assert_eq!(f.gcd(vec![2, 1, 0, 2], vec![1, 0, 6]).len(), 1);
        let mul = |q: &[i64], r: &[i64]| {
            let mut prod = vec![0; q.len() + r.len()];
            for (i, x) in q.iter().enumerate() {
                for (j, y) in r.iter().enumerate() {
                    prod[i + j] += x * y;
                }
            }
            f.norm(prod)
        };
        let h = f.add(&u, &f.pow(&[1, 1], 5), 1);
        let y = f.norm(vec![-1, -2, -1]);
        let quartic = f.norm(vec![-1, 0, 0, 0, 1]);
        assert_eq!(h.len(), 6);
        assert_eq!(f.gcd(h.clone(), quartic.clone()).len(), 1);
        let a = f.add(&u, &mul(&[1, 1], &f.pow(&y, 2)), 1);
        let b = f.add(&f.pow(&y, 3), &mul(&[1, 0, 1], &f.add(&y, &[2, 2], 1)), 1);
        assert_eq!(a, h);
        for q in [b, f.add(&f.pow(&y, 3), &quartic, -1)] {
            assert!(f.rem(q, &h).is_empty());
        }
        // Direct local substitution x=a+y³/(4a³) through order 3.
        let mut d = [0; 4];
        for (i, root) in roots.into_iter().enumerate() {
            let x = vec![root, 0, 0, f.inv(4 * root.pow(3))];
            let xx = f.add(&f.pow(&x, 2), &[1], 1);
            let xp = f.add(&x, &[1], 1);
            let xm = f.add(&x, &[1], -1);
            let aa = f.add(&mul(&xm, &xx), &mul(&xp, &[0, 0, 1]), 1);
            let bb = f.add(&[0, 0, 0, 1], &mul(&xx, &f.add(&[0, 1], &xp, 2)), 1);
            let ord = |q: Poly| q.iter().position(|&n| n != 0).unwrap() as i64;
            let (va, vb) = (ord(aa), ord(bb));
            assert_eq!(va, [2, 0, 2, 2][i]);
            assert_eq!(vb, [0, 1, 3, 3][i]);
            d[i] = vb - va;
        }
        let reflected = [d[1], d[0], d[3], d[2]];
        assert!(f.pic_zero(roots, d) && f.pic_zero(roots, reflected));
        assert_eq!(f.push(roots, d), (-3, None));
        assert_eq!(f.push(roots, sub(d, reflected)), (0, None));
        assert_ne!(d, reflected);
        let changed = f.add(&y, &[1], 1);
        assert!(!f
            .rem(f.add(&f.pow(&changed, 3), &quartic, -1), &h)
            .is_empty());
        println!("p={p} smooth h={h:?} y={y:?} difference={d:?} signed=-3 reflected_difference=0");
    }
}

#[test]
fn matched_pairs() {
    for p in [13, 37, 61] {
        let f = Field(p);
        let roots = f.roots();
        let mut supports: Vec<(Poly, Poly)> = vec![];
        for k in 0..=2 {
            for c in 1..=2 {
                let mut diffs = vec![];
                for (i, a) in roots.into_iter().enumerate() {
                    let (h, y, top, bot) = f.pair(k, a, c);
                    if k > 0 || i == 0 {
                        supports.push((h.clone(), y.clone()));
                    }
                    let d = sub(top, bot);
                    assert!(f.pic_zero(roots, d));
                    let sign = if (i < 2) == (k == 0) { 1 } else { -1 };
                    assert_eq!(f.push(roots, d), (3 * sign, None));
                    let mut bad = d;
                    bad[i] += 1;
                    assert!(!f.pic_zero(roots, bad));
                    assert_ne!(f.push(roots, bad).1, None);
                    println!("p={p} k={k} c={c} a={a} h={h:?} y={y:?} top={top:?} bottom={bot:?} signed={}",3*sign);
                    diffs.push(d);
                }
                for j in [1, 2] {
                    let d = sub(diffs[0], diffs[j]);
                    assert_ne!(d, [0; 4]);
                    assert!(f.pic_zero(roots, d));
                    let (s, t) = f.push(roots, d);
                    assert_eq!((s.abs(), t), (if j == 1 { 0 } else { 6 }, None));
                }
                let altered = sub(diffs[0], diffs[1].map(|x| -x));
                assert_ne!(f.push(roots, altered).0, 0);
            }
        }
        // Peel in simultaneous layers. A point need be exclusive only
        // among the supports that have not yet been certified.
        let mut active = vec![true; supports.len()];
        for layer in 0..supports.len() {
            let mut next = active.clone();
            for (i, (h, y)) in supports.iter().enumerate() {
                if !active[i] {
                    continue;
                }
                let mut rest = h.clone();
                for (j, (g, z)) in supports.iter().enumerate() {
                    if i == j || !active[j] {
                        continue;
                    }
                    let overlap = f.gcd(g.clone(), f.add(y, z, -1));
                    let class = f.gcd(h.clone(), overlap.clone());
                    if layer == 0 && p == 13 && i == 11 && class.len() > 1 {
                        println!("overlap i={i} j={j} gcd={class:?}");
                    }
                    while rest.len() > 1 {
                        let common = f.gcd(rest.clone(), overlap.clone());
                        if common.len() == 1 {
                            break;
                        }
                        let mut q = vec![0; rest.len() - common.len() + 1];
                        while rest.len() >= common.len() {
                            let d = rest.len() - common.len();
                            let t = rest.last().unwrap() * f.inv(*common.last().unwrap()) % p;
                            q[d] = t;
                            for (x, v) in rest[d..].iter_mut().zip(&common) {
                                *x -= t * v;
                            }
                            rest = f.norm(rest);
                        }
                        assert!(rest.is_empty());
                        rest = q;
                    }
                }
                if layer == 0 && p == 13 && i == 11 {
                    assert_eq!(rest.len(), 1);
                }
                if rest.len() > 1 {
                    next[i] = false;
                    println!("p={p} layer={layer} support={i} private={rest:?}");
                }
            }
            assert_ne!(active, next);
            active = next;
            if !active.contains(&true) {
                break;
            }
        }
        assert!(!active.contains(&true));
    }
}
