//! A second group law and a basis recovered from the signed atom catalog.
use super::{add, label, nums, tsv, Letters, V};
pub type Pt = (i64, i64);
pub const O: Pt = (-1, -1);
pub struct Field {
    pub p: i64,
    inv: Vec<i64>,
}
impl Field {
    pub fn new(p: i64) -> Self {
        let mut inv = vec![0; p as usize];
        inv[1] = 1;
        for i in 2..p {
            inv[i as usize] = p - p / i * inv[(p % i) as usize] % p
        }
        Self { p, inv }
    }
    pub fn neg(&self, (x, y): Pt) -> Pt {
        if x < 0 || y == 0 {
            (x, y)
        } else {
            (x, self.p - y)
        }
    }
    pub fn value(&self, s: i64, t: &Triple) -> Pt {
        let p = self.p;
        let eval = |c: &Vec<i32>| {
            if s == p {
                i64::from(*c.last().unwrap())
            } else {
                c.iter()
                    .rev()
                    .fold(0i64, |z, &b| (z * s + i64::from(b)) % p)
            }
        };
        let z = eval(&t[2]);
        if z == 0 {
            return O;
        }
        let r = self.inv[z as usize];
        (eval(&t[0]) * r * r % p, eval(&t[1]) * r * r * r % p)
    }
    pub fn coefficient(&self, u: &[Pt]) -> i64 {
        let p = self.p;
        let (x, y) = u[1];
        assert!(x >= 0);
        let &(t, w) = u.iter().find(|&&(t, _)| t >= 0 && t != x).unwrap();
        let b = |x: i64, y: i64| (y * y - x * x * x).rem_euclid(p);
        ((b(t, w) - b(x, y)) * self.inv[(t - x).rem_euclid(p) as usize]).rem_euclid(p)
    }
    #[inline]
    pub fn plus(&self, a: i64, q: Pt, r: Pt) -> Pt {
        if q == O {
            return r;
        }
        if r == O {
            return q;
        }
        let p = self.p;
        let (x, y) = q;
        let (t, w) = r;
        let (n, d) = if x == t {
            if y != w || y == 0 {
                return O;
            }
            (3 * x * x + a, 2 * y % p)
        } else {
            (w - y, (t - x).rem_euclid(p))
        };
        let l = (n * self.inv[d as usize]).rem_euclid(p);
        let u = (l * l - x - t).rem_euclid(p);
        (u, (l * (x - u) - y).rem_euclid(p))
    }
}
type Triple = [Vec<i32>; 3];
pub struct Model {
    pub f: Field,
    atom: Vec<Triple>,
    idx: [usize; 9],
}
impl Model {
    pub fn new(dir: &str, id: usize, a: &Letters) -> Self {
        let f = Field::new(match id {
            4 | 8 => 8191,
            5 => 1021,
            7 => 4093,
            _ => unreachable!(),
        });
        let mut atom = vec![Triple::default(); 1001];
        let mut seen = std::collections::HashSet::new();
        for line in tsv(dir, "catalog", id).lines().skip(1) {
            let r = line.split('\t').collect::<Vec<_>>();
            let j = r[0].parse::<i32>().unwrap();
            assert!(j > 0 && seen.insert(j));
            let (v, h) = a[&j];
            assert_eq!(label(r[4]), v);
            assert_eq!(r[1], h.to_string());
            assert_eq!(r[2], super::height(v).to_string());
            if h == 0 {
                atom[j as usize] = std::array::from_fn(|i| nums(r[5 + i]))
            } else {
                let w = nums(r[3]);
                assert!(w.len() == 2 && w.iter().all(|j| a[j].1 == 0));
                assert_eq!(v, add(a[&w[0]].0, a[&w[1]].0));
            }
        }
        assert_eq!(seen.len(), a.keys().filter(|&&x| x > 0).count());
        // E1..E7, M=T-N and N, with S in slot 1000 on fixture 7.
        let idx = std::array::from_fn(|i| {
            let mut v = [0; 10];
            match i {
                0..=6 => v[i] = 3,
                7 => v = [-2, 1, 1, 1, 1, 1, 1, 1, -1, 0],
                8 => v[8] = 1,
                _ => unreachable!(),
            }
            *a.iter().find(|(_, x)| x.0 == v).unwrap().0 as usize
        });
        Self { f, atom, idx }
    }
    pub fn fibre(&self, s: i64) -> Fibre<'_> {
        let mut points = [O; 1002];
        for (i, row) in self.atom.iter().enumerate() {
            if !row[0].is_empty() {
                points[i] = self.f.value(s, row)
            }
        }
        points[1001] = self.f.neg(points[1000]);
        let a = self.f.coefficient(&points);
        let mut basis = [O; 10];
        for (i, &j) in self.idx.iter().enumerate() {
            basis[i] = points[j]
        }
        basis[7] = self.f.plus(a, basis[7], basis[8]);
        basis[9] = points[1000];
        Fibre {
            f: &self.f,
            a,
            points,
            basis,
        }
    }
}
pub struct Fibre<'a> {
    f: &'a Field,
    a: i64,
    points: [Pt; 1002],
    basis: [Pt; 10],
}
impl Fibre<'_> {
    pub fn word(&self, w: &[usize]) -> Pt {
        w.iter()
            .fold(O, |x, &i| self.f.plus(self.a, x, self.points[i]))
    }
    pub fn at(&self, mut v: V) -> Pt {
        for i in 0..7 {
            let x = v[i] - if i == 0 { -2 * v[7] } else { v[7] };
            assert_eq!(x % 3, 0);
            v[i] = x / 3
        }
        let mut ans = O;
        for (&n, &b) in v.iter().zip(&self.basis) {
            let q = if n < 0 { self.f.neg(b) } else { b };
            for _ in 0..n.abs() {
                ans = self.f.plus(self.a, ans, q)
            }
        }
        ans
    }
}
