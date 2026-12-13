//! Two evaluations of every sign orbit. The first uses an integral basis.
//! The second adds values of certified polynomial sections.
use super::*;

pub(super) struct Plan {
    pub sums: Vec<(usize, usize)>,
    pub pairs: Vec<(usize, usize)>,
    pub atoms: Vec<Triple>,
    pub roots: Vec<Option<u64>>,
    inverse: Vec<u64>,
}

// Nodes 0..=20 are O, the ten basis points and their negatives.
fn node(v: Label, index: &mut HashMap<Label, usize>, sums: &mut Vec<(usize, usize)>) -> usize {
    if let Some(&i) = index.get(&v) {
        return i;
    }
    let mut rest = v;
    let i = v.iter().position(|&a| a != 0).unwrap();
    rest[i] -= v[i].signum();
    let a = node(rest, index, sums);
    let b = 1 + i + if v[i] < 0 { 10 } else { 0 };
    let k = 21 + sums.len();
    sums.push((a, b));
    index.insert(v, k);
    k
}

impl Plan {
    pub fn new(g: &Geometry, e: Option<&Extra>, atoms: &[Label], entries: &[Entry]) -> Self {
        let mut index = HashMap::from([([0; 10], 0)]);
        for i in 0..10 {
            let mut v = [0; 10];
            v[i] = 1;
            index.insert(v, i + 1);
            v[i] = -1;
            index.insert(v, 11 + i);
        }
        let mut sums = vec![];
        let pairs = entries
            .iter()
            .map(|entry| {
                let v = integral(&entry.v);
                let (mut left, mut right) = (v, v);
                left[5..].fill(0);
                right[..5].fill(0);
                (
                    node(left, &mut index, &mut sums),
                    node(right, &mut index, &mut sums),
                )
            })
            .collect();
        let f = g.short.f;
        let atoms = atoms
            .iter()
            .map(|v| {
                let samples = (0..f.p)
                    .filter(|&s| !g.short.fibre(s).is_singular())
                    .take(16)
                    .map(|s| (s, label_at(g, e, v, s)))
                    .collect::<Vec<_>>();
                certificate(&g.short, 4, &samples)
            })
            .collect();
        let mut roots = vec![None; f.p as usize];
        for y in 0..=f.p / 2 {
            roots[f.mul(y, y) as usize] = Some(y)
        }
        let inverse = (0..f.p)
            .map(|x| if x == 0 { 0 } else { f.inv(x) })
            .collect();
        Self {
            sums,
            pairs,
            atoms,
            roots,
            inverse,
        }
    }

    // All input primes are <=8191. Products fit u64. The inverse table
    // has been computed by Fermat powering independently of the group law.
    #[inline(always)]
    pub fn add(&self, c: Curve, u: Pt, v: Pt) -> Pt {
        if u.inf {
            return v;
        }
        if v.inf {
            return u;
        }
        let p = c.f.p;
        let (n, d) = if u.x == v.x {
            if u.y != v.y || u.y == 0 {
                return INF;
            }
            (3 * u.x * u.x + c.a, c.f.add(u.y, u.y))
        } else {
            (v.y + p - u.y, c.f.sub(v.x, u.x))
        };
        let slope = n * self.inverse[d as usize] % p;
        let x = (slope * slope + 2 * p - u.x - v.x) % p;
        let y = (slope * (u.x + p - x) + p - u.y) % p;
        Pt { x, y, inf: false }
    }

    pub fn nodes(&self, c: Curve, basis: [Pt; 10]) -> Vec<Pt> {
        let mut pts = Vec::with_capacity(21 + self.sums.len());
        pts.push(INF);
        pts.extend(basis);
        pts.extend(basis.map(|q| c.neg(q)));
        for &(i, j) in &self.sums {
            pts.push(self.add(c, pts[i], pts[j]))
        }
        pts
    }
}

fn at(f: Fp, v: &[u64], s: u64) -> u64 {
    if s == f.p {
        *v.last().unwrap()
    } else {
        eval(f, v, s)
    }
}

pub(super) fn curve(g: &Geometry, s: u64) -> Curve {
    let f = g.short.f;
    Curve {
        f,
        a: at(f, &g.short.a, s),
        b: at(f, &g.short.b, s),
    }
}

pub(super) fn point(f: Fp, p: &Triple, s: u64) -> Pt {
    let z = at(f, &p[2], s);
    if z == 0 {
        return INF;
    }
    let t = if z == 1 { 1 } else { f.inv(z) };
    Pt {
        inf: false,
        x: f.mul(at(f, &p[0], s), f.pow(t, 2)),
        y: f.mul(at(f, &p[1], s), f.pow(t, 3)),
    }
}

pub(super) fn basis(g: &Geometry, e: Option<&Extra>, c: Curve, s: u64) -> ([Pt; 10], bool) {
    let f = c.f;
    let root = |v: &Integral| Pt {
        inf: false,
        x: at(f, &v.0, s),
        y: at(f, &v.1, s),
    };
    let (n, m) = (root(&g.line), root(&g.other));
    let t = c.add(n, m);
    let basis = std::array::from_fn(|i| match i {
        7 => t,
        8 => n,
        9 => e.map_or(INF, |v| point(f, &v.p, s)),
        _ => root(&g.roots[i]),
    });
    for q in basis.into_iter().chain([m, root(&g.roots[7])]) {
        assert!(q.inf || f.mul(q.y, q.y) == c.rhs(q.x));
    }
    // 3T = -2E1 + E2 + ... + E8, including at 3-torsion.
    let sum = g.roots[1..]
        .iter()
        .fold(c.mul(-2, basis[0]), |a, b| c.add(a, root(b)));
    assert_eq!(sum, c.mul(3, t));
    // A repeated root of alpha(s) beta(X) - beta(s) alpha(X).
    let a = at(f, &g.alpha, s);
    let b = at(f, &g.beta, s);
    assert_ne!((a, b), (0, 0));
    let q = std::array::from_fn(|i| f.sub(f.mul(a, g.beta[i]), f.mul(b, g.alpha[i])));
    let branch = discriminant(f, q) == 0;
    assert_eq!(branch, n == m);
    (basis, branch)
}
