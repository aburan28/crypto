//! Independent integer-basis ellipsoid enumeration. No thirds in specialization.
use super::*;

type Matrix = [[i64; 10]; 10];

struct Audit {
    // At level i, G_i/d_i is the Schur complement after eliminating slots < i.
    forms: Vec<(Matrix, i64)>,
    points: [Pt; 10],
    curve: Curve,
    cap: i64,
    nodes: usize,
    adds: usize,
    leaves: usize,
    best: Minima,
}
impl Audit {
    fn visit(&mut self, i: usize, coeff: &mut Label, point: Pt) {
        let (ref form, den) = self.forms[i];
        let diag = form[i][i];
        let mut linear = 0;
        let mut constant = 0;
        for j in i + 1..self.forms.len() {
            linear += form[i][j] * i64::from(coeff[j]);
            for k in i + 1..self.forms.len() {
                constant += form[j][k] * i64::from(coeff[j]) * i64::from(coeff[k]);
            }
        }
        let delta = linear * linear + diag * (self.cap * den - constant);
        if delta < 0 {
            return;
        }
        let root = delta.isqrt();
        let lo = -(root + linear).div_euclid(diag);
        let hi = (root - linear).div_euclid(diag);
        if lo > hi {
            return;
        }
        let mut q = self.curve.add(point, self.curve.mul(lo, self.points[i]));
        self.adds +=
            1 + (lo.unsigned_abs().count_ones() + 64 - lo.unsigned_abs().leading_zeros()) as usize;
        for x in lo..=hi {
            self.nodes += 1;
            coeff[i] = i32::try_from(x).unwrap();
            if i == 0 {
                self.leaves += 1;
                let height = i32::try_from(diag * x * x + 2 * linear * x + constant).unwrap();
                let mut v = *coeff;
                for j in 0..8 {
                    v[j] = if j == 7 { 0 } else { 3 * coeff[j] }
                        + if j == 0 { -2 * coeff[7] } else { coeff[7] };
                }
                let slot = self.best.entry(q).or_insert((height, vec![]));
                if height < slot.0 {
                    slot.0 = height;
                    slot.1.clear();
                }
                if height == slot.0 {
                    slot.1.push(v);
                }
            } else {
                self.visit(i - 1, coeff, q);
            }
            if x < hi {
                q = self.curve.add(q, self.points[i]);
                self.adds += 1;
            }
        }
    }
}

pub(super) fn check(
    g: &Geometry,
    extra: Option<&Extra>,
    cap: i32,
    answers: &mut Minima,
    expected: usize,
) {
    // E_1,...,E_7,T=N+N',N and optionally S. Direct intersections.
    let curve = g.short.fibre(0);
    let f = curve.f;
    let n = if extra.is_some() { 10 } else { 9 };
    let mut gram = [[0i64; 10]; 10];
    let mut points = [INF; 10];
    let n0 = value(f, &g.line, 0);
    let np = value(f, &g.other, 0);
    points[7] = curve.add(n0, np);
    points[8] = n0;
    gram[7][7] = 8;
    gram[8][8] = 4;
    gram[8][7] = 4;
    for i in 0..7 {
        points[i] = value(f, &g.roots[i], 0);
        gram[i][..i].fill(2);
        gram[i][i] = 4;
        gram[8][i] = i64::from(pairing(f, &g.line, &g.roots[i]));
        gram[7][i] = gram[8][i] + i64::from(pairing(f, &g.other, &g.roots[i]));
    }
    if let Some(e) = extra {
        points[9] = affine(f, &e.p, 0);
        for i in 0..7 {
            gram[9][i] = i64::from(integral_pair(f, &e.p, &g.roots[i]));
        }
        gram[9][9] = 4 + 2 * (e.p[2].len() as i64 - 1);
        gram[9][8] = i64::from(integral_pair(f, &e.p, &g.line));
        gram[9][7] = gram[9][8] + i64::from(integral_pair(f, &e.p, &g.other));
    }
    for i in 0..n {
        for j in 0..i {
            gram[j][i] = gram[i][j];
        }
    }
    let mut forms = vec![];
    let mut den = 1;
    for i in 0..n {
        forms.push((gram, den));
        let diag = gram[i][i];
        assert!(diag > 0);
        for j in i + 1..n {
            for k in i + 1..n {
                let v = diag * gram[j][k] - gram[i][k] * gram[j][i];
                assert_eq!(v % den, 0);
                gram[j][k] = v / den;
            }
        }
        den = diag;
    }
    let mut audit = Audit {
        forms,
        points,
        curve,
        cap: cap.into(),
        nodes: 0,
        adds: 0,
        leaves: 0,
        best: HashMap::new(),
    };
    audit.visit(n - 1, &mut [0; 10], INF);
    assert_eq!(audit.leaves, expected);
    assert_eq!(answers.len(), audit.best.len());
    for (q, (h, v)) in answers {
        let (check, mut labels) = audit.best.remove(q).unwrap();
        assert_eq!(*h, check);
        labels.sort_unstable();
        v.sort_unstable();
        assert_eq!(*v, labels);
    }
    println!(
        "AUDIT det={den} nodes={} leaves={} additions={}",
        audit.nodes, audit.leaves, audit.adds
    );
}
