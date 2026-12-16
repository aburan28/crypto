//! Check the recursive schedule in sparse.md with a direct evaluation
//! kernel. This exercises the dependency order, not the fast bit bound.
use super::{BTreeMap, Dense, Field, Point, Poly};

type Samples = Vec<(Point, u64)>;
type Group = (Point, Vec<(u64, u64)>);

struct Batch {
    field: Field,
    axis: usize,
    // Each group activates once. Each coefficient is sampled at all
    // groups long enough for that coefficient to be constrained.
    activate: Vec<Vec<Group>>,
    samples: Vec<Samples>,
}

impl Batch {
    fn solve(&mut self, lo: usize, hi: usize) -> Dense {
        let f = self.field;
        if hi == lo + 1 {
            for (s, values) in std::mem::take(&mut self.activate[lo]) {
                for (j, c) in f.line(&values).into_iter().enumerate() {
                    self.samples[j].push((s, c));
                }
            }
            let data = std::mem::take(&mut self.samples[lo]);
            let mut g = fit(f, data, self.axis + 1);
            for (e, _) in &mut g {
                e[self.axis] = lo as u32;
            }
            return g;
        }
        let mid = lo + (hi - lo) / 2;
        let mut high = self.solve(mid, hi);
        for (s, values) in self.activate[lo..mid].iter_mut().flatten() {
            for (u, v) in values {
                let mut pt = *s;
                pt[self.axis] = *u;
                let mut value = 0;
                for &(mut ex, c) in &high {
                    if c == 0 {
                        continue;
                    }
                    ex[self.axis] -= mid as u32;
                    let term = (self.axis..3).fold(c, |t, i| f.mul(t, f.pow(pt[i], ex[i])));
                    value = (value + term) % f.0;
                }
                *v = f.sub(*v, f.mul(f.pow(*u, mid as u32), value));
            }
        }
        high.extend(self.solve(lo, mid));
        high
    }
}

fn fit(field: Field, data: Samples, axis: usize) -> Dense {
    if axis == 2 {
        return field.interpolate(data, axis);
    }
    let mut groups = BTreeMap::<Point, Vec<(u64, u64)>>::new();
    for (mut pt, v) in data {
        let u = pt[axis];
        pt[axis] = 0;
        groups.entry(pt).or_default().push((u, v));
    }
    let height = groups.values().map(Vec::len).max().unwrap();
    let mut activate = vec![Vec::new(); height];
    for (s, values) in groups {
        activate[values.len() - 1].push((s, values));
    }
    Batch {
        field,
        axis,
        activate,
        samples: vec![Vec::new(); height],
    }
    .solve(0, height)
}

pub fn check(points: &[Point], p: u64, basis: &[Poly]) {
    if points.is_empty() {
        return;
    }
    let f = Field(p);
    for g in basis {
        let lead = &g[0].0;
        let samples = points
            .iter()
            .map(|&pt| {
                let v = (0..3).fold(1, |v, i| f.mul(v, f.pow(pt[i], lead[i])));
                (pt, v)
            })
            .collect();
        let terms = fit(f, samples, 0);
        assert_eq!(terms.len(), points.len());
        let tail: Poly = terms
            .into_iter()
            .filter(|(_, c)| *c != 0)
            .map(|(e, c)| (e.to_vec(), p - c))
            .collect();
        assert_eq!(
            tail,
            g[1..],
            "batched interpolation disagrees with reduced tail"
        );
    }
}
