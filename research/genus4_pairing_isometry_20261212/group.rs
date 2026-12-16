//! Elementary basis changes on the mixed module.
use crate::matrix::*;
use std::collections::{BTreeSet, VecDeque};

// Replace column dst by itself plus factor times column src.
#[derive(Clone, Copy, Debug)]
pub struct Step {
    pub src: usize,
    pub dst: usize,
    pub factor: u8,
}
impl Step {
    pub fn apply(self, t: &Mat) -> Mat {
        let mut out = *t;
        for (i, row) in out.iter_mut().enumerate() {
            row[self.dst] =
                (row[self.dst] + self.factor * row[self.src]) % if i < 3 { 4 } else { 2 };
        }
        out
    }
    pub fn congruence(self, p: &Mat) -> Mat {
        let Self {
            src: i,
            dst: j,
            factor: k,
        } = self;
        let mut q = *p;
        for r in 0..5 {
            let v = (p[r][j] + k * p[r][i]) % 4;
            q[r][j] = v;
            q[j][r] = v;
        }
        q[j][j] = (p[j][j] + 2 * k * p[i][j] + k * k * p[i][i]) % 4;
        q
    }
}
pub fn generators(quartic: bool) -> Vec<Step> {
    let mut steps = Vec::new();
    for src in 0..5 {
        for dst in 0..5 {
            if src < 3 {
                // also includes all nine 2-adic lifts
                steps.push(Step {
                    src,
                    dst,
                    factor: 2,
                });
            }
            if src != dst && (src >= 3 || (dst < 3 && (!quartic || src > dst))) {
                steps.push(Step {
                    src,
                    dst,
                    factor: 1,
                });
            }
        }
    }
    steps
}

// Project onto GL3(F2) x GL2(F2), forgetting the rectangular blocks.
fn project(t: &Mat) -> Mat {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| if (i < 3) == (j < 3) { t[i][j] % 2 } else { 0 })
    })
}
fn projection_size(steps: &[Step]) -> usize {
    let mut known = BTreeSet::from([ID]);
    let mut todo = VecDeque::from([ID]);
    while let Some(t) = todo.pop_front() {
        for &s in steps {
            let u = project(&s.apply(&t));
            if known.insert(u) {
                todo.push_back(u);
            }
        }
    }
    known.len()
}

pub fn audit(steps: &[Step], quartic: bool) -> u64 {
    assert_eq!(steps.len(), if quartic { 26 } else { 29 });
    let mut unique = BTreeSet::new();
    let mut kernel = BTreeSet::new();
    for &s in steps {
        let t = s.apply(&ID);
        assert!(automorphism(&t));
        if quartic {
            assert!(commutes(&t));
        }
        assert!(unique.insert(t));
        if project(&t) == ID {
            kernel.insert((s.src, s.dst));
        }
        // The maps on forms are additive. The 15 coordinate matrices
        // generate the whole symmetric matrix group over Z/4.
        for b in 0..21 {
            let p = decode(1 << b);
            assert_eq!(s.congruence(&p), pull(&p, &t));
        }
    }
    assert_eq!(kernel.len(), 21);
    let size = projection_size(steps);
    assert_eq!(size, if quartic { 8 * 6 } else { 168 * 6 });
    (size as u64) << 21
}
