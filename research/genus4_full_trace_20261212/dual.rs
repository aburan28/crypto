//! Enumerate the rational Jacobian from closed curve points and push
//! their generators to E0 directly. No pullback table enters this step.
use crate::{elliptic::*, field::*, jacobian::*, model::*};
use std::collections::BTreeMap;
pub type Reverse = BTreeMap<Class, Point>;

// Adjoin a generator to a subgroup whose elements already have labels.
// Every closing edge must agree with the existing label.
pub fn extend<A: Clone + Ord, V: Clone + Eq + std::fmt::Debug>(
    table: &mut BTreeMap<A, V>,
    step: impl Fn(&A, &V) -> (A, V),
) {
    let mut queue: Vec<_> = table.keys().cloned().collect();
    let mut cursor = 0;
    while cursor < queue.len() {
        let x = &queue[cursor];
        let (y, q) = step(x, &table[x]);
        if let Some(z) = table.get(&y) {
            assert_eq!(*z, q)
        } else {
            queue.push(y.clone());
            table.insert(y, q);
            assert!(table.len() <= ORDER);
        }
        cursor += 1;
    }
}

fn orbit(m: &Model, p: Pair, d: usize) -> Option<(Class, Point)> {
    let (mut j, mut e) = (Class::zero(), None);
    let mut q = p;
    for _ in 0..d {
        let b = m.ordinary_image(q)?;
        // f0(W)=O, so this push of [q-W] is b.
        e = add(&m.e, e, Some(b));
        j = j.add(&move_point(q, W, &m.h), &m.h);
        q = conjugate(q)
    }
    assert_eq!(p, q);
    assert_eq!(j.sigma(), j);
    Some((j, e))
}

pub fn enumerate(m: &Model, roots: &[Vec<K>]) -> Reverse {
    let mut table = Reverse::from([(Class::zero(), None)]);
    let mut generators = vec![];
    'all: for d in [1usize, 2, 4] {
        for v in K::all() {
            if v.pow(P.pow(d as u32)) != v {
                continue;
            }
            for &y in &roots[m.r.eval(v).0 as usize] {
                let p = (v, y);
                let mut q = conjugate(p);
                let mut len = 1;
                while q != p {
                    len += 1;
                    q = conjugate(q)
                }
                if len != d {
                    continue;
                }
                let Some((g, b)) = orbit(m, p, d) else {
                    continue;
                };
                if let Some(z) = table.get(&g) {
                    assert_eq!(*z, b);
                    continue;
                }
                extend(&mut table, |x, p| (x.add(&g, &m.h), add(&m.e, *p, b)));
                println!(
                    "dual seed={} degree={d} class={} push={} span={}",
                    packed(Some(p)),
                    g.word(),
                    packed(b),
                    table.len()
                );
                generators.push((g, b));
                if table.len() == ORDER {
                    break 'all;
                }
            }
        }
    }
    assert_eq!(table.len(), ORDER, "curve point orbits did not span J");
    // Check every edge for the final graph, including later cosets.
    for (x, p) in &table {
        for (g, b) in &generators {
            assert_eq!(table[&x.add(g, &m.h)], add(&m.e, *p, *b))
        }
    }
    println!(
        "dual generators={} checked edges={}",
        generators.len(),
        generators.len() * ORDER
    );
    table
}
