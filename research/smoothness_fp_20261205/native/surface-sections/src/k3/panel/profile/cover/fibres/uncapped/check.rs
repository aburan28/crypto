//! Two independent lower bounds: ambient height shells and pair sums.
use super::*;

pub struct Pairs {
    set: HashSet<Label>,
    atoms: Vec<Label>,
    pub probes: usize,
}
impl Pairs {
    pub fn new(lat: &Lattice) -> Self {
        let atoms = lat.through(4); // includes padding by zero
        let set = atoms
            .iter()
            .flat_map(|a| atoms.iter().map(move |b| plus(a, b)))
            .collect();
        Self {
            set,
            atoms,
            probes: 0,
        }
    }
    // Rule out length less than l for this residual by a different split.
    pub fn lower(&mut self, mut v: Label, l: usize) {
        v[9] = 0;
        let diff = |a: &Label| std::array::from_fn(|j| v[j] - a[j]);
        match l {
            0 => (),
            1 => assert_ne!(v, [0; 10]),
            2 => assert!(!self.atoms.contains(&v)),
            3 => {
                self.probes += 1;
                assert!(!self.set.contains(&v))
            }
            4 => {
                self.probes += self.atoms.len();
                assert!(self.atoms.iter().all(|a| !self.set.contains(&diff(a))))
            }
            5 => {
                self.probes += self.set.len();
                assert!(self.set.iter().all(|a| !self.set.contains(&diff(a))))
            }
            _ => panic!("extend independent word certificate"),
        }
    }
}

pub fn ambient(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    lat: &Lattice,
    targets: &[(u64, Vec<Item>)],
    floor: i32,
) {
    let Some(h) = targets
        .iter()
        .flat_map(|(_, a)| a.iter().map(|x| x.h))
        .max()
    else {
        return;
    };
    let mut entries: Vec<_> = lat
        .through(h)
        .into_iter()
        .filter(|v| *v > [0; 10])
        .filter_map(|v| {
            let h = lat.height(&v);
            (h > floor).then(|| Entry {
                v,
                h: h as u8,
                extra: 0,
                word: vec![],
            })
        })
        .collect();
    entries.sort_unstable_by_key(|v| v.h);
    let plan = evaluate::Plan::new(g, e, &[], &entries);
    let mut adds = 0usize;
    let mut compared = 0;
    for (s, items) in targets {
        let c = evaluate::curve(g, *s);
        let (basis, _) = evaluate::basis(g, e, c, *s);
        let max = items.iter().map(|x| x.h).max().unwrap();
        let mut index = vec![None; c.f.p as usize];
        let mut found = vec![vec![]; items.len()];
        for (i, item) in items.iter().enumerate() {
            assert!(index[item.q.x as usize].replace(i).is_none());
        }
        let end = entries.partition_point(|v| i32::from(v.h) <= max);
        let pairs = &plan.pairs[..end];
        let cut = pairs.iter().map(|&(a, b)| a.max(b)).max().unwrap().max(20) - 20;
        let mut pts = Vec::with_capacity(21 + cut);
        pts.push(INF);
        pts.extend(basis);
        pts.extend(basis.map(|q| c.neg(q)));
        for &(a, b) in &plan.sums[..cut] {
            pts.push(plan.add(c, pts[a], pts[b]))
        }
        adds += cut + end;
        for (entry, &(a, b)) in entries.iter().zip(pairs) {
            let q = plan.add(c, pts[a], pts[b]);
            if q.inf {
                continue;
            }
            if let Some(i) = index[q.x as usize] {
                let item = &items[i];
                assert!(i32::from(entry.h) >= item.h);
                if i32::from(entry.h) == item.h {
                    if q == item.q {
                        found[i].push(entry.v)
                    }
                    if c.neg(q) == item.q {
                        found[i].push(entry.v.map(|x| -x))
                    }
                }
            }
        }
        for (a, item) in found.iter_mut().zip(items) {
            a.sort_unstable();
            assert_eq!(*a, item.ties);
            compared += a.len();
        }
    }
    println!(
        "AMBIENT {id} cap={h} positive_above={} additions={adds} tied_labels={compared}",
        entries.len()
    );
}
