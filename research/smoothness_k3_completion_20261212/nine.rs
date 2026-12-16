use super::*;

// Complete the case of 24 fixed zeros and nine nonzero slots.
struct Bound {
    owner: Vec<usize>,
    hits: Vec<usize>,
    minimum: Vec<usize>,
    halves: [Catalog; 2],
    cap: [usize; 4],
    usable: Vec<bool>,
}
fn nine(m: &Model, extra: usize, sizes: &mut [usize; 2]) -> Bound {
    let mut cap = [2, 2, 4, 0];
    cap[extra] += 1;
    let mut hits = vec![0usize; N];
    let mut masks = vec![];
    let mut pure = vec![];

    for &i in &m.pure {
        let mask = m.rows[i]
            .iter()
            .filter(|e| e[0] == e[1])
            .map(|e| e[0])
            .collect::<Vec<_>>();
        if !pure.contains(&mask) {
            let b = 1 << pure.len();
            for &x in &mask {
                hits[x] |= b;
            }
            pure.push(mask);
        }
    }
    assert_eq!(pure.len(), 12);
    let mut minimum = vec![99; 1 << 12];
    minimum[0] = 0;
    for &(x, _) in &m.singles {
        masks.push(hits[x]);
    }
    masks.sort();
    masks.dedup();
    for t in 1..1 << 12 {
        for &a in &masks {
            minimum[t] = minimum[t].min(1 + minimum[t & !a]);
        }
    }
    assert_eq!(minimum[4095], 4);
    let mut owner = vec![3; N];
    let mut usable = vec![false; N];
    for &(x, _) in &m.singles {
        owner[x] = 2;
        usable[x] = minimum[4095 & !hits[x]] < cap[2];
    }
    let mut halves = [Catalog::new(), Catalog::new()];
    for (d, h) in m.halves.iter().enumerate() {
        for &i in h {
            for &j in m.rows[i].iter().flatten() {
                if !m.inside[j] {
                    owner[j] = d;
                }
            }
        }
        let mut links = vec![0u8; N];
        let mut pairs = BTreeMap::new();
        let mut free = 0u8;
        for (k, &i) in h.iter().enumerate() {
            for &[x, y] in &m.rows[i] {
                if m.inside[x] {
                    if !usable[x] && owner[x] == 2 {
                        continue;
                    }
                }
                if m.inside[y] {
                    if !usable[y] && owner[y] == 2 {
                        continue;
                    }
                }
                if m.inside[x] && m.inside[y] {
                    free |= 1 << k;
                } else if m.inside[x] {
                    links[y] |= 1 << k;
                } else if m.inside[y] || x == y {
                    links[x] |= 1 << k;
                } else {
                    *pairs.entry([x, y]).or_insert(0u8) |= 1 << k;
                }
            }
        }
        let v = (FIRST..N).filter(|&j| owner[j] == d).collect::<Vec<_>>();
        let mut edges = vec![vec![0u8; v.len()]; v.len()];
        for (i, &x) in v.iter().enumerate() {
            for (j, &y) in v.iter().enumerate().skip(i + 1) {
                edges[i][j] = *pairs.get(&[x, y]).unwrap_or(&0);
            }
        }
        let mut ts = vec![];
        for (i, &x) in v.iter().enumerate() {
            for (j, &y) in v.iter().enumerate().skip(i + 1) {
                let u = free | links[x] | links[y] | edges[i][j];
                if cap[d] == 2 {
                    if u == 63 {
                        ts.push(vec![x, y]);
                    }
                } else {
                    for (k, &z) in v.iter().enumerate().skip(j + 1) {
                        if u | links[z] | edges[i][k] | edges[j][k] == 63 {
                            ts.push(vec![x, y, z]);
                        }
                    }
                }
            }
        }
        for &x in ts.iter().flatten() {
            usable[x] = true;
        }
        sizes[d] = ts.len();
        halves[d] = catalog(&ts);
    }
    for j in FIRST..N {
        if owner[j] == 3 && m.g[j] != 0 {
            usable[j] = cap[3] == 1;
        }
    }
    Bound {
        owner,
        hits,
        minimum,
        halves,
        cap,
        usable,
    }
}
#[derive(Clone, Copy, Default, Eq, PartialEq)]
struct State {
    slots: [usize; 9],
    n: usize,
    counts: [usize; 4],
    pair: [Key; 2],
    cover: usize,
}
impl State {
    fn add(mut self, e: &[usize; 2], b: &Bound) -> Option<Self> {
        for &x in e {
            if self.slots[..self.n].contains(&x) {
                continue;
            }
            let t = b.owner[x];
            self.counts[t] += 1;
            if self.counts[t] > b.cap[t] {
                return None;
            }
            if t < 2 {
                if !insert(&mut self.pair[t], x) || !b.halves[t].contains_key(&self.pair[t]) {
                    return None;
                }
            } else if t == 2 {
                self.cover |= b.hits[x];
                if b.minimum[4095 & !self.cover] + self.counts[2] > b.cap[2] {
                    return None;
                }
            }
            self.slots[self.n] = x;
            self.n += 1;
        }
        Some(self)
    }
}
fn explore(rows: &[Row], st: State, b: &Bound, calls: &mut u64) -> Option<State> {
    *calls += 1;
    let mut best = vec![];
    let mut ready = false;
    'next: for r in rows {
        let mut list = vec![];
        for e in r {
            if let Some(v) = st.add(e, b) {
                if v.n == st.n {
                    continue 'next;
                }
                if !list.contains(&v) {
                    list.push(v);
                }
                if ready && list.len() >= best.len() {
                    continue 'next;
                }
            }
        }
        if list.is_empty() {
            return None;
        }
        best = list;
        ready = true;
        if best.len() == 1 {
            break;
        }
    }
    if !ready {
        return Some(st);
    }
    for t in best {
        if let Some(v) = explore(rows, t, b, calls) {
            return Some(v);
        }
    }
    None
}

pub(super) fn run(m: &Model, seeds: &[Vec<usize>]) {
    let mut log = String::from("extra\tseed\tleft\tright\tpassed\tnodes\n");
    // With 24 seed zeros there is no pure zero edge. Three singleton
    // slots and even the rare edge hit at most 20 + 2 rows (many.rs).
    // Four pure singles and two external classes per half leave one slot.
    for extra in [3, 2, 0, 1] {
        let mut sizes = [0; 2];
        let b = nine(m, extra, &mut sizes);
        let ss = Bank {
            choices: [vec![], vec![], vec![]],
            owner: b.owner.clone(),
            usable: b.usable.clone(),
        };
        let fast = Solver::new(m, &ss);
        for (id, st) in seeds.iter().enumerate() {
            let mut calls = 0;
            let mut pass = 0;
            for i in 0..26 {
                for j in 0..=i {
                    if i == j && i != 0 {
                        continue;
                    }
                    // Retain a full seed once as a positive control at each capacity.
                    let mut z = st.clone();
                    if i != j {
                        z.remove(i);
                        z.remove(j);
                    }

                    let mut on = vec![false; N];
                    let mut covered = vec![false; 2137];
                    for &x in &z {
                        on[x] = true;
                        for &i in &fast.free[x] {
                            covered[i] = true;
                        }
                    }
                    let mut ex = vec![vec![]; 2137];
                    for &x in &z {
                        for &(y, i) in &fast.step[x] {
                            if on[y] {
                                covered[i] = true;
                            } else if b.usable[y] {
                                ex[i].push([y, y]);
                            }
                        }
                    }
                    let mut rows = vec![];
                    let mut fail = false;
                    for (k, mut opts) in ex.into_iter().enumerate() {
                        if !covered[k] {
                            opts.extend_from_slice(&fast.base[k]);
                            if opts.is_empty() {
                                fail = true;
                                break;
                            }
                            rows.push(opts);
                        }
                    }

                    if i == j {
                        assert!(!fail);
                        rows.sort_by_key(Vec::len);
                        let v = explore(&rows, State::default(), &b, &mut 0).unwrap();
                        for &x in &v.slots[..v.n] {
                            on[x] = true;
                        }
                        assert!(m
                            .rows
                            .iter()
                            .all(|r| r.iter().any(|&[x, y]| on[x] && on[y])));
                        continue;
                    }
                    if fail {
                        continue;
                    }
                    pass += 1;
                    rows.sort_by_key(Vec::len);
                    if let Some(v) = explore(&rows, State::default(), &b, &mut calls) {
                        panic!(
                            "candidate for signed replay {extra} {id} {i} {j} {:?}",
                            v.slots
                        );
                    }
                }
            }
            writeln!(
                log,
                "{extra}\t{id}\t{}\t{}\t{pass}\t{calls}",
                sizes[0], sizes[1]
            )
            .unwrap();
        }
    }
    std::fs::write("nine.tsv", log).unwrap();
}
