const N: usize = 31792;
fn cases() -> Vec<Vec<[usize; 2]>> {
    std::fs::read_to_string("top/support-4.tsv")
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            l.split('\t')
                .nth(2)
                .unwrap()
                .split(';')
                .map(|w| {
                    let mut a = w.split(',').map(|x| x.parse().unwrap());
                    let x = a.next().unwrap();
                    [x, a.next().unwrap_or(x)]
                })
                .collect()
        })
        .collect()
}

type Row = Vec<[usize; 2]>;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
const FIRST: usize = 15504;
const FULL: u32 = (1 << 24) - 1;
struct Model {
    rows: Vec<Row>,
    g: Vec<usize>,
    pure: Vec<usize>,
    halves: [Vec<usize>; 2],
    inside: Vec<bool>,
    singles: Vec<(usize, u32)>,
    edges: Vec<(usize, usize, u32)>,
}
fn model() -> Model {
    let rows = cases();
    let mut g = vec![3; N];
    for l in std::fs::read_to_string("top/pool-4.tsv")
        .unwrap()
        .lines()
        .skip(1)
    {
        let (a, b) = l.split_once('\t').unwrap();
        g[a.parse::<usize>().unwrap()] = b
            .split(',')
            .nth(8)
            .unwrap()
            .parse::<i32>()
            .unwrap()
            .unsigned_abs() as usize;
    }
    assert_eq!(rows.len(), 2137);
    assert_eq!(g.iter().filter(|&&v| v == 0).count(), 8640);
    let mut pure = vec![];
    let mut mixed = vec![];
    let mut count = [0, 0];
    for (i, r) in rows.iter().enumerate() {
        let mut mask = 0;
        for &[x, y] in r {
            assert!(FIRST <= x && x <= y && y < N);
            count[usize::from(x != y)] += 1;
            if x == y {
                mask |= 1 << g[x];
            }
        }
        match mask {
            2 => pure.push(i),
            6 => mixed.push(i),
            _ => {}
        }
    }
    assert_eq!(count, [386926, 356240]);
    assert_eq!((pure.len(), mixed.len()), (24, 12));
    let halves = [mixed[..6].to_vec(), mixed[6..].to_vec()];
    let mut inside = vec![false; N];
    let mut hits = vec![0u32; N];
    let mut joint = BTreeMap::new();
    for (k, &i) in pure.iter().enumerate() {
        for &[x, y] in &rows[i] {
            inside[x] = true;
            inside[y] = true;
            if x == y {
                hits[x] |= 1 << k;
            } else {
                assert_eq!(g[x], g[y]);
                assert!(g[x] != 1);
                *joint.entry((x, y)).or_insert(0u32) |= 1 << k;
            }
        }
    }
    let mut singles = (FIRST..N)
        .filter(|&j| hits[j] != 0)
        .map(|j| (j, hits[j]))
        .collect::<Vec<_>>();
    singles.sort_by_key(|(_, m)| m.count_ones());
    assert_eq!(singles.len(), 418);
    let mut edges = vec![];
    let mut rare = 0;
    for ((x, y), m) in joint {
        assert_eq!(m.count_ones(), 2);
        if g[x] == 0 {
            edges.push((x, y, m));
        } else {
            rare += 1;
        }
    }
    assert_eq!((edges.len(), rare), (1432, 1));
    let mut seen = vec![false; N];
    for part in &halves {
        let mut mask = vec![0u8; N];
        let mut universe = BTreeSet::new();
        for (k, &i) in part.iter().enumerate() {
            for &[x, y] in &rows[i] {
                assert!(!seen[x] && !seen[y] && g[x] > 0 && g[y] > 0);
                universe.extend([x, y]);
                if x == y || inside[y] {
                    mask[x] |= 1 << k;
                }
                if inside[x] {
                    mask[y] |= 1 << k;
                }
            }
        }
        assert_eq!(universe.len(), 398);
        let mut free = 0;
        for j in universe {
            seen[j] = true;
            if inside[j] {
                free |= mask[j];
            }
        }
        // Even after granting the entire pure universe, no one external
        // slot covers this half. The two halves have disjoint external pools.
        assert!(mask.iter().all(|&m| m | free != 63));
    }
    Model {
        rows,
        g,
        pure,
        halves,
        inside,
        singles,
        edges,
    }
}

struct Bank {
    choices: [Vec<Vec<usize>>; 3],
    owner: Vec<usize>,
    usable: Vec<bool>,
}
fn bank(m: &Model, p: u32, size: usize) -> Bank {
    assert!(matches!(size, 3 | 4));
    let mut choices = [vec![], vec![], vec![]];
    let mut used = vec![false; N];
    let mut owner = vec![3; N];
    let a = &m.singles;
    for (i, &(x, u)) in a.iter().enumerate() {
        for (j, &(y, v)) in a[..i].iter().enumerate() {
            // With two or fewer singleton classes even the one nonzero joint
            // edge in the pure family cannot meet all remaining demands.
            assert!((u | v | p).count_ones() + if size == 4 { 2 } else { 0 } < 24);
            if size == 3 {
                assert!((u | p).count_ones() + 2 < 24);
            }
            for (k, &(z, w)) in a[..j].iter().enumerate() {
                let already = u | v | w | p;
                if size == 3 {
                    if already == FULL {
                        choices[2].push(vec![x, y, z]);
                        for s in [x, y, z] {
                            used[s] = true;
                            owner[s] = 2;
                        }
                    }
                    continue;
                }
                assert_ne!(already, FULL, "three pure singletons suffice");
                if already.count_ones() + w.count_ones() < 24 {
                    continue;
                }
                for &(t, h) in &a[..k] {
                    if already | h == FULL {
                        choices[2].push(vec![x, y, z, t]);
                        for s in [x, y, z, t] {
                            used[s] = true;
                            owner[s] = 2;
                        }
                    }
                }
            }
        }
    }
    for (d, part) in m.halves.iter().enumerate() {
        let mut singles = vec![0u8; N];
        let mut both = BTreeMap::new();
        let mut slots = BTreeSet::new();
        let mut free = 0;
        for (k, &i) in part.iter().enumerate() {
            for &[x, y] in &m.rows[i] {
                if m.inside[x] && !used[x] || m.inside[y] && !used[y] {
                    continue;
                }
                match (used[x], used[y]) {
                    (true, true) => free |= 1 << k,
                    (true, false) => {
                        slots.insert(y);
                        singles[y] |= 1 << k;
                    }
                    (false, true) => {
                        slots.insert(x);
                        singles[x] |= 1 << k;
                    }
                    _ => {
                        slots.extend([x, y]);
                        if x == y {
                            singles[x] |= 1 << k;
                        } else {
                            *both.entry([x, y]).or_insert(0u8) |= 1 << k;
                        }
                    }
                }
            }
        }
        for &x in &slots {
            for &y in slots.range(x + 1..) {
                if free | singles[x] | singles[y] | both.get(&[x, y]).copied().unwrap_or(0) == 63 {
                    choices[d].push(vec![x, y]);
                    for s in [x, y] {
                        assert!(!m.inside[s]);
                        used[s] = true;
                        owner[s] = d;
                    }
                }
            }
        }
    }
    Bank {
        choices,
        owner,
        usable: used,
    }
}

// For a partial choice store one extension for every extendible subset.
// Future choices are looked up against the subset, never the witness extension.
type Key = [u16; 4];
type Need = [Key; 3];
type Catalog = std::collections::HashMap<Key, usize>;
fn insert(k: &mut Key, j: usize) -> bool {
    let j = u16::try_from(j).unwrap();
    if k.contains(&j) {
        return true;
    }
    if k[0] != 0 {
        return false;
    }
    k[0] = j;
    k.sort_unstable();
    true
}
fn catalog(opts: &[Vec<usize>]) -> Catalog {
    let mut c = Catalog::new();
    for (i, v) in opts.iter().enumerate() {
        for mask in 0..1 << v.len() {
            let mut k = [0; 4];
            for (p, &j) in v.iter().enumerate() {
                if mask & (1 << p) != 0 {
                    assert!(insert(&mut k, j));
                }
            }
            c.entry(k).or_insert(i);
        }
    }
    c
}
struct Solver<'a> {
    b: &'a Bank,
    c: [Catalog; 3],
    base: Vec<Row>,
    step: Vec<Vec<(usize, usize)>>,
    free: Vec<Vec<usize>>,
}
impl<'a> Solver<'a> {
    fn new(m: &Model, b: &'a Bank) -> Self {
        let c = b.choices.each_ref().map(|v| catalog(v));
        let mut base = vec![vec![]; m.rows.len()];
        let mut step = vec![vec![]; N];
        let mut free = vec![vec![]; N];
        for (i, r) in m.rows.iter().enumerate() {
            for &[x, y] in r {
                if b.usable[x] && b.usable[y] {
                    base[i].push([x, y]);
                } else if m.g[x] == 0 && m.g[y] == 0 {
                    if x == y {
                        free[x].push(i);
                    } else {
                        step[x].push((y, i));
                    }
                } else if m.g[x] == 0 && b.usable[y] {
                    step[x].push((y, i));
                } else if m.g[y] == 0 && b.usable[x] {
                    step[y].push((x, i));
                }
            }
        }
        Self {
            b,
            c,
            base,
            step,
            free,
        }
    }
    fn visit(&self, remaining: &[Row], now: Need, calls: &mut u64) -> Option<Need> {
        *calls += 1;
        let Some((r, tail)) = remaining.split_first() else {
            return Some(now);
        };
        for &[x, y] in r {
            if now[self.b.owner[x]].contains(&(x as u16))
                && now[self.b.owner[y]].contains(&(y as u16))
            {
                return self.visit(tail, now, calls);
            }
        }
        let mut seen = Vec::new();
        'trial: for e in r {
            let mut next = now;
            for &j in e {
                let k = self.b.owner[j];
                if !insert(&mut next[k], j) || !self.c[k].contains_key(&next[k]) {
                    continue 'trial;
                }
            }
            if seen.contains(&next) {
                continue;
            }
            seen.push(next);
            if let Some(v) = self.visit(tail, next, calls) {
                return Some(v);
            }
        }
        None
    }
    fn solve(&self, m: &Model, st: &[usize], calls: &mut u64) -> Option<Vec<usize>> {
        let mut inside = vec![false; N];
        let mut covered = vec![false; self.base.len()];
        for &j in st {
            inside[j] = true;
            for &i in &self.free[j] {
                covered[i] = true;
            }
        }
        let mut extra = vec![vec![]; self.base.len()];
        for &j in st {
            for &(k, i) in &self.step[j] {
                if inside[k] {
                    covered[i] = true;
                } else if self.b.usable[k] {
                    extra[i].push([k, k]);
                }
            }
        }
        let mut remaining = vec![];
        for (i, mut r) in extra.into_iter().enumerate() {
            if !covered[i] {
                r.extend_from_slice(&self.base[i]);
                if r.is_empty() {
                    return None;
                }
                remaining.push(r);
            }
        }
        remaining.sort_by_key(Vec::len);
        let need = self.visit(&remaining, [[0; 4]; 3], calls)?;
        let mut ans = st.to_vec();
        for d in 0..3 {
            ans.extend_from_slice(&self.b.choices[d][self.c[d][&need[d]]]);
        }
        for &j in &ans {
            inside[j] = true;
        }
        assert!(m
            .rows
            .iter()
            .all(|r| r.iter().any(|&[x, y]| inside[x] && inside[y])));
        Some(ans)
    }
}

type Bits = [u64; 34];
fn mark(v: &mut Bits, i: usize) {
    v[i / 64] |= 1 << (i % 64);
}
struct Screen {
    mask: Vec<Bits>,
    gratis: Bits,
    partners: Vec<Vec<(usize, usize)>>,
}
impl Screen {
    fn new(m: &Model, b: &Bank) -> Self {
        let mut mask = vec![[0; 34]; N];
        let mut gratis = [0; 34];
        let mut partners = vec![vec![]; N];
        for i in m.rows.len()..34 * 64 {
            mark(&mut gratis, i);
        }
        for (i, r) in m.rows.iter().enumerate() {
            for &[x, y] in r {
                if b.usable[x] && b.usable[y] {
                    mark(&mut gratis, i);
                    break;
                }
                if m.g[x] == 0 && (x == y || b.usable[y]) {
                    mark(&mut mask[x], i);
                }
                if m.g[y] == 0 && b.usable[x] {
                    mark(&mut mask[y], i);
                }
                if m.g[x] == 0 && m.g[y] == 0 && x != y {
                    partners[x].push((y, i));
                    partners[y].push((x, i));
                }
            }
        }
        Self {
            mask,
            gratis,
            partners,
        }
    }
    fn loss(&self, st: &[usize], inside: &[bool]) -> Vec<(usize, u64)> {
        let mut v = self.gratis;
        for &j in st {
            for (w, &a) in v.iter_mut().zip(&self.mask[j]) {
                *w |= a;
            }
            for &(k, i) in &self.partners[j] {
                if inside[k] {
                    mark(&mut v, i);
                }
            }
        }
        v.into_iter()
            .enumerate()
            .filter_map(|(j, a)| (a != u64::MAX).then_some((j, !a)))
            .collect()
    }
    fn accepts(&self, missing: &[(usize, u64)], new: usize, inside: &[bool]) -> bool {
        if new == 0 {
            return missing.is_empty();
        }
        for &(word, bits) in missing {
            let mut rest = bits & !self.mask[new][word];
            if rest == 0 {
                continue;
            }
            for &(k, i) in &self.partners[new] {
                if i / 64 == word && inside[k] {
                    rest &= !(1 << (i % 64));
                }
            }
            if rest != 0 {
                return false;
            }
        }
        true
    }
}

// Second solver: start with complete options. Pick one complete tuple.
// If it fails on an original row, intersect all three option domains
// with each support of that row in turn. The tested tuple must disappear.
fn direct(m: &Model, bank: &Bank, st: &[usize], calls: &mut u64) -> bool {
    let mut allowed = bank.usable.clone();
    let mut on = vec![false; N];
    for &j in st {
        allowed[j] = true;
        on[j] = true;
    }
    let mut rows = vec![];
    for r in &m.rows {
        if r.iter().any(|&[x, y]| on[x] && on[y]) {
            continue;
        }
        let mut v = vec![];
        for &[x, y] in r {
            if allowed[x] && allowed[y] {
                v.push([x, y]);
            }
        }
        if v.is_empty() {
            return false;
        }
        rows.push(v);
    }
    rows.reverse();
    rows.sort_by_key(Vec::len);
    fn choose(
        rows: &[Row],
        bank: &Bank,
        on: &mut [bool],
        domains: [Vec<usize>; 3],
        calls: &mut u64,
    ) -> bool {
        *calls += 1;
        for d in 0..3 {
            for &j in &bank.choices[d][domains[d][0]] {
                on[j] = true;
            }
        }
        let failed = rows
            .iter()
            .find(|r| !r.iter().any(|&[x, y]| on[x] && on[y]));
        for d in 0..3 {
            for &j in &bank.choices[d][domains[d][0]] {
                on[j] = false;
            }
        }
        let Some(r) = failed else {
            return true;
        };
        for e in r {
            let mut reduced = domains.clone();
            for &j in e {
                if !on[j] {
                    let d = bank.owner[j];
                    reduced[d].retain(|&u| bank.choices[d][u].contains(&j));
                }
            }
            if reduced.iter().any(Vec::is_empty) {
                continue;
            }
            assert!((0..3).any(|d| reduced[d].len() < domains[d].len()));
            if choose(rows, bank, on, reduced, calls) {
                return true;
            }
        }
        false
    }
    let initial = bank
        .choices
        .each_ref()
        .map(|v| (0..v.len()).rev().collect::<Vec<_>>());
    choose(&rows, bank, &mut on, initial, calls)
}

mod many;
mod nine;

fn main() {
    let m = model();
    let mut seeds = vec![];
    let mut ledger=String::from("mask\tfirst_pairs\tsecond_pairs\tquartets\tclasses\tsurvivors\tcatalog_nodes\tdirect_nodes\n");
    for id in 0..11 {
        let st = std::fs::read_to_string(format!("seeds/{id}"))
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse::<usize>().unwrap())
            .filter(|&j| m.g[j] == 0)
            .collect::<Vec<_>>();
        assert_eq!(st.len(), 26);
        assert_eq!(st.iter().collect::<BTreeSet<_>>().len(), 26);
        let twin = std::fs::read_to_string(format!("seeds/{}", id + 11))
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse::<usize>().unwrap())
            .filter(|&j| m.g[j] == 0)
            .collect::<BTreeSet<_>>();
        assert_eq!(twin, st.iter().copied().collect());
        seeds.push(st);
    }
    let mut buckets = BTreeMap::<u32, Vec<(usize, Vec<usize>)>>::new();
    let mut counts = BTreeMap::<(usize, u32), [u64; 3]>::new();
    let mut caches = BTreeMap::new();
    let mut adj = vec![vec![]; N];
    for &(x, y, e) in &m.edges {
        adj[x].push((y, e));
        adj[y].push((x, e));
    }
    let mut inside = vec![false; N];
    for (id, old) in seeds.iter().enumerate() {
        for &j in old {
            inside[j] = true;
        }
        assert!(m.edges.iter().all(|&(x, y, _)| !(inside[x] && inside[y])));
        let newcomers = (FIRST..N)
            .filter(|&j| m.g[j] == 0 && !inside[j])
            .collect::<Vec<_>>();
        assert_eq!(newcomers.len(), 8614);
        for first in 0..26 {
            for second in 0..=first {
                let mut kept = old.clone();
                inside[kept.remove(first)] = false;
                if first != second {
                    inside[kept.remove(second)] = false;
                }
                let mut idx = BTreeMap::new();
                let options = if first == second {
                    &[0][..]
                } else {
                    &newcomers
                };
                for &j in options {
                    let pattern = adj[j]
                        .iter()
                        .filter(|(k, _)| inside[*k])
                        .fold(0u32, |a, &(_, b)| a | b);
                    let counters = counts.entry((id, pattern)).or_default();
                    counters[0] += 1;
                    let screen = caches
                        .entry(pattern)
                        .or_insert_with(|| Screen::new(&m, &bank(&m, pattern, 4)));
                    let uncovered = idx
                        .entry(pattern)
                        .or_insert_with(|| screen.loss(&kept, &inside));
                    if !screen.accepts(uncovered, j, &inside) {
                        continue;
                    }
                    let mut st = kept.clone();
                    if j != 0 {
                        st.push(j);
                    }
                    assert_eq!(st.len(), 25);
                    buckets.entry(pattern).or_default().push((id, st));
                    counters[1] += 1;
                }
                inside[old[first]] = true;
                inside[old[second]] = true;
            }
        }
        for &j in old {
            inside[j] = false;
        }
        assert_eq!(
            counts
                .iter()
                .filter(|((k, _), _)| *k == id)
                .map(|(_, c)| c[0])
                .sum::<u64>(),
            26 + 325 * 8614
        );
    }
    for &p in caches.keys() {
        buckets.entry(p).or_default();
    }
    drop(caches);
    assert_eq!(buckets.len(), 14);
    for (&pattern, items) in &buckets {
        let b = bank(&m, pattern, 4);
        let solver = Solver::new(&m, &b);
        if pattern == 0 {
            for seed in &seeds {
                assert!(solver.solve(&m, seed, &mut 0).is_some());
                assert!(direct(&m, &b, seed, &mut 0));
            }
        }
        let mut nodes = 0;
        let mut direct_nodes = 0;
        for (id, st) in items {
            let calls = &mut counts.get_mut(&(*id, pattern)).unwrap()[2];
            let before = *calls;
            assert!(m.pure.iter().enumerate().all(|(i, &r)| m.rows[r]
                .iter()
                .any(|[x, y]| st.contains(x) && st.contains(y))
                == (pattern & (1 << i) != 0)));
            if let Some(ans) = solver.solve(&m, st, calls) {
                panic!("candidate requires signed replay {ans:?}");
            }
            nodes += *calls - before;
            assert!(!direct(&m, &b, st, &mut direct_nodes));
        }
        let [x, y, z] = b.choices.each_ref().map(Vec::len);
        writeln!(
            ledger,
            "{pattern}\t{x}\t{y}\t{z}\t{}\t{}\t{nodes}\t{direct_nodes}",
            b.usable.iter().filter(|&&u| u).count(),
            items.len()
        )
        .unwrap();
    }
    std::fs::write("masks.tsv", ledger).unwrap();
    let mut out = String::from("seed\tmask\tchecked\tpassed\tnodes\n");
    for ((id, p), [a, b, c]) in counts {
        writeln!(out, "{id}\t{p}\t{a}\t{b}\t{c}").unwrap();
    }
    std::fs::write("totals.tsv", out).unwrap();
    many::run(&m, &seeds);
    nine::run(&m, &seeds);
}
