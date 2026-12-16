//! Complete exchanges of three old classes for two new ones, starting
//! from the component of the first signed completion in the previous study.
use std::collections::{HashMap, HashSet};
use std::fs::read_to_string;
const FIRST: usize = 15504;
const END: usize = 31792;
const ROWS: usize = 2137;
const SIZE: usize = 34;
type State = [u16; SIZE];
type Pair = [u16; 2];
type ClassSet = [u64; 5];

struct Supports {
    singleton: Vec<Vec<u16>>,
    joint: Vec<Vec<Pair>>,
    incident: Vec<Vec<(usize, u16)>>,
}
impl Supports {
    fn read() -> Self {
        let mut singleton = vec![vec![]; ROWS];
        let mut joint = vec![vec![]; ROWS];
        let mut incident = vec![vec![]; END];
        let data = read_to_string("top/support-4.tsv").unwrap();
        assert_eq!(data.lines().count(), ROWS + 1);
        for (i, line) in data.lines().skip(1).enumerate() {
            let mut f = line.split('\t');
            assert_eq!(f.next().unwrap().parse::<usize>().unwrap(), i + 1);
            for item in f.nth(1).unwrap().split(';') {
                let mut ids = item.split(',').map(|s| s.parse::<u16>().unwrap());
                let x = ids.next().unwrap();
                let y = ids.next().unwrap_or(x);
                assert!(
                    ids.next().is_none() && x <= y && x as usize >= FIRST && (y as usize) < END
                );
                incident[x as usize].push((i, y));
                if x == y {
                    singleton[i].push(x);
                } else {
                    joint[i].push([x, y]);
                    incident[y as usize].push((i, x));
                }
            }
        }
        assert_eq!(singleton.iter().map(Vec::len).sum::<usize>(), 386926);
        assert_eq!(joint.iter().map(Vec::len).sum::<usize>(), 356240);
        Self {
            singleton,
            joint,
            incident,
        }
    }
}

// Removing one selected class loses precisely the rows whose intersection
// of realized supports contains it. Surviving partners of unused classes
// are needed only on these lost rows.
#[derive(PartialEq, Eq, Hash)]
struct Profile {
    removed: u16,
    rows: Vec<usize>,
    partners: Vec<u16>,
}
struct Options {
    one: Vec<u16>,
    two: Vec<Pair>,
    joint_only: usize,
}
#[derive(Default)]
struct Workspace {
    bits: Vec<u64>,
    rows: Vec<u64>,
    touched: Vec<u16>,
    edges: HashMap<Pair, u64>,
    groups: HashMap<u64, Vec<u16>>,
}
impl Workspace {
    fn new() -> Self {
        Self {
            bits: vec![0; END],
            rows: vec![0; ROWS],
            ..Self::default()
        }
    }
    fn add(&mut self, j: u16, b: u64) {
        let slot = &mut self.bits[j as usize];
        if *slot == 0 {
            self.touched.push(j);
        }
        *slot |= b;
    }
    fn price(&mut self, s: &Supports, p: &Profile) -> Options {
        assert!((1..64).contains(&p.rows.len()));
        let all = (1u64 << p.rows.len()) - 1;
        for (k, &i) in p.rows.iter().enumerate() {
            let bit = 1u64 << k;
            self.rows[i] = bit;
            for &j in &s.singleton[i] {
                if j != p.removed {
                    self.add(j, bit);
                }
            }
            for &e in &s.joint[i] {
                if !e.contains(&p.removed) {
                    *self.edges.entry(e).or_default() |= bit;
                }
            }
        }
        for &j in &p.partners {
            for &(i, y) in &s.incident[j as usize] {
                let bit = self.rows[i];
                if bit != 0 && y != p.removed {
                    self.add(y, bit);
                }
            }
        }
        for &i in &p.rows {
            self.rows[i] = 0;
        }
        let mut one = vec![];
        let mut two = vec![];
        for j in self.touched.drain(..) {
            let b = self.bits[j as usize];
            if b == all {
                one.push(j);
            } else {
                self.groups.entry(b).or_default().push(j);
            }
        }
        // Any pair using a genuinely joint contribution occurs as an
        // edge of a lost row. Include endpoints with no individual hits.
        for ([x, y], joint) in self.edges.drain() {
            let union = self.bits[x as usize] | self.bits[y as usize];
            if union != all && union | joint == all {
                two.push([x, y]);
            }
        }
        let joint_only = two.len();
        // Otherwise both new classes contribute nonempty proper masks.
        // Enumerate distinct masks once and expand the Cartesian product.
        for (&a, u) in &self.groups {
            for (&b, v) in &self.groups {
                if a < b && a | b == all {
                    for &x in u {
                        for &y in v {
                            two.push([x.min(y), x.max(y)]);
                        }
                    }
                }
            }
        }
        for j in one.iter().chain(self.groups.values().flatten()) {
            self.bits[*j as usize] = 0;
        }
        self.groups.clear();
        one.sort_unstable();
        Options {
            one,
            two,
            joint_only,
        }
    }
}

fn add_bit(set: &mut ClassSet, k: usize) {
    set[k / 64] |= 1 << (k % 64);
}
fn triangle(mut p: ClassSet, graph: &[ClassSet]) -> bool {
    // Pop one vertex, then look for an edge between two of its
    // remaining neighbors. The graph has no self edges.
    for i in 0..5 {
        while p[i] != 0 {
            let r = i * 64 + p[i].trailing_zeros() as usize;
            p[i] &= p[i] - 1;
            let mut b: ClassSet = std::array::from_fn(|k| p[k] & graph[r][k]);
            for j in i..5 {
                while b[j] != 0 {
                    let s = j * 64 + b[j].trailing_zeros() as usize;
                    b[j] &= b[j] - 1;
                    if (j..5).any(|k| b[k] & graph[s][k] != 0) {
                        return true;
                    }
                }
            }
        }
    }
    false
}
fn seed(i: usize) -> State {
    let data = read_to_string(format!("repaired-{i}/witness")).unwrap();
    let mut a: State = data
        .split_whitespace()
        .map(|j| j.parse().unwrap())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    a.sort_unstable();
    assert!(a.windows(2).all(|w| w[0] < w[1]));
    a
}
// A separate endpoint scan for the pairs reaching the last filter.
// This uses neither mask groups nor the stored two-class lists.
fn audit(s: &Supports, cache: &HashMap<Profile, u32>, survivors: &[Pair], labels: &[u64]) {
    let mut tag = vec![0u64; ROWS];
    for (p, &id) in cache {
        for (k, &i) in p.rows.iter().enumerate() {
            tag[i] = 1 << k;
        }
        let all = (1u64 << p.rows.len()) - 1;
        let mut out = 0u64;
        for (bit, &[x, y]) in survivors.iter().enumerate() {
            if p.removed == x || p.removed == y {
                continue;
            }
            let mut joint = 0;
            let mut own = [0u64; 2];
            for (a, &new) in [x, y].iter().enumerate() {
                for &(i, other) in &s.incident[new as usize] {
                    if tag[i] == 0 {
                        continue;
                    }
                    if other == new || p.partners.binary_search(&other).is_ok() {
                        own[a] |= tag[i];
                    }
                    if new == x && other == y {
                        joint |= tag[i];
                    }
                }
            }
            if own[0] != all && own[1] != all && own[0] | own[1] | joint == all {
                out |= 1 << bit;
            }
        }
        assert_eq!(out, labels[id as usize]);
        for &i in &p.rows {
            tag[i] = 0;
        }
    }
    println!("AUDIT endpoint_tests={}", cache.len() * survivors.len());
}

fn main() {
    let s = Supports::read();
    let mut workspace = Workspace::new();
    let mut queue = vec![seed(0)];
    let mut seen = HashSet::from([queue[0]]);
    let mut configs = vec![];
    let mut cache = HashMap::<Profile, u32>::new();
    let mut options = Vec::<Options>::new();
    let mut signature = vec![0u64; END];
    let mut critical = vec![!0u64; ROWS];
    let mut active = vec![vec![]; ROWS];
    let mut privs = vec![vec![]; SIZE];
    let mut ranks = vec![usize::MAX; END];
    let mut graph = Vec::<ClassSet>::new();
    let mut cursor = 0;
    let mut swaps = 0u64;
    let mut max_rows = 0;
    while cursor < queue.len() {
        let state = queue[cursor];
        cursor += 1;
        critical.fill(!0);
        for v in &mut active {
            v.clear();
        }
        for v in &mut privs {
            v.clear();
        }
        let mut tags = [0u64; 5];
        for (p, &j) in state.iter().enumerate() {
            let index = j as usize;
            signature[index] = 1 << p;
            if ranks[index] == usize::MAX {
                ranks[index] = graph.len();
                graph.push([0; 5]);
            }
            add_bit(&mut tags, ranks[index]);
        }
        for (p, &j) in state.iter().enumerate() {
            let r = ranks[j as usize];
            for k in 0..5 {
                graph[r][k] |= tags[k];
            }
            graph[r][r / 64] &= !(1 << (r % 64));
            for &(i, k) in &s.incident[j as usize] {
                let mask = signature[k as usize];
                if mask != 0 {
                    critical[i] &= (1 << p) | mask;
                } else {
                    active[i].push(j);
                }
            }
        }
        for (i, &row) in critical.iter().enumerate() {
            assert_ne!(row, !0, "invalid vertex");
            let mut bits = row;
            while bits != 0 {
                privs[bits.trailing_zeros() as usize].push(i);
                bits &= bits - 1;
            }
        }
        let mut ids = [0u32; SIZE];
        for (p, &j) in state.iter().enumerate() {
            let rows = &privs[p];
            assert!(!rows.is_empty(), "removable class");
            max_rows = max_rows.max(rows.len());
            let mut partners = vec![];
            for &i in rows {
                for &k in &active[i] {
                    if k != j {
                        partners.push(k);
                    }
                }
            }
            partners.sort_unstable();
            partners.dedup();
            let key = Profile {
                removed: j,
                rows: rows.clone(),
                partners,
            };
            let id = *cache.entry(key).or_insert_with_key(|profile| {
                let idx = u32::try_from(options.len()).unwrap();
                options.push(workspace.price(&s, profile));
                idx
            });
            ids[p] = id;
            for &x in &options[id as usize].one {
                assert_eq!(signature[x as usize], 0);
                let mut next = state;
                next[p] = x;
                next.sort_unstable();
                swaps += 1;
                if seen.insert(next) {
                    queue.push(next);
                }
            }
        }
        configs.push(ids);
        for &j in &state {
            signature[j as usize] = 0;
        }
    }
    assert!((0..4).all(|i| seen.contains(&seed(i))));
    assert_eq!((cursor, swaps, graph.len()), (1002144, 67773216, 300));
    println!(
        "COMPONENT vertices={cursor} directed_swaps={swaps} deletion_tests={} classes={}",
        cursor * SIZE,
        graph.len()
    );
    drop(seen);
    drop(queue);
    let mut pairs = HashMap::<Pair, ClassSet>::new();
    let mut singles = 0;
    let mut joint = 0;
    let mut total = 0;
    for (profile, &idx) in &cache {
        let a = &options[idx as usize];
        singles += a.one.len();
        joint += a.joint_only;
        total += a.two.len();
        for &pair in &a.two {
            add_bit(
                pairs.entry(pair).or_default(),
                ranks[profile.removed as usize],
            );
        }
    }
    println!("PROFILES distinct={} max_rows={max_rows} single_options={singles} pair_options={total} joint_only={joint} distinct_pairs={}",cache.len(),pairs.len());
    let mut survivors = pairs
        .into_iter()
        .filter_map(|(t, p)| triangle(p, &graph).then_some(t))
        .collect::<Vec<_>>();
    survivors.sort_unstable();
    assert!(survivors.len() <= 64);
    let index = survivors
        .iter()
        .enumerate()
        .map(|(i, t)| (*t, 1u64 << i))
        .collect::<HashMap<_, _>>();
    let labels = options
        .iter()
        .map(|a| {
            a.two
                .iter()
                .fold(0u64, |v, t| v | index.get(t).copied().unwrap_or(0))
        })
        .collect::<Vec<_>>();
    audit(&s, &cache, &survivors, &labels);
    let mut counts = vec![[0usize; 3]; survivors.len()];
    let mut highest = 0;
    let mut hits = 0u64;
    for ids in &configs {
        let mut once = 0u64;
        let mut twice = 0u64;
        for &id in ids {
            let b = labels[id as usize];
            assert_eq!(
                twice & b,
                0,
                "possible simultaneous repair needs exact residual check"
            );
            twice |= once & b;
            once |= b;
        }
        highest = highest.max(if twice != 0 {
            2
        } else if once != 0 {
            1
        } else {
            0
        });
        hits += once.count_ones() as u64 + twice.count_ones() as u64;
        while once != 0 {
            let i = once.trailing_zeros() as usize;
            counts[i][1 + ((twice >> i) & 1) as usize] += 1;
            once &= once - 1;
        }
    }
    println!(
        "FILTER survivors={} hits={hits} max_deletions={highest} triples=0",
        survivors.len()
    );
    let mut out = String::from("x\ty\tnone\tone\ttwo\n");
    for ([x, y], c) in survivors.into_iter().zip(counts) {
        out += &format!("{x}\t{y}\t{}\t{}\t{}\n", cursor - c[1] - c[2], c[1], c[2]);
    }
    std::fs::write("pairs.tsv", out).unwrap();
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn across_words() {
        let mut g = vec![[0u64; 5]; 300];
        let mut p = [0u64; 5];
        for i in [1, 64, 299] {
            add_bit(&mut p, i);
        }
        for (i, j) in [(1, 64), (64, 299)] {
            add_bit(&mut g[i], j);
            add_bit(&mut g[j], i);
        }
        assert!(!triangle(p, &g));
        add_bit(&mut g[1], 299);
        add_bit(&mut g[299], 1);
        assert!(triangle(p, &g));
        p[1] = 0;
        assert!(!triangle(p, &g));
    }
    #[test]
    fn joint_without_individual_hits() {
        let s = Supports {
            singleton: vec![vec![1], vec![1]],
            joint: vec![vec![[2, 3]], vec![[2, 3]]],
            incident: vec![vec![]; 4],
        };
        let p = Profile {
            removed: 1,
            rows: vec![0, 1],
            partners: vec![],
        };
        let a = Workspace::new().price(&s, &p);
        assert_eq!(a.joint_only, 1);
        assert_eq!(a.two, [[2, 3]]);
        assert!(a.one.is_empty());
    }
    #[test]
    fn option_sets_match_direct_additions() {
        // Remove class 1. Classes 2 and 3 survive. Other letters are new.
        let mut w = Workspace::new();
        let mut seed = 191u64;
        let mut pick = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % 8 == 0
        };
        for count in 1..=7 {
            for _ in 0..100 {
                let mut s = Supports {
                    singleton: vec![vec![1]; count],
                    joint: vec![vec![]; count],
                    incident: vec![vec![]; 11],
                };
                for i in 0..count {
                    s.joint[i].push([1, 2]);
                    s.incident[2].push((i, 1));
                    for y in 4..=10 {
                        if pick() {
                            s.singleton[i].push(y);
                        }
                        for x in 2..y {
                            if pick() {
                                s.joint[i].push([x, y]);
                                s.incident[x as usize].push((i, y));
                                s.incident[y as usize].push((i, x));
                            }
                        }
                    }
                }
                let p = Profile {
                    removed: 1,
                    rows: (0..count).collect(),
                    partners: vec![2, 3],
                };
                let mut a = w.price(&s, &p);
                let covers = |j, k| {
                    let member = |x| x == 2 || x == 3 || x == j || x == k;
                    (0..count).all(|i| {
                        s.singleton[i].iter().copied().any(member)
                            || s.joint[i].iter().any(|&[x, y]| member(x) && member(y))
                    })
                };
                let direct = (4..=10).filter(|&x| covers(x, x)).collect::<Vec<_>>();
                assert_eq!(a.one, direct);
                let mut pairs = vec![];
                for x in 4..=10 {
                    for y in x + 1..=10 {
                        if !direct.contains(&x) && !direct.contains(&y) && covers(x, y) {
                            pairs.push([x, y]);
                        }
                    }
                }
                a.two.sort_unstable();
                assert_eq!(a.two, pairs);
            }
        }
    }
}
