//! Original trace and dual coordinates and actions, pinned to #7974.
//! A point is one byte. A subgroup or quotient coordinate is a nibble.
use std::collections::BTreeMap;
pub const BASIS: [u8; 5] = [1, 4, 16, 64, 128];
pub fn unpack(x: u8) -> [u8; 5] {
    [x & 3, x >> 2 & 3, x >> 4 & 3, x >> 6 & 1, x >> 7]
}
pub fn add(x: u8, y: u8) -> u8 {
    x ^ y ^ ((x & y & 0x15) << 1)
}
pub fn twice(x: u8) -> u8 {
    add(x, x)
}
pub fn hex(s: &str) -> u8 {
    u8::from_str_radix(s, 16).unwrap()
}
fn id(s: &str) -> u16 {
    u16::from_str_radix(s, 16).unwrap()
}
pub fn bytes(v: &[u8]) -> String {
    v.iter()
        .map(|x| format!("{x:02x}"))
        .collect::<Vec<_>>()
        .join(" ")
}
pub struct Table {
    pub ids: [u16; 256],
    pub f: [u8; 256],
}
impl Table {
    fn new(s: &str) -> Self {
        let mut ids = [0; 256];
        let mut next = [0; 256];
        let mut by_id = BTreeMap::new();
        for row in s.lines().skip(1) {
            let a: Vec<_> = row.split('\t').collect();
            let x = hex(a[6]);
            ids[x as usize] = id(a[0]);
            next[x as usize] = id(a[2]);
            assert_eq!(by_id.insert(id(a[0]), x), None);
        }
        assert_eq!(by_id.len(), 256);
        let f = next.map(|k| by_id[&k]);
        for x in 0..=255u8 {
            assert_eq!(by_id[&ids[x as usize]], x);
            for y in BASIS {
                assert_eq!(f[add(x, y) as usize], add(f[x as usize], f[y as usize]));
            }
            assert_eq!(power(&f, x, 8), x);
        }
        Self { ids, f }
    }
    pub fn names(&self, g: &[u8]) -> String {
        g.iter()
            .map(|&x| format!("{:04x}", self.ids[x as usize]))
            .collect::<Vec<_>>()
            .join(" ")
    }
}
pub fn power(f: &[u8; 256], mut x: u8, d: usize) -> u8 {
    for _ in 0..d {
        x = f[x as usize];
    }
    x
}
pub struct Data {
    pub tr: Table,
    pub du: Table,
    pub phi: [u8; 256],
}
impl Data {
    pub fn load() -> Self {
        let tr = Table::new(include_str!("fixtures/trace.tsv"));
        let du = Table::new(include_str!("fixtures/dual.tsv"));
        let mut phi = [0; 256];
        let mut seen = [false; 256];
        let mut hits = seen;
        for row in include_str!("fixtures/matching.tsv").lines().skip(1) {
            let a: Vec<_> = row.split('\t').collect();
            let (x, y) = (hex(a[2]) as usize, hex(a[3]) as usize);
            assert!(!seen[x] && !hits[y]);
            seen[x] = true;
            hits[y] = true;
            phi[x] = y as u8;
            assert_eq!((tr.ids[x], du.ids[y]), (id(a[0]), id(a[1])));
            assert_eq!(
                (tr.ids[tr.f[x] as usize], du.ids[du.f[y] as usize]),
                (id(a[6]), id(a[7]))
            );
        }
        assert!(seen.into_iter().all(|x| x));
        for x in 0..=255u8 {
            let i = x as usize;
            assert_eq!(phi[tr.f[i] as usize], du.f[phi[i] as usize]);
            for y in BASIS {
                assert_eq!(phi[add(x, y) as usize], add(phi[i], phi[y as usize]));
            }
        }
        Self { tr, du, phi }
    }
    pub fn mapped(&self, g: &[u8]) -> Vec<u8> {
        g.iter().map(|&x| self.phi[x as usize]).collect()
    }
}

// Each basis has either four order-two generators or orders 4,2,2.
// Both factors use the same nibble layout. For the quotient, reps
// is a section and is not assumed to be a homomorphism.
pub fn axes(n: usize) -> &'static [u8] {
    match n {
        3 => &[1, 4, 8],
        4 => &[1, 2, 4, 8],
        _ => unreachable!(),
    }
}
pub fn coeff(x: u8, n: usize, i: usize) -> u8 {
    if n == 3 && i == 0 {
        x & 3
    } else {
        u8::from(x & axes(n)[i] != 0)
    }
}
pub fn combine(g: &[u8], x: u8) -> u8 {
    let mut z = 0;
    for (i, &y) in g.iter().enumerate() {
        for _ in 0..coeff(x, g.len(), i) {
            z = add(z, y);
        }
    }
    z
}
fn section(g: &[u8]) -> [u8; 16] {
    std::array::from_fn(|i| combine(g, i as u8))
}
fn lookup(reps: &[u8; 16]) -> [u8; 256] {
    let mut m = [255; 256];
    for (i, &x) in reps.iter().enumerate() {
        assert_eq!(m[x as usize], 255);
        m[x as usize] = i as u8;
    }
    m
}
fn quotient_basis(l: &[u8; 16], n: usize) -> Vec<u8> {
    let mut chosen = Vec::new();
    let mut span = l.to_vec();
    for i in 0..n {
        let order = if n == 3 && i == 0 { 4 } else { 2 };
        let x = (1..=255u8)
            .find(|&x| !span.contains(&x) && l.contains(&twice(x)) == (order == 2))
            .unwrap();
        chosen.push(x);
        let prev = span.clone();
        let mut z = x;
        for _ in 1..order {
            span.extend(prev.iter().map(|&p| add(p, z)));
            z = add(x, z);
        }
    }
    chosen
}

pub struct Chart {
    pub l: Vec<u8>,
    pub q: Vec<u8>,
    pub members: [u8; 16],
    pub reps: [u8; 16],
    pub li: [u8; 256],
    pub qi: [u8; 256],
}
pub struct Action {
    pub l: [u8; 16],
    pub q: [u8; 16],
    pub twist: u8,
}
impl Chart {
    pub fn new(l: Vec<u8>, q: Option<Vec<u8>>) -> Self {
        let members = section(&l);
        let li = lookup(&members);
        let q = q.unwrap_or_else(|| quotient_basis(&members, l.len()));
        assert_eq!(l.len(), q.len());
        let reps = section(&q);
        let mut qi = [255; 256];
        for (i, &x) in reps.iter().enumerate() {
            for &y in &members {
                let k = add(x, y) as usize;
                assert_eq!(qi[k], 255);
                qi[k] = i as u8;
            }
        }
        for i in 0..l.len() {
            let short = l.len() == 4 || i > 0;
            assert_eq!(twice(l[i]) == 0, short);
            assert_eq!(li[twice(q[i]) as usize] != 255, short);
        }
        Self {
            l,
            q,
            members,
            reps,
            li,
            qi,
        }
    }
    pub fn action(&self, t: &Table, d: usize) -> Option<Action> {
        let l = self.members.map(|x| self.li[power(&t.f, x, d) as usize]);
        if l.contains(&255) {
            return None;
        }
        let q = self.reps.map(|x| self.qi[power(&t.f, x, d) as usize]);
        for x in 0..=255u8 {
            assert_eq!(
                self.qi[power(&t.f, x, d) as usize],
                q[self.qi[x as usize] as usize]
            );
        }
        Some(Action {
            l,
            q,
            twist: if d % 2 == 1 { 3 } else { 1 },
        })
    }
}
pub struct Row {
    pub name: &'static str,
    pub set: usize,
    pub split: usize,
    pub expected: [u32; 2],
    pub chart: Chart,
    pub dual: Chart,
}
pub fn rows(data: &Data) -> impl Iterator<Item = Row> + '_ {
    include_str!("fixtures/subgroups.tsv")
        .lines()
        .skip(1)
        .map(|s| {
            let a: Vec<_> = s.split('\t').collect();
            let chart = Chart::new(a[2].split_whitespace().map(hex).collect(), None);
            let dual = Chart::new(data.mapped(&chart.l), Some(data.mapped(&chart.q)));
            assert_eq!(a[3], data.tr.names(&chart.l));
            assert_eq!(a[4], bytes(&dual.l));
            assert_eq!(a[5], data.du.names(&dual.l));
            for i in 0..16 {
                assert_eq!(data.phi[chart.members[i] as usize], dual.members[i]);
                assert_eq!(data.phi[chart.reps[i] as usize], dual.reps[i]);
            }
            Row {
                name: a[0],
                set: a[8].parse().unwrap(),
                split: a[9].parse().unwrap(),
                expected: [a[13].parse().unwrap(), a[11].parse().unwrap()],
                chart,
                dual,
            }
        })
}
