// Appended to the pinned curve definitions by replay.sh. No input or point search API.
// Two fixed checks of the seventh power of a finite group algebra element.
type Sum = Option<Point>;
type Cases = [Sum; 4];
const FAC: [u64; 8] = [1, 1, 2, 6, 24, 120, 720, 5040];

fn neg(p: Point) -> Point {
    Point {
        x: p.x,
        y: sub(0, p.y),
    }
}
fn small_lift(x: u64) -> Sum {
    let y = pow(rhs(x), (P + 1) / 4);
    let p = Point { x, y: y.min(P - y) };
    on_curve(p).then_some(p)
}
fn alphabet() -> Vec<Point> {
    let g = fp2_pow(norm_one_generator(), (P + 1) / 4096);
    let mut labels = Vec::new();
    let mut roots = HashSet::new();
    for j in 0..1024 {
        let Fp2(u, _) = fp2_pow(g, 2 * j + 1);
        let x = add(u, u);
        assert!(x > 0 && roots.insert(x));
        assert_eq!((0..10).fold(x, |v, _| sub(mul(v, v), 2)), 0);
        if let Some(p) = small_lift(x) {
            assert_ne!(p.y, 0);
            labels.push(p);
        }
    }
    labels.sort_unstable_by_key(|p| p.x);
    assert_eq!(labels.len(), 486);
    labels
}
fn point_sum(a: &[Point], ids: &[usize]) -> Sum {
    ids.iter().fold(None, |v, &i| ec_add(v, Some(a[i])))
}
fn fixtures(a: &[Point]) -> Cases {
    let b = a.len() / 2;
    [
        None,
        (20261215..P).find_map(small_lift),
        point_sum(a, &[0, 1, b + 2, b + 3, 4, b + 5, 6]),
        point_sum(a, &[0; 7]),
    ]
}
fn key(p: Sum) -> u64 {
    p.map_or(P, |v| v.x)
}

// Evaluate all x(base + tail[j]) for one suffix. Exceptional terms are
// excluded from the product and handled by the full group law.
#[inline]
fn batch(base: Sum, tail: &[Point], out: &mut [u64]) {
    let Some(u) = base else {
        for (dst, p) in out.iter_mut().zip(tail) {
            *dst = p.x;
        }
        return;
    };
    let mut prod = 1;
    for (dst, p) in out.iter_mut().zip(tail) {
        *dst = prod;
        let d = sub(p.x, u.x);
        if d != 0 {
            prod = mul(prod, d);
        }
    }
    let mut z = inv(prod);
    for (dst, &p) in out.iter_mut().zip(tail).rev() {
        let d = sub(p.x, u.x);
        if d == 0 {
            *dst = key(ec_add(base, Some(p)));
            continue;
        }
        let s = mul(sub(p.y, u.y), mul(*dst, z));
        *dst = sub(sub(mul(s, s), u.x), p.x);
        z = mul(z, d);
    }
    assert_eq!(z, 1);
}

#[derive(Default, Clone, Debug, PartialEq)]
struct Receipt {
    sets: u64,
    raw: u64,
    mixed: u64,
    z: [u64; 7],
}
impl Receipt {
    fn append(&mut self, mut ids: [usize; 7], a: &[Point]) {
        ids.sort_unstable();
        let mut n = FAC[7];
        let mut i = 0;
        while i < 7 {
            let mut j = i + 1;
            while j < 7 && ids[i] == ids[j] {
                j += 1;
            }
            n /= FAC[j - i];
            i = j;
        }
        self.sets += 1;
        self.raw += n;
        if ids[0] != ids[6] {
            self.mixed += n;
        }
        for (k, w) in self.z.iter_mut().enumerate() {
            let d = ids
                .iter()
                .fold(1, |d, &i| mul(d, sub(1, mul(k as u64 + 1, a[i].x))));
            *w = add(*w, mul(n, inv(d)));
        }
    }
    fn merge(&mut self, b: Self) {
        self.sets += b.sets;
        self.raw += b.raw;
        self.mixed += b.mixed;
        for (w, t) in self.z.iter_mut().zip(b.z) {
            *w = add(*w, t);
        }
    }
}
#[derive(Default)]
struct Check {
    counts: [Receipt; 4],
    quads: u64,
    reads: u64,
    tags: u64,
    equal: u64,
}

// Slot 0 means empty. The high half stores a nonzero tag, while the low
// half stores two case bits and three ten-bit signed indices. The small
// control deliberately uses only one tag to force false candidates.
fn tag(x: u64, tiny: bool) -> u64 {
    if tiny {
        1
    } else {
        1 + (x >> 30)
    }
}
fn build(a: &[Point], cases: Cases, tiny: bool) -> Vec<u64> {
    let n = a.len();
    let size = if tiny { 1024 } else { 1usize << 30 };
    let mask = size - 1;
    let count = 4 * choose_u128(n as u128 + 2, 3);
    assert!(count < size as u128 && n <= 1024);
    let mut table = vec![0u64; size];
    let minus: Vec<_> = a.iter().copied().map(neg).collect();
    let mut xs = vec![0; n];
    let mut stores = 0u64;
    let mut visited = 0u64;
    for (id, t) in cases.into_iter().enumerate() {
        for i in 0..n {
            let f = ec_add(t, Some(minus[i]));
            for j in i..n {
                batch(ec_add(f, Some(minus[j])), &minus[j..], &mut xs[j..]);
                for (k, &x) in xs.iter().enumerate().skip(j) {
                    let mut addr = (x as usize) & mask;
                    while table[addr] != 0 {
                        visited += 1;
                        addr = (addr + 1) & mask;
                    }
                    let code = (id << 30) | (i << 20) | (j << 10) | k;
                    table[addr] = (tag(x, tiny) << 32) | code as u64;
                    stores += 1;
                }
            }
        }
        eprintln!("indexed case {id}");
    }
    assert_eq!(stores as u128, count);
    eprintln!("stored,{stores}\noccupied_at_insert,{visited}");
    table
}

// A tag match may come from another home bucket. Recompute all seven
// terms at both orientations. Identity quadruples would need both signs.
fn confirm(value: u64, x: u64, quad: [usize; 4], a: &[Point], cases: Cases, res: &mut Check) {
    let b = a.len() / 2;
    let id = ((value >> 30) & 3) as usize;
    let tri = [20, 10, 0].map(|s| ((value >> s) & 1023) as usize);
    let u = point_sum(a, &tri);
    let v = point_sum(a, &quad);
    assert_eq!(key(v), x);
    let rem = ec_add(cases[id], u.map(neg));
    if key(rem) != x {
        return;
    }
    res.equal += 1;
    for sign in 0..2 {
        let q = if sign == 0 { v } else { v.map(neg) };
        if q != rem {
            continue;
        }
        assert_eq!(ec_add(u, q), cases[id]);
        if tri.iter().any(|&j| j / b == sign && j % b < quad[3]) {
            continue;
        }
        let [i, j, k, l] = quad.map(|i| i + sign * b);
        res.counts[id].append([i, j, k, l, tri[0], tri[1], tri[2]], a);
    }
}

fn scan(a: &[Point], cases: Cases, table: &[u64], tiny: bool, worker: usize) -> Check {
    let b = a.len() / 2;
    let mask = table.len() - 1;
    let mut res = Check::default();
    let mut xs = vec![0; b];
    for i in (worker..b).step_by(4) {
        for j in i..b {
            let pair = ec_add(Some(a[i]), Some(a[j]));
            for k in j..b {
                let u = ec_add(pair, Some(a[k]));
                batch(u, &a[k..b], &mut xs[k..]);
                for (l, &x) in xs.iter().enumerate().skip(k) {
                    res.quads += 1;
                    let mut addr = x as usize & mask;
                    let need = tag(x, tiny);
                    loop {
                        res.reads += 1;
                        let slot = table[addr];
                        if slot == 0 {
                            break;
                        }
                        if slot >> 32 == need {
                            res.tags += 1;
                            confirm(slot, x, [i, j, k, l], a, cases, &mut res);
                        }
                        addr = (addr + 1) & mask;
                    }
                }
            }
        }
    }
    res
}
fn run(a: &[Point], cases: Cases, tiny: bool) -> [Receipt; 4] {
    let b = a.len() / 2;
    assert!(a[..b].iter().enumerate().all(|(i, &p)| neg(p) == a[b + i]));
    assert!(a.iter().all(|p| (1..=7).all(|z| mul(p.x, z) != 1)));
    let table = build(a, cases, tiny);
    let mut total = Check::default();
    std::thread::scope(|s| {
        let workers: Vec<_> = (0..4)
            .map(|i| {
                s.spawn({
                    let t = &table;
                    move || scan(a, cases, t, tiny, i)
                })
            })
            .collect();
        for w in workers {
            let c = w.join().unwrap();
            total.quads += c.quads;
            total.reads += c.reads;
            total.tags += c.tags;
            total.equal += c.equal;
            for (to, from) in total.counts.iter_mut().zip(c.counts) {
                to.merge(from);
            }
        }
    });
    assert_eq!(total.quads as u128, choose_u128(b as u128 + 3, 4));
    eprintln!(
        "quads,{}\nread_slots,{}\ntag_candidates,{}\nexact_x,{}",
        total.quads, total.reads, total.tags, total.equal
    );
    if tiny {
        assert!(total.tags > total.equal);
    }
    total.counts
}

// The tiny oracle visits every ordered word, counts one sorted word per
// multiset, and weights it letter by letter without using multinomials.
#[cfg(small)]
fn oracle(a: &[Point], cases: Cases) -> [Receipt; 4] {
    let mut result: [Receipt; 4] = Default::default();
    let mut states = vec![None];
    for _ in 0..4 {
        states = states
            .iter()
            .flat_map(|&p| a.iter().map(move |&q| ec_add(p, Some(q))))
            .collect();
    }
    let weights: Vec<[u64; 7]> = a
        .iter()
        .map(|p| std::array::from_fn(|i| inv(sub(1, mul(i as u64 + 1, p.x)))))
        .collect();
    let n = a.len();
    // Separate three-letter prefixes. The lookup is exact, including O.
    let mut hits = 0;
    for u in 0..n.pow(3) {
        let prefix = [u / n / n, u / n % n, u % n];
        let s = point_sum(a, &prefix);
        let goals = cases.map(|t| ec_add(t, s.map(neg)));
        for (v, &p) in states.iter().enumerate() {
            hits += 1;
            for (i, &g) in goals.iter().enumerate() {
                if p != g {
                    continue;
                }
                let ids = [
                    prefix[0],
                    prefix[1],
                    prefix[2],
                    v / n / n / n,
                    v / n / n % n,
                    v / n % n,
                    v % n,
                ];
                let r = &mut result[i];
                r.raw += 1;
                r.sets += ids.windows(2).all(|z| z[0] <= z[1]) as u64;
                r.mixed += ids.iter().any(|&k| k != ids[0]) as u64;
                for (j, w) in r.z.iter_mut().enumerate() {
                    *w = add(*w, ids.iter().fold(1, |t, &k| mul(t, weights[k][j])));
                }
            }
        }
    }
    assert_eq!(hits, n.pow(7));
    result
}
fn main() {
    let mut a = alphabet();
    if cfg!(small) {
        a.truncate(4);
    }
    let b = a.len();
    for i in 0..b {
        a.push(neg(a[i]));
    }
    let cases = if cfg!(small) {
        [
            None,
            Some(a[0]),
            point_sum(&a, &[0, 0, 1, 2, 3, 5, 6]),
            point_sum(&a, &[0; 7]),
        ]
    } else {
        fixtures(&a)
    };
    assert!(cases[1..].iter().all(|p| p.is_some_and(on_curve)));
    let rows = run(&a, cases, cfg!(small));
    #[cfg(small)]
    assert_eq!(rows, oracle(&a, cases));
    assert!(rows[2].mixed >= if cfg!(small) { 2520 } else { 5040 });
    assert_eq!(rows[3].raw - rows[3].mixed, 1);
    println!("case,x,y,multisets,ordered,mixed,z1,z2,z3,z4,z5,z6,z7");
    for (i, r) in rows.iter().enumerate() {
        let xy = cases[i].unwrap_or(Point { x: P, y: P });
        print!("{i},{},{},{},{},{}", xy.x, xy.y, r.sets, r.raw, r.mixed);
        for w in r.z {
            print!(",{w}");
        }
        println!();
    }
}
