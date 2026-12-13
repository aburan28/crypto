//! Configuration checks on all support rows without a zero-coordinate
//! singleton. The total integer budget and both mixed counts are preserved.
use std::collections::BTreeSet;
use std::fmt::Write;
use std::fs::{read_to_string as read, write};
const FIRST: usize = 15504;
const N: usize = 31792;
type Row = Vec<[usize; 2]>;
fn input() -> (Vec<Row>, Vec<usize>) {
    let mut g = vec![usize::MAX; N];
    let mut next = FIRST;
    for l in read("top/pool-4.tsv").unwrap().lines().skip(1) {
        let (a, b) = l.split_once('\t').unwrap();
        assert_eq!(a.parse::<usize>().unwrap(), next);
        g[next] = b
            .split(',')
            .nth(8)
            .unwrap()
            .parse::<i32>()
            .unwrap()
            .unsigned_abs() as usize;
        next += 1;
    }
    assert_eq!(next, N);
    let mut tally = [0usize; 2];
    let mut cs = Vec::new();
    for l in read("top/support-4.tsv").unwrap().lines().skip(1) {
        let mut f = l.split('\t');
        assert_eq!(f.next().unwrap().parse::<usize>().unwrap(), 1 + cs.len());
        f.next();
        let r = f
            .next()
            .unwrap()
            .split(';')
            .map(|s| {
                let mut ids = s.split(',').map(|w| w.parse::<usize>().unwrap());
                let x = ids.next().unwrap();
                let y = ids.next().unwrap_or(x);
                assert!(FIRST <= x && x <= y && y < N && ids.next().is_none());
                tally[usize::from(x != y)] += 1;
                [x, y]
            })
            .collect::<Row>();
        cs.push(r);
    }
    assert_eq!((cs.len(), tally), (2137, [386926, 356240]));
    assert_eq!(cs[276], cs[933]);
    assert_eq!(cs[276].len(), 176);
    assert_eq!(cs[276].iter().flatten().collect::<BTreeSet<_>>().len(), 352);
    (cs, g)
}
struct Half {
    ids: Vec<usize>,
    slots: BTreeSet<usize>,
    hits: Vec<u8>,
    pairs: Vec<[usize; 2]>,
    active: BTreeSet<usize>,
    cover: BTreeSet<usize>,
    minimum: BTreeSet<usize>,
}
fn half(cs: &[Row], ids: &[usize], side: usize, ledger: &mut String) -> Half {
    let mut hits = vec![0u8; N];
    let mut slots = BTreeSet::new();
    for (k, &i) in ids.iter().enumerate() {
        for &[x, y] in &cs[i] {
            slots.extend([x, y]);
            if x == y {
                hits[x] |= 1 << k;
            }
        }
    }
    let v = slots.iter().copied().collect::<Vec<_>>();
    let n = v.len();
    assert_eq!(n, 398);
    let mut edge = vec![vec![0u8; n]; n];
    for (k, &i) in ids.iter().enumerate() {
        for &[x, y] in &cs[i] {
            if x != y {
                edge[v.binary_search(&x).unwrap()][v.binary_search(&y).unwrap()] |= 1 << k;
            }
        }
    }
    let mut pairs = vec![];
    let mut active = BTreeSet::new();
    for (i, &x) in v.iter().enumerate() {
        assert_ne!(hits[x], 63);
        for (j, &y) in v.iter().enumerate().skip(i + 1) {
            if hits[x] | hits[y] | edge[i][j] == 63 {
                assert_eq!(hits[x] | hits[y], 63);
                pairs.push([x, y]);
                active.extend([x, y]);
            }
        }
    }
    assert_eq!((pairs.len(), active.len()), (196, 62));
    let independent = if side == 0 { [7, 28, 52] } else { [22, 25, 49] };
    let mut tested = 0;
    let mut triples = [0usize; 4];
    let mut via_joint = 0;
    let a = v
        .iter()
        .map(|j| usize::from(active.contains(j)))
        .collect::<Vec<_>>();
    for (i, &x) in v.iter().enumerate() {
        for (j, &y) in v.iter().enumerate().skip(i + 1) {
            for (k, &z) in v.iter().enumerate().skip(j + 1) {
                tested += 1;
                let single = hits[x] | hits[y] | hits[z];
                if single | edge[i][j] | edge[i][k] | edge[j][k] == 63 {
                    triples[a[i] + a[j] + a[k]] += 1;
                    via_joint += usize::from(single != 63);
                }
            }
        }
    }
    assert_eq!(tested, n * (n - 1) * (n - 2) / 6);
    assert_eq!(triples, [0, 3052, 78131, 11634]);
    assert_eq!(via_joint, 406);
    let masks = active.iter().map(|&j| hits[j]).collect::<BTreeSet<_>>();
    assert_eq!(masks.len(), 17);
    let masks = masks.into_iter().collect::<Vec<_>>();
    let mut adj = vec![0u32; masks.len()];
    for (i, &p) in masks.iter().enumerate() {
        for (j, &q) in masks.iter().enumerate() {
            if p | q == 63 {
                adj[i] |= 1 << j;
            }
        }
    }
    // Enumerate complements of minimal vertex covers on singleton masks.
    let candidates = (0..1u32 << masks.len())
        .filter(|&s| (0..masks.len()).all(|j| (s >> j & 1 == 0) == (adj[j] & s != 0)))
        .collect::<Vec<_>>();
    let maximal = candidates.len();
    assert_eq!(maximal, 9);
    let mut minimum = BTreeSet::new();
    let mut best = None;
    let mut sizes = vec![];
    for choice in candidates {
        let outside = |m: u8| choice >> masks.binary_search(&m).unwrap() & 1 != 0;

        let c = active
            .iter()
            .copied()
            .filter(|&j| !outside(hits[j]))
            .collect::<BTreeSet<_>>();
        sizes.push(c.len());
        if c.len() == 12 {
            minimum = c.clone();
        }
        if !independent.iter().all(|&m| outside(m)) {
            continue;
        }
        if best
            .as_ref()
            .is_none_or(|b: &BTreeSet<usize>| c.len() < b.len())
        {
            best = Some(c);
        }
    }
    let cover = best.unwrap();
    sizes.sort();
    assert_eq!(sizes, [12, 16, 19, 21, 25, 28, 28, 29, 40]);
    assert_eq!(cover.len(), 16);
    assert!(pairs.iter().all(|e| e.iter().any(|j| minimum.contains(j))));
    println!("SIZES {sizes:?}");
    assert!(pairs.iter().all(|e| e.iter().any(|j| cover.contains(j))));
    println!("HALF {side} slots={n} pairs={} active={} cover={} maximal={maximal} tested={tested} triples={triples:?} joint_only={via_joint}",pairs.len(),active.len(),cover.len());
    for &j in &slots {
        writeln!(
            ledger,
            "{side}\t{j}\t{}\t{}\t{}\t{}",
            hits[j],
            u8::from(active.contains(&j)),
            u8::from(cover.contains(&j)),
            u8::from(minimum.contains(&j))
        )
        .unwrap();
    }
    Half {
        ids: ids.to_vec(),
        slots,
        hits,
        pairs,
        active,
        cover,
        minimum,
    }
}
fn split(cs: &[Row], g: &[usize]) -> ([Half; 2], Vec<usize>) {
    let mut groups = vec![vec![]; 4];
    for (i, r) in cs.iter().enumerate() {
        let kinds = r
            .iter()
            .filter(|e| e[0] == e[1])
            .fold(0, |m, e| m | 1 << g[e[0]]);
        match kinds {
            0 => groups[0].push(i),
            2 => groups[1].push(i),
            4 => groups[2].push(i),
            6 => groups[3].push(i),
            _ => assert!(kinds & 1 != 0),
        }
    }
    assert_eq!(groups[0], [276, 933]);
    assert_eq!(
        groups.iter().map(Vec::len).collect::<Vec<_>>(),
        [2, 24, 14, 12]
    );
    let mut ledger = String::from("half\tslot\tmask\tactive\tcover16\tcover12\n");
    let h = [0, 1].map(|s| half(cs, &groups[3][6 * s..6 * s + 6], s, &mut ledger));
    assert!(h[0].slots.is_disjoint(&h[1].slots));
    assert!(h.iter().all(|f| f.slots.iter().all(|&j| g[j] > 0)));
    write("membership.tsv", ledger).unwrap();
    let mut ids = groups.into_iter().flatten().collect::<Vec<_>>();
    ids.sort_unstable();
    (h, ids)
}

// All amounts in thirtieths. Zero-coordinate edges cover the 24 pure rows.
// Fourteen distinct endpoints suffice even before adding the chosen F.
const Z: [usize; 14] = [
    19536, 31508, 29595, 27079, 31521, 26329, 29570, 20371, 15614, 26434, 17548, 17007, 18615,
    24895,
];
fn mass(w: &[usize], s: &BTreeSet<usize>) -> usize {
    s.iter().map(|&j| w[j]).sum()
}
fn totals(w: &[usize], g: &[usize], h: &[Half], f: [usize; 2], m: usize, z: usize) {
    assert!(w.iter().all(|&c| c <= 30));
    assert_eq!(w.iter().sum::<usize>(), 28 * 30);
    assert_eq!(
        w.iter()
            .zip(g)
            .filter(|(_, n)| **n == 0)
            .map(|(c, _)| c)
            .sum::<usize>(),
        z * 30
    );
    assert_eq!(h.iter().map(|s| mass(w, &s.slots)).sum::<usize>(), 30 * m);
    assert!(f.iter().all(|&j| w[j] == 30));
    if m == 4 {
        for s in h {
            assert_eq!(mass(w, &s.active), 60);
        }
    }
}
fn hit(r: &Row, w: &[usize]) -> bool {
    r.iter().any(|&[x, y]| w[x] == 30 && w[y] == 30)
}
// Rows with an integral hit have a block of unit mass in every projection.
// All other rows must meet the prescribed singleton-only lower bounds.
fn old_bounds(h: &Half, w: &[usize], fraction: &[usize]) -> usize {
    let mut patterns = vec![vec![0; fraction.len() + 1]];
    patterns[0][0] = 30;
    for k in 0..6 {
        let mut row = vec![0];
        for &j in fraction {
            row.push(if h.hits[j] >> k & 1 == 1 { w[j] } else { 0 });
        }
        assert!(row.iter().sum::<usize>() >= 30);
        patterns.push(row);
    }
    // Combining all integral hits into one token can only lower the charge.
    // The token is distinct from each of the fractional singleton classes.
    let mut worst = usize::MAX;
    for (i, a) in patterns.iter().enumerate() {
        for (j, b) in patterns[..=i].iter().enumerate() {
            for c in &patterns[..=j] {
                let mut weight = 0;
                for p in 0..a.len() {
                    let used = [a[p], b[p], c[p]];
                    let n = used.iter().filter(|&&v| v > 0).count();
                    weight += n.div_ceil(2) * used.iter().max().unwrap();
                }
                worst = worst.min(weight);
            }
        }
    }
    assert!(worst >= 60);
    worst
}
fn add_units(w: &mut [usize], g: &[usize], h: &[Half], z: usize) {
    for (zero, target) in [(true, z), (false, 28 - z)] {
        let mut count = (FIRST..N)
            .filter(|&j| (g[j] == 0) == zero)
            .map(|j| w[j])
            .sum::<usize>();
        assert!(count <= target * 30);
        for j in FIRST..N {
            if count == target * 30 {
                break;
            }
            if w[j] == 0 && (g[j] == 0) == zero && h.iter().all(|s| !s.slots.contains(&j)) {
                w[j] = 30;
                count += 30;
            }
        }
        assert_eq!(count, target * 30);
    }
}
fn witness(
    cs: &[Row],
    ids: &[usize],
    h: &[Half],
    g: &[usize],
    q: usize,
    m: usize,
    z: usize,
    cut: usize,
) -> String {
    let strong = cut == 2;
    let f = cs[276][q];
    let side = if f.iter().any(|j| h[0].slots.contains(j)) {
        1
    } else {
        0
    };
    let (s, r) = (&h[side], &h[1 - side]);
    assert!(f.iter().all(|j| !s.slots.contains(j)));
    let mut w = vec![0; N];
    for &j in Z.iter().chain(&f) {
        w[j] = 30;
    }
    let masks: &[u8] = if strong {
        assert_eq!((side, m), (0, 5));
        &[2, 15, 17, 29, 32, 51, 60]
    } else if cut == 1 {
        if side == 0 {
            &[13, 15, 21, 28, 34, 59, 60]
        } else {
            &[26, 30, 19, 25, 36, 47, 57]
        }
    } else if side == 0 {
        &[7, 28, 52, 59]
    } else {
        &[22, 25, 49, 47]
    };
    let mut fraction = vec![];
    for a in masks {
        let j = *s.slots.iter().find(|&&j| s.hits[j] == *a).unwrap();
        w[j] = match cut {
            0 => 15,
            1 => [6, 6, 12, 6, 12, 12, 6][fraction.len()],
            _ => 10,
        };
        fraction.push(j);
    }
    // Prefer an integral pair also covering every row of type 4.
    let both = if side == 0 {
        [16245, 16191]
    } else {
        [28474, 23163]
    };
    if m == 4 && f.iter().any(|j| r.slots.contains(j)) {
        let pair = r
            .pairs
            .iter()
            .find(|p| f.iter().any(|j| p.contains(j)))
            .unwrap();
        for &j in pair {
            w[j] = 30;
        }
        w[16230] = 30;
    } else {
        for j in both {
            w[j] = 30;
        }
    }
    let total = mass(&w, &s.slots) + mass(&w, &r.slots);
    if total < 30 * m {
        let j = *r.slots.iter().find(|&&j| w[j] == 0).unwrap();
        w[j] = 30 * m - total;
    }
    add_units(&mut w, g, h, z);
    totals(&w, g, h, f, m, z);
    for &i in ids {
        if !s.ids.contains(&i) {
            assert!(hit(&cs[i], &w), "row {}", i + 1);
        }
    }
    assert!(fraction.iter().all(|j| !f.contains(j)));
    let worst = old_bounds(s, &w, &fraction);
    let lhs = mass(&w, &s.slots)
        + mass(
            &w,
            match cut {
                0 => &s.cover,
                1 => &s.minimum,
                _ => &s.active,
            },
        );
    let rhs = if strong { 120 } else { 90 };
    assert_eq!((lhs, rhs), [(75, 90), (78, 90), (110, 120)][cut]);
    // Positive control. Replace the fractional part by an actual pair.
    // For the activity example, round the other half's filler up to one.
    let mut integral = w.clone();
    for j in fraction {
        integral[j] = 0;
    }
    for j in s.pairs[0] {
        integral[j] = 30;
    }
    if strong {
        for x in &mut integral {
            if *x != 0 {
                *x = 30;
            }
        }
    }
    totals(&integral, g, h, f, m, z);
    assert!(ids.iter().all(|&i| hit(&cs[i], &integral)));
    assert!(integral.iter().all(|&n| n == 0 || n == 30));
    let slots = |a: &[usize]| {
        a.iter()
            .enumerate()
            .filter(|(_, x)| **x != 0)
            .map(|(j, v)| format!("{j}:{v}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    format!(
        "{q}\t{m}\t{z}\t{side}\t{}\t{worst}\t{lhs}\t{rhs}\t{}\t{}\n",
        ["cover16", "cover12", "active"][cut],
        slots(&w),
        slots(&integral)
    )
}
fn main() {
    let (cs, g) = input();
    let (h, ids) = split(&cs, &g);
    let mut inactive = 0;
    let mut counts = [0usize; 5];
    for z in 18..=21 {
        let mut ledger=String::from("pair0\tmixed\tzeros\thalf\tcut\tmin_triple_30\tlhs_30\trhs_30\tweights_30\tcontrol_30\n");
        for (q, f) in cs[276].iter().enumerate() {
            let touched = f
                .iter()
                .filter(|j| h.iter().any(|s| s.slots.contains(*j)))
                .count();
            assert!(touched <= 1);
            for (i, (m, cut)) in [(4, 0), (5, 0), (4, 1), (5, 1), (5, 2)]
                .into_iter()
                .enumerate()
            {
                if m == 4
                    && f.iter().any(|j| {
                        h.iter()
                            .any(|s| s.slots.contains(j) && !s.active.contains(j))
                    })
                {
                    inactive += usize::from(cut == 0);
                    continue;
                }
                if cut == 2 && touched != 0 {
                    continue;
                }
                ledger += &witness(&cs, &ids, &h, &g, q, m, z, cut);
                counts[i] += 1;
            }
        }
        write(format!("z{z}.tsv"), ledger).unwrap();
    }
    assert_eq!(inactive, 46 * 4);
    assert_eq!(counts, [520, 704, 520, 704, 512]);
    println!("SUBSYSTEM rows={} cover16_four={} cover16_five={} cover12_four={} cover12_five={} active_five={} inactive={inactive} controls={}",ids.len(),counts[0],counts[1],counts[2],counts[3],counts[4],counts.iter().sum::<usize>());
}
