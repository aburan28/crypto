//! Independent shortest words, and rational reconstruction on the original K3.
use super::*;

// Drop any necessary S factors. Enumerate every sorted triple with repetitions,
// padding by O. Any absent residual has length >=4, so a four-letter witness
// is then conclusive. No pruning or lattice height heuristic enters this pass.
pub(super) fn lengths(id: usize, atoms: &[Label], entries: &[Entry]) {
    let residual = |e: &Entry| {
        let mut v = e.v;
        if e.extra != 0 {
            v[9] = 0
        }
        v
    };
    let mut dist: HashMap<Label, usize> = entries.iter().map(|e| (residual(e), 4)).collect();
    let mut a = vec![[0; 10]];
    a.extend(atoms);
    let mut triples = 0usize;
    for (i, v) in a.iter().enumerate() {
        for (j, w) in a[..=i].iter().enumerate() {
            let b = plus(v, w);
            for (k, t) in a[..=j].iter().enumerate() {
                triples += 1;
                if let Some(d) = dist.get_mut(&plus(&b, t)) {
                    *d = (*d).min(usize::from(i > 0) + usize::from(j > 0) + usize::from(k > 0));
                }
            }
        }
    }
    for e in entries {
        assert_eq!(dist[&residual(e)] + e.extra as usize, e.word.len());
    }
    println!("TRIPLES {id} triples={triples} residuals={}", dist.len());
}

pub(super) type Cases = BTreeMap<(u8, u8), (u64, Pt, i32)>;

pub(super) fn witnesses(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    entries: &[Entry],
    folder: &str,
    cases: Cases,
    mut hard: Vec<(u64, Pt, i32)>,
) {
    let f = g.short.f;
    let mut data = String::from("s\tx\ty\tsigned_id\theight\tlabel\tX\tY\tZ\n");
    let mut first = data.clone();
    let count = hard.len();
    let mut samples = 0;
    hard.extend(
        cases
            .values()
            .copied()
            .filter(|(_, _, i)| entries[i.unsigned_abs() as usize - 1].word.len() <= 3),
    );
    for (s, q, i) in hard {
        let entry = &entries[i.unsigned_abs() as usize - 1];
        let h = entry.h as usize;
        let v = entry.v.map(|a| a * i.signum());
        let pts = (0..f.p)
            .filter(|&t| !g.short.fibre(t).is_singular())
            .filter_map(|t| {
                let r = label_at(g, e, &v, t);
                (!r.inf).then_some((t, r))
            })
            .take(2 * h + 3)
            .collect::<Vec<_>>();
        assert_eq!(pts.len(), 2 * h + 3);
        samples += pts.len();
        let section = witness::reconstruct(f, h, &pts);
        witness::verify(g, h, label_at(g, e, &v, 0), &section);
        for (t, r) in pts {
            assert_eq!(affine(f, &section, t), r)
        }
        assert_eq!(evaluate::point(f, &section, s), q);
        let row = format!(
            "{s}\t{}\t{i}\t{h}\t{}\t{}\t{}\t{}\n",
            coords(q),
            list(&v),
            list(&section[0]),
            list(&section[1]),
            list(&section[2])
        );
        if cases.values().any(|&case| case == (s, q, i)) {
            first += &row
        }
        data += &row;
    }
    assert_eq!(first.lines().count(), 1 + cases.len());
    std::fs::write(format!("{folder}/sections-{id}.tsv"), data).unwrap();
    std::fs::write(format!("{folder}/first-{id}.tsv"), first).unwrap();
    println!("SECTION {id} four_factor_orbits={count} samples={samples}");
}

// Parse the signed output records. Reduce all independently evaluated
// images in reverse order by lexicographic (height, length).
pub(super) fn packed(
    c: Curve,
    s: u64,
    entries: &[Entry],
    images: &[Pt],
    seen: &[bool],
    bytes: &[u8],
) {
    let p = c.f.p as usize;
    let slot = |q: Pt| if q.inf { p } else { q.x as usize };
    let mut all = vec![(255u8, 255u8); p + 1];
    let mut pure = all.clone();
    for (entry, &q) in entries.iter().zip(images).rev() {
        let i = slot(q);
        let v = (entry.h, entry.word.len() as u8);
        all[i] = all[i].min(v);
        if entry.extra == 0 {
            pure[i] = pure[i].min(v)
        }
    }
    let mut marked = vec![false; 2 * p + 2];
    let (rows, rest) = bytes.as_chunks::<16>();
    assert!(rest.is_empty());
    for row in rows {
        let read = |i: usize| u16::from_le_bytes(row[i..i + 2].try_into().unwrap()) as u64;
        assert_eq!(read(0), s);
        let q = match (read(2), read(4)) {
            (65535, 65535) => INF,
            (x, y) => {
                assert!(x < c.f.p && y < c.f.p && c.f.mul(y, y) == c.rhs(x));
                Pt { x, y, inf: false }
            }
        };
        let k = slot(q);
        let flag = 2 * k + usize::from(q.y > c.f.p / 2);
        assert!(!std::mem::replace(&mut marked[flag], true));
        let best = all[k];
        let h = if best.0 == 255 && seen[k] {
            254
        } else {
            best.0
        };
        assert_eq!((row[6], row[7]), (h, best.1));
        for (offset, expect) in [(8, best), (12, pure[k])] {
            let i = i32::from_le_bytes(row[offset..offset + 4].try_into().unwrap());
            if expect.0 != best.0 || best.0 == 255 {
                assert_eq!(i, 0);
                continue;
            }
            let j = i.unsigned_abs() as usize - 1;
            let e = &entries[j];
            assert_eq!((e.h, e.word.len() as u8), expect);
            assert!(offset == 8 || e.extra == 0);
            assert_eq!(q, if i < 0 { c.neg(images[j]) } else { images[j] });
        }
    }
}
