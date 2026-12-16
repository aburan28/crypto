// Synthetic cyclic groups only. Every row and every ordered word is enumerated.
type Row = [i32; 3];
const ROWS: usize = 15 * 15 * 15;

fn choose(n: usize, k: usize) -> usize {
    (0..k).fold(1, |t, i| t * (n - i) / (i + 1))
}

fn first(c: Row) -> i32 {
    c.into_iter().find(|&x| x != 0).unwrap()
}

fn code(c: Row) -> usize {
    let s = first(c).signum();
    c.into_iter().fold(0, |t, x| 15 * t + (7 + s * x) as usize)
}

fn classes(b: usize) -> Vec<Row> {
    assert!(b == 2 || b == 3);
    let mut out = Vec::new();
    for x in -7..=7 {
        for y in -7..=7 {
            for z in -7..=7 {
                let c: Row = [x, y, z];
                if b == 2 && z != 0 {
                    continue;
                }
                let norm: i32 = c.iter().map(|a| a.abs()).sum();
                if matches!(norm, 1 | 3 | 5 | 7) && first(c) > 0 && !c.contains(&7) {
                    out.push(c);
                }
            }
        }
    }
    // Independently count supports, positive compositions and relative signs.
    let mut m = 0;
    for k in [1, 3, 5, 7] {
        for j in 1..=b.min(k) {
            m += choose(b, j) * choose(k - 1, j - 1) * (1 << (j - 1));
        }
    }
    assert_eq!(out.len(), m - b);
    out
}

fn value(c: Row, p: Row, r: i32) -> usize {
    (c[0]*p[0] + c[1]*p[1] + c[2]*p[2]).rem_euclid(r) as usize
}

// Letters 2*i and 2*i+1 denote the two signs of label i.
fn inspect(word: [usize; 7], p: Row, r: i32) -> (usize, Row, bool) {
    let mut sum = 0;
    let mut row = [0; 3];
    let mut legal = true;
    for (k, a) in word.into_iter().enumerate() {
        let sign = if a % 2 == 0 { 1 } else { -1 };
        let x = p[a / 2];
        if k != 0 && (sum == x || sum == r - x) {
            legal = false;
        }
        sum = (sum + sign * x).rem_euclid(r);
        row[a / 2] += sign;
    }
    (sum as usize, row, legal)
}

#[derive(Default)]
struct Stats {
    bases: usize,
    words: usize,
    legal_words: usize,
    zero: usize,
    duplicates: usize,
    supported: usize,
    changed: usize,
    pure_only: usize,
}

fn check(stats: &mut Stats, r: i32, p: Row, rows: &[Row]) {
    let b = p.iter().filter(|&&x| x != 0).count();
    let mut raw = vec![0usize; r as usize];
    let mut legal = raw.clone();
    let mut mixed_rows = [false; ROWS];
    let mut legal_rows = [false; ROWS];
    let words = (2 * b).pow(7);
    for mut index in 0..words {
        let word = std::array::from_fn(|_| {
            let letter = index % (2 * b);
            index /= 2 * b;
            letter
        });
        let (y, c, ok) = inspect(word, p, r);
        assert_eq!(y, value(c, p, r));
        raw[y] += 1;
        let id = code(c);
        if word.iter().any(|&a| a != word[0]) {
            mixed_rows[id] = true;
        }
        if ok {
            assert_ne!(y, 0);
            legal[y] += 1;
            legal_rows[id] = true;
        }
    }
    let mut proposed = [false; ROWS];
    let mut counts = vec![0usize; r as usize / 2 + 1];
    let mut changed = 0;
    for &c in rows {
        let id = code(c);
        assert!(!proposed[id]);
        proposed[id] = true;
        let y = value(c, p, r);
        counts[y.min(r as usize - y)] += 1;
        if y != 0 && !legal_rows[id] {
            changed += 1;
        }
    }
    assert_eq!(proposed, mixed_rows);
    assert!((0..ROWS).all(|id| !legal_rows[id] || proposed[id]));
    let mut supported = 0;
    for (y, &count) in counts.iter().enumerate().skip(1) {
        let opposite = r as usize - y;
        assert_eq!(raw[y], raw[opposite]);
        assert_eq!(legal[y], legal[opposite]);
        assert_eq!(count > 0, legal[y] > 0);
        assert_eq!(raw[y] >= 2, legal[y] > 0);
        supported += usize::from(count > 0);
        stats.pure_only += usize::from(raw[y] == 1);
    }
    assert_eq!(legal[0], 0);
    let duplicates = rows.len() - counts[0] - supported;
    assert!(changed <= duplicates);

    if r == 61 && p == [1, 4, 0] {
        assert_eq!(value([6, -1, 0], p, r), 2);
        assert!(!legal_rows[code([6, -1, 0])]);
        let replacement = inspect([1, 2, 1, 0, 1, 0, 1], p, r);
        assert_eq!(replacement, (2, [-2, 1, 0], true));
        assert!(counts[2] >= 2 && changed > 0);
    }
    if r == 199 && p == [1, 14, 0] {
        assert_eq!(supported, 30);
        assert_eq!((counts[20], raw[20], legal[20]), (1, 7, 2));
        for y in [7, 98] {
            assert_eq!((counts[y], raw[y], legal[y]), (0, 1, 0));
        }
    }
    stats.bases += 1;
    stats.words += words;
    stats.legal_words += legal.iter().sum::<usize>();
    stats.zero += counts[0];
    stats.duplicates += duplicates;
    stats.supported += supported;
    stats.changed += changed;
}

fn family(r: i32, b: usize) {
    // Choose a distinguished pair uniformly and scale it to ±1. The remaining
    // b-1 unordered pairs are still uniform. The quantities below are invariant
    // under scaling, sign flips and permutations of labels.
    let rows = classes(b);
    let m = rows.len();
    let mut stats = Stats::default();
    for a in 2..=r/2 {
        if b == 2 {
            check(&mut stats, r, [1, a, 0], &rows);
        } else {
            for c in a+1..=r/2 {
                check(&mut stats, r, [1, a, c], &rows);
            }
        }
    }
    assert_eq!(stats.bases, choose(r as usize / 2 - 1, b - 1));
    let loss = stats.zero + stats.duplicates;
    assert_eq!(loss + stats.supported, m * stats.bases);
    let denominator = r as usize - 2*b + 1;
    let lhs = loss * denominator;
    let rhs = stats.bases * m * m;
    assert!(lhs <= rhs);
    if r == 1009 {
        assert!(loss > 0 && m*m < denominator);
    }
    println!("{r},{b},{m},{},{},{},{},{},{},{},{},{loss},{lhs},{rhs}",
        stats.bases, stats.words, stats.legal_words, stats.zero, stats.duplicates,
        stats.supported, stats.changed, stats.pure_only);
}

fn main() {
    println!("r,b,classes_per_base,bases,words,legal_words,zero_classes,duplicate_classes,\
        supported_classes,rows_needing_change,pure_only_targets,loss,loss_times_denominator,bases_times_m_squared");
    for r in [5, 7, 11, 13, 61, 199, 1009] {
        family(r, 2);
    }
    for r in [11, 13] {
        family(r, 3);
    }
}
