// rustc --edition=2021 -D warnings -C overflow-checks=yes -O controls.rs -o /tmp/word-counts
// /tmp/word-counts | cmp - controls.csv
use std::collections::HashMap;

type Word = [u8; 7];
type Count = u128;
const PERMS: Count = 5040;
const K: [Count; 6] = [2520, 5040, 252665, 430000, 752470, 1500000];
const MOD: usize = 7;

#[derive(Default)]
struct Table {
    words: Count,
    checksum: [Count; MOD],
    // One row per multiset, with a cell per checksum.
    joint: HashMap<Word, [Count; MOD]>,
}

fn visit(f: u8, mut word: Word, n: usize, data: &mut Table) {
    if n == word.len() {
        let y = word
            .iter()
            .enumerate()
            .map(|(j, &x)| (j + 1) * usize::from(x))
            .sum::<usize>()
            % MOD;
        word.sort_unstable();
        data.words += 1;
        data.checksum[y] += 1;
        data.joint.entry(word).or_default()[y] += 1;
        return;
    }
    let mut allowed = 0;
    for x in 0..f {
        if word[..n].contains(&(x ^ 1)) || (n == 1 && x == word[0]) || (n >= 2 && x < 2) {
            continue;
        }
        word[n] = x;
        allowed += 1;
        visit(f, word, n + 1, data);
    }
    let cap = [0, 2, 4, 5, 6, 7, 8][n];
    assert!(allowed >= f.saturating_sub(cap));
}

// Independent word count. After two letters, let q=f-2 count letters
// outside the blocked pair. Each step can repeat r different letters
// already chosen there or pick one of q-2r letters in fresh pairs.
fn tails(q: Count, r: Count, left: u8) -> Count {
    if left == 0 {
        return 1;
    }
    let mut count = r * tails(q, r, left - 1);
    if q > 2 * r {
        count += (q - 2 * r) * tails(q, r + 1, left - 1);
    }
    count
}

fn word_count(f: Count) -> Count {
    let q = f.saturating_sub(2);
    // The first two letters can contain one blocked letter or none.
    4 * q * tails(q, 1, 5) + q * q.saturating_sub(2) * tails(q, 2, 5)
}

fn check(f: u8, data: &Table, by_word: bool) -> (usize, usize) {
    let x = data.words;
    let j: Count = [0, 2, 4, 5, 6, 7, 8]
        .iter()
        .map(|&n| Count::from(f.saturating_sub(n)))
        .product();
    assert!(j <= x);
    let (name, fibers, matched): (&str, Vec<Count>, Count) = if by_word {
        let totals: Vec<Count> = data.joint.values().map(|row| row.iter().sum()).collect();
        // The output already identifies the multiset. All collisions match.
        let m = totals.iter().map(|n| n * n).sum();
        ("multiset", totals, m)
    } else {
        // Within each output, ordered pairs match precisely in a joint cell.
        let m = data.joint.values().flatten().map(|n| n * n).sum();
        (
            "checksum",
            data.checksum.iter().copied().filter(|&n| n > 0).collect(),
            m,
        )
    };
    let s = fibers.len() as Count;
    let d: Count = fibers.iter().map(|n| n * n).sum();
    assert_eq!(x, fibers.iter().sum());
    assert!(x * x <= s * d && matched <= d);
    let r = d - matched;
    assert!(d <= PERMS * x + r);
    let (mut fail_x, mut fail_j) = (0, 0);
    for k in K {
        assert!(2 * k >= PERMS);
        let slack: Count = fibers.iter().map(|n| n.abs_diff(k).pow(2)).sum();
        assert_eq!(2 * k * x + slack, k * k * s + d);
        let lhs_x = (2 * k - PERMS) * x;
        let lhs_j = (2 * k - PERMS) * j;
        assert!(lhs_j <= lhs_x && lhs_x <= k * k * s + r);
        // Negative controls omit R on the right.
        fail_x += usize::from(lhs_x > k * k * s);
        fail_j += usize::from(lhs_j > k * k * s);
    }
    println!("{f},{name},{j},{x},{s},{d},{matched},{r},{fail_x},{fail_j}");
    (fail_x, fail_j)
}

fn main() {
    println!("letters,output,J,X,S,D,matched,R,omit_R_fail_X,omit_R_fail_J");
    let mut fails = (0, 0);
    for f in [0, 2, 4, 6, 8, 10, 12] {
        let mut data = Table::default();
        visit(f, [0; 7], 0, &mut data);
        assert_eq!(data.words, word_count(Count::from(f)));
        assert_eq!(data.words == 0, f <= 2);
        assert_eq!(data.joint.is_empty(), f <= 2);
        assert!(data
            .joint
            .values()
            .all(|row| row.iter().sum::<Count>() <= PERMS));
        let (a, b) = check(f, &data, false);
        fails.0 += a;
        fails.1 += b;
        assert_eq!(check(f, &data, true), (0, 0));
    }
    assert!(fails.0 > 0 && fails.1 > 0);
}
