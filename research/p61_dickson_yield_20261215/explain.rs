// Explanatory cross-check only. All calculations are on signed integer letters.
// No group law. Remove opposite pairs, then restore them in all possible ways.
use std::collections::BTreeSet;
type Key = (usize, [usize; 3]);

// Unrank in lex order by reversing and reflecting the extended digits.
// Combination number in colex order is the sum of binomials.
fn choose(n: usize, k: usize) -> u64 {
    if n < k {
        return 0;
    }
    (1..=k).fold(1, |v, i| v * (n + 1 - i) as u64 / i as u64)
}
fn decode(rank: u64, b: usize) -> Vec<usize> {
    let mut rem = choose(2 * b + 6, 7) - 1 - rank;
    let mut digit = 2 * b + 5;
    let mut word = vec![];
    for k in (1..=7).rev() {
        while choose(digit, k) > rem {
            digit -= 1;
        }
        rem -= choose(digit, k);
        word.push(2 * b + 5 - digit - word.len());
        digit = digit.saturating_sub(1);
    }
    assert_eq!(rem, 0);
    assert!(word.is_sorted() && word[6] < 2 * b);
    word
}
fn key(t: [usize; 3], b: usize) -> Key {
    ([0, 2, 3, 1][t.iter().filter(|&&i| i >= b).count()], t)
}
fn splits(w: &[usize], b: usize) -> BTreeSet<Key> {
    let mut ts = BTreeSet::new();
    let pos = w.partition_point(|i| *i < b);
    for i in 0..7 {
        for j in i + 1..7 {
            for k in j + 1..7 {
                let left = pos - [i, j, k].iter().filter(|&&v| v < pos).count();
                if left == 4 || left == 0 {
                    ts.insert(key([w[i], w[j], w[k]], b));
                }
            }
        }
    }
    ts
}
fn count(w: &mut Vec<usize>, lo: usize, b: usize, target: Key, v: &mut [u64; 2]) {
    if w.len() < 7 {
        for j in lo..b {
            w.extend([j, j + b]);
            count(w, j, b, target, v);
            w.truncate(w.len() - 2);
        }
        return;
    }
    let mut list = w.clone();
    list.sort_unstable();
    for k in splits(&list, b) {
        if k < target {
            v[0] += 1
        }
        if k == target {
            v[1] += 1
        }
    }
}
fn solve(file: &str, b: usize, expected: usize) {
    let text = std::fs::read_to_string(file).unwrap();
    assert_eq!(text.lines().count(), expected + 1);
    for row in text.lines().skip(1) {
        let v: Vec<u64> = row.split(',').map(|s| s.parse().unwrap()).collect();
        let word = decode(v[1], b);
        let first = *splits(&word, b).first().unwrap();
        assert_eq!(&v[2..5], &first.1.map(|j| j as u64));
        let mut net = vec![];
        for id in word {
            if id >= b {
                if let Some(i) = net.iter().position(|&x| x == id - b) {
                    net.remove(i);
                    continue;
                }
            }
            net.push(id)
        }
        let mut counts = [0; 2];
        count(&mut net, 0, b, first, &mut counts);
        assert!(counts[0] <= v[6] && counts[1] > 0 && counts[1] <= v[7]);
        if b == 486 {
            println!(
                "{},{},{},{},{},{}",
                v[0],
                net.len(),
                counts[0],
                v[6] - counts[0],
                counts[1],
                v[7] - counts[1]
            );
        }
    }
}
fn main() {
    solve("tiny.csv", 4, 3432);
    println!("id,norm,earlier_same,earlier_other,at_same,at_other");
    solve("panel.csv", 486, 128);
}
