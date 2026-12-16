//! Finite word counts and consequences of the archived interval.csv totals.
//! Run with the path to the unquoted numeric interval.csv as the sole argument.
//! There is no group operation or partial-sum check here. The first chord
//! forces different labels. Further chord conditions may remove words and
//! distinct signed multiplicities can have the same target. Thus the number
//! of vectors is only an upper bound on restricted targets.
//!
//! The two arity-seven rows declare x < 3 and four nonzero-x leaves. Under
//! the archived convention of at most two signed lifts per x, these are
//! precisely both signs of 1 and 2. The CSV totals are inputs, not rechecked
//! curve counts. The fixtures give no prime-order or asymptotic conclusion.

use std::collections::BTreeSet;
use std::{env, fs};

const ARITY: usize = 7;
type Vector = [i32; 2];

fn count(first_distinct: bool, no_opposites: bool) -> (usize, BTreeSet<Vector>) {
    let mut words = 0;
    let mut vectors = BTreeSet::new();
    // Alphabet order +1, -1, +2, -2, where the digit denotes a label.
    for mut code in 0..4usize.pow(ARITY as u32) {
        let mut word = [0; ARITY];
        for letter in &mut word {
            *letter = code % 4;
            code /= 4;
        }
        if first_distinct && word[0] / 2 == word[1] / 2 {
            continue;
        }
        if no_opposites && word.iter().any(|&letter| word.contains(&(letter ^ 1))) {
            continue;
        }
        let mut v = [0, 0];
        for letter in word {
            v[letter / 2] += if letter % 2 == 0 { 1 } else { -1 };
        }
        words += 1;
        vectors.insert(v);
    }
    (words, vectors)
}

fn split_vectors() -> BTreeSet<Vector> {
    let mut vectors = BTreeSet::new();
    for x in [-1, 1] {
        for y in [-1, 1] {
            for k in 1..ARITY as i32 {
                vectors.insert([x * k, y * (ARITY as i32 - k)]);
            }
        }
    }
    vectors
}

fn compare(csv: &str, words: usize, cap: usize) {
    let mut lines = csv.lines();
    assert_eq!(
        lines.next(),
        Some(concat!(
            "p,a,b,m,x_bound,string_bits,leaves,zero_x_leaves,affine_targets,",
            "generic_tuples,hits,misses,lex_uses_zero_x,positive_only_hits,",
            "zero_x_required,prefix_target_checks"
        ))
    );
    let mut seen = BTreeSet::new();
    for line in lines {
        let row: Vec<i64> = line
            .split(',')
            .map(|x| x.parse().expect("numeric fixture field"))
            .collect();
        assert_eq!(row.len(), 16);
        if row[3] != ARITY as i64 {
            continue;
        }
        let (p, a, b) = (row[0], row[1], row[2]);
        assert_eq!((p, a, row[4]), (503, 1, 3));
        assert!(matches!(b, 1 | -1) && seen.insert(b));
        assert_eq!(row[7], if b == 1 { 2 } else { 0 });
        assert_eq!(row[6] - row[7], 4);
        let (full, positive) = (row[10], row[13]);
        assert_eq!(row[8], full + row[11]);
        assert_eq!(row[14], full - positive);
        assert!(row[14] >= 0 && row[14] <= row[12] && row[12] <= full);
        // positive counts existence of any nonzero-x word, even when the
        // lexicographically first witness uses x=0.
        let min_full_gap = full - cap as i64;
        let min_positive_gap = positive - cap as i64;
        assert!(min_positive_gap > 0);
        println!("fixture,true,true,{words},{cap},{p},{a},{b},{full},{positive},{cap},{min_full_gap},{min_positive_gap}");
    }
    assert_eq!(seen, BTreeSet::from([-1, 1]));
}

fn main() {
    let csv = fs::read_to_string(env::args_os().nth(1).expect("expected interval.csv path"))
        .expect("read interval.csv");
    let direct = split_vectors();
    assert_eq!(direct.len(), 4 * (ARITY - 1));
    assert_eq!(direct.len(), 24);
    println!("case,first_distinct,no_opposites,abstract_words,abstract_vectors,p,a,b,full_hits,positive_only_hits,restricted_hit_cap,min_full_gap,min_positive_gap");
    // Four sign choices, two orders for the first two labels, then five
    // freely chosen labels. Dropping either restriction increases the counts.
    let expected_words = 4 * 2 * 2usize.pow((ARITY - 2) as u32);
    for (first, no_opp, n, w) in [
        (true, true, expected_words, 24),
        (false, true, 508, 28),
        (true, false, 8192, 60),
        (false, false, 16384, 64),
    ] {
        let (words, vectors) = count(first, no_opp);
        assert_eq!((words, vectors.len()), (n, w));
        if first && no_opp {
            assert_eq!(vectors, direct);
        } else {
            assert!(direct.is_subset(&vectors));
        }
        println!(
            "abstract,{first},{no_opp},{words},{},,,,,,,,",
            vectors.len()
        );
    }
    compare(&csv, expected_words, direct.len());
}
