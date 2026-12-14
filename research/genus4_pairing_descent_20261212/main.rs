//! Exact enumeration of finite pairings. No external crates.
#[cfg(test)]
mod controls;
mod forms;
mod tables;
use forms::*;
use std::collections::BTreeSet;

#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
struct Count {
    all: u32,
    perfect: u32,
}
impl Count {
    fn add(&mut self, perfect: bool) {
        self.all += 1;
        self.perfect += u32::from(perfect);
    }
}
type Census = [[Count; 4]; 3];
const NAMES: [&str; 3] = ["symmetric", "skew", "alternating"];

fn verify_previous(found: &[BTreeSet<Matrix>; 3]) {
    let mut predicted: [BTreeSet<Matrix>; 3] = Default::default();
    let mut distinct = BTreeSet::new();
    let mut odd = 0;
    for code in 0..=255u8 {
        for a in 0..=1 {
            for b in 0..=1 {
                let m = previous(code, a, b);
                assert!(distinct.insert(m));
                let [p, q, r, s, t] = unpack(code);
                odd += usize::from(r % 2 == 1);
                let sym = a == s && r == 2 * ((p + t) % 2);
                let skew = a == s && p % 2 == 0 && r == 2 * ((q + t) % 2);
                for (i, yes) in [sym, skew, skew && p == 0 && b == 0]
                    .into_iter()
                    .enumerate()
                {
                    if yes {
                        assert!(predicted[i].insert(m));
                    }
                }
            }
        }
    }
    for (i, set) in predicted.iter().enumerate() {
        assert_eq!(
            set.symmetric_difference(&found[i]).next(),
            None,
            "{}",
            NAMES[i]
        );
    }
    let [s, k, a] = found.each_ref().map(|set| set.len());
    let reference = include_str!("fixtures/degree-one.txt");
    assert!(reference
        .lines()
        .any(|l| l == format!("pairs=8192 equivariant={} perfect={odd}", distinct.len())));
    assert!(reference
        .lines()
        .any(|l| l == format!("symmetric={s} skew={k} alternating={a} (overlapping tests)")));
    println!("degree-one sets match #7956 exactly: {s} {k} {a}");
}

fn census() -> Census {
    let actions = DEGREES.map(|d| BASIS.map(|x| unpack(power(x, trace, d))));
    assert_eq!(actions[3], BASIS.map(unpack));
    let mut sets: [BTreeSet<Matrix>; 3] = Default::default();
    let mut totals = Census::default();
    for skew in [false, true] {
        let bits = if skew { 18 } else { 21 };
        for word in 0..1 << bits {
            let m = decode(word, skew);
            let is_perfect = radical_point(&m).is_none();
            assert_eq!(is_perfect, perfect(&m));
            if skew {
                assert!(!is_perfect);
            }
            let flags =
                std::array::from_fn::<_, 4, _>(|i| fixed(&m, &actions[i], twist(DEGREES[i])));
            assert_eq!(flags[0], rational(&m, skew));
            assert_eq!(flags[1], quadratic(&m, skew));
            assert_eq!(flags[2], quartic(&m));
            assert!(flags[3] && flags.windows(2).all(|w| !w[0] || w[1]));
            let types = [!skew, skew, skew && zero_diagonal(&m)];
            for (j, yes) in types.into_iter().enumerate() {
                if !yes {
                    continue;
                }
                if flags[0] {
                    assert!(sets[j].insert(m));
                }
                for (i, ok) in flags.into_iter().enumerate() {
                    if ok {
                        totals[j][i].add(is_perfect);
                    }
                }
            }
        }
    }
    verify_previous(&sets);
    totals
}
fn report(totals: Census) {
    let expected = [
        [128, 1 << 12, 1 << 19, 1 << 21],
        [64, 1 << 11, 1 << 17, 1 << 18],
        [16, 1 << 8, 1 << 12, 1 << 13],
    ];
    let good = [0, 0, 1 << 16, 28 * 64 * 64 * 4];
    println!("type degree fixed perfect first first_perfect");
    for (j, row) in totals.into_iter().enumerate() {
        let mut prev = Count::default();
        for (i, x) in row.into_iter().enumerate() {
            assert_eq!(x.all, expected[j][i]);
            assert_eq!(x.perfect, if j == 0 { good[i] } else { 0 });
            println!(
                "{} {} {} {} {} {}",
                NAMES[j],
                DEGREES[i],
                x.all,
                x.perfect,
                x.all - prev.all,
                x.perfect - prev.perfect
            );
            prev = x;
        }
    }
}
fn main() {
    let table_path = std::env::args_os().nth(1).expect("output witness TSV path");
    report(census());
    let rows = tables::check();
    std::fs::write(table_path, rows).expect("write witness table");
}
