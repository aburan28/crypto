// Abstract retrospective menus only. Offering e_1 and e_j in the same
// position would change the endpoint under a map separating those axes.
// No endpoint constraint is imposed here. We count zero sums using every
// row in a prefix, which is only a sufficient test for linear dependence.
use std::collections::BTreeSet;

type Row = [i16; 9];
const ZERO: Row = [0; 9];

fn unit(i: usize) -> Row {
    let mut u = ZERO;
    u[i] = 1;
    u
}
fn add(a: Row, b: Row) -> Row {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: Row, b: Row) -> Row {
    std::array::from_fn(|i| a[i] - b[i])
}
fn norm(a: Row) -> i16 {
    a.iter().map(|v| v.abs()).sum()
}
fn choose(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    (1..=k).fold(1, |a, j| a * (n + 1 - j) / j)
}
fn catalog(b: usize) -> Vec<Row> {
    // Three signed tokens include the unit vectors by cancellation.
    let letters: Vec<_> = (0..b).flat_map(|i| [unit(i), sub(ZERO, unit(i))]).collect();
    let mut set = BTreeSet::new();
    for &x in &letters {
        for &y in &letters {
            for &z in &letters {
                set.insert(add(add(x, y), z));
            }
        }
    }
    assert_eq!(set.len(), 4 * b * (b * b + 2) / 3);
    assert!(set.iter().all(|&x| matches!(norm(x), 1 | 3)));
    set.into_iter().collect()
}

fn run(b: usize) {
    let xs = catalog(b);
    let a = xs.len();
    let e = unit(0);
    let minus = sub(ZERO, e);
    // The first row is X_1. At any later step the offset u-X_prev
    // uses only a past draw and a prescribed menu of unit vectors.
    let mut checks = 0;
    for &prev in &xs {
        for u in (0..b).map(unit).chain([minus]) {
            let offset = sub(u, prev);
            assert!(matches!(norm(offset), 0 | 2 | 4));
            for &x in &xs {
                let row = add(offset, x);
                assert!(matches!(norm(row), 1 | 3 | 5 | 7));
                assert_eq!(add(prev, row), add(x, u));
                checks += 1;
            }
        }
    }
    // The local identity covers arbitrary intermediate draws. Also sum
    // complete prefixes directly for a fixed intermediate path, exhausting
    // every switch pattern and every final draw at each checkpoint.
    let mut tests = 0;
    let (mut triples, mut all) = (0, 0);
    let (mut miss3, mut miss, mut total) = (1u128, 1u128, 1u128);
    for s in 0..b {
        let mut zero3 = vec![false; a];
        let mut zero = vec![false; a];
        for mask in 0usize..1 << s {
            let mut steps = vec![e; 3];
            let mut expected = ZERO;
            let h = mask.count_ones() as i16;
            expected[0] = 3 - h;
            for j in 1..=s {
                let switched = mask >> (j - 1) & 1 == 1;
                steps.extend([if switched { unit(j) } else { e }, minus]);
                expected[j] = i16::from(switched);
            }
            assert_eq!(1 + steps.len(), 4 + 2 * s);
            let last = steps.pop().unwrap();
            let mut sum = xs[0];
            for (i, u) in steps.iter().enumerate() {
                sum = add(sum, add(xs[i + 1], sub(*u, xs[i])));
            }
            let offset = sub(last, xs[steps.len()]);
            let mut favorable = 0;
            for (i, &x) in xs.iter().enumerate() {
                let actual = add(sum, add(x, offset));
                assert_eq!(actual, add(x, expected));
                tests += 1;
                if actual == ZERO {
                    assert!(!zero[i]);
                    zero[i] = true;
                    zero3[i] = h == 3;
                    favorable += 1;
                }
            }
            assert_eq!(favorable, usize::from(h <= 3));
        }
        let (mut n3, mut n) = (0, 0);
        for (i, x) in xs.iter().enumerate() {
            // The catalog norm bound rules out any additional nonzero axis.
            let h = x[1..=s].iter().filter(|&&v| v == -1).count() as i16;
            assert_eq!(zero3[i], h == 3);
            assert_eq!(zero[i], x[0] == h - 3);
            n3 += usize::from(zero3[i]);
            n += usize::from(zero[i]);
        }
        assert_eq!(n3, choose(s, 3));
        assert_eq!(n, (0..=3).map(|j| choose(s, j)).sum::<usize>());
        triples += n3;
        all += n;
        // Each checkpoint's event depends only on its own final draw.
        miss3 *= (a - n3) as u128;
        miss *= (a - n) as u128;
        total *= a as u128;
    }
    assert_eq!(triples, choose(b, 4));
    assert_eq!(all, (1..=4).map(|j| choose(b, j)).sum::<usize>());
    assert!(miss < miss3 && miss3 < total);
    println!("{b},{a},{checks},{tests},{triples},{all},{miss3},{miss},{total}");
}

fn main() {
    println!("axes,catalog,adjacent_checks,prefix_checks,three_events,all_events,three_miss_num,all_miss_num,denominator");
    for b in 4..=9 {
        run(b);
    }
}
