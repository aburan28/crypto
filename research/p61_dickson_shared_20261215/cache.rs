// All nonzero draws modulo 13. Each shift gives an unordered key {x,-x}.
// The zero key is retained. Cost counts distinct keys under hindsight.
const P: usize = 13;
const D: usize = P - 1;
const K: usize = P / 2 + 1;

fn menus(shifts: &[usize]) -> [usize; D] {
    std::array::from_fn(|i| {
        let t = i + 1;
        shifts.iter().fold(0, |mask, &a| {
            let x = (t + P - a) % P;
            mask | (1 << x.min(P - x))
        })
    })
}

// Enumerate every key set. Repeated draws may share a key, so the minimum
// depends only on the subset of distinct draws present in the prefix.
fn prices(menu: &[usize; D]) -> Vec<usize> {
    let mut best = vec![K + 1; 1 << D];
    for keys in 0usize..1 << K {
        let mut covered = 0;
        for (i, &choices) in menu.iter().enumerate() {
            if choices & keys != 0 {
                covered |= 1 << i;
            }
        }
        let mut subset = covered;
        loop {
            best[subset] = best[subset].min(keys.count_ones() as usize);
            if subset == 0 {
                break;
            }
            subset = (subset - 1) & covered;
        }
    }
    assert_eq!(best[0], 0);
    assert!(best.iter().all(|&v| v <= K));
    best
}
fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn run(shifts: &[usize], n: usize) {
    let menu = menus(shifts);
    let best = prices(&menu);
    let m = shifts.len();
    for k in 0..K {
        assert!(menu.iter().filter(|&&s| s >> k & 1 != 0).count() <= 2 * m);
    }
    let words = D.pow(n as u32);
    let (mut exceptions, mut lengths, mut costs, mut early, mut failures) = (0, 0, 0, 0, 0);
    for mut code in 0..words {
        let mut draws = [0; 5];
        let mut counts = [0; K];
        for t in &mut draws[..n] {
            *t = code % D;
            code /= D;
            for (k, count) in counts.iter_mut().enumerate() {
                *count += menu[*t] >> k & 1;
            }
        }
        // Define exceptions over all n positions, including the unused suffix.
        let mut busy = 0;
        for (k, &count) in counts.iter().enumerate() {
            if count >= 4 {
                busy |= 1 << k;
            }
        }
        let exceptional = draws[..n].iter().filter(|&&t| menu[t] & busy != 0).count();
        exceptions += exceptional;
        let mut seen = 0;
        let mut charged = 0;
        for (i, &t) in draws[..n].iter().enumerate() {
            let repeated = seen >> t & 1 != 0;
            seen |= 1 << t;
            charged += usize::from(menu[t] & busy != 0);
            let price = best[seen];
            assert!(charged <= exceptional && 3 * price + charged >= i + 1);
            // Process the first repeated draw, then stop. Otherwise use all n.
            if repeated || i + 1 == n {
                lengths += i + 1;
                costs += price;
                early += usize::from(i + 1 < n);
                failures += usize::from(3 * price < i + 1);
                break;
            }
        }
    }
    let positions = n * words;
    let top = m * ((n - 1) * (n - 2) * (n - 3) / 6) * (2 * m).pow(3);
    let bottom = D.pow(3);
    let g = gcd(top, bottom);
    assert!(exceptions * bottom <= positions * top);
    assert!(lengths <= 3 * costs + exceptions && early > 0 && early < words);
    assert_eq!(failures > 0, n >= 4);
    if n == 3 {
        assert_eq!(exceptions, 0);
    }
    println!(
        "{P},{m},{n},{words},{early},{lengths},{costs},{exceptions},{positions},{},{},{failures}",
        top / g,
        bottom / g
    );
}
fn main() {
    println!("p,shifts,n,words,early_stops,prefix_checks,stopped_price_sum,exceptional_positions,positions,bound_num,bound_den,uncorrected_stop_failures");
    run(&[1, 4], 3);
    run(&[1, 4], 4);
    run(&[1, 4], 5);
    run(&[1, 4, 7], 5);
}
