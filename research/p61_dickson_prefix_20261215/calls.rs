// Query inventory only. No endpoint arithmetic and no time model.
const Q: usize = 972;

fn main() {
    // Cost a depth-10 binary tree on 972 signed labels. Any tenth
    // test sees a singleton half. Charge all ten tests at every stage.
    let depth = Q.next_power_of_two().trailing_zeros() as usize;
    assert_eq!(depth, 10);
    let mut longest = 0;
    for rank in 0..Q {
        let (mut lo, mut hi) = (0, Q);
        let mut path = 0;
        while hi - lo > 1 {
            path += 1;
            let mid = (lo + hi) / 2;
            if path == depth {
                assert_eq!(mid - lo, 1);
            }
            if rank < mid {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        assert_eq!(rank, lo);
        longest = longest.max(path);
    }
    assert_eq!(longest, depth);
    let b = Q / 2;
    let keys = b + b * b + b + 2 * b * (b - 1) + 4 * b * (b - 1) * (b - 2) / 6;
    assert_eq!(keys, 76_764_348);
    assert_eq!(16 * keys, 1_228_229_568);
    println!("policy,k,a7,a6,a5,a4,large,small,extra_dictionary");
    for (name, exact, doubled, expected) in [
        ("mixed", false, false, [9, 10, 10, 10]),
        ("legal", true, false, [9, 19, 12, 10]),
        ("legal_double", true, true, [9, 28, 31, 21]),
    ] {
        let mut tally = [0; 8];
        let mut extras = 0;
        for k in 0..7 {
            let mut c = [0; 8];
            let mut dictionary = 0;
            if k == 0 && exact {
                c[5] += 1; // U_5(t), reused across masks
                dictionary = Q + 1; // U_3(t-2a) and signed net at t
            }
            for level in 1..=depth {
                let singleton = usize::from(level == depth);
                c[7 - k - singleton] += 1; // G_7
                if exact && k == 0 {
                    c[6 - singleton] += 1;
                } // doubled letter plus five
                if doubled && k < 6 {
                    c[6 - k - singleton] += 1; // G_6
                    if k == 0 {
                        c[5 - singleton] += 1;
                    } // doubled letter plus four
                }
            }
            emit(name, k.to_string(), c, dictionary);
            for i in 0..8 {
                tally[i] += c[i];
            }
            extras += dictionary;
        }
        assert_eq!([tally[7], tally[6], tally[5], tally[4]], expected);
        emit(name, "total".to_string(), tally, extras);
    }
}

fn emit(name: &str, k: String, c: [usize; 8], extras: usize) {
    let large: usize = c[4..].iter().sum();
    let small: usize = c[..4].iter().sum();
    println!(
        "{name},{k},{},{},{},{},{large},{small},{extras}",
        c[7], c[6], c[5], c[4]
    );
}
