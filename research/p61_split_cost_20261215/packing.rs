// Tiny uniform domains. Each mask is a possible positive set for one probe.
// Directly count visits for each input, then compare with first-hit packing.
#[derive(Default)]
struct Totals {
    lists: u64,
    cases: u64,
    strict: u64,
    sharp: u64,
    with_false: u64,
}

fn check(n: u32, m: u32, masks: &[u32], totals: &mut Totals) {
    totals.lists += 1;
    let mut visits = 0;
    let mut hits = 0u32;
    for x in 0..n {
        for &mask in masks {
            visits += 1;
            if mask & (1 << x) != 0 {
                hits += 1;
                break;
            }
        }
    }
    // The cheapest order packs up to m first positives at each visit.
    let t = hits.div_ceil(m);
    let packed = n * t - m * t * t.saturating_sub(1) / 2;
    assert!(visits >= packed);
    for s in 1..=n {
        // Greatest credit consistent with both the hits and support size.
        // If overlap or actual credit is smaller the RHS only decreases.
        let credit = hits.min(s);
        let rhs = credit * (2 * n - s + m);
        assert!(2 * m * visits >= rhs);
        totals.cases += 1;
        if 2 * m * visits == rhs {
            assert!(credit > 0);
            totals.sharp += 1;
        } else {
            totals.strict += 1;
        }
        totals.with_false += u64::from(hits > s);
    }
}

fn main() {
    println!("domain,lists,support_cases,strict,sharp,forced_false_positive");
    for n in 1..=7 {
        let mut z = Totals::default();
        for m in 1..=n {
            let masks: Vec<u32> = (0..(1u32 << n))
                .filter(|x| x.count_ones() <= m)
                .collect();
            for &a in &masks {
                check(n, m, &[a], &mut z);
                for &b in &masks {
                    check(n, m, &[a, b], &mut z);
                    for &c in &masks {
                        check(n, m, &[a, b, c], &mut z);
                    }
                }
            }
        }
        assert_eq!(z.strict + z.sharp, z.cases);
        assert!(z.sharp > 0 && z.strict > 0);
        if n > 1 {
            assert!(z.with_false > 0);
        }
        println!("{n},{},{},{},{},{}", z.lists, z.cases, z.strict, z.sharp, z.with_false);
    }
}
