// Two possible tests at each position. Compress identical union masks, keeping
// their exact schedule multiplicities. Free routing always takes the best test.
fn main() {
    println!("domain,schedules,credit_cases,packing_equalities,draw_equalities");
    for n in 1u64..=4 {
        let mut schedules = 0;
        let mut cases = 0;
        let mut sharp = 0;
        let mut balanced = 0;
        for m in 1..=n {
            let masks: Vec<_> = (0u64..1 << n)
                .filter(|x| u64::from(x.count_ones()) <= m)
                .collect();
            let mut pairs = vec![0u64; 1 << n];
            for &a in &masks {
                for &b in &masks {
                    pairs[(a | b) as usize] += 1;
                }
            }
            let mut accounted = 0;
            let capacity = 2 * m;
            for len in 1..=3 {
                for mut code in 0u64..1 << (len * n) {
                    let mut seen = 0;
                    let mut ways = 1;
                    let mut earliest = Vec::new();
                    for j in 1..=len {
                        let mask = code & ((1 << n) - 1);
                        code >>= n;
                        ways *= pairs[mask as usize];
                        for _ in 0..(mask & !seen).count_ones() {
                            earliest.push(j);
                        }
                        seen |= mask;
                    }
                    if ways == 0 {
                        continue;
                    }
                    accounted += ways;
                    let mut paid = 0;
                    for (i, j) in earliest.iter().enumerate() {
                        paid += j;
                        let a = i as u64 + 1;
                        // At fixed credit count, taking the earliest a inputs
                        // minimizes paid visits. All other inputs cost zero probes.
                        let bound = a * (a + capacity);
                        assert!(2 * capacity * paid >= bound);
                        let lhs = capacity * (2 * (n + paid) - a).pow(2);
                        let rhs = 8 * n * a * a;
                        assert!(lhs >= rhs);
                        cases += ways;
                        sharp += ways * u64::from(2 * capacity * paid == bound);
                        balanced += ways * u64::from(lhs == rhs);
                    }
                }
            }
            let k = (masks.len() as u64).pow(2);
            assert_eq!(accounted, k + k * k + k * k * k);
            schedules += accounted;
        }
        println!("{n},{schedules},{cases},{sharp},{balanced}");
    }
}
