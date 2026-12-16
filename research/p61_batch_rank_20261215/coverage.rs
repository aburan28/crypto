// Finite cyclic sets only. Sum out the common translation of all anchors.
const LCM: u64 = 360_360; // divisible by all support sizes through 13

fn marks(r: u64) -> (usize, usize) {
    // Distinct endpoints for the leaves of a star, versus a three-cycle.
    let mut star = vec![0u64; r.pow(3) as usize];
    let mut cycle = star.clone();
    for mut code in 0..r.pow(4) {
        let [a, b, c, d] = std::array::from_fn(|_| {
            let x = code % r;
            code /= r;
            x
        });
        let encode = |x, y, z| (x + r * (y + r * z)) as usize;
        let diff = |x, y| (x + r - y) % r;
        star[encode(diff(b, a), diff(c, a), diff(d, a))] += 1;
        cycle[encode(diff(b, a), diff(c, b), diff(a, c))] += 1;
    }
    assert!(star.iter().all(|&v| v == r));
    for (i, &v) in cycle.iter().enumerate() {
        let i = i as u64;
        let sum = i % r + i / r % r + i / (r * r);
        assert_eq!(v, if sum % r == 0 { r * r } else { 0 });
    }
    (star.len(), cycle.iter().filter(|&&v| v != 0).count())
}

fn main() {
    println!("order,anchors,supports,normalized_tuples,strict_bounds,repeats,star_outputs,cycle_outputs");
    for r in (3u64..=13).step_by(2) {
        let (star, cycle) = marks(r);
        for k in 1..=4u32 {
            let supports = (1u64 << (r / 2)) - 1;
            let tuples = r.pow(k - 1);
            let mut strict = 0;
            let mut repeats = 0;
            for mask in 1..=supports {
                let mut shifts = Vec::new();
                for i in 1..=r / 2 {
                    if mask & (1 << (i - 1)) != 0 {
                        shifts.extend([i, r - i]);
                    }
                }
                let s = shifts.len() as u64;
                let m = u64::from(k);
                let mut inverse = 0;
                let mut second = 0;
                for mut code in 0..tuples {
                    let mut seen = 0u64;
                    let mut count = [0u64; 13];
                    // Last coordinate is fixed at zero.
                    for _ in 0..k {
                        let a = code % r;
                        code /= r;
                        seen |= 1 << a;
                        for y in &shifts {
                            count[((a + y) % r) as usize] += 1;
                        }
                    }
                    repeats += u64::from(seen.count_ones() < k);
                    let hit = count.iter().filter(|&&v| v != 0).count() as u64;
                    let squares: u64 = count.iter().map(|v| v * v).sum();
                    assert_eq!(count.iter().sum::<u64>(), m * s);
                    assert!(hit * squares >= (m * s).pow(2));
                    assert_eq!(LCM % hit, 0);
                    inverse += r * (LCM / hit);
                    second += squares;
                }
                assert_eq!(r * second, tuples * m * s * (r + (m - 1) * s));
                let lhs = inverse * m * s;
                let rhs = tuples * LCM * (r + (m - 1) * s);
                assert!(lhs <= rhs);
                strict += u64::from(lhs < rhs);
            }
            assert_eq!(repeats == 0, k == 1);
            println!("{r},{k},{supports},{},{strict},{repeats},{star},{cycle}", supports * tuples);
        }
    }
}
