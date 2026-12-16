// Compare two independent exact calculations for the fresh-anchor policy.
// Cyclic domains through seven only. One common translation is fixed.
const SCALE: i128 = 420 * 420 * 420 * 420;
const CHOOSE: [[i128; 5]; 5] = [
    [1, 0, 0, 0, 0],
    [1, 1, 0, 0, 0],
    [1, 2, 1, 0, 0],
    [1, 3, 3, 1, 0],
    [1, 4, 6, 4, 1],
];

fn main() {
    println!("order,leaves,supports,normalized_tuples,states,tail_checks,strict_tail_checks");
    for r in 2i128..=7 {
        let supports = (1u16 << r) - 1;
        for n in 1usize..=4 {
            let tuples = r.pow(n as u32 - 1);
            let mut states = 0;
            let mut strict = 0;
            for set in 1..=supports {
                let s = i128::from(set.count_ones());
                let mut wait = 0;
                let mut inverse = [0i128; 5];
                let mut power = [[0i128; 5]; 5];
                for mut code in 0..tuples {
                    let mut hit = [0usize; 7];
                    let mut prices = [[0i128; 4]; 7];
                    let mut covered = 0u16;
                    for i in 0..n {
                        let y = code % r;
                        code /= r;
                        for x in 0..r {
                            let difference = (y - x).rem_euclid(r);
                            prices[x as usize][i] = 1 + difference;
                            if set & (1 << difference) != 0 {
                                hit[x as usize] |= 1 << i;
                            }
                        }
                        // Separate calculation on the reflected support.
                        for z in 0..r {
                            if set & (1 << z) != 0 {
                                covered |= 1 << (y - z).rem_euclid(r);
                            }
                        }
                        let size = i128::from(covered.count_ones());
                        inverse[i + 1] += SCALE * r / size;
                        for t in 1..=4 {
                            power[i + 1][t] += (r - size).pow(t as u32);
                        }
                    }
                    // State = leaves still awaiting a first match. Sum over
                    // every possible next anchor, then remove self-loops.
                    let mut dp = [[0i128; 3]; 16];
                    for mask in 1usize..1 << n {
                        states += 1;
                        let mut exits = 0;
                        let mut total = [0; 3]; // anchors, tests, weighted tests
                        for x in 0..r as usize {
                            total[0] += SCALE;
                            for i in 0..n {
                                if mask & (1 << i) != 0 {
                                    total[1] += SCALE;
                                    total[2] += prices[x][i] * SCALE;
                                }
                            }
                            let next = mask & !hit[x];
                            if next != mask {
                                exits += 1;
                                for (dest, &add) in total.iter_mut().zip(dp[next].iter()) {
                                    *dest += add;
                                }
                            }
                        }
                        assert!(exits > 0);
                        dp[mask] = total.map(|value| {
                            assert_eq!(value % exits, 0);
                            value / exits
                        });
                        let count = i128::from(mask.count_ones());
                        assert_eq!(s * dp[mask][1], SCALE * count * r);
                        assert_eq!(2 * s * dp[mask][2], SCALE * count * r * (r + 1));
                    }
                    wait += dp[(1 << n) - 1][0];
                }
                // Joint survival of j specified leaves after t rounds, or its
                // sum over t, determines the maximum by inclusion-exclusion.
                let mut alternate = 0;
                for j in 1..=n {
                    let sign = if j % 2 == 1 { 1 } else { -1 };
                    alternate += sign * CHOOSE[n][j] * inverse[j];
                }
                assert_eq!(wait, alternate);
                for t in 1..=4 {
                    let mut tail = 0;
                    for j in 1..=n {
                        let sign = if j % 2 == 1 { 1 } else { -1 };
                        tail += sign * CHOOSE[n][j] * power[j][t];
                    }
                    let all = r.pow(t as u32);
                    let miss = (r - s).pow(t as u32);
                    let lhs = tail * all.pow(n as u32 - 1);
                    let rhs = tuples * (all.pow(n as u32) - (all - miss).pow(n as u32));
                    assert!(lhs <= rhs);
                    strict += usize::from(lhs < rhs);
                }
            }
            println!("{r},{n},{supports},{},{states},{},{strict}",
                tuples * i128::from(supports), 4 * u32::from(supports));
        }
    }
}
