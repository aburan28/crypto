use std::collections::{BTreeSet, HashSet};
const ROOT: [[i32; 3]; 9] = [
    [2, 0, 0],
    [0, 2, 0],
    [0, 0, 2],
    [1, 1, 0],
    [1, -1, 0],
    [1, 0, 1],
    [1, 0, -1],
    [0, 1, 1],
    [0, 1, -1],
];
fn dot(x: [i32; 3], y: [i32; 3]) -> i32 {
    (0..3).map(|i| x[i] * y[i]).sum()
}
fn main() {
    let mut orbit = Vec::new();
    for a in 1..=3 {
        for b in 1..=3 {
            if b == a {
                continue;
            }
            for mask in 0..8 {
                let p = [a, b, 6 - a - b];
                let x: [i32; 3] =
                    std::array::from_fn(|i| if mask >> i & 1 == 0 { p[i] } else { -p[i] });
                orbit.push(x);
            }
        }
    }
    assert_eq!(orbit.len(), 48);
    for (n, m) in [(7, 1), (13, 2), (21, 3)] {
        let mut totals = [0usize; 2];
        let mut parity = 0;
        let mut even = 0;
        for root in ROOT {
            let axis = root.iter().position(|&x| x != 0).unwrap();
            let long = dot(root, root) == 4;
            let flat = ROOT.iter().filter(|&&b| dot(root, b) == 0).count();
            assert_eq!(flat, if long { 4 } else { 2 });
            let mut dom = BTreeSet::new();
            for rho in &orbit {
                let mut shifts = HashSet::new();
                for k in -n..=n {
                    for i in -m..=m {
                        for j in -m..=m {
                            for h in -m..=m {
                                let q = [i, j, h];
                                let v: [i32; 3] =
                                    std::array::from_fn(|t| rho[t] + k * root[t] + q[t]);
                                if v.iter().sum::<i32>() % 2 != 0 {
                                    parity += 1;
                                    continue;
                                }
                                even += 1;
                                let mut key = v;
                                for t in 0..3 {
                                    if t == axis {
                                        continue;
                                    }
                                    key[t] = root[axis] * (v[t] - rho[t])
                                        - root[t] * (v[axis] - rho[axis]);
                                    assert!(key[t].abs() <= 2 * m);
                                    assert_eq!(
                                        key[t] + root[t] * (v[axis] - rho[axis]),
                                        root[axis] * (v[t] - rho[t])
                                    );
                                }
                                shifts.insert(key);
                                if v[0] > v[1] && v[1] > v[2] && v[2] > 0 {
                                    dom.insert(v);
                                }
                            }
                        }
                    }
                }
                assert!(shifts.len() as i32 <= (4 * n + 2 * m + 1) * (4 * m + 1).pow(2));
            }
            let mut squared = 0u128;
            for v in &dom {
                let mut factors = 1u128;
                for r in ROOT {
                    let t = dot(r, *v);
                    assert!(t > 0);
                    assert!(
                        t <= if dot(r, root) == 0 {
                            2 * (m + 3)
                        } else {
                            4 * n + 2 * (m + 3)
                        }
                    );
                    factors *= t as u128;
                }
                assert_eq!(factors % 5760, 0);
                squared += (factors / 5760).pow(2);
            }
            assert!(squared > 0);
            totals[usize::from(long)] += dom.len();
        }
        assert!(parity > 0 && even > 0);
        println!("line={n} width={m} short and long dominant counts {totals:?}, odd excluded={parity}, even paths={even}");
    }
}
