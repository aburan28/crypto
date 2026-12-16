fn main() {
    // Widths in log2 units, shape coordinates are negative logarithms.
    let p = 20000i64;
    let mut total = [0; 2];
    let mut floor = 0;
    let mut clustered = 0;
    let mut isolated = 0;
    for t in [4012, 4152, 4596] {
        let f = 2 * t;
        let mut cuts = vec![0, 1, 91, 92, 93, 199, 200, 201, t - 1, t, t + 1, f - 1, f];
        cuts.extend((300..f).step_by(310));
        for &l in &cuts {
            for &r in &cuts {
                for &s in &cuts {
                    if l.min(r).min(s) != 0 {
                        continue;
                    }
                    for &j in &cuts {
                        if j < s {
                            continue;
                        }
                        let a = l.min(j);
                        let b = r.min(s);
                        let c = l.min(s);
                        let m = a.max(b);
                        let d = l.max(j);
                        let e = r.max(s);
                        let x2 = d + j + s + e;
                        let k2 = 2 * m + 2 * s + x2;
                        let w2 = 2 * j + 4 * s + 2 * b + l + a + c + r;
                        assert_eq!(w2, k2 + b + c);
                        assert!(k2 * 9 >= w2 * 8 && k2 <= 2 * x2);
                        if [l, r, s, j].contains(&f) {
                            floor += 1;
                            assert!(w2 >= 2 * t)
                        }
                        if w2 < 2 * t {
                            continue;
                        }
                        if b.max(c) > 92 {
                            clustered += 1;
                            assert!(s > 92 && l.max(r) > 92)
                        } else {
                            assert!(k2 >= 2 * t - 92);
                            if l.max(r).max(s) <= 200 {
                                isolated += 1;
                                assert!(x2 >= k2 - 800);
                            }
                        }
                        let q2 = 2 * p - x2;
                        assert!(q2 > p * 16 / 100 && q2 * 261 <= 2 * p * 251);
                        let (l1, l2, l3, shear) = if r <= j {
                            total[0] += 1;
                            (p / 2 - e, p - j - s, 3 * p / 2 - d - j - s, None)
                        } else {
                            total[1] += 1;
                            let (v, w) = (d + j + s, r + 2 * s);
                            (
                                p / 2 - j,
                                p - v.min(w) + s,
                                3 * p / 2 - v.max(w),
                                Some(p / 2 - s),
                            )
                        };
                        assert!(l1 > 0 && 2 * l2 >= q2 && 2 * l3 >= q2);
                        assert!(l1 + l3 >= q2);
                        if let Some(z) = shear {
                            assert!(l2 + l3 >= q2 + z);
                        }
                        assert!(q2 * 261 < 2 * 251 * (l1 + l2));
                        assert_eq!(2 * (l1 + l2 + l3 + j - m) - q2, 4 * p - k2);
                    }
                }
            }
        }
    }
    assert!(total.iter().all(|&n| n > 0) && isolated > 0 && floor > 0 && clustered > 0);
    println!("ordinary and sheared shapes {total:?}, floor {floor}, outside cutoff {clustered}, isolated size constraints {isolated}");
    // A single short chord with j=p^(-.2), l=r=s=1 has K=x=j.
    // At g=9 loss is 1/13. Compare to .133.
    assert!(13 * (4000 - 2660) > p - 4000 && 13 * (4000 - 2660) < p - 2000);
    println!("single short chord passes at actual x and fails at sqrt(K)");
}
