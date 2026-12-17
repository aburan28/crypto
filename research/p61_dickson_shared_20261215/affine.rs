// Exhaust F_17^4 using the RREF ordering of #8392 spaces.rs.
// Group the 96 signed vectors by their coordinates modulo each row space.
const P: i32 = 17;
type Row = [i32; 4];
fn choose(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    (1..=k).fold(1, |a, i| a * (n + 1 - i) / i)
}
fn ball(d: usize, h: usize) -> usize {
    // Choose active coordinates, independent signs and positive sizes.
    (0..=h.min(d))
        .map(|i| (1 << i) * choose(d, i) * choose(h, i))
        .sum()
}
fn odd3(d: usize) -> usize {
    ball(d, 3) - ball(d, 2) + ball(d, 1) - 1
}
fn projected(rows: &[Row], j: usize) -> usize {
    let Some(x) = rows.iter().find(|v| v[j] != 0 || v[j + 1] != 0) else {
        return 0;
    };
    1 + usize::from(
        rows.iter()
            .any(|y| (x[j] * y[j + 1] - x[j + 1] * y[j]) % P != 0),
    )
}

#[derive(Default)]
struct Counts {
    spaces: usize,
    cosets: usize,
    occupied: usize,
    mass: usize,
    linear_mass: usize,
    max_total: usize,
    max_inside: usize,
    max_outside: usize,
    odd_fail: usize,
    inside_fail: usize,
    outside_fail: usize,
}
fn main() {
    let mut catalog = vec![];
    for mut code in 0..7i32.pow(4) {
        let x: Row = std::array::from_fn(|_| {
            let z = code % 7 - 3;
            code /= 7;
            z
        });
        if matches!(x.iter().map(|a| a.abs()).sum::<i32>(), 1 | 3) {
            catalog.push(x);
        }
    }
    assert_eq!(catalog.len(), 96);
    assert_eq!(catalog.len(), odd3(4));
    let mut witness = false;
    println!("dimension,spaces,cosets,occupied,incidences,max_total,max_inside,max_outside,odd3_fail,inside_odd3_fail,outside_odd2_fail");
    for d in 0..=4 {
        let mut s = Counts::default();
        let size = 17usize.pow((4 - d) as u32);
        let mut bins = vec![[0usize; 2]; size];
        for mask in (0usize..16).filter(|m| m.count_ones() as usize == d) {
            let pivots: Vec<_> = (0..4).filter(|j| mask >> j & 1 == 1).collect();
            let free: Vec<_> = (0..4).filter(|j| mask >> j & 1 == 0).collect();
            let mut rows = vec![[0; 4]; d];
            let mut slots = vec![];
            for (i, &j) in pivots.iter().enumerate() {
                rows[i][j] = 1;
                for &k in &free {
                    if k > j {
                        slots.push((i, k));
                    }
                }
            }
            for mut code in 0..P.pow(slots.len() as u32) {
                for &(i, j) in &slots {
                    rows[i][j] = code % P;
                    code /= P;
                }
                let (a, c) = (projected(&rows, 0), projected(&rows, 2));
                assert_eq!(a, pivots.iter().filter(|&&j| j < 2).count());
                assert!(a + c >= d);
                let k = 2 * d - a - c;
                bins.fill([0; 2]);
                for x in &catalog {
                    let mut key = 0;
                    let mut outside = false;
                    for &j in &free {
                        let mut y = x[j];
                        for (i, &pivot) in pivots.iter().enumerate() {
                            y -= x[pivot] * rows[i][j];
                        }
                        key = key * 17 + y.rem_euclid(P) as usize;
                        outside |= x[j] != 0;
                    }
                    bins[key][usize::from(outside)] += 1;
                }
                // e_1 + span(e_1+e_3): only e_1 itself is inside the
                // pivot support. The three outside points have parameters
                // -2,-1,1. The residual dimension k is zero.
                if rows == [[1, 0, 1, 0]] {
                    assert_eq!(k, 0);
                    assert_eq!(bins[16 * 17], [1, 3]);
                    witness = true;
                }
                s.spaces += 1;
                s.cosets += size;
                let (total_cap, inside_cap, outside_cap) = (ball(d, 3), ball(k, 3), ball(d, 2));
                for (key, &[inside, outside]) in bins.iter().enumerate() {
                    let total = inside + outside;
                    if total == 0 {
                        continue;
                    }
                    assert!(total <= total_cap && inside <= inside_cap && outside <= outside_cap);
                    s.occupied += 1;
                    s.mass += total;
                    if key == 0 {
                        s.linear_mass += total;
                    }
                    s.max_total = s.max_total.max(total);
                    s.max_inside = s.max_inside.max(inside);
                    s.max_outside = s.max_outside.max(outside);
                    s.odd_fail += usize::from(total > odd3(d));
                    s.inside_fail += usize::from(inside > odd3(k));
                    s.outside_fail += usize::from(outside > 2 * d);
                }
            }
        }
        assert_eq!(s.spaces, [1, 5220, 89030, 5220, 1][d]);
        assert_eq!(s.mass, 96 * s.spaces);
        assert_eq!(
            s.linear_mass * (17usize.pow(4) - 1),
            s.mass * (17usize.pow(d as u32) - 1)
        );
        print!("{d}");
        for x in [
            s.spaces,
            s.cosets,
            s.occupied,
            s.mass,
            s.max_total,
            s.max_inside,
            s.max_outside,
            s.odd_fail,
            s.inside_fail,
            s.outside_fail,
        ] {
            print!(",{x}");
        }
        println!();
    }
    assert!(witness);
}
