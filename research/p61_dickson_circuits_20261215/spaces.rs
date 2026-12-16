// All subspaces in dimension four over F_17. Check the projected capacities
// by direct membership in each row space, including mixed and pure vectors.
type Row = [i32; 4];
const P: i32 = 17;
fn vectors() -> Vec<Row> {
    let mut v = Vec::new();
    for mut index in 0..15i32.pow(4) {
        let x = std::array::from_fn(|_| {
            let i = index % 15 - 7;
            index /= 15;
            i
        });
        let norm: i32 = x.iter().map(|y| y.abs()).sum();
        if norm <= 7 && norm % 2 == 1 && !x.iter().any(|y| y.abs() == 7) {
            v.push(x);
        }
    }
    v
}
// Count all signed vectors by growing an extra coordinate at each step.
fn cap(d: usize, k: usize) -> usize {
    let mut n = [1usize; 8];
    for _ in 0..d {
        for j in (1..=k).rev() {
            n[j] += 2 * n[..j].iter().sum::<usize>();
        }
    }
    n[k] - 1 - if k == 7 { 2 * d } else { 0 }
}
fn projected(rows: &[Row], col: usize) -> usize {
    let first = rows.iter().find(|v| v[col] != 0 || v[col + 1] != 0);
    if let Some(x) = first {
        1 + usize::from(
            rows.iter()
                .any(|y| (x[col] * y[col + 1] - x[col + 1] * y[col]) % P != 0),
        )
    } else {
        0
    }
}
fn main() {
    let v = vectors();
    println!("rank,rows,spaces,incidences,split_stricter,split_tight");
    for d in 0..=4 {
        let (mut spaces, mut incidences, mut stricter, mut tight) = (0, 0, 0, 0);
        for mask in (0usize..16).filter(|m| m.count_ones() as usize == d) {
            let pivots: Vec<usize> = (0..4).filter(|j| mask >> j & 1 == 1).collect();
            let free: Vec<usize> = (0..4).filter(|j| mask >> j & 1 == 0).collect();
            let mut slots = Vec::new();
            let mut rows = vec![[0; 4]; d];
            for (i, &p) in pivots.iter().enumerate() {
                rows[i][p] = 1;
                for &j in &free {
                    if j > p {
                        slots.push((i, j));
                    }
                }
            }
            for mut key in 0..P.pow(slots.len() as u32) {
                spaces += 1;
                for &(i, j) in &slots {
                    rows[i][j] = key % P;
                    key /= P;
                }
                let (a, c) = (projected(&rows, 0), projected(&rows, 2));
                assert_eq!(pivots.iter().filter(|&&p| p < 2).count(), a);
                let (mut inside, mut outside) = (0, 0);
                'next: for x in &v {
                    let mut supported = true;
                    for &j in &free {
                        let mut rem = x[j];
                        for (i, &p) in pivots.iter().enumerate() {
                            rem -= x[p] * rows[i][j];
                        }
                        if rem % P != 0 {
                            continue 'next;
                        }
                        supported &= x[j] == 0;
                    }
                    if supported {
                        inside += 1;
                    } else {
                        outside += 1;
                    }
                }
                assert!(inside <= cap(2 * d - a - c, 7) && outside <= cap(d, 6));
                let bound = cap(2 * d - a - c, 7) + cap(d, 6);
                assert!(2 * cap(2 * d - a - c, 7) <= cap(2 * (d - a), 7) + cap(2 * (d - c), 7));
                assert!(inside + outside <= cap(d, 7));
                stricter += usize::from(bound < cap(d, 7));
                tight += usize::from(bound == inside + outside);
                incidences += inside + outside;
            }
        }
        // Symmetry: a fixed nonzero vector lies on a known fraction of spaces.
        assert_eq!(
            incidences * (17usize.pow(4) - 1),
            v.len() * spaces * (17usize.pow(d as u32) - 1)
        );
        assert_eq!(spaces, [1, 5220, 89030, 5220, 1][d]);
        println!("{d},{},{spaces},{incidences},{stricter},{tight}", v.len());
    }
}
