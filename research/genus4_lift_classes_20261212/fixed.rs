//! Count fixed classes without following orbits. Use forward images
//! of generators and solve the diagonal congruences by binary rank.
use crate::{ambient, points::*};

fn solutions(rows: &mut [usize], n: usize) -> usize {
    // Each row has n coefficients and one augmented bit in position n.
    let mut rank = 0;
    for i in 0..n {
        if let Some(j) = (rank..rows.len()).find(|&j| rows[j] >> i & 1 == 1) {
            rows.swap(rank, j);
            let pivot = rows[rank];
            for r in &mut rows[rank + 1..] {
                if *r >> i & 1 == 1 {
                    *r ^= pivot;
                }
            }
            rank += 1;
        }
    }
    if rows[rank..].iter().any(|&r| r != 0) {
        0
    } else {
        1 << (n - rank)
    }
}
pub fn count(c: &Chart, tab: &Table, d: usize, anchor: u32) -> usize {
    let b = ambient::decode(anchor);
    let n = c.q.len();
    let mut rows = vec![0; n];
    let twist = if d % 2 == 1 { 3 } else { 1 };
    for (i, &x) in c.q.iter().enumerate() {
        let y = power(&tab.f, x, d);
        let defect = (ambient::value(&b, y, y) + 4 * 3 - twist * ambient::value(&b, x, x)) % 4;
        let bit = if n == 3 && i == 0 {
            defect & 1
        } else {
            assert_eq!(defect % 2, 0);
            defect / 2
        };
        let mut row = usize::from(bit) << n;
        // Evaluate one pure diagonal correction at x and F^d x.
        for j in 0..n {
            let norm = |p: u8| {
                let t = coeff(c.qi[p as usize], n, j);
                t * t * (if n == 3 && j == 0 { 1 } else { 2 })
            };
            let change = (norm(y) + 12 - norm(x) % 4) % 4;
            let v = if n == 3 && i == 0 {
                change & 1
            } else {
                assert_eq!(change % 2, 0);
                change / 2
            };
            row |= usize::from(v) << j;
        }
        rows[i] = row;
    }
    solutions(&mut rows, n)
}
