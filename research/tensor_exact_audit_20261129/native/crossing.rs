// Independent finite check of the integral crossing factorizations in EXACT.md.
// Standalone Rust: no crypto library or tensor-contraction implementation imported.

fn bit(word: usize, pos: usize) -> usize {
    (word >> (2 * pos)) & 3
}

fn local(flat: usize, row: usize, col: usize, swap: bool) -> i64 {
    let (x, y, u, v) = if flat == 0 {
        (row >> 1, row & 1, col >> 1, col & 1)
    } else {
        (row >> 1, col >> 1, row & 1, col & 1)
    };
    if swap {
        (x == v && y == u) as i64
    } else {
        (x == u && y == v) as i64
    }
}

fn basis(flat: usize) -> ([[i64; 4]; 4], [[i64; 4]; 4]) {
    let mut b = [[0; 4]; 4];
    let mut inverse = [[0; 4]; 4];
    if flat == 0 {
        // Columns: e00, e11, e01+e10, e01.
        b[0][0] = 1;
        b[3][1] = 1;
        b[1][2] = 1;
        b[2][2] = 1;
        b[1][3] = 1;
        inverse[0][0] = 1;
        inverse[1][3] = 1;
        inverse[2][2] = 1;
        inverse[3][1] = 1;
        inverse[3][2] = -1;
    } else {
        // Columns: e01, e10, e00-e11, e00.
        b[1][0] = 1;
        b[2][1] = 1;
        b[0][2] = 1;
        b[3][2] = -1;
        b[0][3] = 1;
        inverse[0][1] = 1;
        inverse[1][2] = 1;
        inverse[2][3] = -1;
        inverse[3][0] = 1;
        inverse[3][3] = 1;
    }
    for r in 0..4 {
        for c in 0..4 {
            let product: i64 = (0..4).map(|k| b[r][k] * inverse[k][c]).sum();
            assert_eq!(product, (r == c) as i64);
        }
    }
    (b, inverse)
}

fn tensor_entry(matrix: &[[i64; 4]; 4], len: usize, row: usize, col: usize) -> i64 {
    (0..len).map(|i| matrix[bit(row, i)][bit(col, i)]).product()
}

fn piece(flat: usize, len: usize, j: usize, row: usize, col: usize) -> i64 {
    let mut coefficients = vec![0i64; len + 1];
    coefficients[0] = 1;
    for i in 0..len {
        let r = bit(row, i);
        let c = bit(col, i);
        let identity = local(flat, r, c, false);
        let difference = local(flat, r, c, true) - identity;
        for h in (0..=i + 1).rev() {
            coefficients[h] = coefficients[h] * identity
                + if h > 0 {
                    coefficients[h - 1] * difference
                } else {
                    0
                };
        }
    }
    coefficients[j]
}

fn selected(word: usize, len: usize, threshold: usize) -> bool {
    (0..len).filter(|&i| bit(word, i) == 3).count() >= threshold
}

fn main() {
    let mut pieces = 0usize;
    let mut crossing_entries = 0usize;
    let mut mutation_rejected = false;
    for flat in 0..2 {
        let (b, inverse) = basis(flat);
        for len in 1..=3 {
            let n = 4usize.pow(len as u32);
            for j in 0..=len {
                let threshold = if flat == 0 { j } else { len - j };
                let indices: Vec<usize> = (0..n).filter(|&w| selected(w, len, threshold)).collect();
                let mut a = vec![vec![0i64; indices.len()]; n];
                for row in 0..n {
                    for (k, &column) in indices.iter().enumerate() {
                        a[row][k] = (0..n)
                            .map(|v| piece(flat, len, j, row, v) * tensor_entry(&b, len, v, column))
                            .sum();
                    }
                }
                for row in 0..n {
                    for col in 0..n {
                        let expected = piece(flat, len, j, row, col);
                        let actual: i64 = indices
                            .iter()
                            .enumerate()
                            .map(|(k, &index)| a[row][k] * tensor_entry(&inverse, len, index, col))
                            .sum();
                        assert_eq!(
                            actual, expected,
                            "flat={flat} len={len} j={j} row={row} col={col}"
                        );
                        pieces += 1;
                    }
                }
                // Mutation control: delete one retained basis column that is actually needed.
                if len == 1 && j == 0 && flat == 0 {
                    let bad = &indices[..indices.len() - 1];
                    mutation_rejected = (0..n).any(|row| {
                        (0..n).any(|col| {
                            let actual: i64 = bad
                                .iter()
                                .enumerate()
                                .map(|(k, &index)| {
                                    a[row][k] * tensor_entry(&inverse, len, index, col)
                                })
                                .sum();
                            actual != piece(flat, len, j, row, col)
                        })
                    });
                }
                println!(
                    "flat={} len={} j={} width={}",
                    if flat == 0 { "row" } else { "column" },
                    len,
                    j,
                    indices.len()
                );
            }
            for row in 0..n {
                for col in 0..n {
                    let actual: i64 = (0..=len).map(|j| piece(flat, len, j, row, col)).sum();
                    let direct: i64 = (0..len)
                        .map(|i| local(flat, bit(row, i), bit(col, i), true))
                        .product();
                    assert_eq!(actual, direct);
                    crossing_entries += 1;
                }
            }
        }
    }
    assert!(mutation_rejected);
    println!("PASS piece_entries={pieces} crossing_entries={crossing_entries} mutation_rejected={mutation_rejected}");
}
