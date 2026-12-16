// Three independent draws. A menu is a bitset of compatible labels.
// The zero menu means the draw is blank. Labels 0 and 4 repeat a row.
const D: usize = 6;
const V: usize = 5;
// Row 2 is row 0 plus row 1 modulo 17, with a wrap in coordinate 1.
const ROWS: [[i32; 3]; V] = [[1, 2, 3], [5, 16, 9], [6, 1, 12], [0, 0, 1], [1, 2, 3]];

fn cross(a: [i32; 3], b: [i32; 3]) -> [i32; 3] {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        (a[j] * b[k] - a[k] * b[j]).rem_euclid(17)
    })
}
fn pair(i: usize, j: usize) -> bool {
    cross(ROWS[i], ROWS[j]) == [0; 3]
}
fn triple(i: usize, j: usize, k: usize) -> bool {
    let normal = cross(ROWS[i], ROWS[j]);
    normal.iter().zip(ROWS[k]).map(|(x, y)| x * y).sum::<i32>() % 17 == 0
}

// Test every available pair of slots, then every full selection.
// One row alone cannot witness dependence because every row is nonzero.
fn possible(a: usize, b: usize, c: usize) -> bool {
    let labels = |s: usize| (0..V).filter(move |i| s & (1 << i) != 0);
    for (x, y) in [(a, b), (a, c), (b, c)] {
        for i in labels(x) {
            if labels(y).any(|j| pair(i, j)) {
                return true;
            }
        }
    }
    for i in labels(a) {
        for j in labels(b) {
            if labels(c).any(|k| triple(i, j, k)) {
                return true;
            }
        }
    }
    false
}
fn main() {
    assert!(ROWS.iter().all(|r| *r != [0; 3]));
    assert!(pair(0, 4) && triple(0, 1, 2) && !triple(0, 1, 3));
    let synthetic: [usize; D] = std::array::from_fn(|i| if i < V { 1 << i } else { 0 });
    // Group the purely synthetic cases by the number of active draws.
    let (mut pairs, mut triples) = (0usize, 0usize);
    for i in 0..V {
        for j in 0..V {
            pairs += usize::from(pair(i, j));
            for k in 0..V {
                triples += usize::from(triple(i, j, k));
            }
        }
    }
    let mixture = 3 * (D - V) * pairs + triples;
    let maps = D.pow(V as u32);
    let outcomes = D.pow(3);
    const M: usize = 1 << V;
    let can: Vec<usize> = (0..M * M * M)
        .map(|s| usize::from(possible(s % M, s / M % M, s / M / M)))
        .collect();
    let (mut strict, mut improvements, mut injective) = (0, 0, 0);
    let (mut low, mut high) = (outcomes, 0);
    for mut code in 0..maps {
        let mut real = [0usize; D];
        for label in 0..V {
            real[code % D] |= 1 << label;
            code /= D;
        }
        let counts: [usize; 4] = std::array::from_fn(|h| {
            let menus = |j| if j < h { synthetic } else { real };
            let mut n = 0;
            for x in menus(0) {
                for y in menus(1) {
                    for z in menus(2) {
                        n += can[x + M * y + M * M * z];
                    }
                }
            }
            n
        });
        for w in counts.windows(2) {
            assert!(w[0] <= w[1]);
            improvements += usize::from(w[0] < w[1]);
        }
        assert_eq!(counts[3], mixture);
        if real.iter().all(|m| m.count_ones() <= 1) {
            injective += 1;
            assert_eq!(counts, [mixture; 4]);
        }
        strict += usize::from(counts[0] < mixture);
        low = low.min(counts[0]);
        high = high.max(counts[0]);
    }
    assert!(strict > 0 && injective > 0);
    println!("endpoints,labels,draws,maps,outcomes_per_hybrid,comparisons,strict_steps,strict_maps,injective_maps,real_min,real_max,synthetic,active_pairs,active_triples");
    println!("{D},{V},3,{maps},{outcomes},{},{improvements},{strict},{injective},{low},{high},{mixture},{pairs},{triples}",3*maps);
}
