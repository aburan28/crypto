// Deterministic binary support controls. All ranks are over F_2.
type Edge = (usize, usize, bool); // row, column, marked

fn rank(mut rows: Vec<Vec<u64>>, cols: usize) -> usize {
    let mut pivots = 0;
    for c in 0..cols {
        let k = c / 64;
        let bit = 1u64 << (c % 64);
        let Some(i) = (pivots..rows.len()).find(|&i| rows[i][k] & bit != 0) else {
            continue;
        };
        rows.swap(pivots, i);
        let (top, rest) = rows.split_at_mut(pivots + 1);
        for row in rest {
            if row[k] & bit != 0 {
                for (a, b) in row[k..].iter_mut().zip(&top[pivots][k..]) {
                    *a ^= b;
                }
            }
        }
        pivots += 1;
    }
    pivots
}

#[derive(Default)]
struct Stats {
    cases: usize,
    edges: usize,
    marked: usize,
    live: usize,
    max_degree: usize,
    squares: usize,
    ranks: usize,
    marked_ranks: usize,
    drops: usize,
}

impl Stats {
    fn check(&mut self, n: usize, m: usize, edges: &[Edge]) -> (usize, usize) {
        let mut full = vec![vec![0u64; m.div_ceil(64)]; n];
        let mut sub = full.clone();
        let mut row_degree = vec![0usize; n];
        let mut marked_rows = vec![0usize; n];
        let mut full_cols = vec![0usize; m];
        let mut col_degree = vec![0usize; m];
        for &(i, j, marked) in edges {
            let bit = 1u64 << (j % 64);
            assert_eq!(full[i][j / 64] & bit, 0);
            full[i][j / 64] |= bit;
            row_degree[i] += 1;
            full_cols[j] += 1;
            if marked {
                sub[i][j / 64] |= bit;
                marked_rows[i] += 1;
                col_degree[j] += 1;
            }
        }
        let f = *row_degree.iter().max().unwrap();
        let live = col_degree.iter().filter(|&&d| d != 0).count();
        let e: usize = col_degree.iter().sum();
        let squares: usize = col_degree.iter().map(|d| d * d).sum();
        let r = rank(full, m);
        let s = rank(sub, m);
        // Cross multiplication also covers either support being empty.
        let full_live = full_cols.iter().filter(|&&d| d != 0).count();
        let full_squares: usize = full_cols.iter().map(|d| d * d).sum();
        let marked_f = *marked_rows.iter().max().unwrap();
        assert!(r * f >= full_live);
        assert!(r * f * full_squares >= edges.len() * edges.len());
        assert!(s * marked_f >= live);
        assert!(s * marked_f * squares >= e * e);
        assert!(r * f >= live);
        assert!(live * squares >= e * e);
        assert!(r * f * squares >= e * e);
        assert!(r <= edges.len() && s <= e);
        self.cases += 1;
        self.edges += edges.len();
        self.marked += e;
        self.live += live;
        self.max_degree = self.max_degree.max(f);
        self.squares += squares;
        self.ranks += r;
        self.marked_ranks += s;
        self.drops += usize::from(r < s);
        (r, s)
    }

    fn report(&self, name: &str, mask: &str) {
        println!("{name},{mask},{},{},{},{},{},{},{},{},{}",
            self.cases, self.edges, self.marked, self.live, self.max_degree,
            self.squares, self.ranks, self.marked_ranks, self.drops);
    }
}

fn exhaustive(n: usize, radix: usize) {
    let mut stats = Stats::default();
    let count = radix.pow((n * n) as u32);
    for mut code in 0..count {
        let mut edges = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let state = code % radix;
                code /= radix;
                if state != 0 {
                    edges.push((i, j, state == radix - 1));
                }
            }
        }
        stats.check(n, n, &edges);
    }
    assert_eq!(stats.cases, count);
    if radix == 2 {
        assert_eq!(stats.ranks, stats.marked_ranks);
        stats.report("binary4", "");
    } else {
        assert!(stats.drops > 0);
        stats.report("marked3", "");
    }
}

const R: usize = 13;
const B: usize = (R - 1) / 2;
const PAIRS: usize = (R - 1) * (R - 1);

// Keep exactly the indicated target bits, in increasing position order.
fn project(y: usize, mask: usize) -> usize {
    let mut z = 0;
    for i in (0..4).rev() {
        if mask & (1 << i) != 0 {
            z = 2 * z + ((y >> i) & 1);
        }
    }
    z
}

fn cyclic() {
    // A nonzero residue x encodes one sign of label min(x, R-x).
    let mut words = Vec::new();
    for code in 0..PAIRS * PAIRS {
        let mut prefix = 0;
        let mut seen = 0usize;
        let mut legal = true;
        for i in 0..4 {
            let x = 1 + (code / (R - 1).pow(i)) % (R - 1);
            seen |= 1 << x.min(R - x);
            if i > 0 && (prefix == x || prefix == R - x) {
                legal = false;
                break;
            }
            prefix = (prefix + x) % R;
            assert_ne!(prefix, 0);
        }
        if legal {
            words.push((code % PAIRS, code / PAIRS, prefix, seen.count_ones() == 4));
        }
    }
    assert_eq!(words.len(), (R - 1) * (R - 3).pow(3));
    let distinct = words.iter().filter(|w| w.3).count();
    let potential = 16 * (0..4).map(|i| B - i).product::<usize>();
    assert!(distinct * (B - 2) >= potential * (B - 4));
    assert!(distinct < words.len());

    for mask in 0usize..16 {
        let other = 15 ^ mask;
        let rows = 1usize << mask.count_ones();
        let cols = 1usize << other.count_ones();
        let mut free = Vec::new();
        let mut fixed = vec![Vec::new(); R];
        for &(a, b, y, marked) in &words {
            let u = project(y, mask);
            let v = project(y, other);
            assert!(u < rows && v < cols);
            free.push((a * rows + u, b * cols + v, marked));
            fixed[y].push((a, b, marked));
        }
        let mut all = Stats::default();
        let (r, s) = all.check(PAIRS * rows, PAIRS * cols, &free);
        assert!(all.max_degree <= PAIRS);
        assert_eq!(all.marked, distinct);
        all.report("cyclic13_free", &mask.to_string());
        // Fixing a code deletes all other bits on both sides. The remaining
        // matrix is independent of the allocation after removing zero rows.
        for (y, edges) in fixed.iter().enumerate().skip(1) {
            let mut one = Stats::default();
            let (a, b) = one.check(PAIRS, PAIRS, edges);
            assert!(a <= r && b <= s);
            assert!(a <= edges.len() && b <= one.marked);
            if mask == 0 {
                one.report(&format!("cyclic13_fixed_{y}"), "");
            }
        }
    }
}

fn main() {
    println!("family,row_target_mask,cases,edges_sum,marked_sum,marked_live_columns_sum,\
        max_row_degree,marked_column_squares_sum,rank_sum,marked_rank_sum,rank_drops");
    exhaustive(4, 2);
    exhaustive(3, 3);
    // Filling the off-diagonal entries of I_2 lowers the rank from 2 to 1.
    let mut example = Stats::default();
    let edges = [(0, 0, true), (0, 1, false), (1, 0, false), (1, 1, true)];
    assert_eq!(example.check(2, 2, &edges), (1, 2));
    example.report("identity2_in_ones2", "");
    cyclic();
}
