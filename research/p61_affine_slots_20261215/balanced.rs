// Exact, finite controls for two color classes of a uniform equipartition.
// All g! permutations are counted, including every order of the unused tail.

struct Graph {
    g: usize,
    k: usize,
    h: u64,
    w: Vec<Vec<u64>>,
}

impl Graph {
    fn mass(&self, order: &[usize]) -> u64 {
        let s = self.g / self.k;
        let mut total = 0;
        for &a in &order[..s] {
            for &b in &order[s..2*s] {
                total += self.w[a][b];
            }
        }
        total
    }

    fn check_bound(&self, num: u64, den: u64) {
        assert!(num * (self.g * self.k) as u64 <= 4 * self.h * den);
    }
}

fn reduced(num: u64, den: u64) -> (u64, u64) {
    let (mut a, mut b) = (num, den);
    while b != 0 {
        (a, b) = (b, a % b);
    }
    (num / a, den / a)
}

#[derive(Default)]
struct Stats {
    min_mass: u64,
    max_mass: u64,
    swaps: u64,
    max_swap: u64,
    prefixes: u64,
    nonconstant: u64,
    range: (u64, u64),
}

// Return the sum of masses and number of completions for the exposed prefix.
// Children have equal size, so no floating point is needed for their means.
fn expose(graph: &Graph, order: &mut [usize], d: usize, stats: &mut Stats) -> (u64, u64) {
    let g = graph.g;
    if d == g {
        let mass = graph.mass(order);
        stats.min_mass = stats.min_mass.min(mass);
        stats.max_mass = stats.max_mass.max(mass);
        for i in 0..g {
            for j in i+1..g {
                order.swap(i, j);
                let change = mass.abs_diff(graph.mass(order));
                order.swap(i, j);
                graph.check_bound(change, 1);
                stats.swaps += 1;
                stats.max_swap = stats.max_swap.max(change);
            }
        }
        return (mass, 1);
    }
    let mut total = 0;
    let mut child_size = 0;
    let mut least = u64::MAX;
    let mut greatest = 0;
    for i in d..g {
        order.swap(i, d);
        let (sum, count) = expose(graph, order, d + 1, stats);
        order.swap(i, d);
        if i == d {
            child_size = count;
        }
        assert_eq!(count, child_size);
        total += sum;
        least = least.min(sum);
        greatest = greatest.max(sum);
    }
    let branches = (g - d) as u64;
    if d < 2 * g / graph.k {
        let diff = greatest - least;
        graph.check_bound(diff, child_size);
        // Extreme absolute martingale increments from the current mean.
        graph.check_bound(greatest * branches - total, child_size * branches);
        graph.check_bound(total - least * branches, child_size * branches);
        stats.prefixes += 1;
        stats.nonconstant += u64::from(diff > 0);
        if diff * stats.range.1 > stats.range.0 * child_size {
            stats.range = reduced(diff, child_size);
        }
    } else {
        assert_eq!(least, greatest);
    }
    (total, child_size * branches)
}

fn check(name: &str, g: usize, k: usize, weight: fn(usize, usize) -> u64) {
    assert!(g <= 8 && k >= 2 && g % k == 0);
    let mut w = vec![vec![0; g]; g];
    for i in 0..g {
        for j in i+1..g {
            w[i][j] = weight(i, j);
            w[j][i] = w[i][j];
        }
    }
    let u: u64 = w.iter().flatten().sum();
    let max_w = *w.iter().flatten().max().unwrap();
    let h = u.max((max_w * (g*g) as u64).div_ceil(2));
    for row in &w {
        assert!(row.iter().sum::<u64>() * g as u64 <= 2 * h);
        assert!(row.iter().all(|x| x * (g*g) as u64 <= 2 * h));
    }
    let graph = Graph { g, k, h, w };
    let mut stats = Stats { min_mass: u64::MAX, range: (0, 1), ..Stats::default() };
    let mut order: Vec<_> = (0..g).collect();
    let (sum, permutations) = expose(&graph, &mut order, 0, &mut stats);
    assert_eq!(permutations, (1..=g as u64).product::<u64>());
    assert_eq!(stats.swaps, permutations * (g * (g-1) / 2) as u64);
    let exposed = 2 * g / k;
    let prefixes: u64 = (0..exposed).map(|d| {
        (0..d).map(|i| (g - i) as u64).product::<u64>()
    }).sum();
    assert_eq!(stats.prefixes, prefixes);
    assert_eq!(sum * ((g - 1) * k * k) as u64, permutations * u * g as u64);
    assert!(stats.range.0 <= stats.max_swap * stats.range.1);
    let above = sum * (k*k) as u64 > permutations * h;
    if name == "unit" {
        // Every balanced partition gives 4, whereas H/K² is only 3.
        assert_eq!((h, stats.min_mass, stats.max_mass, above), (12, 4, 4, true));
    } else {
        assert!(stats.nonconstant > 0 && stats.min_mass < stats.max_mass);
    }
    let (a, b) = reduced(sum, permutations);
    let (c, d) = reduced(4*h, (g*k) as u64);
    let Stats { min_mass, max_mass, swaps, max_swap, prefixes, nonconstant, range } = stats;
    println!("{name},{g},{k},{u},{h},{permutations},{a},{b},{min_mass},{max_mass},\
        {swaps},{max_swap},{prefixes},{nonconstant},{},{},{c},{d},{}",
        range.0, range.1, u8::from(above));
}

fn main() {
    println!("graph,g,k,u,h,permutations,mean_num,mean_den,min_mass,max_mass,swaps,\
        max_swap,exposed_prefixes,nonconstant_ranges,max_range_num,max_range_den,\
        bound_num,bound_den,mean_exceeds_h_over_k_squared");
    check("unit", 4, 2, |_, _| 1);
    for k in [2, 3] {
        check("matching", 6, k, |a, b| if a/2 == b/2 { 4 } else { 2 });
    }
    for k in [2, 4] {
        check("heavy_clique", 8, k, |a, b| if a < 4 && b < 4 { 6 } else { 3 });
    }
    check("parity", 8, 2, |a, b| if a%2 == b%2 { 5 } else { 1 });
}
