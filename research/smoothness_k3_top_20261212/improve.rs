use super::*;
// Attempt a replacement only among slots of the first unsatisfied orbit.
pub(super) fn exchange(rows: &[Orbit], keep: &mut Vec<usize>, size: usize) -> usize {
    let mut steps = 0;
    let mut d = vec![false; size];
    for &j in keep.iter() {
        d[j] = true;
    }
    'again: loop {
        let active = rows
            .iter()
            .map(|r| {
                r.edges
                    .iter()
                    .copied()
                    .filter(|&[x, y]| d[x] && d[y])
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        for i in 0..keep.len() {
            for j in 0..i {
                let (a, b) = (keep[i], keep[j]);
                d[a] = false;
                d[b] = false;
                let need = rows
                    .iter()
                    .zip(&active)
                    .filter(|(_, v)| !v.iter().any(|&[x, y]| d[x] && d[y]))
                    .map(|(r, _)| r)
                    .collect::<Vec<_>>();
                let r = need[0];
                for &[x, y] in &r.edges {
                    let z = if x == y || d[y] {
                        x
                    } else if d[x] {
                        y
                    } else {
                        continue;
                    };
                    d[z] = true;
                    let ok = need
                        .iter()
                        .all(|r| r.edges.iter().any(|&[u, v]| d[u] && d[v]));
                    d[z] = false;
                    if ok {
                        keep.remove(i);
                        keep[j] = z;
                        d[z] = true;
                        steps += 1;
                        continue 'again;
                    }
                }
                d[a] = true;
                d[b] = true;
            }
        }
        break;
    }
    steps
}
// Price every slot once per orbit. A singleton contributes 2, a vertex
// appearing only in two-class supports contributes 1. Multiplicative
// updates search for useful weights. Only the final integer inequality
// is used as a certificate.
pub(super) fn dual(dir: &str, id: usize, rows: &[Orbit], size: usize) {
    let mut text = String::from("row\tweight\n");
    if !rows.is_empty() {
        let mut cost = vec![vec![]; size];
        for (i, r) in rows.iter().enumerate() {
            for &j in &r.vertices {
                let c = if r.edges.binary_search(&[j, j]).is_ok() {
                    2
                } else {
                    1
                };
                cost[j].push((i, c));
            }
        }
        let mut w = vec![1u64 << 42; rows.len()];
        let mut best = (0u64, 1u64, vec![]);
        for _ in 0..280 {
            let (load, j) = cost
                .iter()
                .enumerate()
                .map(|(j, v)| (v.iter().map(|&(i, c)| w[i] * c).sum::<u64>(), j))
                .max()
                .unwrap();
            let total = w.iter().sum::<u64>() * 2;
            if u128::from(total) * u128::from(best.1) > u128::from(best.0) * u128::from(load) {
                best = (total, load, w.clone());
            }
            for &(i, c) in &cost[j] {
                for _ in 0..c {
                    w[i] = w[i] * 7 / 8;
                }
            }
        }
        println!(
            "DUAL id={id} demand={} capacity={} lower={}",
            best.0,
            best.1,
            best.0.div_ceil(best.1)
        );
        for (i, n) in best.2.into_iter().enumerate() {
            writeln!(text, "{}\t{n}", i + 1).unwrap();
        }
    }
    std::fs::write(format!("{dir}/weights-{id}.tsv"), text).unwrap();
}
