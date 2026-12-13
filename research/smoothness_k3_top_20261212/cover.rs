use super::*;
fn feasible(r: &Orbit, d: &[bool], omit: usize) -> bool {
    r.edges
        .iter()
        .any(|&[x, y]| x != omit && y != omit && d[x] && d[y])
}
fn trim(rows: &[Orbit], order: &[usize], size: usize) -> Vec<usize> {
    let mut keep = vec![false; size];
    for &j in order {
        keep[j] = true;
    }
    for &j in order.iter().rev() {
        keep[j] = false;
        if !rows.iter().all(|r| feasible(r, &keep, 0)) {
            keep[j] = true;
        }
    }
    order.iter().copied().filter(|&j| keep[j]).collect()
}
fn greedy(rows: &[Orbit], size: usize, seed: Option<Edge>, weighted: bool) -> Vec<usize> {
    let mut d = vec![false; size];
    let mut order = vec![];
    if let Some(pair) = seed {
        for j in pair {
            d[j] = true;
            order.push(j);
        }
    }
    let mut left = rows.iter().collect::<Vec<_>>();
    let mut seen = vec![0; size];
    let mut clock = 0;
    loop {
        left.retain(|r| !feasible(r, &d, 0));
        if left.is_empty() {
            break;
        }
        let mut scores = vec![0usize; size];
        for r in &left {
            clock += 1;
            let credit = if weighted { 100000 / r.edges.len() } else { 1 };
            for &[x, y] in &r.edges {
                let j = if x == y || d[y] {
                    x
                } else if d[x] {
                    y
                } else {
                    continue;
                };
                if seen[j] != clock {
                    scores[j] += credit;
                    seen[j] = clock;
                }
            }
        }
        let j = (0..size).max_by_key(|&j| scores[j]).unwrap();
        assert!(scores[j] > 0 && !d[j]);
        order.push(j);
        d[j] = true;
    }
    trim(rows, &order, size)
}
pub(super) fn certify(dir: &str, id: usize, rows: &[Orbit], size: usize) {
    let mut keep = vec![];
    let mut tests = 0;
    if !rows.is_empty() {
        let forced = rows.iter().find(|r| r.kinds & 3 == 0);
        let mut initial = vec![0usize; size];
        for r in rows {
            for &[x, y] in &r.edges {
                if x == y {
                    initial[x] += 1;
                }
            }
        }
        let seeds = if let Some(r) = forced {
            let mut e = r.edges.clone();
            e.sort_by_key(|&[x, y]| std::cmp::Reverse(initial[x] + initial[y]));
            e.into_iter().take(4).map(Some).collect::<Vec<_>>()
        } else {
            vec![None]
        };
        for seed in seeds {
            for weighted in [false, true] {
                let candidate = greedy(rows, size, seed, weighted);
                tests += 1;
                if keep.is_empty() || candidate.len() < keep.len() {
                    keep = candidate;
                }
            }
        }
    }
    improve::dual(dir, id, rows, size);
    let changes = improve::exchange(rows, &mut keep, size);
    keep = trim(rows, &keep, size);
    keep.sort_unstable();
    let mut d = vec![false; size];
    for &j in &keep {
        d[j] = true;
    }
    let mut text = String::from("slot\tprivate_row\n");
    for &j in &keep {
        let i = rows.iter().position(|r| !feasible(r, &d, j)).unwrap();
        writeln!(text, "{j}\t{}", i + 1).unwrap();
    }
    std::fs::write(format!("{dir}/keep-{id}.tsv"), text).unwrap();
    let mut text = String::from("row\tx\ty\n");
    for (i, r) in rows.iter().enumerate() {
        let &[x, y] = r.edges.iter().find(|&&[x, y]| d[x] && d[y]).unwrap();
        writeln!(text, "{}\t{x}\t{y}", i + 1).unwrap();
    }
    std::fs::write(format!("{dir}/chosen-{id}.tsv"), text).unwrap();
    let mut ids = (0..rows.len()).collect::<Vec<_>>();
    ids.sort_by_key(|&i| (rows[i].kinds & 3 != 0, rows[i].vertices.len()));
    let mut used = vec![false; size];
    let mut lb = 0;
    let mut text = String::from("row\tcharge\n");
    for i in ids {
        let r = &rows[i];
        if r.vertices.iter().all(|&x| !used[x]) {
            for &x in &r.vertices {
                used[x] = true;
            }
            let cost = if r.kinds & 3 == 0 { 2 } else { 1 };
            lb += cost;
            writeln!(text, "{}\t{cost}", i + 1).unwrap();
        }
    }
    std::fs::write(format!("{dir}/lower-{id}.tsv"), text).unwrap();
    let mut text = String::from("row\tdelete\n");
    if let Some((i, r)) = rows.iter().enumerate().min_by_key(|(_, r)| r.edges.len()) {
        let k = r.edges.len();
        for a in rows {
            let mut seen = HashSet::new();
            let mut count = 0;
            for &[x, y] in &a.edges {
                if !seen.contains(&x) && !seen.contains(&y) {
                    count += 1;
                    seen.insert(x);
                    seen.insert(y);
                    if count == k {
                        break;
                    }
                }
            }
            assert_eq!(count, k);
        }
        for &[x, _] in &r.edges {
            writeln!(text, "{}\t{x}", i + 1).unwrap();
        }
        println!("DELETE id={id} threshold={k} witness={}", i + 1);
    }
    std::fs::write(format!("{dir}/break-{id}.tsv"), text).unwrap();
    println!(
        "COVER id={id} trials={tests} changes={changes} lower={lb} upper={}",
        keep.len()
    );
}
